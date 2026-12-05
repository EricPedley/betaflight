/*
 * INDI (incremental nonlinear dynamic inversion) rate control, experimental.
 *
 * Prototype for the pod_abs tailsitter.  See sim/indi/ in the flap_simulation
 * repo for the Python study this is based on.
 *
 * Per rate axis the controller replaces the PID sum with
 *
 *     u = act_est + (nu_r - alpha_hat) / G_est
 *
 * where alpha_hat is the synchronously-filtered angular acceleration
 * (biquad LPF on the gyro derivative), act_est is the controller's own
 * estimate of the actuator state (the same filter applied to the command,
 * then the configured transport delay and servo lag), nu_r = K*(q_sp - q)
 * is the desired angular acceleration and G_est the control effectiveness
 * (deg/s^2 per PID-sum unit).
 *
 * Because the SAME filter H acts on both the gyro derivative and the
 * command, and H commutes with the LTI servo chain, the law collapses to
 * u = (nu_r - H.f)/G_est: constant disturbances (trim, attitude stiffness)
 * are rejected with zero steady-state error and no integral term, and a
 * constant G_est error only changes the transient margin, not the
 * equilibrium.  The actuator/delay model must be reasonably accurate --
 * an unmatched delay reintroduces a recursion that oscillates.
 *
 * Everything is off by default (pidProfile->indi_enabled == 0) and the
 * stock PID path is untouched when disabled.
 */

#ifndef INDI_H
#define INDI_H

#include <stdbool.h>
#include <stdint.h>

struct pidProfile_s;
typedef struct pidProfile_s pidProfile_t;

// bit per axis in pidProfile->indi_enabled
#define INDI_AXIS_ROLL   0x01
#define INDI_AXIS_PITCH  0x02
#define INDI_AXIS_YAW    0x04
#define INDI_AXIS_ALL    0x07

// pidProfile->indi_g_mode
enum {
    INDI_G_FIXED = 0,       // G_est = indi_g_hover
    INDI_G_SCHEDULED = 1,   // lerp(hover, fast) on the TPA airspeed estimate
    INDI_G_ONLINE = 2,      // leaky correlation estimate seeded at hover G
    INDI_G_MODEL = 3,       // roll/pitch G from the fitted control model at the
                            // TPA speed estimate and the motors' thrust, plus the
                            // model's rate damping (flight/indi_model.h); yaw as FIXED
};

// setting units (stored x10 / x100 so uint16 keeps precision)
//   indi_k        : rate->accel gain, 0.1 1/s        (K=30 -> 300)
//   indi_f_alpha  : accel filter cutoff, 0.1 Hz       (25 Hz -> 250)
//   indi_g_hover  : effectiveness at hover, 0.01 (deg/s^2)/pidsum
//   indi_g_fast   : effectiveness at fast flight, same units
//   indi_tau_ms   : servo lag estimate, ms            (20)
//   indi_delay_ms : transport delay estimate, ms     (0)
//   indi_tau_yaw_ms: yaw actuator lag (motor spool), ms (50); yaw acts through
//                  the motor differential, roll/pitch through the elevon servos

#include "pg/pg.h"

// global (not per PID profile) INDI behaviour, its own PG so adding it does not
// disturb the stored PID profiles
typedef struct indiConfig_s {
    uint8_t watchdog;            // OFF: never hand back to PID automatically
    uint8_t engage_stick;        // %; after arming INDI waits for the first roll or
                                 // pitch stick deflection >= this (0 = engage at arming)
    uint8_t lead;                // %: roll/pitch output u + lead * (u - PT1_tau(u)), tau
                                 // = indi_tau_ms (servo lead; 0 = off): ~ lead * tau * du/dt
                                 // at low frequency, its gain bounded at 1 + lead above
                                 // 1/tau.  The servo lag otherwise leaves the loop no
                                 // phase lead where a PID has its D-term
    uint8_t g_scale;             // %: INDI_G_MODEL's roll/pitch G times this (100 = the
                                 // model's; below it each increment overdrives the servo)
    // native INDI attitude law under the angle modes (ANGLE, TAILSITTER ANGLE):
    // nu = K_xi * zeta + K_om * (Omega_ref - gyro), zeta the rotation-vector error
    // to the stick-commanded attitude; K blended hover -> fast on the TPA speed
    uint8_t att;                 // OFF: the angle modes keep Betaflight's level loop
    uint16_t att_k_hover;        // K_xi, 1/s^2
    uint16_t att_kw_hover;       // K_om, 0.1 1/s
    uint16_t att_k_fast;
    uint16_t att_kw_fast;
    uint8_t att_v_lo;            // 0.1 m/s: hover gains below, fast above att_v_hi
    uint8_t att_v_hi;
    uint16_t att_rate_max;       // deg/s: cap on the attitude loop's rate command
                                 // (K_xi / K_om * zeta, vector norm), as a level loop's
    uint8_t att_fwd_pitch_max;   // deg: forward (ANGLE) pitch command cap; 0 = angle_limit.
                                 // In the sim, pitch steps past ~25 deg at 15 m/s depart
                                 // for every controller (the wing's negative-alpha pitch)
} indiConfig_t;

PG_DECLARE(indiConfig_t, indiConfig);

// delay line depth: 100 ms at up to ~10 kHz PID rate
#define INDI_DELAY_MAX 1024

// Engaged only while the INDI mode (BOXINDI -> INDI_MODE) is on, armed, the
// profile's indi_enabled has the axis, the watchdog (indi_watchdog) has not
// tripped, and the takeoff latch (first stick input >= indi_engage_stick) has fired.
bool indiAxisEnabled(int axis, const pidProfile_t *pidProfile);
// true once, on the first loop after INDI let go of the axis: the PID takes
// over with indiLastOutput() in its I-term (bumpless)
bool indiHandBack(int axis);
float indiLastOutput(int axis);
// watchdog: INDI output at the pidsum limit for more than INDI_WD_SAT_FRAC of
// a leaky INDI_WD_SAT_TAU window (pinned, or chattering rail to rail), or a
// gyro rate above INDI_WD_GYRO_DPS, hands every axis back to the PID until
// the INDI switch is cycled (or the craft disarms)
#define INDI_WD_SAT_TAU   0.2f
#define INDI_WD_SAT_FRAC  0.5f
#define INDI_WD_GYRO_DPS  1200.0f
bool indiFaulted(void);
// armed and no stick input >= indi_engage_stick yet (INDI switched on but PID flying)
bool indiWaitingForTakeoff(void);
// for the blackbox slow frame: 0 = off, 1 = INDI flying, 2 = switched on but tripped,
// 3 = switched on, waiting for takeoff (PID flying)
uint8_t indiBlackboxState(void);
float indiRateUpdate(const pidProfile_t *pidProfile, int axis,
                     float gyroRate, float setpoint, float pidFallback);
void indiReset(int axis);
void indiResetAll(void);
// once per PID loop, before the axes: the angular-acceleration command of the
// native attitude law (deg/s^2, Betaflight body axes) if INDI is on under an
// angle mode and indi_att is ON; indiRateUpdate then tracks it instead of the
// rate setpoint.  hover: TAILSITTER ANGLE (the hover frame), else ANGLE
void indiAttitudeUpdate(const pidProfile_t *pidProfile, bool levelling, bool hover);
bool indiAttitudeActive(void);

#endif
