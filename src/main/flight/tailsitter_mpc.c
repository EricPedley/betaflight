/*
 * Hover attitude MPC for the tailsitter wing (see tailsitter_mpc.h).
 * Mirrors sim/mpc/controller.py (HoverController.error_state / __call__ and
 * TinyADMM with the shifted warm start) in flap_simulation.
 */
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#ifndef TSMPC_HOST_TEST
#include "platform.h"

#include "fc/runtime_config.h"
#include "flight/imu.h"
#include "common/maths.h"
#include "config/config.h"
#include "fc/rc.h"
#include "flight/mixer.h"
#include "flight/pid.h"
#include "flight/servos.h"
#include "config/config.h"
#include "fc/rc.h"
#include "sensors/battery.h"
#include "sensors/gyro.h"
#include "pg/motor.h"
#if !defined(SIMULATOR_BUILD)
#include "drivers/dshot.h"
#endif
#endif

#include "flight/tailsitter_mpc.h"
#include "flight/tiny.h"
#include "flight/tailsitter_mpc_params.h"

// The SITL turns it on with --mpc / TSMPC=1.  On the aircraft it is the
// TAILSITTER ANGLE mode's controller: on, and engaged only by that switch.
#ifdef SIMULATOR_BUILD
bool tailsitterMpcEnable = false;
#else
bool tailsitterMpcEnable = true;
#endif
bool tailsitterMpcCaptureHeading = true;
float tailsitterMpcRpm[2];

static tiny_work_t work;
static float R_ref[3][3];          // reference attitude, Betaflight body -> earth
static float sHat[2];              // elevon positions L, R (deg), estimated
static float integ[3];             // integral of the attitude error (rad s)
static float uOut[4];              // last output: elevon deg L, R; pwm R, L
static float pwmRef[2], rpmRef[2]; // operating point of the motors R, L: the collective
static float psiRef;               // heading of the reference about earth up (rad)
static float omRefBf[3];           // reference body rate (rad/s, Betaflight body axes)
static bool active;
static float vbatF;                // measured pack voltage, lowpassed (V)
static timeUs_t lastSolveUs;

// stick authority relative to TAILSITTER ANGLE (angle_limit, roll rates)
#define TSMPC_STICK_SCALE 0.5f

static void quatToRot(const float q[4], float R[3][3])
{
    const float w = q[0], x = q[1], y = q[2], z = q[3];
    R[0][0] = 1 - 2 * (y * y + z * z); R[0][1] = 2 * (x * y - w * z);     R[0][2] = 2 * (x * z + w * y);
    R[1][0] = 2 * (x * y + w * z);     R[1][1] = 1 - 2 * (x * x + z * z); R[1][2] = 2 * (y * z - w * x);
    R[2][0] = 2 * (x * z - w * y);     R[2][1] = 2 * (y * z + w * x);     R[2][2] = 1 - 2 * (x * x + y * y);
}

// R_ref = Rz(psi) R_trim, psi the rotation about earth up that best aligns
// the trim with R (maximizes tr(R^T Rz R_trim)): defined however far over
// the airframe is, unlike the projection of one body axis
static void setReference(const float R[3][3], bool capture)
{
    float psi = 0.0f;
    if (capture) {
        float M[3][3];   // M = R_trim R^T
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                M[i][j] = 0;
                for (int k = 0; k < 3; k++) M[i][j] += tsmpc_R_trim_bf[i][k] * R[j][k];
            }
        psi = atan2f(M[0][1] - M[1][0], M[0][0] + M[1][1]);
    }
    psiRef = psi;
    tailsitterMpcSetReference(psi, 0.0f, 0.0f, 0.0f);
}

// Hover attitude in TAILSITTER ANGLE's terms (pid.c tailsitterHoverAttitude)
// from earth-up in Betaflight body axes u: pitch = asin(u_z), roll =
// atan2(u_y, u_x); back: u = (cos p cos r, cos p sin r, sin p).
void tailsitterMpcSetReference(float psi, float hoverRollDeg, float hoverPitchDeg, float yawRateDps)
{
    const float d2r = 0.0174532925f;
    // the trim's hover angles (row 2 of body->earth = earth up in body)
    const float *ut = tsmpc_R_trim_bf[2];
    const float p = asinf(ut[2]) + hoverPitchDeg * d2r;
    const float r = atan2f(ut[1], ut[0]) + hoverRollDeg * d2r;
    const float u[3] = {cosf(p) * cosf(r), cosf(p) * sinf(r), sinf(p)};
    // R0 = R_trim Rmin, Rmin the smallest body rotation taking u to ut:
    // R0^T e_z = Rmin^T ut = u (Rodrigues about u x ut)
    float ax[3] = {u[1] * ut[2] - u[2] * ut[1], u[2] * ut[0] - u[0] * ut[2], u[0] * ut[1] - u[1] * ut[0]};
    const float sn = sqrtf(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
    const float cs = u[0] * ut[0] + u[1] * ut[1] + u[2] * ut[2];
    float Rm[3][3];
    if (sn < 1e-7f) {
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) Rm[i][j] = i == j ? 1.0f : 0.0f;
    } else {
        for (int i = 0; i < 3; i++) ax[i] /= sn;
        const float K[3][3] = {{0, -ax[2], ax[1]}, {ax[2], 0, -ax[0]}, {-ax[1], ax[0], 0}};
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                float kk = 0;
                for (int k = 0; k < 3; k++) kk += K[i][k] * K[k][j];
                Rm[i][j] = (i == j ? 1.0f : 0.0f) + sn * K[i][j] + (1.0f - cs) * kk;
            }
    }
    float R0[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            R0[i][j] = 0;
            for (int k = 0; k < 3; k++) R0[i][j] += tsmpc_R_trim_bf[i][k] * Rm[k][j];
        }
    const float c = cosf(psi), s = sinf(psi);
    for (int j = 0; j < 3; j++) {
        R_ref[0][j] = c * R0[0][j] - s * R0[1][j];
        R_ref[1][j] = s * R0[0][j] + c * R0[1][j];
        R_ref[2][j] = R0[2][j];
    }
    // turning about earth up at yawRate: that rate in body axes is along u
    for (int i = 0; i < 3; i++) omRefBf[i] = u[i] * yawRateDps * d2r;
}

// rotation vector of E (a rotation matrix)
static void rotvec(const float E[3][3], float v[3])
{
    const float tr = E[0][0] + E[1][1] + E[2][2];
    float c = 0.5f * (tr - 1.0f);
    c = c > 1.0f ? 1.0f : (c < -1.0f ? -1.0f : c);
    const float ang = acosf(c);
    float ax[3] = {E[2][1] - E[1][2], E[0][2] - E[2][0], E[1][0] - E[0][1]};
    const float s2 = sqrtf(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);   // 2 sin(ang)
    if (ang < 1e-4f || s2 < 1e-9f) {
        for (int i = 0; i < 3; i++) v[i] = 0.5f * ax[i];
    } else if (ang > 3.1f) {
        // near pi the skew part vanishes: the axis from the symmetric part
        int k = 0;
        for (int i = 1; i < 3; i++) if (E[i][i] > E[k][k]) k = i;
        float a[3];
        for (int i = 0; i < 3; i++) a[i] = (i == k) ? sqrtf(fmaxf(0.0f, 0.5f * (E[k][k] + 1.0f))) : E[i][k] / (2.0f * sqrtf(fmaxf(1e-9f, 0.5f * (E[k][k] + 1.0f))));
        const float sg = (ax[0] * a[0] + ax[1] * a[1] + ax[2] * a[2]) < 0 ? -1.0f : 1.0f;
        for (int i = 0; i < 3; i++) v[i] = sg * ang * a[i];
    } else {
        for (int i = 0; i < 3; i++) v[i] = ax[i] * ang / s2;
    }
}

// steady rpm for a PWM duty (the exported table, linear in between)
static float rpmStatic(float pwm)
{
    float f = (pwm < 0.0f ? 0.0f : (pwm > 1.0f ? 1.0f : pwm)) * (TSMPC_RPM_TABLE_N - 1);
    int i = (int)f;
    if (i >= TSMPC_RPM_TABLE_N - 1) i = TSMPC_RPM_TABLE_N - 2;
    f -= i;
    return tsmpc_rpm_table[i] + f * (tsmpc_rpm_table[i + 1] - tsmpc_rpm_table[i]);
}

// The motors' operating point follows the throttle: the MPC regulates the
// differential about a collective PWM duty instead of the hover trim's. The
// model stays the hover linearization; the rpm reference moves along the
// motor's static curve (as a difference from the trim's, so the trim
// collective reproduces the exported operating point exactly), and the
// solver's PWM bounds move with the reference.
void tailsitterMpcSetCollective(float pwm)
{
    const float trimMean = 0.5f * (tsmpc_u_trim[2] + tsmpc_u_trim[3]);
    const float dRpm = rpmStatic(pwm) - rpmStatic(trimMean);
    const float lo = pwm < tsmpc_pwm_min ? pwm : tsmpc_pwm_min;
    for (int s = 0; s < 2; s++) {
        pwmRef[s] = tsmpc_u_trim[2 + s] + (pwm - trimMean);
        rpmRef[s] = tsmpc_rpm_trim[s] + dRpm;
        tiny_umin[2 + s] = (lo - pwmRef[s]) / tsmpc_su[2 + s];
        tiny_umax[2 + s] = (tsmpc_pwm_max - pwmRef[s]) / tsmpc_su[2 + s];
    }
}

void tailsitterMpcResetIntegrator(void)
{
    integ[0] = integ[1] = integ[2] = 0.0f;
}

void tailsitterMpcReset(void)
{
    tiny_init(&work);
    sHat[0] = tsmpc_servo_trim[0];
    sHat[1] = tsmpc_servo_trim[1];
    integ[0] = integ[1] = integ[2] = 0.0f;
    for (int i = 0; i < 4; i++) uOut[i] = tsmpc_u_trim[i];
    memcpy(R_ref, tsmpc_R_trim_bf, sizeof(R_ref));
    psiRef = 0.0f;
    omRefBf[0] = omRefBf[1] = omRefBf[2] = 0.0f;
    tailsitterMpcSetCollective(0.5f * (tsmpc_u_trim[2] + tsmpc_u_trim[3]));
}

void tailsitterMpcStep(const float q[4], const float gyro[3], const float rpm[2], float u[4])
{
    const float dt = TSMPC_DT_US * 1e-6f;
    float R[3][3], E[3][3], phiBf[3];
    quatToRot(q, R);
    for (int i = 0; i < 3; i++)          // E = R_ref^T R
        for (int j = 0; j < 3; j++) {
            E[i][j] = 0;
            for (int k = 0; k < 3; k++) E[i][j] += R_ref[k][i] * R[k][j];
        }
    rotvec(E, phiBf);
    // Betaflight body -> aero body: Cb = diag(1, -1, -1)
    const float phi[3] = {phiBf[0], -phiBf[1], -phiBf[2]};
    const float d2r = 0.0174532925f;
    // rate error from the reference's (a turning heading)
    const float om[3] = {gyro[0] * d2r - omRefBf[0], -(gyro[1] * d2r - omRefBf[1]), -(gyro[2] * d2r - omRefBf[2])};

    // conditional integration: only near the setpoint
    if (sqrtf(phi[0] * phi[0] + phi[1] * phi[1] + phi[2] * phi[2]) < tsmpc_int_gate) {
        for (int i = 0; i < 3; i++) {
            integ[i] += phi[i] * dt;
            integ[i] = integ[i] > tsmpc_int_lim ? tsmpc_int_lim : (integ[i] < -tsmpc_int_lim ? -tsmpc_int_lim : integ[i]);
        }
    }

    const float e[TSMPC_NX] = {phi[0], phi[1], phi[2], om[0], om[1], om[2],
                               sHat[0] - tsmpc_servo_trim[0], sHat[1] - tsmpc_servo_trim[1],
                               rpm[0] - rpmRef[0], rpm[1] - rpmRef[1],
                               integ[0], integ[1], integ[2]};
    float x0[TSMPC_NX], du[4];
    for (int i = 0; i < TSMPC_NX; i++) x0[i] = e[i] / tsmpc_sx[i];
    tiny_solve(&work, x0, du);
    for (int i = 0; i < 2; i++) u[i] = tsmpc_u_trim[i] + du[i] * tsmpc_su[i];
    for (int i = 2; i < 4; i++) u[i] = pwmRef[i - 2] + du[i] * tsmpc_su[i];

    // the servo estimate: the servo model run on what was commanded
    for (int k = 0; k < 8; k++) {
        for (int s = 0; s < 2; s++) {
            float cmd = u[s] > tsmpc_emax ? tsmpc_emax : (u[s] < -tsmpc_emax ? -tsmpc_emax : u[s]);
            float rate = (cmd - sHat[s]) / tsmpc_servo_tau;
            rate = rate > tsmpc_servo_slew ? tsmpc_servo_slew : (rate < -tsmpc_servo_slew ? -tsmpc_servo_slew : rate);
            sHat[s] += rate * dt / 8;
        }
    }
}

#ifndef TSMPC_HOST_TEST
// The model's motor command is the ESC's duty.  In SITL the plant reads
// (pulse - mincommand) / 1000; on the aircraft the ESCs take DShot, whose
// throttle is (value - 48) / 1999 (the propulsion fit, flap_simulation
// sim/propulsion_fit.py, was made in exactly that duty).
#ifdef SIMULATOR_BUILD
static float dutyOfMotorValue(float v) { return (v - motorConfig()->mincommand) / 1000.0f; }
static float motorValueOfDuty(float d) { return motorConfig()->mincommand + 1000.0f * d; }
#else
static float dutyOfMotorValue(float v) { return (v - DSHOT_MIN_THROTTLE) / (float)DSHOT_RANGE; }
static float motorValueOfDuty(float d)
{
    // never below the ESC idle the mixer keeps (dshot_idle_value), so a
    // motor the model wants near zero still spins and keeps reporting rpm
    return constrainf(DSHOT_MIN_THROTTLE + DSHOT_RANGE * d, getMotorOutputLow(), getMotorOutputHigh());
}
#endif

// Rotor speed, rpm {right, left}.  SITL writes tailsitterMpcRpm; on the
// aircraft it is the bidirectional DShot telemetry (dshot_bidir ON,
// motor_poles set), or -- if that is not reporting -- the steady rpm the
// exported table gives for the last command, so a lost telemetry frame
// does not read as a stopped rotor.
static void readRpm(void)
{
#if !defined(SIMULATOR_BUILD)
    for (int s = 0; s < 2; s++) {
#ifdef USE_DSHOT_TELEMETRY
        if (isDshotMotorTelemetryActive(tsmpc_motor_index[s])) {
            tailsitterMpcRpm[s] = getDshotRpm(tsmpc_motor_index[s]);
            continue;
        }
#endif
        tailsitterMpcRpm[s] = rpmStatic(uOut[2 + s]);
    }
#endif
}

bool tailsitterMpcActive(void)
{
    return active;
}

void tailsitterMpcUpdate(timeUs_t currentTimeUs)
{
    // engaged by the TAILSITTER ANGLE switch (its place, when enabled):
    // leaving the mode hands back to the PID loop
    const bool want = tailsitterMpcEnable && ARMING_FLAG(ARMED) && FLIGHT_MODE(TAILSITTER_ANGLE_MODE);
    if (!want) {
        active = false;
        return;
    }
    float q[4], R[3][3];
    quaternion_t qb;
    getQuaternion(&qb);
    q[0] = qb.w; q[1] = qb.x; q[2] = qb.y; q[3] = qb.z;
    if (!active) {
        tailsitterMpcReset();
        quatToRot(q, R);
        setReference(R, tailsitterMpcCaptureHeading);
        active = true;
        lastSolveUs = currentTimeUs - TSMPC_DT_US;
        vbatF = tsmpc_v_trim;
    }
    if (cmpTimeUs(currentTimeUs, lastSolveUs) >= TSMPC_DT_US) {
        // throttle as in ANGLE mode: the collective is the motor output the
        // mixer would give for the throttle alone, as a duty
        tailsitterMpcSetCollective(dutyOfMotorValue(mixerCollectiveMotorOutput()));
        // and the integrator resets where the PID I-terms would (low throttle, no airmode)
        if (pidRuntime.zeroThrottleItermReset) {
            tailsitterMpcResetIntegrator();
        }
        // sticks as in TAILSITTER ANGLE (pid.c), at half scale: pitch stick
        // -> hover pitch, yaw stick -> hover roll (angle_limit at full
        // stick on the rate curve's shape), roll stick -> turn rate about
        // the vertical; angles relative to the trim, which is level here
        {
            const float lim = currentPidProfile->angle_limit;
            const float pitch = constrainf(lim * getSetpointRate(FD_PITCH) / getMaxRcRate(FD_PITCH), -lim, lim);
            const float pitchOffset = currentPidProfile->angle_pitch_offset / 10.0f;
            const float roll = constrainf(-lim * getSetpointRate(FD_YAW) / getMaxRcRate(FD_YAW), -lim, lim);
            const float yawRate = TSMPC_STICK_SCALE * getSetpointRate(FD_ROLL);
            psiRef += yawRate * 0.0174532925f * TSMPC_DT_US * 1e-6f;
            psiRef = psiRef > M_PIf ? psiRef - 2.0f * M_PIf : (psiRef < -M_PIf ? psiRef + 2.0f * M_PIf : psiRef);
            tailsitterMpcSetReference(psiRef, TSMPC_STICK_SCALE * roll, TSMPC_STICK_SCALE * pitch + pitchOffset, yawRate);
        }
        {   // the raw 50 Hz pack voltage through a 2 Hz lowpass (ignored if absent)
            const float v = getBatteryVoltageLatest() * 0.01f;
            if (v > 2.5f) vbatF += (v - vbatF) * (1.0f - expf(-2.0f * M_PIf * 2.0f * TSMPC_DT_US * 1e-6f));
        }
        lastSolveUs += TSMPC_DT_US;
        if (cmpTimeUs(currentTimeUs, lastSolveUs) >= TSMPC_DT_US) lastSolveUs = currentTimeUs;   // fell behind
        const float gyroRate[3] = {gyro.gyroADCf[0], gyro.gyroADCf[1], gyro.gyroADCf[2]};
        readRpm();
        tailsitterMpcStep(q, gyroRate, tailsitterMpcRpm, uOut);
    }
    // motors: the model's duty is for the design's loaded pack voltage: scale
    // to the measured one (lowpassed) so the motors get the voltage it asked for
    const float vScale = constrainf(tsmpc_v_trim / vbatF, 0.8f, 1.3f);
    for (int s = 0; s < 2; s++) {
        float pwm = uOut[2 + s] * vScale;
        pwm = pwm < 0.0f ? 0.0f : (pwm > 1.0f ? 1.0f : pwm);
        motor[tsmpc_motor_index[s]] = motorValueOfDuty(pwm);
    }
}

float tailsitterMpcServoUs(uint8_t outputIndex, float fallback)
{
    if (!active) {
        return fallback;
    }
    for (int s = 0; s < 2; s++) {
        if (outputIndex == tsmpc_servo_index[s]) {
            float us = tsmpc_servo_center_us + uOut[s] / (tsmpc_servo_sign[s] * tsmpc_servo_deg_per_us);
            us = us < tsmpc_servo_min_us ? tsmpc_servo_min_us : (us > tsmpc_servo_max_us ? tsmpc_servo_max_us : us);
            // and the servo's own limits, as the mixer's outputs get
            return constrainf(us, servoParams(outputIndex)->min, servoParams(outputIndex)->max);
        }
    }
    return fallback;
}
#endif
