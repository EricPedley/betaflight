/*
 * Hover attitude MPC for the tailsitter wing: TinyMPC (flight/tiny.c) on a
 * 13-state linear model about the hover trim, driving the two elevons and the
 * two motors directly in place of the PID loop and mixer.
 *
 * State: attitude error (3, aero body axes, rotation vector to the
 * reference), body rate (3), elevon positions L, R (estimated from the
 * commands), motor rpm R, L, integral of the attitude error (3).
 * Generated from the Python design (flap_simulation sim/mpc/tinympc_c/export_bf.py).
 */
#pragma once

#include <stdbool.h>
#include <stdint.h>

#ifndef TSMPC_HOST_TEST
#include "common/time.h"
#else
typedef uint32_t timeUs_t;
#endif

// set by the simulator: the MPC replaces the PID loop in TAILSITTER ANGLE mode
extern bool tailsitterMpcEnable;
// heading of the reference: true = capture on engage (flight), false = the
// exported trim's (to compare against the Python controller)
extern bool tailsitterMpcCaptureHeading;
// motor rpm {right, left} where the platform supplies it (SITL)
extern float tailsitterMpcRpm[2];

// after mixTable(): when active, overwrites motor[] with the MPC's outputs
void tailsitterMpcUpdate(timeUs_t currentTimeUs);
bool tailsitterMpcActive(void);
// the servo pulse (us) for a PWM servo output while active
float tailsitterMpcServoUs(uint8_t outputIndex, float fallback);

// one controller step from Betaflight-frame inputs (q w,x,y,z body->earth;
// gyro deg/s; rpm right, left) -> u (elevon deg L, R; pwm R, L); for tests
void tailsitterMpcReset(void);
// the motors' collective PWM duty (both sides) the MPC regulates about;
// the reset sets the hover trim's
void tailsitterMpcSetCollective(float pwm);
void tailsitterMpcResetIntegrator(void);
// the reference: heading psi (rad, about earth up), hover roll and pitch
// (deg, TAILSITTER ANGLE's convention) relative to the trim, and the turn
// rate about earth up (deg/s) it is moving at
void tailsitterMpcSetReference(float psi, float hoverRollDeg, float hoverPitchDeg, float yawRateDps);
void tailsitterMpcStep(const float q[4], const float gyro[3], const float rpm[2], float u[4]);
