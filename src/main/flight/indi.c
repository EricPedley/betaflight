/*
 * INDI rate control -- see indi.h for the law and its rationale.
 *
 * Runs inside pidController() once per PID loop, per enabled axis, and
 * returns a PID-sum-unit command that replaces pidData[axis].Sum.  All
 * state is per axis and re-initialised whenever the axis is (re)enabled
 * or the PID stabilisation is (re)armed, so engagement is bumpless-ish:
 * the actuator estimate and delay line start filled with the current
 * PID output.
 */

#include <math.h>
#include <string.h>

#include "platform.h"

#include "common/axis.h"
#include "common/filter.h"
#include "common/maths.h"

#include "build/debug.h"

#include "fc/core.h"
#include "fc/runtime_config.h"

#include "flight/indi.h"
#include "flight/pid.h"

#include "pg/pg_ids.h"

PG_REGISTER_WITH_RESET_TEMPLATE(indiConfig_t, indiConfig, PG_INDI_CONFIG, 0);

PG_RESET_TEMPLATE(indiConfig_t, indiConfig,
    .watchdog = 1,
    .takeoff_throttle = 55,
    .takeoff_delay_ms = 1000,
);

// fallback bound only; the real limit is pidProfile->pidSumLimit (the same
// bound the mixer applies to pidData[axis].Sum)
#define INDI_PIDSUM_LIMIT_MIN 100.0f

#define INDI_ONLINE_TAU   0.4f    // s, leaky-correlation time constant
#define INDI_G_SEED_MIN   0.2f    // x G_seed clamp for the online estimate
#define INDI_G_SEED_MAX   5.0f

typedef struct indiAxisState_s {
    biquadFilter_t accelFilter;   // H on the gyro derivative -> alpha_hat
    biquadFilter_t cmdFilter;     // H on the command        -> filtered u
    float qPrev;                  // last gyro rate (deg/s)
    float alpha;                  // filtered angular accel (deg/s^2)

    float actX;                   // actuator estimate state (pidsum units)
    float actA;                   // pt1 coefficient from indi_tau_ms
    uint16_t delayN;              // transport delay, samples
    uint16_t delayIdx;
    float delayBuf[INDI_DELAY_MAX];

    float uLast;                  // last INDI output (pidsum units)
    float gEst;                   // current effectiveness estimate

    // online G estimator: leaky correlation of synchronously-filtered
    // accel and actuator-state increments
    float aPrev;
    float actPrev;
    float gNum;
    float gDen;

    bool primed;
    bool active;                  // ran this/last loop (for the hand-back)
    float satFrac;                // leaky fraction of time at the limit
} indiAxisState_t;

static indiAxisState_t indiState[XYZ_AXIS_COUNT];
static bool indiFault;

bool indiFaulted(void)
{
    return indiFault;
}

// Takeoff latch.  On the ground the surfaces have no airflow, so the
// incremental law keeps adding command and pins the servos at full throw
// before the wing ever flies.  After arming the PID flies until throttle has
// stayed >= indi_takeoff_throttle for indi_takeoff_delay_ms; INDI then takes
// over (same bumpless path as flipping the switch) until disarm.
static bool indiTakeoffDone;
static float indiTakeoffTimerS;

static void indiUpdateTakeoff(void)
{
    if (!ARMING_FLAG(ARMED)) {
        indiTakeoffDone = false;
        indiTakeoffTimerS = 0.0f;
        return;
    }
    if (indiTakeoffDone) {
        return;
    }
    if (indiConfig()->takeoff_throttle == 0) {
        indiTakeoffDone = true;
        return;
    }
    if (calculateThrottlePercentAbs() >= indiConfig()->takeoff_throttle) {
        indiTakeoffTimerS += pidRuntime.dT;
    } else {
        indiTakeoffTimerS = 0.0f;
    }
    if (indiTakeoffTimerS * 1000.0f >= (float)indiConfig()->takeoff_delay_ms) {
        indiTakeoffDone = true;
    }
}

bool indiWaitingForTakeoff(void)
{
    return ARMING_FLAG(ARMED) && !indiTakeoffDone;
}

uint8_t indiBlackboxState(void)
{
    if (!FLIGHT_MODE(INDI_MODE) || !ARMING_FLAG(ARMED)) {
        return 0;
    }
    if (indiFault) {
        return 2;
    }
    return indiTakeoffDone ? 1 : 3;
}

bool indiHandBack(int axis)
{
    if (axis < 0 || axis >= XYZ_AXIS_COUNT || !indiState[axis].active) {
        return false;
    }
    indiState[axis].active = false;
    return true;
}

float indiLastOutput(int axis)
{
    // the actuator estimate: INDI's command through H, the delay and the servo
    // lag -- the trim it was holding, without its high-frequency content
    return (axis >= 0 && axis < XYZ_AXIS_COUNT) ? indiState[axis].actX : 0.0f;
}

bool indiAxisEnabled(int axis, const pidProfile_t *pidProfile)
{
    if (pidProfile == NULL || axis < 0 || axis >= XYZ_AXIS_COUNT) {
        return false;
    }
    if (axis == FD_ROLL) {
        indiUpdateTakeoff();   // once per PID loop; runs with the switch off too
    }
    if (!FLIGHT_MODE(INDI_MODE) || !ARMING_FLAG(ARMED)) {
        indiFault = false;   // cycling the switch (or disarming) re-arms the watchdog
        return false;
    }
    if (indiFault || !indiTakeoffDone) {
        return false;
    }
    return (pidProfile->indi_enabled & (1 << axis)) != 0;
}

static void indiInitAxis(int axis, const pidProfile_t *pidProfile, float u0)
{
    indiAxisState_t *st = &indiState[axis];
    const bool wasActive = st->active;
    memset(st, 0, sizeof(*st));
    st->active = wasActive;

    const float fAlpha = constrainf((float)pidProfile->indi_f_alpha * 0.1f, 1.0f, 200.0f);
    const uint32_t looptimeUs = (uint32_t)(1000000.0f / MAX(pidRuntime.pidFrequency, 1.0f));
    biquadFilterInitLPF(&st->accelFilter, fAlpha, looptimeUs);
    biquadFilterInitLPF(&st->cmdFilter, fAlpha, looptimeUs);

    // roll/pitch act through the elevon servos; yaw through the motor
    // differential (DIFF_THRUST), whose spool lag is its own setting
    const float tau = MAX((float)(axis == FD_YAW ? pidProfile->indi_tau_yaw_ms : pidProfile->indi_tau_ms) * 0.001f, 1e-4f);
    st->actA = 1.0f - expf(-pidRuntime.dT / tau);

    st->delayN = (uint16_t)constrainf(
        (float)pidProfile->indi_delay_ms * pidRuntime.pidFrequency * 0.001f + 0.5f,
        0.0f, (float)INDI_DELAY_MAX - 1.0f);

    // seed the estimate chain with the current command so the first INDI
    // output does not kick the servos
    st->actX = u0;
    st->uLast = u0;
    for (int i = 0; i < INDI_DELAY_MAX; i++) {
        st->delayBuf[i] = u0;
    }
    st->delayIdx = 0;

    st->gEst = (float)pidProfile->indi_g_hover[axis] * 0.01f;
    st->gNum = st->gEst;
    st->gDen = 1.0f;
    st->primed = false;
}

void indiReset(int axis)
{
    if (axis >= 0 && axis < XYZ_AXIS_COUNT) {
        indiState[axis].primed = false;
    }
}

void indiResetAll(void)
{
    for (int axis = 0; axis < XYZ_AXIS_COUNT; axis++) {
        indiState[axis].primed = false;
    }
}

static float indiGEstimate(const pidProfile_t *pidProfile, int axis, indiAxisState_t *st)
{
    switch (pidProfile->indi_g_mode) {
    case INDI_G_SCHEDULED: {
        // lerp hover->fast on the TPA airspeed estimate.  The estimate
        // reads ~0.64 at the hover condition and saturates at 1.0 in fast
        // flight (pod_abs_tune.json tpa_d), so remap that span onto [0,1]
        // for the lerp; below ~0.6 it stays at the hover value.
        const float v = constrainf(pidRuntime.tpaSpeed.speed / MAX(pidRuntime.tpaSpeed.maxSpeed, 1e-3f), 0.0f, 1.0f);
        const float frac = constrainf((v - 0.6f) / 0.4f, 0.0f, 1.0f);
        const float gHov = (float)pidProfile->indi_g_hover[axis] * 0.01f;
        const float gFast = (float)pidProfile->indi_g_fast[axis] * 0.01f;
        return gHov + (gFast - gHov) * frac;
    }
    case INDI_G_ONLINE: {
        // leaky correlation of synchronously-filtered accel and actuator
        // increments; seeded at the hover estimate, clamped around it
        const float da = st->alpha - st->aPrev;
        const float du = st->actX - st->actPrev;
        st->aPrev = st->alpha;
        st->actPrev = st->actX;
        const float beta = pidRuntime.dT / INDI_ONLINE_TAU;
        st->gNum += beta * (da * du - st->gNum);
        st->gDen += beta * (du * du - st->gDen);
        if (st->gDen > 1e-9f) {
            const float gSeed = (float)pidProfile->indi_g_hover[axis] * 0.01f;
            const float g = constrainf(st->gNum / st->gDen,
                                       INDI_G_SEED_MIN * gSeed, INDI_G_SEED_MAX * gSeed);
            if (isfinite(g) && g > 1e-6f) {
                st->gEst = g;
            }
        }
        return st->gEst;
    }
    case INDI_G_FIXED:
    default:
        return (float)pidProfile->indi_g_hover[axis] * 0.01f;
    }
}

float indiRateUpdate(const pidProfile_t *pidProfile, int axis,
                     float gyroRate, float setpoint, float pidFallback)
{
    indiAxisState_t *st = &indiState[axis];

    if (!pidRuntime.pidStabilisationEnabled) {
        st->primed = false;   // re-prime on the next armed cycle
        return 0.0f;
    }

    // (re)prime when the estimator settings change or after a reset/disarm:
    // fill the estimate chain with the current PID output for a bumpless start
    const uint32_t configKey = ((uint32_t)pidProfile->indi_f_alpha << 24)
        | ((uint32_t)pidProfile->indi_tau_ms << 16)
        | ((uint32_t)pidProfile->indi_delay_ms << 8)
        | ((uint32_t)pidProfile->indi_tau_yaw_ms << 4)
        | pidProfile->indi_g_mode;
    static uint32_t lastConfigKey[XYZ_AXIS_COUNT];
    if (!st->primed || lastConfigKey[axis] != configKey) {
        indiInitAxis(axis, pidProfile, pidFallback);
        lastConfigKey[axis] = configKey;
        st->primed = true;
    }

    // synchronously filtered angular acceleration: H(dq/dt)
    const float alphaRaw = (gyroRate - st->qPrev) * pidRuntime.pidFrequency;
    st->qPrev = gyroRate;
    st->alpha = biquadFilterApply(&st->accelFilter, alphaRaw);

    const float gEst = indiGEstimate(pidProfile, axis, st);
    const float kRate = (float)(axis == FD_YAW ? pidProfile->indi_k_yaw : pidProfile->indi_k) * 0.1f;
    const float nuR = kRate * (setpoint - gyroRate);

    float u = st->actX + (nuR - st->alpha) / MAX(gEst, 1e-3f);
    const float pidsumLimit = MAX((float)(axis == FD_YAW ? pidProfile->pidSumLimitYaw : pidProfile->pidSumLimit),
                                  INDI_PIDSUM_LIMIT_MIN);
    u = constrainf(u, -pidsumLimit, pidsumLimit);

    // the actuator estimate sees the SAME filter H applied to the command,
    // then the configured transport delay and servo lag -- matching the
    // plant's LTI chain so the estimate stays synchronised with alpha_hat
    const float uFilt = biquadFilterApply(&st->cmdFilter, u);
    st->delayBuf[st->delayIdx] = uFilt;
    const int readIdx = (st->delayIdx + INDI_DELAY_MAX - st->delayN) % INDI_DELAY_MAX;
    st->delayIdx = (st->delayIdx + 1) % INDI_DELAY_MAX;
    const float uDelayed = st->delayBuf[readIdx];
    st->actX += st->actA * (uDelayed - st->actX);

    st->uLast = u;
    st->active = true;

    // watchdog: a diverging loop shows up as a pinned output or a tumble
    const float atLimit = (fabsf(u) >= 0.95f * pidsumLimit) ? 1.0f : 0.0f;
    st->satFrac += (atLimit - st->satFrac) * MIN(pidRuntime.dT / INDI_WD_SAT_TAU, 1.0f);
    if (indiConfig()->watchdog
        && (st->satFrac > INDI_WD_SAT_FRAC || fabsf(gyroRate) > INDI_WD_GYRO_DPS)) {
        indiFault = true;
    }

    // DEBUG_INDI: [0] roll G x100, [1] roll u, [2] pitch G x100, [3] pitch u,
    // [4] yaw G x100, [5] yaw u, [6] pitch alpha_hat /10, [7] watchdog (1 = tripped)
    if (axis == FD_ROLL) {
        DEBUG_SET(DEBUG_INDI, 0, lrintf(gEst * 100.0f));
        DEBUG_SET(DEBUG_INDI, 1, lrintf(u));
    } else if (axis == FD_PITCH) {
        DEBUG_SET(DEBUG_INDI, 2, lrintf(gEst * 100.0f));
        DEBUG_SET(DEBUG_INDI, 3, lrintf(u));
        DEBUG_SET(DEBUG_INDI, 6, lrintf(constrainf(st->alpha * 0.1f, -32000.0f, 32000.0f)));
    } else {
        DEBUG_SET(DEBUG_INDI, 4, lrintf(gEst * 100.0f));
        DEBUG_SET(DEBUG_INDI, 5, lrintf(u));
    }
    DEBUG_SET(DEBUG_INDI, 7, indiFault ? 1 : 0);
    return u;
}
