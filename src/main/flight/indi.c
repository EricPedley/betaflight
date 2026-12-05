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

#include "drivers/dshot.h"

#include "fc/rc.h"
#include "fc/runtime_config.h"

#include "flight/imu.h"
#include "flight/indi.h"
#include "flight/indi_model.h"
#include "flight/mixer.h"
#include "flight/pid.h"

#include "sensors/gyro.h"

#include "pg/pg_ids.h"

PG_REGISTER_WITH_RESET_TEMPLATE(indiConfig_t, indiConfig, PG_INDI_CONFIG, 5);   // 2: lead, g_scale; 3: att; 4: rate cap; 5: fwd pitch cap

PG_RESET_TEMPLATE(indiConfig_t, indiConfig,
    .watchdog = 0,
    .engage_stick = 30,
    .lead = 0,
    .g_scale = 100,
    .att = 1,
    .att_k_hover = 60,
    .att_kw_hover = 120,
    .att_k_fast = 150,
    .att_kw_fast = 250,
    .att_v_lo = 20,
    .att_v_hi = 60,
    .att_rate_max = 250,
    .att_fwd_pitch_max = 0,
);

// --- native attitude law ------------------------------------------------------------
// Frames: body B = (x nose, y left, z top), earth z up; rMat.m[i][j] = earth_i . body_j
// (row 2: earth-up in body axes).  The hover frame F = (x_h = belly = -z, y_h = y,
// z_h = nose = x), as pid.c's TAILSITTER ANGLE; forward, F = B.

// forward-flight coordinated turn: speed floor (m/s) and rate cap (deg/s)
#define INDI_COORD_V_MIN      6.0f
#define INDI_COORD_RATE_MAX   120.0f
#define INDI_GRAVITY          9.80665f

static float indiNu[XYZ_AXIS_COUNT];
static bool indiNuActive;

bool indiAttitudeActive(void)
{
    return indiNuActive;
}

static void mat3Mul(float out[3][3], const float a[3][3], const float b[3][3])
{
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            out[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
}

// rotation vector (rad) of a rotation matrix
static void mat3Log(float w[3], const float R[3][3])
{
    const float c = constrainf(0.5f * (R[0][0] + R[1][1] + R[2][2] - 1.0f), -1.0f, 1.0f);
    const float a = acos_approx(c);
    const float v[3] = { R[2][1] - R[1][2], R[0][2] - R[2][0], R[1][0] - R[0][1] };
    const float s = sin_approx(a);
    const float k = (a < 1e-3f || s < 1e-4f) ? 0.5f : a / (2.0f * s);
    for (int i = 0; i < 3; i++) {
        w[i] = k * v[i];
    }
}

void indiAttitudeUpdate(const pidProfile_t *pidProfile, bool levelling, bool hover)
{
    indiNuActive = false;
    if (!levelling || !indiConfig()->att || !FLIGHT_MODE(INDI_MODE)) {
        return;
    }
    // the current attitude, body -> earth
    float R[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            R[i][j] = rMat.m[i][j];
        }
    }
    // F's axes in body coordinates (columns), and R_F = R M
    static const float MH[3][3] = { { 0.0f, 0.0f, 1.0f }, { 0.0f, 1.0f, 0.0f }, { -1.0f, 0.0f, 0.0f } };
    static const float MI[3][3] = { { 1.0f, 0.0f, 0.0f }, { 0.0f, 1.0f, 0.0f }, { 0.0f, 0.0f, 1.0f } };
    const float (*M)[3] = hover ? MH : MI;
    float RF[3][3];
    mat3Mul(RF, R, M);
    // F's heading; held while F's x axis is near vertical (beyond any commanded
    // tilt), where its horizontal projection -- and the heading -- is undefined
    static float psiHeld;
    if (fabsf(RF[2][0]) < 0.95f) {
        psiHeld = atan2_approx(RF[1][0], RF[0][0]);
    }
    const float psi = psiHeld;

    // the stick targets, as Betaflight's level loop reads them (angle_limit * rate / max rate)
    const float L = pidProfile->angle_limit;
    float phi, theta;
    float omRef[3] = { 0.0f, 0.0f, 0.0f };
    theta = L * getSetpointRate(FD_PITCH) / getMaxRcRate(FD_PITCH);
    if (hover) {
        phi = -L * getSetpointRate(FD_YAW) / getMaxRcRate(FD_YAW);   // yaw stick: sideways tilt
        omRef[FD_ROLL] = getSetpointRate(FD_ROLL);                    // roll stick: spin about the nose
    } else {
        phi = L * getSetpointRate(FD_ROLL) / getMaxRcRate(FD_ROLL);
        omRef[FD_YAW] = getSetpointRate(FD_YAW);
    }
    if (!hover && indiConfig()->att_fwd_pitch_max > 0) {
        const float pmax = MIN((float)indiConfig()->att_fwd_pitch_max, L);
        theta = constrainf(theta, -pmax, pmax);
    }
    const float tilt = sqrtf(phi * phi + theta * theta);
    if (tilt > L && tilt > 1e-3f) {
        phi *= L / tilt;
        theta *= L / tilt;
    }
    phi = DEGREES_TO_RADIANS(phi);
    theta = DEGREES_TO_RADIANS(theta);

    // R_Fc = Rz(psi) Ry(theta) Rx(phi); R_c = R_Fc M^T
    const float cp = cos_approx(psi), sp = sin_approx(psi);
    const float ct = cos_approx(theta), st = sin_approx(theta);
    const float cf = cos_approx(phi), sf = sin_approx(phi);
    const float Rz[3][3] = { { cp, -sp, 0.0f }, { sp, cp, 0.0f }, { 0.0f, 0.0f, 1.0f } };
    const float Ry[3][3] = { { ct, 0.0f, st }, { 0.0f, 1.0f, 0.0f }, { -st, 0.0f, ct } };
    const float Rx[3][3] = { { 1.0f, 0.0f, 0.0f }, { 0.0f, cf, -sf }, { 0.0f, sf, cf } };
    float A[3][3], RFc[3][3], Mt[3][3], Rc[3][3];
    mat3Mul(A, Rz, Ry);
    mat3Mul(RFc, A, Rx);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            Mt[i][j] = M[j][i];
        }
    }
    mat3Mul(Rc, RFc, Mt);

    // forward flight: the coordinated turn's rate.  Holding the commanded
    // attitude at zero rate otherwise fights the turn the banked lift makes,
    // the path curves away from the nose and the sideslip grows until the
    // wing departs (little weathercock stiffness to realign it).  The lift's
    // horizontal part a = g (z_h / z.up) turns the path at a x nose / V;
    // the body follows at R^T of that (the speed estimate, floored)
    if (!hover) {
        const float zUp = R[2][2];
        if (zUp > 0.3f) {
            const float V = MAX(pidRuntime.tpaSpeed.speed, INDI_COORD_V_MIN);
            const float k = INDI_GRAVITY / (zUp * V);
            // a / V in earth axes (horizontal: z - (z.up) up) and nose x a
            const float a[3] = { k * R[0][2], k * R[1][2], 0.0f };
            const float x[3] = { R[0][0], R[1][0], R[2][0] };
            const float om[3] = { x[1] * a[2] - x[2] * a[1], x[2] * a[0] - x[0] * a[2], x[0] * a[1] - x[1] * a[0] };
            float n = 0.0f;
            float ob[3];
            for (int i = 0; i < 3; i++) {
                ob[i] = RADIANS_TO_DEGREES(R[0][i] * om[0] + R[1][i] * om[1] + R[2][i] * om[2]);
                n += ob[i] * ob[i];
            }
            const float s = (n > INDI_COORD_RATE_MAX * INDI_COORD_RATE_MAX) ? INDI_COORD_RATE_MAX / sqrtf(n) : 1.0f;
            for (int i = 0; i < 3; i++) {
                omRef[i] += s * ob[i];
            }
        }
    }

    // zeta = log(R^T R_c), body axes
    float Rt[3][3], E[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            Rt[i][j] = R[j][i];
        }
    }
    mat3Mul(E, Rt, Rc);
    float zeta[3];
    mat3Log(zeta, E);

    // gains, hover -> fast on the TPA speed estimate
    const float vLo = indiConfig()->att_v_lo * 0.1f, vHi = MAX(indiConfig()->att_v_hi * 0.1f, vLo + 0.1f);
    const float x = constrainf((pidRuntime.tpaSpeed.speed - vLo) / (vHi - vLo), 0.0f, 1.0f);
    const float kXi = indiConfig()->att_k_hover + (indiConfig()->att_k_fast - (float)indiConfig()->att_k_hover) * x;
    const float kOm = 0.1f * (indiConfig()->att_kw_hover + (indiConfig()->att_kw_fast - (float)indiConfig()->att_kw_hover) * x);
    // nu = K_om (min(K_xi / K_om * zeta, rate cap) + Omega_ref - gyro): the PD
    // K_xi zeta + K_om (Omega_ref - gyro) until the attitude loop's rate command
    // reaches the cap (a large step otherwise asks for thousands of deg/s^2)
    float wCmd[3];
    const float kp = kXi / MAX(kOm, 0.1f);
    float n2 = 0.0f;
    for (int axis = 0; axis < XYZ_AXIS_COUNT; axis++) {
        wCmd[axis] = kp * RADIANS_TO_DEGREES(zeta[axis]);
        n2 += wCmd[axis] * wCmd[axis];
    }
    const float rateMax = MAX((float)indiConfig()->att_rate_max, 1.0f);
    const float scale = (n2 > rateMax * rateMax) ? rateMax / sqrtf(n2) : 1.0f;
    for (int axis = 0; axis < XYZ_AXIS_COUNT; axis++) {
        indiNu[axis] = kOm * (scale * wCmd[axis] + omRef[axis] - gyro.gyroADCf[axis]);
    }
    indiNuActive = true;
}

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

    // INDI_G_MODEL
    biquadFilter_t gyroFilter;    // H on the gyro: the rate the increment has seen
    float qF;                     // H(gyro), deg/s
    float leadLp;                 // PT1_tau of the law output (servo lead)
    float leadA;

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

// Takeoff latch.  While the wing is held (or on the ground) the surfaces do
// not move it, so the incremental law keeps adding command and pins the servos
// at full throw before the wing ever flies.  Neither throttle nor the IMU tells
// "held" from "flying" (the pilot may hold it at hover throttle for a while),
// so the pilot's first deliberate roll/pitch input after arming is the cue: the
// PID flies until then, INDI takes over through the usual bumpless path and
// keeps the axis until disarm.
static bool indiTakeoffDone;

static void indiUpdateTakeoff(void)
{
    if (!ARMING_FLAG(ARMED)) {
        indiTakeoffDone = false;
        return;
    }
    if (indiTakeoffDone) {
        return;
    }
    const float threshold = indiConfig()->engage_stick * 0.01f;
    if (threshold <= 0.0f
        || getRcDeflectionAbs(FD_ROLL) >= threshold || getRcDeflectionAbs(FD_PITCH) >= threshold) {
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
    biquadFilterInitLPF(&st->gyroFilter, fAlpha, looptimeUs);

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
    st->leadLp = u0;
    st->leadA = st->actA;           // the servo's own lag (indi_tau_ms)
    st->qF = 0.0f;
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

// INDI_G_MODEL: mean per-motor thrust (N) from the rpm telemetry and the axial
// speed U, the prop's thrust map with inflow; the hover thrust without telemetry
static float indiModelThrust(float U)
{
#ifdef USE_DSHOT_TELEMETRY
    const int n = getMotorCount();
    float sum = 0.0f;
    int valid = 0;
    for (int i = 0; i < n; i++) {
        const float rpm = getDshotRpm(i);
        if (rpm > 100.0f) {
            const float rps = rpm / 60.0f;
            const float vd = U / INDI_MODEL_PROP_D;
            sum += INDI_MODEL_RHO_D4 * (INDI_MODEL_CT0 * rps * rps + INDI_MODEL_CT1 * rps * vd + INDI_MODEL_CT2 * vd * vd);
            valid++;
        }
    }
    if (valid > 0) {
        return MAX(sum / valid, 0.0f);
    }
#else
    UNUSED(U);
#endif
    return INDI_MODEL_T_HOVER;
}

// INDI_G_MODEL effectiveness, (deg/s^2) per PID-sum unit: the elevon force per
// degree from the prop wash (thrust) and the free stream (U^2), through the
// mixer, the moment arms and the inertia (flight/indi_model.h)
static float indiModelG(const pidProfile_t *pidProfile, int axis)
{
    if (axis == FD_YAW) {
        return pidProfile->indi_g_hover[FD_YAW] > 0 ? (float)pidProfile->indi_g_hover[FD_YAW] * 0.01f : INDI_MODEL_G_YAW;
    }
    const float U = pidRuntime.tpaSpeed.speed;
    const float g = INDI_MODEL_C_DT * indiModelThrust(U) + INDI_MODEL_C_DVC * U * U;
    return (axis == FD_ROLL ? INDI_MODEL_E_ROLL : INDI_MODEL_E_PITCH) * g * indiConfig()->g_scale * 0.01f;
}

static float indiGEstimate(const pidProfile_t *pidProfile, int axis, indiAxisState_t *st)
{
    switch (pidProfile->indi_g_mode) {
    case INDI_G_MODEL:
        return indiModelG(pidProfile, axis);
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
    // the rate law, or the attitude law's command under the angle modes
    const float nuR = indiNuActive ? indiNu[axis] : kRate * (setpoint - gyroRate);

    // INDI_G_MODEL: the airframe's rate damping the filtered increment has not
    // seen yet, U * D (gyro - H(gyro)) -- the other axes' H(gyro) from their last
    // update this loop or the previous one
    float aero = 0.0f;
    st->qF = biquadFilterApply(&st->gyroFilter, gyroRate);
    if (pidProfile->indi_g_mode == INDI_G_MODEL) {
        const float U = pidRuntime.tpaSpeed.speed;
        for (int j = 0; j < XYZ_AXIS_COUNT; j++) {
            const float qj = (j == axis) ? gyroRate : gyro.gyroADCf[j];
            aero += indiModelDamping[axis][j] * (qj - indiState[j].qF);
        }
        aero *= U;
    }

    const float pidsumLimit = MAX((float)(axis == FD_YAW ? pidProfile->pidSumLimitYaw : pidProfile->pidSumLimit),
                                  INDI_PIDSUM_LIMIT_MIN);
    const float uLaw = constrainf(st->actX + (nuR - st->alpha - aero) / MAX(gEst, 1e-3f), -pidsumLimit, pidsumLimit);

    // servo lead on roll/pitch: u + lead * (u - PT1_tau(u)) -- a lead-lag with
    // its corner at the servo's: ~lead * tau * du/dt below 1/tau, its gain capped
    // at 1 + lead above (a raw derivative at the PID rate spikes on transients).
    // The actuator estimate below sees what is actually sent
    float u = uLaw;
    if (axis != FD_YAW && indiConfig()->lead > 0) {
        u = constrainf(uLaw + indiConfig()->lead * 0.01f * (uLaw - st->leadLp), -pidsumLimit, pidsumLimit);
    }
    st->leadLp += st->leadA * (uLaw - st->leadLp);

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
