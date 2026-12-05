#include <string.h>

#include "tiny.h"

/* TINY_RAMFUNC can put the solver's code in SRAM, e.g.
 *   -DTINY_RAMFUNC='__attribute__((section(".data.tiny_ramfunc"), noinline))'
 * Measured on the STM32G473 (168 MHz) that is *slower* than running from
 * flash (114k vs 91.5k cycles per ADMM iteration at n=15, N=15): instruction
 * fetch and the data loads then share the one SRAM bus.  Off by default. */
#ifndef TINY_RAMFUNC
#define TINY_RAMFUNC
#endif

#define NX TINY_NX
#define NU TINY_NU
#define NH TINY_NH

static inline float clampf(float v, float lo, float hi) { return v < lo ? lo : (v > hi ? hi : v); }
static inline float absf(float v) { return v < 0 ? -v : v; }

/* Matrix-vector products as column sweeps: y += M x with M given transposed
 * (Mt[b] is column b of M), one accumulator per output, the output loop
 * unrolled.  A row-by-row dot product puts every FMA on one dependency chain
 * plus a loop branch per element (~10 cycles per multiply-add on the
 * Cortex-M4F); this way the FMAs are independent and pipeline. */
#define GEMV_ACC(acc, Mt, x, NIN, NOUT)                                   \
    do {                                                                  \
        for (int b_ = 0; b_ < (NIN); b_++) {                              \
            const float xb_ = (x)[b_];                                    \
            const float *col_ = (Mt)[b_];                                 \
            _Pragma("GCC unroll 32")                                      \
            for (int a_ = 0; a_ < (NOUT); a_++) (acc)[a_] += col_[a_] * xb_; \
        }                                                                 \
    } while (0)

/* transposed copies, built once by tiny_init */
static float AT[NX][NX];       /* A^T            : x+ = A x          */
static float BT[NU][NX];       /* B^T            : x+ += B u         */
static float KT[NX][NU];       /* Kinf^T         : u = -K x          */
static float QuuT[NU][NU];     /* Quu_inv^T      : d = Quu_inv t     */
static float AmBK[NX][NX];     /* (AmBKt)^T      : p = AmBKt p+      */

void tiny_init(tiny_work_t *w)
{
    tiny_data_load();
    for (int i = 0; i < NX; i++) {
        for (int j = 0; j < NX; j++) {
            AT[i][j] = tiny_A[j][i];
            AmBK[i][j] = tiny_AmBKt[j][i];
        }
        for (int j = 0; j < NU; j++) {
            BT[j][i] = tiny_B[i][j];
            KT[i][j] = tiny_Kinf[j][i];
        }
    }
    for (int i = 0; i < NU; i++)
        for (int j = 0; j < NU; j++)
            QuuT[i][j] = tiny_Quu_inv[j][i];
    memset(w, 0, sizeof(*w));
}

TINY_RAMFUNC static void forward_pass(tiny_work_t *w)
{
    for (int i = 0; i < NH - 1; i++) {
        float u[NU], x[NX];
        for (int a = 0; a < NU; a++) u[a] = 0.0f;
        GEMV_ACC(u, KT, w->x[i], NX, NU);
        for (int a = 0; a < NU; a++) w->u[i][a] = u[a] = -u[a] - w->d[i][a];
        for (int a = 0; a < NX; a++) x[a] = 0.0f;
        GEMV_ACC(x, AT, w->x[i], NX, NX);
        GEMV_ACC(x, BT, u, NU, NX);
        memcpy(w->x[i + 1], x, sizeof(x));
    }
}

TINY_RAMFUNC static void update_slack(tiny_work_t *w)
{
    for (int i = 0; i < NH; i++)
        for (int a = 0; a < NX; a++)
            w->vnew[i][a] = clampf(w->x[i][a] + w->g[i][a], tiny_xmin[a], tiny_xmax[a]);
    for (int i = 0; i < NH - 1; i++)
        for (int a = 0; a < NU; a++)
            w->znew[i][a] = clampf(w->u[i][a] + w->y[i][a], tiny_umin[a], tiny_umax[a]);
}

TINY_RAMFUNC static void update_dual(tiny_work_t *w)
{
    for (int i = 0; i < NH; i++)
        for (int a = 0; a < NX; a++)
            w->g[i][a] += w->x[i][a] - w->vnew[i][a];
    for (int i = 0; i < NH - 1; i++)
        for (int a = 0; a < NU; a++)
            w->y[i][a] += w->u[i][a] - w->znew[i][a];
}

TINY_RAMFUNC static void update_linear_cost(tiny_work_t *w)
{
    const float rho = tiny_rho;
    for (int i = 0; i < NH; i++)
        for (int a = 0; a < NX; a++)
            w->q[i][a] = -rho * (w->vnew[i][a] - w->g[i][a]);
    for (int i = 0; i < NH - 1; i++)
        for (int a = 0; a < NU; a++)
            w->r[i][a] = -rho * (w->znew[i][a] - w->y[i][a]);
    for (int a = 0; a < NX; a++)
        w->p[NH - 1][a] = -rho * (w->vnew[NH - 1][a] - w->g[NH - 1][a]);
}

TINY_RAMFUNC static void backward_pass_grad(tiny_work_t *w)
{
    for (int i = NH - 2; i >= 0; i--) {
        float t[NU], d[NU], p[NX], kr[NX];
        /* t = B^T p+ + r ;  B^T's transpose is B itself */
        for (int a = 0; a < NU; a++) t[a] = w->r[i][a];
        GEMV_ACC(t, tiny_B, w->p[i + 1], NX, NU);
        for (int a = 0; a < NU; a++) d[a] = 0.0f;
        GEMV_ACC(d, QuuT, t, NU, NU);
        memcpy(w->d[i], d, sizeof(d));
        /* p = q + AmBKt p+ - Kinf^T r ;  Kinf^T's transpose is Kinf */
        for (int a = 0; a < NX; a++) { p[a] = w->q[i][a]; kr[a] = 0.0f; }
        GEMV_ACC(p, AmBK, w->p[i + 1], NX, NX);
        GEMV_ACC(kr, tiny_Kinf, w->r[i], NU, NX);
        for (int a = 0; a < NX; a++) w->p[i][a] = p[a] - kr[a];
    }
}

TINY_RAMFUNC static int converged(const tiny_work_t *w)
{
    float pr_x = 0, du_x = 0, pr_u = 0, du_u = 0;
    for (int i = 0; i < NH; i++)
        for (int a = 0; a < NX; a++) {
            float e1 = absf(w->x[i][a] - w->vnew[i][a]), e2 = absf(w->v[i][a] - w->vnew[i][a]);
            if (e1 > pr_x) pr_x = e1;
            if (e2 > du_x) du_x = e2;
        }
    for (int i = 0; i < NH - 1; i++)
        for (int a = 0; a < NU; a++) {
            float e1 = absf(w->u[i][a] - w->znew[i][a]), e2 = absf(w->z[i][a] - w->znew[i][a]);
            if (e1 > pr_u) pr_u = e1;
            if (e2 > du_u) du_u = e2;
        }
    du_x *= tiny_rho;
    du_u *= tiny_rho;
    return pr_x < tiny_abs_pri_tol && pr_u < tiny_abs_pri_tol &&
           du_x < tiny_abs_dua_tol && du_u < tiny_abs_dua_tol;
}

/* Shifted warm start: the previous solve's slacks and duals moved one step
 * ahead (the last knot kept), and the linear terms and feedforward rebuilt
 * from them.  TinyMPC reuses them unshifted; with a solve cut to a few
 * iterations that fails the hard recoveries in sim, shifted it does not
 * (sim/mpc/warmstart_sweep.py). */
static void shift_warm_start(tiny_work_t *w)
{
    memmove(w->v[0], w->v[1], sizeof(float) * NX * (NH - 1));
    memmove(w->vnew[0], w->vnew[1], sizeof(float) * NX * (NH - 1));
    memmove(w->g[0], w->g[1], sizeof(float) * NX * (NH - 1));
    memmove(w->z[0], w->z[1], sizeof(float) * NU * (NH - 2));
    memmove(w->znew[0], w->znew[1], sizeof(float) * NU * (NH - 2));
    memmove(w->y[0], w->y[1], sizeof(float) * NU * (NH - 2));
    update_linear_cost(w);
    backward_pass_grad(w);
}

TINY_RAMFUNC int tiny_solve(tiny_work_t *w, const float x0[NX], float u0[NU])
{
    if (tiny_shift) shift_warm_start(w);
    memcpy(w->x[0], x0, sizeof(float) * NX);
    w->iter = 0;
    w->solved = 0;
    for (int k = 0; k < tiny_max_iter; k++) {
        forward_pass(w);
        update_slack(w);
        update_dual(w);
        update_linear_cost(w);
        w->iter++;
        if (converged(w)) {
            w->solved = 1;
            break;
        }
        memcpy(w->v, w->vnew, sizeof(w->v));
        memcpy(w->z, w->znew, sizeof(w->z));
        backward_pass_grad(w);
    }
    memcpy(u0, w->znew[0], sizeof(float) * NU);
    return w->iter;
}
