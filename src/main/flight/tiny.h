/*
 * TinyMPC's ADMM (Nguyen et al., "TinyMPC", ICRA 2024; tinympc-python
 * src/tinympc/TinyMPC/src/tinympc/admm.cpp) in plain C, single precision,
 * box constraints on states and inputs, zero references, no affine term:
 * the subset the tailsitter controller uses, written so it drops into
 * Betaflight (C, no heap).
 *
 * Sizes come from the generated data header (TINY_NX, TINY_NU, TINY_NH) and
 * the problem data (A, B, the cache, bounds, rho) from the generated
 * tiny_data.c (sim/mpc/tinympc_c/export.py).
 */
#pragma once

#include <stdint.h>

#include "tiny_data.h"

typedef struct {
    float x[TINY_NH][TINY_NX], u[TINY_NH - 1][TINY_NU];
    float q[TINY_NH][TINY_NX], r[TINY_NH - 1][TINY_NU];
    float p[TINY_NH][TINY_NX], d[TINY_NH - 1][TINY_NU];
    float v[TINY_NH][TINY_NX], vnew[TINY_NH][TINY_NX], g[TINY_NH][TINY_NX];
    float z[TINY_NH - 1][TINY_NU], znew[TINY_NH - 1][TINY_NU], y[TINY_NH - 1][TINY_NU];
    int iter;
    int solved;
} tiny_work_t;

void tiny_init(tiny_work_t *w);
/* x0 (scaled error state) in, first input (scaled) out; warm-started from
 * the previous call's slacks and duals, as TinyMPC is. Returns iterations. */
int tiny_solve(tiny_work_t *w, const float x0[TINY_NX], float u0[TINY_NU]);
