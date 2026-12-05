#pragma once
#define TINY_NX 13
#define TINY_NU 4
#define TINY_NH 10
/* The solver's matrices are copied to RAM by tiny_data_load() (tiny_init
 * calls it): read from flash, every load pays the wait states (on the
 * STM32G4 at 168 MHz that made a solve ~5x slower), and a never-written
 * initialized array gets promoted to flash by LTO. */
extern float tiny_A[13][13];
extern float tiny_B[13][4];
extern float tiny_Kinf[4][13];
extern float tiny_Quu_inv[4][4];
extern float tiny_AmBKt[13][13];
extern float tiny_xmin[13];
extern float tiny_xmax[13];
extern float tiny_umin[4];
extern float tiny_umax[4];
extern const float tiny_rho, tiny_abs_pri_tol, tiny_abs_dua_tol;
extern const int tiny_max_iter, tiny_shift;
void tiny_data_load(void);
