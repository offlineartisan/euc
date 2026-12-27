/* SPDX-License-Identifier: Apache-2.0 OR MIT */
#ifndef EUC_RATTLE_H
#define EUC_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* All slice lengths must equal `n`; output buffers must not alias inputs. */
void euc_bary_eval_base(
    const float *wh0, size_t wh0_len,
    const float *wh1, size_t wh1_len,
    const float *wh2, size_t wh2_len,
    float z0, float z1, float z2,
    uint32_t *inside_out, size_t inside_len,
    float *z_out, size_t z_len,
    float *pw0_out, size_t pw0_len,
    float *pw1_out, size_t pw1_len,
    float *pw2_out, size_t pw2_len);

void euc_bary_eval_opt(
    const float *wh0, size_t wh0_len,
    const float *wh1, size_t wh1_len,
    const float *wh2, size_t wh2_len,
    float z0, float z1, float z2,
    uint32_t *inside_out, size_t inside_len,
    float *z_out, size_t z_len,
    float *pw0_out, size_t pw0_len,
    float *pw1_out, size_t pw1_len,
    float *pw2_out, size_t pw2_len);

void euc_scanline_x_bounds_base(
    const float *ys, size_t ys_len,
    float a0, float a1, float b0, float b1,
    float slope_ac, float slope_ab, float slope_bc,
    float *lo_out, size_t lo_len,
    float *hi_out, size_t hi_len);

void euc_scanline_x_bounds_opt(
    const float *ys, size_t ys_len,
    float a0, float a1, float b0, float b1,
    float slope_ac, float slope_ab, float slope_bc,
    float *lo_out, size_t lo_len,
    float *hi_out, size_t hi_len);

#ifdef __cplusplus
}
#endif

#endif /* EUC_RATTLE_H */
