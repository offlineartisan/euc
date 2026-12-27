/* SPDX-License-Identifier: Apache-2.0 OR MIT */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "euc_rattle.h"

static uint32_t fbits(float x) {
    uint32_t u;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static int eq_f32_canon(float a, float b) {
    if (isnan(a) && isnan(b)) return 1;
    return fbits(a) == fbits(b);
}

static uint64_t rng_state = 0x123456789abcdef0ULL;
static uint32_t rng_u32(void) {
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return (uint32_t)((x * 0x2545F4914F6CDD1DULL) >> 32);
}

static float rng_f32(float lo, float hi) {
    float t = (float)(rng_u32() & 0xFFFFFFU) / (float)0x1000000U;
    return lo + (hi - lo) * t;
}

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

static void ref_bary_eval(
    const float *wh0, const float *wh1, const float *wh2,
    float z0, float z1, float z2,
    uint32_t *inside, float *z_out, float *pw0, float *pw1, float *pw2,
    size_t n
) {
    for (size_t i = 0; i < n; i++) {
        float w0 = wh0[i], w1 = wh1[i], w2h = wh2[i];
        float w2 = (w2h - w0) - w1;
        inside[i] = (0.0f <= w0 && 0.0f <= w1 && 0.0f <= w2) ? 1u : 0u;
        z_out[i] = fmaf(z2, w2, fmaf(z1, w1, z0 * w0));
        float r = 1.0f / w2h;
        pw0[i] = w0 * r;
        pw1[i] = w1 * r;
        pw2[i] = w2 * r;
    }
}

static void ref_scanline_bounds(
    const float *ys, float a0, float a1, float b0, float b1,
    float sac, float sab, float sbc,
    float *lo_out, float *hi_out, size_t n
) {
    for (size_t i = 0; i < n; i++) {
        float y = ys[i];
        float ac = a0 + (y - a1) * sac;
        float side = (y < b1) ? (a0 + (y - a1) * sab) : (b0 + (y - b1) * sbc);
        lo_out[i] = (side < ac) ? side : ac;
        hi_out[i] = (side > ac) ? side : ac;
    }
}

static int check_bary_size(size_t n) {
    size_t alloc = n ? n : 1;
    float *wh0 = malloc(alloc * sizeof(float));
    float *wh1 = malloc(alloc * sizeof(float));
    float *wh2 = malloc(alloc * sizeof(float));
    uint32_t *i_ref = calloc(alloc, sizeof(uint32_t));
    uint32_t *i_base = calloc(alloc, sizeof(uint32_t));
    uint32_t *i_opt = calloc(alloc, sizeof(uint32_t));
    float *z_ref = calloc(alloc, sizeof(float));
    float *z_base = calloc(alloc, sizeof(float));
    float *z_opt = calloc(alloc, sizeof(float));
    float *p0_ref = calloc(alloc, sizeof(float));
    float *p0_base = calloc(alloc, sizeof(float));
    float *p0_opt = calloc(alloc, sizeof(float));
    float *p1_ref = calloc(alloc, sizeof(float));
    float *p1_base = calloc(alloc, sizeof(float));
    float *p1_opt = calloc(alloc, sizeof(float));
    float *p2_ref = calloc(alloc, sizeof(float));
    float *p2_base = calloc(alloc, sizeof(float));
    float *p2_opt = calloc(alloc, sizeof(float));

    for (size_t i = 0; i < n; i++) {
        if (i == 0) { wh0[i] = 0.0f; wh1[i] = -0.0f; wh2[i] = 1.0f; }
        else if (i == 1) { wh0[i] = 0.5f; wh1[i] = 0.5f; wh2[i] = 0.0f; }
        else if (i == 2) { wh0[i] = NAN; wh1[i] = 0.25f; wh2[i] = 1.0f; }
        else if (i == 3) { wh0[i] = INFINITY; wh1[i] = 0.0f; wh2[i] = 1.0f; }
        else {
            wh0[i] = rng_f32(-0.5f, 1.5f);
            wh1[i] = rng_f32(-0.5f, 1.5f);
            wh2[i] = rng_f32(0.1f, 3.0f);
        }
    }
    float z0 = 0.13f, z1 = 0.47f, z2 = 0.89f;
    ref_bary_eval(wh0, wh1, wh2, z0, z1, z2, i_ref, z_ref, p0_ref, p1_ref, p2_ref, n);
    euc_bary_eval_base(wh0, n, wh1, n, wh2, n, z0, z1, z2, i_base, n, z_base, n, p0_base, n, p1_base, n, p2_base, n);
    euc_bary_eval_opt(wh0, n, wh1, n, wh2, n, z0, z1, z2, i_opt, n, z_opt, n, p0_opt, n, p1_opt, n, p2_opt, n);

    int errs = 0;
    for (size_t i = 0; i < n; i++) {
        if (i_ref[i] != i_base[i] || i_ref[i] != i_opt[i]
            || !eq_f32_canon(z_ref[i], z_base[i]) || !eq_f32_canon(z_ref[i], z_opt[i])
            || !eq_f32_canon(p0_ref[i], p0_base[i]) || !eq_f32_canon(p0_ref[i], p0_opt[i])
            || !eq_f32_canon(p1_ref[i], p1_base[i]) || !eq_f32_canon(p1_ref[i], p1_opt[i])
            || !eq_f32_canon(p2_ref[i], p2_base[i]) || !eq_f32_canon(p2_ref[i], p2_opt[i])) {
            fprintf(stderr, "MISMATCH bary n=%zu i=%zu\n", n, i);
            errs++;
            if (errs > 5) break;
        }
    }
    free(wh0); free(wh1); free(wh2);
    free(i_ref); free(i_base); free(i_opt);
    free(z_ref); free(z_base); free(z_opt);
    free(p0_ref); free(p0_base); free(p0_opt);
    free(p1_ref); free(p1_base); free(p1_opt);
    free(p2_ref); free(p2_base); free(p2_opt);
    return errs;
}

static int check_edge_size(size_t n) {
    size_t alloc = n ? n : 1;
    float *ys = malloc(alloc * sizeof(float));
    float *lo_ref = calloc(alloc, sizeof(float));
    float *lo_base = calloc(alloc, sizeof(float));
    float *lo_opt = calloc(alloc, sizeof(float));
    float *hi_ref = calloc(alloc, sizeof(float));
    float *hi_base = calloc(alloc, sizeof(float));
    float *hi_opt = calloc(alloc, sizeof(float));
    for (size_t i = 0; i < n; i++) {
        if (i == 0) ys[i] = 5.0f; /* exact b1 tie */
        else if (i == 1) ys[i] = -0.0f;
        else if (i == 2) ys[i] = NAN;
        else if (i == 3) ys[i] = INFINITY;
        else ys[i] = rng_f32(-10.0f, 100.0f);
    }
    float a0 = 12.5f, a1 = 1.25f, b0 = 42.0f, b1 = 5.0f, sac = 0.37f, sab = 2.13f, sbc = -1.71f;
    ref_scanline_bounds(ys, a0, a1, b0, b1, sac, sab, sbc, lo_ref, hi_ref, n);
    euc_scanline_x_bounds_base(ys, n, a0, a1, b0, b1, sac, sab, sbc, lo_base, n, hi_base, n);
    euc_scanline_x_bounds_opt(ys, n, a0, a1, b0, b1, sac, sab, sbc, lo_opt, n, hi_opt, n);
    int errs = 0;
    for (size_t i = 0; i < n; i++) {
        if (!eq_f32_canon(lo_ref[i], lo_base[i]) || !eq_f32_canon(lo_ref[i], lo_opt[i])
            || !eq_f32_canon(hi_ref[i], hi_base[i]) || !eq_f32_canon(hi_ref[i], hi_opt[i])) {
            fprintf(stderr, "MISMATCH edge n=%zu i=%zu\n", n, i);
            errs++;
            if (errs > 5) break;
        }
    }
    free(ys); free(lo_ref); free(lo_base); free(lo_opt); free(hi_ref); free(hi_base); free(hi_opt);
    return errs;
}

int main(void) {
    const size_t sizes[] = {0, 1, 7, 8, 9, 15, 16, 17, 64, 1025, 16384};
    int errs = 0;
    for (size_t k = 0; k < sizeof(sizes) / sizeof(sizes[0]); k++) {
        errs += check_bary_size(sizes[k]);
        errs += check_edge_size(sizes[k]);
    }
    if (errs) {
        fprintf(stderr, "FFI parity FAILED (%d mismatches)\n", errs);
        return 1;
    }
    printf("FFI parity PASS: 0 ULP (canonical NaN) across all 11 sizes (0..16384) for bary_eval & scanline_x_bounds!\n");

    /* Quick interleaved FFI speedup check (base vs opt) at n = 16384 */
    size_t n = 16384;
    float *wh0 = malloc(n * sizeof(float));
    float *wh1 = malloc(n * sizeof(float));
    float *wh2 = malloc(n * sizeof(float));
    uint32_t *ins = malloc(n * sizeof(uint32_t));
    float *z = malloc(n * sizeof(float));
    float *p0 = malloc(n * sizeof(float));
    float *p1 = malloc(n * sizeof(float));
    float *p2 = malloc(n * sizeof(float));
    for (size_t i = 0; i < n; i++) {
        wh0[i] = rng_f32(0.0f, 0.5f);
        wh1[i] = rng_f32(0.0f, 0.5f);
        wh2[i] = rng_f32(1.0f, 2.0f);
    }
    double t_base = 0.0, t_opt = 0.0;
    for (int r = 0; r < 50; r++) {
        double s = now_ns();
        euc_bary_eval_base(wh0, n, wh1, n, wh2, n, 0.1f, 0.4f, 0.9f, ins, n, z, n, p0, n, p1, n, p2, n);
        t_base += now_ns() - s;
        s = now_ns();
        euc_bary_eval_opt(wh0, n, wh1, n, wh2, n, 0.1f, 0.4f, 0.9f, ins, n, z, n, p0, n, p1, n, p2, n);
        t_opt += now_ns() - s;
    }
    printf("FFI bary_eval n=16384 (50 rounds): base=%.1f us  opt=%.1f us  speedup=%.2fx\n",
           t_base / 50e3, t_opt / 50e3, t_base / t_opt);

    double e_base = 0.0, e_opt = 0.0;
    for (int r = 0; r < 50; r++) {
        double s = now_ns();
        euc_scanline_x_bounds_base(wh0, n, 12.5f, 1.25f, 42.0f, 5.0f, 0.37f, 2.13f, -1.71f, p0, n, p1, n);
        e_base += now_ns() - s;
        s = now_ns();
        euc_scanline_x_bounds_opt(wh0, n, 12.5f, 1.25f, 42.0f, 5.0f, 0.37f, 2.13f, -1.71f, p0, n, p1, n);
        e_opt += now_ns() - s;
    }
    printf("FFI scanline_x_bounds n=16384 (50 rounds): base=%.1f us  opt=%.1f us  speedup=%.2fx\n",
           e_base / 50e3, e_opt / 50e3, e_base / e_opt);

    free(wh0); free(wh1); free(wh2); free(ins); free(z); free(p0); free(p1); free(p2);
    return 0;
}
