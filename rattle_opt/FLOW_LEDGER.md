# Flow Ledger: `zesterer/euc`

## Step 1: Audit, Policy & Baseline
- **Repo / Base:** `zesterer/euc` (`master` @ `e8f7aee`)
- **License (root + target file):** `Apache-2.0 AND MIT` (permissive; `rattle-opt` may be pushed after sanitization)
- **CLA / DCO / AI policy:** None detected (no `CONTRIBUTING.md`, `AGENTS.md`, `CLAUDE.md`, or PR template)
- **Open overlapping PRs:** 0 open PRs
- **Toolchain:** `rustc 1.101.0`, `cargo 1.101.0`, `clippy 0.1.101`, `rustfmt 1.12.0-stable`
- **Host CPU:** AMD Ryzen 9 7900X3D (x86-64 Linux, AVX2 + FMA + AVX-512)
- **Existing tests:** `cargo test --lib -j2` -> `0 passed; 0 failed` (1 deprecation warning: `core::f32::EPSILON` at `src/rasterizer/triangles.rs:93`)
- **`no_std` check:** `cargo check --no-default-features --features micromath -j2` -> clean (1 deprecation warning)
- **Separate bug noted (out of scope for perf PR):** `src/sampler/linear.rs:33-40` uses `x.fract()`/`y.fract()` directly on UV inputs (negative coordinates/weights on negative UVs).

## Step 2: Portable Rattle Proofs & FFI Bridge
- **Crates:**
  - `//base:euc_base` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, 0 axioms, 0 `unsafe`)
    - Exact ℚ algebraic lemmas (0 axioms): `w_hom_col_exact_q`, `bary_linear_step_q`, `bary_sum_unity_q`, `bary_depth_linear_q`, `lerp_slope_q`
    - Scalar Regime B kernels: `bary_eval_f32_scalar`, `bary_eval_batch_base`, `scanline_x_bounds_f32_scalar`, `scanline_x_bounds_batch_base` (reusing `dsp_core::{add32, sub32, mul32, div32, dot3_fma32}`, `Geom::{robust_min_spec, robust_max_spec}`, `Lanes::{clane_f32, lane_f32, zero32}`, `Canon::canon`)
  - `//opt:euc_opt` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, 0 axioms, 0 `unsafe`)
    - AVX2 `f32x8` Regime B kernels proved 0-ULP (canonical NaN) against `euc_base`: `bary_eval_batch_opt`, `scanline_x_bounds_batch_opt` (reusing `dsp_core::{dot3_fma_f32x8, load_f32x8, store_f32x8, store_u32x8}`, `SimdLanes`, `IntSimdLanes`)
  - `//:euc_bridge` & `//:libeuc_rattle.so` (`#[unsafe(no_mangle)] pub extern "C" fn` exports: `euc_bary_eval_{base,opt}`, `euc_scanline_x_bounds_{base,opt}`)
- **Verification results:**
  - `bazel test --disk_cache="$HOME/.cache/rattle-bazel-disk-cache" --jobs=2 --nocache_test_results //base/... //opt/...` -> `2 tests pass` (`//base:euc_base_test PASSED`, `//opt:euc_opt_test PASSED`)
  - `bazel build --disk_cache="$HOME/.cache/rattle-bazel-disk-cache" --jobs=2 //:euc_bridge //:libeuc_rattle.so` -> `Build completed successfully` (132K `.so`)
  - `dup_scan.py --min 2 --extra rattle_opt` -> `0` duplicates of `dsp_core`
  - **Planted-bug check #1:** Changed `(wh2 - wh0) - wh1` to `(wh2 + wh0) - wh1` in `opt/src/lib.rt` -> `//opt:euc_opt_test FAILED TO BUILD` (refused)
  - **Planted-bug check #2:** Changed `pw0 = wh0 * inv_w` to `pw0 = wh1 * inv_w` in `opt/src/lib.rt` -> `//opt:euc_opt_test FAILED TO BUILD` (refused)
  - **Codegen audit (`objdump -d libeuc_rattle.so`):** `euc_opt::bary_eval_batch_opt` has 93 `ymm`/`vfmadd`/`vcmp`/`vdiv` ops; `euc_opt::scanline_x_bounds_batch_opt` has 110 `ymm`/`vfmadd`/`vcmp`/`vmin`/`vmax` ops; only 2 `ud2` instructions exist in cold `_overflow`/`_panic` stubs (0 in hot loops).
  - **Direct FFI parity (`test_rattle_ffi.c`, `-O3 -fno-fast-math -ffp-contract=off`):** PASS, 0 ULP (canonical NaN) across sizes `0, 1, 7, 8, 9, 15, 16, 17, 64, 1025, 16384` including `-0.0`, `wh2=0`, `NaN`, `Inf`, and exact `y == b[1]` tie.

## Step 3: Native Backport Exploration (In-Process Interleaved, Pinned CPU-0)
- `compare` (`orig` vs `v3` vs `f64` ref):
  - Confirmed `orig_vs_f64` = 12 (640x480), 21 (1024x800), 24 (teapot 640x480), 29 (teapot 1024x800).
  - Confirmed exact `coords_to_weights` columns + exact `w_row` + exact `w2`/`z` gave `v3_vs_f64` = 19 (teapot 640x480) and 17 (teapot 1024x800) — **closer to `f64` than upstream**!
- `compare_v4` (`orig` vs `v4` half-space span clipper):
  - `large_640x480`: `23.026 ms` -> `13.326 ms` (`1.569x` paired median, `diff=9`)
  - `large_1024x800`: `79.312 ms` -> `50.750 ms` (`1.433x` paired median, `diff=18`)
  - Small teapot triangles regressed under unconditional `inv_dw` divisions (`0.43x`), so the production patch keeps the fast full-bbox path (zero extra divisions!) for `area < 128` and uses the hoisted `inv_dw` half-space span clipper only for `area >= 128`.
- **Final production patch measurements:** To be appended after Step 3 verification.

## Final Production Backport (`perf/triangle-rasterizer-loop` @ `20d3ba2`)
- **Changed file:** `src/rasterizer/triangles.rs` only (zero `rattle_opt/` leakage, `#![no_std]` + `micromath` compatible, 0 new warnings).
- **Changes:**
  - Replaced `weights_at([1000.0, 0.0]) * (1.0 / 1000.0)` finite-difference derivatives with exact columns of `coords_to_weights`.
  - Split scanline rasterization into 3 area tiers: `<128` (full bbox, `row_w` stepping, zero extra divisions), `128..1024` (vertex-Y-sorted scanline bounds with hoisted edge slopes), and `>=1024` (hoisted `inv_dw0/1/2` half-space `clip_edge_span` + exact boundary shrink + branchless interior loop with linear `z = z_s + dz_dx * i`).
  - Reused `(w_hom, w_unbalanced)` inside `get_v_data` when `(px, py) == (x as f32, y as f32)` (the `msaa_level == 0` path in `src/pipeline.rs:542`).
  - Removed dead helpers `mat3_mul_vec3` and `lerp`; added 5 deterministic unit tests (all pass under default `par` and `--no-default-features --features image`).
- **Pre-existing upstream bugs noted (out of scope):**
  - `src/pipeline.rs:329-330`: `needed_threads = (tgt_size[1] / group_rows).min(threads)` evaluates to `0` on small buffers (e.g. `64x64`), silently skipping rendering under default `par` feature.
  - `src/sampler/linear.rs:33-40`: uses `x.fract()`/`y.fract()` directly on UV inputs (negative indices/weights for negative UVs).
- **Final paired interleaved benchmarks (unmodified `upstream/master` vs `20d3ba2`, single-threaded `--no-default-features --features image`, `rustc 1.101.0`, `opt-level=3`, AMD Ryzen 9 7900X3D, 21-25 rounds):**
  - **CPU-10 (uncontended):**
    - `flat_unit_640x480`: `12.160 ms -> 9.060 ms` (`1.353x`, q25=`1.300x` q75=`1.395x`), `color_diff=0/307200`
    - `large_tris_640x480`: `10.024 ms -> 7.082 ms` (`1.303x`, q25=`1.259x` q75=`1.441x`), `color_diff=5/307200 (max_ch=1)`
    - `large_tris_1024x800`: `37.944 ms -> 29.330 ms` (`1.264x`, q25=`1.238x` q75=`1.292x`), `color_diff=23/819200 (max_ch=255)`
    - `small_4096_640x480`: `2.213 ms -> 1.921 ms` (`1.160x`, q25=`1.046x` q75=`1.195x`), `color_diff=1432/307200 (max_ch=226)`
    - `teapot_shadow_512x512`: `0.997 ms -> 0.976 ms` (`1.029x`, q25=`1.003x` q75=`1.045x`)
    - `teapot_full_640x480`: `6.843 ms -> 6.686 ms` (`0.998x`, q25=`0.971x` q75=`1.038x`)
  - **CPU-0 (under concurrent load avg ~20):**
    - `flat_unit_640x480`: `43.575 ms -> 39.015 ms` (`1.207x`)
    - `large_tris_640x480`: `36.159 ms -> 31.697 ms` (`1.222x`)
    - `large_tris_1024x800`: `102.178 ms -> 70.975 ms` (`1.246x`)
    - `small_4096_640x480`: `14.389 ms -> 10.424 ms` (`1.016x`)
    - `teapot_shadow_512x512`: `5.034 ms -> 7.032 ms` (`0.609x`, q25=`0.090x` q75=`8.580x` contention noise)
    - `teapot_full_640x480`: `30.520 ms -> 30.862 ms` (`1.105x`)
- **Native verification:**
  - `cargo test --lib -j2`: 5 passed, 0 failed
  - `cargo test --no-default-features --features image --lib -j2`: 5 passed, 0 failed
  - `cargo check --no-default-features --features micromath -j2`: clean (1 pre-existing deprecation warning)
  - `cargo clippy --lib -j2`: 0 new warnings in `src/rasterizer/triangles.rs`
  - `cargo fmt --check`: clean
  - Planted-bug checks: 3/3 refused (`clip_edge_span` sign flip, dropped `dz_dx`, swapped `coords_to_weights` column)
