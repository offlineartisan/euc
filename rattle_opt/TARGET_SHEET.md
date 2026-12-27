# Target Sheet: `zesterer/euc`

## Integration & Policy Rules
- **Upstream repository:** `https://github.com/zesterer/euc`
- **Base branch:** `master` (commit `e8f7aee`)
- **License (repo root):** `Apache-2.0 AND MIT` (`Cargo.toml`, `LICENSE-APACHE`, `LICENSE-MIT`, `README.md`)
- **License (target file `src/rasterizer/triangles.rs`):** Inherits root `Apache-2.0 AND MIT` (no per-file header overriding license)
- **CLA / DCO:** None detected; no `CONTRIBUTING.md`, `AGENTS.md`, or `CLAUDE.md` present
- **AI policy:** None stated in repository
- **PR template:** None present in `.github/`
- **Open overlapping PRs:** 0 open PRs as of 2026-12-27 (`gh pr list --repo zesterer/euc --state open`)
- **CI (`.github/workflows/rust.yml`):** `cargo build --verbose` and `cargo test --verbose` on `ubuntu-latest` (installs `libxkbcommon-x11-dev`)
- **Formatter / linter:** `rustfmt 1.12.0-stable`, `clippy 0.1.101`
- **Existing tests:** `cargo test --lib -j2` passes with `0 passed; 0 failed` (no unit tests in lib target yet)
- **Existing warnings:** Deprecated `core::f32::EPSILON` at `src/rasterizer/triangles.rs:93`

## Execution Targets & Backends
- **Target language:** Rust (edition 2021, `#![no_std]` compatible)
- **Toolchain:** `rustc 1.101.0`, `cargo 1.101.0`
- **Host CPU:** AMD Ryzen 9 7900X3D (x86-64 Linux, AVX2 + FMA + AVX-512)
- **Feature configurations:**
  - Default: `default = ["image", "par"]` (multi-threaded via `std::thread::scope` and `available_parallelism()`)
  - Single-threaded: `--no-default-features --features image`
  - `no_std`: `--no-default-features --features micromath`
- **FP contraction:** Rust `rustc` on x86-64 emits unfused IEEE-754 SSE2 `mulss`/`addss`/`subss`/`divss` by default (no `-C target-cpu=native` or implicit FMA contraction)

## Target Function & Shipped Callers
- **Target file:** `src/rasterizer/triangles.rs:15-306`
- **Target symbol:** `<Triangles as Rasterizer>::rasterize` and inner `rasterize::<V, B, NO_VERTS_CLIPPED>` (lines 203-304)
- **Shipped callers:** `Pipeline::render()` -> `render_par()` / `render_seq()` -> `render_inner()` -> `Triangles::rasterize()` (`src/pipeline.rs:248-614`)
- **Separate upstream defect noted (out of scope for this perf PR):** `src/sampler/linear.rs:33-40` uses `x.fract()` / `y.fract()` directly on UV inputs, producing negative texture indices and weights for negative UVs (should be tracked separately).

## Numerical Contract
- **Regime B** (exact IEEE-754 binary32 operation order for the proved Rattle kernels, with NaN-payload canonicalization via `canonicalize`)
- For the native Rust backport:
  - Hoist loop-invariant `extent` check, edge inverse slopes (`inv_ca`, `inv_ba`, `inv_cb`), and screen clamp float bounds out of the scanline `y` loop.
  - Replace finite-difference barycentric derivatives `weights_at([1000.0, 0.0]) * (1.0 / 1000.0)` with exact columns of `coords_to_weights` (eliminates 33 muls + 24 add/subs per triangle and removes catastrophic cancellation from the 1000x finite difference).
  - Avoid recomputing `w_hom` and `w_unbalanced` inside `get_v_data` when `(px, py)` matches the current pixel center `(x as f32, y as f32)` (the `msaa_level == 0` fast path in `src/pipeline.rs:542`).
  - Hoist `verts_z = [verts_hom[0][2], verts_hom[1][2], verts_hom[2][2]]` out of the inner pixel loop.
  - Keep `no_std` + `micromath` compatibility.
  - Verify parity against unmodified upstream AND against an independent `f64` reference across rendered frames (including teapot shadow/color, large perspective triangles, `Unit` tris, MSAA, negative/clipped coordinates, and degenerate triangles).

## Verification Coverage
- **Native x86-64 Linux:** `cargo test`, `cargo clippy`, `cargo fmt --check`, `cargo check --no-default-features --features micromath`, pinned CPU-0 (`taskset -c 0`) benchmarks, Bazel Rattle proofs (`//base:... //opt:...`) + `libeuc_rattle.so` FFI bridge parity & planted-bug checks.
- **Other architectures (ARM64, WASM):** Not tested.
