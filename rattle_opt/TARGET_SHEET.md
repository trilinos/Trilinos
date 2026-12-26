# Trilinos Target Sheet (`rattle_opt/TARGET_SHEET.md`)

## 1. Repository & Upstream Policy

- **Upstream URL:** `https://github.com/trilinos/Trilinos.git`
- **Base Commit:** `dd083695` (`origin/develop`, grafted; `Merge pull request #16120 from cgcgcg/intrepid2Kokkos5fix`)
- **Working Branch:** `rattle-opt` (local; **keep private by default** due to `Sacado` LGPL-2.1-or-later — see License & Copyleft Boundary below)
- **PR Base Branch:** `develop` (NEVER `master`; see `CONTRIBUTING.md`)
- **DCO Sign-off:** Required on upstream commits (`Signed-off-by:` per `CONTRIBUTING.md` §"Sign-off Your Work").
- **Root License:** `BSD-3-Clause` ("unless otherwise stated by package, directory and/or file"; Copyright 2001–2024 NTESS and the Trilinos contributors).
- **Per-Package License Audit (verified 2026-12-25):**

| Path / File | Observed `SPDX-License-Identifier` | Classification |
|---|---|---|
| `LICENSE` (root default) | `BSD-3-Clause` | Permissive |
| `packages/sacado/LICENSE` | **`LGPL-2.1-or-later`** | **Weak copyleft (NOT BSD-3-Clause!)** |
| `packages/sacado/src/Sacado_Fad_SFad.hpp` | **`LGPL-2.1-or-later`** | **Weak copyleft** |
| `packages/sacado/src/Sacado_Fad_SFad_tmpl.hpp` | **`LGPL-2.1-or-later`** | **Weak copyleft** |
| `packages/sacado/src/Sacado_Fad_Ops.hpp` | **`LGPL-2.1-or-later`** | **Weak copyleft** |
| `packages/sacado/src/Sacado_Fad_GeneralFad.hpp` | **`LGPL-2.1-or-later`** | **Weak copyleft** |
| `packages/sacado/src/Sacado_Fad_StaticFixedStorage.hpp` | **`LGPL-2.1-or-later`** | **Weak copyleft** |
| `packages/intrepid2/LICENSE` | `BSD-3-Clause` | Permissive |
| `packages/intrepid2/src/Cell/Intrepid2_CellToolsDefJacobian.hpp` | `BSD-3-Clause` | Permissive |
| `packages/intrepid2/src/Shared/Intrepid2_Kernels.hpp` | `BSD-3-Clause` | Permissive |
| `packages/tpetra/LICENSE` | `BSD-3-Clause` | Permissive |
| `packages/tpetra/core/src/Tpetra_MultiVector_def.hpp` | `BSD-3-Clause` | Permissive |
| `packages/tpetra/core/src/Tpetra_Details_lclDot.hpp` | `BSD-3-Clause` | Permissive |
| `packages/stokhos/LICENSE` | `BSD-3-Clause` | Permissive |

### License & Copyleft Boundary (mandatory per `rattlecage-copyleft`)

- **Effective license of scoped packages:** **Mixed** — `Intrepid2`, `Tpetra`, and `Stokhos` are `BSD-3-Clause` (permissive); **`Sacado` is `LGPL-2.1-or-later` (weak copyleft)**.
- **Effective `rattle_opt/` license:** Any `base/` model, spec, constant, or FFI harness derived from `Sacado` inherits **`LGPL-2.1-or-later`** (never MIT or Apache-2.0). `Intrepid2`/`Tpetra`-only artifacts remain `BSD-3-Clause`.
- **Distribution & branch rule:** Keep the `rattle-opt` branch **local/private by default**. Do NOT push `rattle-opt` or publish combined binaries linking `LGPL-2.1-or-later` Sacado-derived code with Apache-2.0 `@rattle` without explicit user approval. Before writing any Sacado-derived `.rt`/`.antt` files, add `rattle_opt/LICENSE` and `rattle_opt/NOTICE` per `$RATTLE_DSP/docs/dsp/LICENSING.md` §3.
- **Strict cleanroom barrier:**
  `No code, specs, constants, or test vectors from this fork may be copied into $RATTLE_DSP/proofs/dsp_core/.`
  `dsp_core promotion blocked in this session; cleanroom math-only restatement required.`
- **Upstream PR hygiene:** Never leak `rattle_opt/`, `.rt`, `.antt`, `MODULE.bazel`, or `BUILD.bazel` into any upstream PR branch.
- **Optional copyleft flags:** None required for these kernels; do not enable external GPL BLAS/FFTW libs in verification builds.

- **Coding Conventions:**
  - `Sacado`: `CamelCase` classes/macros, `expr.val()` / `expr.dx(i)` / `expr.fastAccessDx(i)`, `SACADO_INLINE_FUNCTION`.
  - `Intrepid2`: `ordinal_type`, `KOKKOS_INLINE_FUNCTION`, `Kokkos::DynRankView`, `RealSpaceTools` / `Kernels::Serial`.
  - `Tpetra`: `LocalOrdinal`, `GlobalOrdinal`, `Scalar`, `KokkosBlas::dot` / `KokkosBlas::axpby` / `KokkosBlas::update`, `Access::ReadOnly` / `Access::ReadWrite`.
- **CI / Testing:** Trilinos uses GitHub Actions (`ci.yml`, `AT2.yml`, `pre_commit_run.yml`, `codeql.yml`, etc.) and CDash; local-first verification applies for this workspace.
- **Work in Flight (shallow grafted clone at `dd083695`):**
  - `dd083695` merged PR `#16120` (`intrepid2Kokkos5fix`). Remote PR list not queried in this offline step; check `gh pr list --repo trilinos/Trilinos --state open` before opening any upstream PR.

## 2. Intended Execution Environments & Build Matrix

| Target / Preset | Hot-Path Backend | Compiler / Arch | Default FP Contraction | Stack Constraints | Verification Method |
|---|---|---|---|---|---|
| Linux x86-64 GCC Release (Baseline Oracle) | Standalone C++20 scalar/auto-vec matching Trilinos formulas | GCC 16.2.1 (`-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`) | `-ffp-contract=off` (strict 0-ULP oracle) | 8 MB thread stack; inner kernels < 4 KB | **Native (run + pinned CPU-0 bench, AMD Ryzen 9 7900X3D)** |
| Linux x86-64 Rattle FFI | Proved `rattle_opt` kernels (`-O3`, AVX2/FMA/AVX-512) | Rattle + AnTT (`x86_64-linux`) | Explicit `mul`/`add`/`mul_add` | Flat stack, 0 spills in inner loops | **Native (run + pinned CPU-0 bench)** |
| Linux x86-64 Full Trilinos Build | Serial / OpenMP + Kokkos + KokkosKernels (`Tpetra::MV`) | GCC 16.2.1 (`-O3 -march=znver4`) | Compiler default vs `-ffp-contract=off` | 8 MB thread stack | **Not built in Step 1** (CMake-generated `Sacado_config.h` / KokkosKernels required) |
| ARM64 Linux (Emulated) | Native C++ / Zig (`aarch64-linux-musl`) | `zig c++` + `qemu-aarch64-static` | Default ON vs `-ffp-contract=off` | 8 MB | **Planned Step 4 (correctness only; no timing)** |
| Apple Silicon macOS | Native C++ / Accelerate BLAS (`Tpetra`) | Apple Clang | `-ffp-contract=on` | 8 MB main / 512 KB worker | **Not tested in Step 1** |

## 3. Configuration Options

| Option | Default | Effect on Output | Effect on Speed / Memory | Upstream Tests |
|---|---|---|---|---|
| `SFad<double, 8>` static derivative length `Num` | Compile-time `8` | Fixed 8-derivative AD tuple (`val` + `dx[0..7]`) | Stack-allocated, zero heap overhead; SoA vs AoS changes SIMD lane locality | `packages/sacado/test/` |
| `HAVE_SACADO_KOKKOS` | ON in Kokkos builds | Enables Kokkos atomic/error includes & `View` specializations | Contiguous / strided SFad `View` layout | Sacado Kokkos unit tests |
| `Intrepid2` `variationTypes[D1_DIM]` | `BLOCK_PLUS_DIAGONAL` or general `RealSpaceTools` | Selects `CellToolsDefJacobian.hpp` inline `det3`/cofactor vs `Kernels::Serial::inverse` | Eliminates rank dispatch inside element loop | `packages/intrepid2/unit-test/` |
| `Intrepid2` Kokkos View layout (`LayoutLeft` vs `LayoutRight`) | `LayoutLeft` (device) / `LayoutRight` (host) | **See §5 note on `CellToolsDefJacobian.hpp` `invData` column-major ordering** | Stride-1 vs stride-3 inner accesses | `Intrepid2` CellTools tests |
| `Tpetra` `isConstantStride()` | `true` for contiguous MVs | Dispatches directly to `KokkosBlas::dot` / `KokkosBlas::axpby` | Avoids per-column subview loop | `packages/tpetra/core/test/MultiVector/` |
| FP contraction (`-ffp-contract=off` vs `fast`/`on`) | Compiler default | `-ffp-contract=off` guarantees 0-ULP oracle reproducibility | FMA contraction changes rounding by ≤ 0.5–1 ULP and improves throughput | Audited explicitly |

## 4. Shipped-Build Impact Truth Table

| Subsystem / File | Kernel in Scope | Executed in Default Trilinos Host Build? | Bypassed When |
|---|---|---|---|
| `packages/sacado/src/Sacado_Fad_Ops.hpp` (`MultiplicationOp`, `ExpOp`) | `fad_mul`, `fad_exp` (`SFad<double, 8>`, SoA & AoS) | **YES** (all forward-mode AD expression templates) | Analytic hand-coded Jacobians |
| `packages/intrepid2/src/Cell/Intrepid2_CellToolsDefJacobian.hpp` (`det2`, `det3`, 3×3 inv) | Batched 3×3 `det(J)`, `J^{-1}` (`f64`) | **YES** (`BLOCK_PLUS_DIAGONAL` 3D cells) | Non-3D cells, `CONSTANT` variation |
| `packages/intrepid2/src/Shared/Intrepid2_Kernels.hpp` (`determinant`, `inverse`) | 3×3 `det(J)`, `J^{-1}` (`f64`) | **YES** (serial per-cell 3×3 fallback & `RealSpaceTools`) | Higher-dim (`> 3`) or non-square Jacobians |
| `packages/tpetra/core/src/Tpetra_MultiVector_def.hpp` (`dot`, `update`) | `MultiVector` `dot`, `axpby` (`N=65536, M=4, f64`) | **YES** (delegates to `KokkosBlas::dot` / `KokkosBlas::axpby`) | External TPL BLAS when KokkosKernels TPL enabled |

## 5. Numerical & Cross-Backend API Contract

- **Dual References:**
  1. **Previous/Shipped Oracle (`oracle/gen_oracle.cpp`):** Strict IEEE-754 `double`, compiled with `g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`, matching unmodified Trilinos formulas line-for-line. (Note: `Sacado_Fad_SFad.hpp` requires CMake-generated `Sacado_config.h` and `Kokkos_Macros.hpp`, so standalone inclusion is unavailable without configuring Trilinos; formula parity is verified directly against `Sacado_Fad_Ops.hpp` lines 144–149 and 761–769.)
  2. **Independent Algebraic / Accuracy Check:**
     - Sacado SoA ≡ AoS bit-exact (`0` bit diffs at `-ffp-contract=off`).
     - Intrepid2 `J * J^{-1} = I` with `max_abs < 1e-13` across all `N = 16384` well-conditioned 3×3 matrices.
     - Tpetra `MultiVector` `dot` & `axpby` verified against sequential IEEE-754 column sums.
- **Regimes:**
  - **Kernel 1 — Sacado `SFad<double, 8>` (`N = 16384`, `D = 8`):**
    - `fad_mul`: `val = a*b`; `dx[k] = a*db[k] + da[k]*b` (Regime B: **0 ULP** at `-ffp-contract=off`; note explicit FMA variant is Regime C ≤ 1 ULP).
    - `fad_exp`: `val = std::exp(a)`; `dx[k] = val * da[k]` (Regime B: **0 ULP** against matching `libm` `exp`, Regime C ≤ 1 ULP for vectorized `exp`).
  - **Kernel 2 — Intrepid2 3×3 Jacobian `det` & `inv` (`N = 16384`, `f64`):**
    - `det3(a..i) = a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)` (exact `Intrepid2_CellToolsDefJacobian.hpp` lines 208–218).
    - **Storage note:** `oracle/gen_oracle.cpp` uses row-major `J[r*3+c]` and row-major `inv[r*3+c]` matching `Intrepid2_Kernels::Serial::inverse` (lines 182–209, unambiguous 2D `inv(r, c)`). Note that `Intrepid2_CellToolsDefJacobian.hpp` lines 536–573 (`BLOCK_PLUS_DIAGONAL`) writes cofactors into `invData(0..2)` = column 0, `invData(3..5)` = column 1, `invData(6..8)` = column 2 (column-major layout matching Kokkos `LayoutLeft`). Backports must preserve the exact layout convention of the function they patch.
    - Regime B: **0 ULP** at `-ffp-contract=off`; Regime C: ≤ 2–4 ULP if using FMA or reciprocal-mul `inv_det = 1.0 / det` instead of `/ det`.
  - **Kernel 3 — Tpetra `MultiVector` `dot` & `update` (`N = 65536`, `M = 4`, `f64`, column-major `col*N + row`):**
    - `update` (`axpby`, `alpha = 1.3`, `beta = -0.7`): `y[j,i] = alpha * x[j,i] + beta * y[j,i]` (Regime B: **0 ULP** at `-ffp-contract=off`; Regime C: ≤ 1 ULP with FMA).
    - `dot`: `dots[j] = sum_{i=0}^{N-1} x[j,i] * y[j,i]` (sequential accumulator in oracle; vectorized/tree reduction in opt is Regime C, bounded by standard floating-point summation error `~N*eps` / relative `< 1e-12`).

## 6. Stack Frame Budget

- Hard fail: any function frame growing by `> 32 KB`, or wrapper frame `> 4 KB`.
- Warn: any function frame growing by `> 8 KB`.
- All three kernels operate on caller-provided buffers with `O(1)` register/stack scratch (`SFad<double, 8>` = 72 bytes, 3×3 matrix = 72 bytes, 4-col dot accumulators = 32 bytes).
- Audit via `g++ -O3 -std=c++20 -march=znver4 -fstack-usage` in Step 4 for every modified/added unit.

## 7. Role of Rattle on Each Target

- **x86-64 Linux:** Proved Rattle kernels (`base` and `opt`) compiled in `rattle_opt/` (local/private due to `Sacado` `LGPL-2.1-or-later`), serving as verified reference and SIMD ceiling via C++ FFI.
- **ARM64 / macOS / Upstream Trilinos:** Native C++ patches (under `LGPL-2.1-or-later` for `Sacado`, `BSD-3-Clause` for `Intrepid2`/`Tpetra`/`Stokhos`) with zero Rattle dependencies.
