<!-- SPDX-License-Identifier: LGPL-2.1-or-later -->
# Trilinos Rattlecage Flow Ledger (`Trilinos/rattle_opt/FLOW_LEDGER.md`)

> **Weak Copyleft Boundary (`LGPL-2.1-or-later`):** `Trilinos/packages/sacado` is licensed `LGPL-2.1-or-later` (`Intrepid2` and `Tpetra` are `BSD-3-Clause`). Keep `Trilinos/rattle_opt/` local/private by default; do not push or publish combined `Sacado`-derived Rattle binaries without explicit user approval; keep `$RATTLE_DSP` and Zokkos cleanroom.

## 1. Summary & Proof Scope
- **Target Repo:** `trilinos/Trilinos` (base `dd083695`, branch `rattle-opt`)
- **Effective License (`rattle_opt/`):** `LGPL-2.1-or-later` (`LICENSE` + `NOTICE` present in `rattle_opt/`)
- **Proved Crate:** `//trilinos_kernels:trilinos_kernels` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**, **0 duplicates**)
- **Shared Library:** `//:libtrilinos_rattle.so` (`o3 = True, whole_program = True`)
- **Formal Proof Coverage:** x86-64 Linux Rattle kernels only (C++ and Zig/Zokkos backports are empirically verified, not formally proved).

## 2. Exported C ABI Symbols & Binary Audit (`libtrilinos_rattle.so`)
- **8 exported `T` symbols:**
  - `trilinos_rattle_fad_mul_soa8_{base,opt}`
  - `trilinos_rattle_jac3x3_det_inv_{base,opt}`
  - `trilinos_rattle_mv_dot_{base,opt}`
  - `trilinos_rattle_mv_update_{base,opt}`
- **Kernel `ud2` trap count:** `0` across all 8 exported kernel functions
- **Vector codegen:** `440` `%ymm` SIMD instructions emitted (`f64x4` AVX2)
- **Duplicate lemma scan (`dup_scan.py --min 2`):** `0` duplicates
- **Axioms / postulates / `sorry`:** `0`
- **`unsafe` in `trilinos_kernels/src/`:** `0`

## 3. Formal Contracts Proved (0 Axioms)
- `fad_mul_soa8_{base,opt}`: `#![total]` termination, bounds safety, and exact length preservation for Sacado `SFad<double, 8>` SoA value + 8-lane derivative product rule (`f64x4` vectorized across `n` + scalar tail).
- `jac3x3_det_inv_{base,opt}`: `#![total]` termination, bounds safety, and exact length preservation for Intrepid2 batched 3×3 Jacobian determinant & inverse (`4`-cell `f64x4` SIMD + `store_mat9` + scalar tail).
- `mv_dot_{base,opt}`: `#![total]` termination and bounds safety for Tpetra column-major MultiVector inner product (`2×f64x4` 8-wide unrolled SIMD accumulator + tail).
- `mv_update_{base,opt}`: `#![total]` + **exact lane-for-lane IEEE-754 equivalence** (`clane_f64 y.new k ≡ add binary64 (mul binary64 alpha (lane_f64 x.now k)) (mul binary64 beta (lane_f64 y.old k))` for all `k < n * m`).

## 4. Planted-Bug Verification
- **Mutation:** Flipped `va * vx + vb * vy` to `va * vx - vb * vy` in `axpby_f64x4` (`trilinos_kernels/src/lib.rt`).
- **Verdict:** **CAUGHT RED** by `bazel test //trilinos_kernels:all` (`RattleTheorem` rejected `axpby_f64x4-returns`). Reverted cleanly → **GREEN**.

## 5. Direct C++ FFI Parity & Pinned CPU-0 Benchmarks
Hardware: AMD Ryzen 9 7900X3D (Zen 4), `taskset -c 0`, GCC 16.2.1 (`-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`), 5 warmup + 25 timed rounds.

| Kernel | Shape | `base == opt` | vs Frozen Oracle | Rattle `base` | Rattle `opt` | Speedup |
|---|---|---:|---|---:|---:|---:|
| `fad_mul_soa8` | `N=16,384, D=8` | **0 ULP** | **0 ULP** (`val fnv=acc1590581d5c85d`, `dx fnv=cd3847c457b6dc3e`) | `47.90 us` (`2.924 ns/el`) | `50.08 us` (`3.057 ns/el`) | `0.96×` |
| `jac3x3_det_inv` | `N=16,384 × 3×3` | **0 ULP** | **0 ULP** (`max\|J·J⁻¹−I\|=6.661e-16`) | `68.67 us` (`4.191 ns/cell`) | `103.96 us` (`6.345 ns/cell`) | `0.66×` |
| `mv_dot` | `65,536 × 4` | `max_rel≤1.83e-14` | `max_rel=1.827e-14` | `154.77 us` (`2.362 ns/row`) | **`35.47 us` (`0.541 ns/row`)** | **`4.36×`** |
| `mv_update (pure)` | `65,536 × 4` | **0 ULP** | **0 ULP** (`fnv=b4518458fe246466`) | `37.03 us` (`0.565 ns/row`) | `47.60 us` (`0.726 ns/row`) | `0.78×` |
| `mv_update (+cpy)` | `65,536 × 4` | **0 ULP** | **0 ULP** | `69.88 us` (`1.066 ns/row`) | `72.41 us` (`1.105 ns/row`) | `0.97×` |

*(Note: Zokkos `trilinos.zig` with Zen 4 AVX-512F achieves `2.64 ns/el` on `fadMulSoA8`, `1.99 ns/el` on `fadExpSoA8`, `2.92 ns/cell` on `jacobian3x3DetInv`, `0.483 ns/row` on `multiVectorDot`, and `0.637 ns/row` on `multiVectorUpdate`.)*
