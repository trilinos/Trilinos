<!-- SPDX-License-Identifier: LGPL-2.1-or-later -->
# Trilinos Rattlecage Flow Ledger (`Trilinos/rattle_opt/FLOW_LEDGER.md`)

> **Weak Copyleft Boundary (`LGPL-2.1-or-later`):** `Trilinos/packages/sacado` is licensed `LGPL-2.1-or-later` (`Intrepid2` and `Tpetra` are `BSD-3-Clause`). Keep `Trilinos/rattle_opt/` local/private by default; do not push or publish combined `Sacado`-derived Rattle binaries without explicit user approval; keep `$RATTLE_DSP` and Zokkos cleanroom. `Trilinos/rattle_opt/` is a **one-way consumer** of MIT `@rattle_dsp_proofs//dsp_core` and `@rattle_dsp_proofs//math_f64` (commit `2bf953f98`).

## 1. Summary & Proof Scope
- **Target Repo:** `trilinos/Trilinos` (base `dd083695`, branch `rattle-opt`)
- **Effective License (`rattle_opt/`):** `LGPL-2.1-or-later` (`LICENSE` + `NOTICE` present in `rattle_opt/`)
- **Proved Crate:** `//trilinos_kernels:trilinos_kernels` (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**, **0 duplicates**)
- **Shared Library:** `//:libtrilinos_rattle.so` (`o3 = True, whole_program = True`)
- **One-Way MIT Upstream Dependencies:** `@rattle_dsp_proofs//dsp_core` (`add64`, `sub64`, `mul64`, `div64`, `neg64`, `load_f64x4`, `store_f64x4`, `zero64`, `lane_f64`, `clane_f64`, `Near`/`Estimate`) and `@rattle_dsp_proofs//math_f64` (`exp_f64_scalar`, `exp_f64_batch_floor`, `exp64_spec`).
- **Formal Proof Coverage:** x86-64 Linux Rattle kernels only (C++ and Zig/Zokkos backports are empirically verified, not formally proved).

## 2. Exported C ABI Symbols & Binary Audit (`libtrilinos_rattle.so`)
- **10 exported `T` symbols:**
  - `trilinos_rattle_fad_mul_soa8_{base,opt}`
  - `trilinos_rattle_fad_exp_soa8_{base,opt}`
  - `trilinos_rattle_jac3x3_det_inv_{base,opt}`
  - `trilinos_rattle_mv_dot_{base,opt}`
  - `trilinos_rattle_mv_update_{base,opt}`
- **Kernel `ud2` trap count:** `0` across all 10 exported kernel functions
- **Vector codegen:** `1078` `%ymm` SIMD instructions emitted (`f64x4` AVX2+FMA)
- **Duplicate lemma scan (`dup_scan.py --min 2 --extra "$PWD"`):** `0` duplicates (deduplicated local `load_f64x4`, `store_f64x4`, `zero_f64` -> `dsp_core`)
- **Axioms / postulates / `sorry`:** `0`
- **`unsafe` in `trilinos_kernels/src/`:** `0`

## 3. Formal Contracts, Algebraic Theorems & Regime C Error Bounds Proved (0 Axioms)

### Exact IEEE-754 binary64 Functional Contracts (`trilinos_kernels/specs/Lib.antt` + `trilinos_kernels/src/lib.rt`)
- **`fad_mul_soa8_{base,opt}`:** `#![total]` + **exact lane-for-lane IEEE-754 equivalence** across `o_val[j] ≡ fad_mul_val_spec` (`j < n`) and all 8 derivative planes `o_dx[k*n + j] ≡ fad_mul_dx_spec` (`k < 8, j < n`) for both scalar `base` and `f64x4` SIMD + scalar tail `opt` (`fad_mul_val_f64x4`, `fad_mul_dx_f64x4`).
- **`fad_exp_soa8_{base,opt}`:** `#![total]` + **exact lane-for-lane IEEE-754 equivalence (0-ULP scalar ≡ AVX2+FMA SIMD)** across `o_val[j] ≡ fad_exp_val_spec` (`exp64_spec`) and all 8 derivative planes `o_dx[k*n + j] ≡ fad_exp_dx_spec` (`mul binary64 (exp64_spec a) da`), with `base` using `math_f64::exp_f64_scalar` + scalar `mul64` and `opt` calling `math_f64::exp_f64_batch_floor` + `f64x4` SIMD `fad_mul_val_f64x4` + scalar tail.
- **`jac3x3_det_inv_{base,opt}`:** `#![total]` + **exact lane-for-lane IEEE-754 equivalence** for `dets[c] ≡ jac_det_at` (`det3_spec`) and all 9 inverse entries `invs[c*9 + k] ≡ jac_inv_at` (`inv3_entry_spec`, `k < 9`) for all `c < n`, across both scalar `base` (`jac3x3_one`) and 4-cell `f64x4` SIMD + gather/scatter + scalar tail `opt` (`gather4_stride9`, `det3_f64x4`, `sub_mul_div_f64x4`, `neg_mul_add_div_f64x4`, `scatter4_mat9`).
- **`mv_dot_{base,opt}`:** `#![total]` + **exact IEEE-754 accumulator functional specs** per column `j < m`:
  - `mv_dot_base`: `clane_f64 dots.new j ≡ mv_dot_base_spec x.now y.now (j * n) n` (`dot_stride_acc` sequential accumulator).
  - `mv_dot_opt`: `clane_f64 dots.new j ≡ mv_dot_opt_spec x.now y.now (j * n) n` (exact `2×f64x4` 8-wide unrolled SIMD accumulators `dot_step_f64x4` + horizontal reduction `hsum_f64x4` + scalar tail).
- **`mv_update_{base,opt}`:** `#![total]` + **exact lane-for-lane IEEE-754 equivalence** (`clane_f64 y.new k ≡ mv_axpby_spec alpha (lane_f64 x.now k) beta (lane_f64 y.old k)` for all `k < n * m`).

### Exact `ℚ` Algebraic Theorems (`trilinos_kernels/lemmas/Algebra.antt`, 0 Axioms)
- **Intrepid2 3×3 Jacobian (`jac3x3_mul_adj_eq_det_I_q`, `jac3x3_mul_inv_eq_I_q`):**
  - `jac3x3_mul_adj_eq_det_I_q`: For all `m00..m22 ∈ ℚ`, all 9 entries of `J · adj(J)` equal `det(J) · I₃` (3 diagonals `≡ det3_q`, 6 off-diagonals `≡ 𝟘`, proved via `ring`).
  - `jac3x3_mul_inv_eq_I_q`: Whenever `¬ (det3_q m00..m22 ≡ 𝟘)`, all 9 entries of `J · (adj(J) / det(J))` equal `I₃` (3 diagonals `≡ 𝟙` via `mul-inv`, 6 off-diagonals `≡ 𝟘`).
- **Sacado Dual-Number Ring Laws (`fad_mul_leibniz_q`, `fad_mul_comm_{val,dx}_q`, `fad_mul_assoc_{val,dx}_q`, `fad_mul_unit_r_q`, `fad_mul_distrib_l_dx_q`):**
  - `fad_mul_leibniz_q`: Exact dual-number / first-order Taylor expansion `(a + da·ε)(b + db·ε) ≡ (a·b) + (a·db + da·b)·ε + (da·db)·ε²` over `ℚ`.
  - Commutativity, associativity, right unit `(1, 0)`, and left distributivity of `(a, da) * (b, db) = (a·b, a·db + da·b)` over `ℚ`.
- **Tpetra SIMD Dot Equivalence (`dot_simd4_eq_dot_q`, `mv_dot_opt_eq_base_q`):**
  - `dot_simd4_eq_dot_q`: Exact 4-way SIMD dot product (4 stride-4 lane accumulators + horizontal reduction + scalar tail) `≡ dot_q` over `ℚ` for all `col, n : ℕ`.
  - `mv_dot_opt_eq_base_q`: Exact 2×4-way (8-wide unrolled) SIMD dot product matching `mv_dot_opt_spec` `≡ dot_q` over `ℚ` for all `col, n : ℕ`.

### Regime C `ℝ` Forward Error Bounds (`trilinos_kernels/lemmas/Algebra.antt`, `Near`/`Estimate`, 0 Axioms)
- **`det2_near` & `det2_canon_near`:** For finite `a, b, c, d` with `|a|, |b|, |c|, |d| ≤ s` and `tiny ≤ s²`, `2·s² ≤ huge`, proves `Near (whole 2 * (s * s)) (whole 4 * ulp binary64 * (s * s)) (det2_spec a b c d) (real a * real d - real b * real c)` (and bridges through `canonicalize` via `Near-of-canon`).
- **`fad_mul_dx_near` & `fad_mul_dx_canon_near`:** For finite `a, da, b, db` with `|a| ≤ s_a`, `|da| ≤ s_da`, `|b| ≤ s_b`, `|db| ≤ s_db` and `tiny ≤ s_a·s_db`, `tiny ≤ s_da·s_b`, `s_a·s_db + s_da·s_b ≤ huge`, proves `Near (s_a * s_db + s_da * s_b) (whole 2 * ulp binary64 * (s_a * s_db + s_da * s_b)) (fad_mul_dx_spec a da b db) (real a * real db + real da * real b)` (and bridges through `canonicalize` via `Near-of-canon`).

## 4. Planted-Bug Verification
- **Mutation 1 (`jac3x3_det_inv_opt`, semantic cofactor swap in `i3`):** Swapped `m10` and `m20` in `i3 = neg_mul_add_div_f64x4(m20, m22, m10, m12, det)` (`trilinos_kernels/src/lib.rt`).
  - **Verdict:** **CAUGHT RED** by `bazel test //trilinos_kernels:all` (`RattleTheorem` rejected `jac3x3_det_inv_opt-jac_opt_simd-preserved` at `clane_f64 ... (c * 9 + 3) ≡ jac_inv_at ... c 3` with an explicit countermodel). Reverted cleanly → **GREEN**.
- **Mutation 2 (`fad_mul_soa8_opt`, sign flip in `fad_mul_dx_f64x4`):** Flipped `va * vbdx + vadx * vb` to `va * vbdx - vadx * vb` (`trilinos_kernels/src/lib.rt`).
  - **Verdict:** **CAUGHT RED** by `bazel test //trilinos_kernels:all` (`RattleTheorem` rejected `fad_mul_dx_f64x4-returns`). Reverted cleanly → **GREEN**.
- **Mutation 3 (earlier baseline, `axpby_f64x4`):** Flipped `va * vx + vb * vy` to `va * vx - vb * vy` → **CAUGHT RED** on `axpby_f64x4-returns`. Reverted cleanly → **GREEN**.
- **Mutation 4 (`det2_near`, tightened Regime C error factor `whole 4` → `whole 3`):** Tightened the error bound in `trilinos_kernels/lemmas/Algebra.antt` from `whole 4 * ulp binary64 * (s * s)` to `whole 3 * ulp binary64 * (s * s)`.
  - **Verdict:** **CAUGHT RED** by `bazel test //trilinos_kernels:all` (`RattleContracts`/`RattleTheorem` rejected `linear` at `Algebra.antt:368:20` with `NotByTheseFacts`). Restored `whole 4` → **GREEN**.

## 5. Direct C++ FFI Parity & Pinned CPU-0 Benchmarks
Hardware: AMD Ryzen 9 7900X3D (Zen 4), `taskset -c 0`, GCC 16.2.1 (`-O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off`), `test_rattle_ffi --oracle-dir oracle --rounds 25`.

| Kernel | Shape | `base == opt` | vs Frozen Oracle | Rattle `base` | Rattle `opt` | Speedup |
|---|---|---:|---|---:|---:|---:|
| `fad_mul_soa8` | `N=16,384, D=8` | **0 ULP** | **0 ULP** (`val fnv=acc1590581d5c85d`, `dx fnv=cd3847c457b6dc3e`) | `47.98 us` (`2.928 ns/el`) | `48.30 us` (`2.948 ns/el`) | `0.99×` |
| `fad_exp_soa8` | `N=16,384, D=8` | **0 ULP** | `val max_rel=2.168e-16` (`1 ULP`), `dx max_rel=3.697e-16` (`2 ULP`) | `44.79 us` (`2.734 ns/el`) | **`38.23 us` (`2.333 ns/el`)** | **`1.17×`** |
| `jac3x3_det_inv` | `N=16,384 × 3×3` | **0 ULP** | **0 ULP** (`max\|J·J⁻¹−I\|=6.661e-16`) | `68.90 us` (`4.205 ns/cell`) | `102.75 us` (`6.272 ns/cell`) | `0.67×` |
| `mv_dot` | `65,536 × 4` | `max_rel≤1.83e-14` | `max_rel=1.827e-14` | `153.30 us` (`2.339 ns/row`) | **`31.38 us` (`0.479 ns/row`)** | **`4.89×`** |
| `mv_update (pure)` | `65,536 × 4` | **0 ULP** | **0 ULP** (`fnv=b4518458fe246466`) | `36.29 us` (`0.554 ns/row`) | `48.83 us` (`0.745 ns/row`) | `0.74×` |
| `mv_update (+cpy)` | `65,536 × 4` | **0 ULP** | **0 ULP** | `71.27 us` (`1.088 ns/row`) | `71.59 us` (`1.092 ns/row`) | `1.00×` |

*(Note: Zokkos `trilinos.zig` with Zen 4 AVX-512F achieves `2.64 ns/el` on `fadMulSoA8`, `1.99 ns/el` on `fadExpSoA8`, `2.92 ns/cell` on `jacobian3x3DetInv`, `0.483 ns/row` on `multiVectorDot`, and `0.637 ns/row` on `multiVectorUpdate`.)*
