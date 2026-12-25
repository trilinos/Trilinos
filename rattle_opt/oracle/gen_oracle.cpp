// SPDX-License-Identifier: LGPL-2.1-or-later
// Frozen upstream oracle & pinned CPU-0 shipped baseline for Trilinos rattle_opt:
//   1. Sacado SFad<double, 8> forward-mode AD (LGPL-2.1-or-later; formula parity
//      with packages/sacado/src/Sacado_Fad_Ops.hpp lines 144-149, 761-769)
//   2. Intrepid2 batched 3x3 Jacobian det & inv (BSD-3-Clause; formula parity
//      with Intrepid2_CellToolsDefJacobian.hpp:208-218 & Intrepid2_Kernels.hpp:182-209)
//   3. Tpetra MultiVector dot & update/axpby (BSD-3-Clause; formula parity
//      with Tpetra_MultiVector_def.hpp:2262, 2951)
//
// Build:
//   g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off \
//       gen_oracle.cpp -lm -o gen_oracle
// Run (pinned CPU 0):
//   taskset -c 0 ./gen_oracle <output_dir>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

constexpr std::size_t SACADO_N = 16384;
constexpr std::size_t SACADO_D = 8;
constexpr std::size_t JAC_N    = 16384;
constexpr std::size_t MV_N     = 65536;
constexpr std::size_t MV_M     = 4;
constexpr double MV_ALPHA      = 1.3;
constexpr double MV_BETA       = -0.7;

constexpr int WARMUP_ROUNDS = 5;
constexpr int TIMED_ROUNDS  = 25;

// Deterministic SplitMix64 PRNG
struct SplitMix64 {
  uint64_t state;
  explicit SplitMix64(uint64_t seed) : state(seed) {}
  uint64_t next_u64() {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  // Uniform in [lo, hi)
  double next_double(double lo, double hi) {
    const double u = static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    return lo + (hi - lo) * u;
  }
};

uint64_t fnv1a_64(const void* data, std::size_t nbytes) {
  const auto* p = static_cast<const uint8_t*>(data);
  uint64_t h = 14695981039346656037ULL;
  for (std::size_t i = 0; i < nbytes; ++i) {
    h ^= static_cast<uint64_t>(p[i]);
    h *= 1099511628211ULL;
  }
  return h;
}

template <typename T>
void write_bin(const std::string& dir, const char* name, const std::vector<T>& v) {
  const std::string path = dir + "/" + name;
  FILE* f = std::fopen(path.c_str(), "wb");
  if (!f) {
    std::fprintf(stderr, "ERROR: cannot open %s for writing\n", path.c_str());
    std::exit(1);
  }
  const std::size_t wrote = std::fwrite(v.data(), sizeof(T), v.size(), f);
  if (wrote != v.size()) {
    std::fprintf(stderr, "ERROR: short write to %s\n", path.c_str());
    std::fclose(f);
    std::exit(1);
  }
  std::fclose(f);
}

// Prevent dead-code elimination in benchmarks
template <typename T>
inline void do_not_optimize(T const& val) {
  asm volatile("" : : "g"(val) : "memory");
}
inline void clobber_memory() {
  asm volatile("" : : : "memory");
}

struct BenchStats {
  double median_ns;
  double min_ns;
  double p95_ns;
};

template <typename Fn>
BenchStats run_bench(Fn&& fn, std::size_t units) {
  for (int r = 0; r < WARMUP_ROUNDS; ++r) {
    fn();
    clobber_memory();
  }
  std::vector<double> samples;
  samples.reserve(TIMED_ROUNDS);
  for (int r = 0; r < TIMED_ROUNDS; ++r) {
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    clobber_memory();
    const auto t1 = std::chrono::steady_clock::now();
    const double ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
    samples.push_back(ns / static_cast<double>(units));
  }
  std::sort(samples.begin(), samples.end());
  const std::size_t p95_idx = static_cast<std::size_t>(0.95 * static_cast<double>(samples.size() - 1));
  return BenchStats{
      samples[samples.size() / 2],
      samples.front(),
      samples[p95_idx],
  };
}

// ---------------------------------------------------------------------------
// 1. Sacado SFad<double, 8> forward-mode AD
//    Matches Sacado_Fad_Ops.hpp:
//      MultiplicationOp: val = a*b; dx[k] = a*db[k] + da[k]*b;
//      ExpOp:            val = exp(a); dx[k] = exp(a)*da[k];
// ---------------------------------------------------------------------------
__attribute__((noinline))
void sacado_fad_mul_soa(
    const double* __restrict a_val, const double* __restrict a_dx,
    const double* __restrict b_val, const double* __restrict b_dx,
    double* __restrict o_val, double* __restrict o_dx,
    std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    o_val[i] = a_val[i] * b_val[i];
  }
  for (std::size_t k = 0; k < SACADO_D; ++k) {
    const double* adx = a_dx + k * n;
    const double* bdx = b_dx + k * n;
    double* odx       = o_dx + k * n;
    for (std::size_t i = 0; i < n; ++i) {
      odx[i] = a_val[i] * bdx[i] + adx[i] * b_val[i];
    }
  }
}

__attribute__((noinline))
void sacado_fad_mul_aos(
    const double* __restrict a_aos,
    const double* __restrict b_aos,
    double* __restrict o_aos,
    std::size_t n) {
  constexpr std::size_t S = 1 + SACADO_D;
  for (std::size_t i = 0; i < n; ++i) {
    const double* a = a_aos + i * S;
    const double* b = b_aos + i * S;
    double* o       = o_aos + i * S;
    const double av = a[0];
    const double bv = b[0];
    o[0] = av * bv;
    for (std::size_t k = 1; k <= SACADO_D; ++k) {
      o[k] = av * b[k] + a[k] * bv;
    }
  }
}

__attribute__((noinline))
void sacado_fad_exp_soa(
    const double* __restrict a_val, const double* __restrict a_dx,
    double* __restrict o_val, double* __restrict o_dx,
    std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    o_val[i] = std::exp(a_val[i]);
  }
  for (std::size_t k = 0; k < SACADO_D; ++k) {
    const double* adx = a_dx + k * n;
    double* odx       = o_dx + k * n;
    for (std::size_t i = 0; i < n; ++i) {
      odx[i] = o_val[i] * adx[i];
    }
  }
}

__attribute__((noinline))
void sacado_fad_exp_aos(
    const double* __restrict a_aos,
    double* __restrict o_aos,
    std::size_t n) {
  constexpr std::size_t S = 1 + SACADO_D;
  for (std::size_t i = 0; i < n; ++i) {
    const double* a = a_aos + i * S;
    double* o       = o_aos + i * S;
    const double ev = std::exp(a[0]);
    o[0] = ev;
    for (std::size_t k = 1; k <= SACADO_D; ++k) {
      o[k] = ev * a[k];
    }
  }
}

// ---------------------------------------------------------------------------
// 2. Intrepid2 batched 3x3 Jacobian determinant & inverse (row-major J[r*3+c])
//    det3 matches Intrepid2_CellToolsDefJacobian.hpp lines 208-218.
//    inv  matches Intrepid2_Kernels.hpp lines 182-209 (2D inv(r,c) row-major).
// ---------------------------------------------------------------------------
inline double det2(double a, double b, double c, double d) {
  return a * d - b * c;
}

__attribute__((noinline))
void intrepid2_jac3x3_det_inv(
    const double* __restrict J,
    double* __restrict dets,
    double* __restrict invs,
    std::size_t n) {
  for (std::size_t cell = 0; cell < n; ++cell) {
    const double* m = J + cell * 9;
    double* inv     = invs + cell * 9;
    const double m00 = m[0], m01 = m[1], m02 = m[2];
    const double m10 = m[3], m11 = m[4], m12 = m[5];
    const double m20 = m[6], m21 = m[7], m22 = m[8];

    const double det = m00 * det2(m11, m12, m21, m22)
                     - m01 * det2(m10, m12, m20, m22)
                     + m02 * det2(m10, m11, m20, m21);
    dets[cell] = det;

    // Column 0 of inv (Intrepid2_Kernels.hpp:184-190)
    inv[0] = ( m11 * m22 - m21 * m12) / det;
    inv[3] = (-m10 * m22 + m20 * m12) / det;
    inv[6] = ( m10 * m21 - m20 * m11) / det;

    // Column 1 of inv (Intrepid2_Kernels.hpp:193-199)
    inv[1] = ( m21 * m02 - m01 * m22) / det;
    inv[4] = ( m00 * m22 - m20 * m02) / det;
    inv[7] = (-m00 * m21 + m20 * m01) / det;

    // Column 2 of inv (Intrepid2_Kernels.hpp:202-208)
    inv[2] = ( m01 * m12 - m11 * m02) / det;
    inv[5] = (-m00 * m12 + m10 * m02) / det;
    inv[8] = ( m00 * m11 - m10 * m01) / det;
  }
}

// ---------------------------------------------------------------------------
// 3. Tpetra MultiVector dot & update/axpby (column-major col*N + row)
//    Matches Tpetra_MultiVector_def.hpp (KokkosBlas::dot / KokkosBlas::axpby)
// ---------------------------------------------------------------------------
__attribute__((noinline))
void tpetra_mv_dot(
    const double* __restrict X,
    const double* __restrict Y,
    double* __restrict dots,
    std::size_t n,
    std::size_t m) {
  for (std::size_t j = 0; j < m; ++j) {
    const double* xj = X + j * n;
    const double* yj = Y + j * n;
    double acc = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      acc += xj[i] * yj[i];
    }
    dots[j] = acc;
  }
}

__attribute__((noinline))
void tpetra_mv_update(
    double alpha,
    const double* __restrict X,
    double beta,
    double* __restrict Y,
    std::size_t n,
    std::size_t m) {
  for (std::size_t j = 0; j < m; ++j) {
    const double* xj = X + j * n;
    double* yj       = Y + j * n;
    for (std::size_t i = 0; i < n; ++i) {
      yj[i] = alpha * xj[i] + beta * yj[i];
    }
  }
}

void print_hash(const char* name, const void* ptr, std::size_t nbytes) {
  std::printf("FNV1A %-26s %016lx (%zu bytes)\n",
              name, static_cast<unsigned long>(fnv1a_64(ptr, nbytes)), nbytes);
}

}  // namespace

int main(int argc, char** argv) {
  const std::string out_dir = (argc > 1) ? argv[1] : ".";
  SplitMix64 rng(0x5452494C494E4F53ULL);  // "TRILINOS"

  // ---- 1. Generate Sacado SFad<double, 8> inputs & oracles ----
  std::vector<double> a_val(SACADO_N), b_val(SACADO_N);
  std::vector<double> a_dx_soa(SACADO_D * SACADO_N), b_dx_soa(SACADO_D * SACADO_N);
  std::vector<double> a_aos(SACADO_N * (1 + SACADO_D)), b_aos(SACADO_N * (1 + SACADO_D));

  for (std::size_t i = 0; i < SACADO_N; ++i) {
    a_val[i] = rng.next_double(-4.0, 4.0);
    b_val[i] = rng.next_double(-4.0, 4.0);
    a_aos[i * (1 + SACADO_D)] = a_val[i];
    b_aos[i * (1 + SACADO_D)] = b_val[i];
    for (std::size_t k = 0; k < SACADO_D; ++k) {
      const double da = rng.next_double(-2.0, 2.0);
      const double db = rng.next_double(-2.0, 2.0);
      a_dx_soa[k * SACADO_N + i] = da;
      b_dx_soa[k * SACADO_N + i] = db;
      a_aos[i * (1 + SACADO_D) + 1 + k] = da;
      b_aos[i * (1 + SACADO_D) + 1 + k] = db;
    }
  }

  std::vector<double> mul_val(SACADO_N), mul_dx_soa(SACADO_D * SACADO_N), mul_aos(SACADO_N * (1 + SACADO_D));
  std::vector<double> exp_val(SACADO_N), exp_dx_soa(SACADO_D * SACADO_N), exp_aos(SACADO_N * (1 + SACADO_D));

  sacado_fad_mul_soa(a_val.data(), a_dx_soa.data(), b_val.data(), b_dx_soa.data(),
                     mul_val.data(), mul_dx_soa.data(), SACADO_N);
  sacado_fad_mul_aos(a_aos.data(), b_aos.data(), mul_aos.data(), SACADO_N);
  sacado_fad_exp_soa(a_val.data(), a_dx_soa.data(), exp_val.data(), exp_dx_soa.data(), SACADO_N);
  sacado_fad_exp_aos(a_aos.data(), exp_aos.data(), SACADO_N);

  // Verify bit-exact parity between SoA and AoS
  for (std::size_t i = 0; i < SACADO_N; ++i) {
    if (std::memcmp(&mul_val[i], &mul_aos[i * (1 + SACADO_D)], sizeof(double)) != 0 ||
        std::memcmp(&exp_val[i], &exp_aos[i * (1 + SACADO_D)], sizeof(double)) != 0) {
      std::fprintf(stderr, "ERROR: Sacado val SoA/AoS mismatch at %zu\n", i);
      return 1;
    }
    for (std::size_t k = 0; k < SACADO_D; ++k) {
      if (std::memcmp(&mul_dx_soa[k * SACADO_N + i], &mul_aos[i * (1 + SACADO_D) + 1 + k], sizeof(double)) != 0 ||
          std::memcmp(&exp_dx_soa[k * SACADO_N + i], &exp_aos[i * (1 + SACADO_D) + 1 + k], sizeof(double)) != 0) {
        std::fprintf(stderr, "ERROR: Sacado dx SoA/AoS mismatch at (%zu, %zu)\n", i, k);
        return 1;
      }
    }
  }

  // ---- 2. Generate Intrepid2 batched 3x3 Jacobians & oracles ----
  // Diagonally dominant well-conditioned 3x3 matrices: diag in [2, 5], off-diag in [-0.5, 0.5]
  std::vector<double> jac_in(JAC_N * 9);
  for (std::size_t c = 0; c < JAC_N; ++c) {
    for (int r = 0; r < 3; ++r) {
      for (int col = 0; col < 3; ++col) {
        const double v = (r == col)
                             ? (rng.next_double(2.0, 5.0) * ((rng.next_u64() & 1) ? 1.0 : -1.0))
                             : rng.next_double(-0.5, 0.5);
        jac_in[c * 9 + r * 3 + col] = v;
      }
    }
  }
  std::vector<double> jac_det(JAC_N), jac_inv(JAC_N * 9);
  intrepid2_jac3x3_det_inv(jac_in.data(), jac_det.data(), jac_inv.data(), JAC_N);

  // Verify J * J^{-1} = I and |det| well away from zero
  double max_id_err = 0.0;
  double min_abs_det = 1e300;
  double max_abs_det = 0.0;
  for (std::size_t c = 0; c < JAC_N; ++c) {
    const double ad = std::fabs(jac_det[c]);
    min_abs_det = std::min(min_abs_det, ad);
    max_abs_det = std::max(max_abs_det, ad);
    const double* m   = jac_in.data() + c * 9;
    const double* inv = jac_inv.data() + c * 9;
    for (int r = 0; r < 3; ++r) {
      for (int col = 0; col < 3; ++col) {
        double sum = 0.0;
        for (int k = 0; k < 3; ++k) {
          sum += m[r * 3 + k] * inv[k * 3 + col];
        }
        const double target = (r == col) ? 1.0 : 0.0;
        max_id_err = std::max(max_id_err, std::fabs(sum - target));
      }
    }
  }
  if (max_id_err > 1e-13) {
    std::fprintf(stderr, "ERROR: Intrepid2 J*inv-I too large: %e\n", max_id_err);
    return 1;
  }

  // ---- 3. Generate Tpetra MultiVector inputs & oracles ----
  std::vector<double> mv_x(MV_M * MV_N), mv_y(MV_M * MV_N);
  for (std::size_t i = 0; i < MV_M * MV_N; ++i) {
    mv_x[i] = rng.next_double(-1.0, 1.0);
    mv_y[i] = rng.next_double(-1.0, 1.0);
  }
  std::vector<double> mv_dot(MV_M, 0.0);
  tpetra_mv_dot(mv_x.data(), mv_y.data(), mv_dot.data(), MV_N, MV_M);
  std::vector<double> mv_update = mv_y;
  tpetra_mv_update(MV_ALPHA, mv_x.data(), MV_BETA, mv_update.data(), MV_N, MV_M);

  // ---- Write all binary fixtures ----
  write_bin(out_dir, "in_sacado_a_val.bin", a_val);
  write_bin(out_dir, "in_sacado_b_val.bin", b_val);
  write_bin(out_dir, "in_sacado_a_dx_soa.bin", a_dx_soa);
  write_bin(out_dir, "in_sacado_b_dx_soa.bin", b_dx_soa);
  write_bin(out_dir, "in_sacado_a_aos.bin", a_aos);
  write_bin(out_dir, "in_sacado_b_aos.bin", b_aos);
  write_bin(out_dir, "ref_sacado_mul_val.bin", mul_val);
  write_bin(out_dir, "ref_sacado_mul_dx_soa.bin", mul_dx_soa);
  write_bin(out_dir, "ref_sacado_mul_aos.bin", mul_aos);
  write_bin(out_dir, "ref_sacado_exp_val.bin", exp_val);
  write_bin(out_dir, "ref_sacado_exp_dx_soa.bin", exp_dx_soa);
  write_bin(out_dir, "ref_sacado_exp_aos.bin", exp_aos);
  write_bin(out_dir, "in_jac3x3.bin", jac_in);
  write_bin(out_dir, "ref_jac_det.bin", jac_det);
  write_bin(out_dir, "ref_jac_inv.bin", jac_inv);
  write_bin(out_dir, "in_mv_x.bin", mv_x);
  write_bin(out_dir, "in_mv_y.bin", mv_y);
  write_bin(out_dir, "ref_mv_dot.bin", mv_dot);
  write_bin(out_dir, "ref_mv_update.bin", mv_update);

  std::printf("=== Self-checks ===\n");
  std::printf("Sacado SFad<double,8> SoA vs AoS: PASS (0 bit diffs, N=%zu, D=%zu)\n", SACADO_N, SACADO_D);
  std::printf("Intrepid2 3x3 Jacobian: PASS (N=%zu, |det| in [%.4f, %.4f], max|J*J^-1-I| = %.3e)\n",
              JAC_N, min_abs_det, max_abs_det, max_id_err);
  std::printf("Tpetra MV dot (N=%zu, M=%zu): [%.15g, %.15g, %.15g, %.15g]\n",
              MV_N, MV_M, mv_dot[0], mv_dot[1], mv_dot[2], mv_dot[3]);
  std::printf("Tpetra MV update params: alpha=%.1f, beta=%.1f\n\n", MV_ALPHA, MV_BETA);

  std::printf("=== FNV-1a 64-bit Hashes ===\n");
  print_hash("in_sacado_a_val.bin", a_val.data(), a_val.size() * sizeof(double));
  print_hash("in_sacado_b_val.bin", b_val.data(), b_val.size() * sizeof(double));
  print_hash("in_sacado_a_dx_soa.bin", a_dx_soa.data(), a_dx_soa.size() * sizeof(double));
  print_hash("in_sacado_b_dx_soa.bin", b_dx_soa.data(), b_dx_soa.size() * sizeof(double));
  print_hash("in_sacado_a_aos.bin", a_aos.data(), a_aos.size() * sizeof(double));
  print_hash("in_sacado_b_aos.bin", b_aos.data(), b_aos.size() * sizeof(double));
  print_hash("ref_sacado_mul_val.bin", mul_val.data(), mul_val.size() * sizeof(double));
  print_hash("ref_sacado_mul_dx_soa.bin", mul_dx_soa.data(), mul_dx_soa.size() * sizeof(double));
  print_hash("ref_sacado_mul_aos.bin", mul_aos.data(), mul_aos.size() * sizeof(double));
  print_hash("ref_sacado_exp_val.bin", exp_val.data(), exp_val.size() * sizeof(double));
  print_hash("ref_sacado_exp_dx_soa.bin", exp_dx_soa.data(), exp_dx_soa.size() * sizeof(double));
  print_hash("ref_sacado_exp_aos.bin", exp_aos.data(), exp_aos.size() * sizeof(double));
  print_hash("in_jac3x3.bin", jac_in.data(), jac_in.size() * sizeof(double));
  print_hash("ref_jac_det.bin", jac_det.data(), jac_det.size() * sizeof(double));
  print_hash("ref_jac_inv.bin", jac_inv.data(), jac_inv.size() * sizeof(double));
  print_hash("in_mv_x.bin", mv_x.data(), mv_x.size() * sizeof(double));
  print_hash("in_mv_y.bin", mv_y.data(), mv_y.size() * sizeof(double));
  print_hash("ref_mv_dot.bin", mv_dot.data(), mv_dot.size() * sizeof(double));
  print_hash("ref_mv_update.bin", mv_update.data(), mv_update.size() * sizeof(double));

  // ---- Pinned CPU-0 Shipped Baseline Benchmarks (5 warmup + 25 timed rounds) ----
  std::printf("\n=== Shipped Baseline Timings (taskset -c 0, %d warmup + %d rounds) ===\n",
              WARMUP_ROUNDS, TIMED_ROUNDS);

  const auto b_mul_soa = run_bench([&] {
    sacado_fad_mul_soa(a_val.data(), a_dx_soa.data(), b_val.data(), b_dx_soa.data(),
                       mul_val.data(), mul_dx_soa.data(), SACADO_N);
    do_not_optimize(mul_val[0]);
    do_not_optimize(mul_dx_soa[0]);
  }, SACADO_N);
  std::printf("sacado_fad_mul_soa   : median %7.3f ns/elem  (min %7.3f, p95 %7.3f)  [N=%zu, D=%zu]\n",
              b_mul_soa.median_ns, b_mul_soa.min_ns, b_mul_soa.p95_ns, SACADO_N, SACADO_D);

  const auto b_mul_aos = run_bench([&] {
    sacado_fad_mul_aos(a_aos.data(), b_aos.data(), mul_aos.data(), SACADO_N);
    do_not_optimize(mul_aos[0]);
  }, SACADO_N);
  std::printf("sacado_fad_mul_aos   : median %7.3f ns/elem  (min %7.3f, p95 %7.3f)  [N=%zu, D=%zu]\n",
              b_mul_aos.median_ns, b_mul_aos.min_ns, b_mul_aos.p95_ns, SACADO_N, SACADO_D);

  const auto b_exp_soa = run_bench([&] {
    sacado_fad_exp_soa(a_val.data(), a_dx_soa.data(), exp_val.data(), exp_dx_soa.data(), SACADO_N);
    do_not_optimize(exp_val[0]);
    do_not_optimize(exp_dx_soa[0]);
  }, SACADO_N);
  std::printf("sacado_fad_exp_soa   : median %7.3f ns/elem  (min %7.3f, p95 %7.3f)  [N=%zu, D=%zu]\n",
              b_exp_soa.median_ns, b_exp_soa.min_ns, b_exp_soa.p95_ns, SACADO_N, SACADO_D);

  const auto b_exp_aos = run_bench([&] {
    sacado_fad_exp_aos(a_aos.data(), exp_aos.data(), SACADO_N);
    do_not_optimize(exp_aos[0]);
  }, SACADO_N);
  std::printf("sacado_fad_exp_aos   : median %7.3f ns/elem  (min %7.3f, p95 %7.3f)  [N=%zu, D=%zu]\n",
              b_exp_aos.median_ns, b_exp_aos.min_ns, b_exp_aos.p95_ns, SACADO_N, SACADO_D);

  const auto b_jac = run_bench([&] {
    intrepid2_jac3x3_det_inv(jac_in.data(), jac_det.data(), jac_inv.data(), JAC_N);
    do_not_optimize(jac_det[0]);
    do_not_optimize(jac_inv[0]);
  }, JAC_N);
  std::printf("intrepid2_jac3x3     : median %7.3f ns/cell  (min %7.3f, p95 %7.3f)  [N=%zu]\n",
              b_jac.median_ns, b_jac.min_ns, b_jac.p95_ns, JAC_N);

  const auto b_dot = run_bench([&] {
    tpetra_mv_dot(mv_x.data(), mv_y.data(), mv_dot.data(), MV_N, MV_M);
    do_not_optimize(mv_dot[0]);
  }, MV_N);
  std::printf("tpetra_mv_dot        : median %7.3f ns/row   (min %7.3f, p95 %7.3f)  [N=%zu, M=%zu]\n",
              b_dot.median_ns, b_dot.min_ns, b_dot.p95_ns, MV_N, MV_M);

  // Restore mv_update input buffer before each timed round to keep timing realistic & safe
  std::vector<double> mv_y_work = mv_y;
  const auto b_upd = run_bench([&] {
    std::memcpy(mv_y_work.data(), mv_y.data(), mv_y.size() * sizeof(double));
    tpetra_mv_update(MV_ALPHA, mv_x.data(), MV_BETA, mv_y_work.data(), MV_N, MV_M);
    do_not_optimize(mv_y_work[0]);
  }, MV_N);
  std::printf("tpetra_mv_upd(+cpy)  : median %7.3f ns/row   (min %7.3f, p95 %7.3f)  [N=%zu, M=%zu]\n",
              b_upd.median_ns, b_upd.min_ns, b_upd.p95_ns, MV_N, MV_M);

  // In-place update (no memcpy; valid benchmark since MV_ALPHA/MV_BETA won't overflow in 30 rounds?
  // Note: |-0.7|^30 < 1, so y stays bounded!)
  mv_y_work = mv_y;
  const auto b_upd_ip = run_bench([&] {
    tpetra_mv_update(MV_ALPHA, mv_x.data(), MV_BETA, mv_y_work.data(), MV_N, MV_M);
    do_not_optimize(mv_y_work[0]);
  }, MV_N);
  std::printf("tpetra_mv_update     : median %7.3f ns/row   (min %7.3f, p95 %7.3f)  [N=%zu, M=%zu]\n",
              b_upd_ip.median_ns, b_upd_ip.min_ns, b_upd_ip.p95_ns, MV_N, MV_M);

  return 0;
}
