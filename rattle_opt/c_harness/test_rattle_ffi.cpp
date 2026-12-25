// SPDX-License-Identifier: LGPL-2.1-or-later
// Direct C++ FFI parity & pinned CPU-0 benchmark harness for libtrilinos_rattle.so

#include "trilinos_rattle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr size_t kSacadoD = 8;
constexpr size_t kMvN = 65536;
constexpr size_t kMvM = 4;
constexpr double kMvAlpha = 1.3;
constexpr double kMvBeta = -0.7;
constexpr int kWarmupRounds = 5;

template <typename T>
std::vector<T> load_bin(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) {
    std::fprintf(stderr, "ERROR: failed to open %s\n", path.c_str());
    std::exit(1);
  }
  const size_t sz = static_cast<size_t>(f.tellg());
  if (sz % sizeof(T) != 0) {
    std::fprintf(stderr, "ERROR: unaligned byte size %zu in %s\n", sz, path.c_str());
    std::exit(1);
  }
  f.seekg(0);
  std::vector<T> v(sz / sizeof(T));
  if (!f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(sz))) {
    std::fprintf(stderr, "ERROR: failed to read %s\n", path.c_str());
    std::exit(1);
  }
  return v;
}

uint64_t fnv1a_bytes(const void* data, size_t nbytes) {
  const auto* p = static_cast<const uint8_t*>(data);
  uint64_t h = 14695981039346656037ULL;
  for (size_t i = 0; i < nbytes; ++i) {
    h ^= static_cast<uint64_t>(p[i]);
    h *= 1099511628211ULL;
  }
  return h;
}

uint64_t ulp_diff_f64(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return 0;
  if (std::isnan(a) || std::isnan(b)) return ~0ULL;
  uint64_t ua = 0, ub = 0;
  std::memcpy(&ua, &a, 8);
  std::memcpy(&ub, &b, 8);
  if ((ua & 0x7FFFFFFFFFFFFFFFULL) == 0 && (ub & 0x7FFFFFFFFFFFFFFFULL) == 0) {
    return (ua == ub) ? 0ULL : 1ULL;
  }
  auto to_ordered = [](uint64_t u) -> __int128 {
    constexpr uint64_t sign = 0x8000000000000000ULL;
    return (u & sign) ? -static_cast<__int128>(u & ~sign)
                      : static_cast<__int128>(u);
  };
  const __int128 d = to_ordered(ua) - to_ordered(ub);
  return static_cast<uint64_t>(d < 0 ? -d : d);
}

struct DiffStats {
  double max_abs = 0.0;
  double max_rel = 0.0;
  uint64_t max_ulp = 0;
};

DiffStats compare_vecs(const std::vector<double>& a, const std::vector<double>& b) {
  DiffStats s;
  if (a.size() != b.size()) {
    s.max_abs = std::numeric_limits<double>::infinity();
    s.max_rel = std::numeric_limits<double>::infinity();
    s.max_ulp = ~0ULL;
    return s;
  }
  for (size_t i = 0; i < a.size(); ++i) {
    const double d = std::abs(a[i] - b[i]);
    const double denom = std::max({1.0, std::abs(a[i]), std::abs(b[i])});
    s.max_abs = std::max(s.max_abs, d);
    s.max_rel = std::max(s.max_rel, d / denom);
    s.max_ulp = std::max(s.max_ulp, ulp_diff_f64(a[i], b[i]));
  }
  return s;
}

double check_jac_identity_err(const std::vector<double>& j_in,
                              const std::vector<double>& inv_in,
                              size_t n_cells) {
  double max_err = 0.0;
  for (size_t c = 0; c < n_cells; ++c) {
    const double* m = j_in.data() + c * 9;
    const double* inv = inv_in.data() + c * 9;
    for (int r = 0; r < 3; ++r) {
      for (int col = 0; col < 3; ++col) {
        double sum = 0.0;
        for (int k = 0; k < 3; ++k) {
          sum += m[r * 3 + k] * inv[k * 3 + col];
        }
        const double target = (r == col) ? 1.0 : 0.0;
        max_err = std::max(max_err, std::abs(sum - target));
      }
    }
  }
  return max_err;
}

template <typename T>
inline void do_not_optimize(T const& val) {
  asm volatile("" : : "r,m"(val) : "memory");
}

inline void clobber_memory() {
  asm volatile("" : : : "memory");
}

template <typename Fn>
double bench_median_ns(Fn&& fn, int warmup, int rounds) {
  for (int i = 0; i < warmup; ++i) {
    fn();
    clobber_memory();
  }
  std::vector<double> t;
  t.reserve(static_cast<size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    clobber_memory();
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    clobber_memory();
    t.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count());
  }
  std::sort(t.begin(), t.end());
  return t[t.size() / 2];
}

template <typename Setup, typename Fn>
double bench_median_ns_with_setup(Setup&& setup, Fn&& fn, int warmup, int rounds) {
  for (int i = 0; i < warmup; ++i) {
    setup();
    fn();
    clobber_memory();
  }
  std::vector<double> t;
  t.reserve(static_cast<size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    setup();
    clobber_memory();
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    clobber_memory();
    t.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count());
  }
  std::sort(t.begin(), t.end());
  return t[t.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
  std::string oracle_dir = "oracle";
  int rounds = 25;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--oracle-dir") == 0 && i + 1 < argc) {
      oracle_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
      rounds = std::max(1, std::atoi(argv[++i]));
    }
  }

  const auto a_val = load_bin<double>(oracle_dir + "/in_sacado_a_val.bin");
  const auto b_val = load_bin<double>(oracle_dir + "/in_sacado_b_val.bin");
  const auto a_dx = load_bin<double>(oracle_dir + "/in_sacado_a_dx_soa.bin");
  const auto b_dx = load_bin<double>(oracle_dir + "/in_sacado_b_dx_soa.bin");
  const auto ref_mul_val = load_bin<double>(oracle_dir + "/ref_sacado_mul_val.bin");
  const auto ref_mul_dx = load_bin<double>(oracle_dir + "/ref_sacado_mul_dx_soa.bin");
  const auto ref_exp_val = load_bin<double>(oracle_dir + "/ref_sacado_exp_val.bin");
  const auto ref_exp_dx = load_bin<double>(oracle_dir + "/ref_sacado_exp_dx_soa.bin");

  const auto jac_in = load_bin<double>(oracle_dir + "/in_jac3x3.bin");
  const auto ref_jac_det = load_bin<double>(oracle_dir + "/ref_jac_det.bin");
  const auto ref_jac_inv = load_bin<double>(oracle_dir + "/ref_jac_inv.bin");

  const auto mv_x = load_bin<double>(oracle_dir + "/in_mv_x.bin");
  const auto mv_y = load_bin<double>(oracle_dir + "/in_mv_y.bin");
  const auto ref_mv_dot = load_bin<double>(oracle_dir + "/ref_mv_dot.bin");
  const auto ref_mv_update = load_bin<double>(oracle_dir + "/ref_mv_update.bin");

  const size_t sacado_n = a_val.size();
  const size_t jac_n = ref_jac_det.size();
  if (b_val.size() != sacado_n || ref_mul_val.size() != sacado_n ||
      ref_exp_val.size() != sacado_n ||
      a_dx.size() != kSacadoD * sacado_n || b_dx.size() != kSacadoD * sacado_n ||
      ref_mul_dx.size() != kSacadoD * sacado_n || ref_exp_dx.size() != kSacadoD * sacado_n ||
      jac_in.size() != 9 * jac_n || ref_jac_inv.size() != 9 * jac_n ||
      mv_x.size() != kMvM * kMvN || mv_y.size() != kMvM * kMvN ||
      ref_mv_dot.size() != kMvM || ref_mv_update.size() != kMvM * kMvN) {
    std::fprintf(stderr, "ERROR: unexpected Trilinos oracle fixture dimensions\n");
    return 1;
  }

  int fails = 0;
  auto check = [&](const char* name, bool ok) {
    std::printf("PARITY %-34s : %s\n", name, ok ? "PASS" : "FAIL");
    if (!ok) ++fails;
  };

  // 1. Sacado SFad<double, 8> SoA multiplication
  std::vector<double> b_o_val(sacado_n), b_o_dx(kSacadoD * sacado_n);
  std::vector<double> o_o_val(sacado_n), o_o_dx(kSacadoD * sacado_n);
  trilinos_rattle_fad_mul_soa8_base(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                    b_val.data(), sacado_n, b_dx.data(), b_dx.size(),
                                    b_o_val.data(), sacado_n, b_o_dx.data(), b_o_dx.size());
  trilinos_rattle_fad_mul_soa8_opt(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                   b_val.data(), sacado_n, b_dx.data(), b_dx.size(),
                                   o_o_val.data(), sacado_n, o_o_dx.data(), o_o_dx.size());
  const DiffStats fv_bo = compare_vecs(b_o_val, o_o_val);
  const DiffStats fd_bo = compare_vecs(b_o_dx, o_o_dx);
  const DiffStats fv_or = compare_vecs(o_o_val, ref_mul_val);
  const DiffStats fd_or = compare_vecs(o_o_dx, ref_mul_dx);
  std::printf("  fad_mul8 val opt vs ref : max_ulp=%llu fnv=%016llx\n",
              static_cast<unsigned long long>(fv_or.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(o_o_val.data(), o_o_val.size() * 8)));
  std::printf("  fad_mul8 dx  opt vs ref : max_ulp=%llu fnv=%016llx\n",
              static_cast<unsigned long long>(fd_or.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(o_o_dx.data(), o_o_dx.size() * 8)));
  check("fad_mul_soa8 base vs opt", fv_bo.max_ulp == 0 && fd_bo.max_ulp == 0);
  check("fad_mul_soa8 opt  vs ref", fv_or.max_ulp == 0 && fd_or.max_ulp <= 1);

  // 1b. Sacado SFad<double, 8> SoA exponential
  std::vector<double> b_exp_val(sacado_n), b_exp_dx(kSacadoD * sacado_n);
  std::vector<double> o_exp_val(sacado_n), o_exp_dx(kSacadoD * sacado_n);
  trilinos_rattle_fad_exp_soa8_base(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                    b_exp_val.data(), sacado_n, b_exp_dx.data(), b_exp_dx.size());
  trilinos_rattle_fad_exp_soa8_opt(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                   o_exp_val.data(), sacado_n, o_exp_dx.data(), o_exp_dx.size());
  const DiffStats ev_bo = compare_vecs(b_exp_val, o_exp_val);
  const DiffStats ed_bo = compare_vecs(b_exp_dx, o_exp_dx);
  const DiffStats ev_or = compare_vecs(o_exp_val, ref_exp_val);
  const DiffStats ed_or = compare_vecs(o_exp_dx, ref_exp_dx);
  std::printf("  fad_exp8 val opt vs ref : max_rel=%.3e max_ulp=%llu fnv=%016llx\n",
              ev_or.max_rel, static_cast<unsigned long long>(ev_or.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(o_exp_val.data(), o_exp_val.size() * 8)));
  std::printf("  fad_exp8 dx  opt vs ref : max_rel=%.3e max_ulp=%llu fnv=%016llx\n",
              ed_or.max_rel, static_cast<unsigned long long>(ed_or.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(o_exp_dx.data(), o_exp_dx.size() * 8)));
  check("fad_exp_soa8 base vs opt", ev_bo.max_ulp == 0 && ed_bo.max_ulp == 0);
  check("fad_exp_soa8 opt  vs ref", ev_or.max_rel < 1e-13 && ed_or.max_rel < 1e-13);

  // 2. Intrepid2 3x3 Jacobian det & inv
  std::vector<double> b_det(jac_n), b_inv(9 * jac_n);
  std::vector<double> o_det(jac_n), o_inv(9 * jac_n);
  trilinos_rattle_jac3x3_det_inv_base(jac_in.data(), jac_in.size(),
                                      b_det.data(), b_det.size(), b_inv.data(), b_inv.size());
  trilinos_rattle_jac3x3_det_inv_opt(jac_in.data(), jac_in.size(),
                                     o_det.data(), o_det.size(), o_inv.data(), o_inv.size());
  const DiffStats jd_bo = compare_vecs(b_det, o_det);
  const DiffStats ji_bo = compare_vecs(b_inv, o_inv);
  const DiffStats jd_or = compare_vecs(o_det, ref_jac_det);
  const DiffStats ji_or = compare_vecs(o_inv, ref_jac_inv);
  const double id_err_b = check_jac_identity_err(jac_in, b_inv, jac_n);
  const double id_err_o = check_jac_identity_err(jac_in, o_inv, jac_n);
  std::printf("  jac3x3 opt vs ref : det_ulp=%llu inv_ulp=%llu max|J*J^-1-I|=%.3e\n",
              static_cast<unsigned long long>(jd_or.max_ulp),
              static_cast<unsigned long long>(ji_or.max_ulp), id_err_o);
  check("jac3x3 base vs opt", jd_bo.max_ulp == 0 && ji_bo.max_ulp == 0);
  check("jac3x3 det opt vs ref", jd_or.max_ulp <= 4 && id_err_b < 1e-13);
  check("jac3x3 inv opt vs ref", ji_or.max_rel <= 1e-13 && id_err_o < 1e-13);

  // 3. Tpetra MultiVector dot & update
  std::vector<double> b_dot(kMvM, 0.0), o_dot(kMvM, 0.0);
  trilinos_rattle_mv_dot_base(mv_x.data(), mv_x.size(), mv_y.data(), mv_y.size(),
                              b_dot.data(), b_dot.size(), kMvN, kMvM);
  trilinos_rattle_mv_dot_opt(mv_x.data(), mv_x.size(), mv_y.data(), mv_y.size(),
                             o_dot.data(), o_dot.size(), kMvN, kMvM);
  const DiffStats md_bo = compare_vecs(b_dot, o_dot);
  const DiffStats md_br = compare_vecs(b_dot, ref_mv_dot);
  const DiffStats md_or = compare_vecs(o_dot, ref_mv_dot);
  std::printf("  mv_dot   opt vs ref : max_rel=%.3e max_ulp=%llu\n",
              md_or.max_rel, static_cast<unsigned long long>(md_or.max_ulp));
  check("mv_dot base vs opt", md_bo.max_rel <= 1e-12);
  check("mv_dot base vs ref", md_br.max_rel <= 1e-12);
  check("mv_dot opt  vs ref", md_or.max_rel <= 1e-12);

  std::vector<double> b_upd = mv_y, o_upd = mv_y;
  trilinos_rattle_mv_update_base(kMvAlpha, mv_x.data(), mv_x.size(),
                                 kMvBeta, b_upd.data(), b_upd.size(), kMvN, kMvM);
  trilinos_rattle_mv_update_opt(kMvAlpha, mv_x.data(), mv_x.size(),
                                kMvBeta, o_upd.data(), o_upd.size(), kMvN, kMvM);
  const DiffStats mu_bo = compare_vecs(b_upd, o_upd);
  const DiffStats mu_br = compare_vecs(b_upd, ref_mv_update);
  const DiffStats mu_or = compare_vecs(o_upd, ref_mv_update);
  std::printf("  mv_upd   opt vs ref : max_rel=%.3e max_ulp=%llu fnv=%016llx\n",
              mu_or.max_rel, static_cast<unsigned long long>(mu_or.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(o_upd.data(), o_upd.size() * 8)));
  check("mv_update base vs opt", mu_bo.max_ulp == 0);
  check("mv_update base vs ref", mu_br.max_ulp <= 1);
  check("mv_update opt  vs ref", mu_or.max_ulp <= 1);

  if (fails != 0) {
    std::fprintf(stderr, "FAILED %d parity checks!\n", fails);
    return 1;
  }

  // Pinned CPU-0 benchmarks (run via: taskset -c 0 ./test_rattle_ffi)
  std::printf("\n=== Rattle FFI Pinned Benchmarks (libtrilinos_rattle.so, rounds=%d) ===\n", rounds);
  auto report = [](const char* name, double ns_b, double ns_o, size_t units, const char* unit_lbl) {
    std::printf("  %-24s : base=%8.2f us (%7.3f ns/%s)  opt=%8.2f us (%7.3f ns/%s)  speedup=%5.2fx\n",
                name, ns_b / 1e3, ns_b / static_cast<double>(units), unit_lbl,
                ns_o / 1e3, ns_o / static_cast<double>(units), unit_lbl,
                ns_b / ns_o);
  };

  report("fad_mul_soa8",
         bench_median_ns(
             [&]() {
               trilinos_rattle_fad_mul_soa8_base(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                                 b_val.data(), sacado_n, b_dx.data(), b_dx.size(),
                                                 b_o_val.data(), sacado_n, b_o_dx.data(), b_o_dx.size());
               do_not_optimize(b_o_val[0]);
               do_not_optimize(b_o_dx[0]);
             },
             kWarmupRounds, rounds),
         bench_median_ns(
             [&]() {
               trilinos_rattle_fad_mul_soa8_opt(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                                b_val.data(), sacado_n, b_dx.data(), b_dx.size(),
                                                o_o_val.data(), sacado_n, o_o_dx.data(), o_o_dx.size());
               do_not_optimize(o_o_val[0]);
               do_not_optimize(o_o_dx[0]);
             },
             kWarmupRounds, rounds),
         sacado_n, "el");

  report("fad_exp_soa8",
         bench_median_ns(
             [&]() {
               trilinos_rattle_fad_exp_soa8_base(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                                 b_exp_val.data(), sacado_n, b_exp_dx.data(), b_exp_dx.size());
               do_not_optimize(b_exp_val[0]);
               do_not_optimize(b_exp_dx[0]);
             },
             kWarmupRounds, rounds),
         bench_median_ns(
             [&]() {
               trilinos_rattle_fad_exp_soa8_opt(a_val.data(), sacado_n, a_dx.data(), a_dx.size(),
                                                o_exp_val.data(), sacado_n, o_exp_dx.data(), o_exp_dx.size());
               do_not_optimize(o_exp_val[0]);
               do_not_optimize(o_exp_dx[0]);
             },
             kWarmupRounds, rounds),
         sacado_n, "el");

  report("jac3x3_det_inv",
         bench_median_ns(
             [&]() {
               trilinos_rattle_jac3x3_det_inv_base(jac_in.data(), jac_in.size(),
                                                   b_det.data(), b_det.size(),
                                                   b_inv.data(), b_inv.size());
               do_not_optimize(b_det[0]);
               do_not_optimize(b_inv[0]);
             },
             kWarmupRounds, rounds),
         bench_median_ns(
             [&]() {
               trilinos_rattle_jac3x3_det_inv_opt(jac_in.data(), jac_in.size(),
                                                  o_det.data(), o_det.size(),
                                                  o_inv.data(), o_inv.size());
               do_not_optimize(o_det[0]);
               do_not_optimize(o_inv[0]);
             },
             kWarmupRounds, rounds),
         jac_n, "cell");

  report("mv_dot",
         bench_median_ns(
             [&]() {
               trilinos_rattle_mv_dot_base(mv_x.data(), mv_x.size(), mv_y.data(), mv_y.size(),
                                           b_dot.data(), b_dot.size(), kMvN, kMvM);
               do_not_optimize(b_dot[0]);
             },
             kWarmupRounds, rounds),
         bench_median_ns(
             [&]() {
               trilinos_rattle_mv_dot_opt(mv_x.data(), mv_x.size(), mv_y.data(), mv_y.size(),
                                          o_dot.data(), o_dot.size(), kMvN, kMvM);
               do_not_optimize(o_dot[0]);
             },
             kWarmupRounds, rounds),
         kMvN, "row");

  report("mv_update (pure)",
         bench_median_ns_with_setup(
             [&]() { std::memcpy(b_upd.data(), mv_y.data(), mv_y.size() * sizeof(double)); },
             [&]() {
               trilinos_rattle_mv_update_base(kMvAlpha, mv_x.data(), mv_x.size(),
                                              kMvBeta, b_upd.data(), b_upd.size(), kMvN, kMvM);
               do_not_optimize(b_upd[0]);
             },
             kWarmupRounds, rounds),
         bench_median_ns_with_setup(
             [&]() { std::memcpy(o_upd.data(), mv_y.data(), mv_y.size() * sizeof(double)); },
             [&]() {
               trilinos_rattle_mv_update_opt(kMvAlpha, mv_x.data(), mv_x.size(),
                                             kMvBeta, o_upd.data(), o_upd.size(), kMvN, kMvM);
               do_not_optimize(o_upd[0]);
             },
             kWarmupRounds, rounds),
         kMvN, "row");

  report("mv_update (+cpy)",
         bench_median_ns(
             [&]() {
               std::memcpy(b_upd.data(), mv_y.data(), mv_y.size() * sizeof(double));
               trilinos_rattle_mv_update_base(kMvAlpha, mv_x.data(), mv_x.size(),
                                              kMvBeta, b_upd.data(), b_upd.size(), kMvN, kMvM);
               do_not_optimize(b_upd[0]);
             },
             kWarmupRounds, rounds),
         bench_median_ns(
             [&]() {
               std::memcpy(o_upd.data(), mv_y.data(), mv_y.size() * sizeof(double));
               trilinos_rattle_mv_update_opt(kMvAlpha, mv_x.data(), mv_x.size(),
                                             kMvBeta, o_upd.data(), o_upd.size(), kMvN, kMvM);
               do_not_optimize(o_upd[0]);
             },
             kWarmupRounds, rounds),
         kMvN, "row");

  std::printf("ALL TRILINOS DIRECT RATTLE FFI PARITY CHECKS PASSED\n");
  return 0;
}
