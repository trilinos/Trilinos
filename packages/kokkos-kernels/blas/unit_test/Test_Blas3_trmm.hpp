// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project
#include <gtest/gtest.h>
#include <Kokkos_Core.hpp>
#include <Kokkos_Random.hpp>
#include <KokkosBlas3_trmm.hpp>
#include <KokkosKernels_TestUtils.hpp>

#include <chrono>
#include <vector>
#include <sstream>

namespace Test {

template <class ViewTypeA, class ViewTypeB, class ViewTypeC, class ExecutionSpace>
struct trmm_VanillaGEMM {
  bool A_t, B_t, A_c, B_c;
  int N, K;
  ViewTypeA A;
  ViewTypeB B;
  ViewTypeC C;

  typedef typename ViewTypeA::value_type ScalarA;
  typedef typename ViewTypeB::value_type ScalarB;
  typedef typename ViewTypeC::value_type ScalarC;
  typedef KokkosKernels::ArithTraits<ScalarC> APT;
  typedef typename APT::mag_type mag_type;
  ScalarA alpha;
  ScalarC beta;

  KOKKOS_INLINE_FUNCTION
  void operator()(const typename Kokkos::TeamPolicy<ExecutionSpace>::member_type& team) const {
// GNU COMPILER BUG WORKAROUND
#if defined(KOKKOS_COMPILER_GNU) && !defined(__CUDA_ARCH__) && !defined(__HIP_DEVICE_COMPILE__)
    int i = team.league_rank();
#else
    const int i = team.league_rank();
#endif
    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, N), [&](const int& j) {
      ScalarC C_ij = 0.0;

      // GNU 5.3, 5.4 and 6.1 (and maybe more) crash with another nested lambda
      // here

#if defined(KOKKOS_COMPILER_GNU) && !defined(KOKKOS_COMPILER_NVCC)
      for (int k = 0; k < K; k++) {
        ScalarA A_ik = A_t ? (A_c ? APT::conj(A(k, i)) : A(k, i)) : A(i, k);
        ScalarB B_kj = B_t ? (B_c ? APT::conj(B(j, k)) : B(j, k)) : B(k, j);
        C_ij += A_ik * B_kj;
      }
#else
        Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(team,K), [&] (const int& k, ScalarC& lsum) {
           ScalarA A_ik = A_t?(A_c?APT::conj(A(k,i)):A(k,i)):A(i,k);
           ScalarB B_kj = B_t?(B_c?APT::conj(B(j,k)):B(j,k)):B(k,j);
           lsum += A_ik*B_kj;
        },C_ij);
#endif

      C(i, j) = beta * C(i, j) + alpha * C_ij;
    });
  }
};

template <class Scalar, class ViewTypeA, class ViewTypeB, class Device>
void impl_test_trmm(char side, char uplo, char trans, char diag, int M, int N, Scalar alpha) {
  using execution_space = typename ViewTypeA::device_type::execution_space;
  using ScalarA         = typename ViewTypeA::value_type;
  using APT             = KokkosKernels::ArithTraits<ScalarA>;
  using mag_type        = typename APT::mag_type;

  bool A_l = (side == 'L') || (side == 'l');
  int K    = A_l ? M : N;
  ViewTypeA A("A", K, K);
  ViewTypeB B("B", M, N);
  ViewTypeB B_expected("B_expected", M, N);
  uint64_t seed = std::chrono::high_resolution_clock::now().time_since_epoch().count();
  ScalarA beta  = ScalarA(0);

  // printf("KokkosBlas::trmm test for alpha %g, %c %c %c %c, M %d, N %d, eps
  // %g, ViewType: %s\n",
  // KokkosKernels::ArithTraits<Scalar>::real(alpha),side[0],uplo[0],trans[0],diag[0],M,N,eps,typeid(ViewTypeA).name());

  typename ViewTypeA::host_mirror_type host_A          = Kokkos::create_mirror_view(A);
  typename ViewTypeB::host_mirror_type host_B_actual   = Kokkos::create_mirror_view(B);
  typename ViewTypeB::host_mirror_type host_B_expected = Kokkos::create_mirror_view(B_expected);

  Kokkos::Random_XorShift64_Pool<execution_space> rand_pool(seed);

  const bool unit_diag = (diag == 'U') || (diag == 'u');
  // Initialize A with random numbers
  Kokkos::fill_random(A, rand_pool, Kokkos::rand<Kokkos::Random_XorShift64<execution_space>, ScalarA>::max());
  // Initialize As diag with A(i,i)+10.
  // For diag == 'U', trmm must not read these entries: it should behave as if they were 1.
  // Storing non-unit values here checks that (e.g. A holds an in-place LU factorization).
  Kokkos::parallel_for(
      "KokkosBlas::Test::InitDiagTRMM", Kokkos::RangePolicy<execution_space>(0, K),
      KOKKOS_LAMBDA(const int i) { A(i, i) += ScalarA(10); });
  Kokkos::fill_random(B, rand_pool, Kokkos::rand<Kokkos::Random_XorShift64<execution_space>, ScalarA>::max());

  Kokkos::deep_copy(host_A, A);
  // Make host_A a lower triangle
  if ((uplo == 'L') || (uplo == 'l')) {
    for (int i = 0; i < K - 1; i++)
      for (int j = i + 1; j < K; j++) host_A(i, j) = ScalarA(0);
  } else {
    // Make host_A a upper triangle
    for (int i = 1; i < K; i++)
      for (int j = 0; j < i; j++) host_A(i, j) = ScalarA(0);
  }
  Kokkos::deep_copy(A, host_A);

  // A_ref is the triangular matrix that A represents given diag: identical to A for diag 'N',
  // and A with its diagonal replaced by ones for diag 'U'.
  ViewTypeA A_ref("A_ref", K, K);
  Kokkos::deep_copy(A_ref, A);
  if (unit_diag) {
    Kokkos::parallel_for(
        "KokkosBlas::Test::UnitDiagTRMM", Kokkos::RangePolicy<execution_space>(0, K),
        KOKKOS_LAMBDA(const int i) { A_ref(i, i) = ScalarA(1); });
  }

  struct trmm_VanillaGEMM<ViewTypeB, ViewTypeA, ViewTypeB, execution_space> vgemm;
  if (A_l) {
    // B_expected = alpha * op(A) * B + beta * C = 1 * op(A) * B + 0 * C
    vgemm.A_t = (trans != 'N') && (trans != 'n');
    vgemm.B_t = false;
    vgemm.A_c = (trans == 'C') || (trans == 'c');
    vgemm.B_c = false;
    vgemm.A   = A_ref;
    vgemm.B   = B;
  } else {
    // B_expected = alpha * B * op(A) + beta * C = 1 * B * op(A) + 0 * C
    vgemm.A_t = false;
    vgemm.B_t = (trans != 'N') && (trans != 'n');
    vgemm.A_c = false;
    vgemm.B_c = (trans == 'C') || (trans == 'c');
    vgemm.A   = B;
    vgemm.B   = A_ref;
  }
  vgemm.N     = N;
  vgemm.K     = K;
  vgemm.C     = B_expected;  // out
  vgemm.alpha = alpha;
  vgemm.beta  = beta;
  Kokkos::parallel_for("KokkosBlas::Test::trmm_VanillaGEMM",
                       Kokkos::TeamPolicy<execution_space>(
                           M, Kokkos::AUTO, KokkosKernels::Impl::kk_get_max_vector_size<execution_space>()),
                       vgemm);
  Kokkos::deep_copy(host_B_expected, B_expected);

  KokkosBlas::trmm(&side, &uplo, &trans, &diag, alpha, A, B);
  Kokkos::deep_copy(host_B_actual, B);

  // Compute absolute tolerance for B entries based on how its entries get computed as a
  // length K dot product. Take upper bound for that and add a small constant fudge factor.
  const ScalarA rand_max     = Kokkos::rand<Kokkos::Random_XorShift64<execution_space>, ScalarA>::max();
  const mag_type val_max     = APT::abs(rand_max);
  const mag_type diag_max    = APT::abs(rand_max + ScalarA(10));
  const mag_type abs_dot_max = (diag_max + mag_type(K - 1) * val_max) * val_max;
  const mag_type tol         = mag_type(4) * mag_type(K + 3) * APT::epsilon() * APT::abs(ScalarA(alpha)) * abs_dot_max;

  bool test_flag = true;
  for (int i = 0; i < M; i++) {
    for (int j = 0; j < N; j++) {
      if (APT::abs(host_B_actual(i, j) - host_B_expected(i, j)) > tol) {
        test_flag = false;
        // printf("   Error: tol ( %g ), abs_result( %.15lf ) != abs_solution(
        // %.15lf ) (abs result-solution %g) at (i %d, j %d)\n", tol,
        // APT::abs(host_B_actual(i,j)), APT::abs(B_expected(i,j)),
        // APT::abs(host_B_actual(i,j) - B_expected(i,j)), i, j);
        break;
      }
    }
    if (!test_flag) break;
  }
  ASSERT_EQ(test_flag, true);
}
}  // namespace Test

template <class ScalarA, class ScalarB, class Device>
int test_trmm(char side, char uplo, char trans, char diag, ScalarA alpha) {
#if defined(KOKKOSKERNELS_INST_LAYOUTLEFT) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))
  using view_type_a_ll = Kokkos::View<ScalarA**, Kokkos::LayoutLeft, Device>;
  using view_type_b_ll = Kokkos::View<ScalarB**, Kokkos::LayoutLeft, Device>;
  Test::impl_test_trmm<ScalarA, view_type_a_ll, view_type_b_ll, Device>(side, uplo, trans, diag, 0, 0, alpha);
  Test::impl_test_trmm<ScalarA, view_type_a_ll, view_type_b_ll, Device>(side, uplo, trans, diag, 101, 19, alpha);
  Test::impl_test_trmm<ScalarA, view_type_a_ll, view_type_b_ll, Device>(side, uplo, trans, diag, 19, 101, alpha);
  Test::impl_test_trmm<ScalarA, view_type_a_ll, view_type_b_ll, Device>(side, uplo, trans, diag, 12, 731, alpha);
#endif

#if defined(KOKKOSKERNELS_INST_LAYOUTRIGHT) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))
  using view_type_a_lr = Kokkos::View<ScalarA**, Kokkos::LayoutRight, Device>;
  using view_type_b_lr = Kokkos::View<ScalarB**, Kokkos::LayoutRight, Device>;
  Test::impl_test_trmm<ScalarA, view_type_a_lr, view_type_b_lr, Device>(side, uplo, trans, diag, 0, 0, alpha);
  Test::impl_test_trmm<ScalarA, view_type_a_lr, view_type_b_lr, Device>(side, uplo, trans, diag, 101, 19, alpha);
  Test::impl_test_trmm<ScalarA, view_type_a_lr, view_type_b_lr, Device>(side, uplo, trans, diag, 19, 101, alpha);
  Test::impl_test_trmm<ScalarA, view_type_a_lr, view_type_b_lr, Device>(side, uplo, trans, diag, 12, 731, alpha);
#endif

  return 1;
}

#if defined(KOKKOSKERNELS_INST_HALF) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS) && !KOKKOS_HALF_T_IS_FLOAT)
TEST_F(TestCategory, trmm_half) {
  using half_t = Kokkos::Experimental::half_t;
  Kokkos::Profiling::pushRegion("KokkosBlas::Test::trmm_half");
  std::vector<half_t> alphas = {half_t(1.0f), half_t(4.5f)};
  for (half_t alpha : alphas) {
    for (char side : {'L', 'R'}) {
      for (char uplo : {'L', 'U'}) {
        for (char trans : {'N', 'T'}) {
          for (char diag : {'N', 'U'}) {
            test_trmm<half_t, half_t, TestDevice>(side, uplo, trans, diag, alpha);
          }
        }
      }
    }
  }
  Kokkos::Profiling::popRegion();
}
#endif

#if defined(KOKKOSKERNELS_INST_FLOAT) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))
TEST_F(TestCategory, trmm_float) {
  Kokkos::Profiling::pushRegion("KokkosBlas::Test::trmm_float");
  std::vector<float> alphas = {1.0f, 4.5f};
  for (float alpha : alphas) {
    for (char side : {'L', 'R'}) {
      for (char uplo : {'L', 'U'}) {
        for (char trans : {'N', 'T'}) {
          for (char diag : {'N', 'U'}) {
            test_trmm<float, float, TestDevice>(side, uplo, trans, diag, alpha);
          }
        }
      }
    }
  }
  Kokkos::Profiling::popRegion();
}
#endif

#if defined(KOKKOSKERNELS_INST_DOUBLE) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))
TEST_F(TestCategory, trmm_double) {
  Kokkos::Profiling::pushRegion("KokkosBlas::Test::trmm_double");
  std::vector<double> alphas = {1.0, 4.5};
  for (double alpha : alphas) {
    for (char side : {'L', 'R'}) {
      for (char uplo : {'L', 'U'}) {
        for (char trans : {'N', 'T'}) {
          for (char diag : {'N', 'U'}) {
            test_trmm<double, double, TestDevice>(side, uplo, trans, diag, alpha);
          }
        }
      }
    }
  }
  Kokkos::Profiling::popRegion();
}
#endif

#if defined(KOKKOSKERNELS_INST_COMPLEX_DOUBLE) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))
TEST_F(TestCategory, trmm_complex_double) {
  std::vector<Kokkos::complex<double>> alphas = {Kokkos::complex<double>(1.0, 0.0), Kokkos::complex<double>(4.5, 0.0)};
  for (Kokkos::complex<double> alpha : alphas) {
    for (char side : {'L', 'R'}) {
      for (char uplo : {'L', 'U'}) {
        for (char trans : {'N', 'C'}) {
          for (char diag : {'N', 'U'}) {
            std::ostringstream oss;
            oss << "KokkosBlas::Test::trmm_complex_double_" << side << uplo << trans << diag;
            Kokkos::Profiling::pushRegion(oss.str());
            test_trmm<Kokkos::complex<double>, Kokkos::complex<double>, TestDevice>(side, uplo, trans, diag, alpha);
            Kokkos::Profiling::popRegion();
          }
        }
      }
    }
  }
}
#endif

#if defined(KOKKOSKERNELS_INST_COMPLEX_FLOAT) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))
TEST_F(TestCategory, trmm_complex_float) {
  std::vector<Kokkos::complex<float>> alphas = {Kokkos::complex<float>(1.0f, 0.0f), Kokkos::complex<float>(4.5f, 0.0f)};
  for (Kokkos::complex<float> alpha : alphas) {
    for (char side : {'L', 'R'}) {
      for (char uplo : {'L', 'U'}) {
        for (char trans : {'N', 'C'}) {
          for (char diag : {'N', 'U'}) {
            std::ostringstream oss;
            oss << "KokkosBlas::Test::trmm_complex_float_" << side << uplo << trans << diag;
            Kokkos::Profiling::pushRegion(oss.str());
            test_trmm<Kokkos::complex<float>, Kokkos::complex<float>, TestDevice>(side, uplo, trans, diag, alpha);
            Kokkos::Profiling::popRegion();
          }
        }
      }
    }
  }
}
#endif
