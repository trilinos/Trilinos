// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project
#include "gtest/gtest.h"
#include "Kokkos_Core.hpp"
#include "Kokkos_Random.hpp"

#include "KokkosBatched_Trmm_Decl.hpp"
#include "KokkosBatched_Trmm_Serial_Impl.hpp"

#include "KokkosKernels_TestUtils.hpp"

#include <chrono>

using namespace KokkosBatched;

namespace Test {
namespace Trmm {

template <class ViewTypeA, class ViewTypeB, class ViewTypeC, class ExecutionSpace>
struct VanillaGEMM {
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

template <typename S, typename U, typename T, typename D>
struct ParamTag {
  typedef S side;
  typedef U uplo;
  typedef T trans;
  typedef D diag;
};

template <typename DeviceType, typename ViewType, typename ScalarType, typename ParamTagType, typename AlgoTagType>
struct Functor_TestBatchedSerialTrmm {
  using execution_space = typename DeviceType::execution_space;
  ViewType _a, _b;

  ScalarType _alpha;

  KOKKOS_INLINE_FUNCTION
  Functor_TestBatchedSerialTrmm(const ScalarType alpha, const ViewType& a, const ViewType& b)
      : _a(a), _b(b), _alpha(alpha) {}

  KOKKOS_INLINE_FUNCTION
  void operator()(const ParamTagType&, const int k) const {
    auto aa = Kokkos::subview(_a, k, Kokkos::ALL(), Kokkos::ALL());
    auto bb = Kokkos::subview(_b, k, Kokkos::ALL(), Kokkos::ALL());

    SerialTrmm<typename ParamTagType::side, typename ParamTagType::uplo, typename ParamTagType::trans,
               typename ParamTagType::diag, AlgoTagType>::invoke(_alpha, aa, bb);
  }

  inline void run() {
    typedef typename ViewType::value_type value_type;
    std::string name_region("KokkosBatched::Test::SerialTrmm");
    const std::string name_value_type = KokkosKernels::ArithTraits<value_type>::name();
    std::string name                  = name_region + name_value_type;
    Kokkos::Profiling::pushRegion(name.c_str());
    Kokkos::RangePolicy<execution_space, ParamTagType> policy(0, _a.extent(0));
    Kokkos::parallel_for(name.c_str(), policy, *this);
    Kokkos::Profiling::popRegion();
  }
};

template <typename DeviceType, typename ViewType, typename ScalarType, typename ParamTagType, typename AlgoTagType>
void impl_test_batched_trmm(const int N, const int nRows, const int nCols, const char* trans) {
  typedef typename ViewType::value_type value_type;
  typedef typename DeviceType::execution_space execution_space;
  typedef KokkosKernels::ArithTraits<value_type> ats;

  ScalarType alpha(1.0);
  ScalarType beta(0.0);

  const bool is_side_right = std::is_same<typename ParamTagType::side, Side::Right>::value;
  const bool is_A_lower    = std::is_same<typename ParamTagType::uplo, Uplo::Lower>::value;
  const int K              = is_side_right ? nCols : nRows;
  ViewType A("A", N, K, K), B_actual("B_actual", N, nRows, nCols), B_expected("B_expected", N, nRows, nCols);
  typename ViewType::host_mirror_type A_host          = Kokkos::create_mirror_view(A);
  typename ViewType::host_mirror_type B_actual_host   = Kokkos::create_mirror_view(B_actual);
  typename ViewType::host_mirror_type B_expected_host = Kokkos::create_mirror_view(B_expected);
  uint64_t seed = std::chrono::high_resolution_clock::now().time_since_epoch().count();

  using ViewTypeSubA = decltype(Kokkos::subview(A, 0, Kokkos::ALL(), Kokkos::ALL()));
  using ViewTypeSubB = decltype(Kokkos::subview(B_actual, 0, Kokkos::ALL(), Kokkos::ALL()));

  Kokkos::Random_XorShift64_Pool<execution_space> rand_pool(seed);

  const bool is_unit_diag = std::is_same<typename ParamTagType::diag, Diag::Unit>::value;

  // Initialize A with random numbers
  Kokkos::fill_random(A, rand_pool, Kokkos::rand<Kokkos::Random_XorShift64<execution_space>, ScalarType>::max());
  // Initialize As diag with A(i,i)+10.
  // For Diag::Unit, trmm must not read these entries: it should behave as if they were 1.
  // Storing non-unit values here checks that (e.g. A holds an in-place LU factorization).
  Kokkos::parallel_for(
      "KokkosBatched::Test::InitDiagTRMM", Kokkos::MDRangePolicy<execution_space, Kokkos::Rank<2>>({0, 0}, {N, K}),
      KOKKOS_LAMBDA(const int k, const int i) { A(k, i, i) += ScalarType(10); });
  Kokkos::fill_random(B_actual, rand_pool, Kokkos::rand<Kokkos::Random_XorShift64<execution_space>, ScalarType>::max());
  Kokkos::deep_copy(B_expected, B_actual);
  Kokkos::deep_copy(A_host, A);
  // Make A_host a lower triangle
  for (int k = 0; k < N; k++) {
    if (is_A_lower) {
      for (int i = 0; i < K - 1; i++)
        for (int j = i + 1; j < K; j++) A_host(k, i, j) = ScalarType(0);
    } else {
      // Make A_host a upper triangle
      for (int i = 1; i < K; i++)
        for (int j = 0; j < i; j++) A_host(k, i, j) = ScalarType(0);
    }
  }
  Kokkos::deep_copy(A, A_host);

  // A_ref is the triangular matrix that A represents given diag: identical to A for Diag::NonUnit,
  // and A with its diagonal replaced by ones for Diag::Unit.
  ViewType A_ref("A_ref", N, K, K);
  Kokkos::deep_copy(A_ref, A);
  if (is_unit_diag) {
    Kokkos::parallel_for(
        "KokkosBatched::Test::UnitDiagTRMM", Kokkos::MDRangePolicy<execution_space, Kokkos::Rank<2>>({0, 0}, {N, K}),
        KOKKOS_LAMBDA(const int k, const int i) { A_ref(k, i, i) = ScalarType(1); });
  }

  if (!is_side_right) {
    // B_expected = alpha * op(A) * B + beta * C = 1 * op(A) * B + 0 * C
    struct VanillaGEMM<ViewTypeSubA, ViewTypeSubB, ViewTypeSubB, execution_space> vgemm;
    vgemm.A_t   = (trans[0] != 'N') && (trans[0] != 'n');
    vgemm.B_t   = false;
    vgemm.A_c   = (trans[0] == 'C') || (trans[0] == 'c');
    vgemm.B_c   = false;
    vgemm.N     = nCols;
    vgemm.K     = K;
    vgemm.alpha = alpha;
    vgemm.beta  = beta;
    for (int i = 0; i < N; i++) {
      vgemm.A = Kokkos::subview(A_ref, i, Kokkos::ALL(), Kokkos::ALL());
      vgemm.B = Kokkos::subview(B_actual, i, Kokkos::ALL(), Kokkos::ALL());
      vgemm.C = Kokkos::subview(B_expected, i, Kokkos::ALL(), Kokkos::ALL());
      Kokkos::parallel_for("KokkosBlas::Test::VanillaGEMM",
                           Kokkos::TeamPolicy<execution_space>(nRows, Kokkos::AUTO, 16), vgemm);
    }
  } else {
    // B_expected = alpha * B * op(A) + beta * C = 1 * B * op(A) + 0 * C
    struct VanillaGEMM<ViewTypeSubB, ViewTypeSubA, ViewTypeSubB, execution_space> vgemm;
    vgemm.A_t   = false;
    vgemm.B_t   = (trans[0] != 'N') && (trans[0] != 'n');
    vgemm.A_c   = false;
    vgemm.B_c   = (trans[0] == 'C') || (trans[0] == 'c');
    vgemm.N     = nCols;
    vgemm.K     = K;
    vgemm.alpha = alpha;
    vgemm.beta  = beta;
    for (int i = 0; i < N; i++) {
      vgemm.A = Kokkos::subview(B_actual, i, Kokkos::ALL(), Kokkos::ALL());
      vgemm.B = Kokkos::subview(A_ref, i, Kokkos::ALL(), Kokkos::ALL());
      vgemm.C = Kokkos::subview(B_expected, i, Kokkos::ALL(), Kokkos::ALL());
      Kokkos::parallel_for("KokkosBlas::Test::VanillaGEMM",
                           Kokkos::TeamPolicy<execution_space>(nRows, Kokkos::AUTO, 16), vgemm);
    }
  }

  Functor_TestBatchedSerialTrmm<DeviceType, ViewType, ScalarType, ParamTagType, Algo::Trmm::Unblocked>(alpha, A,
                                                                                                       B_actual)
      .run();

  // trmm must not modify A (including its diagonal, which for Diag::Unit must not even be read)
  {
    typename ViewType::host_mirror_type A_after_host = Kokkos::create_mirror_view(A);
    Kokkos::deep_copy(A_after_host, A);
    bool A_modified = false;
    for (int k = 0; k < N; ++k)
      for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j)
          if (A_after_host(k, i, j) != A_host(k, i, j)) A_modified = true;
    EXPECT_FALSE(A_modified) << "SerialTrmm modified A";
  }

  Kokkos::deep_copy(B_actual_host, B_actual);
  Kokkos::deep_copy(B_expected_host, B_expected);

  // Compute absolute tolerance for B entries based on how its entries get computed as a
  // length K dot product. Take upper bound for that and add a small constant fudge factor.
  typedef typename ats::mag_type mag_type;
  const ScalarType rand_max  = Kokkos::rand<Kokkos::Random_XorShift64<execution_space>, ScalarType>::max();
  const mag_type val_max     = ats::abs(rand_max);
  const mag_type diag_max    = ats::abs(rand_max + ScalarType(10));
  const mag_type abs_dot_max = (diag_max + mag_type(K - 1) * val_max) * val_max;
  const mag_type tol         = mag_type(4) * mag_type(K + 2) * ats::epsilon() * abs_dot_max;
  bool fail_flag             = false;

  for (int k = 0; k < N; ++k) {
    for (int i = 0; i < nRows; ++i) {
      for (int j = 0; j < nCols; ++j) {
        if (ats::abs(B_actual_host(k, i, j) - B_expected_host(k, i, j)) > tol) {
          fail_flag = true;
        }
      }
    }
  }

  ASSERT_EQ(fail_flag, false);
}
}  // namespace Trmm
}  // namespace Test

template <typename DeviceType, typename ValueType, typename ScalarType, typename ParamTagType, typename AlgoTagType>
int test_batched_trmm(int batchSize = 512) {
  char trans = std::is_same<typename ParamTagType::trans, Trans::NoTranspose>::value     ? 'N'
               : std::is_same<typename ParamTagType::trans, Trans::Transpose>::value     ? 'T'
               : std::is_same<typename ParamTagType::trans, Trans::ConjTranspose>::value ? 'C'
                                                                                         : 'E';
#if defined(KOKKOSKERNELS_INST_LAYOUTLEFT)
  {
    typedef Kokkos::View<ValueType***, Kokkos::LayoutLeft, DeviceType> ViewType;
    Test::Trmm::impl_test_batched_trmm<DeviceType, ViewType, ScalarType, ParamTagType, AlgoTagType>(0, 10, 4, &trans);
    for (int i = 0; i < 10; ++i) {
      // printf("Testing: LayoutLeft,  Blksize %d\n", i);
      Test::Trmm::impl_test_batched_trmm<DeviceType, ViewType, ScalarType, ParamTagType, AlgoTagType>(batchSize, i, 4,
                                                                                                      &trans);
      Test::Trmm::impl_test_batched_trmm<DeviceType, ViewType, ScalarType, ParamTagType, AlgoTagType>(batchSize, i, 1,
                                                                                                      &trans);
    }
  }
#endif
#if defined(KOKKOSKERNELS_INST_LAYOUTRIGHT)
  {
    typedef Kokkos::View<ValueType***, Kokkos::LayoutRight, DeviceType> ViewType;
    Test::Trmm::impl_test_batched_trmm<DeviceType, ViewType, ScalarType, ParamTagType, AlgoTagType>(0, 10, 4, &trans);
    for (int i = 0; i < 10; ++i) {
      // printf("Testing: LayoutRight, Blksize %d\n", i);
      Test::Trmm::impl_test_batched_trmm<DeviceType, ViewType, ScalarType, ParamTagType, AlgoTagType>(batchSize, i, 4,
                                                                                                      &trans);
      Test::Trmm::impl_test_batched_trmm<DeviceType, ViewType, ScalarType, ParamTagType, AlgoTagType>(batchSize, i, 1,
                                                                                                      &trans);
    }
  }
#endif

  return 0;
}
