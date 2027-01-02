// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project
#if !defined(TEST_HIP_SPARSE_CPP) && !defined(TEST_SYCL_SPARSE_CPP) && \
    (!defined(TEST_CUDA_SPARSE_CPP) || (defined(TEST_CUDA_SPARSE_CPP) && defined(KOKKOS_ENABLE_CUDA_UVM)))

#include <gtest/gtest.h>
#include <Kokkos_Core.hpp>
#include <Kokkos_Random.hpp>

#include <KokkosSparse_trsv.hpp>
#include <KokkosSparse_spmv.hpp>
#include <KokkosKernels_TestUtils.hpp>
#include <KokkosKernels_IOUtils.hpp>
#include <KokkosSparse_IOUtils.hpp>

#include <KokkosKernels_Utils.hpp>

typedef Kokkos::complex<double> kokkos_complex_double;
typedef Kokkos::complex<float> kokkos_complex_float;

namespace Test {

template <typename Crs>
void setWellConditionedValues(Crs& mat) {
  using scalar_t   = typename Crs::non_const_value_type;
  using lno_t      = typename Crs::ordinal_type;
  using size_type  = typename Crs::size_type;
  using exec_space = typename Crs::execution_space;
  auto row_map     = mat.graph.row_map;
  auto entries     = mat.graph.entries;
  auto values      = mat.values;
  Kokkos::parallel_for(
      "setWellConditionedValues", Kokkos::RangePolicy<exec_space>(0, mat.numRows()), KOKKOS_LAMBDA(lno_t i) {
        for (size_type j = row_map(i); j < row_map(i + 1); ++j) {
          if (entries(j) == i) {
            // Note BMK: this test always uses unit diagonals for all scalar types
            values(j) = KokkosKernels::ArithTraits<scalar_t>::one();
          } else
            values(j) = scalar_t(-0.1);
        }
      });
}

template <typename Crs, typename LUType, typename size_type,
          typename std::enable_if<is_crs_matrix<LUType>::value>::type* = nullptr>
LUType get_LU(char l_or_u, int n, size_type& nnz, int row_size_variance, int bandwidth, int, bool unit_diag) {
  auto LU = KokkosSparse::Impl::kk_generate_triangular_sparse_matrix<Crs>(l_or_u, unit_diag, n, n, nnz,
                                                                          row_size_variance, bandwidth);

  if constexpr (TestUtils::is_half_v<typename Crs::non_const_value_type>) setWellConditionedValues(LU);
  return LU;
}

template <typename Crs, typename LUType, typename size_type,
          typename std::enable_if<is_bsr_matrix<LUType>::value>::type* = nullptr>
LUType get_LU(char l_or_u, int n, size_type& nnz, int row_size_variance, int bandwidth, int block_size,
              bool unit_diag) {
  auto LU_unblocked = KokkosSparse::Impl::kk_generate_triangular_sparse_matrix<Crs>(l_or_u, unit_diag, n, n, nnz,
                                                                                    row_size_variance, bandwidth);
  if constexpr (TestUtils::is_half_v<typename Crs::non_const_value_type>) setWellConditionedValues(LU_unblocked);

  // Convert to BSR
  LUType LU(LU_unblocked, block_size);

  return LU;
}

template <typename scalar_t, typename lno_t, typename size_type, typename layout, typename device>
struct TrsvTest {
  using View2D          = Kokkos::View<scalar_t**, layout, device>;
  using execution_space = typename device::execution_space;

  using Crs = CrsMatrix<scalar_t, lno_t, device, void, size_type>;
  using Bsr = BsrMatrix<scalar_t, lno_t, device, void, size_type>;

  // TODO: remove this once MD develop branch is merge.
  // The below functionolity exists in SparseUtils.
  template <bool UseBlocks, typename sp_matrix_type>
  static void check_trsv_mv(sp_matrix_type input_mat, View2D x, View2D b, View2D expected_x, int numMV,
                            const char uplo[], const char trans[], const char diag[]) {
    double eps =
        (std::is_same<scalar_t, float>::value ? 2 * 1e-2
         : (std::is_same<scalar_t, std::complex<float>>::value || std::is_same<scalar_t, Kokkos::complex<float>>::value)
             ? 2 * 1e-1
             : (TestUtils::is_half_v<scalar_t> ? 0.5 : 1e-7));

    Kokkos::fence();
    KokkosSparse::trsv(uplo, trans, diag, input_mat, b, x);

    for (int i = 0; i < numMV; ++i) {
      auto x_i = Kokkos::subview(x, Kokkos::ALL(), i);

      auto expected_x_i = Kokkos::subview(expected_x, Kokkos::ALL(), i);

      EXPECT_NEAR_KK_1DVIEW(expected_x_i, x_i, eps);
    }
  }

  template <bool UseBlocks>
  static void test_trsv_mv(lno_t numRows, size_type nnz, lno_t bandwidth, lno_t row_size_variance, int numMV) {
    using sp_matrix_type = std::conditional_t<UseBlocks, Bsr, Crs>;

    constexpr auto block_size = UseBlocks ? 10 : 1;

    lno_t numCols = numRows;

    View2D b_x("A", numRows, numMV);
    View2D b_y("B", numCols, numMV);
    View2D b_x_copy("B", numCols, numMV);

    Kokkos::Random_XorShift64_Pool<execution_space> rand_pool(13718);
    Kokkos::fill_random(b_x_copy, rand_pool, scalar_t(TestUtils::is_half_v<scalar_t> ? 1 : 10));

    scalar_t alpha = 1;
    scalar_t beta  = 0;

    // this function creates a dense lower and upper triangular matrix.
    // Non-unit diagonal: test with diag="N"
    auto lower_part =
        get_LU<Crs, sp_matrix_type, size_type>('L', numRows, nnz, row_size_variance, bandwidth, block_size, false);

    TestUtils::shuffleMatrixEntries(lower_part.graph.row_map, lower_part.graph.entries, lower_part.values, block_size);

    KokkosSparse::spmv("N", alpha, lower_part, b_x_copy, beta, b_y);
    check_trsv_mv<UseBlocks>(lower_part, b_x, b_y, b_x_copy, numMV, "L", "N", "N");

    if (!UseBlocks) {
      KokkosSparse::spmv("T", alpha, lower_part, b_x_copy, beta, b_y);
      check_trsv_mv<UseBlocks>(lower_part, b_x, b_y, b_x_copy, numMV, "L", "T", "N");
    }

    auto upper_part =
        get_LU<Crs, sp_matrix_type, size_type>('U', numRows, nnz, row_size_variance, bandwidth, block_size, false);

    TestUtils::shuffleMatrixEntries(upper_part.graph.row_map, upper_part.graph.entries, upper_part.values, block_size);

    KokkosSparse::spmv("N", alpha, upper_part, b_x_copy, beta, b_y);
    check_trsv_mv<UseBlocks>(upper_part, b_x, b_y, b_x_copy, numMV, "U", "N", "N");

    if (!UseBlocks) {
      KokkosSparse::spmv("T", alpha, upper_part, b_x_copy, beta, b_y);
      check_trsv_mv<UseBlocks>(upper_part, b_x, b_y, b_x_copy, numMV, "U", "T", "N");
    }

    // Unit diagonal: test with diag="U"
    if (!UseBlocks) {
      auto lower_part_unit =
          get_LU<Crs, sp_matrix_type, size_type>('L', numRows, nnz, row_size_variance, bandwidth, block_size, true);

      TestUtils::shuffleMatrixEntries(lower_part_unit.graph.row_map, lower_part_unit.graph.entries,
                                      lower_part_unit.values, block_size);

      KokkosSparse::spmv("N", alpha, lower_part_unit, b_x_copy, beta, b_y);
      check_trsv_mv<UseBlocks>(lower_part_unit, b_x, b_y, b_x_copy, numMV, "L", "N", "U");

      KokkosSparse::spmv("T", alpha, lower_part_unit, b_x_copy, beta, b_y);
      check_trsv_mv<UseBlocks>(lower_part_unit, b_x, b_y, b_x_copy, numMV, "L", "T", "U");

      auto upper_part_unit =
          get_LU<Crs, sp_matrix_type, size_type>('U', numRows, nnz, row_size_variance, bandwidth, block_size, true);

      TestUtils::shuffleMatrixEntries(upper_part_unit.graph.row_map, upper_part_unit.graph.entries,
                                      upper_part_unit.values, block_size);

      KokkosSparse::spmv("N", alpha, upper_part_unit, b_x_copy, beta, b_y);
      check_trsv_mv<UseBlocks>(upper_part_unit, b_x, b_y, b_x_copy, numMV, "U", "N", "U");

      KokkosSparse::spmv("T", alpha, upper_part_unit, b_x_copy, beta, b_y);
      check_trsv_mv<UseBlocks>(upper_part_unit, b_x, b_y, b_x_copy, numMV, "U", "T", "U");
    }
  }
};

}  // namespace Test

template <typename scalar_t, typename lno_t, typename size_type, typename layout, typename device>
void test_trsv_mv() {
  using TestStruct = Test::TrsvTest<scalar_t, lno_t, size_type, layout, device>;
  // Use smaller problems for half_t to avoid large accumulated rounding errors
  if constexpr (TestUtils::is_half_v<scalar_t>) {
    TestStruct::template test_trsv_mv<false>(50, 50 * 15, 35, 5, 1);
    TestStruct::template test_trsv_mv<false>(50, 50 * 15, 35, 5, 3);
    GTEST_SKIP() << "Block (BSR) trsv_mv cases are not run for half_t; small CRS cases ran";
  }
  TestStruct::template test_trsv_mv<false>(1000, 1000 * 30, 200, 10, 1);
  TestStruct::template test_trsv_mv<false>(800, 800 * 30, 100, 10, 5);
  TestStruct::template test_trsv_mv<false>(400, 400 * 20, 100, 5, 10);
  TestStruct::template test_trsv_mv<true>(1000, 1000 * 30, 200, 10, 1);
  TestStruct::template test_trsv_mv<true>(800, 800 * 30, 100, 10, 5);
  TestStruct::template test_trsv_mv<true>(400, 400 * 20, 100, 5, 10);
}

// Note BMK 7-22: the matrix generator used by this test always
// generates a dense triangle. It ignores bandwidth, nnz and row size variance.

#define EXECUTE_TEST_MV(SCALAR, ORDINAL, OFFSET, LAYOUT, DEVICE)                                     \
  TEST_F(TestCategory, sparse##_##trsv_mv##_##SCALAR##_##ORDINAL##_##OFFSET##_##LAYOUT##_##DEVICE) { \
    test_trsv_mv<SCALAR, ORDINAL, OFFSET, Kokkos::LAYOUT, DEVICE>();                                 \
  }

#if defined(KOKKOSKERNELS_INST_LAYOUTLEFT) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))

#define KOKKOSKERNELS_EXECUTE_TEST(SCALAR, ORDINAL, OFFSET, DEVICE) \
  EXECUTE_TEST_MV(SCALAR, ORDINAL, OFFSET, LayoutLeft, TestDevice)

#include <Test_Common_Test_All_Type_Combos.hpp>

#undef KOKKOSKERNELS_EXECUTE_TEST

#endif  // KOKKOSKERNELS_INST_LAYOUTLEFT

#if defined(KOKKOSKERNELS_INST_LAYOUTRIGHT) || \
    (!defined(KOKKOSKERNELS_ETI_ONLY) && !defined(KOKKOSKERNELS_IMPL_CHECK_ETI_CALLS))

#define KOKKOSKERNELS_EXECUTE_TEST(SCALAR, ORDINAL, OFFSET, DEVICE) \
  EXECUTE_TEST_MV(SCALAR, ORDINAL, OFFSET, LayoutRight, TestDevice)

#include <Test_Common_Test_All_Type_Combos.hpp>

#undef KOKKOSKERNELS_EXECUTE_TEST

#endif  // KOKKOSKERNELS_INST_LAYOUTRIGHT

#undef EXECUTE_TEST_MV

#endif  // check for CUDA and UVM
