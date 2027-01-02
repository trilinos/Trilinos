// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// SPDX-FileCopyrightText: Copyright Contributors to the Kokkos project

#ifndef KOKKOSPARSE_SPGEMM_NUMERIC_TPL_SPEC_DECL_HPP_
#define KOKKOSPARSE_SPGEMM_NUMERIC_TPL_SPEC_DECL_HPP_

#ifdef KOKKOSKERNELS_ENABLE_TPL_CUSPARSE
#include "cusparse.h"
#include "KokkosSparse_Utils_cusparse.hpp"
#endif

#ifdef KOKKOSKERNELS_ENABLE_TPL_ROCSPARSE
#include "rocsparse/rocsparse.h"
#include "KokkosSparse_Utils_rocsparse.hpp"
#endif

#ifdef KOKKOSKERNELS_ENABLE_TPL_MKL
#include "KokkosSparse_Utils_mkl.hpp"
#include "mkl_spblas.h"
#endif

namespace KokkosSparse {
namespace Impl {

#ifdef KOKKOSKERNELS_ENABLE_TPL_CUSPARSE
#if (CUSPARSE_VERSION < 12710)

// CUDA 11.x and 12.x support generic API with reuse (full symbolic/numeric
// separation). Newer cuSPARSE versions deprecate the SpGEMMreuse entry points,
// so those versions use the non-reuse generic path below instead.
template <typename KernelHandle, typename lno_t, typename ConstRowMapType, typename ConstEntriesType,
          typename ConstValuesType, typename EntriesType, typename ValuesType>
void spgemm_numeric_cusparse(KernelHandle *handle, lno_t /*m*/, lno_t /*n*/, lno_t /*k*/,
                             const ConstRowMapType &row_mapA, const ConstEntriesType &entriesA,
                             const ConstValuesType &valuesA, const ConstRowMapType &row_mapB,
                             const ConstEntriesType &entriesB, const ConstValuesType &valuesB,
                             const ConstRowMapType &row_mapC, const EntriesType &entriesC, const ValuesType &valuesC) {
  using scalar_type = typename KernelHandle::nnz_scalar_t;
  using size_type   = typename KernelHandle::size_type;
  auto h            = handle->get_cusparse_spgemm_handle();

  if (handle->get_c_nnz() == size_type(0)) {
    // Handle empty C case. entriesC and valuesC have extent 0 so nothing needs
    // to be done for them, but we must populate row_mapC to zeros if not
    // already done.
    if (!handle->are_rowptrs_computed()) {
      Kokkos::View<size_type *, typename ConstRowMapType::device_type, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
          row_mapC_nonconst(const_cast<size_type *>(row_mapC.data()), row_mapC.extent(0));
      Kokkos::deep_copy(typename KernelHandle::HandleExecSpace(), row_mapC_nonconst, size_type(0));
      handle->set_computed_rowptrs();
    }
    handle->set_computed_entries();
    handle->set_call_numeric();
    return;
  }

  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(
      cusparseCsrSetPointers(h->descr_A, (void *)row_mapA.data(), (void *)entriesA.data(), (void *)valuesA.data()));

  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(
      cusparseCsrSetPointers(h->descr_B, (void *)row_mapB.data(), (void *)entriesB.data(), (void *)valuesB.data()));

  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(
      cusparseCsrSetPointers(h->descr_C, (void *)row_mapC.data(), (void *)entriesC.data(), (void *)valuesC.data()));

  if (!handle->are_entries_computed()) {
    if (!h->buffer5) {
      // If symbolic was previously called with computeRowptrs=true, then
      // buffer5 will have already been allocated to the correct size. Otherwise
      // size and allocate it here.
      KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseSpGEMMreuse_copy(h->cusparseHandle, h->opA, h->opB, h->descr_A,
                                                                    h->descr_B, h->descr_C, h->alg, h->spgemmDescr,
                                                                    &h->bufferSize5, nullptr));
      KOKKOS_IMPL_CUDA_SAFE_CALL(cudaMalloc((void **)&h->buffer5, h->bufferSize5));
    }
    KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseSpGEMMreuse_copy(h->cusparseHandle, h->opA, h->opB, h->descr_A,
                                                                  h->descr_B, h->descr_C, h->alg, h->spgemmDescr,
                                                                  &h->bufferSize5, h->buffer5));
    handle->set_computed_rowptrs();
    handle->set_computed_entries();
  }

  // C' = alpha * opA(A) * opB(B) + beta * C
  const auto alpha = KokkosKernels::ArithTraits<scalar_type>::one();
  const auto beta  = KokkosKernels::ArithTraits<scalar_type>::zero();

  // alpha, beta are on host, but since we use singleton on the cusparse
  // handle, we save/restore the pointer mode to not interference with
  // others' use
  cusparsePointerMode_t oldPtrMode;
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseGetPointerMode(h->cusparseHandle, &oldPtrMode));
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseSetPointerMode(h->cusparseHandle, CUSPARSE_POINTER_MODE_HOST));
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseSpGEMMreuse_compute(h->cusparseHandle, h->opA, h->opB, &alpha,
                                                                   h->descr_A, h->descr_B, &beta, h->descr_C,
                                                                   h->scalarType, h->alg, h->spgemmDescr));
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseSetPointerMode(h->cusparseHandle, oldPtrMode));
  handle->set_call_numeric();
}

#else

// cuSPARSE versions that deprecate SpGEMMreuse use this SpGEMM interface instead.
template <typename KernelHandle, typename lno_t, typename ConstRowMapType, typename ConstEntriesType,
          typename ConstValuesType, typename EntriesType, typename ValuesType>
void spgemm_numeric_cusparse(KernelHandle *handle, lno_t /*m*/, lno_t /*n*/, lno_t /*k*/,
                             const ConstRowMapType &row_mapA, const ConstEntriesType &entriesA,
                             const ConstValuesType &valuesA, const ConstRowMapType &row_mapB,
                             const ConstEntriesType &entriesB, const ConstValuesType &valuesB,
                             const ConstRowMapType &row_mapC, const EntriesType &entriesC, const ValuesType &valuesC) {
  using scalar_type = typename KernelHandle::nnz_scalar_t;
  auto h            = handle->get_cusparse_spgemm_handle();
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(
      cusparseCsrSetPointers(h->descr_A, (void *)row_mapA.data(), (void *)entriesA.data(), (void *)valuesA.data()));
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(
      cusparseCsrSetPointers(h->descr_B, (void *)row_mapB.data(), (void *)entriesB.data(), (void *)valuesB.data()));
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(
      cusparseCsrSetPointers(h->descr_C, (void *)row_mapC.data(), (void *)entriesC.data(), (void *)valuesC.data()));
  const auto alpha = KokkosKernels::ArithTraits<scalar_type>::one();
  const auto beta  = KokkosKernels::ArithTraits<scalar_type>::zero();
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseSpGEMM_compute(h->cusparseHandle, h->opA, h->opB, &alpha, h->descr_A,
                                                              h->descr_B, &beta, h->descr_C, h->scalarType, h->alg,
                                                              h->spgemmDescr, &h->bufferSize4, h->buffer4));
  KOKKOSSPARSE_IMPL_CUSPARSE_SAFE_CALL(cusparseSpGEMM_copy(h->cusparseHandle, h->opA, h->opB, &alpha, h->descr_A,
                                                           h->descr_B, &beta, h->descr_C, h->scalarType, h->alg,
                                                           h->spgemmDescr));
  handle->set_computed_entries();
  handle->set_call_numeric();
}
#endif

#define SPGEMM_NUMERIC_DECL_CUSPARSE(SCALAR, MEMSPACE)                                                                 \
  template <bool ETI_SPEC_AVAIL>                                                                                       \
  struct SPGEMM_NUMERIC<KokkosKernels::Experimental::KokkosKernelsHandle<const int, const int, const SCALAR,           \
                                                                         Kokkos::Cuda, MEMSPACE, MEMSPACE>,            \
                        Kokkos::View<const int *, KokkosKernels::default_layout,                                       \
                                     Kokkos::Device<Kokkos::Cuda, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const int *, KokkosKernels::default_layout,                                       \
                                     Kokkos::Device<Kokkos::Cuda, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const SCALAR *, KokkosKernels::default_layout,                                    \
                                     Kokkos::Device<Kokkos::Cuda, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const int *, KokkosKernels::default_layout,                                       \
                                     Kokkos::Device<Kokkos::Cuda, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const int *, KokkosKernels::default_layout,                                       \
                                     Kokkos::Device<Kokkos::Cuda, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const SCALAR *, KokkosKernels::default_layout,                                    \
                                     Kokkos::Device<Kokkos::Cuda, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const int *, KokkosKernels::default_layout,                                       \
                                     Kokkos::Device<Kokkos::Cuda, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::Cuda, MEMSPACE>,     \
                                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                         \
                        Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::Cuda, MEMSPACE>,  \
                                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                         \
                        true, ETI_SPEC_AVAIL> {                                                                        \
    using KernelHandle = KokkosKernels::Experimental::KokkosKernelsHandle<const int, const int, const SCALAR,          \
                                                                          Kokkos::Cuda, MEMSPACE, MEMSPACE>;           \
    using c_int_view_t =                                                                                               \
        Kokkos::View<const int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::Cuda, MEMSPACE>,               \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    using int_view_t = Kokkos::View<int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::Cuda, MEMSPACE>,      \
                                    Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                          \
    using c_scalar_view_t =                                                                                            \
        Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::Cuda, MEMSPACE>,            \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    using scalar_view_t =                                                                                              \
        Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::Cuda, MEMSPACE>,                  \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    static void spgemm_numeric(KernelHandle *handle, typename KernelHandle::nnz_lno_t m,                               \
                               typename KernelHandle::nnz_lno_t n, typename KernelHandle::nnz_lno_t k,                 \
                               c_int_view_t row_mapA, c_int_view_t entriesA, c_scalar_view_t valuesA, bool,            \
                               c_int_view_t row_mapB, c_int_view_t entriesB, c_scalar_view_t valuesB, bool,            \
                               c_int_view_t row_mapC, int_view_t entriesC, scalar_view_t valuesC) {                    \
      std::string label =                                                                                              \
          "KokkosSparse::spgemm_numeric[TPL_CUSPARSE," + KokkosKernels::ArithTraits<SCALAR>::name() + "]";             \
      Kokkos::Profiling::pushRegion(label);                                                                            \
      spgemm_numeric_cusparse(handle->get_spgemm_handle(), m, n, k, row_mapA, entriesA, valuesA, row_mapB, entriesB,   \
                              valuesB, row_mapC, entriesC, valuesC);                                                   \
      Kokkos::Profiling::popRegion();                                                                                  \
    }                                                                                                                  \
  };

#define SPGEMM_NUMERIC_DECL_CUSPARSE_S(SCALAR)            \
  SPGEMM_NUMERIC_DECL_CUSPARSE(SCALAR, Kokkos::CudaSpace) \
  SPGEMM_NUMERIC_DECL_CUSPARSE(SCALAR, Kokkos::CudaUVMSpace)

SPGEMM_NUMERIC_DECL_CUSPARSE_S(float)
SPGEMM_NUMERIC_DECL_CUSPARSE_S(double)
SPGEMM_NUMERIC_DECL_CUSPARSE_S(Kokkos::complex<float>)
SPGEMM_NUMERIC_DECL_CUSPARSE_S(Kokkos::complex<double>)
#endif

#ifdef KOKKOSKERNELS_ENABLE_TPL_ROCSPARSE
//=============================================================================
// Overload rocsparse_Xcsrgemm_numeric() over scalar types
#define ROCSPARSE_XCSRGEMM_NUMERIC_SPEC(scalar_type, TOKEN)                                                            \
  inline rocsparse_status rocsparse_Xcsrgemm_numeric(                                                                  \
      rocsparse_handle handle, rocsparse_operation trans_A, rocsparse_operation trans_B, rocsparse_int m,              \
      rocsparse_int n, rocsparse_int k, const scalar_type *alpha, const rocsparse_mat_descr descr_A,                   \
      rocsparse_int nnz_A, const scalar_type *csr_val_A, const rocsparse_int *csr_row_ptr_A,                           \
      const rocsparse_int *csr_col_ind_A, const rocsparse_mat_descr descr_B, rocsparse_int nnz_B,                      \
      const scalar_type *csr_val_B, const rocsparse_int *csr_row_ptr_B, const rocsparse_int *csr_col_ind_B,            \
      const scalar_type *beta, const rocsparse_mat_descr descr_D, rocsparse_int nnz_D, const scalar_type *csr_val_D,   \
      const rocsparse_int *csr_row_ptr_D, const rocsparse_int *csr_col_ind_D, const rocsparse_mat_descr descr_C,       \
      rocsparse_int nnz_C, scalar_type *csr_val_C, const rocsparse_int *csr_row_ptr_C,                                 \
      const rocsparse_int *csr_col_ind_C, const rocsparse_mat_info info_C, void *buffer) {                             \
    return rocsparse_##TOKEN##csrgemm_numeric(                                                                         \
        handle, trans_A, trans_B, m, n, k, alpha, descr_A, nnz_A, csr_val_A, csr_row_ptr_A, csr_col_ind_A, descr_B,    \
        nnz_B, csr_val_B, csr_row_ptr_B, csr_col_ind_B, beta, descr_D, nnz_D, csr_val_D, csr_row_ptr_D, csr_col_ind_D, \
        descr_C, nnz_C, csr_val_C, csr_row_ptr_C, csr_col_ind_C, info_C, buffer);                                      \
  }

ROCSPARSE_XCSRGEMM_NUMERIC_SPEC(float, s)
ROCSPARSE_XCSRGEMM_NUMERIC_SPEC(double, d)
ROCSPARSE_XCSRGEMM_NUMERIC_SPEC(rocsparse_float_complex, c)
ROCSPARSE_XCSRGEMM_NUMERIC_SPEC(rocsparse_double_complex, z)

template <typename KernelHandle, typename ain_row_index_view_type, typename ain_nonzero_index_view_type,
          typename ain_nonzero_value_view_type, typename bin_row_index_view_type, typename bin_nonzero_index_view_type,
          typename bin_nonzero_value_view_type, typename cin_row_index_view_type, typename cin_nonzero_index_view_type,
          typename cin_nonzero_value_view_type>
void spgemm_numeric_rocsparse(KernelHandle *handle, typename KernelHandle::nnz_lno_t m,
                              typename KernelHandle::nnz_lno_t n, typename KernelHandle::nnz_lno_t k,
                              ain_row_index_view_type rowptrA, ain_nonzero_index_view_type colidxA,
                              ain_nonzero_value_view_type valuesA, bin_row_index_view_type rowptrB,
                              bin_nonzero_index_view_type colidxB, bin_nonzero_value_view_type valuesB,
                              cin_row_index_view_type rowptrC, cin_nonzero_index_view_type colidxC,
                              cin_nonzero_value_view_type valuesC) {
  using scalar_type           = typename KernelHandle::nnz_scalar_t;
  using rocsparse_scalar_type = typename kokkos_to_rocsparse_type<scalar_type>::type;

  typename KernelHandle::rocSparseSpgemmHandleType *h = handle->get_rocsparse_spgemm_handle();

  const auto alpha = KokkosKernels::ArithTraits<scalar_type>::one();
  const auto beta  = KokkosKernels::ArithTraits<scalar_type>::zero();
  rocsparse_pointer_mode oldPtrMode;

  auto nnz_A = colidxA.extent(0);
  auto nnz_B = colidxB.extent(0);
  auto nnz_C = colidxC.extent(0);

  KOKKOSSPARSE_IMPL_ROCSPARSE_SAFE_CALL(rocsparse_get_pointer_mode(h->rocsparseHandle, &oldPtrMode));
  KOKKOSSPARSE_IMPL_ROCSPARSE_SAFE_CALL(rocsparse_set_pointer_mode(h->rocsparseHandle, rocsparse_pointer_mode_host));

  if (!handle->are_entries_computed()) {
    KOKKOSSPARSE_IMPL_ROCSPARSE_SAFE_CALL(rocsparse_csrgemm_symbolic(
        h->rocsparseHandle, h->opA, h->opB, m, k, n, h->descr_A, nnz_A, rowptrA.data(), colidxA.data(), h->descr_B,
        nnz_B, rowptrB.data(), colidxB.data(), h->descr_D, 0, nullptr, nullptr, h->descr_C, nnz_C, rowptrC.data(),
        colidxC.data(), h->info_C, h->buffer));
    handle->set_computed_entries();
  }

  KOKKOSSPARSE_IMPL_ROCSPARSE_SAFE_CALL(rocsparse_Xcsrgemm_numeric(
      h->rocsparseHandle, h->opA, h->opB, m, k, n, reinterpret_cast<const rocsparse_scalar_type *>(&alpha), h->descr_A,
      nnz_A, reinterpret_cast<const rocsparse_scalar_type *>(valuesA.data()), rowptrA.data(), colidxA.data(),
      h->descr_B, nnz_B, reinterpret_cast<const rocsparse_scalar_type *>(valuesB.data()), rowptrB.data(),
      colidxB.data(), reinterpret_cast<const rocsparse_scalar_type *>(&beta), h->descr_D, 0, nullptr, nullptr, nullptr,
      h->descr_C, nnz_C, reinterpret_cast<rocsparse_scalar_type *>(valuesC.data()), rowptrC.data(), colidxC.data(),
      h->info_C, h->buffer));
  // Restore old pointer mode
  KOKKOSSPARSE_IMPL_ROCSPARSE_SAFE_CALL(rocsparse_set_pointer_mode(h->rocsparseHandle, oldPtrMode));
  handle->set_call_numeric();
}

#define SPGEMM_NUMERIC_DECL_ROCSPARSE(SCALAR)                                                                         \
  template <bool ETI_SPEC_AVAIL>                                                                                      \
  struct SPGEMM_NUMERIC<                                                                                              \
      KokkosKernels::Experimental::KokkosKernelsHandle<const int, const int, const SCALAR, Kokkos::HIP,               \
                                                       Kokkos::HIPSpace, Kokkos::HIPSpace>,                           \
      Kokkos::View<const int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,         \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<const int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,         \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,      \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<const int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,         \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<const int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,         \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,      \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<const int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,         \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,               \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,            \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                          \
      true, ETI_SPEC_AVAIL> {                                                                                         \
    using KernelHandle =                                                                                              \
        KokkosKernels::Experimental::KokkosKernelsHandle<const int, const int, const SCALAR, Kokkos::HIP,             \
                                                         Kokkos::HIPSpace, Kokkos::HIPSpace>;                         \
    using c_int_view_t =                                                                                              \
        Kokkos::View<const int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,       \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                        \
    using int_view_t =                                                                                                \
        Kokkos::View<int *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,             \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                        \
    using c_scalar_view_t =                                                                                           \
        Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,    \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                        \
    using scalar_view_t =                                                                                             \
        Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::HIP, Kokkos::HIPSpace>,          \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                        \
    static void spgemm_numeric(KernelHandle *handle, typename KernelHandle::nnz_lno_t m,                              \
                               typename KernelHandle::nnz_lno_t n, typename KernelHandle::nnz_lno_t k,                \
                               c_int_view_t row_mapA, c_int_view_t entriesA, c_scalar_view_t valuesA, bool,           \
                               c_int_view_t row_mapB, c_int_view_t entriesB, c_scalar_view_t valuesB, bool,           \
                               c_int_view_t row_mapC, int_view_t entriesC, scalar_view_t valuesC) {                   \
      std::string label =                                                                                             \
          "KokkosSparse::spgemm_numeric[TPL_ROCSPARSE," + KokkosKernels::ArithTraits<SCALAR>::name() + "]";           \
      Kokkos::Profiling::pushRegion(label);                                                                           \
      spgemm_numeric_rocsparse(handle->get_spgemm_handle(), m, n, k, row_mapA, entriesA, valuesA, row_mapB, entriesB, \
                               valuesB, row_mapC, entriesC, valuesC);                                                 \
      Kokkos::Profiling::popRegion();                                                                                 \
    }                                                                                                                 \
  };

SPGEMM_NUMERIC_DECL_ROCSPARSE(float)
SPGEMM_NUMERIC_DECL_ROCSPARSE(double)
SPGEMM_NUMERIC_DECL_ROCSPARSE(Kokkos::complex<float>)
SPGEMM_NUMERIC_DECL_ROCSPARSE(Kokkos::complex<double>)
#endif

#ifdef KOKKOSKERNELS_ENABLE_TPL_MKL
template <typename KernelHandle, typename ain_row_index_view_type, typename ain_nonzero_index_view_type,
          typename ain_nonzero_value_view_type, typename bin_row_index_view_type, typename bin_nonzero_index_view_type,
          typename bin_nonzero_value_view_type, typename cin_row_index_view_type, typename cin_nonzero_index_view_type,
          typename cin_nonzero_value_view_type>
void spgemm_numeric_mkl(KernelHandle *handle, typename KernelHandle::nnz_lno_t m, typename KernelHandle::nnz_lno_t n,
                        typename KernelHandle::nnz_lno_t k, ain_row_index_view_type rowptrA,
                        ain_nonzero_index_view_type colidxA, ain_nonzero_value_view_type valuesA,
                        bin_row_index_view_type rowptrB, bin_nonzero_index_view_type colidxB,
                        bin_nonzero_value_view_type valuesB, cin_row_index_view_type rowptrC,
                        cin_nonzero_index_view_type colidxC, cin_nonzero_value_view_type valuesC) {
  using ExecSpace   = typename KernelHandle::HandleExecSpace;
  using index_type  = typename KernelHandle::nnz_lno_t;
  using size_type   = typename KernelHandle::size_type;
  using scalar_type = typename KernelHandle::nnz_scalar_t;
  using MKLMatrix   = MKLSparseMatrix<scalar_type>;
  size_type c_nnz   = handle->get_c_nnz();
  if (c_nnz == size_type(0)) {
    handle->set_computed_entries();
    handle->set_call_numeric();
    return;
  }
  MKLMatrix A(m, n, const_cast<size_type *>(rowptrA.data()), const_cast<index_type *>(colidxA.data()),
              const_cast<scalar_type *>(valuesA.data()));
  MKLMatrix B(n, k, const_cast<size_type *>(rowptrB.data()), const_cast<index_type *>(colidxB.data()),
              const_cast<scalar_type *>(valuesB.data()));
  auto mklSpgemmHandle = handle->get_mkl_spgemm_handle();
  matrix_descr generalDescr;
  generalDescr.type = SPARSE_MATRIX_TYPE_GENERAL;
  generalDescr.mode = SPARSE_FILL_MODE_FULL;
  generalDescr.diag = SPARSE_DIAG_NON_UNIT;
  KOKKOSKERNELS_MKL_SAFE_CALL(mkl_sparse_sp2m(SPARSE_OPERATION_NON_TRANSPOSE, generalDescr, A,
                                              SPARSE_OPERATION_NON_TRANSPOSE, generalDescr, B,
                                              SPARSE_STAGE_FINALIZE_MULT_NO_VAL, &mklSpgemmHandle->C));
  KOKKOSKERNELS_MKL_SAFE_CALL(mkl_sparse_sp2m(SPARSE_OPERATION_NON_TRANSPOSE, generalDescr, A,
                                              SPARSE_OPERATION_NON_TRANSPOSE, generalDescr, B,
                                              SPARSE_STAGE_FINALIZE_MULT, &mklSpgemmHandle->C));
  // mkl_sparse_sp2m does not produce sorted output, so sort C now if the user
  // requires sorted output. If the user opted out of sorted output, skip to save the cost of sorting.
  if (handle->get_result_sorted()) {
    KOKKOSKERNELS_MKL_SAFE_CALL(mkl_sparse_order(mklSpgemmHandle->C));
  }
  MKLMatrix wrappedC(mklSpgemmHandle->C);
  MKL_INT nrows = 0, ncols = 0;
  MKL_INT *rowptrRaw     = nullptr;
  MKL_INT *colidxRaw     = nullptr;
  scalar_type *valuesRaw = nullptr;
  wrappedC.export_data(nrows, ncols, rowptrRaw, colidxRaw, valuesRaw);
  Kokkos::View<index_type *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> colidxRawView(colidxRaw,
                                                                                                       c_nnz);
  Kokkos::View<scalar_type *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> valuesRawView(valuesRaw,
                                                                                                        c_nnz);
  Kokkos::deep_copy(ExecSpace(), colidxC, colidxRawView);
  Kokkos::deep_copy(ExecSpace(), valuesC, valuesRawView);
  handle->set_call_numeric();
  handle->set_computed_entries();
}

#define SPGEMM_NUMERIC_DECL_MKL(SCALAR, EXEC)                                                                          \
  template <bool ETI_SPEC_AVAIL>                                                                                       \
  struct SPGEMM_NUMERIC<                                                                                               \
      KokkosKernels::Experimental::KokkosKernelsHandle<const MKL_INT, const MKL_INT, const SCALAR, EXEC,               \
                                                       Kokkos::HostSpace, Kokkos::HostSpace>,                          \
      Kokkos::View<const MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,            \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<const MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,            \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,             \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<const MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,            \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<const MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,            \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,             \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<const MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,            \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,                  \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,                   \
                   Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                                           \
      true, ETI_SPEC_AVAIL> {                                                                                          \
    using KernelHandle = KokkosKernels::Experimental::KokkosKernelsHandle<const MKL_INT, const MKL_INT, const SCALAR,  \
                                                                          EXEC, Kokkos::HostSpace, Kokkos::HostSpace>; \
    using c_int_view_t =                                                                                               \
        Kokkos::View<const MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,          \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    using int_view_t = Kokkos::View<MKL_INT *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>, \
                                    Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                          \
    using c_scalar_view_t =                                                                                            \
        Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,           \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    using scalar_view_t =                                                                                              \
        Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<EXEC, Kokkos::HostSpace>,                 \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    static void spgemm_numeric(KernelHandle *handle, typename KernelHandle::nnz_lno_t m,                               \
                               typename KernelHandle::nnz_lno_t n, typename KernelHandle::nnz_lno_t k,                 \
                               c_int_view_t row_mapA, c_int_view_t entriesA, c_scalar_view_t valuesA, bool,            \
                               c_int_view_t row_mapB, c_int_view_t entriesB, c_scalar_view_t valuesB, bool,            \
                               c_int_view_t row_mapC, int_view_t entriesC, scalar_view_t valuesC) {                    \
      std::string label = "KokkosSparse::spgemm_numeric[TPL_MKL," + KokkosKernels::ArithTraits<SCALAR>::name() + "]";  \
      Kokkos::Profiling::pushRegion(label);                                                                            \
      spgemm_numeric_mkl(handle->get_spgemm_handle(), m, n, k, row_mapA, entriesA, valuesA, row_mapB, entriesB,        \
                         valuesB, row_mapC, entriesC, valuesC);                                                        \
      Kokkos::Profiling::popRegion();                                                                                  \
    }                                                                                                                  \
  };

#define SPGEMM_NUMERIC_DECL_MKL_E(EXEC)                 \
  SPGEMM_NUMERIC_DECL_MKL(float, EXEC)                  \
  SPGEMM_NUMERIC_DECL_MKL(double, EXEC)                 \
  SPGEMM_NUMERIC_DECL_MKL(Kokkos::complex<float>, EXEC) \
  SPGEMM_NUMERIC_DECL_MKL(Kokkos::complex<double>, EXEC)

#ifdef KOKKOS_ENABLE_SERIAL
SPGEMM_NUMERIC_DECL_MKL_E(Kokkos::Serial)
#endif
#ifdef KOKKOS_ENABLE_OPENMP
SPGEMM_NUMERIC_DECL_MKL_E(Kokkos::OpenMP)
#endif

#ifdef KOKKOS_ENABLE_SYCL
// Numeric phase with oneMKL: reuses the oneMKL handles and workspaces created
// by spgemm_symbolic, and only runs the compute and finalize stages of matmat.
template <typename KernelHandle, typename ain_row_index_view_type, typename ain_nonzero_index_view_type,
          typename ain_nonzero_value_view_type, typename bin_row_index_view_type, typename bin_nonzero_index_view_type,
          typename bin_nonzero_value_view_type, typename cin_row_index_view_type, typename cin_nonzero_index_view_type,
          typename cin_nonzero_value_view_type>
void spgemm_numeric_onemkl(KernelHandle *handle, typename KernelHandle::nnz_lno_t m, typename KernelHandle::nnz_lno_t n,
                           typename KernelHandle::nnz_lno_t k, ain_row_index_view_type rowptrA,
                           ain_nonzero_index_view_type colidxA, ain_nonzero_value_view_type valuesA,
                           bin_row_index_view_type rowptrB, bin_nonzero_index_view_type colidxB,
                           bin_nonzero_value_view_type valuesB, cin_row_index_view_type /* rowptrC */,
                           cin_nonzero_index_view_type colidxC, cin_nonzero_value_view_type valuesC) {
  using index_type         = typename KernelHandle::nnz_lno_t;
  using size_type          = typename KernelHandle::size_type;
  using scalar_type        = typename KernelHandle::nnz_scalar_t;
  using onemkl_scalar_type = typename KokkosToOneMKLScalar<scalar_type>::type;
  using matmat_request     = oneapi::mkl::sparse::matmat_request;
  using buffer_t           = typename KernelHandle::oneMKLSpgemmHandleType::buffer_t;
  static_assert(std::is_same_v<index_type, size_type>, "oneMKL spgemm requires offsets and ordinals of the same type");

  const size_type c_nnz = handle->get_c_nnz();
  if (c_nnz == size_type(0)) {
    handle->set_computed_entries();
    handle->set_call_numeric();
    return;
  }
  auto h = handle->get_onemkl_spgemm_handle();
  if (!h) {
    throw std::runtime_error(
        "KokkosSparse::spgemm_numeric[TPL_ONEMKL]: must first call spgemm_symbolic with the same handle.");
  }
  auto &exec        = h->exec;
  sycl::queue queue = exec.sycl_queue();
  // An out-of-order queue does not guarantee that previously enqueued kernels
  // producing the inputs have finished
  if (!queue.is_in_order()) exec.fence();

  // A and B have the same structure as in symbolic (checked by
  // spgemm_numeric), but their values and C's entries/values can live in
  // different arrays on each call, so always set them.
  auto evA = onemkl_set_csr_data(queue, h->A, m, n, colidxA.extent(0), const_cast<size_type *>(rowptrA.data()),
                                 const_cast<index_type *>(colidxA.data()),
                                 reinterpret_cast<onemkl_scalar_type *>(const_cast<scalar_type *>(valuesA.data())));
  auto evB = onemkl_set_csr_data(queue, h->B, n, k, colidxB.extent(0), const_cast<size_type *>(rowptrB.data()),
                                 const_cast<index_type *>(colidxB.data()),
                                 reinterpret_cast<onemkl_scalar_type *>(const_cast<scalar_type *>(valuesB.data())));
  auto evC = onemkl_set_csr_data(queue, h->C, m, k, c_nnz, h->rowptrC.data(), colidxC.data(),
                                 reinterpret_cast<onemkl_scalar_type *>(valuesC.data()));
  if (!h->computeBufferAllocated) {
    oneapi::mkl::sparse::matmat(queue, h->A, h->B, h->C, matmat_request::get_compute_buf_size, h->descr, &h->sizes(2),
                                nullptr, {evA, evB, evC})
        .wait();
    h->computeBuffer =
        buffer_t(Kokkos::view_alloc(exec, Kokkos::WithoutInitializing, "oneMKL spgemm compute buffer"), h->sizes(2));
    h->computeBufferAllocated = true;
  }
  auto ev = oneapi::mkl::sparse::matmat(queue, h->A, h->B, h->C, matmat_request::compute, h->descr, &h->sizes(2),
                                        h->computeBuffer.data(), {evA, evB, evC});
  ev = oneapi::mkl::sparse::matmat(queue, h->A, h->B, h->C, matmat_request::finalize, h->descr, nullptr, nullptr, {ev});
  // matmat does not guarantee sorted output, so sort C now if the user
  // requires sorted output. finalize rewrites all of C's entries, so this is
  // needed on every call.
  if (handle->get_result_sorted()) {
    ev = oneapi::mkl::sparse::sort_matrix(queue, h->C, {ev});
  }
  // For an out-of-order queue, make sure C is ready when this returns
  if (!queue.is_in_order()) ev.wait();
  handle->set_call_numeric();
  handle->set_computed_entries();
}

#define SPGEMM_NUMERIC_DECL_ONEMKL(SCALAR, ORDINAL, MEMSPACE)                                                          \
  template <bool ETI_SPEC_AVAIL>                                                                                       \
  struct SPGEMM_NUMERIC<KokkosKernels::Experimental::KokkosKernelsHandle<const ORDINAL, const ORDINAL, const SCALAR,   \
                                                                         Kokkos::SYCL, MEMSPACE, MEMSPACE>,            \
                        Kokkos::View<const ORDINAL *, KokkosKernels::default_layout,                                   \
                                     Kokkos::Device<Kokkos::SYCL, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const ORDINAL *, KokkosKernels::default_layout,                                   \
                                     Kokkos::Device<Kokkos::SYCL, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const SCALAR *, KokkosKernels::default_layout,                                    \
                                     Kokkos::Device<Kokkos::SYCL, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const ORDINAL *, KokkosKernels::default_layout,                                   \
                                     Kokkos::Device<Kokkos::SYCL, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const ORDINAL *, KokkosKernels::default_layout,                                   \
                                     Kokkos::Device<Kokkos::SYCL, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const SCALAR *, KokkosKernels::default_layout,                                    \
                                     Kokkos::Device<Kokkos::SYCL, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<const ORDINAL *, KokkosKernels::default_layout,                                   \
                                     Kokkos::Device<Kokkos::SYCL, MEMSPACE>, Kokkos::MemoryTraits<Kokkos::Unmanaged>>, \
                        Kokkos::View<ORDINAL *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::SYCL, MEMSPACE>, \
                                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                         \
                        Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::SYCL, MEMSPACE>,  \
                                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>,                                         \
                        true, ETI_SPEC_AVAIL> {                                                                        \
    using KernelHandle = KokkosKernels::Experimental::KokkosKernelsHandle<const ORDINAL, const ORDINAL, const SCALAR,  \
                                                                          Kokkos::SYCL, MEMSPACE, MEMSPACE>;           \
    using c_int_view_t =                                                                                               \
        Kokkos::View<const ORDINAL *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::SYCL, MEMSPACE>,           \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    using int_view_t = Kokkos::View<ORDINAL *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::SYCL, MEMSPACE>,  \
                                    Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                          \
    using c_scalar_view_t =                                                                                            \
        Kokkos::View<const SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::SYCL, MEMSPACE>,            \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    using scalar_view_t =                                                                                              \
        Kokkos::View<SCALAR *, KokkosKernels::default_layout, Kokkos::Device<Kokkos::SYCL, MEMSPACE>,                  \
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>;                                                         \
    static void spgemm_numeric(KernelHandle *handle, typename KernelHandle::nnz_lno_t m,                               \
                               typename KernelHandle::nnz_lno_t n, typename KernelHandle::nnz_lno_t k,                 \
                               c_int_view_t row_mapA, c_int_view_t entriesA, c_scalar_view_t valuesA, bool,            \
                               c_int_view_t row_mapB, c_int_view_t entriesB, c_scalar_view_t valuesB, bool,            \
                               c_int_view_t row_mapC, int_view_t entriesC, scalar_view_t valuesC) {                    \
      std::string label =                                                                                              \
          "KokkosSparse::spgemm_numeric[TPL_ONEMKL," + KokkosKernels::ArithTraits<SCALAR>::name() + "]";               \
      Kokkos::Profiling::pushRegion(label);                                                                            \
      spgemm_numeric_onemkl(handle->get_spgemm_handle(), m, n, k, row_mapA, entriesA, valuesA, row_mapB, entriesB,     \
                            valuesB, row_mapC, entriesC, valuesC);                                                     \
      Kokkos::Profiling::popRegion();                                                                                  \
    }                                                                                                                  \
  };

#define SPGEMM_NUMERIC_DECL_ONEMKL_S(SCALAR)                                   \
  SPGEMM_NUMERIC_DECL_ONEMKL(SCALAR, std::int32_t, Kokkos::SYCLDeviceUSMSpace) \
  SPGEMM_NUMERIC_DECL_ONEMKL(SCALAR, std::int64_t, Kokkos::SYCLDeviceUSMSpace)

SPGEMM_NUMERIC_DECL_ONEMKL_S(float)
SPGEMM_NUMERIC_DECL_ONEMKL_S(double)
SPGEMM_NUMERIC_DECL_ONEMKL_S(Kokkos::complex<float>)
SPGEMM_NUMERIC_DECL_ONEMKL_S(Kokkos::complex<double>)
#endif  // KOKKOS_ENABLE_SYCL
#endif  // KOKKOSKERNELS_ENABLE_TPL_MKL

}  // namespace Impl
}  // namespace KokkosSparse

#endif
