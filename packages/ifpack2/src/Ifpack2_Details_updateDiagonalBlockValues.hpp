// @HEADER
// *****************************************************************************
//       Ifpack2: Templated Object-Oriented Algebraic Preconditioner Package
//
// Copyright 2009 NTESS and the Ifpack2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef IFPACK2_DETAILS_UPDATEDIAGONALBLOCKVALUES_HPP
#define IFPACK2_DETAILS_UPDATEDIAGONALBLOCKVALUES_HPP

#include <sstream>
#include <stdexcept>
#include <vector>

#include "Kokkos_Core.hpp"

namespace Ifpack2 {
namespace Details {

/// \brief Update, on device, the values of contiguous diagonal blocks of a local CRS matrix.
///
/// \c DiagBlk_v must have been extracted from a matrix with the same sparsity pattern as \c A by
/// <tt>KokkosSparse::Experimental::kk_extract_diagonal_blocks_crsmatrix_sequential(A_old, DiagBlk_v)</tt>
/// (without RCM reordering). That function, used by RILUK's stream mode, copies the matrix
/// device->host->device. When only the values of \c A have changed (e.g. in RILUK::compute() after
/// initialize()), this function overwrites just the values of the existing blocks, in place, with a
/// device kernel. The result is bitwise identical to re-extracting the blocks.
///
/// Block \c i covers rows and columns <tt>[r_i, r_i + DiagBlk_v[i].numRows())</tt>, with
/// <tt>r_i = sum_{j<i} DiagBlk_v[j].numRows()</tt>. As in the extraction, the column indices of each row
/// of \c A must be sorted in ascending order.
///
/// The kernels are launched on \c space and are asynchronous; callers that use the blocks on other
/// execution space instances must fence \c space first.
///
/// \throw std::runtime_error if \c A or a block is not square, or the blocks do not tile the rows of \c A.
///
/// \note KokkosKernels may provide an equivalent function in the future; this helper keeps Ifpack2
///   independent of the KokkosKernels version and can then be replaced by it.
template <class ExecutionSpace, class LocalCrsMatrix>
void updateDiagonalBlockValues(const ExecutionSpace& space, const LocalCrsMatrix& A,
                               std::vector<LocalCrsMatrix>& DiagBlk_v) {
  using ordinal_type = typename LocalCrsMatrix::non_const_ordinal_type;
  using size_type    = typename LocalCrsMatrix::non_const_size_type;

  static_assert(Kokkos::SpaceAccessibility<ExecutionSpace, typename LocalCrsMatrix::memory_space>::accessible,
                "Ifpack2::Details::updateDiagonalBlockValues: the execution space must be able to access the "
                "matrix memory space.");

  const ordinal_type nrows   = static_cast<ordinal_type>(A.numRows());
  const ordinal_type nblocks = static_cast<ordinal_type>(DiagBlk_v.size());
  auto fail                  = [](const std::string& msg) {
    throw std::runtime_error("Ifpack2::Details::updateDiagonalBlockValues: " + msg);
  };

  if (nrows != static_cast<ordinal_type>(A.numCols())) {
    std::ostringstream os;
    os << "the matrix must be square, but is " << nrows << " x " << A.numCols();
    fail(os.str());
  }
  ordinal_type total_rows = 0;
  for (ordinal_type b = 0; b < nblocks; ++b) {
    if (DiagBlk_v[b].numRows() != DiagBlk_v[b].numCols()) {
      std::ostringstream os;
      os << "diagonal block " << b << " is not square (" << DiagBlk_v[b].numRows() << " x "
         << DiagBlk_v[b].numCols() << ")";
      fail(os.str());
    }
    total_rows += static_cast<ordinal_type>(DiagBlk_v[b].numRows());
  }
  if (total_rows != nrows) {
    std::ostringstream os;
    os << "the diagonal blocks have " << total_rows << " rows in total, but the matrix has " << nrows;
    fail(os.str());
  }

  if (nblocks == 1) {
    // The extraction makes the single block a shallow copy of A.
    if (DiagBlk_v[0].values.data() != A.values.data()) {
      if (DiagBlk_v[0].nnz() != A.nnz()) fail("the single diagonal block and the matrix have different nnz");
      Kokkos::deep_copy(space, DiagBlk_v[0].values, A.values);
    }
    return;
  }

  auto A_row_map = A.graph.row_map;
  auto A_entries = A.graph.entries;
  auto A_values  = A.values;

  ordinal_type blk_start = 0;  // first row (= first column) of block b
  for (ordinal_type b = 0; b < nblocks; ++b) {
    const ordinal_type blk_nrows = static_cast<ordinal_type>(DiagBlk_v[b].numRows());
    auto blk_row_map             = DiagBlk_v[b].graph.row_map;
    auto blk_values              = DiagBlk_v[b].values;
    Kokkos::parallel_for(
        "Ifpack2::Details::updateDiagonalBlockValues", Kokkos::RangePolicy<ExecutionSpace>(space, 0, blk_nrows),
        KOKKOS_LAMBDA(const ordinal_type j) {
          const ordinal_type row = blk_start + j;
          // First entry of the row with column >= blk_start (columns are sorted).
          size_type lo = A_row_map(row);
          size_type hi = A_row_map(row + 1);
          while (lo < hi) {
            const size_type mid = lo + (hi - lo) / 2;
            if (A_entries(mid) < blk_start)
              lo = mid + 1;
            else
              hi = mid;
          }
          // The block row is the contiguous run of A's entries starting there.
          const size_type k1 = blk_row_map(j);
          const size_type k2 = blk_row_map(j + 1);
          for (size_type k = k1; k < k2; ++k) blk_values(k) = A_values(lo + (k - k1));
        });
    blk_start += blk_nrows;
  }
}

}  // namespace Details
}  // namespace Ifpack2

#endif  // IFPACK2_DETAILS_UPDATEDIAGONALBLOCKVALUES_HPP
