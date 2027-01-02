// @HEADER
// *****************************************************************************
//       Ifpack2: Templated Object-Oriented Algebraic Preconditioner Package
//
// Copyright 2009 NTESS and the Ifpack2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

// Tests for Ifpack2::Details::updateDiagonalBlockValues: a device-side, values-only refresh of the
// contiguous diagonal blocks produced by KokkosSparse's kk_extract_diagonal_blocks_crsmatrix_sequential.

#include <Teuchos_ConfigDefs.hpp>
#include <Ifpack2_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>

#include <vector>

#include "Tpetra_Core.hpp"
#include "Tpetra_Details_initializeKokkos.hpp"
#include "Tpetra_CrsMatrix.hpp"
#include "KokkosSparse_Utils.hpp"
#include "Ifpack2_UnitTestHelpers.hpp"
#include "Ifpack2_Details_updateDiagonalBlockValues.hpp"

namespace {

using Node = tif_utest::Node;

// Pentadiagonal n x n local matrix (so the blocks drop entries on both sides). The values encode
// (row, col, version), so that a stale or misplaced value cannot match by accident.
template <class LocalMatrix>
LocalMatrix makePentadiagonal(const int n, const int version) {
  using scalar_type  = typename LocalMatrix::non_const_value_type;
  using ordinal_type = typename LocalMatrix::non_const_ordinal_type;
  using size_type    = typename LocalMatrix::non_const_size_type;
  using row_map_type = typename LocalMatrix::row_map_type::non_const_type;
  using entries_type = typename LocalMatrix::index_type::non_const_type;
  using values_type  = typename LocalMatrix::values_type::non_const_type;

  std::vector<size_type> rm(n + 1, 0);
  std::vector<ordinal_type> ent;
  std::vector<scalar_type> val;
  for (int i = 0; i < n; ++i) {
    for (int j = i - 2; j <= i + 2; ++j) {
      if (j < 0 || j >= n) continue;
      ent.push_back(j);
      val.push_back(scalar_type(1000.0 * version + 10.0 * i + j));
    }
    rm[i + 1] = ent.size();
  }
  row_map_type row_map("row_map", n + 1);
  entries_type entries("entries", ent.size());
  values_type values("values", val.size());
  Kokkos::deep_copy(row_map, Kokkos::View<size_type*, Kokkos::HostSpace>(rm.data(), rm.size()));
  Kokkos::deep_copy(entries, Kokkos::View<ordinal_type*, Kokkos::HostSpace>(ent.data(), ent.size()));
  Kokkos::deep_copy(values, Kokkos::View<scalar_type*, Kokkos::HostSpace>(val.data(), val.size()));
  return LocalMatrix("A", n, n, val.size(), values, row_map, entries);
}

TEUCHOS_UNIT_TEST_TEMPLATE_3_DECL(Ifpack2DetailsUpdateDiagonalBlockValues, MatchesReextraction, Scalar, LocalOrdinal,
                                  GlobalOrdinal) {
  using local_matrix_type = typename Tpetra::CrsMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>::local_matrix_device_type;
  using exec_space        = typename local_matrix_type::execution_space;

  // Ifpack2's unit-test main does not initialize Kokkos; Tpetra normally does it lazily (e.g. on the
  // first Map construction). This test uses only local Kokkos objects, so initialize it explicitly.
  Tpetra::Details::initializeKokkos();

  for (const int n : {0, 153, 1553}) {
    for (const int nblocks : {1, 2, 3, 5, 8, 13}) {
      out << "n = " << n << ", nblocks = " << nblocks << std::endl;
      auto A     = makePentadiagonal<local_matrix_type>(n, 1);
      auto A_new = makePentadiagonal<local_matrix_type>(n, 2);  // same pattern, new values

      std::vector<local_matrix_type> blks(nblocks), blks_ref(nblocks);
      KokkosSparse::Experimental::kk_extract_diagonal_blocks_crsmatrix_sequential(A, blks);
      std::vector<const void*> values_ptr(nblocks), row_map_ptr(nblocks);
      for (int b = 0; b < nblocks; ++b) {
        values_ptr[b]  = blks[b].values.data();
        row_map_ptr[b] = blks[b].graph.row_map.data();
      }

      Ifpack2::Details::updateDiagonalBlockValues(exec_space(), A_new, blks);
      exec_space().fence();
      KokkosSparse::Experimental::kk_extract_diagonal_blocks_crsmatrix_sequential(A_new, blks_ref);

      for (int b = 0; b < nblocks; ++b) {
        // Values are updated in place; the structure is untouched.
        TEST_EQUALITY(static_cast<const void*>(blks[b].values.data()), values_ptr[b]);
        TEST_EQUALITY(static_cast<const void*>(blks[b].graph.row_map.data()), row_map_ptr[b]);
        TEST_EQUALITY(blks[b].nnz(), blks_ref[b].nnz());
        if (blks[b].nnz() != blks_ref[b].nnz()) continue;
        auto v            = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), blks[b].values);
        auto v_ref        = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), blks_ref[b].values);
        size_t mismatches = 0;
        for (size_t k = 0; k < v.extent(0); ++k) mismatches += (v(k) != v_ref(k)) ? 1 : 0;
        TEST_EQUALITY(mismatches, size_t(0));  // bitwise identical to re-extraction
      }

      // Blocks that do not tile the rows of the matrix must be rejected.
      if (nblocks > 1 && n >= nblocks) {
        std::vector<local_matrix_type> bad(blks.begin(), blks.end() - 1);
        TEST_THROW(Ifpack2::Details::updateDiagonalBlockValues(exec_space(), A_new, bad), std::runtime_error);
      }
    }
  }
}

#define UNIT_TEST_GROUP_SC_LO_GO(SC, LO, GO) \
  TEUCHOS_UNIT_TEST_TEMPLATE_3_INSTANT(Ifpack2DetailsUpdateDiagonalBlockValues, MatchesReextraction, SC, LO, GO)

#include "Ifpack2_ETIHelperMacros.h"

IFPACK2_ETI_MANGLING_TYPEDEFS()

IFPACK2_INSTANTIATE_SLG(UNIT_TEST_GROUP_SC_LO_GO)

}  // namespace
