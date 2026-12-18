// @HEADER
// *****************************************************************************
//             Xpetra: A linear algebra interface package
//
// Copyright 2012 NTESS and the Xpetra contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_UnitTestHarness.hpp>
#include <Xpetra_UnitTestHelpers.hpp>

#include "Xpetra_DefaultPlatform.hpp"

#include "Xpetra_BlockedCrsMatrix.hpp"
#include "Xpetra_CrsMatrixWrap.hpp"
#include "Xpetra_Map.hpp"
#include "Xpetra_MapExtractor.hpp"
#include "Xpetra_MapFactory.hpp"
#include "Xpetra_MatrixFactory.hpp"

#include <algorithm>
#include <vector>

namespace {

bool testMpi = true;

TEUCHOS_STATIC_SETUP() {
  Teuchos::CommandLineProcessor& clp = Teuchos::UnitTestRepository::getCLP();
  clp.addOutputSetupOptions(true);
  clp.setOption(
      "test-mpi", "test-serial", &testMpi,
      "Test MPI (if available) or force test of serial.  In a serial build,"
      " this option is ignored and a serial comm is always used.");
}

Teuchos::RCP<const Teuchos::Comm<int>> getDefaultComm() {
  if (testMpi) {
    return Xpetra::DefaultPlatform::getDefaultPlatform().getComm();
  }
  return Teuchos::rcp(new Teuchos::SerialComm<int>());
}

/// A 3x3 blocked operator to merge, in Thyra-style or Xpetra-style numbering.
///
/// Block b has numLocal(b) rows on every process, except that with more than two processes the last one owns no
/// rows, and with more than one process, process 0 owns no rows of block 2 (Thyra-style block maps must not be empty,
/// since their global indices must start at 0). Block (i,j) couples row g of block i to columns h-1, h, h+1 of
/// block j, with h the proportionally placed global index, so blocks have columns owned by other processes. Block
/// (0,2) is null, and block (2,1) only has entries in its first global row. In Xpetra-style numbering, the global
/// indices of block b are offset(b) + 3 g, and the full map interleaves the local rows of the blocks.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
struct TestProblem {
  using Map              = Xpetra::Map<LocalOrdinal, GlobalOrdinal, Node>;
  using MapFactory       = Xpetra::MapFactory<LocalOrdinal, GlobalOrdinal, Node>;
  using MapExtractor     = Xpetra::MapExtractor<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using Matrix           = Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using MatrixFactory    = Xpetra::MatrixFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using BlockedCrsMatrix = Xpetra::BlockedCrsMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using GO               = GlobalOrdinal;

  static constexpr int numBlocks = 3;

  Teuchos::RCP<BlockedCrsMatrix> blocked;
  // global index of the merged matrix of global index g of block b
  std::vector<GO> offsets;
  bool thyraMode;

  static size_t numLocal(int block, int rank, int numProcs) {
    if (numProcs > 2 && rank == numProcs - 1) return 0;
    if (numProcs > 1 && block == 2 && rank == 0) return 0;
    const size_t sizes[numBlocks] = {5, 3, 4};
    return sizes[block];
  }

  GO mergedIndex(int block, GO g) const { return thyraMode ? offsets[block] + g : offsets[block] + 3 * g; }

  TestProblem(const Teuchos::RCP<const Teuchos::Comm<int>>& comm, Xpetra::UnderlyingLib lib, bool thyra)
    : thyraMode(thyra) {
    const int rank = comm->getRank(), numProcs = comm->getSize();
    const GO INVALID = Teuchos::OrdinalTraits<Xpetra::global_size_t>::invalid();

    // Global sizes and the first global index of each process in each block.
    std::vector<GO> globalSize(numBlocks, 0), first(numBlocks, 0);
    for (int b = 0; b < numBlocks; ++b)
      for (int p = 0; p < numProcs; ++p) {
        if (p < rank) first[b] += numLocal(b, p, numProcs);
        globalSize[b] += numLocal(b, p, numProcs);
      }
    // Thyra-style offsets are those of the MapExtractor; Xpetra-style ones leave gaps.
    offsets.assign(numBlocks, 0);
    for (int b = 1; b < numBlocks; ++b) offsets[b] = offsets[b - 1] + (thyra ? globalSize[b - 1] : 3 * globalSize[b - 1] + 7);

    // The maps the blocks are built on: Thyra-style (global indices from 0) or Xpetra-style ones.
    std::vector<Teuchos::RCP<const Map>> blockMaps(numBlocks);
    std::vector<GO> fullGids;
    for (int b = 0; b < numBlocks; ++b) {
      std::vector<GO> gids;
      for (size_t k = 0; k < numLocal(b, rank, numProcs); ++k) {
        const GO g = first[b] + GO(k);
        gids.push_back(thyra ? g : mergedIndex(b, g));
        fullGids.push_back(mergedIndex(b, g));
      }
      blockMaps[b] = MapFactory::Build(lib, INVALID, Teuchos::ArrayView<const GO>(gids.data(), gids.size()), 0, comm);
    }
    std::sort(fullGids.begin(), fullGids.end());  // interleaves the blocks in Xpetra-style numbering
    auto fullMap = MapFactory::Build(lib, INVALID, Teuchos::ArrayView<const GO>(fullGids.data(), fullGids.size()), 0, comm);

    Teuchos::RCP<const MapExtractor> extractor = Teuchos::rcp(new MapExtractor(fullMap, blockMaps, thyra));
    blocked                                    = Teuchos::rcp(new BlockedCrsMatrix(extractor, extractor, 3));
    for (int i = 0; i < numBlocks; ++i)
      for (int j = 0; j < numBlocks; ++j) {
        if (i == 0 && j == 2) continue;
        auto A = MatrixFactory::Build(blockMaps[i], 3);
        for (size_t k = 0; k < numLocal(i, rank, numProcs); ++k) {
          const GO g = first[i] + GO(k);
          if (i == 2 && j == 1 && g != 0) continue;
          const GO h = (g * globalSize[j]) / std::max<GO>(globalSize[i], 1);
          std::vector<GO> cols;
          std::vector<Scalar> vals;
          for (GO c = std::max<GO>(h - 1, 0); c <= std::min<GO>(h + 1, globalSize[j] - 1); ++c) {
            cols.push_back(thyra ? c : mergedIndex(j, c));
            vals.push_back(Scalar(100 * i + 10 * j) + Scalar(g) + Scalar(c) / Scalar(1000));
          }
          const GO row = thyra ? g : mergedIndex(i, g);
          A->insertGlobalValues(row, Teuchos::ArrayView<const GO>(cols.data(), cols.size()), Teuchos::ArrayView<const Scalar>(vals.data(), vals.size()));
        }
        A->fillComplete(blockMaps[j], blockMaps[i]);
        blocked->setMatrix(i, j, A);
      }
    blocked->fillComplete();
  }

  /// The merged matrix, assembled with insertGlobalValues on the host.
  Teuchos::RCP<Matrix> referenceMerge() const {
    auto rangeMap = blocked->getFullRangeMap();
    auto ref      = MatrixFactory::Build(rangeMap, 9);
    for (int i = 0; i < numBlocks; ++i)
      for (int j = 0; j < numBlocks; ++j) {
        auto A = blocked->getMatrix(i, j);
        if (A.is_null()) continue;
        auto rowMap = A->getRowMap();
        auto colMap = A->getColMap();
        // In Thyra mode, the global indices of block b start at 0; in Xpetra mode, they are the merged ones.
        auto toMerged = [&](int block, GO gid) { return thyraMode ? mergedIndex(block, gid) : gid; };
        for (size_t k = 0; k < A->getLocalNumRows(); ++k) {
          Teuchos::ArrayView<const LocalOrdinal> lclCols;
          Teuchos::ArrayView<const Scalar> vals;
          A->getLocalRowView(k, lclCols, vals);
          if (lclCols.size() == 0) continue;
          std::vector<GO> cols;
          for (auto c : lclCols) cols.push_back(toMerged(j, colMap->getGlobalElement(c)));
          ref->insertGlobalValues(toMerged(i, rowMap->getGlobalElement(k)), Teuchos::ArrayView<const GO>(cols.data(), cols.size()), vals);
        }
      }
    ref->fillComplete(blocked->getFullDomainMap(), rangeMap);
    return ref;
  }
};

//
// UNIT TESTS
//

// Merge() gives the matrix that inserting the entries of the blocks with insertGlobalValues and fillComplete gives:
// the same row, column, domain and range maps, and the same entries in the same order in every row.
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(BlockedCrsMatrix, Merge, Scalar, LO, GO, Node) {
  using Problem = TestProblem<Scalar, LO, GO, Node>;
  auto comm     = getDefaultComm();
  for (const bool thyraMode : {true, false}) {
    out << "Thyra-style numbering: " << thyraMode << std::endl;
    Problem problem(comm, Xpetra::UseTpetra, thyraMode);
    auto merged = problem.blocked->Merge();
    auto ref    = problem.referenceMerge();

    TEST_ASSERT(merged->isFillComplete());
    TEST_ASSERT(merged->getRowMap()->isSameAs(*ref->getRowMap()));
    TEST_ASSERT(merged->getColMap()->isSameAs(*ref->getColMap()));
    TEST_ASSERT(merged->getDomainMap()->isSameAs(*ref->getDomainMap()));
    TEST_ASSERT(merged->getRangeMap()->isSameAs(*ref->getRangeMap()));
    TEST_EQUALITY(merged->getGlobalNumEntries(), ref->getGlobalNumEntries());
    TEST_EQUALITY(merged->getGlobalNumEntries(), problem.blocked->getGlobalNumEntries());

    // Compare locally, then agree, so that a failure on one process fails the test on all.
    int localMismatches = 0;
    if (merged->getLocalNumRows() != ref->getLocalNumRows()) ++localMismatches;
    for (size_t k = 0; localMismatches == 0 && k < merged->getLocalNumRows(); ++k) {
      Teuchos::ArrayView<const LO> mergedCols, refCols;
      Teuchos::ArrayView<const Scalar> mergedVals, refVals;
      merged->getLocalRowView(k, mergedCols, mergedVals);
      ref->getLocalRowView(k, refCols, refVals);
      if (mergedCols.size() != refCols.size()) {
        ++localMismatches;
        continue;
      }
      for (int e = 0; e < mergedCols.size(); ++e)
        if (mergedCols[e] != refCols[e] || mergedVals[e] != refVals[e]) ++localMismatches;
    }
    int mismatches = 0;
    Teuchos::reduceAll(*comm, Teuchos::REDUCE_SUM, localMismatches, Teuchos::outArg(mismatches));
    TEST_EQUALITY(mismatches, 0);
  }
}

//
// INSTANTIATIONS
//

#define XP_MERGE_INSTANT(S, LO, GO, N) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(BlockedCrsMatrix, Merge, S, LO, GO, N)

#include <TpetraCore_config.h>
#include <TpetraCore_ETIHelperMacros.h>

TPETRA_ETI_MANGLING_TYPEDEFS()
TPETRA_INSTANTIATE_SLGN_NO_ORDINAL_SCALAR(XP_MERGE_INSTANT)

}  // namespace
