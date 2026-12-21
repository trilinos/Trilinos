// @HEADER
// *****************************************************************************
//          Tpetra: Templated Linear Algebra Services Package
//
// Copyright 2008 NTESS and the Tpetra contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "Tpetra_CrsGraph.hpp"
#include "Tpetra_Details_makeColMap.hpp"
#include "Tpetra_Map.hpp"
#include "Tpetra_TestingUtilities.hpp"

#include <algorithm>
#include <limits>
#include <vector>

namespace {

using Teuchos::outArg;
using Teuchos::RCP;
using Teuchos::rcp;
using Teuchos::reduceAll;

/// Tests the View overload of Tpetra::Details::makeColMap: for the same global indices, it must give the column map
/// that fillComplete of a CrsGraph with these column indices gives. Each process owns the domain map GIDs
/// domainGids(rank), and has the (unsorted, repeated) column indices colGids(rank), which may belong to other
/// processes.
template <class LO, class GO, class DomainGids, class ColGids>
void checkMakeColMap(DomainGids domainGids, ColGids colGids, Teuchos::FancyOStream& out, bool& success) {
  using map_type   = Tpetra::Map<LO, GO>;
  using graph_type = Tpetra::CrsGraph<LO, GO>;
  using NT         = typename map_type::node_type;
  auto comm        = Tpetra::getDefaultComm();
  const int rank   = comm->getRank();

  const std::vector<GO> myDomainGids = domainGids(rank);
  const std::vector<GO> myColGids    = colGids(rank);
  const GO INV                       = Teuchos::OrdinalTraits<Tpetra::global_size_t>::invalid();
  auto domainMap                     = rcp(new map_type(INV, Teuchos::ArrayView<const GO>(myDomainGids.data(), myDomainGids.size()), 0, comm));

  // Reference: all column indices in the first local row of a graph on the domain map.
  graph_type graph(domainMap, myColGids.size() + 1);
  if (!myColGids.empty()) graph.insertGlobalIndices(myDomainGids[0], Teuchos::ArrayView<const GO>(myColGids.data(), myColGids.size()));
  graph.fillComplete(domainMap, domainMap);
  auto refColMap = graph.getColMap();

  Kokkos::View<GO*, Kokkos::HostSpace> hostGids("column GIDs", myColGids.size());
  for (size_t i = 0; i < myColGids.size(); ++i) hostGids(i) = myColGids[i];
  auto gids = Kokkos::create_mirror_view_and_copy(typename NT::memory_space(), hostGids);
  RCP<const map_type> colMap;
  const int err = Tpetra::Details::makeColMap<LO, GO, NT>(colMap, domainMap, gids);
  TEST_EQUALITY_CONST(err, 0);

  TEST_ASSERT(colMap->isSameAs(*refColMap));
  TEST_EQUALITY(colMap->getLocalNumElements(), refColMap->getLocalNumElements());
  if (colMap->getLocalNumElements() == refColMap->getLocalNumElements()) {
    for (size_t i = 0; i < colMap->getLocalNumElements(); ++i) TEST_EQUALITY(colMap->getGlobalElement(i), refColMap->getGlobalElement(i));
  }

  // All processes fail if any process fails.
  int gblSuccess = -1;
  reduceAll(*comm, Teuchos::REDUCE_SUM, success ? 0 : 1, outArg(gblSuccess));
  TEST_EQUALITY_CONST(gblSuccess, 0);
}

/// Unsorted, repeated column indices: some owned, some owned by the neighbor processes. With more than one process,
/// the last process has no column indices.
TEUCHOS_UNIT_TEST_TEMPLATE_2_DECL(Map, makeColMap, LO, GO) {
  const int numRanks = Tpetra::getDefaultComm()->getSize();
  const GO n         = 10;
  auto domainGids    = [&](int r) {
    std::vector<GO> gids;
    for (GO i = 0; i < n; ++i) gids.push_back(n * r + i);
    return gids;
  };
  auto colGids = [&](int r) {
    std::vector<GO> gids;
    if (numRanks > 1 && r == numRanks - 1) return gids;
    for (GO i : {7, 2, 2, 9, 0, 7}) gids.push_back(n * r + i);
    const int next = (r + 1) % numRanks, prev = (r + numRanks - 1) % numRanks;
    for (GO i : {3, 1, 3}) gids.push_back(n * next + i);
    for (GO i : {8, 4}) gids.push_back(n * prev + i);
    return gids;
  };
  checkMakeColMap<LO, GO>(domainGids, colGids, out, success);
}

/// Few column indices in a large range of GIDs, so that they aren't found with a dense bitset over the range.
TEUCHOS_UNIT_TEST_TEMPLATE_2_DECL(Map, makeColMap_sparse, LO, GO) {
  const int numRanks = Tpetra::getDefaultComm()->getSize();
  const GO stride    = 1000000;
  auto domainGids    = [&](int r) { return std::vector<GO>{stride * (2 * r), stride * (2 * r + 1)}; };
  auto colGids       = [&](int r) {
    const int next = (r + 1) % numRanks;
    return std::vector<GO>{stride * (2 * next + 1), stride * (2 * r), stride * (2 * next + 1), stride * (2 * r + 1)};
  };
  checkMakeColMap<LO, GO>(domainGids, colGids, out, success);
}

/// Column indices spanning more than 2^32 GIDs, beyond the (32-bit) indices of Kokkos::Bitset, on every process.
TEUCHOS_UNIT_TEST_TEMPLATE_2_DECL(Map, makeColMap_largeRange, LO, GO) {
  if (sizeof(GO) < 8) {
    out << "Skipped: the global ordinal type has fewer than 64 bits" << std::endl;
    return;
  }
  const int numRanks = Tpetra::getDefaultComm()->getSize();
  const GO offset    = GO(1) << 32;
  // With several processes, the distributed directory of the (noncontiguous) domain map splits [min, max] of its GIDs
  // among the processes, so each one's share must have local indices.
  if (numRanks > 1 && (offset + 5 * numRanks) / numRanks >= static_cast<GO>(std::numeric_limits<LO>::max())) {
    out << "Skipped: the distributed directory of the domain map would need more local indices per process than LO has" << std::endl;
    return;
  }
  auto domainGids = [&](int r) {
    std::vector<GO> gids;
    for (GO i = 0; i < 5; ++i) gids.push_back(5 * r + i);
    for (GO i = 0; i < 5; ++i) gids.push_back(offset + 5 * r + i);
    return gids;
  };
  auto colGids = [&](int r) {
    const int next = (r + 1) % numRanks;
    return std::vector<GO>{5 * r + 3, offset + 5 * next + 1, 5 * r, offset + 5 * r + 4, offset + 5 * next + 1, 5 * next + 2};
  };
  checkMakeColMap<LO, GO>(domainGids, colGids, out, success);
}

//
// INSTANTIATIONS
//

#define UNIT_TEST_GROUP(LO, GO)                                        \
  TEUCHOS_UNIT_TEST_TEMPLATE_2_INSTANT(Map, makeColMap, LO, GO)        \
  TEUCHOS_UNIT_TEST_TEMPLATE_2_INSTANT(Map, makeColMap_sparse, LO, GO) \
  TEUCHOS_UNIT_TEST_TEMPLATE_2_INSTANT(Map, makeColMap_largeRange, LO, GO)

TPETRA_ETI_MANGLING_TYPEDEFS()

TPETRA_INSTANTIATE_LG(UNIT_TEST_GROUP)

}  // namespace
