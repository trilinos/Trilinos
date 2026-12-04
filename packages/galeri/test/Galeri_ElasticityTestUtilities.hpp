// @HEADER
// *****************************************************************************
//           Galeri: Finite Element and Matrix Generation Package
//
// Copyright 2006 ETHZ/NTESS and the Galeri contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef GALERI_ELASTICITYTESTUTILITIES_HPP
#define GALERI_ELASTICITYTESTUTILITIES_HPP

#include "Teuchos_Array.hpp"
#include "Tpetra_Map.hpp"

namespace Galeri::Xpetra::WithTpetra {

inline constexpr int elasticityDofsPerNode = 3;

template <class Map>
Teuchos::RCP<const Map> expandNodeMap(const Teuchos::RCP<const Map>& nodeMap,
                                      const typename Map::local_ordinal_type dofsPerNode) {
  using GO = typename Map::global_ordinal_type;
  using LO = typename Map::local_ordinal_type;
  Teuchos::Array<GO> gids(nodeMap->getLocalNumElements() * dofsPerNode);
  size_t output       = 0;
  const auto nodeGids = nodeMap->getMyGlobalIndices();
  for (size_t i = 0; i < nodeGids.extent(0); ++i)
    for (LO dof = 0; dof < dofsPerNode; ++dof)
      gids[output++] = nodeGids(i) * dofsPerNode + dof;
  return Teuchos::rcp(new Map(nodeMap->getGlobalNumElements() * dofsPerNode,
                              gids(), nodeMap->getIndexBase(), nodeMap->getComm()));
}

}  // namespace Galeri::Xpetra::WithTpetra

#endif
