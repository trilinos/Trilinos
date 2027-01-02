// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef MUELU_TEST_HELPERS_MULTIPHYS_HPP
#define MUELU_TEST_HELPERS_MULTIPHYS_HPP

#include <Teuchos_ArrayRCP.hpp>
#include <Teuchos_ParameterList.hpp>
#include <Teuchos_RCP.hpp>

#include <Xpetra_BlockedCrsMatrix.hpp>
#include <Xpetra_CrsMatrixWrap.hpp>
#include <Xpetra_MapExtractor.hpp>
#include <Xpetra_MatrixFactory.hpp>
#include <Xpetra_MultiVector.hpp>

#include <Galeri_XpetraMaps.hpp>
#include <Galeri_XpetraProblemFactory.hpp>

#include <algorithm>

namespace MueLuTests {
namespace TestHelpers {
namespace MultiPhys {

//! Inputs of MueLu::MultiPhys for a two-field problem.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
struct TwoFieldProblem {
  using Matrix                = Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using MultiVector           = Xpetra::MultiVector<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using RealValuedMultiVector = Xpetra::MultiVector<typename Teuchos::ScalarTraits<Scalar>::coordinateType, LocalOrdinal, GlobalOrdinal, Node>;

  Teuchos::RCP<Matrix> A;  // merged (monolithic) 2x2 operator
  Teuchos::ArrayRCP<Teuchos::RCP<Matrix>> auxMatrices;
  Teuchos::ArrayRCP<Teuchos::RCP<MultiVector>> nullspaces;
  Teuchos::ArrayRCP<Teuchos::RCP<RealValuedMultiVector>> coords;
};

/// The problem of test/scaling/MultiphysDriver: 2D Laplacians on an nx x ny grid (field 0) and an nx x ny/3 grid
/// (field 1), coupled pointwise by alpha (block (0,1)) and beta (block (1,0)), merged into one operator. The auxiliary
/// matrices are the diagonal blocks; each field has its coordinates and a constant nullspace.
template <class Scalar, class LocalOrdinal, class GlobalOrdinal, class Node>
TwoFieldProblem<Scalar, LocalOrdinal, GlobalOrdinal, Node> BuildTwoFieldProblem(const Teuchos::RCP<const Teuchos::Comm<int>>& comm, Xpetra::UnderlyingLib lib,
                                                                                GlobalOrdinal nx, GlobalOrdinal ny, Scalar alpha, Scalar beta) {
  using Map              = Xpetra::Map<LocalOrdinal, GlobalOrdinal, Node>;
  using Matrix           = Xpetra::Matrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using CrsWrap          = Xpetra::CrsMatrixWrap<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using MultiVector      = Xpetra::MultiVector<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using MapExtractor     = Xpetra::MapExtractor<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using BlockedCrsMatrix = Xpetra::BlockedCrsMatrix<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using Problem          = TwoFieldProblem<Scalar, LocalOrdinal, GlobalOrdinal, Node>;
  using GO               = GlobalOrdinal;

  auto galeriList = [&](GO nxField, GO nyField) {
    Teuchos::ParameterList list;
    list.set("nx", nxField);
    list.set("ny", nyField);
    list.set("mx", 1);
    list.set("my", comm->getSize());
    return list;
  };

  Problem problem;
  problem.auxMatrices = Teuchos::ArrayRCP<Teuchos::RCP<Matrix>>(2);
  problem.nullspaces  = Teuchos::ArrayRCP<Teuchos::RCP<MultiVector>>(2);
  problem.coords      = Teuchos::ArrayRCP<Teuchos::RCP<typename Problem::RealValuedMultiVector>>(2);
  std::vector<Teuchos::RCP<const Map>> maps(2);
  const GO nyField[2] = {ny, ny / 3};
  for (int f = 0; f < 2; ++f) {
    auto list              = galeriList(nx, nyField[f]);
    maps[f]                = Galeri::Xpetra::CreateMap<LocalOrdinal, GlobalOrdinal, Node>(lib, "Cartesian2D", comm, list);
    auto galeri            = Galeri::Xpetra::BuildProblem<Scalar, LocalOrdinal, GlobalOrdinal, Map, CrsWrap, MultiVector>("Laplace2D", maps[f], list);
    problem.auxMatrices[f] = Teuchos::rcp_dynamic_cast<Matrix>(galeri->BuildMatrix(), true);
    problem.coords[f]      = galeri->BuildCoords();
    problem.nullspaces[f]  = galeri->BuildNullspace();
  }

  // Each local row of the range field couples to the proportionally placed local row of the domain field.
  auto coupling = [](const Teuchos::RCP<const Map>& rangeMap, const Teuchos::RCP<const Map>& domainMap, Scalar value) {
    Teuchos::RCP<Matrix> M = Xpetra::MatrixFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>::Build(rangeMap, 1);
    const auto rangeGids   = rangeMap->getLocalElementList();
    const auto domainGids  = domainMap->getLocalElementList();
    const size_t nRange    = rangeGids.size();
    const size_t nDomain   = domainGids.size();
    for (size_t i = 0; i < nRange && nDomain > 0; ++i) {
      const size_t j = std::min((i * nDomain) / nRange, nDomain - size_t(1));
      M->insertGlobalValues(rangeGids[i], Teuchos::tuple<GO>(domainGids[j]), Teuchos::tuple<Scalar>(value));
    }
    M->fillComplete(domainMap, rangeMap);
    return M;
  };

  // Thyra-style block numbering (both fields start at GID 0); Merge() gives the Xpetra-numbered operator.
  Teuchos::RCP<const MapExtractor> rangeExtractor  = Teuchos::rcp(new MapExtractor(maps[0], maps, true));
  Teuchos::RCP<const MapExtractor> domainExtractor = Teuchos::rcp(new MapExtractor(maps[0], maps, true));
  auto blockedA                                    = Teuchos::rcp(new BlockedCrsMatrix(rangeExtractor, domainExtractor, 5));
  blockedA->setMatrix(0, 0, problem.auxMatrices[0]);
  blockedA->setMatrix(1, 1, problem.auxMatrices[1]);
  blockedA->setMatrix(0, 1, coupling(maps[0], maps[1], alpha));
  blockedA->setMatrix(1, 0, coupling(maps[1], maps[0], beta));
  blockedA->fillComplete();
  problem.A = blockedA->Merge();
  return problem;
}

}  // namespace MultiPhys
}  // namespace TestHelpers
}  // namespace MueLuTests

#endif  // MUELU_TEST_HELPERS_MULTIPHYS_HPP
