// @HEADER
// *****************************************************************************
//          Tpetra: Templated Linear Algebra Services Package
//
// Copyright 2008 NTESS and the Tpetra contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "SingletonFiltering_TestUtils.hpp"

#include <Tpetra_TestingUtilities.hpp>
#include <Teuchos_UnitTestHelpers.hpp>
#include <Tpetra_CrsSingletonFilter_LinearProblem.hpp>
#include <Tpetra_SolverMap_LinearProblem.hpp>
#include <Tpetra_Reindex_LinearProblem.hpp>

#include <Tpetra_CrsMatrix.hpp>
#include <Teuchos_Comm.hpp>
#include <Teuchos_RCP.hpp>
#include <TpetraExt_MatrixMatrix.hpp>

namespace {

using Teuchos::Comm;
using Teuchos::RCP;
using Teuchos::rcp;
using Tpetra::TestingUtilities::getDefaultComm;

// Unit Tests
// --------------------------------------------------------------------------

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(SingletonFiltering_P1, badTransform, LO, GO, Scalar, Node) {

  if (Teuchos::ScalarTraits<Scalar>::isComplex) return;  // MatrixMarket reader does not work properly with complex.

  using Problem_t               = typename Tpetra::LinearProblem<Scalar, LO, GO, Node>;
  using CrsSingletonFiltering_t = typename Tpetra::CrsSingletonFilter_LinearProblem<Scalar, LO, GO, Node>;
  using CrsMatrix_t             = typename CrsSingletonFiltering_t::crs_matrix_type;
  using MultiVector_t           = typename CrsSingletonFiltering_t::multivector_type;
  using Map_t                   = typename CrsSingletonFiltering_t::map_type;
  using LinearProblem_t         = typename CrsSingletonFiltering_t::linear_problem_type;
  using SolverMap_t             = typename Tpetra::SolverMap_LinearProblem<Scalar, LO, GO, Node>;
  using Reindex_t               = typename Tpetra::Reindex_LinearProblem<Scalar, LO, GO, Node>;
  using Reader_t                = typename Tpetra::MatrixMarket::Reader<CrsMatrix_t>;

  auto Comm = Tpetra::getDefaultComm();
      
  RCP<CrsMatrix_t> A_Original; 
  RCP<MultiVector_t> RHS_Original;

  RCP<const Map_t> rowmap = Reader_t::readMapFile("SF4_RowMap.mm", Comm);
  RCP<const Map_t> colmap = Reader_t::readMapFile("SF4_ColMap.mm", Comm);
  RCP<const Map_t> domainmap = Reader_t::readMapFile("SF4_DomainMap.mm", Comm);
  RCP<const Map_t> rangemap = Reader_t::readMapFile("SF4_RangeMap.mm", Comm);

  A_Original                      = Reader_t::readSparseFile("SF4_Matrix_Original.mm", rowmap, colmap, domainmap, rangemap);
  RHS_Original                    = Reader_t::readDenseFile("SF4_RHS_Original.mm", Comm, rowmap);
  
  bool verbose                             = true;
  bool run_on_host                         = false;
  RCP<MultiVector_t> x                     = rcp(new MultiVector_t(rowmap, RHS_Original->getNumVectors()));
  RCP<LinearProblem_t> preSingletonProblem = rcp(new LinearProblem_t(A_Original, x, RHS_Original));
  
  // Singleton Transform Forward
  CrsSingletonFiltering_t SingletonTransform(run_on_host, verbose);
  RCP<Problem_t> postSingletonProblem = SingletonTransform(preSingletonProblem);
  SingletonTransform.fwd();     

  // Test so long as not long long.
  if constexpr (!std::is_same<Scalar, long long>::value) {
    Teuchos::FancyOStream fos (Teuchos::rcpFromRef (std::cout));
    fos << "MultiVector postSingletonProblem->getLHS():" << std::endl;
    postSingletonProblem->getLHS()->describe(fos, Teuchos::VERB_EXTREME);
  }

  // Solver Map Transform Forward
  SolverMap_t SolverMapTransform;
  RCP<Problem_t> postSolverMapProblem = SolverMapTransform(postSingletonProblem);
  SolverMapTransform.fwd();

  // Reindex Transform Forward
  Teuchos::RCP<Map_t const> newRowMap(Teuchos::null);
  Reindex_t ReindexTransform(newRowMap);
  RCP<Problem_t> postReindexProblem = ReindexTransform(postSolverMapProblem);
  ReindexTransform.fwd();
}

#define UNIT_TEST_GROUP(SCALAR, LO, GO, NODE)                                                           \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(SingletonFiltering_P1, badTransform, LO, GO, SCALAR, NODE)

TPETRA_ETI_MANGLING_TYPEDEFS()

TPETRA_INSTANTIATE_SLGN_NO_ORDINAL_SCALAR(UNIT_TEST_GROUP)

}  // namespace
