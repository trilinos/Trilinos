// @HEADER
// *****************************************************************************
//           Trilinos: An Object-Oriented Solver Framework
//
// Copyright 2001-2024 NTESS and the Trilinos contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

//--------------------------------------------------------------------
// This file is a self-contained example of rebalancing the contents of
// a matrix and a vector among different MPI nodes. The matrix is formed,
// on purpose, in an unbalanced way.
//
// This example now uses Tpetra + Zoltan2 for rebalance, combining aspects
// of Zoltan2's graph example with the original local matrix setup.
//
// The resulting linear system is passed to Belos to solve.
//--------------------------------------------------------------------

#include <Tpetra_Core.hpp>
#include <Tpetra_CrsMatrix.hpp>

#include <TrilinosCouplings_Rebalance_LinearProblem.hpp>
#include <Tpetra_CrsSingletonFilter_LinearProblem.hpp>
#include <Tpetra_SolverMap_LinearProblem.hpp>
#include <Tpetra_Reindex_LinearProblem.hpp>

#include <BelosSolverFactory.hpp>
#include <BelosTpetraAdapter.hpp>

#include <Teuchos_Comm.hpp>
#include <Teuchos_RCP.hpp>
#include <MatrixMarket_Tpetra.hpp>

using Teuchos::RCP;
using Teuchos::rcp;

bool runExample(const Teuchos::RCP<const Teuchos::Comm<int> >& comm) {
  int localProc( comm->getRank() );

  using Map_t      = Tpetra::Map<>;
  using LocalId_t  = Map_t::local_ordinal_type;
  using GlobalId_t = Map_t::global_ordinal_type;
  using Node_t     = Map_t::node_type;
  using Scalar_t   = Tpetra::Details::DefaultTypes::scalar_type;
  using MultiV_t   = Tpetra::MultiVector<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using Op_t       = Tpetra::Operator<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using Matrix_t   = Tpetra::CrsMatrix<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using Problem_t  = Tpetra::LinearProblem<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using SolverMap_t= Tpetra::SolverMap_LinearProblem<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using Reindex_t  = Tpetra::Reindex_LinearProblem<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using CrsFilter_t= Tpetra::CrsSingletonFilter_LinearProblem<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using Rebalance_t= TrilinosCouplings::Rebalance_LinearProblem<Scalar_t, LocalId_t, GlobalId_t, Node_t>;
  using Reader_t   = Tpetra::MatrixMarket::Reader<Matrix_t>;

  // ****************************************************************
  // Step 1/7: load a linear system to redistribute
  //            over processors.
  // ****************************************************************
  RCP<Matrix_t> A_Original;
  RCP<MultiV_t> LHS_Original, RHS_Original;

  A_Original                      = Reader_t::readSparseFile("SF3_Matrix_Original.mm", comm);
  RCP<const Map_t> A_Original_Map = A_Original->getRangeMap();
  RHS_Original                    = Reader_t::readDenseFile("SF3_RHS_Original.mm", comm, A_Original_Map);

  bool verbose                             = true;
  bool run_on_host                         = true;
  RCP<MultiV_t> x                     = rcp(new MultiV_t(A_Original_Map, RHS_Original->getNumVectors()));
  RCP<Problem_t> preSingletonProblem  = rcp(new Problem_t(A_Original, x, RHS_Original));

  // ****************************************************************
  // Step 2/7: create and apply singleton filter
  // ****************************************************************
  CrsFilter_t SingletonTransform(run_on_host, verbose);
  RCP<Problem_t> postSingletonProblem = SingletonTransform(preSingletonProblem);

  // Set matrix to zero to make sure fwd() is moving data from original linear system to singleton filtered system
  Teuchos::rcp_dynamic_cast<Matrix_t>(postSingletonProblem->getMatrix())->setAllToScalar( Teuchos::ScalarTraits<Scalar_t>::zero() );
  postSingletonProblem->getRHS()->putScalar( Teuchos::ScalarTraits<Scalar_t>::zero() );

  SingletonTransform.fwd();

  // ****************************************************************
  // Step 3/7: create and apply solver map transform
  // ****************************************************************
  SolverMap_t SolverMapTransform;
  RCP<Problem_t> postSolverMapProblem = SolverMapTransform(postSingletonProblem);
  SolverMapTransform.fwd();

  // ****************************************************************
  // Step 4/7: create and apply reindex transform
  // ****************************************************************
  RCP<Map_t const> newRowMap(Teuchos::null);
  Reindex_t ReindexTransform(newRowMap);
  RCP<Problem_t> postReindexProblem = ReindexTransform(postSolverMapProblem);
  ReindexTransform.fwd();

  // ****************************************************************
  // Step 5/7: create and apply the rebalance transform
  // ****************************************************************
  std::string partitioningMethod("block"); // "scotch" "parmetis"
  RCP<Teuchos::ParameterList> paramListForZoltan2PartitioningProblem = rcp<Teuchos::ParameterList>( new Teuchos::ParameterList() );
  paramListForZoltan2PartitioningProblem->set("partitioning_approach", "partition");
  paramListForZoltan2PartitioningProblem->set("algorithm", partitioningMethod);

  Rebalance_t RebalanceTransform( paramListForZoltan2PartitioningProblem );
  RCP<Problem_t> transformedLP = RebalanceTransform(postReindexProblem);

  RCP<Matrix_t> rebalancedMatrix = Teuchos::rcp_dynamic_cast<Matrix_t>( transformedLP->getMatrix() );
  RCP<MultiV_t> rebalancedLhs    = transformedLP->getLHS();
  RCP<MultiV_t> rebalancedRhs    = transformedLP->getRHS();

  // Set matrix to zero to make sure fwd() is moving data from original linear problem to rebalanced linear problem
  rebalancedMatrix->setAllToScalar( Teuchos::ScalarTraits<Scalar_t>::zero() );
  rebalancedRhs->putScalar( Teuchos::ScalarTraits<Scalar_t>::zero() );

  RebalanceTransform.fwd();

  // Check that the reduced and rebalanced linear system has zero dimension
  TEUCHOS_ASSERT(rebalancedMatrix->getGlobalNumRows() == 0);
  TEUCHOS_ASSERT(rebalancedMatrix->isFillActive() == false);

  return true;
}

int main(int argc, char** argv) {

  Tpetra::ScopeGuard tpetraScope(&argc, &argv);

  { // Avoiding objects to persist after MPI_Finalize or Kokkos::finalize
    Teuchos::RCP< const Teuchos::Comm<int> > comm = Tpetra::getDefaultComm();
    if ( runExample(comm) ) {
      std::cout << "End Result: TEST PASSED" << std::endl;
    }
    else {
      std::cout << "End Result: TEST FAILED!" << std::endl;
    }

  }

  return 0;
}
