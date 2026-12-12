// @HEADER
// *****************************************************************************
//           Galeri: Finite Element and Matrix Generation Package
//
// Copyright 2006 ETHZ/NTESS and the Galeri contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "Galeri_XpetraMaps.hpp"
#include "Galeri_XpetraMatrixTypes.hpp"
#include "Galeri_XpetraProblemFactory.hpp"
#include "Tpetra_Core.hpp"
#include "Tpetra_CrsMatrix.hpp"
#include "Tpetra_MultiVector.hpp"
#include "Galeri_Elasticity2DWithTpetra.hpp"
#include "Galeri_Elasticity3DWithTpetra.hpp"
#include "Galeri_ElasticityTestUtilities.hpp"
#include "Teuchos_TimeMonitor.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using scalar_type = double;
using map_type    = Tpetra::Map<>;
using matrix_type = Tpetra::CrsMatrix<>;
using vector_type = Tpetra::MultiVector<>;
using graph_type  = Tpetra::CrsGraph<>;
using LO          = typename map_type::local_ordinal_type;
using GO          = typename map_type::global_ordinal_type;

struct TestCase {
  std::string problem;
  Teuchos::Array<GO> globalDimensions;
  LO dofsPerNode;
  int ranks;
};

TestCase getTestCase(const std::string& name) {
  if (name == "Serial1DThreePoint")
    return {"Laplace1D", {8}, 1, 1};
  if (name == "Serial2DFivePoint")
    return {"Laplace2D", {5, 4}, 1, 1};
  if (name == "Serial3DSevenPoint")
    return {"Laplace3D", {4, 3, 5}, 1, 1};
  if (name == "Serial2DNinePointTwoDofs")
    return {"Elasticity2D", {5, 4}, 2, 1};
  if (name == "Mpi2DFivePoint")
    return {"Laplace2D", {8, 6}, 1, 4};
  if (name == "Mpi2DNinePointTwoDofs")
    return {"Elasticity2D", {8, 6}, 2, 4};
  if (name == "Mpi3D27PointThreeDofs")
    return {"Elasticity3D", {6, 4, 4}, 3, 4};
  if (name == "Mpi3DBrick27Point")
    return {"Brick3D", {6, 4, 4}, 1, 4};
  throw std::invalid_argument("Unknown test case: " + name);
}

std::vector<GO> globalColumns(const graph_type& graph, const LO row) {
  graph_type::local_inds_host_view_type columns;
  graph.getLocalRowView(row, columns);
  std::vector<GO> result(columns.size());
  for (size_t i = 0; i < result.size(); ++i)
    result[i] = graph.getColMap()->getGlobalElement(columns[i]);
  std::sort(result.begin(), result.end());
  return result;
}

void compareGraphs(const graph_type& actual, const graph_type& expected) {
  if (!actual.getRowMap()->isSameAs(*expected.getRowMap()) ||
      actual.getGlobalNumEntries() != expected.getGlobalNumEntries() ||
      actual.getLocalNumEntries() != expected.getLocalNumEntries())
    throw std::runtime_error("Graph maps or entry counts differ");
  for (size_t row = 0; row < actual.getLocalNumRows(); ++row)
    if (globalColumns(actual, static_cast<LO>(row)) !=
        globalColumns(expected, static_cast<LO>(row)))
      throw std::runtime_error("Columns differ in local row " +
                               std::to_string(row));
}

auto globalEntries(const matrix_type& matrix, const LO row) {
  matrix_type::local_inds_host_view_type columns;
  matrix_type::values_host_view_type values;
  matrix.getLocalRowView(row, columns, values);
  std::vector<std::pair<GO, scalar_type>> entries;
  entries.reserve(columns.size());
  for (size_t i = 0; i < columns.size(); ++i)
    entries.emplace_back(matrix.getColMap()->getGlobalElement(columns[i]), values[i]);
  std::sort(entries.begin(), entries.end());
  return entries;
}

void compareMatrices(const matrix_type& actual, const matrix_type& expected,
                     const scalar_type relativeTolerance = 0.) {
  if (!actual.isFillComplete())
    throw std::runtime_error("Tpetra matrix is not fill complete");
  compareGraphs(*actual.getCrsGraph(), *expected.getCrsGraph());
  for (size_t row = 0; row < actual.getLocalNumRows(); ++row) {
    const auto actualEntries   = globalEntries(actual, static_cast<LO>(row));
    const auto expectedEntries = globalEntries(expected, static_cast<LO>(row));
    scalar_type scale          = 1.;
    for (const auto& entry : expectedEntries)
      scale = std::max(scale, std::abs(entry.second));
    for (size_t i = 0; i < actualEntries.size(); ++i)
      if (!(std::abs(actualEntries[i].second - expectedEntries[i].second) <=
            relativeTolerance * scale))
        throw std::runtime_error("Matrix entries differ in local row " + std::to_string(row));
  }
}

void runTest(const TestCase& test,
             const Teuchos::RCP<const Teuchos::Comm<int>>& comm,
             const bool keepBCs, const Galeri::Xpetra::DirBC dirichlet) {
  if (comm->getSize() != test.ranks)
    throw std::runtime_error("Wrong number of MPI ranks");

  Teuchos::ParameterList parameters;
  using namespace Galeri::Xpetra;
  parameters.set("keepBCs", keepBCs);
  parameters.set("left boundary", dirichlet & DIR_LEFT ? "Dirichlet" : "Neumann");
  parameters.set("right boundary", dirichlet & DIR_RIGHT ? "Dirichlet" : "Neumann");
  parameters.set("bottom boundary", dirichlet & DIR_BOTTOM ? "Dirichlet" : "Neumann");
  parameters.set("top boundary", dirichlet & DIR_TOP ? "Dirichlet" : "Neumann");
  parameters.set("front boundary", dirichlet & DIR_FRONT ? "Dirichlet" : "Neumann");
  parameters.set("back boundary", dirichlet & DIR_BACK ? "Dirichlet" : "Neumann");
  const int dimensions = test.globalDimensions.size();
  parameters.set("nx", test.globalDimensions[0]);
  if (dimensions > 1) parameters.set("ny", test.globalDimensions[1]);
  if (dimensions > 2) parameters.set("nz", test.globalDimensions[2]);
  const std::string mapType = dimensions == 1 ? "Cartesian1D" : dimensions == 2 ? "Cartesian2D"
                                                                                : "Cartesian3D";
  auto nodeMap              = Galeri::Xpetra::CreateMap<LO, GO, map_type>(
      mapType, comm, parameters);
  Teuchos::RCP<const map_type> rowMap = nodeMap;
  namespace experimental              = Galeri::Xpetra::WithTpetra;
  if (test.dofsPerNode != 1)
    rowMap = experimental::expandNodeMap(rowMap, test.dofsPerNode);
  auto problem = Galeri::Xpetra::BuildProblem<
      scalar_type, LO, GO, map_type, matrix_type, vector_type>(
      test.problem, rowMap, parameters);
  Teuchos::RCP<matrix_type> referenceMatrix;
  comm->barrier();
  Kokkos::fence();
  {
    Teuchos::TimeMonitor timer(*Teuchos::TimeMonitor::getNewTimer(
        "Galeri: full matrix construction"));
    // The Laplace1D problem always passes keepBCs=false to its TriDiag builder.
    if (test.problem == "Laplace1D" && keepBCs)
      referenceMatrix = Galeri::Xpetra::TriDiag<scalar_type, LO, GO, map_type, matrix_type>(
          rowMap, test.globalDimensions[0], 2., -1., -1., dirichlet, keepBCs, "Laplace 1D");
    else
      referenceMatrix = problem->BuildMatrix();
    Kokkos::fence();
  }

  Teuchos::Array<LO> localDimensions(dimensions);
  localDimensions[0] = parameters.get<LO>("lnx");
  if (dimensions > 1) localDimensions[1] = parameters.get<LO>("lny");
  if (dimensions > 2) localDimensions[2] = parameters.get<LO>("lnz");
  const Teuchos::Array<LO>& constLocalDimensions = localDimensions;
  if (test.dofsPerNode == 1) {
    using namespace Galeri::Xpetra::WithTpetra;
    const auto& dims = test.globalDimensions;
    const auto local = constLocalDimensions();
    Teuchos::RCP<matrix_type> matrix;
    if (test.problem == "Laplace1D")
      matrix = TriDiag<scalar_type, LO, GO, map_type, matrix_type>(
          rowMap, dims[0], 2., -1., -1., dirichlet, keepBCs, "Laplace 1D", local);
    else if (test.problem == "Laplace2D")
      matrix = Cross2D<scalar_type, LO, GO, map_type, matrix_type>(
          rowMap, dims[0], dims[1], 4., -1., -1., -1., -1., dirichlet, keepBCs, "Laplace 2D", local);
    else if (test.problem == "Brick3D")
      matrix = Brick3D<scalar_type, LO, GO, map_type, matrix_type>(
          rowMap, dims[0], dims[1], dims[2], 26., -1., -1., -1., -1., -1., -1.,
          dirichlet, keepBCs, "3D 27 point stencil", local);
    else
      matrix = Cross3D<scalar_type, LO, GO, map_type, matrix_type>(
          rowMap, dims[0], dims[1], dims[2], 6., -1., -1., -1., -1., -1., -1.,
          dirichlet, keepBCs, "Laplace 3D", local);

    compareMatrices(*matrix, *referenceMatrix);
    if (test.problem == "Brick3D") {
      for (const bool scaleNeumann : {false, true}) {
        const auto expected = Galeri::Xpetra::Scalar3D_27Pt<scalar_type, LO, GO, map_type, matrix_type>(
            rowMap, dims[0], dims[1], dims[2],
            -1., -1., -1., -1., -1., -1., -1., -1., -1.,
            -1., -1., -1., -1., 26., -1., -1., -1., -1.,
            -1., -1., -1., -1., -1., -1., -1., -1., -1.,
            dirichlet, keepBCs, "Scalar3D_27Pt", scaleNeumann);
        const auto actual = experimental::Scalar3D_27Pt<scalar_type, LO, GO, map_type, matrix_type>(
            rowMap, dims[0], dims[1], dims[2],
            -1., -1., -1., -1., -1., -1., -1., -1., -1.,
            -1., -1., -1., -1., 26., -1., -1., -1., -1.,
            -1., -1., -1., -1., -1., -1., -1., -1., -1.,
            dirichlet, keepBCs, "Scalar3D_27Pt", scaleNeumann, local);
        compareMatrices(*actual, *expected);
      }
    }
    return;
  }
  Teuchos::RCP<matrix_type> matrix;
  if (test.problem == "Elasticity2D") {
    experimental::Elasticity2DProblem<scalar_type, LO, GO, map_type, matrix_type, vector_type>
        elasticityProblem(parameters, rowMap);
    matrix = elasticityProblem.BuildMatrix();
  } else {
    experimental::Elasticity3DProblem<scalar_type, LO, GO, map_type, matrix_type, vector_type>
        elasticityProblem(parameters, rowMap);
    matrix = elasticityProblem.BuildMatrix();
  }
  // The accumulation order can differ between dynamic and static graphs.
  compareMatrices(*matrix, *referenceMatrix, 1.e-12);
}

}  // namespace

int main(int argc, char* argv[]) {
  Tpetra::ScopeGuard scope(&argc, &argv);
  const auto comm = Tpetra::getDefaultComm();
  int success     = argc == 2;
  try {
    if (success) {
      using namespace Galeri::Xpetra;
      const auto test = getTestCase(argv[1]);
      runTest(test, comm, false, DIR_ALL);
      if (test.dofsPerNode == 1) {
        const DirBC mixed = DIR_LEFT | DIR_TOP | DIR_BACK;
        runTest(test, comm, false, mixed);
        runTest(test, comm, true, mixed);
        runTest(test, comm, true, DIR_ALL);
        runTest(test, comm, true, 0);
      } else {
        runTest(test, comm, true, DIR_LEFT);
      }
    }
  } catch (const std::exception& error) {
    std::cerr << "Rank " << comm->getRank() << ": " << error.what() << '\n';
    success = 0;
  }
  int globalSuccess = 0;
  Teuchos::reduceAll(*comm, Teuchos::REDUCE_MIN, success,
                     Teuchos::outArg(globalSuccess));
  Teuchos::TimeMonitor::summarize();
  if (comm->getRank() == 0)
    std::cout << "End Result: TEST "
              << (globalSuccess ? "PASSED" : "FAILED") << '\n';
  return globalSuccess ? EXIT_SUCCESS : EXIT_FAILURE;
}
