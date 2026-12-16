// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

// Tests which orientations WorksetContainer gives its worksets.
//
// Worksets that are not partitioned only have owned cells. They must use the
// container's local orientations, built with panzer::buildIntrepidOrientation,
// which is cheap. Partitioned worksets also have ghost cells, numbered the way
// OrientationsInterface numbers them. Those must use the factory's
// OrientationsInterface or, without one, an OrientationsInterface the container
// builds once from its global indexer. Using the local orientations there gives
// ghost cells the wrong orientations.
//
// Each case runs with lazy and classic (eager) workset evaluation.
//
// The test builds its own mesh so that cells have different orientations, and
// finds each workset cell, ghost cells included, from its vertex coordinates.
// That gives an expected orientation for every cell that does not depend on
// Panzer's cell numbering.

#include <Teuchos_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_RCP.hpp>

#include "Teuchos_DefaultComm.hpp"

#include "Panzer_WorksetContainer.hpp"
#include "Panzer_Workset_Utilities.hpp"
#include "Panzer_IntrepidBasisFactory.hpp"
#include "Panzer_DOFManager.hpp"
#include "Panzer_OrientationsInterface.hpp"
#include "Panzer_CellData.hpp"
#include "Panzer_IntegrationRule.hpp"
#include "Panzer_PureBasis.hpp"
#include "Panzer_SubcellConnectivity.hpp"

#include "Panzer_STK_Interface.hpp"
#include "Panzer_STKConnManager.hpp"
#include "Panzer_STK_WorksetFactory.hpp"

#include <cmath>
#include <set>

namespace panzer {
namespace {

const std::string element_block = "eblock-0_0";

// HDiv order 1 on quads has one basis function per face
const panzer::BasisDescriptor hdiv_basis(1, "HDiv");

// Restores the process-wide workset evaluation mode on scope exit
struct LazyModeGuard {
  explicit LazyModeGuard(const bool lazy) : previous_(useLazyWorksetEvaluation())
  { setUseLazyWorksetEvaluation(lazy); }
  ~LazyModeGuard() { setUseLazyWorksetEvaluation(previous_); }
  const bool previous_;
};

struct MeshAndDOFs {
  Teuchos::RCP<panzer_stk::STK_Interface> mesh;
  Teuchos::RCP<panzer::DOFManager> dof_manager;
};

// A 4x3 mesh of unit quads, where cell (i,j) covers [i,i+1]x[j,j+1]
const int num_x_cells = 4;
const int num_y_cells = 3;

const shards::CellTopology quad_topology(shards::getCellTopologyData<shards::Quadrilateral<4>>());

stk::mesh::EntityId nodeId(const int i, const int j)
{ return j*(num_x_cells+1) + i + 1; }

// Node ids of cell (i,j), counter-clockwise from a corner that changes from
// cell to cell. Orientations follow the order of a cell's node ids, so
// neighboring cells get different orientations. The cells of a column all
// differ, so any reordering of a rank's ghost cells (one column) changes some
// orientation.
std::vector<stk::mesh::EntityId> cellNodes(const int i, const int j)
{
  const std::vector<stk::mesh::EntityId> ccw = {nodeId(i,j), nodeId(i+1,j), nodeId(i+1,j+1), nodeId(i,j+1)};
  const int rotation = (i + j) % 4;
  std::vector<stk::mesh::EntityId> nodes(4);
  for(int n=0; n<4; ++n)
    nodes[n] = ccw[(n+rotation)%4];
  return nodes;
}

// Rank r owns cell columns 2r and 2r+1, so partitioned worksets have ghost
// cells and the two cell numberings can differ.
MeshAndDOFs buildMeshAndDOFs()
{
  MeshAndDOFs out;

  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  TEUCHOS_ASSERT(size == 2);
  const int i_begin = 2*rank, i_end = 2*rank + 2;

  out.mesh = Teuchos::rcp(new panzer_stk::STK_Interface(2));
  out.mesh->addElementBlock(element_block, quad_topology.getCellTopologyData());
  out.mesh->initialize(MPI_COMM_WORLD);

  out.mesh->beginModification();
  for(int i=i_begin; i<=i_end; ++i)
    for(int j=0; j<=num_y_cells; ++j)
      out.mesh->addNode(nodeId(i,j), {double(i), double(j)});
  auto block = out.mesh->getElementBlockPart(element_block);
  for(int i=i_begin; i<i_end; ++i)
    for(int j=0; j<num_y_cells; ++j)
      out.mesh->addElement(Teuchos::rcp(new panzer_stk::ElementDescriptor(j*num_x_cells + i + 1, cellNodes(i,j))), block);
  out.mesh->endModification();
  out.mesh->buildSubcells();
  out.mesh->buildLocalElementIDs();

  const auto conn_manager = Teuchos::rcp(new panzer_stk::STKConnManager(out.mesh));
  out.dof_manager = Teuchos::rcp(new panzer::DOFManager(conn_manager,MPI_COMM_WORLD));
  auto intrepid_basis = panzer::createIntrepid2Basis<PHX::Device,double,double>(hdiv_basis.getType(),hdiv_basis.getOrder(),quad_topology);
  out.dof_manager->addField(element_block, "B", Teuchos::rcp(new panzer::Intrepid2FieldPattern(intrepid_basis)));
  out.dof_manager->buildGlobalUnknowns();

  return out;
}

// Quads have four edges
std::vector<int> edgeOrientations(const Intrepid2::Orientation & orientation)
{
  std::vector<int> edges(4);
  orientation.getEdgeOrientation(edges.data(), 4);
  return edges;
}

// Cells with orientations: owned and ghost cells, since virtual cells have none.
// Worksets that are not partitioned do not set the owned count, so use num_cells.
int numOrientationCells(const WorksetDetails & details)
{
  const int num_cells = details.numOwnedCells() + details.numGhostCells();
  return (num_cells > 0) ? num_cells : details.num_cells;
}

// Every cell with an orientation, owned or ghost, must use the orientation
// given by the node ids the mesh was built with. The cell is found from its
// vertex coordinates. Adds the expected orientations to distinct.
void checkCellOrientations(const WorksetDetails & details,
                           std::set<std::vector<int>> & distinct,
                           Teuchos::FancyOStream & out,
                           bool & success)
{
  const auto orientations = details.getOrientationsInterface()->getOrientations();
  const auto coords = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), details.getCellNodes().get_static_view());

  const int num_oriented_cells = numOrientationCells(details);
  for(int cell=0; cell<num_oriented_cells; ++cell) {
    double x = 0., y = 0.;
    for(int node=0; node<4; ++node) {
      x += coords(cell,node,0) / 4.;
      y += coords(cell,node,1) / 4.;
    }
    auto nodes = cellNodes(int(std::floor(x)), int(std::floor(y)));
    const Kokkos::View<stk::mesh::EntityId*,Kokkos::HostSpace> node_view(nodes.data(), nodes.size());
    const auto expected = edgeOrientations(Intrepid2::Orientation::getOrientation(quad_topology, node_view));

    TEST_ASSERT(edgeOrientations((*orientations)[details.cell_local_ids[cell]]) == expected);
    distinct.insert(expected);
  }
}

// On every face shared by two cells that have orientations (owned or ghost),
// the HDiv basis function of that face must point the same way in both cells.
void checkFaceOrientations(const WorksetDetails & details,
                           const BasisValues2<double> & basis_values,
                           Teuchos::FancyOStream & out,
                           bool & success)
{
  const auto vectors_d = basis_values.getVectorBasisValues(panzer::WeightBasis::No).get_static_view();
  auto vectors = Kokkos::create_mirror_view(vectors_d);
  Kokkos::deep_copy(vectors,vectors_d);

  const auto & faces = details.getFaceConnectivity();
  const int num_oriented_cells = numOrientationCells(details);

  int num_checked = 0;
  for(int face=0; face<faces.numSubcells(); ++face) {
    const int cell_0 = faces.cellForSubcellHost(face,0);
    const int cell_1 = faces.cellForSubcellHost(face,1);
    if(cell_0 < 0 or cell_1 < 0 or cell_0 >= num_oriented_cells or cell_1 >= num_oriented_cells)
      continue;

    // One surface point per face, ordered by local face, and basis i lives on face i
    const int lidx_0 = faces.localSubcellForSubcellHost(face,0);
    const int lidx_1 = faces.localSubcellForSubcellHost(face,1);
    for(int dim=0; dim<2; ++dim)
      TEST_FLOATING_EQUALITY(vectors(cell_0,lidx_0,lidx_0,dim) + 1.0, vectors(cell_1,lidx_1,lidx_1,dim) + 1.0, 1.e-12);
    ++num_checked;
  }

  // Each rank owns six of the twelve cells, so there are shared faces to check,
  // including faces between owned and ghost cells
  TEST_ASSERT(num_checked > 0);
}

// Worksets that are not partitioned use the container's local orientations.
// Without a global indexer they use the factory's interface instead.
void testLocalOrientations(const bool lazy,
                           const bool by_container,
                           Teuchos::FancyOStream & out,
                           bool & success)
{
  LazyModeGuard guard(lazy);
  const auto mesh_dofs = buildMeshAndDOFs();

  const int workset_size = 4;
  std::map<std::string, WorksetNeeds> needs_map;
  auto & needs = needs_map[element_block];
  needs.cellData = panzer::CellData(workset_size, Teuchos::rcp(new shards::CellTopology(quad_topology)));
  const auto int_rule = Teuchos::rcp(new panzer::IntegrationRule(2, needs.cellData));
  needs.int_rules.push_back(int_rule);
  needs.bases.push_back(Teuchos::rcp(new panzer::PureBasis(hdiv_basis.getType(), hdiv_basis.getOrder(), needs.cellData)));

  auto factory = Teuchos::rcp(new panzer_stk::WorksetFactory(mesh_dofs.mesh));
  Teuchos::RCP<const OrientationsInterface> factory_interface;
  if(not by_container) {
    factory_interface = Teuchos::rcp(new OrientationsInterface(mesh_dofs.dof_manager));
    factory->setOrientationsInterface(factory_interface);
  }
  auto container = Teuchos::rcp(new WorksetContainer(factory, needs_map));
  if(by_container)
    container->setGlobalIndexer(mesh_dofs.dof_manager);

  const auto worksets = container->getWorksets(WorksetDescriptor(element_block, WorksetSizeType::CLASSIC_MODE, false, true));
  TEST_ASSERT(worksets->size() > 0);

  const panzer::IntegrationDescriptor integrator(*int_rule);
  std::set<std::vector<int>> distinct;
  for(const auto & workset : *worksets) {
    if(workset.num_cells <= 0)
      continue;

    const auto interface = workset.getOrientationsInterface();
    TEST_ASSERT(interface != Teuchos::null);
    if(by_container) {
      TEST_EQUALITY(interface->getOrientations().get(), container->getOrientations().get());
    }
    else {
      TEST_EQUALITY(interface.get(), factory_interface.get());
    }

    const auto & basis_values = workset.getBasisValues(hdiv_basis, integrator, lazy);
    TEST_ASSERT(basis_values.orientationsApplied());
    checkCellOrientations(workset, distinct, out, success);
  }

  // Make sure the cells checked do not all share one orientation
  TEST_ASSERT(distinct.size() > 1);
}

// Partitioned worksets have ghost cells and must use one-ring orientations
void testPartitionedOrientations(const bool lazy,
                                 const bool by_factory,
                                 Teuchos::FancyOStream & out,
                                 bool & success)
{
  LazyModeGuard guard(lazy);
  const auto mesh_dofs = buildMeshAndDOFs();

  // One surface point per face, so the two cells of a face can be compared
  const panzer::IntegrationDescriptor integrator(0, panzer::IntegrationDescriptor::SURFACE);
  std::map<std::string, WorksetNeeds> needs_map;
  needs_map[element_block].addBasis(hdiv_basis);
  needs_map[element_block].addIntegrator(integrator);

  auto factory = Teuchos::rcp(new panzer_stk::WorksetFactory(mesh_dofs.mesh));
  Teuchos::RCP<const OrientationsInterface> factory_interface;
  if(by_factory) {
    factory_interface = Teuchos::rcp(new OrientationsInterface(mesh_dofs.dof_manager));
    factory->setOrientationsInterface(factory_interface);
  }
  auto container = Teuchos::rcp(new WorksetContainer(factory, needs_map));
  container->setGlobalIndexer(mesh_dofs.dof_manager);

  // Two partitioned descriptors, to check that the one-ring orientations are built once
  const auto worksets = container->getWorksets(WorksetDescriptor(element_block, WorksetSizeType::ALL_ELEMENTS, true, true));
  const auto other_worksets = container->getWorksets(WorksetDescriptor(element_block, 3, true, true));
  TEST_EQUALITY(worksets->size(), 1);
  TEST_ASSERT(other_worksets->size() > 0);

  const auto & workset = (*worksets)[0];
  TEST_ASSERT(workset.numGhostCells() > 0);

  const auto interface = workset.getOrientationsInterface();
  TEST_ASSERT(interface != Teuchos::null);
  if(by_factory) {
    TEST_EQUALITY(interface.get(), factory_interface.get());
  }
  else {
    TEST_INEQUALITY(interface->getOrientations().get(), container->getOrientations().get());
  }

  for(const auto & other : *other_worksets) {
    if(other.num_cells > 0) {
      TEST_EQUALITY(other.getOrientationsInterface().get(), interface.get());
    }
  }

  const auto & basis_values = workset.getBasisValues(hdiv_basis, integrator, lazy);
  TEST_ASSERT(basis_values.orientationsApplied());
  std::set<std::vector<int>> distinct;
  checkCellOrientations(workset, distinct, out, success);
  TEST_ASSERT(distinct.size() > 1);
  checkFaceOrientations(workset, basis_values, out, success);
}

}

TEUCHOS_UNIT_TEST(workset_container_orientations, from_orientations)
{
  auto orientations = Teuchos::rcp(new std::vector<Intrepid2::Orientation>(3));
  const auto interface = OrientationsInterface::fromOrientations(orientations);
  TEST_EQUALITY(interface->getOrientations().get(), orientations.get());
}

TEUCHOS_UNIT_TEST(workset_container_orientations, local_orientations_lazy)
{ testLocalOrientations(true, true, out, success); }

TEUCHOS_UNIT_TEST(workset_container_orientations, local_orientations_classic)
{ testLocalOrientations(false, true, out, success); }

TEUCHOS_UNIT_TEST(workset_container_orientations, factory_orientations_lazy)
{ testLocalOrientations(true, false, out, success); }

TEUCHOS_UNIT_TEST(workset_container_orientations, factory_orientations_classic)
{ testLocalOrientations(false, false, out, success); }

TEUCHOS_UNIT_TEST(workset_container_orientations, partitioned_container_lazy)
{ testPartitionedOrientations(true, false, out, success); }

TEUCHOS_UNIT_TEST(workset_container_orientations, partitioned_container_classic)
{ testPartitionedOrientations(false, false, out, success); }

TEUCHOS_UNIT_TEST(workset_container_orientations, partitioned_factory_lazy)
{ testPartitionedOrientations(true, true, out, success); }

TEUCHOS_UNIT_TEST(workset_container_orientations, partitioned_factory_classic)
{ testPartitionedOrientations(false, true, out, success); }

}
