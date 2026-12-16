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
#include "Panzer_STK_SquareQuadMeshFactory.hpp"
#include "Panzer_STKConnManager.hpp"
#include "Panzer_STK_WorksetFactory.hpp"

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

// A 4x3 quad mesh split over two ranks, so partitioned worksets have several
// ghost cells and the two cell numberings can differ.
MeshAndDOFs buildMeshAndDOFs()
{
  MeshAndDOFs out;

  auto pl = Teuchos::rcp(new Teuchos::ParameterList);
  pl->set("X Elements",4);
  pl->set("Y Elements",3);
  panzer_stk::SquareQuadMeshFactory factory;
  factory.setParameterList(pl);
  out.mesh = factory.buildMesh(MPI_COMM_WORLD);

  const auto conn_manager = Teuchos::rcp(new panzer_stk::STKConnManager(out.mesh));
  out.dof_manager = Teuchos::rcp(new panzer::DOFManager(conn_manager,MPI_COMM_WORLD));
  const auto & cell_topology = *out.mesh->getCellTopology(element_block);
  auto intrepid_basis = panzer::createIntrepid2Basis<PHX::Device,double,double>(hdiv_basis.getType(),hdiv_basis.getOrder(),cell_topology);
  out.dof_manager->addField(element_block, "B", Teuchos::rcp(new panzer::Intrepid2FieldPattern(intrepid_basis)));
  out.dof_manager->buildGlobalUnknowns();

  return out;
}

bool sameOrientation(const Intrepid2::Orientation & a, const Intrepid2::Orientation & b)
{
  // Quads have four edges
  int edges_a[4], edges_b[4];
  a.getEdgeOrientation(edges_a, 4);
  b.getEdgeOrientation(edges_b, 4);
  for(int e=0; e<4; ++e)
    if(edges_a[e] != edges_b[e])
      return false;
  return true;
}

// The orientations a partitioned workset uses must match one-ring orientations
// built independently from the global indexer, for every owned and ghost cell
void checkCellOrientations(const WorksetDetails & details,
                           const Teuchos::RCP<const panzer::GlobalIndexer> & indexer,
                           Teuchos::FancyOStream & out,
                           bool & success)
{
  const auto used = details.getOrientationsInterface()->getOrientations();
  const auto expected = OrientationsInterface(indexer).getOrientations();

  const int num_oriented_cells = details.numOwnedCells() + details.numGhostCells();
  int num_unaligned = 0;
  for(int cell=0; cell<num_oriented_cells; ++cell) {
    const auto local_id = details.cell_local_ids[cell];
    TEST_ASSERT(sameOrientation((*used)[local_id], (*expected)[local_id]));
    if(not (*expected)[local_id].isAlignedToReference())
      ++num_unaligned;
  }
  // A structured mesh gives every cell the same orientation, so the face check
  // below cannot tell cell numberings apart; this check and the interface
  // selection checks can
  out << "cells not aligned to the reference orientation: " << num_unaligned
      << " of " << num_oriented_cells << std::endl;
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
  const int num_oriented_cells = details.numOwnedCells() + details.numGhostCells();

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
  const auto topology = mesh_dofs.mesh->getCellTopology(element_block);

  const int workset_size = 4;
  std::map<std::string, WorksetNeeds> needs_map;
  auto & needs = needs_map[element_block];
  needs.cellData = panzer::CellData(workset_size, topology);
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
  }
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
  checkCellOrientations(workset, mesh_dofs.dof_manager, out, success);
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
