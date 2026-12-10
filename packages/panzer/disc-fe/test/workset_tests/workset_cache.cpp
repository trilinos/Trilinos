// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>

#include <vector>

#include "Panzer_BasisDescriptor.hpp"
#include "Panzer_BasisIRLayout.hpp"
#include "Panzer_BasisValues2.hpp"
#include "Panzer_CellData.hpp"
#include "Panzer_IntegrationDescriptor.hpp"
#include "Panzer_IntegrationRule.hpp"
#include "Panzer_LegacyIntegrationRuleDescriptor.hpp"
#include "Panzer_LocalMeshInfo.hpp"
#include "Panzer_PureBasis.hpp"
#include "Panzer_Workset.hpp"
#include "Panzer_WorksetDescriptor.hpp"

#include "Shards_BasicTopologies.hpp"
#include "Shards_CellTopology.hpp"

namespace panzer {

namespace {

LocalMeshPartition buildQuadPartition()
{
  LocalMeshPartition partition;

  partition.num_owned_cells = 2;
  partition.num_ghstd_cells = 0;
  partition.num_virtual_cells = 0;
  partition.subcell_index = -1;
  partition.subcell_dimension = 2;
  partition.element_block_name = "block_0";
  partition.sideset_name = "";
  partition.cell_topology = Teuchos::rcp(new shards::CellTopology(shards::getCellTopologyData<shards::Quadrilateral<4> >()));

  partition.local_cells = PHX::View<panzer::LocalOrdinal*>("local_cells",2);
  auto local_cells_host = Kokkos::create_mirror_view(partition.local_cells);
  local_cells_host(0) = 0;
  local_cells_host(1) = 1;
  Kokkos::deep_copy(partition.local_cells,local_cells_host);

  partition.cell_nodes = PHX::View<double***>("cell_nodes",2,4,2);
  auto cell_nodes_host = Kokkos::create_mirror_view(partition.cell_nodes);

  cell_nodes_host(0,0,0) = 0.0; cell_nodes_host(0,0,1) = 0.0;
  cell_nodes_host(0,1,0) = 1.0; cell_nodes_host(0,1,1) = 0.0;
  cell_nodes_host(0,2,0) = 1.0; cell_nodes_host(0,2,1) = 1.0;
  cell_nodes_host(0,3,0) = 0.0; cell_nodes_host(0,3,1) = 1.0;

  cell_nodes_host(1,0,0) = 1.0; cell_nodes_host(1,0,1) = 0.0;
  cell_nodes_host(1,1,0) = 2.0; cell_nodes_host(1,1,1) = 0.0;
  cell_nodes_host(1,2,0) = 2.0; cell_nodes_host(1,2,1) = 1.0;
  cell_nodes_host(1,3,0) = 1.0; cell_nodes_host(1,3,1) = 1.0;

  Kokkos::deep_copy(partition.cell_nodes,cell_nodes_host);

  partition.has_connectivity = false;

  return partition;
}

LocalMeshPartition buildEmptyPartition(const CellTopologyData * topology_data)
{
  LocalMeshPartition partition;

  const auto topology = Teuchos::rcp(new shards::CellTopology(topology_data));

  partition.num_owned_cells = 0;
  partition.num_ghstd_cells = 0;
  partition.num_virtual_cells = 0;
  partition.subcell_index = -1;
  partition.subcell_dimension = topology->getDimension();
  partition.element_block_name = "block_0";
  partition.sideset_name = "";
  partition.cell_topology = topology;

  partition.local_cells = PHX::View<panzer::LocalOrdinal*>("local_cells",0);
  partition.cell_nodes = PHX::View<double***>("cell_nodes",0,topology->getNodeCount(),topology->getDimension());
  partition.has_connectivity = false;

  return partition;
}

LocalMeshPartition buildEmptyQuadPartition()
{
  return buildEmptyPartition(shards::getCellTopologyData<shards::Quadrilateral<4> >());
}

// Calls every getter that applies to the basis' element space. Reference
// getters need a uniform reference space and weighted getters need a weighted
// measure, so control volume rules and bare placeholders skip them.
void testEmptyBasisGetters(const BasisValues2<double> & bv,
                           const bool test_reference,
                           const bool test_weighted,
                           Teuchos::FancyOStream & out,
                           bool & success)
{
  const auto space = bv.getElementSpace();
  const int dim = bv.getBasisIRLayout()->dimension();
  const auto C = CacheValues::Yes;
  const auto F = ForceRecompute::Yes;

  TEST_NOTHROW(bv.getBasisCoordinatesRef(C,F));
  TEST_NOTHROW(bv.getBasisCoordinates(C,F));

  if(space == PureBasis::HGRAD or space == PureBasis::HVOL or space == PureBasis::CONST) {
    if(test_reference) {
      TEST_NOTHROW(bv.getBasisValuesRef(C,F));
    }
    TEST_NOTHROW(bv.getBasisValues(WeightBasis::No,C,F));
    if(test_weighted) {
      TEST_NOTHROW(bv.getBasisValues(WeightBasis::Yes,C,F));
    }
  }

  if(space == PureBasis::HGRAD) {
    if(test_reference) {
      TEST_NOTHROW(bv.getGradBasisValuesRef(C,F));
    }
    TEST_NOTHROW(bv.getGradBasisValues(WeightBasis::No,C,F));
    if(test_weighted) {
      TEST_NOTHROW(bv.getGradBasisValues(WeightBasis::Yes,C,F));
    }
  }

  if(space == PureBasis::HCURL or space == PureBasis::HDIV) {
    if(test_reference) {
      TEST_NOTHROW(bv.getVectorBasisValuesRef(C,F));
    }
    TEST_NOTHROW(bv.getVectorBasisValues(WeightBasis::No,C,F));
    if(test_weighted) {
      TEST_NOTHROW(bv.getVectorBasisValues(WeightBasis::Yes,C,F));
    }
  }

  if(space == PureBasis::HCURL and dim == 2) {
    if(test_reference) {
      TEST_NOTHROW(bv.getCurl2DVectorBasisRef(C,F));
    }
    TEST_NOTHROW(bv.getCurl2DVectorBasis(WeightBasis::No,C,F));
    if(test_weighted) {
      TEST_NOTHROW(bv.getCurl2DVectorBasis(WeightBasis::Yes,C,F));
    }
  }

  if(space == PureBasis::HCURL and dim == 3) {
    if(test_reference) {
      TEST_NOTHROW(bv.getCurlVectorBasisRef(C,F));
    }
    TEST_NOTHROW(bv.getCurlVectorBasis(WeightBasis::No,C,F));
    if(test_weighted) {
      TEST_NOTHROW(bv.getCurlVectorBasis(WeightBasis::Yes,C,F));
    }
  }

  if(space == PureBasis::HDIV) {
    if(test_reference) {
      TEST_NOTHROW(bv.getDivVectorBasisRef(C,F));
    }
    TEST_NOTHROW(bv.getDivVectorBasis(WeightBasis::No,C,F));
    if(test_weighted) {
      TEST_NOTHROW(bv.getDivVectorBasis(WeightBasis::Yes,C,F));
    }
  }
}

const std::vector<BasisDescriptor> & emptyWorksetBases()
{
  static const std::vector<BasisDescriptor> bases = {BasisDescriptor(1,"HGrad"),
                                                     BasisDescriptor(2,"HGrad"),
                                                     BasisDescriptor(1,"HCurl"),
                                                     BasisDescriptor(1,"HDiv"),
                                                     BasisDescriptor(0,"HVol"),
                                                     BasisDescriptor(0,"Const")};
  return bases;
}

} // end anonymous namespace

TEUCHOS_UNIT_TEST(workset_cache, default_cell_data_is_empty)
{
  const CellData cell_data;

  // Default CellData can appear in empty WorksetNeeds objects. Keep it in a
  // deterministic empty state so accidental CLASSIC_MODE use cannot interpret
  // an uninitialized workset size as a huge number of cells.
  TEST_EQUALITY(cell_data.numCells(), 0);
  TEST_ASSERT(cell_data.getCellTopology() == Teuchos::null);
}

TEUCHOS_UNIT_TEST(workset_cache, workset_descriptor_hash_matches_equality)
{
  const WorksetDescriptor classic_block("block");
  const WorksetDescriptor same_classic_block("block");
  const WorksetDescriptor all_elements_block("block", WorksetSizeType::ALL_ELEMENTS, false, true);
  const WorksetDescriptor partitioned_block("block", WorksetSizeType::ALL_ELEMENTS, true, true);
  const WorksetDescriptor no_orientation_block("block", WorksetSizeType::ALL_ELEMENTS, true, false);

  TEST_ASSERT(classic_block == same_classic_block);
  TEST_EQUALITY(std::hash<WorksetDescriptor>()(classic_block),
                std::hash<WorksetDescriptor>()(same_classic_block));

  // These flags all change how a workset is built, so descriptors that differ
  // only by these fields must not compare equal inside WorksetContainer's
  // unordered-map caches. Equality and hashing must stay in lock step or a
  // hash collision can silently return worksets built for a different request.
  TEST_ASSERT(not (classic_block == all_elements_block));
  TEST_ASSERT(not (all_elements_block == partitioned_block));
  TEST_ASSERT(not (partitioned_block == no_orientation_block));

  const WorksetDescriptor side_descriptor("block", "surface", WorksetSizeType::CLASSIC_MODE, false, true);
  const WorksetDescriptor explicit_side_descriptor("block", "surface", 4, false, true);
  const WorksetDescriptor interface_descriptor("left", "right", "surface", "surface", WorksetSizeType::CLASSIC_MODE, false, true);
  const WorksetDescriptor reversed_interface_descriptor("right", "left", "surface", "surface", WorksetSizeType::CLASSIC_MODE, false, true);

  TEST_ASSERT(not (side_descriptor == explicit_side_descriptor));
  TEST_ASSERT(not (interface_descriptor == reversed_interface_descriptor));
}

TEUCHOS_UNIT_TEST(workset_cache, legacy_integration_rule_descriptor_mapping)
{
  const auto partition = buildQuadPartition();
  const auto cell_topology = partition.cell_topology;
  const panzer::CellData volume_cell_data(2, cell_topology);
  const panzer::CellData side_cell_data(2, 0, cell_topology);
  const int num_faces = cell_topology->getSubcellCount(cell_topology->getDimension()-1);
  const int side_index = 3;

  const panzer::IntegrationRule volume_rule(2, volume_cell_data);
  const panzer::IntegrationRule surface_rule(panzer::IntegrationDescriptor(2, panzer::IntegrationDescriptor::SURFACE),
                                             cell_topology,
                                             volume_cell_data.numCells(),
                                             num_faces);
  const panzer::IntegrationRule cv_volume_rule(volume_cell_data, "volume");
  const panzer::IntegrationRule cv_side_rule(volume_cell_data, "side");
  const panzer::IntegrationRule cv_boundary_rule(side_cell_data, "boundary");

  const auto volume_descriptor = panzer::impl::legacyIntegrationRuleToWorksetDescriptor(volume_rule, false, -1);
  TEST_EQUALITY(volume_descriptor.getType(), panzer::IntegrationDescriptor::VOLUME);
  TEST_EQUALITY(volume_descriptor.getOrder(), 2);
  TEST_EQUALITY(volume_descriptor.getSide(), -1);

  const auto side_volume_descriptor = panzer::impl::legacyIntegrationRuleToWorksetDescriptor(volume_rule, true, side_index);
  TEST_EQUALITY(side_volume_descriptor.getType(), panzer::IntegrationDescriptor::SIDE);
  TEST_EQUALITY(side_volume_descriptor.getOrder(), 2);
  TEST_EQUALITY(side_volume_descriptor.getSide(), side_index);

  const auto side_surface_descriptor = panzer::impl::legacyIntegrationRuleToWorksetDescriptor(surface_rule, true, side_index);
  TEST_EQUALITY(side_surface_descriptor.getType(), panzer::IntegrationDescriptor::SIDE);
  TEST_EQUALITY(side_surface_descriptor.getOrder(), 2);
  TEST_EQUALITY(side_surface_descriptor.getSide(), side_index);

  const auto cv_volume_descriptor = panzer::impl::legacyIntegrationRuleToWorksetDescriptor(cv_volume_rule, false, -1);
  TEST_EQUALITY(cv_volume_descriptor.getType(), panzer::IntegrationDescriptor::CV_VOLUME);
  TEST_EQUALITY(cv_volume_descriptor.getOrder(), 75);
  TEST_EQUALITY(cv_volume_descriptor.getSide(), -1);

  const auto cv_side_descriptor = panzer::impl::legacyIntegrationRuleToWorksetDescriptor(cv_side_rule, false, -1);
  TEST_EQUALITY(cv_side_descriptor.getType(), panzer::IntegrationDescriptor::CV_SIDE);
  TEST_EQUALITY(cv_side_descriptor.getOrder(), 85);
  TEST_EQUALITY(cv_side_descriptor.getSide(), -1);

  const auto side_cv_boundary_descriptor = panzer::impl::legacyIntegrationRuleToWorksetDescriptor(cv_boundary_rule, true, side_index);
  TEST_EQUALITY(side_cv_boundary_descriptor.getType(), panzer::IntegrationDescriptor::CV_BOUNDARY);
  TEST_EQUALITY(side_cv_boundary_descriptor.getOrder(), 95);
  TEST_EQUALITY(side_cv_boundary_descriptor.getSide(), side_index);
}

TEUCHOS_UNIT_TEST(workset_cache, integration_values_by_descriptor)
{
  WorksetDetails workset;
  WorksetOptions options;
  workset.setup(buildQuadPartition(), options);

  const IntegrationDescriptor descriptor(2, IntegrationDescriptor::VOLUME);
  const IntegrationDescriptor other_descriptor(3, IntegrationDescriptor::VOLUME);

  const IntegrationValues2<double> * values = &workset.getIntegrationValues(descriptor);
  TEST_EQUALITY(workset.numIntegrationValues(), 1);

  const IntegrationValues2<double> * values_again = &workset.getIntegrationValues(descriptor);
  TEST_EQUALITY(values, values_again);
  TEST_EQUALITY(workset.numIntegrationValues(), 1);

  const IntegrationValues2<double> * other_values = &workset.getIntegrationValues(other_descriptor);
  TEST_INEQUALITY(values, other_values);
  TEST_EQUALITY(workset.numIntegrationValues(), 2);

  const IntegrationValues2<double> * lazy_values = &workset.getIntegrationValues(descriptor, true);
  TEST_INEQUALITY(values, lazy_values);
  TEST_EQUALITY(workset.numIntegrationValues(), 3);

  const IntegrationValues2<double> * lazy_values_again = &workset.getIntegrationValues(descriptor, true);
  TEST_EQUALITY(lazy_values, lazy_values_again);
  TEST_EQUALITY(workset.numIntegrationValues(), 3);
}

TEUCHOS_UNIT_TEST(workset_cache, basis_values_by_descriptor)
{
  WorksetDetails workset;
  WorksetOptions options;
  workset.setup(buildQuadPartition(), options);

  const IntegrationDescriptor integration_descriptor(2, IntegrationDescriptor::VOLUME);
  const BasisDescriptor basis_descriptor(1, "HGrad");
  const BasisDescriptor other_basis_descriptor(2, "HGrad");

  BasisValues2<double> * values = &workset.getBasisValues(basis_descriptor, integration_descriptor);
  TEST_EQUALITY(workset.numBasisValues(), 1);

  BasisValues2<double> * values_again = &workset.getBasisValues(basis_descriptor, integration_descriptor);
  TEST_EQUALITY(values, values_again);
  TEST_EQUALITY(workset.numBasisValues(), 1);

  BasisValues2<double> * other_values = &workset.getBasisValues(other_basis_descriptor, integration_descriptor);
  TEST_INEQUALITY(values, other_values);
  TEST_EQUALITY(workset.numBasisValues(), 2);

  BasisValues2<double> * lazy_values = &workset.getBasisValues(basis_descriptor, integration_descriptor, true);
  TEST_INEQUALITY(values, lazy_values);
  TEST_EQUALITY(workset.numBasisValues(), 3);

  BasisValues2<double> * lazy_values_again = &workset.getBasisValues(basis_descriptor, integration_descriptor, true);
  TEST_EQUALITY(lazy_values, lazy_values_again);
  TEST_EQUALITY(workset.numBasisValues(), 3);

  const IntegrationDescriptor cv_side_descriptor(0, IntegrationDescriptor::CV_SIDE);
  BasisValues2<double> * cv_side_values = nullptr;
  TEST_NOTHROW(cv_side_values = &workset.getBasisValues(basis_descriptor, cv_side_descriptor, true));
  TEST_ASSERT(cv_side_values != nullptr);
}

TEUCHOS_UNIT_TEST(workset_cache, point_and_basis_point_values_by_descriptor)
{
  WorksetDetails workset;
  WorksetOptions options;
  workset.setup(buildQuadPartition(), options);

  const BasisDescriptor basis_descriptor(1, "HGrad");
  const auto point_descriptor = basis_descriptor.getPointDescriptor();

  PointValues2<double> * point_values = &workset.getPointValues(point_descriptor);
  PointValues2<double> * point_values_again = &workset.getPointValues(point_descriptor);
  TEST_EQUALITY(point_values, point_values_again);

  // The point-value maps are private, so check the returned object identity.
  const BasisValues2<double> * basis_values = &workset.getBasisValues(basis_descriptor, point_descriptor);
  const BasisValues2<double> * basis_values_again = &workset.getBasisValues(basis_descriptor, point_descriptor);
  TEST_EQUALITY(basis_values, basis_values_again);

  const BasisValues2<double> * lazy_basis_values = &workset.getBasisValues(basis_descriptor, point_descriptor, true);
  const BasisValues2<double> * lazy_basis_values_again = &workset.getBasisValues(basis_descriptor, point_descriptor, true);
  TEST_EQUALITY(lazy_basis_values, lazy_basis_values_again);
  TEST_INEQUALITY(basis_values, lazy_basis_values);
}

TEUCHOS_UNIT_TEST(workset_cache, lazy_basis_coordinates_empty_workset)
{
  WorksetDetails workset;
  WorksetOptions options;
  workset.setup(buildEmptyQuadPartition(), options);

  const BasisDescriptor basis_descriptor(1, "HGrad");
  BasisValues2<double>::ConstArray_CellBasisDim basis_coordinates;

  TEST_NOTHROW(basis_coordinates = workset.getBasisValues(basis_descriptor, true)
                                      .getBasisCoordinates(CacheValues::Yes, ForceRecompute::Yes));

  TEST_EQUALITY(basis_coordinates.extent_int(0), 0);
  TEST_EQUALITY(basis_coordinates.extent_int(1), 4);
  TEST_EQUALITY(basis_coordinates.extent_int(2), 2);
}

TEUCHOS_UNIT_TEST(workset_cache, surface_integration_empty_workset)
{
  LocalMeshPartition partition = buildEmptyQuadPartition();
  partition.has_connectivity = true;
  partition.face_to_cells = PHX::View<panzer::LocalOrdinal*[2]>("face_to_cells",0);
  partition.face_to_lidx = PHX::View<panzer::LocalOrdinal*[2]>("face_to_lidx",0);
  partition.cell_to_faces = PHX::View<panzer::LocalOrdinal**>("cell_to_faces",0,4);

  WorksetDetails workset;
  WorksetOptions options;
  workset.setup(partition, options);

  const IntegrationDescriptor surface(2, IntegrationDescriptor::SURFACE);

  // Eager construction evaluates every surface value
  TEST_NOTHROW(workset.getIntegrationValues(surface, false));

  const auto & lazy_values = workset.getIntegrationValues(surface, true);
  TEST_NOTHROW(lazy_values.getCubaturePointsRef());
  TEST_NOTHROW(lazy_values.getCubaturePoints());
  TEST_NOTHROW(lazy_values.getJacobian());
  TEST_NOTHROW(lazy_values.getJacobianDeterminant());
  TEST_NOTHROW(lazy_values.getJacobianInverse());
  TEST_NOTHROW(lazy_values.getWeightedMeasure());
  TEST_NOTHROW(lazy_values.getSurfaceNormals());
  TEST_NOTHROW(lazy_values.getSurfaceRotationMatrices());
}

// Lazy construction through WorksetDetails on a rank that owns no cells
TEUCHOS_UNIT_TEST(workset_cache, lazy_basis_getters_empty_workset)
{
  const std::vector<const CellTopologyData *> topologies = {shards::getCellTopologyData<shards::Quadrilateral<4> >(),
                                                            shards::getCellTopologyData<shards::Hexahedron<8> >()};
  const std::vector<IntegrationDescriptor> integrations = {IntegrationDescriptor(2, IntegrationDescriptor::VOLUME),
                                                           IntegrationDescriptor(1, IntegrationDescriptor::CV_VOLUME)};

  for(const auto topology_data : topologies) {
    WorksetDetails workset;
    WorksetOptions options;
    workset.setup(buildEmptyPartition(topology_data), options);

    for(const auto & id : integrations) {
      const bool is_cv = id.getType() == IntegrationDescriptor::CV_VOLUME;
      for(const auto & bd : emptyWorksetBases()) {
        out << topology_data->name << " " << (is_cv ? "cv volume" : "volume") << " "
            << bd.getType() << ":" << bd.getOrder() << std::endl;
        const BasisValues2<double> * bv = nullptr;
        TEST_NOTHROW(bv = &workset.getBasisValues(bd, id, true));
        if(bv != nullptr)
          testEmptyBasisGetters(*bv, not is_cv, not is_cv, out, success);
      }
    }
  }
}

// Placeholder values that buildWorksets() registers for an element block
// with no local cells: arrays are allocated but never evaluated.
TEUCHOS_UNIT_TEST(workset_cache, placeholder_basis_getters_empty_workset)
{
  const std::vector<const CellTopologyData *> topologies = {shards::getCellTopologyData<shards::Quadrilateral<4> >(),
                                                            shards::getCellTopologyData<shards::Hexahedron<8> >()};

  for(const auto topology_data : topologies) {
    const auto topology = Teuchos::rcp(new shards::CellTopology(topology_data));
    const panzer::CellData cell_data(10, topology);
    const auto int_rule = Teuchos::rcp(new IntegrationRule(2, cell_data));

    for(const auto & bd : emptyWorksetBases()) {
      out << topology_data->name << " " << bd.getType() << ":" << bd.getOrder() << std::endl;
      const auto layout = Teuchos::rcp(new BasisIRLayout(bd.getType(), bd.getOrder(), *int_rule));
      BasisValues2<double> bv("",true,true);
      bv.setupArrays(layout);
      testEmptyBasisGetters(bv, false, true, out, success);
    }
  }
}

} // end namespace panzer
