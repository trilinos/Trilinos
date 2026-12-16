// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <functional>
#include <memory>
#include <random>
#include <string>

#include <gtest/gtest.h>

#include <Akri_AnalyticSurf.hpp>
#include <Akri_AnalyticSurfaceInterfaceGeometry.hpp>
#include <Akri_BoundingBox.hpp>
#include <Akri_BoundingBoxMesh.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CDMesh.hpp>
#include <Akri_CDMesh_Utils.hpp>
#include <Akri_ClosestPointRedistance.hpp>
#include <Akri_CreateInterfaceGeometry.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_FacetsFromSides.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_Interface_Name_Generator.hpp>
#include <Akri_LS_Field.hpp>
#include <Akri_LevelSetPolicy.hpp>
#include <Akri_LevelSet_Phase_Utils.hpp>
#include <Akri_LogRedirecter.hpp>
#include <Akri_MeshClone.hpp>
#include <Akri_MeshDiagnostics.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_ChildNodeCreator.hpp>
#include <Akri_ElementMeasures.hpp>
#include <Akri_MeshChecks.hpp>
#include <Akri_MeshModification.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshQuality.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_OutputUtils.hpp>
#include <Akri_Phase_Support.hpp>
#include <Akri_QualityMetric.hpp>
#include <Akri_RebalanceUtils.hpp>
#include <Akri_RefinementManager.hpp>
#include <Akri_RefinementSupport.hpp>
#include <Akri_ScopedTestFile.hpp>
#include <Akri_SecondOrderMeshSpecs.hpp>
#include <Akri_Snap.hpp>
#include <Akri_UnitTestUtils.hpp>
#include <Akri_Unit_BoundingBoxMesh.hpp>
#include <Akri_Unit_DecompositionFixture.hpp>
#include <Akri_Unit_Single_Element_Fixtures.hpp>
#include <stk_io/IossBridge.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_mesh/base/FieldBLAS.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/SkinBoundary.hpp>

namespace krino
{

class LevelSet;

namespace
{

template <class DECOMP_FIXTURE>
void build_one_tet4_mesh(DECOMP_FIXTURE & fixture,
    stk::mesh::Part & elem_part,
    const int parallel_rank,
    const int parallel_size)
{
  stk::mesh::BulkData & mesh = fixture.fixture.bulk_data();
  stk::mesh::MetaData & meta = fixture.fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  ASSERT_TRUE(parallel_size == 1 || parallel_size == 2);
  STK_ThrowRequire(elem_part.topology() == stk::topology::TETRAHEDRON_4);
  ASSERT_EQ(stk::topology::ELEMENT_RANK, elem_part.primary_entity_rank());

  mesh.modification_begin();
  {
    stk::mesh::PartVector elem_parts(2);
    elem_parts[1] = &aux_meta.active_part();

    std::vector<stk::mesh::EntityId> elem_nodes = {1, 2, 3, 4};

    stk::mesh::Entity element;
    if (parallel_rank == 0)
    {
      elem_parts[0] = &elem_part;
      element = fixture.create_element(elem_parts, 1, elem_nodes);
    }
  }
  mesh.modification_end();

  if (parallel_rank == 0)
  {
    EXPECT_EQ(1u,
        stk::mesh::count_selected_entities(
            meta.universal_part(), mesh.buckets(stk::topology::ELEMENT_RANK)));

    const auto node1 = mesh.get_entity(stk::topology::NODE_RANK, 1);
    const auto node2 = mesh.get_entity(stk::topology::NODE_RANK, 2);
    const auto node3 = mesh.get_entity(stk::topology::NODE_RANK, 3);
    const auto node4 = mesh.get_entity(stk::topology::NODE_RANK, 4);

    ASSERT_TRUE(mesh.is_valid(node1));
    ASSERT_TRUE(mesh.is_valid(node2));
    ASSERT_TRUE(mesh.is_valid(node3));
    ASSERT_TRUE(mesh.is_valid(node4));

    auto coordsData = fixture.coord_field.template data<double, stk::mesh::ReadWrite>();
    auto node1_coords = coordsData.entity_values(node1);
    auto node2_coords = coordsData.entity_values(node2);
    auto node3_coords = coordsData.entity_values(node3);
    auto node4_coords = coordsData.entity_values(node4);

    node1_coords(0_comp) = 1.;
    node1_coords(1_comp) = 1.;
    node1_coords(2_comp) = 1.;

    node2_coords(0_comp) = -1.;
    node2_coords(1_comp) = 1.;
    node2_coords(2_comp) = -1.;

    node3_coords(0_comp) = 1.;
    node3_coords(1_comp) = -1.;
    node3_coords(2_comp) = -1.;

    node4_coords(0_comp) = -1.;
    node4_coords(1_comp) = -1.;
    node4_coords(2_comp) = 1.;
  }
}

template <class DECOMP_FIXTURE>
void build_two_tet4_mesh_np2(DECOMP_FIXTURE & fixture,
    stk::mesh::Part & elem1_part,
    stk::mesh::Part & elem2_part,
    stk::mesh::Part & surface_part,
    const int parallel_rank,
    const int parallel_size,
    const bool add_side = true,
    const bool build_all_on_P0 = false)
{
  stk::mesh::BulkData & mesh = fixture.fixture.bulk_data();
  stk::mesh::MetaData & meta = fixture.fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  ASSERT_TRUE(parallel_size == 1 || parallel_size == 2);
  STK_ThrowRequire(elem1_part.topology() == stk::topology::TETRAHEDRON_4);
  ASSERT_EQ(meta.side_rank(), surface_part.primary_entity_rank());
  ASSERT_EQ(stk::topology::ELEMENT_RANK, elem1_part.primary_entity_rank());
  ASSERT_EQ(stk::topology::ELEMENT_RANK, elem2_part.primary_entity_rank());

  stk::mesh::Entity sideEntity;
  mesh.modification_begin();
  {
    stk::mesh::PartVector elem_parts(2);
    elem_parts[1] = &aux_meta.active_part();

    std::vector<stk::mesh::EntityId> elem1_nodes = {1, 3, 2, 4};
    std::vector<stk::mesh::EntityId> elem2_nodes = {1, 2, 3, 5};

    stk::mesh::Entity element;
    if (parallel_rank == 0)
    {
      elem_parts[0] = &elem1_part;
      element = fixture.create_element(elem_parts, 1, elem1_nodes);
    }
    if ((parallel_rank == 1 && !build_all_on_P0) || (parallel_rank == 0 && build_all_on_P0) ||
        parallel_size == 1)
    {
      elem_parts[0] = &elem2_part;
      element = fixture.create_element(elem_parts, 2, elem2_nodes);
    }

    if (parallel_size > 1 && !build_all_on_P0)
    {
      const int opp_rank = parallel_rank == 0 ? 1 : 0;
      for (auto i = 1; i <= 3; ++i)
      {
        const auto node = mesh.get_entity(stk::topology::NODE_RANK, i);
        mesh.add_node_sharing(node, opp_rank);
      }
    }

    if (add_side && (parallel_rank == 0 || !build_all_on_P0))
    {
      sideEntity = mesh.declare_solo_side(7, {&surface_part});
      for (auto i = 1; i <= 3; ++i)
      {
        auto side_node = mesh.get_entity(stk::topology::NODE_RANK, i);
        mesh.declare_relation(sideEntity, side_node, i - 1);
      }
      attach_entity_to_elements(mesh, sideEntity);
    }
  }
  mesh.modification_end();

  if (parallel_rank == 0 || !build_all_on_P0)
  {
    EXPECT_EQ(2u,
        stk::mesh::count_selected_entities(
            meta.universal_part(), mesh.buckets(stk::topology::ELEMENT_RANK)));
    if (add_side)
    {
      EXPECT_EQ(1u,
          stk::mesh::count_selected_entities(
              meta.universal_part(), mesh.buckets(meta.side_rank())));
      EXPECT_EQ(
          1u, stk::mesh::count_selected_entities(surface_part, mesh.buckets(meta.side_rank())));

      EXPECT_EQ(2u, mesh.num_connectivity(sideEntity, stk::topology::ELEMENT_RANK));
    }

    const auto node1 = mesh.get_entity(stk::topology::NODE_RANK, 1);
    const auto node2 = mesh.get_entity(stk::topology::NODE_RANK, 2);
    const auto node3 = mesh.get_entity(stk::topology::NODE_RANK, 3);
    const auto node4 = mesh.get_entity(stk::topology::NODE_RANK, 4);
    const auto node5 = mesh.get_entity(stk::topology::NODE_RANK, 5);

    ASSERT_TRUE(mesh.is_valid(node1));
    ASSERT_TRUE(mesh.is_valid(node2));
    ASSERT_TRUE(mesh.is_valid(node3));
    ASSERT_TRUE(mesh.is_valid(node4));
    ASSERT_TRUE(mesh.is_valid(node5));

    auto coordsData = fixture.coord_field.template data<double, stk::mesh::ReadWrite>();
    auto node1_coords = coordsData.entity_values(node1);
    auto node2_coords = coordsData.entity_values(node2);
    auto node3_coords = coordsData.entity_values(node3);
    auto node4_coords = coordsData.entity_values(node4);
    auto node5_coords = coordsData.entity_values(node5);

    node1_coords(0_comp) = 0.;
    node1_coords(1_comp) = 0.;
    node1_coords(2_comp) = 0.;

    node2_coords(0_comp) = 0.;
    node2_coords(1_comp) = 0.;
    node2_coords(2_comp) = 1.;

    node3_coords(0_comp) = 0.;
    node3_coords(1_comp) = 1.;
    node3_coords(2_comp) = 0.;

    node4_coords(0_comp) = -1.;
    node4_coords(1_comp) = 0.;
    node4_coords(2_comp) = 0.;

    node5_coords(0_comp) = 1.;
    node5_coords(1_comp) = 0.;
    node5_coords(2_comp) = 0.;
  }
}
} // namespace

template <class MESH_FIXTURE, class LS_FIELD_POLICY, unsigned NUM_LS>
class CompleteDecompositionFixture : public ::testing::Test
{
public:
  CompleteDecompositionFixture() : fixture(), cdfemSupport(CDFEM_Support::get(fixture.meta_data()))
  {
    AuxMetaData & aux_meta = AuxMetaData::get(fixture.meta_data());
    auto & vec_type =
        fixture.meta_data().spatial_dimension() == 2 ? FieldType::VECTOR_2D : FieldType::VECTOR_3D;
    coord_field = aux_meta.register_field("coordinates",
        vec_type,
        stk::topology::NODE_RANK,
        1u,
        1u,
        fixture.meta_data().universal_part());
    cdfemSupport.set_coords_field(coord_field);
    cdfemSupport.register_parent_node_ids_field();

    cdfemSupport.set_prolongation_model(INTERPOLATION);
  }

  void
  register_ls_on_blocks(const stk::mesh::PartVector & blocks, const bool doRegisterField = true)
  {
    myLSFields = LS_FIELD_POLICY::setup_levelsets_on_blocks(fixture.meta_data(), NUM_LS, blocks, block_surface_info, doRegisterField);
  }

  std::vector<LS_Field> & levelset_fields()
  {
    return myLSFields;
  }

  FieldRef get_ls_field(const unsigned lsIndex=0)
  {
    STK_ThrowRequire(lsIndex < myLSFields.size());
    return myLSFields[lsIndex].isovar;
  }

  stk::mesh::Part & declare_input_block(const std::string & name, const stk::topology topo)
  {
    auto & block_part = fixture.meta_data().declare_part_with_topology(name, topo);
    stk::io::put_io_part_attribute(block_part);
    return block_part;
  }

  stk::mesh::Part & declare_input_surface(const std::string & name,
      const stk::topology topo,
      const std::set<stk::mesh::PartOrdinal> & touching_blocks)
  {
    auto & surface_part = fixture.meta_data().declare_part_with_topology(name, topo);
    stk::io::put_io_part_attribute(surface_part);

    block_surface_info.add_surface(surface_part.mesh_meta_data_ordinal(), touching_blocks);
    return surface_part;
  }

  stk::mesh::PartVector declare_input_surfaces_touching_block(
      const unsigned numSurfaces, const stk::mesh::Part & touchingBlock)
  {
    const stk::topology topo = touchingBlock.topology().side_topology();
    stk::mesh::PartVector surfaces;
    for (unsigned i = 0; i < numSurfaces; ++i)
    {
      const std::string name = "InputSurface" + std::to_string(i + 1);
      auto & surfacePart = fixture.meta_data().declare_part_with_topology(name, topo);
      stk::io::put_io_part_attribute(surfacePart);

      block_surface_info.add_surface(
          surfacePart.mesh_meta_data_ordinal(), {touchingBlock.mesh_meta_data_ordinal()});
      surfaces.push_back(&surfacePart);
    }

    return surfaces;
  }

  void decompose_mesh()
  {
    std::unique_ptr<InterfaceGeometry> interfaceGeometry = create_levelset_geometry(fixture.meta_data().spatial_dimension(), krino_mesh->get_active_part(), cdfemSupport, Phase_Support::get(fixture.meta_data()), levelset_fields());
    krino_mesh->decompose_mesh(*interfaceGeometry, -1);
  }

  void debug_output() { krino_mesh->debug_output(); }

  void commit()
  {
    krino_mesh = std::make_unique<CDMesh>(fixture.bulk_data());
  }

  stk::mesh::Entity create_element(stk::mesh::PartVector & elem_parts,
      stk::mesh::EntityId elem_id,
      std::vector<stk::mesh::EntityId> elem_nodes)
  {
    auto elem = stk::mesh::declare_element(fixture.bulk_data(), elem_parts, elem_id, elem_nodes);
    {
      const stk::mesh::Entity * const nodes = fixture.bulk_data().begin_nodes(elem);
      for (unsigned i = 0; i < elem_nodes.size(); ++i)
      {
        EXPECT_EQ(elem_nodes[i], fixture.bulk_data().identifier(nodes[i]));
        if (!fixture.bulk_data().bucket(nodes[i]).member(cdfemSupport.get_active_part()))
          fixture.bulk_data().change_entity_parts(
              nodes[i], stk::mesh::ConstPartVector{&cdfemSupport.get_active_part()}, {});
      }
    }
    return elem;
  }

  void run_rebalance_with(const std::string & decomp_method)
  {
    /* This is a 2 processor test to confirm that we can rebalance a mesh with CDFEM cut elements,
     * and then successfully cut the mesh again. We create an initial mesh with 2 tets both owned
     * by P0, do a decomposition, rebalance so that 1 parent element should end up on each of P0 and
     * P1, and then do a second decomposition.
     */

    stk::ParallelMachine pm = MPI_COMM_WORLD;
    const int parallel_size = stk::parallel_machine_size(pm);
    const int parallel_rank = stk::parallel_machine_rank(pm);

    stk::mesh::BulkData & mesh = fixture.bulk_data();
    stk::mesh::MetaData & meta = fixture.meta_data();
    AuxMetaData & aux_meta = AuxMetaData::get(meta);
    RefinementManager * refinement = nullptr;

    if (parallel_size != 2) return;

    cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(0.1));
    cdfemSupport.set_simplex_generation_method(CUT_QUADS_BY_GLOBAL_IDENTIFIER);

    const stk::topology tet4 = stk::topology::TETRAHEDRON_4;
    auto & block1_part = declare_input_block("block_1", tet4);
    auto & block2_part = declare_input_block("block_2", tet4);
    auto & surface_part = declare_input_surface("surface_1",
        tet4.side_topology(),
        {block1_part.mesh_meta_data_ordinal(), block2_part.mesh_meta_data_ordinal()});

    register_ls_on_blocks({&block1_part, &block2_part});

    FieldRef elem_weight_field = aux_meta.register_field("element_weight",
        FieldType::REAL,
        stk::topology::ELEMENT_RANK,
        1u,
        1,
        fixture.meta_data().universal_part());

    commit();

    const bool build_all_on_P0 = true;
    build_two_tet4_mesh_np2(*this,
        block1_part,
        block2_part,
        surface_part,
        parallel_rank,
        parallel_size,
        true,
        build_all_on_P0);

    stk::mesh::create_exposed_block_boundary_sides(
        mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part()});

    if (parallel_rank == 0)
    {
      auto & node_buckets = mesh.buckets(stk::topology::NODE_RANK);
      auto coordsData = coord_field.data<double>();
      auto lsData = get_ls_field().template data<double, stk::mesh::ReadWrite>();
      for (auto && b_ptr : node_buckets)
      {
        for (auto && node : *b_ptr)
        {
          const auto coords = coordsData.entity_values(node);
          if (has_field_data(get_ls_field(), node)) lsData.entity_values(node)() = coords(1_comp) - 0.5;
        }
      }
    }
    stk::mesh::communicate_field_data(mesh, {&get_ls_field().field(), &coord_field.field()});

    ASSERT_NO_THROW(decompose_mesh());

    if (parallel_rank == 1)
    {
      EXPECT_EQ(0u, stk::mesh::get_num_entities(mesh));
    }

    const stk::mesh::Selector parent_selector = krino_mesh->get_parent_part();
    if (parallel_rank == 0)
    {
      auto & elem_buckets = mesh.buckets(stk::topology::ELEMENT_RANK);
      auto weightData = elem_weight_field.data<double, stk::mesh::ReadWrite>();
      for (auto && b_ptr : elem_buckets)
      {
        const bool is_parent = parent_selector(*b_ptr);
        for (auto && elem : *b_ptr)
        {
          weightData.entity_values(elem)() = is_parent ? 1. : 0.;
        }
      }
    }

    rebalance_utils::rebalance_mesh(mesh,
        refinement,
        krino_mesh.get(),
        elem_weight_field.name(),
        coord_field.name(),
        {fixture.meta_data().universal_part()},
        10,
        decomp_method);

    // Both procs should now own 1 parent element and 4 children
    EXPECT_EQ(1u,
        stk::mesh::count_selected_entities(
            fixture.meta_data().locally_owned_part() & parent_selector,
            mesh.buckets(stk::topology::ELEMENT_RANK)));
    EXPECT_EQ(4u,
        stk::mesh::count_selected_entities(
            fixture.meta_data().locally_owned_part() & krino_mesh->get_child_part(),
            mesh.buckets(stk::topology::ELEMENT_RANK)));

    krino_mesh = std::make_unique<CDMesh>(mesh);

    auto & node_buckets = mesh.buckets(stk::topology::NODE_RANK);
    auto coordsData = coord_field.data<double>();
    auto lsData = get_ls_field().template data<double, stk::mesh::ReadWrite>();
    for (auto && b_ptr : node_buckets)
    {
      for (auto && node : *b_ptr)
      {
        const auto coords = coordsData.entity_values(node);
        if (has_field_data(get_ls_field(), node)) lsData.entity_values(node)() = coords(2_comp) - 0.5;
      }
    }

    try
    {
      decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(krino_mesh->check_element_side_parts());
  }

  MESH_FIXTURE fixture;
  FieldRef coord_field;
  CDFEM_Support & cdfemSupport;
  std::unique_ptr<CDMesh> krino_mesh;
  Block_Surface_Connectivity block_surface_info;
  std::vector<LS_Field> myLSFields;
  LogRedirecter log;
};

typedef DecompositionFixture<RegularTri, LSPerInterfacePolicy, 1> RegularTriSingleLSDecompositionFixture;
TEST_F(RegularTriSingleLSDecompositionFixture, decompose)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  if (parallel_size > 1) return;

  StkMeshTriFixture::build_mesh(meshSpec.nodeLocs, meshSpec.allElementConn, {1});

  setup_ls_fields();

  set_level_set({0,1,2} ,{-1., 1., -1.});

  attempt_decompose_mesh();

  std::vector<stk::mesh::Entity> entities;

  // Should have added 2 nodes at the cutting locations
  mMesh.get_entities(stk::topology::NODE_RANK, mMesh.mesh_meta_data().universal_part(), entities);
  EXPECT_EQ(5u, entities.size());
  mMesh.get_entities(stk::topology::NODE_RANK, get_aux_meta().active_part(), entities);
  EXPECT_EQ(5u, entities.size());

  // Should be 1 interface edge
  mMesh.get_entities(stk::topology::EDGE_RANK,
      get_aux_meta().active_part() & get_aux_meta().get_part("surface_block_1_P-_P+") & get_aux_meta().get_part("surface_block_1_P+_P-"),
      entities);
  EXPECT_EQ(1u, entities.size());

  // Should be 3 conformal elements plus the parent element
  mMesh.get_entities(stk::topology::ELEMENT_RANK, mMesh.mesh_meta_data().universal_part(), entities);
  EXPECT_EQ(4u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().active_part(), entities);
  EXPECT_EQ(3u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, !get_aux_meta().active_part(), entities);
  EXPECT_EQ(1u, entities.size());

  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P-"), entities);
  EXPECT_EQ(2u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P+"), entities);
  EXPECT_EQ(1u, entities.size());
}

// A linear tri, 0-2-1, beside two that split its edge 0-1 at node 3, a child of 0 and 1 (as of
// refinement or an earlier decomposition):
//        4
//       /|\      tris 0-3-4 and 3-1-4
//      / | \     above the edge 0-1,
//     0--3--1
//      \   /     tri 0-2-1 below it
//       \ /
//        2
struct TriEdgeWithChildNode
{
  TriEdgeWithChildNode() = default;
  static constexpr stk::topology::topology_t TOPOLOGY = stk::topology::TRIANGLE_3_2D;
  std::vector<stk::math::Vector2d> nodeLocs{{
      {0.0, 0.0},
      {1.0, 0.0},
      {0.5, -0.5},
      {0.5, 0.0},
      {0.5, 0.5},
  }};
  std::vector<std::array<unsigned, 3>> allElementConn{{{0, 2, 1}}, {{0, 3, 4}}, {{3, 1, 4}}};
};

typedef DecompositionFixture<TriEdgeWithChildNode, LSPerInterfacePolicy, 1>
    TriEdgeWithChildNodeSingleLSFixture;

// Intersecting quadratic elements as linear ones, as snapping does, leaves out only their mid-side
// nodes: the edge 0-1 of the linear tri keeps its child node 3, so that the level set, -1 at 0 and
// +1 at 3 and 1, crosses it a quarter of the way from 0 (not halfway, as on a linear edge without
// the child), as when not intersecting them as linear.
TEST_F(TriEdgeWithChildNodeSingleLSFixture,
    intersectingQuadraticElementsAsLinear_linearEdgeKeepsItsChildNode)
{
  if (stk::parallel_machine_size(mComm) > 1) return;

  StkMeshTriFixture::build_mesh(meshSpec.nodeLocs, meshSpec.allElementConn, {1, 1, 1});
  setup_ls_fields();
  set_level_set({0, 1, 2, 3, 4}, {-1., 1., 1., 1., 1.});
  mMesh.modification_begin();
  mMesh.change_entity_parts(
      get_node(3), stk::mesh::PartVector{&cdfem_support().get_child_node_part()});
  mMesh.modification_end();
  store_child_node_parent_ids_and_weights(mMesh,
      cdfem_support().get_parent_node_ids_field(),
      cdfem_support().get_parent_node_weights_field(),
      get_node(3),
      {get_node(0), get_node(1)},
      {0.5, 0.5});

  std::unique_ptr<InterfaceGeometry> geometry =
      create_levelset_geometry(mMesh.mesh_meta_data().spatial_dimension(),
          get_aux_meta().active_part(),
          cdfem_support(),
          Phase_Support::get(mMesh.mesh_meta_data()),
          levelset_fields());
  for (const bool intersectQuadraticElementsAsLinear : {false, true})
  {
    geometry->set_intersect_quadratic_elements_as_linear(intersectQuadraticElementsAsLinear);
    unsigned numPointsOnEdge = 0;
    for (auto && point : geometry->get_edge_intersection_points(mMesh, NodeToCapturedDomainsMap{}))
    {
      const auto & nodes = point.get_nodes();
      for (unsigned i = 0; i < 2; ++i)
      {
        if (nodes[i] == get_node(0) && nodes[1 - i] == get_node(1))
        {
          ++numPointsOnEdge;
          EXPECT_NEAR(0.75, point.get_weights()[i], 1.e-12)
              << "intersecting quadratic elements as linear " << intersectQuadraticElementsAsLinear;
        }
      }
    }
    EXPECT_EQ(1u, numPointsOnEdge)
        << "intersecting quadratic elements as linear " << intersectQuadraticElementsAsLinear;
  }
}

class DecompositionFixtureWithoutRegisteringFields : public RegularTriSingleLSDecompositionFixture
{
public:
  DecompositionFixtureWithoutRegisteringFields()
  {
    StkMeshTriFixture::build_mesh(meshSpec.nodeLocs, meshSpec.allElementConn, {1});
    setup_ls_fields_without_registering_fields();
  }
};

TEST_F(DecompositionFixtureWithoutRegisteringFields, IsovariableNotDefinedOnAnyBlock)
{
  EXPECT_ANY_THROW(check_isovariable_field_existence_on_decomposed_blocks(
      mMesh.mesh_meta_data(), levelset_fields(), true));
}

TEST_F(DecompositionFixtureWithoutRegisteringFields, IsovariableNotDefinedOnBlock1)
{
  auto & A_part = get_aux_meta().get_part("block_1_P+");
  auto & B_part = get_aux_meta().get_part("block_1_P-");

  // Catch the case where the field exists on both conformal parts, but not
  // the initial un-decomposed part so we can't do the initial decomposition.
  get_aux_meta().register_field("LS", FieldType::REAL, stk::topology::NODE_RANK, 1u, 1u, A_part);
  get_aux_meta().register_field("LS", FieldType::REAL, stk::topology::NODE_RANK, 1u, 1u, B_part);

  EXPECT_ANY_THROW(check_isovariable_field_existence_on_decomposed_blocks(
      mMesh.mesh_meta_data(), levelset_fields(), true));
}

TEST_F(DecompositionFixtureWithoutRegisteringFields, IsovariableOnlyOnBlock1SteadyState)
{
  auto & blockPart = get_aux_meta().get_part("block_1");

  // Catch the case where the field on the initial un-decomposed part but not on the conformal parts
  get_aux_meta().register_field("LS", FieldType::REAL, stk::topology::NODE_RANK, 1u, 1u, blockPart);

  EXPECT_ANY_THROW(check_isovariable_field_existence_on_decomposed_blocks(
      mMesh.mesh_meta_data(), levelset_fields(), true));
}

class DecompositionFixtureForDeathWithoutRegisteringFields : public RegularTriSingleLSDecompositionFixture
{
public:
  DecompositionFixtureForDeathWithoutRegisteringFields()
  {
    StkMeshTriFixture::build_mesh(meshSpec.nodeLocs, meshSpec.allElementConn, {1});
    setup_ls_fields_for_death_without_registering_fields();
  }
};

TEST_F(DecompositionFixtureForDeathWithoutRegisteringFields, DeathIsovariableNotDefinedOnDecomposedBlock)
{
  EXPECT_ANY_THROW(check_isovariable_field_existence_on_decomposed_blocks(
      mMesh.mesh_meta_data(), levelset_fields(), true));
}

TEST_F(DecompositionFixtureForDeathWithoutRegisteringFields, DeathIsovariableNotDefinedOnDeadBlock)
{
  auto & block_part = get_aux_meta().get_part("block_1");
  auto & alive_part = get_aux_meta().get_part("block_1_P-");

  get_aux_meta().register_field("LS", FieldType::REAL, stk::topology::NODE_RANK, 1u, 1u, block_part);
  get_aux_meta().register_field("LS", FieldType::REAL, stk::topology::NODE_RANK, 1u, 1u, alive_part);

  EXPECT_NO_THROW(check_isovariable_field_existence_on_decomposed_blocks(
      mMesh.mesh_meta_data(), levelset_fields(), true));
}

class TwoRightTrisOn1Or2ProcsSingleLSDecompositionFixture : public DecompositionFixture<TwoRightTrisSharingDiagonal, LSPerInterfacePolicy, 1>
{
public:
TwoRightTrisOn1Or2ProcsSingleLSDecompositionFixture()
{
  this->build_mesh_from_spec(meshSpec);
}

void check_snapped_mesh_with_one_element_in_each_phase()
{
  const unsigned parallelSize = stk::parallel_machine_size(mComm);
  const unsigned parallelRank = stk::parallel_machine_rank(mComm);

  std::vector<stk::mesh::Entity> entities;

  // Should be no new nodes because of snapped interface, 3 nodes owned by P0, 1 by P1
  mMesh.get_entities(stk::topology::NODE_RANK, mMesh.mesh_meta_data().universal_part(), entities);
  EXPECT_EQ(4u, entities.size());
  mMesh.get_entities(stk::topology::NODE_RANK, get_aux_meta().active_part(), entities);
  EXPECT_EQ(4u, entities.size());
  mMesh.get_entities(
      stk::topology::NODE_RANK, get_aux_meta().active_part() & mMesh.mesh_meta_data().locally_owned_part(), entities);

  const std::array<std::array<unsigned,2>,2> goldNumOwnedNodesPerProc = {{ {{4,0}}, {{3,1}} }};
  const unsigned goldNumOwnedNodes = goldNumOwnedNodesPerProc[parallelSize-1][parallelRank];
  EXPECT_EQ(goldNumOwnedNodes, entities.size());

  // Should be 1 interface edge
  mMesh.get_entities(stk::topology::EDGE_RANK,
      get_aux_meta().active_part() & get_aux_meta().get_part("surface_block_1_P+_P-") &
          get_aux_meta().get_part("surface_block_1_P-_P+"),
      entities);
  EXPECT_EQ(1u, entities.size());

  // Should be 2 coincident subelements, no parents
  mMesh.get_entities(stk::topology::ELEMENT_RANK, mMesh.mesh_meta_data().universal_part(), entities);
  EXPECT_EQ(2u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().active_part(), entities);
  EXPECT_EQ(2u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, !get_aux_meta().active_part(), entities);
  EXPECT_EQ(0u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P+"), entities);
  EXPECT_EQ(1u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P-"), entities);
  EXPECT_EQ(1u, entities.size());
}
};

TEST_F(TwoRightTrisOn1Or2ProcsSingleLSDecompositionFixture, decompose)
{
  if(stk::parallel_machine_size(mComm) > 2) return;
  setup_ls_fields();

  {
    set_level_set({0,1,2,3} ,{-1., 0., 1., 0.});

    attempt_decompose_mesh();

    check_snapped_mesh_with_one_element_in_each_phase();

    cdmesh = std::make_unique<CDMesh>(mMesh);
  }

  {
    // Swap the signs

    set_level_set({0,1,2,3} ,{1., 0., -1., 0.});

    attempt_decompose_mesh();

    check_snapped_mesh_with_one_element_in_each_phase();
  }
}

TEST_F(TwoRightTrisOn1Or2ProcsSingleLSDecompositionFixture, death_decompose)
{
  if(stk::parallel_machine_size(mComm) > 2) return;
  setup_ls_fields_for_death();

  set_level_set({0,1,2,3} ,{-1., 0., 1., 0.});

  attempt_decompose_mesh();

  check_snapped_mesh_with_one_element_in_each_phase();
}

TEST_F(TwoRightTrisOn1Or2ProcsSingleLSDecompositionFixture, death_swapped_signs_decompose)
{
  if(stk::parallel_machine_size(mComm) > 2) return;
  setup_ls_fields_for_death();

  set_level_set({0,1,2,3} ,{1., 0., -1., 0.});

  attempt_decompose_mesh();

  check_snapped_mesh_with_one_element_in_each_phase();
}

TEST_F(TwoRightTrisOn1Or2ProcsSingleLSDecompositionFixture, periodic_decompose)
{
  if(stk::parallel_machine_size(mComm) > 2) return;
  setup_ls_fields();

  cdfem_support().set_capture_tolerance(CaptureTolerance::relative(0.1));

  set_level_set({0,1,2,3} ,{-0.99, -0.8, 0.2, 0.01});

  cdmesh->add_periodic_node_pair(get_node(2), get_node(3));

  attempt_decompose_mesh();

  // Periodic constraint should cause interface to snap to both 3 and 4 so no elements get cut.
  std::vector<stk::mesh::Entity> entities;
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P+"), entities);
  EXPECT_EQ(0u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P-"), entities);
  EXPECT_EQ(2u, entities.size());
}

TEST_F(TwoRightTrisOn1Or2ProcsSingleLSDecompositionFixture, Check_Compatibility_When_Snapping)
{
  if(stk::parallel_machine_size(mComm) > 2) return;
  setup_ls_fields();

  set_level_set({0,1,2,3}, {-1., -1., 1.e20, 1.});

  attempt_decompose_mesh();

  std::vector<stk::mesh::Entity> entities;
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P+"), entities);
  EXPECT_EQ(2u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P-"), entities);
  EXPECT_EQ(1u, entities.size());

  // fixture.write_results("Two_Tri3_Check_Compatibility_When_Snapping.e");
}

class FourDisconnectedTrisOn2Or4ProcsDecompositionFixture : public DecompositionFixture<FourDisconnectedTris, LSPerInterfacePolicy, 1>
{
public:
FourDisconnectedTrisOn2Or4ProcsDecompositionFixture()
{
  set_valid_proc_sizes_for_test({2,4});
  this->build_mesh_from_spec(meshSpec);

  setup_ls_fields();
}

void setup_ghosting()
{
  mMesh.modification_begin();
  auto & ghosting = mMesh.create_ghosting("test_ghosting");
  mMesh.modification_end();
  stk::mesh::EntityProcVec add_send;
  const int parallel_rank = stk::parallel_machine_rank(mComm);
  const int mod = parallel_rank % 2;
  const stk::mesh::Entity node1 = get_node(3 * parallel_rank);
  if (mod == 0)
  {
    add_send.push_back(std::make_pair(node1, parallel_rank + 1));
  }
  else
  {
    add_send.push_back(std::make_pair(node1, parallel_rank - 1));
  }
  mMesh.modification_begin();
  mMesh.change_ghosting(ghosting, add_send);
  mMesh.modification_end();

  const unsigned goldNumElems = 4/stk::parallel_machine_size(mComm);
  ASSERT_EQ(3*goldNumElems+1, stk::mesh::count_selected_entities(mMesh.mesh_meta_data().universal_part(), mMesh.buckets(stk::topology::NODE_RANK)));

  auto other_node1 = get_node((mod == 0) ? 3*(parallel_rank+1) : 3*(parallel_rank-1));
  cdmesh->add_periodic_node_pair(node1, other_node1);
}

};

TEST_F(FourDisconnectedTrisOn2Or4ProcsDecompositionFixture, PeriodicParallelNonSharedNode)
{
  if(stk::parallel_machine_size(mComm) != 2 && stk::parallel_machine_size(mComm) != 4) return;

  const unsigned goldNumElems = 4/stk::parallel_machine_size(mComm);
  EXPECT_EQ(goldNumElems, stk::mesh::count_selected_entities(mMesh.mesh_meta_data().universal_part(), mMesh.buckets(stk::topology::ELEMENT_RANK)));

  cdfem_support().set_capture_tolerance(CaptureTolerance::relative(0.1));

  setup_ghosting();

  const unsigned parallelRank = stk::parallel_machine_rank(mComm);
  set_level_set({3*parallelRank, 3*parallelRank+1, 3*parallelRank+2}, {(parallelRank % 2 == 0) ? -0.01 : -1., 1., 1.});

  attempt_decompose_mesh();

  // Periodic constraint should cause interface to snap to node1 so the element(s) are entirely in the P+ phase
  std::vector<stk::mesh::Entity> entities;
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P+"), entities);
  EXPECT_EQ(goldNumElems, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P-"), entities);
  EXPECT_EQ(0u, entities.size());
}

void set_level_sets(const stk::mesh::BulkData & mesh,
    const std::vector<LS_Field> & lsFields,
    const std::vector<stk::mesh::EntityId> & nodeIds,
    const std::vector<std::vector<double>> & nodeLS)
{
  STK_ThrowRequire(nodeIds.size() == nodeLS.size());
  const size_t numFields = lsFields.size();
  for (size_t i = 0; i < nodeIds.size(); ++i)
  {
    const auto node = mesh.get_entity(stk::topology::NODE_RANK, nodeIds[i]);
    STK_ThrowRequire(mesh.is_valid(node));
    STK_ThrowRequire(numFields == nodeLS[i].size());
    for (size_t j = 0; j < numFields; ++j)
      lsFields[j].isovar.data<double, stk::mesh::ReadWrite>().entity_values(node)() = nodeLS[i][j];
  }
}

class CDMeshTestsTwoRightTris3LSPerPhase : public DecompositionFixture<TwoRightTrisSharingDiagonal, LSPerPhasePolicy, 3>
{
public:
CDMeshTestsTwoRightTris3LSPerPhase()
{
  if(stk::parallel_machine_size(mComm) <= 2)
  {
    const SideIdAndTriSideNodes sideset1{1, { {{0,1}}, {{2,3}} }};
    const SideIdAndTriSideNodes sideset2{2, { {{1,2}}, {{3,0}} }};
    const std::vector<SideIdAndTriSideNodes> sidesets{ sideset1, sideset2 };
    mBuilder.create_sideset_parts(sidesets);

    this->build_mesh_from_spec(meshSpec);

    mBuilder.add_sides_to_sidesets(sidesets);

    setup_ls_fields();
  }
}
};

TEST_F(CDMeshTestsTwoRightTris3LSPerPhase, Two_Tri3_Check_Compatibility_When_Snapping)
{
  if(stk::parallel_machine_size(mComm) > 2) return;

  cdfem_support().set_cdfem_edge_degeneracy_handling(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);

  get_aux_meta().set_assert_32bit_flag();
  get_aux_meta().clear_force_64bit_flag();

  const double eps = 1.e-13;
  set_level_sets(mMesh, levelset_fields(),
      get_ids_of_nodes_with_given_indices({0, 1, 2, 3}),
      {{-1., 1., 1. + eps}, {-1., 1., 1. + eps}, {1.e2, 1., -1.}, {1., -1., -1. + eps}});

  attempt_decompose_mesh();

  check_mesh_consistency();

  std::vector<stk::mesh::Entity> entities;
  mMesh.get_entities(stk::topology::NODE_RANK, mMesh.mesh_meta_data().universal_part(), entities);
  EXPECT_EQ(7u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P0"), entities);
  EXPECT_EQ(3u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P1"), entities);
  EXPECT_EQ(1u, entities.size());
  mMesh.get_entities(stk::topology::ELEMENT_RANK, get_aux_meta().get_part("block_1_P2"), entities);
  EXPECT_EQ(2u, entities.size());

  //write_mesh("Two_Tri3_Check_Compatibility_When_Snapping_LSPerPhase.e");
}

class TwoRegularTetsSharingNodeAtOriginOn1or2ProcsDecompositionFixture : public DecompositionFixture<TwoRegularTetsSharingNodeAtOrigin, LSPerInterfacePolicy, 1>
{
public:
TwoRegularTetsSharingNodeAtOriginOn1or2ProcsDecompositionFixture()
{
  this->build_mesh_from_spec(meshSpec);

  setup_ls_fields();
}
};

TEST_F(TwoRegularTetsSharingNodeAtOriginOn1or2ProcsDecompositionFixture, onlyCutFacesImpactNodeScoringToImproveQuality)
{
  if (stk::parallel_machine_size(mComm) > 2) return;

  set_level_set({0,1,2,3,4,5,6}, {-0.49, 1.5, 1.5, 1.5, -0.06, 0.18, 0.18});

  attempt_decompose_mesh();

  const ScaledJacobianQualityMetric qualityMetric;
  const double qualityAfterCut = compute_mesh_quality(mMesh, get_aux_meta().active_part(), get_coordinates_field(), qualityMetric);
  EXPECT_LT(0.07, qualityAfterCut);

  //write_mesh("test.e");
}

class TwoRightTetsWith2BlocksOn1or2ProcsDecompositionFixture : public DecompositionFixture<TwoRightTets, LSPerInterfacePolicy, 1>
{
public:
void build_mesh_with_optional_sideset(const bool addSideset)
{
  const std::array<unsigned, 3> side1Nodes{{0,2,4}};
  const std::vector<SideIdAndTetSideNodes> sideIdsAndNodes{{1, {side1Nodes}}};

  if (addSideset)
    mBuilder.create_sideset_parts(sideIdsAndNodes);

  this->build_mesh_from_spec_in_blocks(meshSpec, {1,2});

  if (addSideset)
    mBuilder.add_sides_to_sidesets(sideIdsAndNodes);

  setup_ls_fields();
}
};

TEST_F(TwoRightTetsWith2BlocksOn1or2ProcsDecompositionFixture, Write_Results_No_Side)
{
  if(stk::parallel_machine_size(mComm) > 2) return;

  build_mesh_with_optional_sideset(false);

  if (krino::is_parallel_io_enabled() || stk::parallel_machine_size(mComm) == 1)
  {
    const ScopedTestFile outputFile("Write_Results_No_Side.e", mComm);
    write_mesh(outputFile.name());
  }
}

TEST_F(TwoRightTetsWith2BlocksOn1or2ProcsDecompositionFixture, Write_Results_With_Side)
{
  if(stk::parallel_machine_size(mComm) > 2) return;

  build_mesh_with_optional_sideset(true);

  if (krino::is_parallel_io_enabled() || stk::parallel_machine_size(mComm) == 1)
  {
    const ScopedTestFile outputFile("Write_Results_With_Side.e", mComm);
    write_mesh(outputFile.name());
  }
}

namespace
{
void randomize_ls_field(const stk::mesh::BulkData & mesh,
    const FieldRef & field,
    std::mt19937 & mt)
{
  std::uniform_real_distribution<double> dist(-1., 1.);
  auto & node_buckets = mesh.buckets(stk::topology::NODE_RANK);
  auto lsData = field.data<double, stk::mesh::ReadWrite>();
  for (auto && b_ptr : node_buckets)
  {
    for (auto && node : *b_ptr)
    {
      if (has_field_data(field, node)) lsData.entity_values(node)() = dist(mt);
    }
  }
}

void randomize_levelset_fields_and_parallel_sync_fields(const stk::mesh::BulkData & mesh, const FieldRef coordField, const std::vector<LS_Field> & lsFields, std::mt19937 & mt)
{
  std::vector<const stk::mesh::FieldBase *> syncFields = {&coordField.field()};
  for (auto && ls_field : lsFields)
    syncFields.push_back(&ls_field.isovar.field());

  for (auto & lsField : lsFields)
  {
    randomize_ls_field(mesh, lsField.isovar, mt);
  }
  stk::mesh::communicate_field_data(mesh, syncFields);
}

void set_ls_field_on_part(const stk::mesh::BulkData & mesh,
    const stk::mesh::Part & part,
    const FieldRef & ls_field,
    const double ls_value)
{
  auto & node_buckets = mesh.get_buckets(stk::topology::NODE_RANK, part);
  auto lsData = ls_field.data<double, stk::mesh::ReadWrite>();
  for (auto && b_ptr : node_buckets)
  {
    for (auto && node : *b_ptr)
    {
      if (has_field_data(ls_field, node)) lsData.entity_values(node)() = ls_value;
    }
  }
}

} // namespace

class UMRRegularTriOn1Or2Procs3LSPerPhase : public DecompositionFixture<UMRRegularTri, LSPerPhasePolicy, 3>
{
public:
void build_mesh_and_setup_ls_fields()
{
  const SideIdAndTriSideNodes sideset1{1, { {{0,3}}, {{3,1}} }};
  const SideIdAndTriSideNodes sideset2{2, { {{1,4}}, {{4,2}} }};
  const SideIdAndTriSideNodes sideset3{3, { {{2,5}}, {{5,0}} }};
  const std::vector<SideIdAndTriSideNodes> sidesets{ sideset1, sideset2, sideset3 };
  mBuilder.create_sideset_parts(sidesets);

  set_valid_proc_sizes_for_test({1,2});
  this->build_mesh_from_spec(meshSpec);

  mBuilder.add_sides_to_sidesets(sidesets);

  setup_ls_fields();
}
};

TEST_F(UMRRegularTriOn1Or2Procs3LSPerPhase, Random_Decompositions)
{
  if(stk::parallel_machine_size(mComm) > 2) return;

  build_mesh_and_setup_ls_fields();

  cdfem_support().set_cdfem_edge_degeneracy_handling(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  cdfem_support().register_cdfem_snap_displacements_field();
  cdfem_support().finalize_fields();

  std::mt19937 mt(std::mt19937::default_seed + stk::parallel_machine_rank(mComm));

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    randomize_levelset_fields_and_parallel_sync_fields(mMesh, get_coordinates_field(), levelset_fields(), mt);
    stk::mesh::field_copy(levelset_fields()[0].isovar.field(), levelset_fields()[1].isovar.field());
    stk::mesh::field_scale(-1., levelset_fields()[1].isovar.field());
    stk::mesh::field_fill(0., levelset_fields()[2].isovar.field());

    attempt_decompose_mesh();
    check_mesh_consistency();
    check_nonfatal_error("Random_UMRRegularTri_iter", i);

    CDMesh::reset_mesh_to_original_undecomposed_state(mMesh);
    cdmesh = std::make_unique<CDMesh>(mMesh);
  }
}

// Decomposing a quadratic mesh again and again, with random level sets on all its nodes, mid-side
// nodes included, each time from the undecomposed state: the reset makes the mid-side nodes active
// again, so their fields are stashed for prolongation.  When snapping, the elements are treated as
// the linear elements of their vertices, so the mid-side nodes' values never make the edges
// inconsistent.
template <typename MESHSPEC>
class QuadraticMesh3LSPerPhase : public DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 3>
{
public:
  using Base = DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 3>;
  void decompose_random_levelsets(const int numCases, const std::string & name, const bool snap)
  {
    this->set_valid_proc_sizes_for_test({1,2,4});
    if (!this->is_valid_proc_size_for_test()) return;

    this->build_mesh_from_spec(this->meshSpec);
    this->setup_ls_fields();

    this->cdfem_support().set_cdfem_edge_degeneracy_handling(snap ? SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE : SNAP_TO_NODE);
    this->cdfem_support().register_cdfem_snap_displacements_field();
    this->cdfem_support().finalize_fields();

    std::mt19937 mt(std::mt19937::default_seed + stk::parallel_machine_rank(this->mComm));

    for (int i = 0; i < numCases; ++i)
    {
      randomize_levelset_fields_and_parallel_sync_fields(this->mMesh, this->get_coordinates_field(), this->levelset_fields(), mt);
      stk::mesh::field_copy(this->levelset_fields()[0].isovar.field(), this->levelset_fields()[1].isovar.field());
      stk::mesh::field_scale(-1., this->levelset_fields()[1].isovar.field());
      stk::mesh::field_fill(0., this->levelset_fields()[2].isovar.field());

      this->attempt_decompose_mesh();
      this->check_mesh_consistency();
      this->check_nonfatal_error(name, i);

      CDMesh::reset_mesh_to_original_undecomposed_state(this->mMesh);
      this->cdmesh = std::make_unique<CDMesh>(this->mMesh);
    }
  }
};

using UMRRegularTri6On1Or2Or4Procs3LSPerPhase = QuadraticMesh3LSPerPhase<UMRRegularTri6>;
using UMRRegularTet10On1Or2Or4Procs3LSPerPhase = QuadraticMesh3LSPerPhase<UMRRegularTet10>;

TEST_F(UMRRegularTri6On1Or2Or4Procs3LSPerPhase, Random_CutOnlyDecompositions)
{
  const bool snap = false;
  decompose_random_levelsets(num_random_test_cases(200, 1000), "Random_UMRRegularTri6_cutonly_iter", snap);
}

TEST_F(UMRRegularTet10On1Or2Or4Procs3LSPerPhase, Random_CutOnlyDecompositions)
{
  const bool snap = false;
  decompose_random_levelsets(num_random_test_cases(100, 500), "Random_UMRRegularTet10_cutonly_iter", snap);
}

TEST_F(UMRRegularTri6On1Or2Or4Procs3LSPerPhase, Random_SnappedDecompositions)
{
  const bool snap = true;
  decompose_random_levelsets(num_random_test_cases(200, 1000), "Random_UMRRegularTri6_iter", snap);
}

TEST_F(UMRRegularTet10On1Or2Or4Procs3LSPerPhase, Random_SnappedDecompositions)
{
  const bool snap = true;
  decompose_random_levelsets(num_random_test_cases(100, 500), "Random_UMRRegularTet10_iter", snap);
}

class UMRRegularTetOn1Or2Procs3LSPerPhase : public DecompositionFixture<UMRRegularTet, LSPerPhasePolicy, 3>
{
public:
void build_mesh_and_setup_ls_fields()
{
  const SideIdAndTetSideNodes sideset1{1, { {{0,4,7}}, {{1,8,4}}, {{3,7,8}}, {{4,8,7}} }};
  const SideIdAndTetSideNodes sideset2{2, { {{1,5,8}}, {{2,9,5}}, {{3,8,9}}, {{5,9,8}} }};
  const SideIdAndTetSideNodes sideset3{3, { {{2,6,9}}, {{0,7,6}}, {{3,9,7}}, {{6,7,9}} }};
  const SideIdAndTetSideNodes sideset4{4, { {{0,6,4}}, {{1,4,5}}, {{2,5,6}}, {{4,6,5}} }};
  const std::vector<SideIdAndTetSideNodes> sidesets{ sideset1, sideset2, sideset3, sideset4 };
  mBuilder.create_sideset_parts(sidesets);

  set_valid_proc_sizes_for_test({1,2,4});
  this->build_mesh_from_spec(meshSpec);

  mBuilder.add_sides_to_sidesets(sidesets);

  setup_ls_fields();
}
};

TEST_F(UMRRegularTetOn1Or2Procs3LSPerPhase, Random_Decompositions)
{
  if(stk::parallel_machine_size(mComm) > 4) return;

  build_mesh_and_setup_ls_fields();

  cdfem_support().set_cdfem_edge_degeneracy_handling(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  cdfem_support().register_cdfem_snap_displacements_field();
  cdfem_support().finalize_fields();

  std::mt19937 mt(std::mt19937::default_seed + stk::parallel_machine_rank(mComm));

  for (int i = 0; i < num_random_test_cases(200, 1000); ++i)
  {
    if (i % 100 == 0) std::cout << "Testing random configuration " << i << std::endl;

    randomize_levelset_fields_and_parallel_sync_fields(mMesh, get_coordinates_field(), levelset_fields(), mt);
    stk::mesh::field_copy(levelset_fields()[0].isovar.field(), levelset_fields()[1].isovar.field());
    stk::mesh::field_scale(-1., levelset_fields()[1].isovar.field());
    stk::mesh::field_fill(0., levelset_fields()[2].isovar.field());

    attempt_decompose_mesh();
    check_mesh_consistency();
    check_nonfatal_error("Random_UMRRegularTet_iter", i);

    CDMesh::reset_mesh_to_original_undecomposed_state(mMesh);
    cdmesh = std::make_unique<CDMesh>(mMesh);
  }
}

TEST_F(TwoRightTetsWith2BlocksOn1or2ProcsDecompositionFixture, Random_TwoTet4_InternalSideset)
{
  if(stk::parallel_machine_size(mComm) > 2) return;

  build_mesh_with_optional_sideset(true);

  // Use a large snap tolerance to make snapping more common since it is a frequent source of parallel bugs
  cdfem_support().set_capture_tolerance(CaptureTolerance::relative(0.1));
  cdfem_support().set_simplex_generation_method(CUT_QUADS_BY_GLOBAL_IDENTIFIER);

  std::mt19937 mt(std::mt19937::default_seed + stk::parallel_machine_rank(mComm));

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    randomize_levelset_fields_and_parallel_sync_fields(mMesh, get_coordinates_field(), levelset_fields(), mt);

    attempt_decompose_mesh();

    check_mesh_consistency();
    check_nonfatal_error("Random_TwoTet4_InternalSideset_iter", i);

    cdmesh = std::make_unique<CDMesh>(mMesh);
  }
}

typedef CompleteDecompositionFixture<BoundingBoxMeshTri3, LSPerInterfacePolicy, 1> CDMeshTestsBboxMesh2D;
TEST_F(CDMeshTestsBboxMesh2D, Random_SnapMesh)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  if (parallel_size > 2) return;

  cdfemSupport.set_cdfem_edge_degeneracy_handling(
      SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  const double approxMinRelativeSize = 0.25;

  auto & block1_part = aux_meta.get_part("block_1");

  register_ls_on_blocks({&block1_part});

  typename BoundingBoxMesh::BoundingBoxType domain(stk::math::Vector3d::ZERO, stk::math::Vector3d(1., 1., 0.));
  const double mesh_size = 1. / 3.;
  fixture.set_domain(domain, mesh_size);
  fixture.populate_mesh();
  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part(), &aux_meta.active_part()});

  double overallMinEdgeLength = std::numeric_limits<double>::max();
  double overallMaxEdgeLength = -std::numeric_limits<double>::max();
  double overallMinVolume = std::numeric_limits<double>::max();
  double overallMaxVolume = -std::numeric_limits<double>::max();
  const double expectedMinLength = mesh_size * approxMinRelativeSize;
  const double expectedMinVol = std::pow(mesh_size * approxMinRelativeSize, 2.) / 2.;

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    MeshClone::stash_or_restore_mesh(mesh, 0); // restore original uncut mesh
    commit();                                  // new krino_mesh each time

    randomize_levelset_fields_and_parallel_sync_fields(mesh, coord_field, levelset_fields(), mt);
    set_ls_field_on_part(mesh, aux_meta.exposed_boundary_part(), get_ls_field(), 1.);

    try
    {
      decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(krino_mesh->check_element_side_parts());

    double minEdgeLength, maxEdgeLength, minVolume, maxVolume;
    compute_element_quality(mesh, minEdgeLength, maxEdgeLength, minVolume, maxVolume);
    overallMinEdgeLength = std::min(overallMinEdgeLength, minEdgeLength);
    overallMaxEdgeLength = std::max(overallMaxEdgeLength, maxEdgeLength);
    overallMinVolume = std::min(overallMinVolume, minVolume);
    overallMaxVolume = std::max(overallMaxVolume, maxVolume);

    bool failedQuality = false;
    if (minVolume < 0.5 * expectedMinVol)
    {
      failedQuality = true;
      std::cout << "Failed quality requirements: minEdgeLength=" << minEdgeLength
                << ", maxEdgeLength=" << maxEdgeLength << ", minVolume=" << minVolume
                << ", maxVolume=" << maxVolume << std::endl;
    }

    if (HasNonfatalFailure() || failedQuality)
    {
      std::cout << "Failure on iteration " << i << std::endl;
      krino_mesh->debug_output();
      std::cout << log.get_log() << std::endl;
      std::ostringstream fname;
      fname << "Random_SnapTri3_iter_" << i << ".e";
      SimpleStkFixture::write_results(fname.str(), mesh);
      ASSERT_TRUE(false);
    }
  }
  std::cout << "Expected quality: minEdgeLength~=" << expectedMinLength
            << ", minVolume~=" << expectedMinVol << std::endl;
  std::cout << "Quality results: minEdgeLength=" << overallMinEdgeLength
            << ", maxEdgeLength=" << overallMaxEdgeLength << ", minVolume=" << overallMinVolume
            << ", maxVolume=" << overallMaxVolume << std::endl;
}

typedef CompleteDecompositionFixture<BoundingBoxMeshTri3, LSPerPhasePolicy, 3>
    CDMeshTestsBboxMesh2DLSPerPhase;
TEST_F(CDMeshTestsBboxMesh2DLSPerPhase, Random_SnapMesh)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  if (parallel_size > 2) return;

  cdfemSupport.set_cdfem_edge_degeneracy_handling(
      SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  const double approxMinRelativeSize = 0.25;

  auto & block1_part = aux_meta.get_part("block_1");

  register_ls_on_blocks({&block1_part});

  typename BoundingBoxMesh::BoundingBoxType domain(stk::math::Vector3d::ZERO, stk::math::Vector3d(1., 1., 0.));
  const double mesh_size = 1. / 3.;
  fixture.set_domain(domain, mesh_size);
  fixture.populate_mesh();
  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part(), &aux_meta.active_part()});

  double overallMinEdgeLength = std::numeric_limits<double>::max();
  double overallMaxEdgeLength = -std::numeric_limits<double>::max();
  double overallMinVolume = std::numeric_limits<double>::max();
  double overallMaxVolume = -std::numeric_limits<double>::max();
  const double expectedMinLength = mesh_size * approxMinRelativeSize;
  const double expectedMinVol = std::pow(mesh_size * approxMinRelativeSize, 2.) / 2.;

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    MeshClone::stash_or_restore_mesh(mesh, 0); // restore original uncut mesh
    commit();                                  // new krino_mesh each time

    randomize_levelset_fields_and_parallel_sync_fields(mesh, coord_field, levelset_fields(), mt);

    try
    {
      decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << log.get_log() << std::endl;
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(krino_mesh->check_element_side_parts());

    double minEdgeLength, maxEdgeLength, minVolume, maxVolume;
    compute_element_quality(mesh, minEdgeLength, maxEdgeLength, minVolume, maxVolume);
    overallMinEdgeLength = std::min(overallMinEdgeLength, minEdgeLength);
    overallMaxEdgeLength = std::max(overallMaxEdgeLength, maxEdgeLength);
    overallMinVolume = std::min(overallMinVolume, minVolume);
    overallMaxVolume = std::max(overallMaxVolume, maxVolume);

    if (HasNonfatalFailure())
    {
      std::cout << "Failure on iteration " << i << std::endl;
      krino_mesh->debug_output();
      std::cout << log.get_log() << std::endl;
      std::ostringstream fname;
      fname << "Random_SnapTri3_iter_" << i << ".e";
      SimpleStkFixture::write_results(fname.str(), mesh);
      ASSERT_TRUE(false);
    }
  }
  std::cout << "Expected quality: minEdgeLength~=" << expectedMinLength
            << ", minVolume~=" << expectedMinVol << std::endl;
  std::cout << "Quality results: minEdgeLength=" << overallMinEdgeLength
            << ", maxEdgeLength=" << overallMaxEdgeLength << ", minVolume=" << overallMinVolume
            << ", maxVolume=" << overallMaxVolume << std::endl;
}

typedef CompleteDecompositionFixture<BoundingBoxMeshTet4, LSPerInterfacePolicy, 1> CDMeshTestsBboxMesh3D;

// A level set's facets pass through the nodes where the level set is within the contouring tolerance of 0
// (ContourSubElement), here a plane of nodes with their roundoff, so those nodes are on the facets (distance 0,
// positive side) whatever the level set's sign there.  The node signs filled from the facets' crossings must
// still be consistent (the node across from one, on the negative side, can be just beyond an edge length from
// the facets), and the negative phase is the slab below the plane.
TEST_F(CDMeshTestsBboxMesh3D, levelSetFacetsThroughPlaneOfNodes_cuttingOnly_exactVolume)
{
  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  cdfemSupport.set_cdfem_edge_degeneracy_handling(SNAP_TO_NODE);
  cdfemSupport.set_use_facets_instead_of_levelset_fields(true);

  auto & block1_part = aux_meta.get_part("block_1");
  register_ls_on_blocks({&block1_part});

  fixture.set_mesh_structure_type(FLAT_WALLED_BCC_BOUNDING_BOX_MESH);
  // A column a few elements across, enough for every arrangement of the BCC tets at a plane of nodes.
  const double width = 0.4;
  typename BoundingBoxMesh::BoundingBoxType domain(stk::math::Vector3d::ZERO, stk::math::Vector3d(width, width, 0.6));
  const double meshSize = 0.1;
  fixture.set_domain(domain, meshSize);
  fixture.populate_mesh();
  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part(), &aux_meta.active_part()});

  const double planeZ = 0.3; // a plane of nodes, 3 mesh sizes up, to roundoff
  const FieldRef lsField = get_ls_field();
  const Phase_Support & phaseSupport = Phase_Support::get(meta);
  for (const double offset : {0., 1.e-12, -1.e-12, -1.e-6})
  {
    MeshClone::stash_or_restore_mesh(mesh, 0); // restore the uncut mesh
    commit();

    auto coordsData = coord_field.data<double>();
    auto lsData = lsField.data<double, stk::mesh::ReadWrite>();
    for (auto * bucket : mesh.get_buckets(stk::topology::NODE_RANK, stk::mesh::selectField(lsField)))
      for (auto node : *bucket)
        lsData.entity_values(node)() = coordsData.entity_values(node)(2_comp) - (planeZ + offset);

    ASSERT_NO_THROW(decompose_mesh()) << "offset " << offset;

    const double localNegativeVolume = compute_volume_or_surface_area(mesh,
        stk::topology::ELEMENT_RANK,
        phaseSupport.get_negative_levelset_block_selector(levelset_fields()[0].identifier) &
            meta.locally_owned_part() & aux_meta.active_part());
    double negativeVolume = 0.;
    stk::all_reduce_sum(mesh.parallel(), &localNegativeVolume, &negativeVolume, 1);
    // The facets are where the contouring put them: within its edge_linear_tolerance (1e-4, the default of
    // ContourElement::compute_subelement_decomposition) of a mesh size of the level set's zero.
    constexpr double contouringEdgeTol = 1.e-4;
    EXPECT_NEAR(width * width * (planeZ + offset), negativeVolume, width * width * contouringEdgeTol * meshSize)
        << "offset " << offset;
  }
}

TEST_F(CDMeshTestsBboxMesh3D, Random_SnapMesh)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  if (parallel_size > 2) return;

  cdfemSupport.set_cdfem_edge_degeneracy_handling(
      SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  const double approxMinRelativeSize = 0.25;

  auto & block1_part = aux_meta.get_part("block_1");

  register_ls_on_blocks({&block1_part});

  typename BoundingBoxMesh::BoundingBoxType domain(stk::math::Vector3d::ZERO, stk::math::Vector3d(1., 1., 1.));
  const double mesh_size = 1. / 3.;
  fixture.set_domain(domain, mesh_size);
  fixture.populate_mesh();
  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part(), &aux_meta.active_part()});

  double overallMinEdgeLength = std::numeric_limits<double>::max();
  double overallMaxEdgeLength = -std::numeric_limits<double>::max();
  double overallMinVolume = std::numeric_limits<double>::max();
  double overallMaxVolume = -std::numeric_limits<double>::max();
  const double expectedMinLength = mesh_size * approxMinRelativeSize;
  const double expectedMinVol = std::pow(mesh_size * approxMinRelativeSize, 3.) / 6.;

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);

  for (int i = 0; i < num_random_test_cases(250, 1000); ++i)
  {
    if (i % 250 == 0) std::cout << "Testing random configuration " << i << std::endl;

    MeshClone::stash_or_restore_mesh(mesh, 0); // restore original uncut mesh
    commit();                                  // new krino_mesh each time

    randomize_levelset_fields_and_parallel_sync_fields(mesh, coord_field, levelset_fields(), mt);
    set_ls_field_on_part(mesh, aux_meta.exposed_boundary_part(), get_ls_field(), 1.);

    try
    {
      decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(krino_mesh->check_element_side_parts());

    double minEdgeLength, maxEdgeLength, minVolume, maxVolume;
    compute_element_quality(mesh, minEdgeLength, maxEdgeLength, minVolume, maxVolume);
    overallMinEdgeLength = std::min(overallMinEdgeLength, minEdgeLength);
    overallMaxEdgeLength = std::max(overallMaxEdgeLength, maxEdgeLength);
    overallMinVolume = std::min(overallMinVolume, minVolume);
    overallMaxVolume = std::max(overallMaxVolume, maxVolume);

    bool failedQuality = false;
    if (minVolume < 0.5 * expectedMinVol)
    {
      failedQuality = true;
      std::cout << "Failed quality requirements: minEdgeLength=" << minEdgeLength
                << ", maxEdgeLength=" << maxEdgeLength << ", minVolume=" << minVolume
                << ", maxVolume=" << maxVolume << std::endl;
    }

    if (HasNonfatalFailure() || failedQuality)
    {
      std::cout << "Failure on iteration " << i << std::endl;
      krino_mesh->debug_output();
      std::cout << log.get_log() << std::endl;
      std::ostringstream fname;
      fname << "Random_SnapTet4_iter_" << i << ".e";
      SimpleStkFixture::write_results(fname.str(), mesh);
      ASSERT_TRUE(false);
    }
  }
  std::cout << "Expected quality: minEdgeLength~=" << expectedMinLength
            << ", minVolume~=" << expectedMinVol << std::endl;
  std::cout << "Actual quality results: minEdgeLength=" << overallMinEdgeLength
            << ", maxEdgeLength=" << overallMaxEdgeLength << ", minVolume=" << overallMinVolume
            << ", maxVolume=" << overallMaxVolume << std::endl;
}

typedef CompleteDecompositionFixture<BoundingBoxMeshTet4, LSPerInterfacePolicy, 1> CDMeshTestsBboxMesh3DBCC;
TEST_F(CDMeshTestsBboxMesh3DBCC, Random_SnapMesh)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  if (parallel_size > 2) return;

  cdfemSupport.set_cdfem_edge_degeneracy_handling(
      SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  const double approxMinRelativeSize = 0.25;

  auto & block1_part = aux_meta.get_part("block_1");

  register_ls_on_blocks({&block1_part});

  typename BoundingBoxMesh::BoundingBoxType domain(stk::math::Vector3d::ZERO, stk::math::Vector3d(1., 1., 1.));
  const double mesh_size = 1. / 3.;
  fixture.set_domain(domain, mesh_size);
  fixture.set_mesh_structure_type(BCC_BOUNDING_BOX_MESH);
  fixture.populate_mesh();
  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part(), &aux_meta.active_part()});

  const double BCCsize = std::sqrt(3.) / 2. * mesh_size;
  double overallMinEdgeLength = std::numeric_limits<double>::max();
  double overallMaxEdgeLength = -std::numeric_limits<double>::max();
  double overallMinVolume = std::numeric_limits<double>::max();
  double overallMaxVolume = -std::numeric_limits<double>::max();
  const double expectedMinLength = BCCsize * approxMinRelativeSize;
  const double expectedMinVol =
      std::pow(BCCsize * approxMinRelativeSize, 3.) / (6. * std::sqrt(2.));

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);

  for (int i = 0; i < num_random_test_cases(250, 1000); ++i)
  {
    if (i % 250 == 0) std::cout << "Testing random configuration " << i << std::endl;

    MeshClone::stash_or_restore_mesh(mesh, 0); // restore original uncut mesh
    commit();                                  // new krino_mesh each time

    randomize_levelset_fields_and_parallel_sync_fields(mesh, coord_field, levelset_fields(), mt);
    set_ls_field_on_part(mesh, aux_meta.exposed_boundary_part(), get_ls_field(), 1.);

    try
    {
      decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(krino_mesh->check_element_side_parts());

    double minEdgeLength, maxEdgeLength, minVolume, maxVolume;
    compute_element_quality(mesh, minEdgeLength, maxEdgeLength, minVolume, maxVolume);
    overallMinEdgeLength = std::min(overallMinEdgeLength, minEdgeLength);
    overallMaxEdgeLength = std::max(overallMaxEdgeLength, maxEdgeLength);
    overallMinVolume = std::min(overallMinVolume, minVolume);
    overallMaxVolume = std::max(overallMaxVolume, maxVolume);

    bool failedQuality = false;
    if (minVolume < 0.5 * expectedMinVol)
    {
      failedQuality = true;
      std::cout << "Failed quality requirements: minEdgeLength=" << minEdgeLength
                << ", maxEdgeLength=" << maxEdgeLength << ", minVolume=" << minVolume
                << ", maxVolume=" << maxVolume << std::endl;
    }

    if (HasNonfatalFailure() || failedQuality)
    {
      std::cout << "Failure on iteration " << i << std::endl;
      krino_mesh->debug_output();
      std::cout << log.get_log() << std::endl;
      std::ostringstream fname;
      fname << "Random_SnapTet4_iter_" << i << ".e";
      SimpleStkFixture::write_results(fname.str(), mesh);
      ASSERT_TRUE(false);
    }
  }
  std::cout << "Expected quality: minEdgeLength~=" << expectedMinLength
            << ", minVolume~=" << expectedMinVol << std::endl;
  std::cout << "Actual quality results: minEdgeLength=" << overallMinEdgeLength
            << ", maxEdgeLength=" << overallMaxEdgeLength << ", minVolume=" << overallMinVolume
            << ", maxVolume=" << overallMaxVolume << std::endl;
}

class CDMeshTestsRightTri3LSPerPhase : public DecompositionFixture<RightTri, LSPerPhasePolicy, 3>
{
public:
CDMeshTestsRightTri3LSPerPhase()
{
  this->build_mesh_from_spec(meshSpec);

  setup_ls_fields();
}
};

TEST_F(CDMeshTestsRightTri3LSPerPhase, Tri3_3LS_SnappedTriplePoint)
{
  if (stk::parallel_machine_size(mComm) > 1) return;

  cdfem_support().set_capture_tolerance(CaptureTolerance::relative(0.15));

  set_level_sets(mMesh, levelset_fields(),
      get_ids_of_nodes_with_given_indices({0, 1, 2}),
      {{0.0, 0.1, 0.2}, {0.0, -0.2, -0.25}, {0.0, -0.01, -0.005}});

  attempt_decompose_mesh();

  // This assumes that the element is cut first by the (0,1) interface,
  // then the (0, 2) virtual interface, and then the (1, 2) interface.
  // THere are other valid decompositions if the element is cut in a different order.
  // Should have added 3 nodes at the cutting locations
  expect_num_nodes(5u);
  expect_num_nodes(5u, get_aux_meta().active_part());

  expect_num_sides(1u, get_aux_meta().active_part() & get_aux_meta().get_part("surface_block_1_P0_P1") & get_aux_meta().get_part("surface_block_1_P1_P0"));
  expect_num_sides(1u, get_aux_meta().active_part() & get_aux_meta().get_part("surface_block_1_P1_P2") & get_aux_meta().get_part("surface_block_1_P2_P1"));
  expect_num_sides(0u, get_aux_meta().active_part() & get_aux_meta().get_part("surface_block_1_P0_P2") & get_aux_meta().get_part("surface_block_1_P2_P0"));

  // Should be 3 conformal elements plus the parent element
  expect_num_elements(4u);
  expect_num_elements(3u, get_aux_meta().active_part());
  expect_num_elements(1u, get_aux_meta().get_part("block_1_P0"));
  expect_num_elements(1u, get_aux_meta().get_part("block_1_P1"));
  expect_num_elements(1u, get_aux_meta().get_part("block_1_P2"));
}

TEST_F(CDMeshTestsRightTri3LSPerPhase, Tri3_3LS_TriplePointDebug)
{
  if (stk::parallel_machine_size(mComm) > 1) return;

  cdfem_support().set_capture_tolerance(CaptureTolerance::relative(0.01));

  set_level_sets(mMesh, levelset_fields(),
      get_ids_of_nodes_with_given_indices({0, 1, 2}),
      {{-0.2, 0.7, 0.1}, {0.1, -0.5, 0.3}, {0.6, 0.4, -0.5}});

  attempt_decompose_mesh();

  // Test output, but remove output unless actually debugging.
  const ScopedTestFile outputFile("debug_2d.e", mComm);
  write_mesh(outputFile.name());
}

namespace
{
// A tet symmetric about the plane x=0, which contains its edge from node 1 to node 2.
struct TetSymmetricAboutXZeroPlane
{
  TetSymmetricAboutXZeroPlane() = default;
  static constexpr stk::topology::topology_t TOPOLOGY = stk::topology::TETRAHEDRON_4;
  std::vector<stk::math::Vector3d> nodeLocs{{
      {-1.0, 0.0, 0.0},
      {0.0, 1.5, 0.0},
      {0.0, 0.0, 1.0},
      {1.0, 0.0, 0.0},
  }};

  std::array<unsigned, 4> TetConn{{0, 1, 2, 3}};
  std::vector<std::array<unsigned, 4>> allElementConn{TetConn};
};

// The same tet, with the node ids of the mesh of the cdfem_hidden_interface rtest: 3, 4, 1, 2.
struct TetSymmetricAboutXZeroPlaneWithRtestNodeIds
{
  TetSymmetricAboutXZeroPlaneWithRtestNodeIds() = default;
  static constexpr stk::topology::topology_t TOPOLOGY = stk::topology::TETRAHEDRON_4;
  std::vector<stk::math::Vector3d> nodeLocs{{
      {0.0, 0.0, 1.0},
      {1.0, 0.0, 0.0},
      {-1.0, 0.0, 0.0},
      {0.0, 1.5, 0.0},
  }};

  std::array<unsigned, 4> TetConn{{2, 3, 0, 1}};
  std::vector<std::array<unsigned, 4>> allElementConn{TetConn};
};
} // namespace

// The level sets of the cdfem_hidden_interface rtest: 2(1-y), 2(y-0.2), x and -x.  The plane of
// the interface between the last two phases, x=0, contains an edge of the tet, and crosses its
// other edges only where another phase is smallest, so its crossings are only inside the tet.
template <typename MESHSPEC>
class SymmetricTet4LSPerPhaseFixture : public DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 4>
{
public:
  using DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 4>::mMesh;
  using DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 4>::meshSpec;
  using DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 4>::levelset_fields;
  using DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 4>::get_aux_meta;
  using DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 4>::attempt_decompose_mesh;
  using DecompositionFixture<MESHSPEC, LSPerPhasePolicy, 4>::setup_ls_fields;
  SymmetricTet4LSPerPhaseFixture()
  {
    this->build_mesh_from_spec(meshSpec);
    setup_ls_fields();
  }

  void decompose_and_expect_exact_phase_volumes()
  {
    std::vector<std::vector<double>> nodeLS;
    for (auto && x : meshSpec.nodeLocs)
      nodeLS.push_back({2. * (1. - x[1]), 2. * (x[1] - 0.2), x[0], -x[0]});
    set_level_sets(
        mMesh, levelset_fields(), this->get_ids_of_nodes_with_given_indices({0, 1, 2, 3}), nodeLS);

    attempt_decompose_mesh();

    const std::array<double, 4> exactVolumes{
        1. / 72., 0.0657777777777778, 0.2101666666666667, 0.2101666666666667};
    for (unsigned phase = 0; phase < 4; ++phase)
    {
      const stk::mesh::Selector phaseSelector =
          get_aux_meta().get_part("block_1_P" + std::to_string(phase)) &
          get_aux_meta().active_part();
      const double volume =
          compute_volume_or_surface_area(mMesh, stk::topology::ELEMENT_RANK, phaseSelector);
      EXPECT_NEAR(exactVolumes[phase], volume, 1.e-8) << "phase " << phase;
    }
  }
};

typedef SymmetricTet4LSPerPhaseFixture<TetSymmetricAboutXZeroPlane>
    CDMeshTestsSymmetricTet4LSPerPhase;
typedef SymmetricTet4LSPerPhaseFixture<TetSymmetricAboutXZeroPlaneWithRtestNodeIds>
    CDMeshTestsSymmetricTet4LSPerPhaseRtestNodeIds;

TEST_F(CDMeshTestsSymmetricTet4LSPerPhase, onlyCutting_exactPhaseVolumes)
{
  if (stk::parallel_machine_size(mComm) > 1) return;
  decompose_and_expect_exact_phase_volumes();
}

TEST_F(CDMeshTestsSymmetricTet4LSPerPhase, onlyCuttingWithSharpFeaturesFirst_exactPhaseVolumes)
{
  if (stk::parallel_machine_size(mComm) > 1) return;
  cdfem_support().set_cut_sharp_features_before_surfaces(true);
  decompose_and_expect_exact_phase_volumes();
}

TEST_F(CDMeshTestsSymmetricTet4LSPerPhaseRtestNodeIds, onlyCutting_exactPhaseVolumes)
{
  if (stk::parallel_machine_size(mComm) > 1) return;
  decompose_and_expect_exact_phase_volumes();
}

TEST_F(CDMeshTestsSymmetricTet4LSPerPhaseRtestNodeIds,
    onlyCuttingWithSharpFeaturesFirst_exactPhaseVolumes)
{
  if (stk::parallel_machine_size(mComm) > 1) return;
  cdfem_support().set_cut_sharp_features_before_surfaces(true);
  decompose_and_expect_exact_phase_volumes();
}

// The level sets of the np1_phase_tet_snap case of the cdfem_hidden_interface rtest, on its tet:
// four planes, n.x + offset with unit normals n, and 0 for the last phase (its level set has no
// initial condition).  The last phase is a small pocket (volume 0.00399) inside the tet, where the
// four planes are positive, that reaches none of the sides of the tet.
//
// The decision documented here: such a pocket is not captured.  An element is cut only by the
// interfaces with crossings on its sides, so the pocket's volume goes to the phases around it, and
// the decomposition is that of the four planes alone, exactly.  The corners and crossings of the
// planes that are cut are found as for those planes alone: the pocket's phase, smallest there,
// does not make them fake.  (It did: the corner of the four phases, inside the pocket, was not cut,
// and edges beside it were cut where another phase is smallest, 5 fake crossings and 7e-4 off in
// a phase volume.)
class HiddenPocketTet4LSPerPhaseFixture
    : public DecompositionFixture<TetSymmetricAboutXZeroPlane, LSPerPhasePolicy, 5>
{
public:
  HiddenPocketTet4LSPerPhaseFixture()
  {
    build_mesh_from_spec(meshSpec);
    setup_ls_fields();
  }

  void decompose_and_expect_pocket_left_to_the_phases_around_it()
  {
    const std::array<std::pair<stk::math::Vector3d, double>, 4> planes{{
        {{0.6, 0.4, 0.6}, -0.256},
        {{0., 0., -1.}, 0.3},
        {{-0.6, 0.4, 0.6}, -0.256},
        {{0., -1., 0.}, 0.45},
    }};
    std::vector<std::vector<double>> nodeLS;
    for (auto && x : meshSpec.nodeLocs)
    {
      std::vector<double> ls;
      for (auto && [normal, offset] : planes)
        ls.push_back(Dot(normal.unit_vector(), x) + offset);
      ls.push_back(0.);
      nodeLS.push_back(ls);
    }
    set_level_sets(
        mMesh, levelset_fields(), get_ids_of_nodes_with_given_indices({0, 1, 2, 3}), nodeLS);

    attempt_decompose_mesh();

    // The exact volumes of the phases of the four planes alone, without the pocket.  With it, they
    // would be 0.1247116700965180, 0.1169529130557613, 0.1247116700965180, 0.1296386568770508 and
    // 0.003985089874151927.
    const std::array<double, 5> volumesWithoutPocket{
        0.1256761141829901, 0.1181866340764859, 0.1256761141829901, 0.1304611375575339, 0.};
    for (unsigned phase = 0; phase < 5; ++phase)
    {
      const stk::mesh::Selector phaseSelector =
          get_aux_meta().get_part("block_1_P" + std::to_string(phase)) &
          get_aux_meta().active_part();
      const double volume =
          compute_volume_or_surface_area(mMesh, stk::topology::ELEMENT_RANK, phaseSelector);
      EXPECT_NEAR(volumesWithoutPocket[phase], volume, 1.e-12) << "phase " << phase;
    }
    EXPECT_EQ(0u, cdmesh->num_fake_crossings_cut());
  }
};

TEST_F(HiddenPocketTet4LSPerPhaseFixture, onlyCutting_pocketLeftToThePhasesAroundIt)
{
  if (stk::parallel_machine_size(mComm) > 1) return;
  decompose_and_expect_pocket_left_to_the_phases_around_it();
}

class TwoRightTrisOn1Or2Procs3LSPerPhaseDecompositionFixture : public DecompositionFixture<TwoRightTrisSharingDiagonal, LSPerPhasePolicy, 3>
{
public:
TwoRightTrisOn1Or2Procs3LSPerPhaseDecompositionFixture()
{
  this->build_mesh_from_spec_in_blocks(meshSpec, {1,2});

  setup_ls_fields();
}
};

TEST_F(TwoRightTrisOn1Or2Procs3LSPerPhaseDecompositionFixture, Random_TwoTri3_InternalSideset_Snap)
{
  if (stk::parallel_machine_size(mComm) > 2) return;

  cdfem_support().set_cdfem_edge_degeneracy_handling(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);

  std::mt19937 mt(std::mt19937::default_seed + stk::parallel_machine_rank(mComm));

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    MeshClone::stash_or_restore_mesh(mMesh, 0); // restore original uncut mesh
    cdmesh = std::make_unique<CDMesh>(mMesh);   // new krino_mesh each time

    randomize_levelset_fields_and_parallel_sync_fields(mMesh, get_coordinates_field(), levelset_fields(), mt);

    attempt_decompose_mesh();

    check_mesh_consistency();

    check_nonfatal_error("Random_TwoTri3_InternalSideset_Snap_iter", i);

    cdmesh = std::make_unique<CDMesh>(mMesh);
  }
}

typedef CompleteDecompositionFixture<SimpleStkFixture3d, LSPerInterfacePolicy, 3>
    CDMeshTests3DLSPerInterface;
TEST_F(CDMeshTests3DLSPerInterface, Random_OneTet4)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  if (parallel_size > 2) return;

  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  aux_meta.set_assert_32bit_flag();
  aux_meta.clear_force_64bit_flag();

  // Use a large snap tolerance to make snapping more common since it is a frequent source
  // of parallel bugs
  cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(0.1));
  cdfemSupport.set_simplex_generation_method(CUT_QUADS_BY_GLOBAL_IDENTIFIER);

  const stk::topology tet4 = stk::topology::TETRAHEDRON_4;
  auto & block1_part = declare_input_block("block_1", tet4);

  register_ls_on_blocks({&block1_part});

  commit();

  build_one_tet4_mesh(*this, block1_part, parallel_rank, parallel_size);

  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part()});

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    MeshClone::stash_or_restore_mesh(mesh, 0); // restore original uncut mesh
    commit();                                  // new krino_mesh each time

    randomize_levelset_fields_and_parallel_sync_fields(mesh, coord_field, levelset_fields(), mt);

    try
    {
      decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << log.get_log() << std::endl;
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(krino_mesh->check_element_side_parts());

    if (HasNonfatalFailure())
    {
      std::cout << log.get_log() << std::endl;
      std::cout << "Failure on iteration " << i << std::endl;
      std::ostringstream fname;
      fname << "Random_TwoTet4_InternalSideset_iter_" << i << ".e";
      fixture.write_results(fname.str());
      ASSERT_TRUE(false);
    }

    krino_mesh = std::make_unique<CDMesh>(mesh);
  }
}

typedef CompleteDecompositionFixture<SimpleStkFixture3d, LSPerInterfacePolicy, 3>
    CDMeshTests3DLSPerInterface;
TEST_F(CDMeshTests3DLSPerInterface, OneTet4_CutBasedOnNearestEdgeCut)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  if (parallel_size > 1) return;

  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  aux_meta.set_assert_32bit_flag();
  aux_meta.clear_force_64bit_flag();

  // Use a large snap tolerance to make snapping more common since it is a frequent source
  // of parallel bugs
  cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(0.001));
  cdfemSupport.set_simplex_generation_method(CUT_QUADS_BY_NEAREST_EDGE_CUT);

  const stk::topology tet4 = stk::topology::TETRAHEDRON_4;
  auto & block1_part = declare_input_block("block_1", tet4);

  register_ls_on_blocks({&block1_part});

  commit();

  build_one_tet4_mesh(*this, block1_part, parallel_rank, parallel_size);

  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part()});

  const std::array<stk::mesh::Entity, 4> nodes = {{mesh.get_entity(stk::topology::NODE_RANK, 1),
      mesh.get_entity(stk::topology::NODE_RANK, 2),
      mesh.get_entity(stk::topology::NODE_RANK, 3),
      mesh.get_entity(stk::topology::NODE_RANK, 4)}};
  const auto & ls_fields = levelset_fields();
  auto lsData = ls_fields[0].isovar.data<double, stk::mesh::ReadWrite>();
  lsData.entity_values(nodes[0])() = -1;
  lsData.entity_values(nodes[1])() = 1.;
  lsData.entity_values(nodes[2])() = 2.;
  lsData.entity_values(nodes[3])() = 3.;

  commit();
  decompose_mesh();

  EXPECT_TRUE(check_induced_parts(mesh));
  EXPECT_TRUE(check_face_and_edge_ownership(mesh));
  EXPECT_TRUE(check_face_and_edge_relations(mesh));
  EXPECT_TRUE(check_shared_entity_nodes(mesh));
  EXPECT_TRUE(krino_mesh->check_element_side_parts());

  EXPECT_EQ(1u + 1u, mesh.num_elements(nodes[0]));
  EXPECT_EQ(1u + 1u, mesh.num_elements(nodes[1]));
  EXPECT_EQ(2u + 1u, mesh.num_elements(nodes[2]));
  EXPECT_EQ(3u + 1u, mesh.num_elements(nodes[3]));

  // regression test
  const ScaledJacobianQualityMetric qualityMetric;
  const double quality = compute_mesh_quality(mesh, krino_mesh->get_active_part(), cdfemSupport.get_coords_field(), qualityMetric);
  const double goldQuality = 0.21;
  EXPECT_GT(quality, goldQuality);
}

typedef CompleteDecompositionFixture<SimpleStkFixture3d, LSPerPhasePolicy, 3>
    CDMeshTests3DLSPerPhase;
// Random level sets on two tets with an internal sideset, only cutting, with a large edge
// tolerance.
static void
decompose_random_levelsets_on_two_tet4_with_internal_sideset(CDMeshTests3DLSPerPhase & test)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  if (parallel_size > 2) return;

  stk::mesh::BulkData & mesh = test.fixture.bulk_data();
  stk::mesh::MetaData & meta = test.fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  // Use a large snap tolerance to make snapping more common since it is a frequent source
  // of parallel bugs
  test.cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(0.1));
  test.cdfemSupport.set_simplex_generation_method(CUT_QUADS_BY_GLOBAL_IDENTIFIER);

  const stk::topology tet4 = stk::topology::TETRAHEDRON_4;
  auto & block1_part = test.declare_input_block("block_1", tet4);
  auto & block2_part = test.declare_input_block("block_2", tet4);
  auto & surface_part = test.declare_input_surface("surface_1",
      tet4.side_topology(),
      {block1_part.mesh_meta_data_ordinal(), block2_part.mesh_meta_data_ordinal()});

  test.register_ls_on_blocks({&block1_part, &block2_part});

  test.commit();

  build_two_tet4_mesh_np2(
      test, block1_part, block2_part, surface_part, parallel_rank, parallel_size);

  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part()});

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    randomize_levelset_fields_and_parallel_sync_fields(
        mesh, test.coord_field, test.levelset_fields(), mt);

    try
    {
      test.decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << test.log.get_log() << std::endl;
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(test.krino_mesh->check_element_side_parts());

    if (::testing::Test::HasNonfatalFailure())
    {
      std::cout << "Failure on iteration " << i << std::endl;
      std::ostringstream fname;
      fname << "Random_TwoTet4_InternalSideset_iter_" << i << ".e";
      test.fixture.write_results(fname.str());
      ASSERT_TRUE(false);
    }

    test.krino_mesh = std::make_unique<CDMesh>(mesh);
  }
}

TEST_F(CDMeshTests3DLSPerPhase, Random_TwoTet4_InternalSideset)
{
  decompose_random_levelsets_on_two_tet4_with_internal_sideset(*this);
}

// With the sharp features cut first.  The planes of a cut element, fit to crossings moved onto
// nodes within the large edge tolerance, need not meet at their sharp edges: a leaf no interface
// crosses, whose phase is evaluated, can be where no phase is on the right side of every plane.
TEST_F(CDMeshTests3DLSPerPhase, Random_TwoTet4_InternalSideset_SharpFeaturesFirst)
{
  cdfemSupport.set_cut_sharp_features_before_surfaces(true);
  decompose_random_levelsets_on_two_tet4_with_internal_sideset(*this);
}

TEST_F(CDMeshTests3DLSPerPhase, Random_TwoTet4_InternalSideset_Snap)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  if (parallel_size > 2) return;

  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  cdfemSupport.set_cdfem_edge_degeneracy_handling(
      SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);

  const stk::topology tet4 = stk::topology::TETRAHEDRON_4;
  auto & block1_part = declare_input_block("block_1", tet4);
  auto & block2_part = declare_input_block("block_2", tet4);
  auto & surface_part = declare_input_surface("surface_1",
      tet4.side_topology(),
      {block1_part.mesh_meta_data_ordinal(), block2_part.mesh_meta_data_ordinal()});

  register_ls_on_blocks({&block1_part, &block2_part});

  commit();

  build_two_tet4_mesh_np2(
      *this, block1_part, block2_part, surface_part, parallel_rank, parallel_size);

  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part()});

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);

  for (int i = 0; i < num_random_test_cases(1000, 5000); ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    MeshClone::stash_or_restore_mesh(mesh, 0); // restore original uncut mesh
    commit();                                  // new krino_mesh each time

    randomize_levelset_fields_and_parallel_sync_fields(mesh, coord_field, levelset_fields(), mt);

    try
    {
      decompose_mesh();
    }
    catch (const std::exception & exception)
    {
      std::cout << log.get_log() << std::endl;
      std::cout << "Decomposing mesh failed with exception:\n";
      std::cout << exception.what() << "\n";
      ASSERT_TRUE(false);
    }

    EXPECT_TRUE(check_induced_parts(mesh));
    EXPECT_TRUE(check_face_and_edge_ownership(mesh));
    EXPECT_TRUE(check_face_and_edge_relations(mesh));
    EXPECT_TRUE(check_shared_entity_nodes(mesh));
    EXPECT_TRUE(krino_mesh->check_element_side_parts());

    if (HasNonfatalFailure())
    {
      std::cout << "Failure on iteration " << i << std::endl;
      std::ostringstream fname;
      fname << "Random_TwoTet4_InternalSideset_iter_" << i << ".e";
      fixture.write_results(fname.str());
      ASSERT_TRUE(false);
    }

    krino_mesh = std::make_unique<CDMesh>(mesh);
  }
}

TEST_F(CDMeshTests3DLSPerPhase, RestoreAfterFailedStep)
{
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);

  if (parallel_size > 2) return;

  stk::mesh::BulkData & mesh = fixture.bulk_data();
  stk::mesh::MetaData & meta = fixture.meta_data();
  AuxMetaData & aux_meta = AuxMetaData::get(meta);

  // Use a large snap tolerance to make snapping more common since it is a frequent source
  // of parallel bugs
  cdfemSupport.set_capture_tolerance(CaptureTolerance::relative(0.1));
  cdfemSupport.set_simplex_generation_method(CUT_QUADS_BY_GLOBAL_IDENTIFIER);

  const stk::topology tet4 = stk::topology::TETRAHEDRON_4;
  auto & block1_part = declare_input_block("block_1", tet4);
  auto & block2_part = declare_input_block("block_2", tet4);
  auto & surface_part = declare_input_surface("surface_1",
      tet4.side_topology(),
      {block1_part.mesh_meta_data_ordinal(), block2_part.mesh_meta_data_ordinal()});

  register_ls_on_blocks({&block1_part, &block2_part});

  commit();

  build_two_tet4_mesh_np2(
      *this, block1_part, block2_part, surface_part, parallel_rank, parallel_size);

  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&aux_meta.exposed_boundary_part()});

  const auto & ls_fields = levelset_fields();
  std::vector<const stk::mesh::FieldBase *> sync_fields = {&coord_field.field()};
  for (auto && ls_field : ls_fields)
    sync_fields.push_back(&ls_field.isovar.field());

  std::mt19937 mt(std::mt19937::default_seed + parallel_rank);
  for (int i = 0; i < 100; ++i)
  {
    if (i % 1000 == 0) std::cout << "Testing random configuration " << i << std::endl;

    // We want to test restoring the mesh after failed time steps for a variety of
    // random decompositions:
    // 1) Do a random decomposition and stash the mesh to act like a successful time
    //    step.
    // 2) Do a second random decomposition to simulate the changes of a time step that
    //    will fail.
    // 3) Restore the mesh to the stashed mesh, and rebuild the CDMesh, confirm that
    //    does not fail.

    auto randomize_all_fields = [&]()
    {
      for (auto && ls_field : ls_fields)
      {
        randomize_ls_field(mesh, ls_field.isovar, mt);
      }
      stk::mesh::communicate_field_data(mesh, sync_fields);
    };

    auto run_decomp = [&]()
    {
      try
      {
        decompose_mesh();
      }
      catch (const std::exception & exception)
      {
        std::cout << log.get_log() << std::endl;
        std::cout << "Decomposing mesh failed with exception:\n";
        std::cout << exception.what() << "\n";
        ASSERT_TRUE(false);
      }
    };
    // Step 1.
    randomize_all_fields();
    run_decomp();
    krino::MeshClone::stash_or_restore_mesh(mesh, i);
    krino_mesh = std::make_unique<CDMesh>(mesh);

    // Step 2.
    randomize_all_fields();
    run_decomp();
    krino::MeshClone::stash_or_restore_mesh(mesh, i);

    // Step 3.
    ASSERT_NO_THROW(krino_mesh->rebuild_after_rebalance_or_failed_step());
    krino_mesh = std::make_unique<CDMesh>(mesh);
  }
}

typedef CompleteDecompositionFixture<SimpleStkFixture3d, LSPerInterfacePolicy, 1> CDMeshTests3D;

TEST_F(CDMeshTests3D, Rebalance_with_rcb)
{
  run_rebalance_with("rcb");
}

TEST_F(CDMeshTests3D, Rebalance_with_parmetis)
{
  if (rebalance_utils::have_parmetis())
    run_rebalance_with("parmetis");
}

typedef CompleteDecompositionFixture<SimpleStkFixture3d, LSPerInterfacePolicy, 1> MeshCloneTest;
TEST_F(MeshCloneTest, FaceOwnershipAndPartChangeBetweenClones)
{
  /*
   * This test regression tests a bug where a shared face both changed parts and
   * parallel owners between calls to MeshClone::stash_or_restore_mesh(), leading to a
   * throw when copying field data to the clone mesh because the parts of the face were not
   * updated on the clone.
   */
  stk::ParallelMachine pm = MPI_COMM_WORLD;
  const int parallel_size = stk::parallel_machine_size(pm);
  const int parallel_rank = stk::parallel_machine_rank(pm);
  stk::mesh::BulkData & mesh = fixture.bulk_data();

  if (parallel_size != 2) return;

  const stk::topology tet4 = stk::topology::TETRAHEDRON_4;
  auto & block1_part = declare_input_block("block_1", tet4);
  auto & block2_part = declare_input_block("block_2", tet4);
  auto & surface_1_part = declare_input_surface("surface_1",
      tet4.side_topology(),
      {block1_part.mesh_meta_data_ordinal(), block2_part.mesh_meta_data_ordinal()});
  auto & surface_2_part = declare_input_surface("surface_2",
      tet4.side_topology(),
      {block1_part.mesh_meta_data_ordinal(), block2_part.mesh_meta_data_ordinal()});

  auto & aux_meta = AuxMetaData::get(fixture.meta_data());
  aux_meta.register_field(
      "side_field", FieldType::REAL, stk::topology::FACE_RANK, 1u, 1u, surface_1_part);

  commit();

  build_two_tet4_mesh_np2(
      *this, block1_part, block2_part, surface_1_part, parallel_rank, parallel_size);

  // Stash the initial mesh.
  ASSERT_NO_THROW(MeshClone::stash_or_restore_mesh(mesh, 0));

  // Change the parallel owner of the shared face, then change its surface part from surface_1 to
  // surface_2.
  const auto side_1 = mesh.get_entity(stk::topology::FACE_RANK, 7);
  const auto current_owner = mesh.parallel_owner_rank(side_1);
  stk::mesh::EntityProcVec owner_changes;
  if (parallel_rank == current_owner)
  {
    owner_changes.emplace_back(side_1, (current_owner + 1) % 2);
  }
  mesh.change_entity_owner(owner_changes);
  ASSERT_TRUE(mesh.is_valid(side_1));
  const auto new_owner = mesh.parallel_owner_rank(side_1);
  ASSERT_NE(new_owner, current_owner);

  mesh.modification_begin();
  if (new_owner == parallel_rank)
  {
    mesh.change_entity_parts(side_1,
        stk::mesh::ConstPartVector{&surface_2_part},
        stk::mesh::ConstPartVector{&surface_1_part});
  }
  mesh.modification_end();

  // Confirm that updating the stash mesh succeeds
  try
  {
    MeshClone::stash_or_restore_mesh(mesh, 1);
  }
  catch (const std::exception & exception)
  {
    std::cout << "Decomposing mesh failed with exception:\n";
    std::cout << exception.what() << "\n";
    ASSERT_TRUE(false);
  }

  // Change the shared face part back to surface_1, then restore from the stash and
  // confirm that the parts of the face are correct.
  mesh.modification_begin();
  if (new_owner == parallel_rank)
  {
    mesh.change_entity_parts(side_1,
        stk::mesh::ConstPartVector{&surface_1_part},
        stk::mesh::ConstPartVector{&surface_2_part});
  }
  mesh.modification_end();
  ASSERT_TRUE(mesh.bucket(side_1).member(surface_1_part));
  MeshClone::stash_or_restore_mesh(mesh, 1);
  const auto side_1_new = mesh.get_entity(stk::topology::FACE_RANK, 7);
  EXPECT_TRUE(mesh.bucket(side_1_new).member(surface_2_part));
  EXPECT_FALSE(mesh.bucket(side_1_new).member(surface_1_part));
}

class CDMeshTestsStackofSixRightTrisLSPerPhase : public DecompositionFixture<StackofSixRightTris, LSPerPhasePolicy, 2>
{
public:
CDMeshTestsStackofSixRightTrisLSPerPhase()
{
  set_valid_proc_sizes_for_test({1});
  this->build_mesh_from_spec(meshSpec);

  setup_ls_fields();
}

void test_element_has_phase_set(const InterfaceGeometry & interfaceGeometry, const stk::mesh::Entity elem, const int goldElemPhase)
{
  const auto iter = interfaceGeometry.get_phase_for_uncut_elements().find(elem);
  ASSERT_FALSE(iter == interfaceGeometry.get_phase_for_uncut_elements().end());
  EXPECT_EQ(goldElemPhase, iter->second);
}

};

TEST_F(CDMeshTestsStackofSixRightTrisLSPerPhase, snapAndCutLSPerPhase_CheckUncutElementPhase)
{
  if (stk::parallel_machine_size(mComm) > 1) return;

  cdfem_support().set_capture_tolerance(CaptureTolerance::relative(0.1));
  cdfem_support().set_cdfem_edge_degeneracy_handling(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);

  const double eps = 0.001;
  const std::vector<std::vector<double>> nodeLs{
    { -1., 0.},
    { -1., 0.},
    { eps, 0.},
    { eps, 0.},
    { -1., 0.},
    { -1., 0.},
    { eps, 0.},
    { eps, 0.}
  };

  set_level_sets(mMesh, levelset_fields(),
      get_assigned_node_global_ids(),
      nodeLs);

  std::unique_ptr<InterfaceGeometry> interfaceGeometry = create_levelset_geometry(mMesh.mesh_meta_data().spatial_dimension(), get_aux_meta().active_part(), cdfem_support(), Phase_Support::get(mMesh.mesh_meta_data()), levelset_fields());
  cdmesh->decompose_mesh(*interfaceGeometry, -1);

  test_element_has_phase_set(*interfaceGeometry, get_assigned_element_for_index(2), 1);
  test_element_has_phase_set(*interfaceGeometry, get_assigned_element_for_index(3), 1);
}

template <typename MESHSPEC>
class ElementTouchingInterfaceFromBelowFixture
    : public DecompositionFixture<MESHSPEC, LSPerInterfacePolicy, 1>
{
public:
  using DecompositionFixture<MESHSPEC, LSPerInterfacePolicy, 1>::mMesh;
  using DecompositionFixture<MESHSPEC, LSPerInterfacePolicy, 1>::cdmesh;
  using DecompositionFixture<MESHSPEC, LSPerInterfacePolicy, 1>::meshSpec;

  ElementTouchingInterfaceFromBelowFixture()
  {
    // Element 0 on its own processor in parallel, so the nodes it shares with its neighbors are
    // shared nodes.
    const size_t numElements = meshSpec.allElementConn.size();
    std::vector<int> elementOwnersOn2Procs(numElements, 1);
    elementOwnersOn2Procs[0] = 0;
    this->set_valid_proc_sizes_for_test({1, 2});
    this->build_mesh_from_spec(meshSpec, {{2, elementOwnersOn2Procs}});

    this->setup_ls_fields();

    // Along the edges of its neighbors, the base nodes of element 0 are within the edge tolerance
    // of the interface and snap to it, so every node of element 0 captures the interface.
    this->cdfem_support().set_cdfem_edge_degeneracy_handling(SNAP_TO_NODE);
    this->cdfem_support().set_capture_tolerance(CaptureTolerance::relative(0.05));
  }

  double signed_distance_to_interface(const stk::mesh::Entity node) const
  {
    const unsigned dim = mMesh.mesh_meta_data().spatial_dimension();
    const double * coords = static_cast<const double *>(
        stk::mesh::field_data(*mMesh.mesh_meta_data().coordinate_field(), node));
    return coords[dim - 1];
  }

  void set_level_set_to_signed_distance_to_interface()
  {
    for (size_t n = 0; n < meshSpec.nodeLocs.size(); ++n)
      if (this->is_node_present_on_proc(n))
        this->node_ls_field(this->get_node(n)) = signed_distance_to_interface(this->get_node(n));
  }

  void expect_every_element_on_side_of_interface_given_by_its_nodes()
  {
    const Phase_Support & phaseSupport = Phase_Support::get(mMesh.mesh_meta_data());
    const Surface_Identifier surfaceIdentifier = this->levelset_fields()[0].identifier;
    for (auto && bucketPtr : mMesh.get_buckets(stk::topology::ELEMENT_RANK,
             cdmesh->get_active_part() & mMesh.mesh_meta_data().locally_owned_part()))
    {
      for (auto && elem : *bucketPtr)
      {
        double minDist = std::numeric_limits<double>::max();
        double maxDist = std::numeric_limits<double>::lowest();
        for (auto && node : StkMeshEntities{mMesh.begin_nodes(elem), mMesh.end_nodes(elem)})
        {
          minDist = std::min(minDist, signed_distance_to_interface(node));
          maxDist = std::max(maxDist, signed_distance_to_interface(node));
        }
        const PhaseTag elemPhase = determine_phase_for_entity(mMesh, elem, phaseSupport);
        if (maxDist <= 0.)
        {
          EXPECT_TRUE(elemPhase.contain(surfaceIdentifier, -1))
              << "Element " << mMesh.identifier(elem)
              << " lies on the negative side of the interface but has phase " << elemPhase;
        }
        if (minDist >= 0.)
        {
          EXPECT_TRUE(elemPhase.contain(surfaceIdentifier, +1))
              << "Element " << mMesh.identifier(elem)
              << " lies on the positive side of the interface but has phase " << elemPhase;
        }
      }
    }
  }

  void decompose_with_plane_and_expect_elements_on_correct_side()
  {
    const unsigned dim = mMesh.mesh_meta_data().spatial_dimension();
    const stk::math::Vector3d normal =
        (dim == 2) ? stk::math::Vector3d(0., 1., 0.) : stk::math::Vector3d(0., 0., 1.);
    const Plane plane(normal, 0.);
    const AnalyticSurfaceInterfaceGeometry interfaceGeometry(
        {this->levelset_fields()[0].identifier},
        {&plane},
        cdmesh->get_active_part(),
        this->cdfem_support(),
        Phase_Support::get(mMesh.mesh_meta_data()));
    cdmesh->decompose_mesh(interfaceGeometry, -1);

    this->check_mesh_consistency();
    expect_every_element_on_side_of_interface_given_by_its_nodes();
  }

  void decompose_with_level_set_and_expect_elements_on_correct_side()
  {
    set_level_set_to_signed_distance_to_interface();
    this->attempt_decompose_mesh();

    this->check_mesh_consistency();
    expect_every_element_on_side_of_interface_given_by_its_nodes();
  }
};

typedef ElementTouchingInterfaceFromBelowFixture<TetTouchingPlaneFromBelowWithNeighborsAbove>
    CDMeshTestsTetTouchingPlaneFromBelow;
TEST_F(CDMeshTestsTetTouchingPlaneFromBelow,
    levelSet_elementWithEveryNodeSnappedToInterfaceStaysOnSideGivenByGeometry)
{
  if (!is_valid_proc_size_for_test()) return;
  decompose_with_level_set_and_expect_elements_on_correct_side();
}

TEST_F(CDMeshTestsTetTouchingPlaneFromBelow,
    analyticPlane_elementWithEveryNodeSnappedToInterfaceStaysOnSideGivenByGeometry)
{
  if (!is_valid_proc_size_for_test()) return;
  decompose_with_plane_and_expect_elements_on_correct_side();
}

typedef ElementTouchingInterfaceFromBelowFixture<TriTouchingLineFromBelowWithNeighborsAbove>
    CDMeshTestsTriTouchingLineFromBelow;
TEST_F(CDMeshTestsTriTouchingLineFromBelow,
    levelSet_elementWithEveryNodeSnappedToInterfaceStaysOnSideGivenByGeometry)
{
  if (!is_valid_proc_size_for_test()) return;
  decompose_with_level_set_and_expect_elements_on_correct_side();
}

TEST_F(CDMeshTestsTriTouchingLineFromBelow,
    analyticPlane_elementWithEveryNodeSnappedToInterfaceStaysOnSideGivenByGeometry)
{
  if (!is_valid_proc_size_for_test()) return;
  decompose_with_plane_and_expect_elements_on_correct_side();
}

// Decomposes the bounding box mesh with the planar level set x-0.4, then redistances every node
// using the facets set_interface_conforming_facets makes from the interface sides, as
// LevelSet::interface_conforming_redistance does.  The distance to the plane is exact.
static void expect_interface_conforming_redistance_of_plane_to_be_exact(BoundingBoxMesh & bboxMesh,
    const FieldRef coordsField,
    const FieldRef lsField,
    const Surface_Identifier lsIdentifier,
    const std::function<void()> & decompose)
{
  stk::mesh::MetaData & meta = bboxMesh.meta_data();
  AuxMetaData & auxMeta = AuxMetaData::get(meta);
  const unsigned dim = meta.spatial_dimension();
  bboxMesh.set_domain(BoundingBoxMesh::BoundingBoxType(stk::math::Vector3d::ZERO,
                          stk::math::Vector3d(1., 1., (dim == 3) ? 1. : 0.)),
      0.25);
  bboxMesh.populate_mesh();
  stk::mesh::BulkData & mesh = bboxMesh.bulk_data();
  stk::mesh::create_exposed_block_boundary_sides(
      mesh, meta.universal_part(), {&auxMeta.exposed_boundary_part(), &auxMeta.active_part()});

  const double planeX = 0.4;
  auto set_levelset = [&](const double scale)
  {
    auto coordsData = coordsField.data<double>();
    auto lsData = lsField.data<double, stk::mesh::ReadWrite>();
    for (auto * bucket :
        mesh.get_buckets(stk::topology::NODE_RANK, stk::mesh::selectField(lsField)))
      for (auto node : *bucket)
        lsData.entity_values(node)() = scale * (coordsData.entity_values(node)(0_comp) - planeX);
  };
  set_levelset(1.);
  decompose();

  const Phase_Support & phaseSupport = Phase_Support::get(meta);
  MeshFacetedSurface facets(mesh.parallel(), dim, std::vector<stk::math::Vector3d>{});
  set_interface_conforming_facets(mesh,
      phaseSupport.get_negative_levelset_interface_selector(lsIdentifier),
      phaseSupport.get_negative_levelset_block_selector(lsIdentifier),
      auxMeta.active_part(),
      coordsField,
      facets);
  size_t numFacets = facets.num_owned_facets(), globalNumFacets = 0;
  stk::all_reduce_sum(mesh.parallel(), &numFacets, &globalNumFacets, 1);
  EXPECT_LT(0u, globalNumFacets);
  EXPECT_TRUE(facets.facet_mesh().has_shared_vertices()); // connected: the vertices are the nodes

  // A level set with the right signs but the wrong distances, for the redistance to correct.
  set_levelset(3.);
  std::vector<stk::mesh::Entity> nodes;
  stk::mesh::get_selected_entities(auxMeta.active_part() & stk::mesh::selectField(lsField) &
          (meta.locally_owned_part() | meta.globally_shared_part()),
      mesh.buckets(stk::topology::NODE_RANK),
      nodes);
  const ClosestPointRedistance redistance(mesh, coordsField, lsField);
  redistance.redistance_given_nodes_using_facets(facets, nodes, 0., false, 0.);

  auto coordsData = coordsField.data<double>();
  auto lsData = lsField.data<double>();
  for (auto node : nodes)
  {
    const double x = coordsData.entity_values(node)(0_comp);
    EXPECT_NEAR(x - planeX, lsData.entity_values(node)(), 1.e-12)
        << "node " << mesh.identifier(node) << " at x=" << x;
  }
}

TEST_F(CDMeshTestsBboxMesh2D, planarLevelSet_interfaceConformingRedistanceIsExact)
{
  if (stk::parallel_machine_size(MPI_COMM_WORLD) > 4) return;
  register_ls_on_blocks({&AuxMetaData::get(fixture.meta_data()).get_part("block_1")});
  expect_interface_conforming_redistance_of_plane_to_be_exact(fixture,
      coord_field,
      get_ls_field(),
      levelset_fields()[0].identifier,
      [&]()
      {
        commit();
        decompose_mesh();
      });
}

TEST_F(CDMeshTestsBboxMesh3D, planarLevelSet_interfaceConformingRedistanceIsExact)
{
  if (stk::parallel_machine_size(MPI_COMM_WORLD) > 4) return;
  register_ls_on_blocks({&AuxMetaData::get(fixture.meta_data()).get_part("block_1")});
  expect_interface_conforming_redistance_of_plane_to_be_exact(fixture,
      coord_field,
      get_ls_field(),
      levelset_fields()[0].identifier,
      [&]()
      {
        commit();
        decompose_mesh();
      });
}

} // namespace krino
