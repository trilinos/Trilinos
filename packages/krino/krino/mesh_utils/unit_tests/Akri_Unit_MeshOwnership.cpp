// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <array>
#include <vector>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/CreateEdges.hpp>
#include <stk_mesh/base/GetEntities.hpp>
#include <stk_mesh/base/SkinBoundary.hpp>

#include <Akri_MeshOwnership.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_StkMeshFixture.hpp>

namespace krino {

// TwoRightTets with all their faces and edges: tet 0 in block_1 on processor 0 and tet 1 in block_2 on
// processor 1, sharing the face of nodes 0, 2, 4.  So the shared face and its 3 edges start owned by
// processor 0, which only has the unselected tet 0 when block_2 is selected.
class FixFaceAndEdgeOwnershipForSelectedElements : public StkMeshTetFixture
{
protected:
  explicit FixFaceAndEdgeOwnershipForSelectedElements(const stk::mesh::BulkData::AutomaticAuraOption auraOption)
  {
    set_valid_proc_sizes_for_test({2});
    mMesh.set_automatic_aura_option(auraOption);
    build_mesh_from_spec_in_blocks(meshSpec, {1, 2}, {{2, {0, 1}}});
    if (is_valid_proc_size_for_test())
    {
      stk::mesh::create_all_sides(mMesh, mMesh.mesh_meta_data().universal_part());
      stk::mesh::create_edges(mMesh);
    }
  }

  const stk::mesh::Part & block_2() const { return *mMesh.mesh_meta_data().get_part("block_2"); }

  // Whether the face or edge is of tet 1: it does not have node 1, which only tet 0 has.
  bool is_entity_of_tet_1(const stk::mesh::Entity entity) const
  {
    const stk::mesh::EntityId idOfNodeOnlyInTet0 = get_assigned_node_global_ids()[1];
    for (auto node : StkMeshEntities{mMesh.begin_nodes(entity), mMesh.end_nodes(entity)})
      if (mMesh.identifier(node) == idOfNodeOnlyInTet0)
        return false;
    return true;
  }

  // Every face and edge on this processor is owned by processor 1 if it is of tet 1, otherwise by
  // processor 0.
  void expect_faces_and_edges_of_tet_1_owned_by_processor_1()
  {
    for (auto rank : {stk::topology::EDGE_RANK, stk::topology::FACE_RANK})
    {
      std::vector<stk::mesh::Entity> entities;
      stk::mesh::get_entities(mMesh, rank, entities);
      for (auto entity : entities)
        EXPECT_EQ(is_entity_of_tet_1(entity) ? 1 : 0, mMesh.parallel_owner_rank(entity)) << mMesh.entity_key(entity);
    }
  }

  void test_shared_face_and_edges_move_to_processor_of_selected_element()
  {
    std::vector<stk::mesh::Entity> sharedFaces;
    std::vector<stk::mesh::Entity> sharedEdges;
    stk::mesh::get_entities(mMesh, stk::topology::FACE_RANK, mMesh.mesh_meta_data().globally_shared_part(), sharedFaces);
    stk::mesh::get_entities(mMesh, stk::topology::EDGE_RANK, mMesh.mesh_meta_data().globally_shared_part(), sharedEdges);
    ASSERT_EQ(1u, sharedFaces.size());
    ASSERT_EQ(3u, sharedEdges.size());
    sharedEdges.push_back(sharedFaces[0]);
    for (auto entity : sharedEdges)
      ASSERT_EQ(0, mMesh.parallel_owner_rank(entity));

    EXPECT_TRUE(fix_face_and_edge_ownership_to_assure_selected_owned_element(mMesh, block_2()));
    expect_faces_and_edges_of_tet_1_owned_by_processor_1();

    EXPECT_FALSE(fix_face_and_edge_ownership_to_assure_selected_owned_element(mMesh, block_2()));
  }

  // The nodes of the selected tet 1 move to processor 1.  Node 1, only of the unselected tet 0, has no
  // selected element on any processor, so it stays on processor 0.
  void test_nodes_of_selected_element_move_to_its_processor_and_the_others_stay()
  {
    EXPECT_TRUE(fix_node_ownership_to_assure_selected_owned_element(mMesh, block_2()));

    const stk::mesh::EntityId idOfNodeOnlyInTet0 = get_assigned_node_global_ids()[1];
    std::vector<stk::mesh::Entity> nodes;
    stk::mesh::get_entities(mMesh, stk::topology::NODE_RANK, nodes);
    for (auto node : nodes)
      EXPECT_EQ(mMesh.identifier(node) == idOfNodeOnlyInTet0 ? 0 : 1, mMesh.parallel_owner_rank(node)) << mMesh.entity_key(node);

    EXPECT_FALSE(fix_node_ownership_to_assure_selected_owned_element(mMesh, block_2()));
  }

  TwoRightTets meshSpec;
};

class FixFaceAndEdgeOwnershipForSelectedElementsWithAura : public FixFaceAndEdgeOwnershipForSelectedElements
{
protected:
  FixFaceAndEdgeOwnershipForSelectedElementsWithAura() : FixFaceAndEdgeOwnershipForSelectedElements(stk::mesh::BulkData::AUTO_AURA) {}
};

class FixFaceAndEdgeOwnershipForSelectedElementsWithoutAura : public FixFaceAndEdgeOwnershipForSelectedElements
{
protected:
  FixFaceAndEdgeOwnershipForSelectedElementsWithoutAura() : FixFaceAndEdgeOwnershipForSelectedElements(stk::mesh::BulkData::NO_AUTO_AURA) {}
};

TEST_F(FixFaceAndEdgeOwnershipForSelectedElementsWithAura, sharedFaceAndEdgesOwnedByProcessorWithOnlyUnselectedElement_moveToProcessorOfSelectedElement)
{
  if (!is_valid_proc_size_for_test()) return;
  test_shared_face_and_edges_move_to_processor_of_selected_element();
}

TEST_F(FixFaceAndEdgeOwnershipForSelectedElementsWithoutAura, sharedFaceAndEdgesOwnedByProcessorWithOnlyUnselectedElement_moveToProcessorOfSelectedElement)
{
  if (!is_valid_proc_size_for_test()) return;
  test_shared_face_and_edges_move_to_processor_of_selected_element();
}

TEST_F(FixFaceAndEdgeOwnershipForSelectedElementsWithAura, nodeOwnership_nodesOfSelectedElementMoveAndNodeWithoutSelectedElementStays)
{
  if (!is_valid_proc_size_for_test()) return;
  test_nodes_of_selected_element_move_to_its_processor_and_the_others_stay();
}

TEST_F(FixFaceAndEdgeOwnershipForSelectedElementsWithoutAura, nodeOwnership_nodesOfSelectedElementMoveAndNodeWithoutSelectedElementStays)
{
  if (!is_valid_proc_size_for_test()) return;
  test_nodes_of_selected_element_move_to_its_processor_and_the_others_stay();
}

// Two tets with the same nodes.
struct CoincidentRightTets
{
  static constexpr stk::topology::topology_t TOPOLOGY = stk::topology::TETRAHEDRON_4;
  std::vector<stk::math::Vector3d> nodeLocs{{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
  std::vector<std::array<unsigned, 4>> allElementConn{{{0, 1, 2, 3}}, {{0, 1, 2, 3}}};
};

class FixCoincidentElementOwnership : public StkMeshTetFixture
{
protected:
  FixCoincidentElementOwnership()
  {
    set_valid_proc_sizes_for_test({2});
    mMesh.set_automatic_aura_option(stk::mesh::BulkData::AUTO_AURA);
    build_mesh_from_spec(meshSpec, {{2, {1, 0}}});
  }

  CoincidentRightTets meshSpec;
};

TEST_F(FixCoincidentElementOwnership, withAura_coincidentTetsOnDifferentProcessors_bothOwnedByLowestProcessor)
{
  // Tet 0 on processor 1 and tet 1 on processor 0.
  if (!is_valid_proc_size_for_test()) return;

  EXPECT_TRUE(fix_coincident_element_ownership(mMesh));
  // Processor 1 then has neither tet.
  for (unsigned elemIndex : {0u, 1u})
  {
    EXPECT_EQ(mMesh.parallel_rank() == 0, is_element_present_on_proc(elemIndex));
    if (is_element_present_on_proc(elemIndex))
    {
      EXPECT_EQ(0, mMesh.parallel_owner_rank(get_assigned_element_for_index(elemIndex)));
    }
  }
  EXPECT_FALSE(fix_coincident_element_ownership(mMesh));
}

}
