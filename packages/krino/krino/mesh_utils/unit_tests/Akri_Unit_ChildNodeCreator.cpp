// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_ChildNodeCreator.hpp>
#include <Akri_EntityIdPool.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_StkMeshFixture.hpp>

#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/EntityKey.hpp>
#include <stk_mesh/base/Field.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/Parallel.hpp>
#include <gtest/gtest.h>

#include <array>
#include <set>
#include <utility>
#include <vector>

namespace krino
{

// TwoRightTets shares nodes 0, 2 and 4 between the two tets, so distributing
// tet 1 to proc 0 and tet 2 to proc 1 makes those nodes shared. Child nodes
// whose parents are shared must be created consistently on both procs.
class TwoTetChildNodeCreation : public StkMeshTetFixture
{
protected:
  TwoTetChildNodeCreation()
  {
    set_valid_proc_sizes_for_test({1, 2});
    if (is_valid_proc_size_for_test())
    {
      TwoRightTets meshSpec;
      // Put both tets on proc 0 in serial; split one tet per proc at np2 so the
      // nodes shared by both tets (0, 2, 4) become parallel-shared nodes.
      const std::vector<int> procOwners = (parallel_size() == 1) ? std::vector<int>{0, 0} : std::vector<int>{0, 1};
      StkMeshTetFixture::build_mesh(meshSpec.nodeLocs, meshSpec.allElementConn, {1, 1}, procOwners);
    }
  }

  // Mirrors the id-generation lambda used by the production NodeRefiner caller.
  GenerateNewEntityIdsFunction make_id_generator()
  {
    stk::mesh::BulkData & mesh = get_mesh();
    return [&mesh](stk::topology::rank_t rank, size_t numIdsNeeded, std::vector<stk::mesh::EntityId> & ids)
    {
      EntityIdPool::generate_new_ids(mesh, rank, numIdsNeeded, ids, false, false);
    };
  }
};

//--------------------------------------------------------------------------
// A single child-node request creates one valid node with a fresh id that is
// distinct from its parents.
//--------------------------------------------------------------------------
TEST_F(TwoTetChildNodeCreation, singleRequest_createsValidChildNodeWithFreshId)
{
  if (!is_valid_proc_size_for_test())
    return;

  stk::mesh::BulkData & mesh = get_mesh();

  // Nodes 0 and 2 are shared by both tets (present on every proc that owns a tet).
  std::array<stk::mesh::Entity, 2> parents{ get_assigned_node_for_index(0), get_assigned_node_for_index(2) };
  ASSERT_TRUE(mesh.is_valid(parents[0]));
  ASSERT_TRUE(mesh.is_valid(parents[1]));
  const stk::mesh::EntityId parentId0 = mesh.identifier(parents[0]);
  const stk::mesh::EntityId parentId1 = mesh.identifier(parents[1]);

  stk::mesh::Entity childNode;
  std::vector<ChildNodeRequest> requests;
  requests.emplace_back(std::vector<stk::mesh::Entity*>{&parents[0], &parents[1]}, &childNode);

  auto generate_new_ids = make_id_generator();

  mesh.modification_begin();
  batch_create_child_nodes(mesh, requests, {}, generate_new_ids);
  mesh.modification_end();

  ASSERT_TRUE(mesh.is_valid(childNode));
  const stk::mesh::EntityId childId = mesh.identifier(childNode);
  EXPECT_GT(childId, 0u);
  EXPECT_NE(childId, parentId0);
  EXPECT_NE(childId, parentId1);
  EXPECT_EQ(stk::topology::NODE_RANK, mesh.entity_rank(childNode));
}

//--------------------------------------------------------------------------
// Multiple requests in one batch each create a distinct node.
//--------------------------------------------------------------------------
TEST_F(TwoTetChildNodeCreation, multipleRequests_createDistinctChildNodes)
{
  if (!is_valid_proc_size_for_test())
    return;

  stk::mesh::BulkData & mesh = get_mesh();

  std::array<stk::mesh::Entity, 2> parentsA{ get_assigned_node_for_index(0), get_assigned_node_for_index(2) };
  std::array<stk::mesh::Entity, 2> parentsB{ get_assigned_node_for_index(2), get_assigned_node_for_index(4) };

  stk::mesh::Entity childA;
  stk::mesh::Entity childB;
  std::vector<ChildNodeRequest> requests;
  requests.emplace_back(std::vector<stk::mesh::Entity*>{&parentsA[0], &parentsA[1]}, &childA);
  requests.emplace_back(std::vector<stk::mesh::Entity*>{&parentsB[0], &parentsB[1]}, &childB);

  auto generate_new_ids = make_id_generator();

  mesh.modification_begin();
  batch_create_child_nodes(mesh, requests, {}, generate_new_ids);
  mesh.modification_end();

  ASSERT_TRUE(mesh.is_valid(childA));
  ASSERT_TRUE(mesh.is_valid(childB));
  EXPECT_NE(mesh.identifier(childA), mesh.identifier(childB));
}

//--------------------------------------------------------------------------
// When both parents are shared across procs, the child node must be created
// with the SAME id on every sharing proc and marked shared. This is the whole
// point of the parallel negotiation in batch_create_child_nodes.
//--------------------------------------------------------------------------
TEST_F(TwoTetChildNodeCreation, sharedParents_createConsistentSharedChildNode)
{
  if (!is_valid_proc_size_for_test())
    return;

  stk::mesh::BulkData & mesh = get_mesh();

  // Parents 0 and 2 are both shared between proc 0 and proc 1 at np2.
  std::array<stk::mesh::Entity, 2> parents{ get_assigned_node_for_index(0), get_assigned_node_for_index(2) };
  ASSERT_TRUE(mesh.is_valid(parents[0]));
  ASSERT_TRUE(mesh.is_valid(parents[1]));

  stk::mesh::Entity childNode;
  std::vector<ChildNodeRequest> requests;
  requests.emplace_back(std::vector<stk::mesh::Entity*>{&parents[0], &parents[1]}, &childNode);

  auto generate_new_ids = make_id_generator();

  mesh.modification_begin();
  batch_create_child_nodes(mesh, requests, {}, generate_new_ids);
  mesh.modification_end();

  ASSERT_TRUE(mesh.is_valid(childNode));

  // The identifier must agree across all procs (min == max).
  const uint64_t localId = mesh.identifier(childNode);
  uint64_t globalMinId = 0;
  uint64_t globalMaxId = 0;
  stk::all_reduce_min(mesh.parallel(), &localId, &globalMinId, 1);
  stk::all_reduce_max(mesh.parallel(), &localId, &globalMaxId, 1);
  EXPECT_EQ(globalMinId, globalMaxId) << "child node id must be identical on all sharing procs";
  EXPECT_EQ(localId, globalMinId);

  if (mesh.parallel_size() > 1)
  {
    EXPECT_TRUE(mesh.bucket(childNode).shared()) << "a child of shared parents must itself be shared";
  }
}


// TwoRightTets on 1 processor with 3 child nodes, which have the parent id and weight fields that the
// mesh nodes do not have:
//   the edge child of nodes 0 and 2, weights 0.25 and 0.75;
//   the face child of the edge child and node 4, weights 0.5 and 0.5 (a child of a child);
//   the interior child of nodes 0, 1, 2 and 4, weights 0.1, 0.2, 0.3 and 0.4 (the most parents).
class ChildNodeAncestry : public StkMeshTetFixture
{
protected:
  template <typename PARENTIDTYPE>
  void build()
  {
    set_valid_proc_sizes_for_test({1});
    stk::mesh::MetaData & meta = mMesh.mesh_meta_data();
    stk::mesh::Part & childNodePart = meta.declare_part("child_nodes", stk::topology::NODE_RANK);
    auto & idsField = meta.declare_field<PARENTIDTYPE>(stk::topology::NODE_RANK, "parent_ids");
    stk::mesh::put_field_on_mesh(idsField, childNodePart, 4, nullptr);
    auto & wtsField = meta.declare_field<double>(stk::topology::NODE_RANK, "parent_weights");
    stk::mesh::put_field_on_mesh(wtsField, childNodePart, 4, nullptr);
    myParentIdsField = FieldRef(idsField);
    myParentWtsField = FieldRef(wtsField);

    build_mesh_from_spec(meshSpec);
    if (!is_valid_proc_size_for_test()) return;

    mMesh.modification_begin();
    myEdgeChild = mMesh.declare_node(1, stk::mesh::PartVector{&childNodePart});
    myFaceChild = mMesh.declare_node(2, stk::mesh::PartVector{&childNodePart});
    myInteriorChild = mMesh.declare_node(3, stk::mesh::PartVector{&childNodePart});
    mMesh.modification_end();

    store(myEdgeChild, {node(0), node(2)}, {0.25, 0.75});
    store(myFaceChild, {myEdgeChild, node(4)}, {0.5, 0.5});
    store(myInteriorChild, {node(0), node(1), node(2), node(4)}, {0.1, 0.2, 0.3, 0.4});
  }

  stk::mesh::Entity node(const unsigned nodeIndex) const { return get_assigned_node_for_index(nodeIndex); }

  void store(const stk::mesh::Entity child, const std::vector<stk::mesh::Entity> & parents, const std::vector<double> & weights)
  {
    store_child_node_parent_ids_and_weights(mMesh, myParentIdsField, myParentWtsField, child, parents, weights);
  }

  std::vector<stk::mesh::EntityId> ids(const std::vector<stk::mesh::Entity> & nodes) const
  {
    std::vector<stk::mesh::EntityId> nodeIds;
    for (auto n : nodes)
      nodeIds.push_back(mMesh.identifier(n));
    return nodeIds;
  }

  void expect_stored_parents_and_weights_read_back_in_order()
  {
    using EntitiesAndWeights = std::vector<std::pair<stk::mesh::Entity, double>>;
    using IdsAndWeights = std::vector<std::pair<stk::mesh::EntityId, double>>;

    EXPECT_EQ(ids({node(0), node(2)}), get_child_node_parent_ids(mMesh, myParentIdsField, myEdgeChild));
    EXPECT_EQ((EntitiesAndWeights{{node(0), 0.25}, {node(2), 0.75}}), get_child_node_parents_and_weights(mMesh, myParentIdsField, myParentWtsField, myEdgeChild));
    EXPECT_EQ((IdsAndWeights{{mMesh.identifier(myEdgeChild), 0.5}, {mMesh.identifier(node(4)), 0.5}}),
        get_child_node_parent_ids_and_weights(mMesh, myParentIdsField, myParentWtsField, myFaceChild));
    EXPECT_EQ((EntitiesAndWeights{{node(0), 0.1}, {node(1), 0.2}, {node(2), 0.3}, {node(4), 0.4}}),
        get_child_node_parents_and_weights(mMesh, myParentIdsField, myParentWtsField, myInteriorChild));
  }

  TwoRightTets meshSpec;
  FieldRef myParentIdsField;
  FieldRef myParentWtsField;
  stk::mesh::Entity myEdgeChild;
  stk::mesh::Entity myFaceChild;
  stk::mesh::Entity myInteriorChild;
};

TEST_F(ChildNodeAncestry, uint64ParentIds_parentsAndWeightsReadBackInOrder)
{
  build<uint64_t>();
  if (!is_valid_proc_size_for_test()) return;
  expect_stored_parents_and_weights_read_back_in_order();
}

TEST_F(ChildNodeAncestry, unsignedParentIds_parentsAndWeightsReadBackInOrder)
{
  build<unsigned>();
  if (!is_valid_proc_size_for_test()) return;
  expect_stored_parents_and_weights_read_back_in_order();
}

TEST_F(ChildNodeAncestry, storingFewerParents_dropsTheOldExtraParents)
{
  build<uint64_t>();
  if (!is_valid_proc_size_for_test()) return;

  store(myInteriorChild, {node(1), node(3)}, {0.5, 0.5});
  EXPECT_EQ(ids({node(1), node(3)}), get_child_node_parent_ids(mMesh, myParentIdsField, myInteriorChild));
  EXPECT_EQ(2u, get_child_node_parents_and_weights(mMesh, myParentIdsField, myParentWtsField, myInteriorChild).size());
}

TEST_F(ChildNodeAncestry, recursivelyFillParentNodes_givesTheMeshNodesOfAllAncestors)
{
  build<uint64_t>();
  if (!is_valid_proc_size_for_test()) return;

  std::set<stk::mesh::Entity> parentNodes;
  recursively_fill_parent_nodes(mMesh, myFaceChild, myParentIdsField, parentNodes);
  EXPECT_EQ((std::set<stk::mesh::Entity>{node(0), node(2), node(4)}), parentNodes);

  // A mesh node is its own ancestor; the set accumulates.
  recursively_fill_parent_nodes(mMesh, node(1), myParentIdsField, parentNodes);
  EXPECT_EQ((std::set<stk::mesh::Entity>{node(0), node(1), node(2), node(4)}), parentNodes);
}

}
