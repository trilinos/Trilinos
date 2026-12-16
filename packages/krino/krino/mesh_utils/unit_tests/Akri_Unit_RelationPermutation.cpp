// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <algorithm>
#include <utility>
#include <vector>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_topology/topology.hpp>

#include <Akri_MeshSpecs.hpp>
#include <Akri_RelationPermutation.hpp>
#include <Akri_StkMeshFixture.hpp>

namespace krino {

using OrdinalAndPermutation = std::pair<stk::mesh::ConnectivityOrdinal, stk::mesh::Permutation>;

// TwoRightTets on 1 processor with shells on their shared face (nodes 0, 2, 4).  stk attaches a side
// declared on a tet to the shells through the face adjacency graph, so the relation stk gives each shell
// is the reference for the shell face toward that tet.
class ShellSideOrdinalAndPermutation : public StkMeshTetFixture
{
protected:
  void build(const unsigned numShells)
  {
    set_valid_proc_sizes_for_test({1});
    stk::mesh::MetaData & meta = mMesh.mesh_meta_data();
    myShellPart = &meta.declare_part_with_topology("shells", stk::topology::SHELL_TRIANGLE_3_ALL_FACE_SIDES);
    myFacePart = &meta.declare_part_with_topology("faces", stk::topology::TRIANGLE_3);
    build_mesh_from_spec(meshSpec);
    if (!is_valid_proc_size_for_test()) return;

    const stk::mesh::EntityIdVector sharedFaceNodeIds = get_ids_of_nodes_with_given_indices({0, 2, 4});
    mMesh.modification_begin();
    for (unsigned i=0; i<numShells; ++i)
    {
      stk::mesh::PartVector shellParts{myShellPart};
      myShells.push_back(stk::mesh::declare_element(mMesh, shellParts, 2001+i, sharedFaceNodeIds));
    }
    mMesh.modification_end();
    mMesh.initialize_face_adjacent_element_graph();
  }

  // The side of the tet with the nodes of the shared face, declared with stk.
  stk::mesh::Entity declare_shared_face_side_of_tet(const unsigned elemIndex)
  {
    const stk::mesh::Entity tet = get_assigned_element_for_index(elemIndex);
    const stk::topology tetTopology = stk::topology::TETRAHEDRON_4;
    std::vector<stk::mesh::Entity> shellNodes(mMesh.begin_nodes(myShells[0]), mMesh.end_nodes(myShells[0]));
    std::sort(shellNodes.begin(), shellNodes.end());
    std::vector<stk::mesh::Entity> sideNodes(3);
    for (unsigned side=0; side<tetTopology.num_sides(); ++side)
    {
      tetTopology.side_nodes(mMesh.begin_nodes(tet), side, sideNodes.begin());
      std::sort(sideNodes.begin(), sideNodes.end());
      if (sideNodes == shellNodes)
      {
        mMesh.modification_begin();
        const stk::mesh::Entity sideEntity = mMesh.declare_element_side(tet, side, stk::mesh::PartVector{myFacePart});
        mMesh.modification_end();
        return sideEntity;
      }
    }
    return stk::mesh::Entity();
  }

  OrdinalAndPermutation get_relation(const stk::mesh::Entity elem, const stk::mesh::Entity side) const
  {
    const unsigned numElems = mMesh.num_elements(side);
    const stk::mesh::Entity * elems = mMesh.begin_elements(side);
    const stk::mesh::ConnectivityOrdinal * ordinals = mMesh.begin_element_ordinals(side);
    const stk::mesh::Permutation * permutations = mMesh.begin_element_permutations(side);
    for (unsigned i=0; i<numElems; ++i)
      if (elems[i] == elem)
        return {ordinals[i], permutations[i]};
    return {stk::mesh::INVALID_CONNECTIVITY_ORDINAL, stk::mesh::INVALID_PERMUTATION};
  }

  void destroy_relation(const stk::mesh::Entity elem, const stk::mesh::Entity side)
  {
    const OrdinalAndPermutation relation = get_relation(elem, side);
    mMesh.modification_begin();
    mMesh.destroy_relation(elem, side, relation.first);
    mMesh.modification_end();
  }

  void test_shell_face_toward_tet_matches_stk(const unsigned elemIndex)
  {
    const stk::mesh::Entity side = declare_shared_face_side_of_tet(elemIndex);
    ASSERT_TRUE(mMesh.is_valid(side));
    const OrdinalAndPermutation stkRelation = get_relation(myShells[0], side);
    ASSERT_NE(stk::mesh::INVALID_CONNECTIVITY_ORDINAL, stkRelation.first);

    destroy_relation(myShells[0], side);
    ASSERT_EQ(1u, mMesh.num_elements(side));

    EXPECT_EQ(stkRelation, determine_shell_side_ordinal_and_permutation(mMesh, myShells[0], side));
  }

  TwoRightTets meshSpec;
  stk::mesh::Part * myShellPart = nullptr;
  stk::mesh::Part * myFacePart = nullptr;
  std::vector<stk::mesh::Entity> myShells;
};

TEST_F(ShellSideOrdinalAndPermutation, sideAttachedOnlyToTet0_shellFaceTowardTet0AsStkAttachesIt)
{
  build(1);
  if (!is_valid_proc_size_for_test()) return;
  test_shell_face_toward_tet_matches_stk(0);
}

TEST_F(ShellSideOrdinalAndPermutation, sideAttachedOnlyToTet1_shellFaceTowardTet1AsStkAttachesIt)
{
  build(1);
  if (!is_valid_proc_size_for_test()) return;
  test_shell_face_toward_tet_matches_stk(1);
}

TEST_F(ShellSideOrdinalAndPermutation, sideAttachedToAnotherShell_usesThatShellsRelation)
{
  build(2);
  if (!is_valid_proc_size_for_test()) return;

  const stk::mesh::Entity side = declare_shared_face_side_of_tet(0);
  ASSERT_TRUE(mMesh.is_valid(side));
  const OrdinalAndPermutation relationOfShell0 = get_relation(myShells[0], side);
  ASSERT_NE(stk::mesh::INVALID_CONNECTIVITY_ORDINAL, relationOfShell0.first);
  if (get_relation(myShells[1], side).first != stk::mesh::INVALID_CONNECTIVITY_ORDINAL)
    destroy_relation(myShells[1], side);

  EXPECT_EQ(relationOfShell0, determine_shell_side_ordinal_and_permutation(mMesh, myShells[1], side));
}

}
