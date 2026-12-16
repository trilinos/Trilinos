// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <array>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_topology/topology.hpp>

#include <Akri_MeshConnectivity.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_SecondOrderMeshSpecs.hpp>
#include <Akri_StkMeshFixture.hpp>

namespace krino {

using TwoRightTet10s = HigherOrderSimplexMeshSpec<TwoRightTets, stk::topology::TETRAHEDRON_10>;

// TwoRightTets as tet10s on 1 processor: tet 0 has vertices 0, 1, 2, 4 and tet 1 has vertices 0, 2, 3, 4,
// so they share the face 0-2-4.  Node 4+i of a tet is the mid-edge node of its edge i.
class EdgesOfTwoTet10s : public StkMeshTet10Fixture
{
protected:
  EdgesOfTwoTet10s()
  {
    set_valid_proc_sizes_for_test({1});
    build_mesh_from_spec(meshSpec);
  }

  stk::mesh::Entity node(const unsigned nodeIndex) const { return get_assigned_node_for_index(nodeIndex); }
  stk::mesh::Entity tet(const unsigned elemIndex) const { return get_assigned_element_for_index(elemIndex); }

  stk::mesh::Entity find_element_using_edge(const unsigned nodeIndex0, const unsigned nodeIndex1) const
  {
    return find_any_element_using_edge(mMesh, {{node(nodeIndex0), node(nodeIndex1)}});
  }

  TwoRightTet10s meshSpec;
};

TEST_F(EdgesOfTwoTet10s, findAnyElementUsingEdge_edgeOfOnlyOneTet_returnsThatTetForEitherOrder)
{
  if (!is_valid_proc_size_for_test()) return;

  EXPECT_EQ(tet(0), find_element_using_edge(0, 1));
  EXPECT_EQ(tet(0), find_element_using_edge(1, 0));
  EXPECT_EQ(tet(1), find_element_using_edge(2, 3));
}

TEST_F(EdgesOfTwoTet10s, findAnyElementUsingEdge_edgeOfBothTets_returnsOneOfThem)
{
  if (!is_valid_proc_size_for_test()) return;

  const stk::mesh::Entity elem = find_element_using_edge(0, 2);
  EXPECT_TRUE(elem == tet(0) || elem == tet(1));
}

TEST_F(EdgesOfTwoTet10s, findAnyElementUsingEdge_verticesOfDifferentTets_returnsInvalid)
{
  if (!is_valid_proc_size_for_test()) return;

  EXPECT_FALSE(mMesh.is_valid(find_element_using_edge(1, 3)));
}

TEST_F(EdgesOfTwoTet10s, findAnyElementUsingEdge_midEdgeNodeIsNotAVertex_returnsInvalid)
{
  if (!is_valid_proc_size_for_test()) return;

  // Vertex 1 and the mid-edge node of edge 0-2 are both nodes of tet 0, but only vertices make edges.
  const unsigned midNodeOfEdge02 = meshSpec.allElementConn[0][4+2];
  EXPECT_FALSE(mMesh.is_valid(find_element_using_edge(1, midNodeOfEdge02)));
}

TEST_F(EdgesOfTwoTet10s, findEdgeMidnode_everyEdgeOfEveryTetInEitherOrder_returnsItsMidEdgeNode)
{
  if (!is_valid_proc_size_for_test()) return;

  const stk::topology tetTopology = stk::topology::TETRAHEDRON_10;
  for (unsigned elemIndex=0; elemIndex<meshSpec.allElementConn.size(); ++elemIndex)
  {
    const auto & elemConn = meshSpec.allElementConn[elemIndex];
    for (unsigned iEdge=0; iEdge<tetTopology.num_edges(); ++iEdge)
    {
      std::array<unsigned,3> edgeNodeIndices;
      tetTopology.edge_nodes(elemConn.data(), iEdge, edgeNodeIndices.data());
      const stk::mesh::Entity expectedMidNode = node(elemConn[4+iEdge]);
      EXPECT_EQ(expectedMidNode, find_edge_midnode(mMesh, {{node(edgeNodeIndices[0]), node(edgeNodeIndices[1])}}, tet(elemIndex)));
      EXPECT_EQ(expectedMidNode, find_edge_midnode(mMesh, {{node(edgeNodeIndices[1]), node(edgeNodeIndices[0])}}, tet(elemIndex)));
    }
  }
}

TEST_F(EdgesOfTwoTet10s, findEdgeMidnode_edgeOfTheOtherTet_returnsInvalid)
{
  if (!is_valid_proc_size_for_test()) return;

  EXPECT_FALSE(mMesh.is_valid(find_edge_midnode(mMesh, {{node(2), node(3)}}, tet(0))));
}

}
