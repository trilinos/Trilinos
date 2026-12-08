// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_TopologyData.hpp>

#include <stk_topology/topology.hpp>

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace krino {

//--------------------------------------------------------------------
// interface_topology
//--------------------------------------------------------------------

TEST(Interface_Topology, NonShell_ReturnsSideTopology)
{
  // For non-shell topologies the interface is just the element's side topology.
  EXPECT_EQ(stk::topology(stk::topology::TRI_3).side_topology(),
      interface_topology(stk::topology::TRI_3));
  EXPECT_EQ(stk::topology(stk::topology::TET_4).side_topology(),
      interface_topology(stk::topology::TET_4));
  EXPECT_EQ(stk::topology(stk::topology::HEX_8).side_topology(),
      interface_topology(stk::topology::HEX_8));
  EXPECT_EQ(stk::topology(stk::topology::QUAD_4_2D).side_topology(),
      interface_topology(stk::topology::QUAD_4_2D));
}

TEST(Interface_Topology, LinearShells_ReturnBeam2)
{
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_2, interface_topology(stk::topology::SHELL_QUAD_4));
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_2, interface_topology(stk::topology::SHELL_TRI_3));
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_2, interface_topology(stk::topology::SHELL_TRI_3_ALL_FACE_SIDES));
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_2, interface_topology(stk::topology::SHELL_QUAD_4_ALL_FACE_SIDES));
}

TEST(Interface_Topology, QuadraticShells_ReturnBeam3)
{
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_3, interface_topology(stk::topology::SHELL_QUAD_9));
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_3, interface_topology(stk::topology::SHELL_TRI_6));
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_3, interface_topology(stk::topology::SHELL_TRI_6_ALL_FACE_SIDES));
  EXPECT_EQ(stk::topology::SHELL_SIDE_BEAM_3, interface_topology(stk::topology::SHELL_QUAD_9_ALL_FACE_SIDES));
}

TEST(Interface_Topology, UnrecognizedShell_Throws)
{
  EXPECT_THROW(interface_topology(stk::topology::SHELL_LINE_2), std::runtime_error);
}

//--------------------------------------------------------------------
// get_side_permutation
//--------------------------------------------------------------------

static std::vector<unsigned> get_sorted_side_nodes(const stk::topology topology, const std::vector<unsigned> & nodes, const unsigned side)
{
  std::vector<unsigned> sideNodes(topology.side_topology(side).num_nodes());
  topology.side_nodes(nodes, side, sideNodes.begin());
  std::sort(sideNodes.begin(), sideNodes.end());
  return sideNodes;
}

// After the nodes of an element are permuted, side i of the permuted element is side sidePermutation[i]
// of the original one.
static void expect_side_permutations_map_permuted_sides_to_original_sides(const stk::topology topology)
{
  std::vector<unsigned> nodes(topology.num_nodes());
  std::iota(nodes.begin(), nodes.end(), 0);
  std::vector<unsigned> permutedNodes(topology.num_nodes());

  for (unsigned perm=0; perm<topology.num_positive_permutations(); ++perm)
  {
    topology.permutation_nodes(nodes, perm, permutedNodes.begin());
    const std::vector<unsigned> sidePermutation = get_side_permutation(topology, static_cast<stk::mesh::Permutation>(perm));
    ASSERT_EQ(topology.num_sides(), sidePermutation.size());
    for (unsigned side=0; side<topology.num_sides(); ++side)
    {
      EXPECT_EQ(get_sorted_side_nodes(topology, nodes, sidePermutation[side]), get_sorted_side_nodes(topology, permutedNodes, side))
          << topology << " permutation " << perm << " side " << side;
    }
  }
}

TEST(Side_Permutation, Triangles_EveryPositivePermutationMapsPermutedSidesToOriginalSides)
{
  expect_side_permutations_map_permuted_sides_to_original_sides(stk::topology::TRIANGLE_3_2D);
  expect_side_permutations_map_permuted_sides_to_original_sides(stk::topology::TRIANGLE_6_2D);
}

TEST(Side_Permutation, Tets_EveryPositivePermutationMapsPermutedSidesToOriginalSides)
{
  expect_side_permutations_map_permuted_sides_to_original_sides(stk::topology::TETRAHEDRON_4);
  expect_side_permutations_map_permuted_sides_to_original_sides(stk::topology::TETRAHEDRON_10);
}

TEST(Side_Permutation, NegativePermutationOrUnsupportedTopology_Throws)
{
  const stk::topology tri = stk::topology::TRIANGLE_3_2D;
  EXPECT_ANY_THROW(get_side_permutation(tri, static_cast<stk::mesh::Permutation>(tri.num_positive_permutations())));
  EXPECT_ANY_THROW(get_side_permutation(stk::topology::QUADRILATERAL_4_2D, static_cast<stk::mesh::Permutation>(0)));
}

//--------------------------------------------------------------------
// get_edge_node_ordinals, get_side_node_ordinals
//--------------------------------------------------------------------

static std::vector<unsigned> get_node_ordinals_of_view(const NodeOrdinals & nodeOrdinals)
{
  return std::vector<unsigned>(nodeOrdinals.begin(), nodeOrdinals.end());
}

TEST(Sub_Topology_Node_Ordinals, EveryEdgeAndSideOfEveryTopology_SameAsStk)
{
  for (unsigned t = stk::topology::BEGIN_TOPOLOGY; t < stk::topology::END_TOPOLOGY; ++t)
  {
    const stk::topology topology = static_cast<stk::topology::topology_t>(t);
    if (!topology.is_valid()) continue;

    for (unsigned edge=0; edge<topology.num_edges(); ++edge)
    {
      std::vector<unsigned> stkOrdinals(topology.edge_topology(edge).num_nodes());
      topology.edge_node_ordinals(edge, stkOrdinals.begin());
      EXPECT_EQ(stkOrdinals, get_node_ordinals_of_view(get_edge_node_ordinals(topology, edge))) << topology << " edge " << edge;
    }
    for (unsigned side=0; side<topology.num_sides(); ++side)
    {
      // The sides of 1D topologies are nodes, which stk gives a side topology without nodes.
      std::vector<unsigned> stkOrdinals{side};
      if (topology.side_rank(side) != stk::topology::NODE_RANK)
      {
        stkOrdinals.resize(topology.side_topology(side).num_nodes());
        topology.side_node_ordinals(side, stkOrdinals.begin());
      }
      const NodeOrdinals sideNodeOrdinals = get_side_node_ordinals(topology, side);
      EXPECT_EQ(stkOrdinals, get_node_ordinals_of_view(sideNodeOrdinals)) << topology << " side " << side;
      ASSERT_EQ(stkOrdinals.size(), sideNodeOrdinals.size());
      for (unsigned i=0; i<sideNodeOrdinals.size(); ++i)
      {
        EXPECT_EQ(stkOrdinals[i], sideNodeOrdinals[i]);
      }
    }
  }
}

} // namespace krino
