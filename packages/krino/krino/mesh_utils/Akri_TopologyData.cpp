// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_TopologyData.hpp>

#include <stdexcept>
#include <string>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_topology/topology.hpp>
#include <iterator>
#include <vector>

namespace krino {

stk::topology interface_topology(const stk::topology elementTopology)
{
  if (elementTopology.is_shell())
  {
    switch(elementTopology())
    {
    case stk::topology::SHELL_QUAD_4:
    case stk::topology::SHELL_TRI_3:
    case stk::topology::SHELL_TRI_3_ALL_FACE_SIDES:
    case stk::topology::SHELL_QUAD_4_ALL_FACE_SIDES:
        return stk::topology::SHELL_SIDE_BEAM_2;
    case stk::topology::SHELL_QUAD_9:
    case stk::topology::SHELL_TRI_6:
    case stk::topology::SHELL_TRI_6_ALL_FACE_SIDES:
    case stk::topology::SHELL_QUAD_9_ALL_FACE_SIDES:
      return stk::topology::SHELL_SIDE_BEAM_3;
    default:
        throw std::runtime_error("Shell topology not found in interface_topology(): " + elementTopology.name());
    }
  }
  return elementTopology.side_topology();
}

bool is_vertex_node_of_element(const stk::topology & elemTopo, const stk::mesh::ConnectivityOrdinal nodeElemOrd)
{
  return (elemTopo == elemTopo.base() || nodeElemOrd < elemTopo.base().num_nodes());
}

//--------------------------------------------------------------------------------

std::vector<unsigned>
get_side_permutation(stk::topology topology, stk::mesh::Permutation node_permutation)
{
  const unsigned perm = node_permutation;
  switch (topology)
  {
    case stk::topology::TRIANGLE_3_2D:
    case stk::topology::TRIANGLE_6_2D:
      switch (perm)
      {
        case 0:  return {0, 1, 2};
        case 1:  return {2, 0, 1};
        case 2:  return {1, 2, 0};
        default: STK_ThrowErrorMsg("find_side_permutation error, invalid triangle permutation.");
      }
      break;
    case stk::topology::TETRAHEDRON_4:
    case stk::topology::TETRAHEDRON_10:
      switch (perm)
      {
        case  0:  return {0, 1, 2, 3};
        case  1:  return {1, 2, 0, 3};
        case  2:  return {2, 0, 1, 3};
        case  3:  return {2, 1, 3, 0};
        case  4:  return {1, 3, 2, 0};
        case  5:  return {3, 2, 1, 0};
        case  6:  return {3, 1, 0, 2};
        case  7:  return {1, 0, 3, 2};
        case  8:  return {0, 3, 1, 2};
        case  9:  return {0, 2, 3, 1};
        case 10:  return {2, 3, 0, 1};
        case 11:  return {3, 0, 2, 1};
        default: STK_ThrowErrorMsg("find_side_permutation error, invalid tetrahedron permutation.");
      }
      break;
    default: STK_ThrowErrorMsg("find_side_permutation error, unsupported topology.");
  }
  return {}; // unreachable; STK_ThrowErrorMsg does not return
}

namespace {

struct EdgeNodeOrdinalsFunctor
{
  using result_type = NodeOrdinals;
  unsigned edge;
  template <typename TopologyType>
  NodeOrdinals operator()(TopologyType) const
  {
    using Data = typename TopologyType::data;
    return NodeOrdinals(Data::edge_node_ordinals_vector + Data::edge_node_ordinals_offsets[edge],
        Data::edge_node_ordinals_vector + Data::edge_node_ordinals_offsets[edge+1]);
  }
};

struct FaceNodeOrdinalsFunctor
{
  using result_type = NodeOrdinals;
  unsigned face;
  template <typename TopologyType>
  NodeOrdinals operator()(TopologyType) const
  {
    using Data = typename TopologyType::data;
    return NodeOrdinals(Data::face_node_ordinals_vector + Data::face_node_ordinals_offsets[face],
        Data::face_node_ordinals_vector + Data::face_node_ordinals_offsets[face+1]);
  }
};

// The sides of 1D topologies are their nodes.
constexpr uint8_t theIdentityNodeOrdinals[] = {0, 1, 2, 3, 4, 5, 6, 7};

}

NodeOrdinals get_edge_node_ordinals(stk::topology topology, unsigned edge_ordinal)
{
  STK_ThrowAssert(edge_ordinal < topology.num_edges());
  const stk::topology::apply_host_functor<EdgeNodeOrdinalsFunctor> apply(EdgeNodeOrdinalsFunctor{edge_ordinal});
  return apply(topology);
}

NodeOrdinals get_side_node_ordinals(stk::topology topology, unsigned side_ordinal)
{
  STK_ThrowAssert(side_ordinal < topology.num_sides());
  unsigned rankedOrdinal = 0;
  stk::topology::rank_t rank = stk::topology::INVALID_RANK;
  topology.ranked_side_ordinal(side_ordinal, rankedOrdinal, rank);
  switch (rank)
  {
    case stk::topology::FACE_RANK:
    {
      const stk::topology::apply_host_functor<FaceNodeOrdinalsFunctor> apply(FaceNodeOrdinalsFunctor{rankedOrdinal});
      return apply(topology);
    }
    case stk::topology::EDGE_RANK:
      return get_edge_node_ordinals(topology, rankedOrdinal);
    case stk::topology::NODE_RANK:
      STK_ThrowAssert(rankedOrdinal < std::size(theIdentityNodeOrdinals));
      return NodeOrdinals(theIdentityNodeOrdinals + rankedOrdinal, theIdentityNodeOrdinals + rankedOrdinal + 1);
    default:
      STK_ThrowErrorMsg("get_side_node_ordinals: no sides for topology " << topology);
  }
  return NodeOrdinals(nullptr, nullptr); // unreachable; STK_ThrowErrorMsg does not return
}

bool mesh_has_quadratic_element_parts(const stk::mesh::MetaData & meta)
{
  for (auto * part : meta.get_parts())
  {
    const stk::topology topology = part->topology();
    if (topology.rank() == stk::topology::ELEMENT_RANK && topology != topology.base() &&
        !stk::mesh::is_topology_root_part(*part))
      return true;
  }
  return false;
}

} // namespace krino
