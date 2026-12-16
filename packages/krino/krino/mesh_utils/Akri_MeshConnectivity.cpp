// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshConnectivity.hpp>
#include <Akri_StkMeshEntities.hpp>

#include <stk_mesh/base/Relation.hpp>
#include <stk_mesh/base/FEMHelpers.hpp>
#include <Akri_Edge.hpp>
#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/EntityLess.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Bucket.hpp>
#include <stk_topology/topology.hpp>
#include <stk_util/util/SortAndUnique.hpp>
#include <algorithm>
#include <array>
#include <vector>

namespace krino {

void fill_side_nodes(const stk::mesh::BulkData & /*mesh*/, const stk::topology elemTopology, const stk::topology sideTopology, const stk::mesh::Entity * elemNodes, const unsigned sideId, std::vector<stk::mesh::Entity> & sideNodes)
{
  const unsigned numSideNodes = sideTopology.num_nodes();
  sideNodes.resize(numSideNodes);
  elemTopology.side_nodes(elemNodes, sideId, sideNodes.data());
}

void fill_side_nodes(const stk::mesh::BulkData & mesh, const stk::topology elemTopology, const stk::mesh::Entity * elemNodes, const unsigned sideId, std::vector<stk::mesh::Entity> & sideNodes)
{
  fill_side_nodes(mesh, elemTopology, elemTopology.side_topology(sideId), elemNodes, sideId, sideNodes);
}

void fill_side_nodes(const stk::mesh::BulkData & mesh, const stk::mesh::Entity elem, const unsigned sideId, std::vector<stk::mesh::Entity> & sideNodes)
{
  const stk::topology elemTopology = mesh.bucket(elem).topology();
  fill_side_nodes(mesh, elemTopology, elemTopology.side_topology(sideId), mesh.begin_nodes(elem), sideId, sideNodes);
}

bool are_entities_selected(const stk::mesh::Selector & selector, const stk::mesh::Bucket & bucket)
{
  return selector(bucket);
}

bool is_entity_selected(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & selector, const stk::mesh::Entity entity)
{
  return are_entities_selected(selector, mesh.bucket(entity));
}

void fill_edge_elements(const stk::mesh::BulkData & mesh, const Edge & edge, std::vector<stk::mesh::Entity> & edgeElements)
{
  const std::array<stk::mesh::Entity,2> & edgeNodes = get_edge_nodes(edge);
  stk::mesh::get_entities_through_relations(mesh, stk::mesh::EntityVector{edgeNodes[0], edgeNodes[1]}, stk::topology::ELEMENT_RANK, edgeElements);
}

unsigned get_entity_node_ordinal(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::Entity node)
{
  const auto * entityNodes = mesh.begin_nodes(entity);
  const unsigned numNodes = mesh.num_nodes(entity);
  for (unsigned n=0; n<numNodes; ++n)
    if (entityNodes[n] == node)
      return n;
  STK_ThrowRequire(false);
  return numNodes;
}

void fill_nodes_attached_to_node(const stk::mesh::BulkData& mesh, const stk::mesh::Entity node, std::vector<stk::mesh::Entity> &nbrNodes)
{
  StkMeshEntities nodeElems{mesh.begin_elements(node), mesh.end_elements(node)};
  nbrNodes.clear();
  nbrNodes.reserve(3 * nodeElems.size()); // Reserve size for tets.  A bit overkill for tris.
  for(const auto elem : nodeElems)
  {
    for(const auto elemNode : StkMeshEntities{mesh.begin_nodes(elem), mesh.end_nodes(elem)})
      if(elemNode != node)
        nbrNodes.push_back(elemNode);
  }
  stk::util::sort_and_unique(nbrNodes);
}

bool does_first_entity_have_all_nodes_of_second(const stk::mesh::BulkData & mesh, const stk::mesh::Entity first, const stk::mesh::Entity second)
{
  StkMeshEntities firstNodes{mesh.begin_nodes(first), mesh.end_nodes(first)};
  for (auto && secondNode : StkMeshEntities{mesh.begin_nodes(second), mesh.end_nodes(second)})
    if (std::find(firstNodes.begin(), firstNodes.end(), secondNode) == firstNodes.end())
      return false;
  return true;
}

void
get_partially_and_fully_coincident_elements(const stk::mesh::BulkData & mesh, stk::mesh::Entity elem, std::vector<stk::mesh::Entity> & coincident_elems)
{
  stk::topology elem_topology = mesh.bucket(elem).topology();
  const stk::mesh::Entity* elem_nodes = mesh.begin_nodes(elem);
  std::vector<stk::mesh::Entity> elem_side_nodes;
  std::vector<stk::mesh::Entity> elem_nbrs;
  std::vector<stk::mesh::Entity> nbr_side_nodes;

  coincident_elems.clear();
  const unsigned num_sides = elem_topology.num_sides();
  for (unsigned iside=0; iside<num_sides; ++iside)
  {
    fill_side_nodes(mesh, elem_topology, elem_nodes, iside, elem_side_nodes);
    stk::topology side_topology = elem_topology.side_topology(iside);

    std::vector<stk::mesh::Entity> sorted_elem_side_nodes = elem_side_nodes;
    std::sort(sorted_elem_side_nodes.begin(), sorted_elem_side_nodes.end(), stk::mesh::EntityLess(mesh));
    const unsigned unique_len = std::distance(sorted_elem_side_nodes.begin(), std::unique( sorted_elem_side_nodes.begin(), sorted_elem_side_nodes.end() ));
    const bool is_degenerate_side = unique_len < mesh.mesh_meta_data().spatial_dimension();
    if (is_degenerate_side) continue;

    stk::mesh::get_entities_through_relations(mesh, elem_side_nodes, stk::topology::ELEMENT_RANK, elem_nbrs);
    STK_ThrowRequire(!elem_nbrs.empty());

    for (auto && nbr : elem_nbrs)
    {
      if (nbr == elem) continue;

      stk::topology nbr_topology = mesh.bucket(nbr).topology();
      const stk::mesh::Entity* nbr_nodes = mesh.begin_nodes(nbr);
      const unsigned num_nbr_sides = nbr_topology.num_sides();
      for (unsigned inbr_side=0; inbr_side<num_nbr_sides; ++inbr_side)
      {
        if (nbr_topology.side_topology(inbr_side) != side_topology)
        {
          // This doesn't handle a degenerate quad being coincident with tri,
          // maybe that will be needed eventually too.
          continue;
        }
        fill_side_nodes(mesh, nbr_topology, nbr_nodes, inbr_side, nbr_side_nodes);

        stk::EquivalentPermutation result = side_topology.is_equivalent(nbr_side_nodes.data(), elem_side_nodes.data());
        if (result.is_equivalent && side_topology.is_positive_polarity(result.permutation_number))
        {
          coincident_elems.push_back(nbr);
          break;
        }
      }
    }
  }
}

void fill_sides_using_side_nodes(const stk::mesh::BulkData & mesh,
    const stk::mesh::EntityRank sideRank,
    const std::vector<stk::mesh::Entity> & sideNodes,
    const bool doFilterEntitiesThatDontHaveNumSideNodes,
    std::vector<stk::mesh::Entity> & sides)
{
  stk::mesh::get_entities_through_relations(mesh, sideNodes, sideRank, sides);

  if(doFilterEntitiesThatDontHaveNumSideNodes)
  {
    const unsigned numSideNodes = sideNodes.size();
    auto it = std::remove_if(sides.begin(), sides.end(), [&](stk::mesh::Entity side) {return mesh.num_nodes(side) != numSideNodes;});
    sides.erase(it, sides.end());
  }
}

void fill_existing_sides_using_nodes_of_side_of_element(const stk::mesh::BulkData & mesh,
    const stk::topology elemTopology,
    const stk::mesh::Entity * elemNodes,
    const unsigned sideId,
    std::vector<stk::mesh::Entity> & existingSides)
{
  std::vector<stk::mesh::Entity> sideNodes;
  fill_side_nodes(mesh, elemTopology, elemNodes, sideId, sideNodes);

  const bool doFilterEntitiesThatDontHaveNumSideNodes = elemTopology.is_shell();
  fill_sides_using_side_nodes(mesh, elemTopology.side_rank(sideId), sideNodes, doFilterEntitiesThatDontHaveNumSideNodes, existingSides);
}

stk::mesh::Entity find_any_element_using_edge(const stk::mesh::BulkData & mesh, const std::array<stk::mesh::Entity,2> & edgeNodes)
{
  // More complicated (but likely faster) than just using get_entities_through_relations find elements with the edge nodes as vertex nodes (even for higher order element)
  const unsigned numNode0Elems = mesh.num_elements(edgeNodes[0]);
  const unsigned numNode1Elems = mesh.num_elements(edgeNodes[1]);
  const stk::mesh::Entity * node0Elems = mesh.begin_elements(edgeNodes[0]);
  const stk::mesh::Entity * node1Elems = mesh.begin_elements(edgeNodes[1]);
  const stk::mesh::ConnectivityOrdinal * node0ElemOrds = mesh.begin_element_ordinals(edgeNodes[0]);
  const stk::mesh::ConnectivityOrdinal * node1ElemOrds = mesh.begin_element_ordinals(edgeNodes[1]);
  for (unsigned i0=0; i0<numNode0Elems; ++i0)
  {
    const stk::mesh::Entity node0Elem = node0Elems[i0];
    const unsigned numElem0BaseTopoNodes = mesh.bucket(node0Elem).topology().base().num_nodes();
    if (node0ElemOrds[i0] < numElem0BaseTopoNodes)
    {
      for (unsigned i1=0; i1<numNode1Elems; ++i1)
      {
        const stk::mesh::Entity node1Elem = node1Elems[i1];
        if (node1Elem == node0Elem)
        {
          const unsigned numElem1BaseTopoNodes = mesh.bucket(node1Elem).topology().base().num_nodes();
          if (node1ElemOrds[i1] < numElem1BaseTopoNodes)
            return node0Elem;
        }
      }
    }
  }
  return stk::mesh::Entity::InvalidEntity;
}

stk::mesh::Entity find_edge_midnode(const stk::mesh::BulkData & mesh, const std::array<stk::mesh::Entity,2> & edgeNodes, const stk::mesh::Entity elementUsingEdge)
{
  std::array<stk::mesh::Entity,3> elemEdgeNodes;

  const stk::topology elemTopology = mesh.bucket(elementUsingEdge).topology();
  STK_ThrowAssert(elemTopology != elemTopology.base());
  const unsigned numEdges = elemTopology.num_edges();

  const stk::mesh::Entity * elemNodes = mesh.begin_nodes(elementUsingEdge);

  for (unsigned iEdge = 0; iEdge < numEdges; ++iEdge)
  {
    elemTopology.edge_nodes(elemNodes, iEdge, elemEdgeNodes.data());
    if ((elemEdgeNodes[0] == edgeNodes[0] && elemEdgeNodes[1] == edgeNodes[1]) ||
        (elemEdgeNodes[1] == edgeNodes[0] && elemEdgeNodes[0] == edgeNodes[1]))
    {
      return elemEdgeNodes[2];
    }
  }
  return stk::mesh::Entity::InvalidEntity;
}

} // namespace krino
