// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_MESH_CONNECTIVITY_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_MESH_CONNECTIVITY_HPP_

#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Types.hpp>
#include <stk_topology/topology.hpp>
#include <array>
#include <vector>

namespace krino {

struct Edge;

void fill_nodes_attached_to_node(const stk::mesh::BulkData& mesh, const stk::mesh::Entity node, std::vector<stk::mesh::Entity> &nbrNodes);

void fill_side_nodes(const stk::mesh::BulkData & mesh, const stk::topology elemTopology, const stk::topology sideTopology, const stk::mesh::Entity * elemNodes, const unsigned sideId, std::vector<stk::mesh::Entity> & sideNodes);
void fill_side_nodes(const stk::mesh::BulkData & mesh, const stk::topology elemTopology, const stk::mesh::Entity * elemNodes, const unsigned sideId, std::vector<stk::mesh::Entity> & sideNodes);
void fill_side_nodes(const stk::mesh::BulkData & mesh, const stk::mesh::Entity elem, const unsigned sideId, std::vector<stk::mesh::Entity> & sideNodes);

unsigned get_entity_node_ordinal(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::Entity node);

bool does_first_entity_have_all_nodes_of_second(const stk::mesh::BulkData & mesh, const stk::mesh::Entity first, const stk::mesh::Entity second);

bool are_entities_selected(const stk::mesh::Selector & selector, const stk::mesh::Bucket & bucket);
bool is_entity_selected(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & selector, const stk::mesh::Entity entity);
void fill_edge_elements(const stk::mesh::BulkData & mesh, const Edge & edge, std::vector<stk::mesh::Entity> & edgeElements);

void get_partially_and_fully_coincident_elements(const stk::mesh::BulkData & mesh, stk::mesh::Entity elem, std::vector<stk::mesh::Entity> & coincident_elems);
void fill_sides_using_side_nodes(const stk::mesh::BulkData & mesh, const stk::mesh::EntityRank sideRank, const std::vector<stk::mesh::Entity> & sideNodes, const bool doFilterEntitiesThatDontHaveNumSideNodes, std::vector<stk::mesh::Entity> & sides);
void fill_existing_sides_using_nodes_of_side_of_element(const stk::mesh::BulkData & mesh, const stk::topology elemTopology, const stk::mesh::Entity * elemNodes, const unsigned sideId, std::vector<stk::mesh::Entity> & existingSides);

stk::mesh::Entity find_any_element_using_edge(const stk::mesh::BulkData & mesh, const std::array<stk::mesh::Entity,2> & edgeNodes);
stk::mesh::Entity find_edge_midnode(const stk::mesh::BulkData & mesh, const std::array<stk::mesh::Entity,2> & edgeNodes, const stk::mesh::Entity elementUsingEdge);

// A vector that any entity's local_offset() indexes, of every rank.
template<typename T>
std::vector<T> create_vector_indexable_by_entity_offset(const stk::mesh::BulkData & mesh, const T & initialVal)
{
  return std::vector<T>(mesh.get_size_of_entity_index_space(), initialVal);
}

} // namespace krino

#endif // KRINO_KRINO_MESH_UTILS_AKRI_MESH_CONNECTIVITY_HPP_
