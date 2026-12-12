// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_KRINO_LIB_AKRI_CHILDNODECREATOR_HPP_
#define KRINO_KRINO_KRINO_LIB_AKRI_CHILDNODECREATOR_HPP_
#include <stk_mesh/base/BulkData.hpp>
#include <Akri_FieldRef.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/Types.hpp>
#include <set>
#include <utility>
#include <vector>

namespace krino {

struct ChildNodeRequest
{
    std::vector<stk::mesh::Entity*> parents;
    stk::mesh::Entity* child;

    ChildNodeRequest(const std::vector<stk::mesh::Entity*> & in_parents, stk::mesh::Entity *in_child)
    : parents(in_parents), child(in_child) {}
};

typedef std::function<void(stk::topology::rank_t, size_t, std::vector<stk::mesh::EntityId>&)> GenerateNewEntityIdsFunction;

void batch_create_child_nodes(stk::mesh::BulkData & mesh, const std::vector< ChildNodeRequest > & child_node_requests, const stk::mesh::PartVector & node_parts, const GenerateNewEntityIdsFunction & generate_new_ids);

void store_child_node_parent_weights(const stk::mesh::BulkData & mesh,
    const FieldRef & parentWtsField,
    const stk::mesh::Entity childNode,
    const std::vector<double> & parentWts);
void store_child_node_parent_ids_and_weights(const stk::mesh::BulkData & mesh,
    const FieldRef & parentIdsField,
    const FieldRef & parentWtsField,
    const stk::mesh::Entity childNode,
    const std::vector<stk::mesh::Entity> & parentNodes,
    const std::vector<double> & parentWts);

std::vector<stk::mesh::EntityId> get_child_node_parent_ids(const stk::mesh::BulkData & mesh,
    const FieldRef & parentIdsField,
    const stk::mesh::Entity childNode);

std::vector<std::pair<stk::mesh::Entity, double>> get_child_node_parents_and_weights(const stk::mesh::BulkData & mesh,
    const FieldRef & parentIdsField,
    const FieldRef & parentWtsField,
    const stk::mesh::Entity childNode);

std::vector<std::pair<stk::mesh::EntityId, double>> get_child_node_parent_ids_and_weights(const stk::mesh::BulkData & mesh,
    const FieldRef & parentIdsField,
    const FieldRef & parentWtsField,
    const stk::mesh::Entity childNode);

void recursively_fill_parent_nodes(const stk::mesh::BulkData & mesh,
    stk::mesh::Entity childNode, const FieldRef & parentIdsField,
    std::set<stk::mesh::Entity> & parentNodes);

unsigned get_edge_longest_dimension(const unsigned dim, const double * edgeCoord0, const double * edgeCoord1);
double compute_child_position(const unsigned dim, const double * childCoords, const double * parentCoords0, const double * parentCoords1);
double compute_child_position(const unsigned dim, const stk::math::Vector3d & childCoords, const stk::math::Vector3d & parentCoords0, const stk::math::Vector3d & parentCoords1);
double compute_child_position(const stk::mesh::BulkData & mesh, stk::mesh::Entity child, stk::mesh::Entity parent0, stk::mesh::Entity parent1);

}


#endif /* KRINO_KRINO_KRINO_LIB_AKRI_CHILDNODECREATOR_HPP_ */
