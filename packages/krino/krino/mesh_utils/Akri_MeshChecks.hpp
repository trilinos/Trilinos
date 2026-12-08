// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_MESH_CHECKS_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_MESH_CHECKS_HPP_

#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/EntityKey.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_mesh/base/Types.hpp>
#include <vector>

namespace krino {

bool check_induced_parts(const stk::mesh::BulkData & mesh);

bool check_element_side_connectivity(const stk::mesh::BulkData & mesh, const stk::mesh::Part & exterior_boundary_part, const stk::mesh::Part & active_part);
bool check_coincident_elements(const stk::mesh::BulkData & mesh, const stk::mesh::Part & active_part);

bool check_face_and_edge_ownership(const stk::mesh::BulkData & mesh);
// Checks that each face and edge is attached, with the correct ordinal and permutation, to every
// element that has it.  In 3D, unless doRequireThatEdgesAreFullyConnectedIn3d, an edge need only be
// attached to at least one of them.  In 2D, edges are sides and are always fully checked.
bool check_face_and_edge_relations(
    const stk::mesh::BulkData & mesh, const bool doRequireThatEdgesAreFullyConnectedIn3d = true);
bool check_shared_entity_nodes(const stk::mesh::BulkData & mesh, stk::mesh::EntityKey remote_entity_key, std::vector<stk::mesh::EntityId> & remote_entity_node_ids);
bool check_shared_entity_nodes(const stk::mesh::BulkData & mesh, std::vector<stk::mesh::Entity> & entities);
bool check_shared_entity_nodes(const stk::mesh::BulkData & mesh);

} // namespace krino

#endif // KRINO_KRINO_MESH_UTILS_AKRI_MESH_CHECKS_HPP_
