// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_MESH_PARTS_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_MESH_PARTS_HPP_

#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Entity.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Types.hpp>

namespace krino {

void connect_all_surfaces_to_all_blocks(stk::mesh::MetaData & meta);

stk::mesh::PartVector get_all_block_parts(const stk::mesh::MetaData & meta);

const stk::mesh::Part & find_element_part(const stk::mesh::BulkData& mesh, stk::mesh::Entity elem);

void activate_selected_entities_touching_active_elements(stk::mesh::BulkData & mesh, const stk::mesh::EntityRank entityRank, const stk::mesh::Selector & entitySelector, stk::mesh::Part & activePart);
void activate_all_entities(stk::mesh::BulkData & mesh, stk::mesh::Part & active_part);

stk::mesh::PartVector filter_non_io_parts(const stk::mesh::PartVector & all_parts);

stk::mesh::PartVector get_removable_parts(const stk::mesh::BulkData & mesh, const stk::mesh::Bucket & bucket);
stk::mesh::PartVector get_removable_parts(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity);

} // namespace krino

#endif // KRINO_KRINO_MESH_UTILS_AKRI_MESH_PARTS_HPP_
