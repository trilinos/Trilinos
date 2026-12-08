// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_SMALL_ELEMENT_DELETION_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_SMALL_ELEMENT_DELETION_HPP_

#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Types.hpp>

namespace krino {

void delete_all_entities_using_vertex_nodes_with_nodal_volume_below_threshold(stk::mesh::BulkData & mesh, const stk::mesh::Selector & blockSelector, const double threshold);

} // namespace krino

#endif // KRINO_KRINO_MESH_UTILS_AKRI_SMALL_ELEMENT_DELETION_HPP_
