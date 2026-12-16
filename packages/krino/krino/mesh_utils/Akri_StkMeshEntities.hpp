// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_STK_MESH_ENTITIES_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_STK_MESH_ENTITIES_HPP_

#include <stk_mesh/base/Entity.hpp>
#include <stk_util/util/PairIter.hpp>

namespace krino {

using StkMeshEntities = stk::PairIter<const stk::mesh::Entity*>;

} // namespace krino

#endif // KRINO_KRINO_MESH_UTILS_AKRI_STK_MESH_ENTITIES_HPP_
