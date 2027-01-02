// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_MESH_UTILS_AKRI_NODALEDGERMS_HPP_
#define KRINO_KRINO_MESH_UTILS_AKRI_NODALEDGERMS_HPP_

#include <Akri_FieldRef.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>

namespace krino {

// Collective.  The edge RMS at each node of the selected elements: the square root of the mean of the squared lengths
// of the edges at the node, over the edges (between vertices) of the selected elements, each edge counted once (by
// the lowest-ranked processor with an owned selected element using it), with or without aura.  The squared lengths are
// rounded to float, so that each node's sum is exact whatever processors add them: the same for every decomposition.
// Sets the nodal size field on the owned and shared nodes of the selected elements, and on their ghosts; the other
// nodes are unchanged.
void compute_nodal_edge_rms(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const FieldRef coordsField,
    const FieldRef nodalSizeField);

}

#endif /* KRINO_KRINO_MESH_UTILS_AKRI_NODALEDGERMS_HPP_ */
