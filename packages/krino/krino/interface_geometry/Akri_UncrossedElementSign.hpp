// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.


#ifndef KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_UNCROSSEDELEMENTSIGN_HPP_
#define KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_UNCROSSEDELEMENTSIGN_HPP_

#include <stk_math/StkVector.hpp>

#include <vector>

namespace krino {

class Surface;

// The side (-1 or 1) of the surface of an element (a triangle or tet, by the global coordinates of its nodes)
// that none of its edges cross, as when every node captures the interface (isNodeOnInterface).
//
// With every node on the interface, and closest-point normals: the edges whose nodes' normals are closer to opposite
// than to parallel run through the volume between two sheets of the surface: across a layer if each node's normal
// points away from the other node (the negative side), or across a gap if each points toward it (positive).  The
// element takes the side most of them give, so that an element spanning a layer thinner than it keeps the layer, and
// one spanning a gap keeps it open, whatever most of its volume is.  (A node off the interface is a sample of its
// side, so then this is not used.)
//
// Otherwise, or with no such edges or a tie: the side of the sum of the signed distances of the sample points, the
// nodes off the surface, points strictly inside (the centroid and the points halfway from it to each node) and the
// midpoints of the edges; if that sum is 0, the side of the sample farthest from the surface.  Distances, not each
// sample's side alone: samples on a flat face the nodes are on are on the surface only to roundoff.  The nodes on the
// interface are not samples: they are only within the tolerance that put them on it.
int uncrossed_element_sign(const Surface & surface,
    const std::vector<stk::math::Vector3d> & elemNodesCoords,
    const std::vector<bool> & isNodeOnInterface);

}

#endif /* KRINO_KRINO_INTERFACE_GEOMETRY_AKRI_UNCROSSEDELEMENTSIGN_HPP_ */
