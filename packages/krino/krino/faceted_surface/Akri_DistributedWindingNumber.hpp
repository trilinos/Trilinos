// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_FACETED_SURFACE_AKRI_DISTRIBUTEDWINDINGNUMBER_HPP_
#define KRINO_KRINO_FACETED_SURFACE_AKRI_DISTRIBUTEDWINDINGNUMBER_HPP_

#include <memory>

#include <stk_math/StkVector.hpp>
#include <Akri_BoundingBox.hpp>

namespace krino {

class FacetMesh;

// The approximate generalized winding number of a faceted surface whose facets are distributed over the
// processors: the owned facets of a FacetMesh, of every processor together (about 1 inside a closed surface, 0
// outside, and well defined for open, overlapping or non-manifold surfaces).  It is evaluated Barnes-Hut style
// (Akri_WindingNumberBottomUpTree.hpp): this processor's owned facets with a local tree, and the other processors'
// facets with the parts of their trees copied here.  Building it is collective: starting from the other processors'
// roots, every cluster too close to this processor's query box to use its multipole expansion for all of the box
// (radius / distance at least theta) is resolved into its children, or for a leaf its facets, a level at a time.  At
// a point, each copied cluster is then used by its expansion where that is accurate enough there, as in the trees,
// else by its children or facets.  The value is valid for points in the query box.  Triangles in 3D and segments in
// 2D.
class DistributedWindingNumber
{
public:
  // Collective over mesh.comm().
  static std::unique_ptr<DistributedWindingNumber> build(const FacetMesh & mesh, const BoundingBox & queryBbox, const double theta = 0.5);

  virtual ~DistributedWindingNumber() = default;

  // The winding number at x, a point in the query box.
  virtual double winding_number(const stk::math::Vector3d & x) const = 0;

  // The orientation of the facets, +1 if their normals point out of what they enclose (the winding number is about 1
  // inside), -1 if in (about -1 inside): the sign of the signed volume (area in 2D) of all of them, +1 if it is 0.
  virtual int facet_orientation() const = 0;

  // Diagnostics: the number of other processors' clusters, and of their facets, copied here.
  virtual size_t num_remote_clusters() const = 0;
  virtual size_t num_remote_facets() const = 0;
};

}

#endif /* KRINO_KRINO_FACETED_SURFACE_AKRI_DISTRIBUTEDWINDINGNUMBER_HPP_ */
