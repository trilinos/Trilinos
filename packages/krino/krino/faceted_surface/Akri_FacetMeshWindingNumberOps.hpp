// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHWINDINGNUMBEROPS_HPP_
#define KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHWINDINGNUMBEROPS_HPP_

#include <array>

#include <stk_math/StkVector.hpp>
#include <Akri_FacetMesh.hpp>
#include <Akri_WindingNumberFacetOps.hpp>

namespace krino {

// Facet-ops policies (Akri_WindingNumberFacetOps.hpp) for winding-number trees over the facets of a FacetMesh: a
// facet is its index in the mesh, and its vertices are read through the mesh, so the tree needs no copy of the
// facets.  The policy holds a pointer to the mesh, which must outlive the tree.

// Triangles, in 3D.
struct FacetMeshTriangleWindingNumberOps
    : WindingNumberVertexFacetOps<FacetMeshTriangleWindingNumberOps, unsigned>
{
  explicit FacetMeshTriangleWindingNumberOps(const FacetMesh & mesh) : myMesh(&mesh) {}

  std::array<stk::math::Vector3d, 3> get_vertices(const unsigned facet) const
  {
    const auto vertices = myMesh->facet_vertices(facet);
    return {{myMesh->vertex_coordinates(vertices[0]), myMesh->vertex_coordinates(vertices[1]), myMesh->vertex_coordinates(vertices[2])}};
  }

  const FacetMesh * myMesh;
};

// Segments, in 2D.
struct FacetMeshSegmentWindingNumberOps
    : WindingNumberSegmentFacetOps<FacetMeshSegmentWindingNumberOps, unsigned>
{
  explicit FacetMeshSegmentWindingNumberOps(const FacetMesh & mesh) : myMesh(&mesh) {}

  std::array<stk::math::Vector3d, 2> get_vertices(const unsigned facet) const
  {
    const auto vertices = myMesh->facet_vertices(facet);
    return {{myMesh->vertex_coordinates(vertices[0]), myMesh->vertex_coordinates(vertices[1])}};
  }

  const FacetMesh * myMesh;
};

}

#endif /* KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHWINDINGNUMBEROPS_HPP_ */
