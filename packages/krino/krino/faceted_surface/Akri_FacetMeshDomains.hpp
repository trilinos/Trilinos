// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHDOMAINS_HPP_
#define KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHDOMAINS_HPP_

#include <array>
#include <map>
#include <vector>

#include <Akri_FacetMesh.hpp>
#include <Akri_FacetMeshChecks.hpp>

namespace krino
{

// The patches, curves and corners of a faceted surface, with what each bounds, numbered the same on every
// processor and for any decomposition of its facets:
// - a patch is a connected piece of the facets that does not cross a sharp feature: in 3D the facets meet across
//   edges that are not feature edges, in 2D the segments across vertices that are not corners.  Without sharp
//   features, the patches are the connected pieces of the surface.
// - a curve (3D only) is a chain of feature edges between corners, or a closed loop of them without a corner.  It
//   bounds the patches of the facets at its edges.
// - a corner is a sharp-feature corner.  It bounds the curves that end there and the patches of the facets at it.
// The patches come first, then the curves, then the corners, each sorted by its priority key, the lowest of its
// vertex coordinates (ties broken by the lowest facet centroid or edge midpoint, which are not in the priority key),
// so that they can be added to a DomainInfoBuilder in this order.  A patch also ends at the label boundaries of
// surfaces whose domains meet, because those boundaries are reported as feature edges.  The numbering is valid only
// for these facets: a surface that moves or gets new facets can number its domains differently.
struct FacetMeshDomains
{
  using PriorityKey = std::array<double, 3>;
  using EdgeKey = std::array<FacetVertexId, 2>;
  struct Domain
  {
    int dimension;
    PriorityKey priorityKey;
    std::vector<int> boundedDomains; // sorted, as indices of these domains
  };

  size_t num_patches() const { return numPatches; }
  size_t num_curves() const { return numCurves; }
  size_t num_corners() const { return numCorners; }
  int curve_domain(const int curve) const { return numPatches + curve; }
  int corner_domain(const int corner) const { return numPatches + numCurves + corner; }

  size_t numPatches{0};
  size_t numCurves{0};
  size_t numCorners{0};
  std::vector<Domain> domains;
  // The patch of each owned facet of the mesh.
  std::vector<int> ownedFacetPatches;
  // The curve of each feature edge reported here (the feature edges are not gathered), by its sorted vertex ids.
  std::map<EdgeKey, int> curveOfFeatureEdge;
  // The corner of every corner vertex of the surface (on every processor).
  std::map<FacetVertexId, int> cornerOfVertex;
};

// Collective.  The patches, curves and corners of the mesh's owned facets on all processors, from its sharp features
// (each reported by one processor, as find_sharp_features_by_vertex_ids gives them).  Facets and feature edges stay
// on their processors: each processor finds its pieces of patches and curves, and only those pieces, the links
// between them and the corners are gathered.  Requires shared vertices.
FacetMeshDomains build_facet_mesh_domains(const FacetMesh & mesh, const FacetMeshSharpFeatures & featuresFoundHere);

} // namespace krino

#endif /* KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHDOMAINS_HPP_ */
