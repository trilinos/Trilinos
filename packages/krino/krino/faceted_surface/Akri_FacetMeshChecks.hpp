// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHCHECKS_HPP_
#define KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHCHECKS_HPP_

#include <Akri_BoundingBox.hpp>
#include <stk_math/StkVector.hpp>

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

namespace krino
{

class FacetMesh;

// Checks of a FacetMesh's owned facets for remove_coincident_facets and check_watertight, the labels
// of facets where faceted domains meet, and its sharp features.  The coincident-facet and watertight
// checks have two forms: by vertex ids, exact when facets that meet share their vertices (merged
// vertices), and by location, for unconnected facets (a soup), which does not need that.  The labels
// where domains meet are found by location, the sharp features by vertex ids.  All are collective.
// Removing facets drops the ghosts (see FacetMesh).

// Among owned facets with the same vertices, on any processors, those of opposite orientations
// cancel in pairs and the remaining ones of the same orientation collapse to one, as
// remove_coincident_facets does.  Returns the global number removed.
size_t remove_coincident_facets_by_vertex_ids(FacetMesh & mesh);
// Among owned facets at the same location, on any processors, as remove_coincident_facets finds
// them, those removed are the ones remove_coincident_facets would remove from all of them together,
// whatever processors own them.  Returns the global number removed.
size_t remove_coincident_facets_by_location(FacetMesh & mesh);

// Collective.  For the owned facets of each of the meshes (surfaces bounding domains), the index of the
// other mesh with a facet at exactly the same vertex locations, in either orientation, or -1 if there is
// none (the facet's domain meets the elsewhere phase there).  Two domains meet where their surfaces have
// such facets, as faceted microstructures do.  Throws if a facet is at the location of facets of two or
// more other meshes, or of another facet of its own mesh, and warns once if any meeting facets have the same
// orientation, which means the domains overlap there rather than meet.
std::vector<std::vector<int>> label_facets_by_meeting_mesh(const std::vector<const FacetMesh *> & meshes);

// The edges (vertices in 2D) of owned facets not shared by exactly two owned facets on any
// processors, matched by vertex ids, each reported by one processor as its two endpoints,
// restricted as is_reportable_non_watertight_edge does.
std::vector<std::array<stk::math::Vector3d, 2>> find_non_watertight_edges_by_vertex_ids(
    const FacetMesh & mesh, const std::optional<BoundingBox> & restrictBbox);
// The same, with edges matched by location, as find_non_watertight_edges does for disconnected
// facets.
std::vector<std::array<stk::math::Vector3d, 2>> find_non_watertight_edges_by_location(
    const FacetMesh & mesh, const std::optional<BoundingBox> & restrictBbox);

// The sharp features of a surface: in 3D its feature edges and corners, in 2D its corners.  The features found as
// those of labeled elements (Akri_SharpFeaturesOfLabeledElements), without their labels, in a fixed-size form that
// MeshFacetedSurface packs as is to distribute them.  Each has the index of its domain among the surface's domains
// (its curve or corner, see FacetMeshDomains), once they are built, else -1.
struct FacetMeshSharpFeatures
{
  struct Edge
  {
    std::array<std::uint64_t, 2> vertexIds; // sorted
    std::array<stk::math::Vector3d, 2> coords;
    int domain{-1};
  };
  struct Corner
  {
    std::uint64_t vertexId;
    stk::math::Vector3d coords;
    int domain{-1};
  };
  std::vector<Edge> edges;
  std::vector<Corner> corners;
};

// What makes the edges of a surface (its vertices in 2D) sharp features, besides more than two facets
// meeting there (a non-manifold edge):
// - cosFeatureAngle: two facets meeting at an angle sharper than the feature angle with this cosine;
// - areOpenBoundaryEdgesFeatures: only one facet having it;
// - meetingLabels, one for each owned facet (as label_facets_by_meeting_mesh gives them, the domain it
//   meets): two facets with different labels, where the domain the surface meets changes.
// In 3D a vertex is then a corner where one feature edge ends, where more than two meet, or where two meet
// that separate different pairs of labels, or at an angle sharper than the feature angle.  Without a
// feature angle only the topology is respected: a curve turning sharply is not a corner.
struct SharpFeatureCriteria
{
  std::optional<double> cosFeatureAngle;
  bool areOpenBoundaryEdgesFeatures{false};
  std::vector<int> meetingLabels;
};

// Collective.  The sharp features of the owned facets on all processors by the criteria, matched by vertex
// ids (so it needs shared vertices), each reported by one processor.
FacetMeshSharpFeatures find_sharp_features_by_vertex_ids(const FacetMesh & mesh, const SharpFeatureCriteria & criteria);

// Collective.  As above, without labels: by the feature angle (the angles as in Akri_SharpFeatureCalcs) and, if
// areOpenBoundaryEdgesFeatures, the open boundary edges (in 2D, ends).
FacetMeshSharpFeatures find_sharp_features_by_vertex_ids(const FacetMesh & mesh,
    const double cosFeatureAngle,
    const bool areOpenBoundaryEdgesFeatures = false);

} // namespace krino

#endif /* KRINO_KRINO_FACETED_SURFACE_AKRI_FACETMESHCHECKS_HPP_ */
