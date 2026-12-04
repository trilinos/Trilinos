// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_GEOMETRY_AKRI_SHARPFEATURESOFLABELEDELEMENTS_HPP_
#define KRINO_KRINO_GEOMETRY_AKRI_SHARPFEATURESOFLABELEDELEMENTS_HPP_

#include <array>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

#include <stk_math/StkVector.hpp>
#include <stk_util/parallel/Parallel.hpp>

namespace krino {

// The sharp features of a surface made of labeled elements, shared by the sharp features of faceted surfaces
// (find_sharp_features_by_vertex_ids) and those of the mesh topology for smoothing
// (compute_smoothing_directions_from_mesh_topology).  The elements are matched by the global ids of their
// vertices, on any processors.

using SurfaceVertexId = std::uint64_t;

// What an element is part of, compared exactly: the domain a faceted surface's facet meets ({j}, or {} for
// none), or the side-rank part ordinals of a mesh side (its surface).  Sorted.
using SurfaceElementLabel = std::vector<int>;

// A surface element: a segment in 2D, a polygon of 3 or more vertices in 3D, in order.
struct LabeledSurfaceElement
{
  std::vector<SurfaceVertexId> vertexIds;
  std::vector<stk::math::Vector3d> vertexCoords;
  SurfaceElementLabel label;
};

// Features given rather than found, as the edges in an edge-rank part and the nodes in a nodeset of a mesh:
// edges (3D) by the ids of their vertices, which count only if an element has them, and corners, with their
// locations.  Any processor may give any, more than once.
struct GivenSharpFeatures
{
  std::vector<std::array<SurfaceVertexId, 2>> edges;
  std::vector<std::pair<SurfaceVertexId, stk::math::Vector3d>> corners;
};

// Which edges (3D) are feature edges and which vertices are corners.  An edge is a feature edge where its elements'
// labels differ, where more than two elements have it, where only one has it if areOpenEdgesFeatures, where it
// is given, or, with cosFeatureAngle, where its two elements meet at an angle sharper than the feature angle
// (each element's side off the edge measured to the average of its vertices off the edge).  A vertex is a corner
// where it is given, where other than two feature edges meet, and, with two:
// - if areLabelPairChangesCorners, where they separate different pairs of labels;
// - with cosCurveTurnCorner, where they turn sharper than that angle.
// In 2D the elements are segments and only vertices are features: a corner where it is given, where other than
// two segments meet (one only if areOpenEdgesFeatures), where its two segments' labels differ, or, with
// cosFeatureAngle, where they meet at an angle sharper than it.  The angles are as in Akri_SharpFeatureCalcs.
struct SharpFeatureRules
{
  std::optional<double> cosFeatureAngle;
  bool areOpenEdgesFeatures{false};
  bool areLabelPairChangesCorners{false};
  std::optional<double> cosCurveTurnCorner;
};

struct SharpFeaturesOfLabeledElements
{
  struct Edge
  {
    std::array<SurfaceVertexId, 2> vertexIds; // sorted
    std::array<stk::math::Vector3d, 2> coords;
    std::vector<SurfaceElementLabel> labels; // of its elements, sorted and unique
  };
  struct Corner
  {
    SurfaceVertexId vertexId;
    stk::math::Vector3d coords;
  };
  std::vector<Edge> edges;
  std::vector<Corner> corners;
};

// Collective.  The sharp features of the elements every processor gives (each element given by one processor),
// by the rules, in spatialDim 2 or 3, each reported by one processor (as faceted surfaces distribute them by
// location later).
SharpFeaturesOfLabeledElements find_sharp_features_of_labeled_elements(const stk::ParallelMachine comm,
    const unsigned spatialDim,
    const std::vector<LabeledSurfaceElement> & elements,
    const GivenSharpFeatures & givenFeatures,
    const SharpFeatureRules & rules);

// Collective.  As find_sharp_features_of_labeled_elements, but reported to each processor at the vertices it wants
// (as smoothing needs them at its owned and shared nodes, whose elements may be on other processors): the
// feature edges with either vertex among them, and the corners among them.
SharpFeaturesOfLabeledElements find_sharp_features_at_vertices(const stk::ParallelMachine comm,
    const unsigned spatialDim,
    const std::vector<LabeledSurfaceElement> & elements,
    const GivenSharpFeatures & givenFeatures,
    const SharpFeatureRules & rules,
    const std::vector<SurfaceVertexId> & wantedVertices);

} // namespace krino

#endif /* KRINO_KRINO_GEOMETRY_AKRI_SHARPFEATURESOFLABELEDELEMENTS_HPP_ */
