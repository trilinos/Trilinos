// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_SharpFeaturesOfLabeledElements.hpp>

#include <stk_util/parallel/Parallel.hpp>
#include <stk_util/parallel/ParallelVectorConcat.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <optional>
#include <set>
#include <vector>

namespace krino
{

namespace
{

double cos_of_degrees(const double degrees) { return std::cos(degrees * std::numbers::pi / 180.); }

SharpFeatureRules rules_with_feature_angle(const std::optional<double> cosFeatureAngle)
{
  SharpFeatureRules rules;
  rules.cosFeatureAngle = cosFeatureAngle;
  return rules;
}

// A polygon (a segment in 2D) by the indices of its vertices, with its label.
struct IndexedElement
{
  std::vector<unsigned> vertices;
  SurfaceElementLabel label;
};

// The elements with index i such that i % numProcs == rank, with ids (from 1) for the vertices.
std::vector<LabeledSurfaceElement> elements_split_across_processors(
    const std::vector<stk::math::Vector3d> & vertices, const std::vector<IndexedElement> & allElements)
{
  const int numProcs = stk::parallel_machine_size(MPI_COMM_WORLD);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  std::vector<LabeledSurfaceElement> elements;
  for (size_t i = 0; i < allElements.size(); ++i)
  {
    if (int(i % numProcs) != me) continue;
    LabeledSurfaceElement element;
    for (unsigned v : allElements[i].vertices)
    {
      element.vertexIds.push_back(v + 1);
      element.vertexCoords.push_back(vertices[v]);
    }
    element.label = allElements[i].label;
    elements.push_back(element);
  }
  return elements;
}

using IndexEdge = std::array<SurfaceVertexId, 2>;

// The feature edges found on all processors, by their (0-based) vertex indices, sorted.
std::vector<IndexEdge> global_edges(const SharpFeaturesOfLabeledElements & features)
{
  std::vector<IndexEdge> local;
  for (auto & edge : features.edges)
    local.push_back({{edge.vertexIds[0] - 1, edge.vertexIds[1] - 1}});
  std::vector<IndexEdge> global;
  stk::parallel_vector_concat(MPI_COMM_WORLD, local, global);
  std::sort(global.begin(), global.end());
  return global;
}

// The corners found on all processors, by their (0-based) vertex indices, sorted.
std::vector<SurfaceVertexId> global_corners(const SharpFeaturesOfLabeledElements & features)
{
  std::vector<SurfaceVertexId> local;
  for (auto & corner : features.corners)
    local.push_back(corner.vertexId - 1);
  std::vector<SurfaceVertexId> global;
  stk::parallel_vector_concat(MPI_COMM_WORLD, local, global);
  std::sort(global.begin(), global.end());
  return global;
}

std::vector<IndexEdge> sorted_edges(std::vector<IndexEdge> edges)
{
  for (auto & edge : edges)
    if (edge[1] < edge[0]) std::swap(edge[0], edge[1]);
  std::sort(edges.begin(), edges.end());
  return edges;
}

std::vector<SurfaceVertexId> all_indices(const size_t num)
{
  std::vector<SurfaceVertexId> indices(num);
  for (size_t i = 0; i < num; ++i)
    indices[i] = i;
  return indices;
}

SharpFeaturesOfLabeledElements features_3d(const std::vector<stk::math::Vector3d> & vertices,
    const std::vector<IndexedElement> & elements,
    const SharpFeatureRules & rules,
    const GivenSharpFeatures & given = {})
{
  return find_sharp_features_of_labeled_elements(
      MPI_COMM_WORLD, 3, elements_split_across_processors(vertices, elements), given, rules);
}

// The unit cube's 8 vertices (bit i of the index is coordinate i) and its 6 faces as quads, facing out, each with
// the given labels.
const std::vector<stk::math::Vector3d> cubeVertices{
    {0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {1., 1., 0.}, {0., 0., 1.}, {1., 0., 1.}, {0., 1., 1.}, {1., 1., 1.}};
std::vector<IndexedElement> cube_quads(const std::array<SurfaceElementLabel, 6> & labels)
{
  return {{{0, 2, 3, 1}, labels[0]}, {{4, 5, 7, 6}, labels[1]}, {{0, 1, 5, 4}, labels[2]},
      {{2, 6, 7, 3}, labels[3]}, {{0, 4, 6, 2}, labels[4]}, {{1, 3, 7, 5}, labels[5]}};
}
const std::vector<IndexEdge> cubeEdges = sorted_edges({{{0, 1}}, {{2, 3}}, {{4, 5}}, {{6, 7}}, {{0, 2}}, {{1, 3}},
    {{4, 6}}, {{5, 7}}, {{0, 4}}, {{1, 5}}, {{2, 6}}, {{3, 7}}});

} // namespace

// The quads of a cube with one label: its 12 edges and 8 corners at a feature angle of 135 degrees (each quad's
// side off an edge measured to the average of its vertices off it), and none without one or at 60 degrees.
TEST(SharpFeaturesOfLabeledElements, cubeOfQuadsWithOneLabel_edgesAndCornersOnlyAtSharpAngles)
{
  const auto quads = cube_quads({{{0}, {0}, {0}, {0}, {0}, {0}}});
  const SharpFeaturesOfLabeledElements sharp = features_3d(cubeVertices, quads, rules_with_feature_angle(cos_of_degrees(135.)));
  EXPECT_EQ(cubeEdges, global_edges(sharp));
  EXPECT_EQ(all_indices(8), global_corners(sharp));
  for (const std::optional<double> cosFeatureAngle : {std::optional<double>(), std::optional<double>(cos_of_degrees(60.))})
  {
    const SharpFeaturesOfLabeledElements none = features_3d(cubeVertices, quads, rules_with_feature_angle(cosFeatureAngle));
    EXPECT_TRUE(global_edges(none).empty());
    EXPECT_TRUE(global_corners(none).empty());
  }
}

// With a label per face, the edges are features where the labels change, without an angle, and the corners are where
// three meet; each edge has the labels of its two faces.
TEST(SharpFeaturesOfLabeledElements, cubeOfQuadsWithALabelPerFace_edgesWhereLabelsChange)
{
  const SharpFeaturesOfLabeledElements features = features_3d(cubeVertices, cube_quads({{{0}, {1}, {2}, {3}, {4}, {5}}}), {});
  EXPECT_EQ(cubeEdges, global_edges(features));
  EXPECT_EQ(all_indices(8), global_corners(features));
  for (auto & edge : features.edges)
    EXPECT_EQ(2u, edge.labels.size());
}

// A flat plate of two triangles: its open boundary edges are features only if asked for.  Then its vertices, each with
// two, are corners only with a turn angle (any curve) sharper than its right angles.
TEST(SharpFeaturesOfLabeledElements, openSquarePlate_openEdgesOnlyIfAskedCornersOnlyAtTurns)
{
  const std::vector<stk::math::Vector3d> vertices{{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}};
  const std::vector<IndexedElement> tris{{{0, 1, 2}, {}}, {{0, 2, 3}, {}}};
  EXPECT_TRUE(global_edges(features_3d(vertices, tris, {})).empty());

  SharpFeatureRules rules;
  rules.areOpenEdgesFeatures = true;
  const SharpFeaturesOfLabeledElements open = features_3d(vertices, tris, rules);
  EXPECT_EQ(sorted_edges({{{0, 1}}, {{1, 2}}, {{2, 3}}, {{3, 0}}}), global_edges(open));
  EXPECT_TRUE(global_corners(open).empty());

  rules.cosCurveTurnCorner = cos_of_degrees(135.);
  EXPECT_EQ(all_indices(4), global_corners(features_3d(vertices, tris, rules)));
}

// An edge of three triangles is a feature edge, though two of them are flat, and its ends are corners.
TEST(SharpFeaturesOfLabeledElements, nonManifoldEdge_featureEdgeWithCornersAtItsEnds)
{
  const std::vector<stk::math::Vector3d> vertices{{0., 0., 0.}, {1., 0., 0.}, {0.5, 1., 0.}, {0.5, -1., 0.}, {0.5, 0., 1.}};
  const std::vector<IndexedElement> tris{{{0, 1, 2}, {}}, {{1, 0, 3}, {}}, {{0, 1, 4}, {}}};
  const SharpFeaturesOfLabeledElements features = features_3d(vertices, tris, {});
  EXPECT_EQ(sorted_edges({{{0, 1}}}), global_edges(features));
  EXPECT_EQ((std::vector<SurfaceVertexId>{0, 1}), global_corners(features));
}

// A flat plate of 2x2 quads, the top right one labeled 1 and the others 0: the curve between them turns at a
// right angle at the plate's center, a corner only with a turn angle; its ends at the open boundary are corners.
TEST(SharpFeaturesOfLabeledElements, curveTurningOnAFlatPlate_cornerOnlyWithATurnAngle)
{
  std::vector<stk::math::Vector3d> vertices;
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i)
      vertices.emplace_back(i, j, 0.);
  auto quad = [](const unsigned i, const unsigned j) { return std::vector<unsigned>{3 * j + i, 3 * j + i + 1, 3 * (j + 1) + i + 1, 3 * (j + 1) + i}; };
  const std::vector<IndexedElement> quads{{quad(0, 0), {0}}, {quad(1, 0), {0}}, {quad(0, 1), {0}}, {quad(1, 1), {1}}};
  const std::vector<IndexEdge> junction = sorted_edges({{{4, 5}}, {{4, 7}}});

  const SharpFeaturesOfLabeledElements withoutTurnAngle = features_3d(vertices, quads, {});
  EXPECT_EQ(junction, global_edges(withoutTurnAngle));
  EXPECT_EQ((std::vector<SurfaceVertexId>{5, 7}), global_corners(withoutTurnAngle));

  SharpFeatureRules curveTurn;
  curveTurn.cosCurveTurnCorner = cos_of_degrees(135.);
  EXPECT_EQ((std::vector<SurfaceVertexId>{4, 5, 7}), global_corners(features_3d(vertices, quads, curveTurn)));
}

// A half fan of three triangles labeled 0, 1, 2 around a vertex on the open boundary: its two feature edges there
// separate different pairs of labels, a corner only if label pair changes are corners.
TEST(SharpFeaturesOfLabeledElements, halfFanOfThreeLabels_cornerWhereLabelPairsChangeOnlyIfAsked)
{
  const std::vector<stk::math::Vector3d> vertices{{0., 0., 0.}, {1., 0., 0.}, {0.5, 0.8, 0.}, {-0.5, 0.8, 0.}, {-1., 0., 0.}};
  const std::vector<IndexedElement> tris{{{0, 1, 2}, {0}}, {{0, 2, 3}, {1}}, {{0, 3, 4}, {2}}};
  const SharpFeaturesOfLabeledElements features = features_3d(vertices, tris, {});
  EXPECT_EQ(sorted_edges({{{0, 2}}, {{0, 3}}}), global_edges(features));
  EXPECT_EQ((std::vector<SurfaceVertexId>{2, 3}), global_corners(features));

  SharpFeatureRules rules;
  rules.areLabelPairChangesCorners = true;
  EXPECT_EQ((std::vector<SurfaceVertexId>{0, 2, 3}), global_corners(features_3d(vertices, tris, rules)));
}

// Given edges count only where an element has them; given corners are corners wherever they are.
TEST(SharpFeaturesOfLabeledElements, givenEdgesAndCorners_featuresWhereElementsHaveThem)
{
  const std::vector<stk::math::Vector3d> vertices{{0., 0., 0.}, {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}, {5., 5., 5.}};
  const std::vector<IndexedElement> tris{{{0, 1, 2}, {}}, {{0, 2, 3}, {}}};
  GivenSharpFeatures given;
  const bool isProc0 = 0 == stk::parallel_machine_rank(MPI_COMM_WORLD);
  if (isProc0)
  {
    given.edges = {{{3, 1}}, {{1, 3}}, {{1, 5}}}; // the diagonal (ids from 1), twice, and an edge no element has
    given.corners = {{2, vertices[1]}, {5, vertices[4]}};
  }
  const SharpFeaturesOfLabeledElements features = features_3d(vertices, tris, {}, given);
  EXPECT_EQ(sorted_edges({{{0, 2}}}), global_edges(features));
  EXPECT_EQ((std::vector<SurfaceVertexId>{0, 1, 2, 4}), global_corners(features)); // the diagonal's ends too
}

// In 2D, a square loop with vertices at the middles of its sides: corners where the labels of its segments change,
// at sharp angles with a feature angle, and at the ends of an open chain only if open ends are features.
TEST(SharpFeaturesOfLabeledElements, segments2d_cornersWhereLabelsChangeAtSharpAnglesAndOpenEnds)
{
  const std::vector<stk::math::Vector3d> vertices{
      {0., 0., 0.}, {0.5, 0., 0.}, {1., 0., 0.}, {1., 0.5, 0.}, {1., 1., 0.}, {0.5, 1., 0.}, {0., 1., 0.}, {0., 0.5, 0.}};
  const std::vector<SurfaceElementLabel> labels{{0}, {0}, {0}, {}, {}, {}, {}, {0}};
  std::vector<IndexedElement> segments;
  for (unsigned i = 0; i < 8; ++i)
    segments.push_back({{(i + 1) % 8, i}, labels[i]});
  auto features = [&](const std::vector<IndexedElement> & elements, const SharpFeatureRules & rules)
  { return find_sharp_features_of_labeled_elements(MPI_COMM_WORLD, 2, elements_split_across_processors(vertices, elements), {}, rules); };

  EXPECT_EQ((std::vector<SurfaceVertexId>{3, 7}), global_corners(features(segments, {})));
  EXPECT_EQ((std::vector<SurfaceVertexId>{0, 2, 3, 4, 6, 7}), global_corners(features(segments, rules_with_feature_angle(cos_of_degrees(135.)))));

  const std::vector<IndexedElement> chain(segments.begin(), segments.begin() + 3);
  EXPECT_TRUE(global_corners(features(chain, {})).empty());
  SharpFeatureRules open;
  open.areOpenEdgesFeatures = true;
  EXPECT_EQ((std::vector<SurfaceVertexId>{0, 3}), global_corners(features(chain, open)));
}

// Reported at wanted vertices, each processor gets the feature edges with either end among them and the corners among
// them, the same as reported once, whichever processors have their elements.
TEST(SharpFeaturesOfLabeledElements, cubeReportedAtWantedVertices_sameFeaturesAtThem)
{
  const auto quads = cube_quads({{{0}, {0}, {0}, {0}, {0}, {0}}});
  const SharpFeatureRules rules = rules_with_feature_angle(cos_of_degrees(135.));
  const auto elements = elements_split_across_processors(cubeVertices, quads);
  const int me = stk::parallel_machine_rank(MPI_COMM_WORLD);
  const std::vector<SurfaceVertexId> wanted{SurfaceVertexId(1 + me % 8), SurfaceVertexId(1 + (me + 3) % 8)};
  const SharpFeaturesOfLabeledElements atWanted = find_sharp_features_at_vertices(MPI_COMM_WORLD, 3, elements, {}, rules, wanted);

  std::set<IndexEdge> expectedEdges;
  for (auto & edge : cubeEdges)
    for (auto id : wanted)
      if (edge[0] + 1 == id || edge[1] + 1 == id) expectedEdges.insert(edge);
  std::vector<IndexEdge> edges;
  for (auto & edge : atWanted.edges)
    edges.push_back({{edge.vertexIds[0] - 1, edge.vertexIds[1] - 1}});
  EXPECT_EQ(std::vector<IndexEdge>(expectedEdges.begin(), expectedEdges.end()), edges);

  std::vector<SurfaceVertexId> corners;
  for (auto & corner : atWanted.corners)
    corners.push_back(corner.vertexId);
  std::vector<SurfaceVertexId> expectedCorners = wanted;
  std::sort(expectedCorners.begin(), expectedCorners.end());
  expectedCorners.erase(std::unique(expectedCorners.begin(), expectedCorners.end()), expectedCorners.end());
  EXPECT_EQ(expectedCorners, corners);
}

TEST(SharpFeaturesOfLabeledElements, elementOfTwoVerticesIn3D_throws)
{
  LabeledSurfaceElement segment{{1, 2}, {{0., 0., 0.}, {1., 0., 0.}}, {}};
  EXPECT_ANY_THROW(find_sharp_features_of_labeled_elements(MPI_COMM_WORLD, 3, {segment}, {}, {}));
}

} // namespace krino
