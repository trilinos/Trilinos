// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_CaptureTolerance.hpp>

#include <array>
#include <optional>
#include <vector>

#include <stk_math/StkVector.hpp>

namespace krino
{

// At a node with edges 2 and 3 long, a distance is within the fraction of the shortest, strictly.
TEST(CaptureTolerance, atNode_withinTheFractionOfTheShortestEdge)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const stk::math::Vector3d node(0., 0., 0.);
  const std::vector<stk::math::Vector3d> neighbors{{2., 0., 0.}, {0., 3., 0.}};
  EXPECT_TRUE(tolerance.is_within_tolerance_at_node(0.19, node, neighbors));
  EXPECT_FALSE(tolerance.is_within_tolerance_at_node(0.21, node, neighbors));
  EXPECT_FALSE(tolerance.is_within_tolerance_at_node(0.2, node, neighbors)); // strictly within
  EXPECT_FALSE(tolerance.is_within_tolerance_at_node(0., node, {}));          // no edges
}

TEST(CaptureTolerance, relativeToSize_withinTheFractionOfTheSizeWhateverTheEdges)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 0.5);
  const stk::math::Vector3d node(0., 0., 0.);
  EXPECT_TRUE(tolerance.is_within_tolerance_at_node(0.049, node, {{100., 0., 0.}}));
  EXPECT_FALSE(tolerance.is_within_tolerance_at_node(0.051, node, {{1.e-3, 0., 0.}}));
}

TEST(CaptureTolerance, negativeOrHalfRelativeFractionOrNonPositiveSize_throws)
{
  EXPECT_ANY_THROW(CaptureTolerance::relative(-0.1));
  EXPECT_ANY_THROW(CaptureTolerance::relative(0.5));
  EXPECT_NO_THROW(CaptureTolerance::relative(0.49));
  EXPECT_ANY_THROW(CaptureTolerance::relative_to_length_scale(0.1, 0.));
}

TEST(CaptureTolerance, withLengthScale_theSameFractionOfTheLength)
{
  EXPECT_EQ(CaptureTolerance::relative_to_length_scale(0.1, 2.), CaptureTolerance::relative(0.1).with_length_scale(2.));
  EXPECT_EQ(CaptureTolerance::relative_to_length_scale(0.1, 3.),
      CaptureTolerance::relative_to_length_scale(0.1, 2.).with_length_scale(3.));
}

TEST(CaptureTolerance, zeroFraction_capturesNothing)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.);
  EXPECT_FALSE(tolerance.captures_anything());
  EXPECT_TRUE(CaptureTolerance::roundoff().captures_anything());
  const std::array<stk::math::Vector3d, 2> edge{{{0., 0., 0.}, {1., 0., 0.}}};
  EXPECT_FALSE(tolerance.is_within_tolerance_at_node(0., edge[0], {edge[1]}));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge_in_mesh_entity(edge, 1.e-15, std::nullopt));
}

// The crossing search is finer than the tolerance, and at most 1e-6.
TEST(CaptureTolerance, crossingSearchPrecision_aTenthOfTheFractionAtMost1em6)
{
  EXPECT_DOUBLE_EQ(1.e-6, CaptureTolerance::relative(1.e-3).crossing_search_precision());
  EXPECT_DOUBLE_EQ(1.e-13, CaptureTolerance::relative(1.e-12).crossing_search_precision());
}

// On a mesh edge (its own reference), a crossing within the fraction of the edge from an end is captured by that end,
// as the edge tolerance has captured ends.
TEST(CaptureTolerance, endOfMeshEdge_withinTheFractionOfTheEdge)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::array<stk::math::Vector3d, 2> edge{{{0., 0., 0.}, {0.3, 0., 0.}}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge_in_mesh_entity(edge, 0.099, std::nullopt));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge_in_mesh_entity(edge, 0.901, std::nullopt));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge_in_mesh_entity(edge, 0.1, std::nullopt));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge_in_mesh_entity(edge, 0.5, std::nullopt));
}

// A sub-edge half of the mesh edge it is in, relative to the mesh edge: the tolerance is twice the fraction of the
// sub-edge.
TEST(CaptureTolerance, endOfSubEdge_withinTheFractionOfTheEntityAlongIt)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> meshEdge{{0., 0., 0.}, {0.3, 0., 0.}};
  const std::array<stk::math::Vector3d, 2> subEdge{{{0., 0., 0.}, {0.15, 0., 0.}}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.19, meshEdge));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.21, meshEdge));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.81, meshEdge));
}

// Where the tolerance is more than half of the edge, every crossing is captured by the nearer end.
TEST(CaptureTolerance, endOfEdgeShorterThanTwiceTheTolerance_nearerEnd)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::array<stk::math::Vector3d, 2> edge{{{0., 0., 0.}, {0.15, 0., 0.}}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge_in_mesh_entity(edge, 0.45, std::nullopt));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge_in_mesh_entity(edge, 0.55, std::nullopt));
}

// A triangle that is a mesh entity is its own reference: a point is near the facet opposite vertex j where its
// weight on j is below the fraction, as the edge tolerance has measured it.
TEST(CaptureTolerance, nearFacetOfMeshTriangle_weightBelowTheFraction)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {4., 0., 0.}, {0., 1., 0.}};
  EXPECT_TRUE(tolerance.is_near_facet_of_simplex(tri, {0.5, 0.45, 0.05}, 2, std::nullopt));
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(tri, {0.5, 0.35, 0.15}, 2, std::nullopt));
}

// A leaf triangle in the corner of a mesh triangle, half its size: near its facets relative to the mesh triangle's
// diameter (2 sqrt(2)), so a point up to 0.28 from a facet is near.
TEST(CaptureTolerance, nearFacetOfLeafTriangle_relativeToTheMeshTriangle)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> meshTri{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}};
  const std::vector<stk::math::Vector3d> leaf{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  // The facet opposite vertex 2 is y = 0, and the leaf is 1 high there: the weight is the distance from it.
  EXPECT_TRUE(tolerance.is_near_facet_of_simplex(leaf, {0.4, 0.33, 0.27}, 2, meshTri));
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(leaf, {0.4, 0.31, 0.29}, 2, meshTri));
  // With the leaf as its own reference, only weights below the fraction would be near.
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(leaf, {0.4, 0.41, 0.19}, 2, std::nullopt));
}

// Relative to a size, the distance from the facet is compared with the fraction of the size, whatever the entity.
TEST(CaptureTolerance, nearFacetOfTet_relativeToSize)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> tet{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}, {0., 0., 2.}};
  // Weight 0.04 on vertex 3 is 0.08 above the facet z = 0; weight 0.06 is 0.12.
  EXPECT_TRUE(tolerance.is_near_facet_of_simplex(tet, {0.3, 0.3, 0.36, 0.04}, 3, std::nullopt));
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(tet, {0.3, 0.3, 0.34, 0.06}, 3, std::nullopt));
}

// A sub-edge 1 long in a mesh triangle of diameter 2 sqrt(2): its ends capture crossings within the fraction of the
// triangle's diameter, 0.28; as its own mesh edge, only within the fraction of it.
TEST(CaptureTolerance, endOfEdgeInMeshTriangle_relativeToTheTrianglesDiameter)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> meshTri{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}};
  const std::array<stk::math::Vector3d, 2> subEdge{{{0., 0.5, 0.}, {1., 0.5, 0.}}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.27, meshTri));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.29, meshTri));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.73, meshTri));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.19, std::nullopt));
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge_in_mesh_entity(subEdge, 0.09, std::nullopt));
}

// A triangle that is a mesh entity: a point is at vertex i where its weight there is above 1 less the fraction, as
// snapping to a node has measured it.
TEST(CaptureTolerance, atVertexOfMeshTriangle_otherWeightsBelowTheFraction)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {4., 0., 0.}, {0., 1., 0.}};
  EXPECT_TRUE(tolerance.is_at_vertex_of_simplex(tri, {0.91, 0.05, 0.04}, 0, std::nullopt));
  EXPECT_FALSE(tolerance.is_at_vertex_of_simplex(tri, {0.89, 0.06, 0.05}, 0, std::nullopt));
}

// Relative to a size: the point's distance from the vertex against the fraction of the size.
TEST(CaptureTolerance, atVertexOfTriangle_relativeToSize)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {4., 0., 0.}, {0., 1., 0.}};
  EXPECT_TRUE(tolerance.is_at_vertex_of_simplex(tri, {0.98, 0.02, 0.}, 0, std::nullopt));  // 0.08 from vertex 0
  EXPECT_FALSE(tolerance.is_at_vertex_of_simplex(tri, {0.97, 0.03, 0.}, 0, std::nullopt)); // 0.12 from it
}

// An edge and a triangle that are mesh entities: weights below the fraction are raised to it, the others lowered in
// proportion to keep the sum, as the cut-quality estimate has kept cuts off the nodes.
TEST(CaptureTolerance, weightsKeptOffNearFacetsOfMeshEntity_raisedToTheFraction)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {1., 0., 0.}};
  const std::vector<double> edgeWeights = tolerance.weights_kept_off_near_facets(edge, {0.01, 0.99}, std::nullopt);
  EXPECT_NEAR(0.1, edgeWeights[0], 1.e-12);
  EXPECT_NEAR(0.9, edgeWeights[1], 1.e-12);

  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  const std::vector<double> triWeights = tolerance.weights_kept_off_near_facets(tri, {0.02, 0.08, 0.9}, std::nullopt);
  EXPECT_NEAR(0.1, triWeights[0], 1.e-12);
  EXPECT_NEAR(0.1, triWeights[1], 1.e-12);
  EXPECT_NEAR(0.8, triWeights[2], 1.e-12);
}

TEST(CaptureTolerance, weightsKeptOffNearFacets_noneNear_unchanged)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {1., 0., 0.}};
  EXPECT_EQ((std::vector<double>{0.3, 0.7}), tolerance.weights_kept_off_near_facets(edge, {0.3, 0.7}, std::nullopt));
}

// Relative to a size: a point 0.01 from an end of an edge 2 long is moved to 0.1 from it, weight 0.05.
TEST(CaptureTolerance, weightsKeptOffNearFacets_relativeToSize)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {2., 0., 0.}};
  const std::vector<double> weights = tolerance.weights_kept_off_near_facets(edge, {0.995, 0.005}, std::nullopt);
  EXPECT_NEAR(0.95, weights[0], 1.e-12);
  EXPECT_NEAR(0.05, weights[1], 1.e-12);
}

// Two points on a mesh edge are at the same place where each weight differs by less than the fraction, as repeated
// points have been found; in a leaf edge half the mesh edge, relative to the mesh edge; relative to a size, by their
// distance.
TEST(CaptureTolerance, samePlaceInSimplex_weightsOrDistance)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> meshEdge{{0., 0., 0.}, {2., 0., 0.}};
  EXPECT_TRUE(tolerance.are_at_same_place_in_simplex(meshEdge, {0.4, 0.6}, {0.49, 0.51}, std::nullopt));
  EXPECT_FALSE(tolerance.are_at_same_place_in_simplex(meshEdge, {0.4, 0.6}, {0.51, 0.49}, std::nullopt));

  const std::vector<stk::math::Vector3d> leafEdge{{0., 0., 0.}, {1., 0., 0.}};
  // 0.19 apart, within 0.1 of the mesh edge's 2; as its own entity, only within 0.1 of the leaf's 1.
  EXPECT_TRUE(tolerance.are_at_same_place_in_simplex(leafEdge, {0.4, 0.6}, {0.59, 0.41}, meshEdge));
  EXPECT_FALSE(tolerance.are_at_same_place_in_simplex(leafEdge, {0.4, 0.6}, {0.59, 0.41}, std::nullopt));

  const CaptureTolerance sizeTolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  EXPECT_TRUE(sizeTolerance.are_at_same_place_in_simplex(meshEdge, {0.4, 0.6}, {0.44, 0.56}, std::nullopt));  // 0.08 apart
  EXPECT_FALSE(sizeTolerance.are_at_same_place_in_simplex(meshEdge, {0.4, 0.6}, {0.46, 0.54}, std::nullopt)); // 0.12 apart
}

// A point 0.15 from the line through a segment inside a mesh triangle of diameter 2 sqrt(2) is near with a tolerance of
// 0.1 relative to the triangle, but not relative to a size of 1, nor to the segment's own length.
TEST(CaptureTolerance, nearLineThroughSegment_relativeToTheEntityDiameter)
{
  const std::vector<stk::math::Vector3d> meshTri{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}};
  const std::array<stk::math::Vector3d, 2> segment{{{0.2, 0.5, 0.}, {1.2, 0.5, 0.}}};
  const stk::math::Vector3d point(0.7, 0.65, 0.);
  EXPECT_TRUE(CaptureTolerance::relative(0.1).is_near_line_through_segment(segment, point, meshTri));
  EXPECT_FALSE(CaptureTolerance::relative_to_length_scale(0.1, 1.).is_near_line_through_segment(segment, point, meshTri));
  EXPECT_FALSE(CaptureTolerance::relative(0.1).is_near_line_through_segment(segment, point, std::nullopt));
}

} // namespace krino
