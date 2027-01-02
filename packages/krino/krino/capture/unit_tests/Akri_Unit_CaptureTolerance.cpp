// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_LocalGeometryOfPoint.hpp>

#include <array>
#include <cmath>
#include <optional>
#include <vector>

#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/Field.hpp>
#include <stk_mesh/base/MetaData.hpp>

#include <Akri_FieldRef.hpp>
#include <Akri_MeshSpecs.hpp>
#include <Akri_StkMeshFixture.hpp>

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
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {1., 0., 0.}};
  EXPECT_FALSE(tolerance.is_within_tolerance_at_node(0., edge[0], {edge[1]}));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge(CaptureStencil(edge), 1.e-15, std::nullopt));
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
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {0.3, 0., 0.}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(edge), 0.099, std::nullopt));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge(CaptureStencil(edge), 0.901, std::nullopt));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge(CaptureStencil(edge), 0.1, std::nullopt));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge(CaptureStencil(edge), 0.5, std::nullopt));
}

// A sub-edge half of the mesh edge it is in, relative to the mesh edge: the tolerance is twice the fraction of the
// sub-edge.
TEST(CaptureTolerance, endOfSubEdge_withinTheFractionOfTheEntityAlongIt)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> meshEdge{{0., 0., 0.}, {0.3, 0., 0.}};
  const std::vector<stk::math::Vector3d> subEdge{{0., 0., 0.}, {0.15, 0., 0.}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.19, CaptureStencil(meshEdge)));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.21, CaptureStencil(meshEdge)));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.81, CaptureStencil(meshEdge)));
}

// Where the tolerance is more than half of the edge, every crossing is captured by the nearer end; at the middle, by
// end 0 (callers order the ends for the same end whichever way the edge is given).
TEST(CaptureTolerance, endOfEdgeShorterThanTwiceTheTolerance_nearerEnd)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {0.15, 0., 0.}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(edge), 0.45, std::nullopt));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge(CaptureStencil(edge), 0.55, std::nullopt));
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(edge), 0.5, std::nullopt));
}

// A point on an edge of no length (two coincident nodes) is at both ends: the nearer, whatever the tolerance's reference
// (the edge itself, a mesh entity holding it, or a length scale); none for a tolerance that captures nothing.
TEST(CaptureTolerance, endOfEdgeOfNoLength_nearerEndInEveryMode)
{
  const std::vector<stk::math::Vector3d> edge{{0.2, 0., 0.}, {0.2, 0., 0.}};
  const std::vector<stk::math::Vector3d> meshEdge{{0., 0., 0.}, {0.3, 0., 0.}};
  EXPECT_EQ(std::nullopt, CaptureTolerance::relative(0.).captured_end_of_edge(CaptureStencil(edge), 0.3, std::nullopt));
  for (const CaptureTolerance & tolerance :
      {CaptureTolerance::relative(0.1), CaptureTolerance::relative_to_length_scale(0.1, 1.)})
  {
    for (const std::optional<CaptureStencil> & meshEntity :
        {std::optional<CaptureStencil>(), std::optional<CaptureStencil>(CaptureStencil(meshEdge))})
    {
      EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(edge), 0.3, meshEntity)) << tolerance;
      EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge(CaptureStencil(edge), 0.7, meshEntity)) << tolerance;
    }
  }
}

// A triangle that is a mesh entity is its own reference: a point is near the facet opposite vertex j where its
// weight on j is below the fraction, as the edge tolerance has measured it.
TEST(CaptureTolerance, nearFacetOfMeshTriangle_weightBelowTheFraction)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {4., 0., 0.}, {0., 1., 0.}};
  EXPECT_TRUE(tolerance.is_near_facet_of_simplex(CaptureStencil(tri), {0.5, 0.45, 0.05}, 2, std::nullopt));
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(CaptureStencil(tri), {0.5, 0.35, 0.15}, 2, std::nullopt));
}

// A leaf triangle in the corner of a mesh triangle, half its size: near its facets relative to the mesh triangle's
// diameter (2 sqrt(2)), so a point up to 0.28 from a facet is near.
TEST(CaptureTolerance, nearFacetOfLeafTriangle_relativeToTheMeshTriangle)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> meshTri{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}};
  const std::vector<stk::math::Vector3d> leaf{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  // The facet opposite vertex 2 is y = 0, and the leaf is 1 high there: the weight is the distance from it.
  EXPECT_TRUE(tolerance.is_near_facet_of_simplex(CaptureStencil(leaf), {0.4, 0.33, 0.27}, 2, CaptureStencil(meshTri)));
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(CaptureStencil(leaf), {0.4, 0.31, 0.29}, 2, CaptureStencil(meshTri)));
  // With the leaf as its own reference, only weights below the fraction would be near.
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(CaptureStencil(leaf), {0.4, 0.41, 0.19}, 2, std::nullopt));
}

// Relative to a size, the distance from the facet is compared with the fraction of the size, whatever the entity.
TEST(CaptureTolerance, nearFacetOfTet_relativeToSize)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> tet{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}, {0., 0., 2.}};
  // Weight 0.04 on vertex 3 is 0.08 above the facet z = 0; weight 0.06 is 0.12.
  EXPECT_TRUE(tolerance.is_near_facet_of_simplex(CaptureStencil(tet), {0.3, 0.3, 0.36, 0.04}, 3, std::nullopt));
  EXPECT_FALSE(tolerance.is_near_facet_of_simplex(CaptureStencil(tet), {0.3, 0.3, 0.34, 0.06}, 3, std::nullopt));
}

// A sub-edge 1 long in a mesh triangle of diameter 2 sqrt(2): its ends capture crossings within the fraction of the
// triangle's diameter, 0.28; as its own mesh edge, only within the fraction of it.
TEST(CaptureTolerance, endOfEdgeInMeshTriangle_relativeToTheTrianglesDiameter)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> meshTri{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}};
  const std::vector<stk::math::Vector3d> subEdge{{0., 0.5, 0.}, {1., 0.5, 0.}};
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.27, CaptureStencil(meshTri)));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.29, CaptureStencil(meshTri)));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.73, CaptureStencil(meshTri)));
  EXPECT_EQ(std::nullopt, tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.19, std::nullopt));
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(subEdge), 0.09, std::nullopt));
}

// A triangle that is a mesh entity: a point is at vertex i where its weight there is above 1 less the fraction, as
// snapping to a node has measured it.
TEST(CaptureTolerance, atVertexOfMeshTriangle_otherWeightsBelowTheFraction)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {4., 0., 0.}, {0., 1., 0.}};
  EXPECT_TRUE(tolerance.is_at_vertex_of_simplex(CaptureStencil(tri), {0.91, 0.05, 0.04}, 0, std::nullopt));
  EXPECT_FALSE(tolerance.is_at_vertex_of_simplex(CaptureStencil(tri), {0.89, 0.06, 0.05}, 0, std::nullopt));
}

// Relative to a size: the point's distance from the vertex against the fraction of the size.
TEST(CaptureTolerance, atVertexOfTriangle_relativeToSize)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {4., 0., 0.}, {0., 1., 0.}};
  EXPECT_TRUE(tolerance.is_at_vertex_of_simplex(CaptureStencil(tri), {0.98, 0.02, 0.}, 0, std::nullopt));  // 0.08 from vertex 0
  EXPECT_FALSE(tolerance.is_at_vertex_of_simplex(CaptureStencil(tri), {0.97, 0.03, 0.}, 0, std::nullopt)); // 0.12 from it
}

// An edge and a triangle that are mesh entities: weights below the fraction are raised to it, the others lowered in
// proportion to keep the sum, as the cut-quality estimate has kept cuts off the nodes.
TEST(CaptureTolerance, weightsKeptOffNearFacetsOfMeshEntity_raisedToTheFraction)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {1., 0., 0.}};
  const std::vector<double> edgeWeights = tolerance.weights_kept_off_near_facets(CaptureStencil(edge), {0.01, 0.99}, std::nullopt);
  EXPECT_NEAR(0.1, edgeWeights[0], 1.e-12);
  EXPECT_NEAR(0.9, edgeWeights[1], 1.e-12);

  const std::vector<stk::math::Vector3d> tri{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}};
  const std::vector<double> triWeights = tolerance.weights_kept_off_near_facets(CaptureStencil(tri), {0.02, 0.08, 0.9}, std::nullopt);
  EXPECT_NEAR(0.1, triWeights[0], 1.e-12);
  EXPECT_NEAR(0.1, triWeights[1], 1.e-12);
  EXPECT_NEAR(0.8, triWeights[2], 1.e-12);
}

TEST(CaptureTolerance, weightsKeptOffNearFacets_noneNear_unchanged)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {1., 0., 0.}};
  EXPECT_EQ((std::vector<double>{0.3, 0.7}), tolerance.weights_kept_off_near_facets(CaptureStencil(edge), {0.3, 0.7}, std::nullopt));
}

// Relative to a size: a point 0.01 from an end of an edge 2 long is moved to 0.1 from it, weight 0.05.
TEST(CaptureTolerance, weightsKeptOffNearFacets_relativeToSize)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> edge{{0., 0., 0.}, {2., 0., 0.}};
  const std::vector<double> weights = tolerance.weights_kept_off_near_facets(CaptureStencil(edge), {0.995, 0.005}, std::nullopt);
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
  EXPECT_TRUE(tolerance.are_at_same_place_in_simplex(CaptureStencil(meshEdge), {0.4, 0.6}, {0.49, 0.51}, std::nullopt));
  EXPECT_FALSE(tolerance.are_at_same_place_in_simplex(CaptureStencil(meshEdge), {0.4, 0.6}, {0.51, 0.49}, std::nullopt));

  const std::vector<stk::math::Vector3d> leafEdge{{0., 0., 0.}, {1., 0., 0.}};
  // 0.19 apart, within 0.1 of the mesh edge's 2; as its own entity, only within 0.1 of the leaf's 1.
  EXPECT_TRUE(tolerance.are_at_same_place_in_simplex(CaptureStencil(leafEdge), {0.4, 0.6}, {0.59, 0.41}, CaptureStencil(meshEdge)));
  EXPECT_FALSE(tolerance.are_at_same_place_in_simplex(CaptureStencil(leafEdge), {0.4, 0.6}, {0.59, 0.41}, std::nullopt));

  const CaptureTolerance sizeTolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  EXPECT_TRUE(sizeTolerance.are_at_same_place_in_simplex(CaptureStencil(meshEdge), {0.4, 0.6}, {0.44, 0.56}, std::nullopt));  // 0.08 apart
  EXPECT_FALSE(sizeTolerance.are_at_same_place_in_simplex(CaptureStencil(meshEdge), {0.4, 0.6}, {0.46, 0.54}, std::nullopt)); // 0.12 apart
}

// A point 0.15 from the line through a segment inside a mesh triangle of diameter 2 sqrt(2) is near with a tolerance of
// 0.1 relative to the triangle, but not relative to a size of 1, nor to the segment's own length.
TEST(CaptureTolerance, nearLineThroughSegment_relativeToTheEntityDiameter)
{
  const std::vector<stk::math::Vector3d> meshTri{{0., 0., 0.}, {2., 0., 0.}, {0., 2., 0.}};
  const std::vector<stk::math::Vector3d> segment{{0.2, 0.5, 0.}, {1.2, 0.5, 0.}};
  const stk::math::Vector3d point(0.7, 0.65, 0.);
  EXPECT_TRUE(CaptureTolerance::relative(0.1).is_near_line_through_segment(CaptureStencil(segment), point, CaptureStencil(meshTri)));
  EXPECT_FALSE(CaptureTolerance::relative_to_length_scale(0.1, 1.).is_near_line_through_segment(CaptureStencil(segment), point, CaptureStencil(meshTri)));
  EXPECT_FALSE(CaptureTolerance::relative(0.1).is_near_line_through_segment(CaptureStencil(segment), point, std::nullopt));
}

namespace {

// A flat geometry, whose distance at the midpoint is that of the linearization: only the distance of x decides.
CaptureTolerance::DistanceFromGeometry distance_from_plane_z0()
{
  return [](const stk::math::Vector3d & x) { return std::abs(x[2]); };
}

// Geometry that turns away from its linearization, as far as the search went at every location.
CaptureTolerance::DistanceFromGeometry distance_from_geometry_turning_away()
{
  return [](const stk::math::Vector3d &) { return 1.e6; };
}

const std::vector<stk::math::Vector3d> unitEdgeStencil{{0., 0., 0.}, {1., 0., 0.}};

}

// Within the tolerance of the tangent plane, strictly, as a fraction of the stencil's diameter.
TEST(CaptureTolerance, nearGeometry_plane_withinTheFractionOfTheStencil)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const auto plane = LocalGeometryOfPoint::tangent_plane({0.5, 0., 0.}, {0., 0., 1.});
  EXPECT_TRUE(tolerance.is_near_geometry({0.5, 0., 0.09}, plane, distance_from_plane_z0(), CaptureStencil(unitEdgeStencil)));
  EXPECT_TRUE(tolerance.is_near_geometry({0.52, 0., -0.09}, plane, distance_from_plane_z0(), CaptureStencil(unitEdgeStencil)));
  EXPECT_FALSE(tolerance.is_near_geometry({0.5, 0., 0.11}, plane, distance_from_plane_z0(), CaptureStencil(unitEdgeStencil)));
  const std::vector<stk::math::Vector3d> longerStencil{{0., 0., 0.}, {2., 0., 0.}};
  EXPECT_TRUE(tolerance.is_near_geometry({0.5, 0., 0.11}, plane, distance_from_plane_z0(), CaptureStencil(longerStencil)));
}

TEST(CaptureTolerance, nearGeometry_relativeToLengthScale_whateverTheStencil)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 0.5);
  const auto plane = LocalGeometryOfPoint::tangent_plane({0.5, 0., 0.}, {0., 0., 1.});
  const std::vector<stk::math::Vector3d> longStencil{{0., 0., 0.}, {100., 0., 0.}};
  EXPECT_TRUE(tolerance.is_near_geometry({0.5, 0., 0.049}, plane, distance_from_plane_z0(), CaptureStencil(longStencil)));
  EXPECT_FALSE(tolerance.is_near_geometry({0.5, 0., 0.051}, plane, distance_from_plane_z0(), CaptureStencil(longStencil)));
  EXPECT_DOUBLE_EQ(0.05, tolerance.farthest_distance_near_geometry(CaptureStencil(longStencil)));
  EXPECT_DOUBLE_EQ(0.1, CaptureTolerance::relative(0.1).farthest_distance_near_geometry(CaptureStencil(unitEdgeStencil)));
  EXPECT_EQ(std::optional<double>(0.05), tolerance.farthest_distance_near_geometry_for_every_stencil());
  EXPECT_FALSE(CaptureTolerance::relative(0.1).farthest_distance_near_geometry_for_every_stencil().has_value());
}

// A node far along the plane but close to it is near the geometry, as on an oblique face, while the plane stays flat
// between them; where the geometry turns away between them, it is not.
TEST(CaptureTolerance, nearGeometry_midpointTest_rejectsGeometryThatTurnsAway)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const auto plane = LocalGeometryOfPoint::tangent_plane({0., 0., 0.}, {0., 0., 1.});
  const stk::math::Vector3d farAlongThePlane{0.8, 0., 0.05};
  EXPECT_TRUE(tolerance.is_near_geometry(farAlongThePlane, plane, distance_from_plane_z0(), CaptureStencil(unitEdgeStencil)));
  EXPECT_FALSE(tolerance.is_near_geometry(farAlongThePlane, plane, distance_from_geometry_turning_away(), CaptureStencil(unitEdgeStencil)));
  // Close to the point, the midpoint is within the tolerance of it, so the geometry there does not matter.
  const stk::math::Vector3d closeToThePoint{0.15, 0., 0.05};
  EXPECT_TRUE(tolerance.is_near_geometry(closeToThePoint, plane, distance_from_geometry_turning_away(), CaptureStencil(unitEdgeStencil)));
}

TEST(CaptureTolerance, nearGeometry_lineAndPoint_byDistanceFromThem)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative(0.1);
  const auto line = LocalGeometryOfPoint::tangent_line({0.5, 0., 0.}, {1., 0., 0.});
  const auto noTurn = [](const stk::math::Vector3d & x) { return std::sqrt(x[1] * x[1] + x[2] * x[2]); };
  EXPECT_TRUE(tolerance.is_near_geometry({0.6, 0.06, 0.06}, line, noTurn, CaptureStencil(unitEdgeStencil)));
  EXPECT_FALSE(tolerance.is_near_geometry({0.6, 0.08, 0.08}, line, noTurn, CaptureStencil(unitEdgeStencil)));
  const auto corner = LocalGeometryOfPoint::point({0.5, 0., 0.});
  EXPECT_TRUE(tolerance.is_near_geometry({0.55, 0.05, 0.}, corner, distance_from_geometry_turning_away(), CaptureStencil(unitEdgeStencil)));
  EXPECT_FALSE(tolerance.is_near_geometry({0.58, 0.08, 0.}, corner, distance_from_geometry_turning_away(), CaptureStencil(unitEdgeStencil)));
}


namespace {

// The right tet with a nodal field of sizes: node 0 at the origin, nodes 1, 2, 3 at the unit points of x, y, z.  The
// decisions take their coordinates and nodes from it.
class NodalCaptureTolerance : public StkMeshTetFixture
{
protected:
  NodalCaptureTolerance()
  {
    stk::mesh::MetaData & meta = mMesh.mesh_meta_data();
    stk::mesh::FieldBase & field = meta.declare_field<double>(stk::topology::NODE_RANK, "nodal_size", 1);
    stk::mesh::put_field_on_mesh(field, meta.universal_part(), 1, nullptr);
    mySizes = FieldRef(field);
    if (stk::parallel_machine_size(mComm) == 1) build_mesh_from_spec(meshSpec);
  }

  bool is_serial() const { return stk::parallel_machine_size(mComm) == 1; }
  stk::mesh::Entity node(const unsigned i) const { return get_assigned_node_for_index(i); }
  void set_sizes(const std::vector<double> & sizes)
  {
    for (unsigned i = 0; i < sizes.size(); ++i)
      *field_data<double>(mySizes, node(i)) = sizes[i];
  }
  std::vector<stk::math::Vector3d> coords_of(const std::vector<unsigned> & indices) const
  {
    std::vector<stk::math::Vector3d> coords;
    for (const unsigned i : indices) coords.push_back(meshSpec.nodeLocs[i]);
    return coords;
  }
  std::vector<stk::mesh::Entity> nodes_of(const std::vector<unsigned> & indices) const
  {
    std::vector<stk::mesh::Entity> nodes;
    for (const unsigned i : indices) nodes.push_back(node(i));
    return nodes;
  }

  RightTet meshSpec;
  FieldRef mySizes;
};

}

// Nodal: a distance at a node is within the fraction of the node's own size, whatever its edges.
TEST_F(NodalCaptureTolerance, atNode_withinTheFractionOfTheNodesSize)
{
  if (!is_serial()) return;
  set_sizes({2., 1., 1., 1.});
  const CaptureTolerance tolerance = CaptureTolerance::nodal(0.1, mySizes);
  const std::vector<stk::math::Vector3d> neighbors{{100., 0., 0.}};
  EXPECT_TRUE(tolerance.is_within_tolerance_at_node(0.19, meshSpec.nodeLocs[0], neighbors, node(0)));
  EXPECT_FALSE(tolerance.is_within_tolerance_at_node(0.21, meshSpec.nodeLocs[0], neighbors, node(0)));
  EXPECT_ANY_THROW(tolerance.is_within_tolerance_at_node(0.19, meshSpec.nodeLocs[0], neighbors));
}

// The same with nodal sizes: an edge of two coincident nodes (here the same node twice) gives the nearer end.
TEST_F(NodalCaptureTolerance, endOfEdgeOfNoLength_nearerEnd)
{
  if (!is_serial()) return;
  set_sizes({1., 1., 1., 1.});
  const CaptureTolerance tolerance = CaptureTolerance::nodal(0.1, mySizes);
  const std::vector<stk::math::Vector3d> edgeCoords = coords_of({0, 0});
  const std::vector<stk::mesh::Entity> edgeNodes = nodes_of({0, 0});
  EXPECT_EQ(std::optional<int>(0), tolerance.captured_end_of_edge(CaptureStencil(edgeCoords, edgeNodes), 0.3, std::nullopt));
  EXPECT_EQ(std::optional<int>(1), tolerance.captured_end_of_edge(CaptureStencil(edgeCoords, edgeNodes), 0.7, std::nullopt));
}

TEST_F(NodalCaptureTolerance, fromAnotherTolerance_theSameFraction)
{
  EXPECT_EQ(CaptureTolerance::nodal(0.1, mySizes), CaptureTolerance::relative(0.1).with_nodal_sizes(mySizes));
  EXPECT_TRUE(CaptureTolerance::nodal(0.1, mySizes).is_nodal());
  EXPECT_FALSE(CaptureTolerance::relative_to_length_scale(0.1, 2.).is_nodal());
  EXPECT_ANY_THROW(CaptureTolerance::nodal(0.5, mySizes));
  EXPECT_ANY_THROW(CaptureTolerance::nodal(0.1, FieldRef()));
}

// On the edge from node 0 (size 1) to node 1 (size 3), the size at a point is 1 + 2 x, so a point at position p is
// captured by node 0 while p < 0.1 (1 + 2 p): at 0.12, not at 0.13, which sizes of 1 would not capture.  The triangle
// holding the edge, whose third node has size 7, gives the same sizes on the edge.
TEST_F(NodalCaptureTolerance, endOfEdge_sizeInterpolatedAtThePoint_theSameFromTheEdgeOrATriangleHoldingIt)
{
  if (!is_serial()) return;
  set_sizes({1., 3., 7., 1.});
  const CaptureTolerance tolerance = CaptureTolerance::nodal(0.1, mySizes);
  const std::vector<stk::math::Vector3d> edge{meshSpec.nodeLocs[0], meshSpec.nodeLocs[1]};
  const std::vector<stk::math::Vector3d> edgeCoords = coords_of({0, 1});
  const std::vector<stk::mesh::Entity> edgeNodes = nodes_of({0, 1});
  const std::vector<stk::math::Vector3d> triCoords = coords_of({0, 1, 2});
  const std::vector<stk::mesh::Entity> triNodes = nodes_of({0, 1, 2});
  for (const auto & entity : {CaptureStencil(edgeCoords, edgeNodes), CaptureStencil(triCoords, triNodes)})
  {
    EXPECT_EQ(0, tolerance.captured_end_of_edge(CaptureStencil(edge), 0.12, entity).value_or(-1));
    EXPECT_FALSE(tolerance.captured_end_of_edge(CaptureStencil(edge), 0.13, entity).has_value());
  }
  set_sizes({1., 1., 1., 1.});
  EXPECT_FALSE(tolerance.captured_end_of_edge(CaptureStencil(edge), 0.12, CaptureStencil(edgeCoords, edgeNodes)).has_value());
  EXPECT_ANY_THROW(tolerance.captured_end_of_edge(CaptureStencil(edge), 0.12, std::nullopt));
}

// A mesh edge is its own reference: given with its nodes, a nodal tolerance reads their sizes from it, as from the edge
// as a mesh entity; without them it cannot decide.
TEST_F(NodalCaptureTolerance, endOfMeshEdgeWithItsNodes_sizesFromTheEdgeItself)
{
  if (!is_serial()) return;
  set_sizes({1., 3., 7., 1.});
  const CaptureTolerance tolerance = CaptureTolerance::nodal(0.1, mySizes);
  const std::vector<stk::math::Vector3d> edgeCoords = coords_of({0, 1});
  const std::vector<stk::mesh::Entity> edgeNodes = nodes_of({0, 1});
  const CaptureStencil edge(edgeCoords, edgeNodes);
  EXPECT_EQ(0, tolerance.captured_end_of_edge(edge, 0.12, std::nullopt).value_or(-1));
  EXPECT_FALSE(tolerance.captured_end_of_edge(edge, 0.13, std::nullopt).has_value());
  EXPECT_EQ(tolerance.captured_end_of_edge(edge, 0.12, edge), tolerance.captured_end_of_edge(edge, 0.12, std::nullopt));
  EXPECT_ANY_THROW(tolerance.captured_end_of_edge(CaptureStencil(edgeCoords), 0.12, std::nullopt));
}

// A stencil of more nodes than a tet (here the tet's nodes and node 0 again) is not a simplex: its size is the mean of
// its nodes' sizes, (1 + 3 + 7 + 1 + 1) / 5 = 2.6, so on the edge from node 0 a point at 0.25 is captured by node 0 and
// one at 0.27 is not.
TEST_F(NodalCaptureTolerance, stencilOfMoreThanFourNodes_theMeanOfTheSizes)
{
  if (!is_serial()) return;
  set_sizes({1., 3., 7., 1.});
  const CaptureTolerance tolerance = CaptureTolerance::nodal(0.1, mySizes);
  const std::vector<stk::math::Vector3d> edge{meshSpec.nodeLocs[0], meshSpec.nodeLocs[1]};
  const std::vector<stk::math::Vector3d> coords = coords_of({0, 1, 2, 3, 0});
  const std::vector<stk::mesh::Entity> nodes = nodes_of({0, 1, 2, 3, 0});
  const CaptureStencil entity(coords, nodes);
  EXPECT_EQ(0, tolerance.captured_end_of_edge(CaptureStencil(edge), 0.25, entity).value_or(-1));
  EXPECT_FALSE(tolerance.captured_end_of_edge(CaptureStencil(edge), 0.27, entity).has_value());
}

// With every size S, a nodal tolerance decides as the tolerance relative to the length scale S.
TEST_F(NodalCaptureTolerance, uniformSizes_asTheLengthScale)
{
  if (!is_serial()) return;
  const double S = 0.7;
  set_sizes({S, S, S, S});
  const CaptureTolerance nodal = CaptureTolerance::nodal(0.1, mySizes);
  const CaptureTolerance fixed = CaptureTolerance::relative_to_length_scale(0.1, S);
  const std::vector<stk::math::Vector3d> tri = coords_of({0, 1, 2});
  const std::vector<stk::mesh::Entity> triNodes = nodes_of({0, 1, 2});
  const CaptureStencil nodalTri(tri, triNodes);
  const std::vector<stk::math::Vector3d> edge{tri[0], tri[1]};
  for (const double w : {0.01, 0.05, 0.07, 0.09, 0.2})
  {
    const std::vector<double> weights{1. - 2. * w, w, w};
    for (size_t j = 0; j < 3; ++j)
    {
      EXPECT_EQ(fixed.is_near_facet_of_simplex(CaptureStencil(tri), weights, j, std::nullopt),
          nodal.is_near_facet_of_simplex(CaptureStencil(nodalTri), weights, j, std::nullopt));
      EXPECT_EQ(fixed.is_at_vertex_of_simplex(CaptureStencil(tri), weights, j, std::nullopt),
          nodal.is_at_vertex_of_simplex(CaptureStencil(nodalTri), weights, j, std::nullopt));
    }
    EXPECT_EQ(fixed.are_at_same_place_in_simplex(CaptureStencil(tri), weights, {1., 0., 0.}, std::nullopt),
        nodal.are_at_same_place_in_simplex(CaptureStencil(nodalTri), weights, {1., 0., 0.}, std::nullopt));
    EXPECT_EQ(fixed.weights_kept_off_near_facets(CaptureStencil(tri), weights, std::nullopt),
        nodal.weights_kept_off_near_facets(CaptureStencil(nodalTri), weights, std::nullopt));
    EXPECT_EQ(fixed.captured_end_of_edge(CaptureStencil(edge), w, CaptureStencil(tri)).value_or(-1),
        nodal.captured_end_of_edge(CaptureStencil(edge), w, CaptureStencil(nodalTri)).value_or(-1));
    const stk::math::Vector3d point(0.5, w, 0.);
    EXPECT_EQ(fixed.is_near_line_through_segment(CaptureStencil(edge), point, CaptureStencil(tri)), nodal.is_near_line_through_segment(CaptureStencil(edge), point, CaptureStencil(nodalTri)));
    const auto plane = LocalGeometryOfPoint::tangent_plane({0.4, 0.4, 0.}, {0., 0., 1.});
    const stk::math::Vector3d x(0.4, 0.4, w);
    EXPECT_EQ(fixed.is_near_geometry(x, plane, distance_from_plane_z0(), CaptureStencil(tri)),
        nodal.is_near_geometry(x, plane, distance_from_plane_z0(), CaptureStencil(nodalTri)));
  }
  EXPECT_DOUBLE_EQ(fixed.farthest_distance_near_geometry(CaptureStencil(tri)), nodal.farthest_distance_near_geometry(CaptureStencil(nodalTri)));
}

// A nodal tolerance needs the nodes its decision is relative to.
TEST_F(NodalCaptureTolerance, withoutNodes_throws)
{
  if (!is_serial()) return;
  set_sizes({1., 1., 1., 1.});
  const CaptureTolerance tolerance = CaptureTolerance::nodal(0.1, mySizes);
  const auto plane = LocalGeometryOfPoint::tangent_plane({0.5, 0., 0.}, {0., 0., 1.});
  EXPECT_ANY_THROW(tolerance.is_near_geometry({0.5, 0., 0.01}, plane, distance_from_plane_z0(), CaptureStencil(unitEdgeStencil)));
  EXPECT_ANY_THROW(tolerance.farthest_distance_near_geometry(CaptureStencil(unitEdgeStencil)));
  EXPECT_FALSE(tolerance.farthest_distance_near_geometry_for_every_stencil());
}

} // namespace krino
