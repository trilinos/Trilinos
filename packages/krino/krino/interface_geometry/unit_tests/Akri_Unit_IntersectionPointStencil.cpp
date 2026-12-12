// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <vector>

#include <gtest/gtest.h>
#include <Akri_Unit_DomainsOfPoint.hpp>

#include <Akri_SharpFeatureIntersectionPoints.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/Entity.hpp>

namespace krino {

namespace {

constexpr double tol = 1.e-3;

const stk::mesh::Entity node0(1), node1(2), node2(3), node3(4);

// The nodes at the vertices of the unit tet, a stencil that is its own mesh entity: only the weights matter.
stk::math::Vector3d coordinates_of_unit_tet_node(const stk::mesh::Entity node)
{
  const std::vector<stk::math::Vector3d> unitTet{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  return unitTet[node.local_offset() - 1];
}

void expect_reduced_stencil(std::vector<stk::mesh::Entity> nodes,
    std::vector<double> weights,
    const std::vector<stk::mesh::Entity> & goldNodes,
    const std::vector<double> & goldWeights)
{
  // The stencil as its own mesh entity, so only its weights matter: any simplex of its size.
  const std::vector<stk::math::Vector3d> unitSimplex{{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}};
  const std::vector<stk::math::Vector3d> nodeCoords(unitSimplex.begin(), unitSimplex.begin() + nodes.size());
  reduce_intersection_point_stencil(nodeCoords, nodes, weights, CaptureTolerance::relative(tol));
  EXPECT_EQ(goldNodes, nodes);
  ASSERT_EQ(goldWeights.size(), weights.size());
  for (size_t i=0; i<goldWeights.size(); ++i)
  {
    EXPECT_NEAR(goldWeights[i], weights[i], 1.e-14);
  }
}

}

TEST(IntersectionPointStencil, interiorPointAwayFromFaces_unchanged)
{
  expect_reduced_stencil({node0, node1, node2, node3}, {0.1, 0.2, 0.3, 0.4}, {node0, node1, node2, node3}, {0.1, 0.2, 0.3, 0.4});
}

TEST(IntersectionPointStencil, interiorPointNearFace_facePoint)
{
  expect_reduced_stencil({node0, node1, node2, node3}, {0.2, 0.0005, 0.3, 0.4995}, {node0, node2, node3}, {0.2/0.9995, 0.3/0.9995, 0.4995/0.9995});
}

TEST(IntersectionPointStencil, interiorPointNearEdge_edgePoint)
{
  expect_reduced_stencil({node0, node1, node2, node3}, {0.0004, 0.6, 0.0006, 0.399}, {node1, node3}, {0.6/0.999, 0.399/0.999});
}

TEST(IntersectionPointStencil, interiorPointNearNode_capturedByNode)
{
  expect_reduced_stencil({node0, node1, node2, node3}, {0.0002, 0.0003, 0.9991, 0.0004}, {node2}, {1.});
}

TEST(IntersectionPointStencil, facePointNearEdge_edgePoint)
{
  expect_reduced_stencil({node0, node1, node2}, {0.7, 0.2995, 0.0005}, {node0, node1}, {0.7/0.9995, 0.2995/0.9995});
}

TEST(IntersectionPointStencil, facePointNearNode_capturedByNode)
{
  expect_reduced_stencil({node0, node1, node2}, {0.0005, 0.999, 0.0005}, {node1}, {1.});
}

TEST(IntersectionPointStencil, edgePointNearNode_capturedByNode)
{
  expect_reduced_stencil({node0, node1}, {0.9995, 0.0005}, {node0}, {1.});
}

TEST(IntersectionPointStencil, weightAtTolerance_kept)
{
  expect_reduced_stencil({node0, node1}, {1.-tol, tol}, {node0, node1}, {1.-tol, tol});
}

TEST(IntersectionPointStencil, allWeightsBelowTolerance_nodeWithLargestWeightKept)
{
  expect_reduced_stencil({node0, node1, node2}, {0.0001, 0.0004, 0.0002}, {node1}, {1.});
}

// With a capture length scale, a weight is negligible where its node's distance is within the tolerance (0.001 of a
// length 1), whatever the size of the stencil: on an edge 10 long, weight 0.0005 is 0.005 from the other node, kept;
// on one 0.01 long, weight 0.05 is 0.0005 from it, dropped.  Relative to each edge, it is the other way.
TEST(IntersectionPointStencil, captureLengthScale_sameDistanceOnLongAndShortEdges)
{
  const CaptureTolerance lengthTolerance = CaptureTolerance::relative_to_length_scale(1.e-3, 1.);
  const std::vector<stk::math::Vector3d> longEdge{{0., 0., 0.}, {10., 0., 0.}};
  const std::vector<stk::math::Vector3d> shortEdge{{0., 0., 0.}, {0.01, 0., 0.}};
  const auto reduced = [](const std::vector<stk::math::Vector3d> & coords, std::vector<double> weights, const CaptureTolerance & tolerance)
  {
    std::vector<stk::mesh::Entity> nodes{node0, node1};
    reduce_intersection_point_stencil(coords, nodes, weights, tolerance);
    return nodes;
  };
  EXPECT_EQ((std::vector<stk::mesh::Entity>{node0, node1}), reduced(longEdge, {0.9995, 0.0005}, lengthTolerance));
  EXPECT_EQ((std::vector<stk::mesh::Entity>{node0}), reduced(shortEdge, {0.95, 0.05}, lengthTolerance));
  EXPECT_EQ((std::vector<stk::mesh::Entity>{node0}), reduced(longEdge, {0.9995, 0.0005}, CaptureTolerance::relative(1.e-3)));
  EXPECT_EQ((std::vector<stk::mesh::Entity>{node0, node1}), reduced(shortEdge, {0.95, 0.05}, CaptureTolerance::relative(1.e-3)));
}

// With a capture length scale, points are at the same place within the tolerance's distance (0.001 of a length 1):
// on an edge 10 long, weights 0.0005 apart are 0.005 apart, not repeats, though within 0.001 of the edge.
TEST(IntersectionPointStencil, captureLengthScale_repeatsWithinTheDistance)
{
  const auto coordinates_on_long_edge = [](const stk::mesh::Entity node)
  { return (node == node0) ? stk::math::Vector3d(0., 0., 0.) : stk::math::Vector3d(10., 0., 0.); };
  const IntersectionPoint a = test_intersection_point(true, {node0, node1}, {0.4, 0.6}, {0});
  const IntersectionPoint b = test_intersection_point(true, {node0, node1}, {0.4005, 0.5995}, {0});
  EXPECT_FALSE(is_captured_by_intersection_point(
      test_domain_info_3d(), a, b, CaptureTolerance::relative_to_length_scale(1.e-3, 1.), coordinates_on_long_edge));
  EXPECT_TRUE(is_captured_by_intersection_point(
      test_domain_info_3d(), a, b, CaptureTolerance::relative(1.e-3), coordinates_on_long_edge));
}

TEST(IntersectionPointStencil, sameNodesInDifferentOrder_samePoint)
{
  const IntersectionPoint a = test_intersection_point(true, {node0, node1, node2}, {0.2, 0.3, 0.5}, {0, 0});
  const IntersectionPoint b = test_intersection_point(false, {node2, node0, node1}, {0.5, 0.2, 0.3}, {0, 0});
  EXPECT_TRUE(is_same_intersection_point(a, b, tol));
}

TEST(IntersectionPointStencil, weightsWithinTolerance_samePoint)
{
  const IntersectionPoint a = test_intersection_point(true, {node0, node1}, {0.4, 0.6}, {0});
  const IntersectionPoint b = test_intersection_point(true, {node0, node1}, {0.4005, 0.5995}, {0});
  EXPECT_TRUE(is_same_intersection_point(a, b, tol));
}

TEST(IntersectionPointStencil, weightsDifferByMoreThanTolerance_differentPoints)
{
  const IntersectionPoint a = test_intersection_point(true, {node0, node1}, {0.4, 0.6}, {0});
  const IntersectionPoint b = test_intersection_point(true, {node0, node1}, {0.402, 0.598}, {0});
  EXPECT_FALSE(is_same_intersection_point(a, b, tol));
}

TEST(IntersectionPointStencil, differentDomainsOrNodes_differentPoints)
{
  const IntersectionPoint a = test_intersection_point(true, {node0, node1, node2}, {0.2, 0.3, 0.5}, {0, 0});
  EXPECT_FALSE(is_same_intersection_point(a, test_intersection_point(true, {node0, node1, node2}, {0.2, 0.3, 0.5}, {0, 0, 0}), tol));
  EXPECT_FALSE(is_same_intersection_point(a, test_intersection_point(true, {node0, node1, node3}, {0.2, 0.3, 0.5}, {0, 0}), tol));
  EXPECT_FALSE(is_same_intersection_point(a, test_intersection_point(true, {node0, node1}, {0.4, 0.6}, {0, 0}), tol));
}

TEST(IntersectionPointStencil, repeatedPoints_firstKept)
{
  std::vector<IntersectionPoint> points{test_intersection_point(true, {node0, node1}, {0.4, 0.6}, {0}),
      test_intersection_point(false, {node1, node2}, {0.5, 0.5}, {0}),
      test_intersection_point(false, {node1, node0}, {0.5995, 0.4005}, {0}),
      test_intersection_point(false, {node0, node1}, {0.45, 0.55}, {0})};
  remove_repeated_intersection_points(test_domain_info_3d(), points, CaptureTolerance::relative(tol), coordinates_of_unit_tet_node);
  ASSERT_EQ(3u, points.size());
  EXPECT_TRUE(points[0].is_owned());
  EXPECT_EQ((std::vector<stk::mesh::Entity>{node1, node2}), points[1].get_nodes());
  EXPECT_EQ((std::vector<double>{0.45, 0.55}), points[2].get_weights());
}

TEST(IntersectionPointStencil, moreOrEqualDomains_capture)
{
  const IntersectionPoint corner = test_intersection_point(true, {node0, node1, node2}, {0.3, 0.3, 0.4}, {0, 0, 0});
  const IntersectionPoint edgeCrossing = test_intersection_point(true, {node2, node0, node1}, {0.4005, 0.2995, 0.3}, {0, 0});
  EXPECT_TRUE(is_captured_by_intersection_point(test_domain_info_3d(), corner, edgeCrossing, CaptureTolerance::relative(tol), coordinates_of_unit_tet_node));
  EXPECT_TRUE(is_captured_by_intersection_point(test_domain_info_3d(), edgeCrossing, edgeCrossing, CaptureTolerance::relative(tol), coordinates_of_unit_tet_node));
  EXPECT_FALSE(is_captured_by_intersection_point(test_domain_info_3d(), edgeCrossing, corner, CaptureTolerance::relative(tol), coordinates_of_unit_tet_node));
}

TEST(IntersectionPointStencil, differentNodesOrDistantWeights_notCaptured)
{
  const IntersectionPoint corner = test_intersection_point(true, {node0, node1, node2}, {0.3, 0.3, 0.4}, {0, 0, 0});
  EXPECT_FALSE(is_captured_by_intersection_point(test_domain_info_3d(), corner, test_intersection_point(true, {node0, node1, node3}, {0.3, 0.3, 0.4}, {0, 0}), CaptureTolerance::relative(tol), coordinates_of_unit_tet_node));
  EXPECT_FALSE(is_captured_by_intersection_point(test_domain_info_3d(), corner, test_intersection_point(true, {node0, node1, node2}, {0.3, 0.302, 0.398}, {0, 0}), CaptureTolerance::relative(tol), coordinates_of_unit_tet_node));
  EXPECT_FALSE(is_captured_by_intersection_point(test_domain_info_3d(), corner, test_intersection_point(true, {node0, node1, node2}, {0.3, 0.3, 0.4}, {1, 1}), CaptureTolerance::relative(tol), coordinates_of_unit_tet_node));
}

TEST(IntersectionPointStencil, cornerThenNearbyCrossingsOfItsEdges_onlyCornerKept)
{
  std::vector<IntersectionPoint> points{
      test_intersection_point(true, {node0, node1, node2}, {0.3, 0.3, 0.4}, {0, 0, 0}),
      test_intersection_point(true, {node0, node1, node2}, {0.3005, 0.2995, 0.4}, {0, 0}),
      test_intersection_point(true, {node0, node1, node2}, {0.2995, 0.3, 0.4005}, {0, 0})};
  remove_repeated_intersection_points(test_domain_info_3d(), points, CaptureTolerance::relative(tol), coordinates_of_unit_tet_node);
  ASSERT_EQ(1u, points.size());
  EXPECT_EQ(3u, test_sorted_surfaces(points[0]).size());
}

TEST(IntersectionPointStencil, featureCodimension_singleSurfaceAndLevelSetsPerPhase)
{
  const auto codimension = [](const std::vector<int> & surfaces)
  { return domains_of_point_from_sorted_surfaces_with_repeats(test_domain_info_3d(), surfaces).get_codimension(); };
  EXPECT_EQ(1, codimension({0}));
  EXPECT_EQ(2, codimension({1, 1}));
  EXPECT_EQ(3, codimension({2, 2, 2}));
  EXPECT_EQ(1, codimension({0, 1}));
  EXPECT_EQ(2, codimension({0, 1, 2}));
  EXPECT_EQ(3, codimension({0, 1, 2, 3}));

  EXPECT_TRUE(is_corner_intersection_point(
      test_intersection_point(true, {node0, node1, node2, node3}, {0.25, 0.25, 0.25, 0.25}, {0, 0, 0})));
  EXPECT_TRUE(is_corner_intersection_point(test_intersection_point(
      true, {node0, node1, node2, node3}, {0.25, 0.25, 0.25, 0.25}, {0, 1, 2, 3})));
  EXPECT_TRUE(is_sharp_edge_intersection_point(
      test_intersection_point(true, {node0, node1, node2}, {0.2, 0.3, 0.5}, {0, 0})));
  EXPECT_TRUE(is_sharp_edge_intersection_point(
      test_intersection_point(true, {node0, node1, node2}, {0.2, 0.3, 0.5}, {0, 1, 2})));
  EXPECT_FALSE(is_corner_intersection_point(
      test_intersection_point(true, {node0, node1, node2}, {0.2, 0.3, 0.5}, {0, 1, 2})));
}

TEST(IntersectionPointStencil, nodeDomainsCapturePointDomains_countingRepeats)
{
  const auto captures = [](const std::vector<int> & nodeSurfaces, const std::vector<int> & pointSurfaces)
  {
    const DomainInfo & info = test_domain_info_3d();
    return do_node_domains_capture_point_domains(info,
        domains_of_point_from_sorted_surfaces_with_repeats(info, nodeSurfaces),
        domains_of_point_from_sorted_surfaces_with_repeats(info, pointSurfaces));
  };
  EXPECT_TRUE(captures({0, 0, 0}, {0, 0}));
  EXPECT_TRUE(captures({0, 0}, {0, 0}));
  EXPECT_FALSE(captures({0}, {0, 0}));
  EXPECT_FALSE(captures({0, 0}, {0, 0, 0}));
  EXPECT_TRUE(captures({0, 1, 2, 3}, {1, 2, 3}));
  EXPECT_FALSE(captures({0, 1, 2}, {1, 2, 3}));
  EXPECT_FALSE(captures({}, {0}));
}

} // namespace krino
