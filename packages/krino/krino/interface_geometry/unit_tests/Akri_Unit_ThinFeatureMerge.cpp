// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_ThinFeatureMerge.hpp>

#include <cmath>
#include <optional>
#include <vector>

#include <stk_math/StkVector.hpp>

namespace krino
{

namespace {

// Two surfaces, each a patch, a curve and a corner.  Priority: corner 0, corner 1, curve 0, curve 1, patch 0, patch 1.
class ThinFeatureMergeTwoSurfaces : public ::testing::Test
{
protected:
  const DomainInfo info{DomainInfo::one_domain_of_each_dimension_per_surface(3, 2)};
  const CaptureTolerance tolerance{CaptureTolerance::relative(0.1)};
  const DomainsOfPoint onNothing;

  DomainsOfPoint on_patch(const int surface) const
  {
    return DomainsOfPoint({info.domain_of_surface_with_dimension(surface, 2)}, 1);
  }
  DomainsOfPoint on_curve(const int surface) const
  {
    return DomainsOfPoint({info.domain_of_surface_with_dimension(surface, 1)}, 2);
  }

  // A plane z = height, as the geometry of a point at location on it.
  static GeometryOfDomains plane_at_height(const DomainsOfPoint & domains,
      const stk::math::Vector3d & location,
      const double height)
  {
    return {domains,
        LocalGeometryOfPoint::tangent_plane(location, {0., 0., 1.}),
        [height](const stk::math::Vector3d & x) { return std::abs(x[2] - height); }};
  }

  // The crossing of the edge from the origin to (1, 0, endHeight) with the plane z = height, on these domains.
  static GeometryOfDomains crossing_of_edge(const DomainsOfPoint & domains, const double endHeight, const double height)
  {
    const double position = height / endHeight;
    return plane_at_height(domains, {position, 0., height}, height);
  }

  static std::vector<stk::math::Vector3d> edge_to(const double endHeight)
  {
    return {{0., 0., 0.}, {1., 0., endHeight}};
  }
};

}

// The edge is nearly parallel to the plane: the crossing is half the edge from either node, but each node is 0.05 from
// the plane, within 0.1 of the edge.  So a node on the other surface's patch, with priority, absorbs it.
TEST_F(ThinFeatureMergeTwoSurfaces, obliqueEdge_nodeOnHigherPriorityOtherSurface_absorbs)
{
  const DomainsOfPoint onPatch0 = on_patch(0);
  const ThinFeatureMerge merge = decide_thin_feature_merge(
      info, tolerance, crossing_of_edge(on_patch(1), 0.1, 0.05), CaptureStencil(edge_to(0.1)), edge_to(0.1), {&onPatch0, &onNothing}, std::nullopt);
  EXPECT_EQ(ThinFeatureMergeAction::ABSORB_INTO_NODE, merge.action);
  EXPECT_EQ(0u, merge.node);
}

TEST_F(ThinFeatureMergeTwoSurfaces, nodeOfLowerPriority_keeps)
{
  const DomainsOfPoint onPatch1 = on_patch(1);
  const ThinFeatureMerge merge = decide_thin_feature_merge(
      info, tolerance, crossing_of_edge(on_patch(0), 0.1, 0.05), CaptureStencil(edge_to(0.1)), edge_to(0.1), {&onPatch1, &onNothing}, std::nullopt);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP, merge.action);
}

// A node on the curve of the point's own surface has priority, but the curve bounds the patch: that is for the
// capture and sharp-feature rules.
TEST_F(ThinFeatureMergeTwoSurfaces, nodeOnGeometryThatMeetsThePoints_keeps)
{
  const DomainsOfPoint onCurve1 = on_curve(1);
  const ThinFeatureMerge merge = decide_thin_feature_merge(
      info, tolerance, crossing_of_edge(on_patch(1), 0.1, 0.05), CaptureStencil(edge_to(0.1)), edge_to(0.1), {&onCurve1, &onNothing}, std::nullopt);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP, merge.action);
}

TEST_F(ThinFeatureMergeTwoSurfaces, nodeBeyondTheTolerance_keeps)
{
  const DomainsOfPoint onPatch0 = on_patch(0);
  const ThinFeatureMerge merge = decide_thin_feature_merge(
      info, tolerance, crossing_of_edge(on_patch(1), 0.3, 0.15), CaptureStencil(edge_to(0.3)), edge_to(0.3), {&onPatch0, &onNothing}, std::nullopt);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP, merge.action);
}

TEST_F(ThinFeatureMergeTwoSurfaces, geometryTurningAwayBetweenNodeAndPoint_keeps)
{
  const DomainsOfPoint onPatch0 = on_patch(0);
  GeometryOfDomains point = crossing_of_edge(on_patch(1), 0.1, 0.05);
  point.distanceFrom = [](const stk::math::Vector3d &) { return 1.e6; };
  const ThinFeatureMerge merge =
      decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge_to(0.1)), edge_to(0.1), {&onPatch0, &onNothing}, std::nullopt);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP, merge.action);
}

TEST_F(ThinFeatureMergeTwoSurfaces, twoNodesCanAbsorb_higherPriorityFirst)
{
  const DomainsOfPoint onPatch0 = on_patch(0);
  const DomainsOfPoint onCurve0 = on_curve(0);
  const GeometryOfDomains point = crossing_of_edge(on_patch(1), 0.1, 0.05);
  EXPECT_EQ(1u, decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge_to(0.1)), edge_to(0.1), {&onPatch0, &onCurve0}, std::nullopt).node);
  EXPECT_EQ(0u, decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge_to(0.1)), edge_to(0.1), {&onCurve0, &onPatch0}, std::nullopt).node);
}

// The crossing of z = 0.05 on the edge to (1, 0, 0.08) is 0.05 from the origin's node and 0.03 from the other.
TEST_F(ThinFeatureMergeTwoSurfaces, twoNodesOfEqualPriorityCanAbsorb_nearerFirstWhateverTheOrder)
{
  const DomainsOfPoint onPatch0 = on_patch(0);
  const GeometryOfDomains point = crossing_of_edge(on_patch(1), 0.08, 0.05);
  const std::vector<stk::math::Vector3d> edge = edge_to(0.08);
  const std::vector<stk::math::Vector3d> reversedEdge{edge[1], edge[0]};
  EXPECT_EQ(1u, decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge), edge, {&onPatch0, &onPatch0}, std::nullopt).node);
  EXPECT_EQ(0u, decide_thin_feature_merge(info, tolerance, point, CaptureStencil(reversedEdge), reversedEdge, {&onPatch0, &onPatch0}, std::nullopt).node);
}

// Both nodes are 0.05 from the plane: the one with the lower coordinates, in either order.
TEST_F(ThinFeatureMergeTwoSurfaces, twoNodesEquallyNear_lowerCoordinatesFirstWhateverTheOrder)
{
  const DomainsOfPoint onPatch0 = on_patch(0);
  const GeometryOfDomains point = crossing_of_edge(on_patch(1), 0.1, 0.05);
  const std::vector<stk::math::Vector3d> edge = edge_to(0.1);
  const std::vector<stk::math::Vector3d> reversedEdge{edge[1], edge[0]};
  EXPECT_EQ(0u, decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge), edge, {&onPatch0, &onPatch0}, std::nullopt).node);
  EXPECT_EQ(1u, decide_thin_feature_merge(info, tolerance, point, CaptureStencil(reversedEdge), reversedEdge, {&onPatch0, &onPatch0}, std::nullopt).node);
}

TEST_F(ThinFeatureMergeTwoSurfaces, nodesOnNoGeometry_droppedForNearbyHigherPriorityGeometry)
{
  const GeometryOfDomains point = crossing_of_edge(on_patch(1), 1., 0.5);
  const std::vector<stk::math::Vector3d> edge = edge_to(1.);
  const stk::math::Vector3d & location = point.local.location();
  const stk::math::Vector3d below{location[0], location[1], 0.45};
  const stk::math::Vector3d farBelow{location[0], location[1], 0.3};

  EXPECT_EQ(ThinFeatureMergeAction::DROP_FOR_NEARBY_GEOMETRY,
      decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge), edge, {&onNothing, &onNothing},
          plane_at_height(on_patch(0), below, 0.45)).action);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP,
      decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge), edge, {&onNothing, &onNothing},
          plane_at_height(on_patch(0), farBelow, 0.3)).action);
  // Geometry without priority over the point's, or that meets it, takes nothing.
  const DomainsOfPoint onPatch1 = on_patch(1);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP,
      decide_thin_feature_merge(info, tolerance, crossing_of_edge(on_patch(0), 1., 0.5), CaptureStencil(edge), edge, {&onNothing, &onNothing},
          plane_at_height(onPatch1, below, 0.45)).action);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP,
      decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge), edge, {&onNothing, &onNothing},
          plane_at_height(on_curve(1), below, 0.45)).action);
  EXPECT_EQ(ThinFeatureMergeAction::KEEP,
      decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge), edge, {&onNothing, &onNothing}, std::nullopt).action);
}

TEST_F(ThinFeatureMergeTwoSurfaces, nodeCanAbsorbAndGeometryCanTake_absorbs)
{
  const DomainsOfPoint onPatch0 = on_patch(0);
  const GeometryOfDomains point = crossing_of_edge(on_patch(1), 0.1, 0.05);
  const stk::math::Vector3d & location = point.local.location();
  const ThinFeatureMerge merge = decide_thin_feature_merge(info, tolerance, point, CaptureStencil(edge_to(0.1)), edge_to(0.1), {&onPatch0, &onNothing},
      plane_at_height(on_curve(0), {location[0], location[1], 0.04}, 0.04));
  EXPECT_EQ(ThinFeatureMergeAction::ABSORB_INTO_NODE, merge.action);
}

}
