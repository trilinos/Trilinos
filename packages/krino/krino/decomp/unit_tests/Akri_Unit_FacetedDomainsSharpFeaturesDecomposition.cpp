// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <array>
#include <memory>
#include <optional>
#include <vector>

#include <gtest/gtest.h>
#include <Akri_Unit_MatingSurfacesDecomposition.hpp>

#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_Unit_MatingFacetedSurfaces.hpp>

namespace krino
{

namespace
{

// The halves of the rotated cuboid (or rectangle in 2D) respecting the sharp features where their domains
// meet, with sharp features at the feature angle too, if given.
std::array<std::unique_ptr<MeshFacetedSurface>, 2> halves_respecting_where_domains_meet(
    const bool is2D, const std::optional<double> featureAngle)
{
  auto halves = is2D ?
      mating_halves_of_rectangle(matingRectangleCenter, matingRectangleDimensions, matingRectangleAngle, true) :
      mating_halves_of_cuboid(matingCuboid, true);
  if (featureAngle)
    for (auto & half : halves)
      half->set_sharp_feature_angle(*featureAngle);
  MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet({halves[0].get(), halves[1].get()});
  return halves;
}

MatingDecompositionMeasures decompose_halves_respecting_where_domains_meet(const bool is2D,
    const std::optional<double> featureAngle,
    const Edge_Degeneracy_Handling edgeDegeneracyHandling)
{
  const auto halves = halves_respecting_where_domains_meet(is2D, featureAngle);
  MatingSurfacesDecomposition decomposition(is2D ? matingSquareDomain : matingDomain,
      0.2,
      2,
      edgeDegeneracyHandling,
      is2D ? stk::topology::TRIANGLE_3_2D : stk::topology::TETRAHEDRON_4);
  return decomposition.decompose_and_measure({halves[0].get(), halves[1].get()});
}

// The area (length in 2D) of the interface between the halves: each half's interface includes it, and
// all the interfaces include it once.
double area_between_halves(const MatingDecompositionMeasures & measures)
{
  return measures.phaseInterfaceAreas[0] + measures.phaseInterfaceAreas[1] - measures.allInterfacesArea;
}

constexpr double exactMiddleFaceArea = 1.0 * 0.7; // matingCuboidDimensions[0] * matingCuboidDimensions[1]
constexpr double exactMiddleSegmentLength = 1.0; // matingRectangleDimensions[0]

} // namespace

// With the sharp features where the domains meet and those at a feature angle of 135 degrees, which include
// the edges of the halves, the halves of the rotated cuboid are exact, as with the feature angle alone.
TEST(HeavyFacetedDomainsSharpFeaturesDecomposition, halvesOfRotatedCuboidWithFeatureAngle_snapping_exactVolumesAndAreas)
{
  expect_halves_of_cuboid(
      decompose_halves_respecting_where_domains_meet(false, 135., SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE),
      1.e-10);
}

TEST(HeavyFacetedDomainsSharpFeaturesDecomposition, halvesOfRotatedCuboidWithFeatureAngle_cuttingOnly_volumesAndAreasAsForOneSurface)
{
  expect_halves_of_cuboid(decompose_halves_respecting_where_domains_meet(false, 135., SNAP_TO_NODE), 1.e-5);
}

// Without a feature angle only the topology is respected: the junction of the halves and the elsewhere phase
// (the edges of the middle face) is captured, but not its corners, where it only turns, nor the other edges of
// the halves.  So the middle face is within 2% (without the junction, 32% low), and the volumes are not exact.
TEST(HeavyFacetedDomainsSharpFeaturesDecomposition, halvesOfRotatedCuboidWithoutFeatureAngle_snapping_middleFaceNearlyExact)
{
  const MatingDecompositionMeasures measures = decompose_halves_respecting_where_domains_meet(
      false, std::nullopt, SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE);
  EXPECT_NEAR(exactMiddleFaceArea, area_between_halves(measures), 2.e-2 * exactMiddleFaceArea);
  EXPECT_LT(0., measures.worstQuality);
}

// Only cutting, the middle face is within 3% (without the junction, 20% low): with only topological features cut,
// multiple crossings are cut coarsely (multiple_crossing_end_tolerance), so those just beside the junction aren't.
TEST(HeavyFacetedDomainsSharpFeaturesDecomposition, halvesOfRotatedCuboidWithoutFeatureAngle_cuttingOnly_middleFaceNearlyExact)
{
  const MatingDecompositionMeasures measures =
      decompose_halves_respecting_where_domains_meet(false, std::nullopt, SNAP_TO_NODE);
  EXPECT_NEAR(exactMiddleFaceArea, area_between_halves(measures), 3.e-2 * exactMiddleFaceArea);
  EXPECT_LT(0., measures.worstQuality);
}

// In 2D the junction is the ends of the middle segment, corners where the labels change, so without a feature
// angle the middle segment is within 0.5% (multiple crossings just beside the junction aren't cut, as only
// topological features are cut), and with one of 135 degrees the halves are exact.
TEST(HeavyFacetedDomainsSharpFeaturesDecomposition, halvesOfRotatedRectangleWithoutFeatureAngle_middleSegmentNearlyExact)
{
  for (auto edgeDegeneracyHandling : {SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, SNAP_TO_NODE})
  {
    const MatingDecompositionMeasures measures =
        decompose_halves_respecting_where_domains_meet(true, std::nullopt, edgeDegeneracyHandling);
    EXPECT_NEAR(exactMiddleSegmentLength, area_between_halves(measures), 5.e-3 * exactMiddleSegmentLength);
    EXPECT_LT(0., measures.worstQuality);
  }
}

// Cutting only, the mesh node at (-0.5, -1/6) has two crossings of the second half on an edge from it, at 0.26 and 0.28
// of the edge: the multiple-crossing end tolerance (0.33 of the edge, as no feature angle is set) puts them at the
// node, though beyond the capture tolerance.  The node is on them in its domains, but not in its domains within the
// capture tolerance.
TEST(FacetedDomainsSharpFeaturesDecomposition, halvesOfRotatedRectangleWithoutFeatureAngle_cuttingOnly_nodeAbsorbedByEndToleranceOnlyInItsDomains)
{
  const auto halves = halves_respecting_where_domains_meet(true, std::nullopt);
  MatingSurfacesDecomposition decomposition(matingSquareDomain, 0.2, 2, SNAP_TO_NODE, stk::topology::TRIANGLE_3_2D);
  decomposition.decompose_and_measure({halves[0].get(), halves[1].get()});
  const SubElementNode * node = decomposition.decomposed_mesh_node_at(stk::math::Vector3d(-0.5, -1./6., 0.));
  if (node)
  {
    EXPECT_FALSE(node->get_node_domains().is_empty());
    EXPECT_LT(node->get_node_domains_within_capture_tolerance().get_sorted_domains().size(),
        node->get_node_domains().get_sorted_domains().size());
  }
}

TEST(HeavyFacetedDomainsSharpFeaturesDecomposition, halvesOfRotatedRectangleWithFeatureAngle_exactAreasAndLengths)
{
  expect_halves_of_rectangle(
      decompose_halves_respecting_where_domains_meet(true, 135., SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE),
      1.e-10);
  expect_halves_of_rectangle(decompose_halves_respecting_where_domains_meet(true, 135., SNAP_TO_NODE), 1.e-5);
}

} // namespace krino
