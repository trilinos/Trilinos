// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>
#include <Akri_Unit_MatingSurfacesDecomposition.hpp>

#include <Akri_AnalyticSurf.hpp>
#include <Akri_CaptureTolerance.hpp>
#include <Akri_MeshFacetedSurface.hpp>

#include <stk_util/parallel/Parallel.hpp>

namespace krino
{

namespace
{

constexpr double cornerTestMeshSize = 0.2;
constexpr double cornerTestCaptureTolerance = 0.1 * cornerTestMeshSize;
constexpr double cornerTestAngle = 23. * std::numbers::pi / 180.;
const stk::math::Vector3d cornerTestOffset(0.7 * 0.031, 0.031, 0.);
// The rectangle, before rotation: 1 wide, 0.5 tall, its top at y = -0.008.  A second rectangle above it, from
// y = 0.008, as a second surface.
constexpr std::array<double, 2> cornerTestLo{{-0.5, -0.508}};
constexpr std::array<double, 2> cornerTestHi{{0.5, -0.008}};
constexpr std::array<double, 2> cornerTestUpperLo{{-0.5, 0.008}};
constexpr std::array<double, 2> cornerTestUpperHi{{0.5, 0.508}};

stk::math::Vector3d placed(const double x, const double y)
{
  return cornerTestOffset +
      stk::math::Vector3d(std::cos(cornerTestAngle) * x - std::sin(cornerTestAngle) * y,
          std::sin(cornerTestAngle) * x + std::cos(cornerTestAngle) * y,
          0.);
}

stk::math::Vector3d in_rectangle_coordinates(const stk::math::Vector3d & x)
{
  const stk::math::Vector3d d = x - cornerTestOffset;
  return stk::math::Vector3d(std::cos(cornerTestAngle) * d[0] + std::sin(cornerTestAngle) * d[1],
      -std::sin(cornerTestAngle) * d[0] + std::cos(cornerTestAngle) * d[1],
      0.);
}

// A rotated rectangle as a 2D faceted surface with sharp features, counterclockwise.
std::unique_ptr<MeshFacetedSurface> rotated_rectangle(const std::array<double, 2> & lo, const std::array<double, 2> & hi)
{
  const std::vector<stk::math::Vector3d> vertices{
      placed(lo[0], lo[1]), placed(hi[0], lo[1]), placed(hi[0], hi[1]), placed(lo[0], hi[1])};
  std::vector<std::array<unsigned, 3>> segments;
  if (0 == stk::parallel_machine_rank(MPI_COMM_WORLD)) segments = {{{0, 1, 0}}, {{1, 2, 0}}, {{2, 3, 0}}, {{3, 0, 0}}};
  auto rectangle = std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 2, vertices, segments);
  rectangle->set_sharp_feature_angle(140.);
  return rectangle;
}

// The area outside the rectangle's phase, inside the rectangle by more than the capture tolerance: capture moves the
// surface by at most the tolerance, so none.
double area_outside_phase_deep_inside_rectangle(const Edge_Degeneracy_Handling edgeDegeneracyHandling, const bool withUpperRectangle)
{
  std::vector<std::unique_ptr<MeshFacetedSurface>> rectangles;
  rectangles.push_back(rotated_rectangle(cornerTestLo, cornerTestHi));
  if (withUpperRectangle) rectangles.push_back(rotated_rectangle(cornerTestUpperLo, cornerTestUpperHi));
  std::vector<const Surface *> surfaces;
  for (auto & rectangle : rectangles)
    surfaces.push_back(rectangle.get());
  MatingSurfacesDecomposition decomposition(
      matingSquareDomain, cornerTestMeshSize, surfaces.size(), edgeDegeneracyHandling, stk::topology::TRIANGLE_3_2D);
  decomposition.cdfem_support().set_capture_tolerance(
      CaptureTolerance::relative_to_length_scale(0.1, cornerTestMeshSize));
  decomposition.cdfem_support().set_max_edge_snap(0.66);
  decomposition.decompose_and_measure(surfaces);
  const double margin = cornerTestCaptureTolerance;
  return decomposition.elsewhere_volume_in_region(
      [margin](const stk::math::Vector3d & x)
      {
        const stk::math::Vector3d inRectangle = in_rectangle_coordinates(x);
        return inRectangle[0] > cornerTestLo[0] + margin && inRectangle[0] < cornerTestHi[0] - margin &&
            inRectangle[1] > cornerTestLo[1] + margin && inRectangle[1] < cornerTestHi[1] - margin;
      });
}

} // namespace

// Snapping: no element inside the rectangle, deeper than the tolerance, is outside its phase.
TEST(CaptureBesideCorners, rotatedRectangle2d_snapping_noPhaseErrorBeyondTheTolerance)
{
  for (const bool withUpperRectangle : {false, true})
    EXPECT_EQ(0., area_outside_phase_deep_inside_rectangle(SNAP_TO_INTERFACE_WHEN_QUALITY_ALLOWS_THEN_SNAP_TO_NODE, withUpperRectangle))
        << (withUpperRectangle ? "with" : "without") << " the upper rectangle";
}

// Cutting only: a background node inside the rectangle, 0.007 from its right side and 0.054 below its top, is captured
// on the side.  Being on the interface, its edge up to a node outside, across the top, has the top's crossing as one
// the signs don't show, so it is cut: the top is not represented down to the node, and no wedge deeper than the
// tolerance is outside the rectangle's phase.
TEST(CaptureBesideCorners, rotatedRectangle2d_cuttingOnly_noPhaseErrorBeyondTheTolerance)
{
  for (const bool withUpperRectangle : {false, true})
    EXPECT_EQ(0., area_outside_phase_deep_inside_rectangle(SNAP_TO_NODE, withUpperRectangle))
        << (withUpperRectangle ? "with" : "without") << " the upper rectangle";
}

// Cutting only, smooth surfaces: two circles on the lattice of size 0.2, with a capture tolerance (0.001) below the sag
// of an edge under the circle (about 0.01).  A node captured on a circle has no side, so its edges' crossings are ones
// the signs don't show; but on an edge to a node beside the circle that is not captured, the one crossing the signs at
// the ends do show is an ordinary crossing, cut where it is.  Were the multiple-crossing end tolerance (a third of the
// edge) used, where such an edge dips under the circle it would move the crossing, and the interface, onto that node:
// for these radii 0.0061 and 0.0048 from the circle, against the capture tolerance of 0.001.
TEST(CaptureBesideCorners, circles2d_cuttingOnly_interfaceNodesWithinTheToleranceOfTheCircle)
{
  constexpr double toleranceFraction = 0.005;
  constexpr double tolerance = toleranceFraction * cornerTestMeshSize;
  for (const double radius : {0.5064, 0.5146})
  {
    const Sphere circle(stk::math::Vector3d(0.013, 0.007, 0.), radius);
    const std::vector<const Surface *> surfaces{&circle};
    MatingSurfacesDecomposition decomposition(matingSquareDomain, cornerTestMeshSize, 1, SNAP_TO_NODE, stk::topology::TRIANGLE_3_2D);
    decomposition.cdfem_support().set_capture_tolerance(CaptureTolerance::relative_to_length_scale(toleranceFraction, cornerTestMeshSize));
    decomposition.decompose_and_measure(surfaces);
    EXPECT_LE(decomposition.measure_near_features(surfaces, {}, 0.).farthestInterfaceNodeFromSurfaces, tolerance * (1. + 1.e-12))
        << "radius " << radius;
  }
}

}
