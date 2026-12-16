// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <optional>
#include <string>

#include <gtest/gtest.h>

#include <Akri_InitialMeshSmoothing.hpp>
#include <Akri_Parser.hpp>
#include <Akri_Region_Parser.hpp>
#include <Akri_YAML.hpp>
#include <stk_util/environment/RuntimeDoomed.hpp>

namespace krino {
namespace {

#ifdef KRINO_HAVE_YAML

// Region_Parser::parse_initial_mesh_smoothing reads the region's smooth_initial_mesh.  RuntimeDoomedAdHoc
// increments a process-global counter rather than throwing: error cases check that it grew, the others
// that it did not.
InitialMeshSmoothing parse_smoothing_of_region(const std::string & regionYaml)
{
  return Region_Parser::parse_initial_mesh_smoothing(Parser::Node(YAML::Load(regionYaml)));
}

void expect_smoothing(const InitialMeshSmoothing & smoothing, const bool smooth, const bool boundaryNodesSlide,
    const std::optional<double> sharpFeatureAngleInDegrees)
{
  EXPECT_EQ(smooth, smoothing.smooth);
  EXPECT_EQ(boundaryNodesSlide, smoothing.boundaryNodesSlide);
  EXPECT_EQ(sharpFeatureAngleInDegrees, smoothing.sharpFeatureAngleInDegrees);
}

TEST(InitialMeshSmoothingParser, absent_noSmoothing)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  expect_smoothing(parse_smoothing_of_region("name: region1\n"), false, true, std::nullopt);
  EXPECT_EQ(oldDoomedCount, stk::get_doomed_count());
}

// true, or a block without boundary_nodes, slides the boundary nodes respecting the topology only: sharp features
// are asked for with boundary_nodes, whatever the region's sharp_feature_angle.
TEST(InitialMeshSmoothingParser, trueOrEmptyBlock_slidingRespectingTheTopologyOnly)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  expect_smoothing(parse_smoothing_of_region("smooth_initial_mesh: true\n"), true, true, std::nullopt);
  expect_smoothing(parse_smoothing_of_region("smooth_initial_mesh: false\n"), false, true, std::nullopt);
  expect_smoothing(parse_smoothing_of_region("name: region1\nsmooth_initial_mesh:\n"), true, true, std::nullopt);
  expect_smoothing(parse_smoothing_of_region("sharp_feature_angle: 120\nsmooth_initial_mesh: true\n"), true, true, std::nullopt);
  EXPECT_EQ(oldDoomedCount, stk::get_doomed_count());
}

TEST(InitialMeshSmoothingParser, boundaryNodes_fixedOrSlidingRespectingJunctionsAndOptionallySharpFeatures)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  expect_smoothing(parse_smoothing_of_region("smooth_initial_mesh:\n  boundary_nodes: fixed\n"), true, false, std::nullopt);
  expect_smoothing(parse_smoothing_of_region("smooth_initial_mesh:\n  boundary_nodes: slide_respecting_domain_junctions\n"),
      true, true, std::nullopt);
  expect_smoothing(parse_smoothing_of_region(
                       "sharp_feature_angle: 120\nsmooth_initial_mesh:\n  boundary_nodes: slide_respecting_domain_junctions_and_sharp_features\n"),
      true, true, 120.);
  expect_smoothing(parse_smoothing_of_region("smooth_initial_mesh:\n  boundary_nodes: slide_respecting_domain_junctions_and_sharp_features\n"),
      true, true, 135.);
  expect_smoothing(parse_smoothing_of_region(
                       "sharp_feature_angle: off\nsmooth_initial_mesh:\n  boundary_nodes: slide_respecting_domain_junctions_and_sharp_features\n"),
      true, true, std::nullopt);
  EXPECT_EQ(oldDoomedCount, stk::get_doomed_count());
}

// An angle of the smoothing itself is no longer an option and is ignored.
TEST(InitialMeshSmoothingParser, sharpFeatureAngleOfTheSmoothing_ignored)
{
  const unsigned oldDoomedCount = stk::get_doomed_count();
  expect_smoothing(parse_smoothing_of_region("smooth_initial_mesh:\n  sharp_feature_angle: 90\n"), true, true, std::nullopt);
  EXPECT_EQ(oldDoomedCount, stk::get_doomed_count());
}

// Values other than the three, including the former slide, are input errors.
TEST(InitialMeshSmoothingParser, unknownBoundaryNodes_error)
{
  for (const std::string value : {"float", "slide"})
  {
    const unsigned oldDoomedCount = stk::get_doomed_count();
    parse_smoothing_of_region("smooth_initial_mesh:\n  boundary_nodes: " + value + "\n");
    EXPECT_LT(oldDoomedCount, stk::get_doomed_count()) << value;
  }
}

#endif

} // namespace
} // namespace krino
