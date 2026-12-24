// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <optional>
#include <vector>

#include <gtest/gtest.h>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_CrossingAtEdgeEnd.hpp>

namespace krino
{

// On an edge shorter than twice the tolerance, a point at the middle is captured by both ends: it goes to the end with
// the smaller coordinates whichever way the edge is given, and away from the middle to the nearer end (as given).
TEST(CrossingAtEdgeEnd, middleOfEdgeShorterThanTwiceTheTolerance_endWithSmallerCoordinatesInEitherOrder)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> increasing{{0., 0., 0.}, {0.15, 0., 0.}};
  const std::vector<stk::math::Vector3d> decreasing{{0.15, 0., 0.}, {0., 0., 0.}};
  EXPECT_FALSE(are_edge_ends_in_decreasing_coordinate_order(CaptureStencil(increasing)));
  EXPECT_TRUE(are_edge_ends_in_decreasing_coordinate_order(CaptureStencil(decreasing)));
  EXPECT_EQ(std::optional<int>(0),
      captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(increasing), 0.5, std::nullopt));
  EXPECT_EQ(std::optional<int>(1),
      captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(decreasing), 0.5, std::nullopt));
  EXPECT_EQ(std::optional<int>(1),
      captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(increasing), 0.55, std::nullopt));
  EXPECT_EQ(std::optional<int>(1),
      captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(decreasing), 0.55, std::nullopt));
}

// On a longer edge, a point within the tolerance of an end is captured by it, and one farther from both by neither,
// in either order.
TEST(CrossingAtEdgeEnd, edgeLongerThanTwiceTheTolerance_endWithinTheToleranceInEitherOrder)
{
  const CaptureTolerance tolerance = CaptureTolerance::relative_to_length_scale(0.1, 1.);
  const std::vector<stk::math::Vector3d> increasing{{0., 0., 0.}, {1., 0., 0.}};
  const std::vector<stk::math::Vector3d> decreasing{{1., 0., 0.}, {0., 0., 0.}};
  EXPECT_EQ(std::optional<int>(0),
      captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(increasing), 0.05, std::nullopt));
  EXPECT_EQ(std::optional<int>(0),
      captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(decreasing), 0.05, std::nullopt));
  EXPECT_EQ(std::nullopt, captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(increasing), 0.5, std::nullopt));
  EXPECT_EQ(std::nullopt, captured_end_of_edge_in_coordinate_order(tolerance, CaptureStencil(decreasing), 0.5, std::nullopt));
}

}
