// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <gtest/gtest.h>

#include <Akri_LocalGeometryOfPoint.hpp>

#include <cmath>

#include <stk_math/StkVector.hpp>

namespace krino
{

namespace {

void expect_near_vector(const stk::math::Vector3d & expected, const stk::math::Vector3d & actual)
{
  for (int i = 0; i < 3; ++i)
    EXPECT_NEAR(expected[i], actual[i], 1.e-14) << "component " << i;
}

}

TEST(LocalGeometryOfPoint, tangentPlane_projectsAlongTheNormal)
{
  const auto plane = LocalGeometryOfPoint::tangent_plane({1., 2., 3.}, {0., 0., 2.}); // not of unit length
  expect_near_vector({5., -1., 3.}, plane.projection_of({5., -1., 7.}));
  EXPECT_NEAR(4., plane.distance_to({5., -1., 7.}), 1.e-14);
  EXPECT_NEAR(0., plane.distance_to({-3., 8., 3.}), 1.e-14);
}

TEST(LocalGeometryOfPoint, tangentLine_projectsOntoTheLine)
{
  const auto line = LocalGeometryOfPoint::tangent_line({1., 0., 0.}, {1., 1., 0.});
  expect_near_vector({3., 2., 0.}, line.projection_of({2., 3., 5.}));
  EXPECT_NEAR(std::sqrt(27.), line.distance_to({2., 3., 5.}), 1.e-14);
}

TEST(LocalGeometryOfPoint, point_isItsOwnProjection)
{
  const auto point = LocalGeometryOfPoint::point({1., 1., 1.});
  expect_near_vector({1., 1., 1.}, point.projection_of({4., 5., 1.}));
  EXPECT_NEAR(5., point.distance_to({4., 5., 1.}), 1.e-14);
  EXPECT_EQ(stk::math::Vector3d(1., 1., 1.), point.location());
}

TEST(LocalGeometryOfPoint, zeroDirection_throws)
{
  EXPECT_ANY_THROW(LocalGeometryOfPoint::tangent_plane({0., 0., 0.}, stk::math::Vector3d::ZERO));
  EXPECT_ANY_THROW(LocalGeometryOfPoint::tangent_line({0., 0., 0.}, stk::math::Vector3d::ZERO));
}

}
