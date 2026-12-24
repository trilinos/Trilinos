// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_LocalGeometryOfPoint.hpp>

#include <stk_util/util/ReportHandler.hpp>

namespace krino {

LocalGeometryOfPoint::LocalGeometryOfPoint(const Kind kind,
    const stk::math::Vector3d & location,
    const stk::math::Vector3d & direction)
    : myKind(kind), myLocation(location), myUnitDirection(direction)
{
  if (kind != Kind::POINT)
  {
    const double length = direction.length();
    STK_ThrowRequireMsg(length > 0., "The tangent plane or line of a point needs a direction that is not zero.");
    myUnitDirection /= length;
  }
}

LocalGeometryOfPoint LocalGeometryOfPoint::tangent_plane(const stk::math::Vector3d & location,
    const stk::math::Vector3d & normal)
{
  return LocalGeometryOfPoint(Kind::PLANE, location, normal);
}

LocalGeometryOfPoint LocalGeometryOfPoint::tangent_line(const stk::math::Vector3d & location,
    const stk::math::Vector3d & tangent)
{
  return LocalGeometryOfPoint(Kind::LINE, location, tangent);
}

LocalGeometryOfPoint LocalGeometryOfPoint::point(const stk::math::Vector3d & location)
{
  return LocalGeometryOfPoint(Kind::POINT, location, stk::math::Vector3d::ZERO);
}

stk::math::Vector3d LocalGeometryOfPoint::projection_of(const stk::math::Vector3d & x) const
{
  const stk::math::Vector3d fromLocation = x - myLocation;
  switch (myKind)
  {
    case Kind::PLANE: return x - Dot(fromLocation, myUnitDirection) * myUnitDirection;
    case Kind::LINE: return myLocation + Dot(fromLocation, myUnitDirection) * myUnitDirection;
    case Kind::POINT: break;
  }
  return myLocation;
}

}
