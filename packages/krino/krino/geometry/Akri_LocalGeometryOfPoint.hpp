// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_GEOMETRY_AKRI_LOCALGEOMETRYOFPOINT_HPP_
#define KRINO_KRINO_GEOMETRY_AKRI_LOCALGEOMETRYOFPOINT_HPP_

#include <stk_math/StkVector.hpp>

namespace krino {

// The geometry a point is on, linearized at the point: its tangent plane (a point on a surface, by the surface's
// normal there; in 2D, the tangent line of a curve, by its normal in the plane), its tangent line (a point on a curve
// in 3D, by the curve's tangent), or the point alone (a corner, or where curves cross).
class LocalGeometryOfPoint
{
public:
  // The direction need not be of unit length, but must not be zero.
  static LocalGeometryOfPoint tangent_plane(const stk::math::Vector3d & location, const stk::math::Vector3d & normal);
  static LocalGeometryOfPoint tangent_line(const stk::math::Vector3d & location, const stk::math::Vector3d & tangent);
  static LocalGeometryOfPoint point(const stk::math::Vector3d & location);

  const stk::math::Vector3d & location() const { return myLocation; }
  // The closest point to x on the linearized geometry.
  stk::math::Vector3d projection_of(const stk::math::Vector3d & x) const;
  // The distance of x from the linearized geometry.
  double distance_to(const stk::math::Vector3d & x) const { return (x - projection_of(x)).length(); }

private:
  enum class Kind
  {
    PLANE,
    LINE,
    POINT
  };
  LocalGeometryOfPoint(const Kind kind, const stk::math::Vector3d & location, const stk::math::Vector3d & direction);

  Kind myKind;
  stk::math::Vector3d myLocation;
  stk::math::Vector3d myUnitDirection;
};

}

#endif /* KRINO_KRINO_GEOMETRY_AKRI_LOCALGEOMETRYOFPOINT_HPP_ */
