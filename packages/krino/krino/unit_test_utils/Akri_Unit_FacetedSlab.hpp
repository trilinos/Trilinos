// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_UNIT_TEST_UTILS_AKRI_UNIT_FACETEDSLAB_HPP_
#define KRINO_KRINO_UNIT_TEST_UTILS_AKRI_UNIT_FACETEDSLAB_HPP_

#include <memory>
#include <optional>

#include <stk_math/StkVector.hpp>

namespace krino {

class MeshFacetedSurface;

// A slab between the planes where x . normal = lo and hi, reaching halfWidth from the origin along inPlaneAxis and
// Cross(normal, inPlaneAxis) (unit vectors, at right angles), as a connected faceted box of 12 outward triangles, all
// owned by processor 0.  With a sharp feature angle, its two faces (and its four sides) are separate patches; without,
// it has no sharp features and is one patch.  A 2D mesh slices it by z = 0.
std::unique_ptr<MeshFacetedSurface> build_faceted_slab(const stk::math::Vector3d & normal,
    const stk::math::Vector3d & inPlaneAxis,
    const double lo,
    const double hi,
    const double halfWidth,
    const std::optional<double> sharpFeatureAngleInDegrees);

}

#endif /* KRINO_KRINO_UNIT_TEST_UTILS_AKRI_UNIT_FACETEDSLAB_HPP_ */
