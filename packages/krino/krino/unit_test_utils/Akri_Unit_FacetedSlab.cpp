// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_Unit_FacetedSlab.hpp>

#include <array>
#include <vector>

#include <Akri_MeshFacetedSurface.hpp>
#include <stk_util/parallel/Parallel.hpp>

namespace krino {

std::unique_ptr<MeshFacetedSurface> build_faceted_slab(const stk::math::Vector3d & normal,
    const stk::math::Vector3d & inPlaneAxis,
    const double lo,
    const double hi,
    const double halfWidth,
    const std::optional<double> sharpFeatureAngleInDegrees)
{
  const stk::math::Vector3d & u = inPlaneAxis;
  const stk::math::Vector3d v = Cross(normal, u);
  const double w = halfWidth;
  const auto point = [&](const double x, const double y, const double z) { return x * normal + y * u + z * v; };
  const std::vector<stk::math::Vector3d> vertices{point(lo, -w, -w),
      point(hi, -w, -w),
      point(hi, w, -w),
      point(lo, w, -w),
      point(lo, -w, w),
      point(hi, -w, w),
      point(hi, w, w),
      point(lo, w, w)};
  std::vector<std::array<unsigned, 3>> facets;
  if (0 == stk::parallel_machine_rank(MPI_COMM_WORLD))
    facets = {{{0, 4, 7}},
        {{0, 7, 3}},
        {{1, 2, 6}},
        {{1, 6, 5}},
        {{0, 1, 5}},
        {{0, 5, 4}},
        {{2, 3, 7}},
        {{2, 7, 6}},
        {{0, 3, 2}},
        {{0, 2, 1}},
        {{4, 5, 6}},
        {{4, 6, 7}}};
  auto slab = std::make_unique<MeshFacetedSurface>(MPI_COMM_WORLD, 3, vertices, facets);
  if (sharpFeatureAngleInDegrees) slab->set_sharp_feature_angle(*sharpFeatureAngleInDegrees);
  return slab;
}

}
