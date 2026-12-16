// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.


#include <Akri_UncrossedElementSign.hpp>

#include <Akri_ElementCutterUtils.hpp>
#include <Akri_Surface.hpp>

#include <algorithm>
#include <cmath>
#include <utility>

namespace krino {

// The sum of the signed distances of the samples (the nodes off the interface, the centroid, the points halfway from
// it to each node and the edge midpoints), and the distance of the sample farthest from the surface.
static std::pair<double, double> sum_and_farthest_sample_distances(const Surface & surface,
    const std::vector<stk::math::Vector3d> & elemNodesCoords,
    const std::vector<bool> & isNodeOnInterface)
{
  double sumSignedDist = 0.;
  double signedDistWithMaxMag = 0.;
  auto consider = [&](const stk::math::Vector3d & pt)
  {
    const double signedDist = surface.point_signed_distance(pt);
    sumSignedDist += signedDist;
    if (std::abs(signedDist) > std::abs(signedDistWithMaxMag))
      signedDistWithMaxMag = signedDist;
  };
  const stk::math::Vector3d centroid = compute_element_centroid(elemNodesCoords);
  consider(centroid);
  for (size_t n = 0; n < elemNodesCoords.size(); ++n)
  {
    if (!isNodeOnInterface[n])
      consider(elemNodesCoords[n]);
    consider(0.5 * (centroid + elemNodesCoords[n]));
    for (size_t m = n + 1; m < elemNodesCoords.size(); ++m)
      consider(0.5 * (elemNodesCoords[n] + elemNodesCoords[m]));
  }
  return {sumSignedDist, signedDistWithMaxMag};
}

// The number of edges across a layer minus those across a gap: edges whose closest-point normals at their nodes are
// closer to opposite than to parallel, across a layer if each node's normal points away from the other node, a gap if
// each points toward it.
static int num_edges_across_layer_minus_across_gap(const Surface & surface, const std::vector<stk::math::Vector3d> & elemNodesCoords)
{
  std::vector<stk::math::Vector3d> normals;
  normals.reserve(elemNodesCoords.size());
  for (const auto & x : elemNodesCoords)
    normals.push_back(surface.closest_point_normal(x));
  int numLayerMinusGap = 0;
  for (size_t n = 0; n < elemNodesCoords.size(); ++n)
    for (size_t m = n + 1; m < elemNodesCoords.size(); ++m)
    {
      if (Dot(normals[n], normals[m]) >= 0.) continue;
      const stk::math::Vector3d edge = elemNodesCoords[m] - elemNodesCoords[n];
      const double outOfN = -Dot(normals[n], edge);
      const double outOfM = Dot(normals[m], edge);
      if (outOfN > 0. && outOfM > 0.) ++numLayerMinusGap;
      else if (outOfN < 0. && outOfM < 0.) --numLayerMinusGap;
    }
  return numLayerMinusGap;
}

int uncrossed_element_sign(const Surface & surface,
    const std::vector<stk::math::Vector3d> & elemNodesCoords,
    const std::vector<bool> & isNodeOnInterface)
{
  const bool areAllNodesOnInterface =
      std::all_of(isNodeOnInterface.begin(), isNodeOnInterface.end(), [](const bool isOn) { return isOn; });
  if (areAllNodesOnInterface && surface.can_approximate_closest_point_normal())
  {
    const int numLayerMinusGap = num_edges_across_layer_minus_across_gap(surface, elemNodesCoords);
    if (numLayerMinusGap != 0)
      return (numLayerMinusGap > 0) ? -1 : 1;
  }
  const auto [sumSignedDist, signedDistWithMaxMag] = sum_and_farthest_sample_distances(surface, elemNodesCoords, isNodeOnInterface);
  if (sumSignedDist != 0.)
    return (sumSignedDist < 0.) ? -1 : 1;
  return (signedDistWithMaxMag < 0.) ? -1 : 1;
}

}
