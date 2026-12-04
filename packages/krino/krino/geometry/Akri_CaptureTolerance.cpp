// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_CaptureTolerance.hpp>

#include <stk_util/util/ReportHandler.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>

namespace krino {

namespace {

// The height of vertex j of the simplex above the span of its other vertices (the facet opposite it).
double height_of_simplex_vertex(const std::vector<stk::math::Vector3d> & simplexCoords, const size_t j)
{
  const size_t origin = (j == 0) ? 1 : 0;
  std::vector<stk::math::Vector3d> facetBasis;
  for (size_t k = 0; k < simplexCoords.size(); ++k)
  {
    if (k == j || k == origin) continue;
    stk::math::Vector3d edge = simplexCoords[k] - simplexCoords[origin];
    for (auto & basisVector : facetBasis)
      edge -= Dot(edge, basisVector) * basisVector;
    const double length = edge.length();
    if (length > 0.) facetBasis.push_back(edge / length);
  }
  stk::math::Vector3d toVertex = simplexCoords[j] - simplexCoords[origin];
  for (auto & basisVector : facetBasis)
    toVertex -= Dot(toVertex, basisVector) * basisVector;
  return toVertex.length();
}


// The diameter of points (the nodes of a mesh entity), the largest distance between two of them: the reference length
// of a capture tolerance relative to that entity, the same for every decision in it.
double diameter_of(const std::vector<stk::math::Vector3d> & coords)
{
  double diameter = 0.;
  for (auto & a : coords)
    for (auto & b : coords)
      diameter = std::max(diameter, (b - a).length());
  return diameter;
}

}

CaptureTolerance::CaptureTolerance(const Mode mode, const double fraction, const double lengthScale)
    : myMode(mode), myFraction(fraction), myLengthScale(lengthScale)
{
  STK_ThrowRequireMsg(fraction >= 0., "A capture tolerance needs a fraction of at least 0, not " << fraction << ".");
  STK_ThrowRequireMsg(mode != Mode::RELATIVE || fraction < 0.5,
      "A relative capture tolerance needs a fraction less than 0.5, not " << fraction << ".");
  STK_ThrowRequireMsg(mode != Mode::RELATIVE_TO_LENGTH_SCALE || lengthScale > 0.,
      "A capture tolerance relative to a length scale needs a positive length scale, not " << lengthScale << ".");
}

CaptureTolerance CaptureTolerance::relative(const double fraction)
{
  return CaptureTolerance(Mode::RELATIVE, fraction, 0.);
}

CaptureTolerance CaptureTolerance::roundoff()
{
  constexpr double roundoffFraction = 1.e-12;
  return CaptureTolerance(Mode::RELATIVE, roundoffFraction, 0.);
}

double CaptureTolerance::crossing_search_precision() const
{
  return std::min(1.e-6, 0.1 * myFraction);
}

std::ostream & operator<<(std::ostream & os, const CaptureTolerance & tolerance)
{
  if (tolerance.myMode == CaptureTolerance::Mode::RELATIVE)
    os << "relative " << tolerance.myFraction;
  else
    os << tolerance.myFraction << " relative to length scale " << tolerance.myLengthScale;
  return os;
}

CaptureTolerance CaptureTolerance::relative_to_length_scale(const double fraction, const double lengthScale)
{
  return CaptureTolerance(Mode::RELATIVE_TO_LENGTH_SCALE, fraction, lengthScale);
}

CaptureTolerance CaptureTolerance::with_length_scale(const double lengthScale) const
{
  return relative_to_length_scale(myFraction, lengthScale);
}

double CaptureTolerance::reference_length(const CaptureScale & scale) const
{
  return (myMode == Mode::RELATIVE) ? scale.referenceLength : myLengthScale;
}

bool CaptureTolerance::is_within(const double distance, const CaptureScale & scale) const
{
  return distance < myFraction * reference_length(scale);
}

std::optional<int> CaptureTolerance::captured_end_of_edge(const double position,
    const double edgeLength,
    const CaptureScale & scale) const
{
  // The tolerance as a fraction of the edge.  The ratio first: on an edge that is its own reference it is exactly 1,
  // so the fraction is exactly the tolerance's.
  const double positionTol = myFraction * (reference_length(scale) / edgeLength);
  if (positionTol > 0.5) return (position < 0.5) ? 0 : 1;
  if (position < positionTol) return 0;
  if (position > 1. - positionTol) return 1;
  return std::nullopt;
}

bool CaptureTolerance::is_near_facet_of_simplex(const std::vector<stk::math::Vector3d> & simplexCoords,
    const std::vector<double> & weights,
    const size_t j,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const
{
  if (myMode == Mode::RELATIVE && !meshEntityCoords) return weights[j] < myFraction;
  const double height = height_of_simplex_vertex(simplexCoords, j);
  if (height == 0.) return true; // a degenerate simplex: every point is on the facet
  const double distance = weights[j] * height;
  const double entityDiameter = meshEntityCoords ? diameter_of(*meshEntityCoords) : height;
  return is_within(distance, CaptureScale{entityDiameter});
}

std::optional<int> CaptureTolerance::captured_end_of_edge_in_mesh_entity(
    const std::array<stk::math::Vector3d, 2> & edgeCoords,
    const double position,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const
{
  const stk::math::Vector3d edge = edgeCoords[1] - edgeCoords[0];
  const double length = edge.length();
  if (!meshEntityCoords) return captured_end_of_edge(position, length, CaptureScale{length});
  const double entityDiameter = (length > 0.) ? diameter_of(*meshEntityCoords) : 0.;
  return captured_end_of_edge(position, length, CaptureScale{entityDiameter});
}

bool CaptureTolerance::is_at_vertex_of_simplex(const std::vector<stk::math::Vector3d> & simplexCoords,
    const std::vector<double> & weights,
    const size_t i,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const
{
  if (myMode == Mode::RELATIVE && !meshEntityCoords) return weights[i] > 1. - myFraction;
  stk::math::Vector3d location = stk::math::Vector3d::ZERO;
  for (size_t k = 0; k < simplexCoords.size(); ++k)
    location += weights[k] * simplexCoords[k];
  const stk::math::Vector3d fromVertex = location - simplexCoords[i];
  const double distance = fromVertex.length();
  if (distance == 0.) return true;
  // The reference of a relative tolerance: the entity's diameter, or the chord of the simplex from the vertex through
  // the point to the opposite facet, as the weight measures it.
  const double reference = meshEntityCoords ? diameter_of(*meshEntityCoords) : distance / (1. - weights[i]);
  return is_within(distance, CaptureScale{reference});
}

bool CaptureTolerance::are_at_same_place_in_simplex(const std::vector<stk::math::Vector3d> & simplexCoords,
    const std::vector<double> & weightsA,
    const std::vector<double> & weightsB,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const
{
  STK_ThrowAssert(weightsA.size() == weightsB.size());
  if (myMode == Mode::RELATIVE && !meshEntityCoords)
  {
    for (size_t k = 0; k < weightsA.size(); ++k)
      if (!(std::abs(weightsA[k] - weightsB[k]) < myFraction))
        return false;
    return true;
  }
  stk::math::Vector3d separation = stk::math::Vector3d::ZERO;
  for (size_t k = 0; k < simplexCoords.size(); ++k)
    separation += (weightsA[k] - weightsB[k]) * simplexCoords[k];
  const double distance = separation.length();
  if (distance == 0.) return true;
  const double reference = diameter_of(meshEntityCoords ? *meshEntityCoords : simplexCoords);
  return is_within(distance, CaptureScale{reference});
}

std::vector<double> CaptureTolerance::weights_kept_off_near_facets(const std::vector<stk::math::Vector3d> & simplexCoords,
    const std::vector<double> & weights,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const
{
  // The weight at which the point is just the tolerance from each facet.
  std::vector<double> facetWeights(weights.size(), myFraction);
  if (myMode != Mode::RELATIVE || meshEntityCoords)
  {
    for (size_t j = 0; j < weights.size(); ++j)
    {
      const double height = height_of_simplex_vertex(simplexCoords, j);
      const double reference = (myMode == Mode::RELATIVE_TO_LENGTH_SCALE) ? myLengthScale :
          (meshEntityCoords ? diameter_of(*meshEntityCoords) : height);
      facetWeights[j] = (height > 0.) ? myFraction * reference / height : 0.;
    }
  }

  double adjustment = 0.;
  double sumKept = 0.;
  for (size_t j = 0; j < weights.size(); ++j)
  {
    if (weights[j] < facetWeights[j])
      adjustment += facetWeights[j] - weights[j];
    else
      sumKept += weights[j];
  }
  if (adjustment == 0. || sumKept <= adjustment) return weights;

  std::vector<double> keptOffWeights = weights;
  adjustment = adjustment / sumKept;
  for (size_t j = 0; j < weights.size(); ++j)
  {
    if (weights[j] < facetWeights[j])
      keptOffWeights[j] = facetWeights[j];
    else
      keptOffWeights[j] -= weights[j] * adjustment;
  }
  return keptOffWeights;
}

bool CaptureTolerance::is_within_tolerance_at_node(const double distance,
    const stk::math::Vector3d & nodeCoords,
    const std::vector<stk::math::Vector3d> & neighborCoords) const
{
  double shortestEdgeLength = neighborCoords.empty() ? 0. : std::numeric_limits<double>::max();
  for (auto & neighbor : neighborCoords)
    shortestEdgeLength = std::min(shortestEdgeLength, (neighbor - nodeCoords).length());
  return is_within(distance, CaptureScale{shortestEdgeLength});
}

bool CaptureTolerance::is_near_line_through_segment(const std::array<stk::math::Vector3d, 2> & segment,
    const stk::math::Vector3d & point,
    const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const
{
  const stk::math::Vector3d along = segment[1] - segment[0];
  const double length = along.length();
  const stk::math::Vector3d fromStart = point - segment[0];
  if (length == 0.) return is_within(fromStart.length(), CaptureScale{0.});
  const stk::math::Vector3d normalPart = fromStart - (Dot(fromStart, along) / (length * length)) * along;
  const double distance = normalPart.length();
  if (distance == 0.) return true;
  const double reference = meshEntityCoords ? diameter_of(*meshEntityCoords) : length;
  return is_within(distance, CaptureScale{reference});
}

}
