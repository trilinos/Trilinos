// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_CaptureTolerance.hpp>
#include <Akri_LocalGeometryOfPoint.hpp>

#include <stk_util/util/ReportHandler.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>

namespace krino {

namespace {

// The height of vertex j of the simplex above the span of its other vertices (the facet opposite it).
double height_of_simplex_vertex(const std::span<const stk::math::Vector3d> simplexCoords, const size_t j)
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
double diameter_of(const std::span<const stk::math::Vector3d> coords)
{
  double diameter = 0.;
  for (auto & a : coords)
    for (auto & b : coords)
      diameter = std::max(diameter, (b - a).length());
  return diameter;
}

stk::math::Vector3d location_in_simplex(const std::span<const stk::math::Vector3d> simplexCoords, const std::vector<double> & weights)
{
  stk::math::Vector3d location = stk::math::Vector3d::ZERO;
  for (size_t k = 0; k < simplexCoords.size(); ++k)
    location += weights[k] * simplexCoords[k];
  return location;
}

}

CaptureTolerance::CaptureTolerance(const Mode mode, const double fraction, const double lengthScale, const FieldRef nodalSizes)
    : myMode(mode), myFraction(fraction), myLengthScale(lengthScale), myNodalSizes(nodalSizes)
{
  STK_ThrowRequireMsg(mode != Mode::NODAL || nodalSizes.valid(), "A nodal capture tolerance needs the field of the nodal sizes.");
  STK_ThrowRequireMsg(fraction >= 0., "A capture tolerance needs a fraction of at least 0, not " << fraction << ".");
  STK_ThrowRequireMsg(mode == Mode::RELATIVE_TO_LENGTH_SCALE || fraction < 0.5,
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
  else if (tolerance.myMode == CaptureTolerance::Mode::NODAL)
    os << tolerance.myFraction << " relative to the nodal sizes";
  else
    os << tolerance.myFraction << " relative to length scale " << tolerance.myLengthScale;
  return os;
}

CaptureTolerance CaptureTolerance::relative_to_length_scale(const double fraction, const double lengthScale)
{
  return CaptureTolerance(Mode::RELATIVE_TO_LENGTH_SCALE, fraction, lengthScale);
}

CaptureTolerance CaptureTolerance::nodal(const double fraction, const FieldRef nodalSizes)
{
  return CaptureTolerance(Mode::NODAL, fraction, 0., nodalSizes);
}

double CaptureTolerance::nodal_size(const stk::mesh::Entity node) const
{
  return *field_data<double>(myNodalSizes, node);
}

// The nodal sizes interpolated at a location: linearly, by its barycentric coordinates in the simplex of the
// stencil's nodes (least squares where it is off the simplex's span), so a location on a face or edge of an entity gets
// the same size from the entity as from the face or edge; kept within the sizes' range, as for a location outside
// the simplex.  The mean of the sizes for a degenerate simplex.
double CaptureTolerance::interpolated_nodal_size(const CaptureStencil & stencil, const stk::math::Vector3d & location) const
{
  const auto & coords = stencil.coords;
  STK_ThrowRequireMsg(!coords.empty() && stencil.nodes.size() == coords.size(),
      "A nodal capture tolerance needs the nodes its decision is relative to.");
  std::vector<double> sizes;
  sizes.reserve(stencil.nodes.size());
  for (const stk::mesh::Entity node : stencil.nodes)
    sizes.push_back(nodal_size(node));
  const auto [smallest, largest] = std::minmax_element(sizes.begin(), sizes.end());
  const size_t n = coords.size();
  if (n == 1) return sizes[0];
  // Gram system for the weights of nodes 1..n-1 (node 0 gets the rest); a stencil of more than a tet's nodes is not a
  // simplex.
  const size_t m = n - 1;
  if (m > 3)
  {
    double sum = 0.;
    for (const double s : sizes) sum += s;
    return sum / n;
  }
  std::array<std::array<double, 4>, 3> a{};
  for (size_t i = 0; i < m; ++i)
  {
    const stk::math::Vector3d ei = coords[i + 1] - coords[0];
    for (size_t j = 0; j < m; ++j)
      a[i][j] = Dot(ei, coords[j + 1] - coords[0]);
    a[i][m] = Dot(ei, location - coords[0]);
  }
  double scale = 0.;
  for (size_t i = 0; i < m; ++i)
    scale = std::max(scale, a[i][i]);
  bool isDegenerate = scale == 0.;
  for (size_t col = 0; !isDegenerate && col < m; ++col)
  {
    size_t pivot = col;
    for (size_t row = col + 1; row < m; ++row)
      if (std::abs(a[row][col]) > std::abs(a[pivot][col])) pivot = row;
    if (std::abs(a[pivot][col]) <= 1.e-12 * scale) { isDegenerate = true; break; }
    std::swap(a[col], a[pivot]);
    for (size_t row = 0; row < m; ++row)
    {
      if (row == col) continue;
      const double factor = a[row][col] / a[col][col];
      for (size_t k = col; k <= m; ++k)
        a[row][k] -= factor * a[col][k];
    }
  }
  double size = 0.;
  if (isDegenerate)
  {
    for (const double s : sizes) size += s;
    return size / n;
  }
  double weight0 = 1.;
  for (size_t i = 0; i < m; ++i)
  {
    const double w = a[i][m] / a[i][i];
    weight0 -= w;
    size += w * sizes[i + 1];
  }
  size += weight0 * sizes[0];
  return std::clamp(size, *smallest, *largest);
}



CaptureTolerance CaptureTolerance::with_length_scale(const double lengthScale) const
{
  return relative_to_length_scale(myFraction, lengthScale);
}

CaptureTolerance CaptureTolerance::with_nodal_sizes(const FieldRef nodalSizes) const
{
  return nodal(myFraction, nodalSizes);
}

CaptureTolerance::CaptureScale CaptureTolerance::scale_at(const CaptureStencil & stencil,
    const stk::math::Vector3d & location,
    const double relativeReference) const
{
  if (myMode == Mode::NODAL) return CaptureScale{interpolated_nodal_size(stencil, location)};
  return CaptureScale{relativeReference};
}

double CaptureTolerance::reference_length(const CaptureScale & scale) const
{
  return (myMode == Mode::RELATIVE_TO_LENGTH_SCALE) ? myLengthScale : scale.referenceLength;
}

bool CaptureTolerance::is_within(const double distance, const CaptureScale & scale) const
{
  return distance < myFraction * reference_length(scale);
}

std::optional<int> CaptureTolerance::end_within_scale(const double position,
    const double edgeLength,
    const CaptureScale & scale) const
{
  // A point on an edge of no length is at both of its ends: the nearer, as where the tolerance is more than half of the
  // edge, for any tolerance that captures anything (relative to the edge itself it would be 0/0).  At the middle, end 0.
  if (edgeLength == 0.)
  {
    if (!captures_anything()) return std::nullopt;
    return (position <= 0.5) ? 0 : 1;
  }
  // The tolerance as a fraction of the edge.  The ratio first: on an edge that is its own reference it is exactly 1,
  // so the fraction is exactly the tolerance's.
  const double positionTol = myFraction * (reference_length(scale) / edgeLength);
  if (positionTol > 0.5) return (position <= 0.5) ? 0 : 1;
  if (position < positionTol) return 0;
  if (position > 1. - positionTol) return 1;
  return std::nullopt;
}

bool CaptureTolerance::is_near_facet_of_simplex(const CaptureStencil & simplex,
    const std::vector<double> & weights,
    const size_t j,
    const std::optional<CaptureStencil> & meshEntity) const
{
  if (myMode == Mode::RELATIVE && !meshEntity) return weights[j] < myFraction;
  const double height = height_of_simplex_vertex(simplex.coords, j);
  if (height == 0.) return true; // a degenerate simplex: every point is on the facet
  const double distance = weights[j] * height;
  const double entityDiameter = (meshEntity && myMode == Mode::RELATIVE) ? diameter_of(meshEntity->coords) : height;
  return is_within(distance, scale_at(meshEntity ? *meshEntity : simplex, location_in_simplex(simplex.coords, weights), entityDiameter));
}

std::optional<int> CaptureTolerance::captured_end_of_edge(const CaptureStencil & edge,
    const double position,
    const std::optional<CaptureStencil> & meshEntity) const
{
  STK_ThrowAssert(edge.coords.size() == 2);
  const double length = (edge.coords[1] - edge.coords[0]).length();
  if (myMode == Mode::NODAL)
  {
    const stk::math::Vector3d location = (1. - position) * edge.coords[0] + position * edge.coords[1];
    return end_within_scale(position, length, CaptureScale{interpolated_nodal_size(meshEntity ? *meshEntity : edge, location)});
  }
  if (!meshEntity) return end_within_scale(position, length, CaptureScale{length});
  return end_within_scale(position, length, CaptureScale{diameter_of(meshEntity->coords)});
}

bool CaptureTolerance::is_at_vertex_of_simplex(const CaptureStencil & simplex,
    const std::vector<double> & weights,
    const size_t i,
    const std::optional<CaptureStencil> & meshEntity) const
{
  if (myMode == Mode::RELATIVE && !meshEntity) return weights[i] > 1. - myFraction;
  const stk::math::Vector3d location = location_in_simplex(simplex.coords, weights);
  const stk::math::Vector3d fromVertex = location - simplex.coords[i];
  const double distance = fromVertex.length();
  if (distance == 0.) return true;
  // The reference of a relative tolerance: the entity's diameter, or the chord of the simplex from the vertex through
  // the point to the opposite facet, as the weight measures it.
  const double reference = (meshEntity && myMode == Mode::RELATIVE) ? diameter_of(meshEntity->coords) :
      (myMode == Mode::RELATIVE ? distance / (1. - weights[i]) : 0.);
  return is_within(distance, scale_at(meshEntity ? *meshEntity : simplex, location, reference));
}

bool CaptureTolerance::are_at_same_place_in_simplex(const CaptureStencil & simplex,
    const std::vector<double> & weightsA,
    const std::vector<double> & weightsB,
    const std::optional<CaptureStencil> & meshEntity) const
{
  STK_ThrowAssert(weightsA.size() == weightsB.size());
  if (myMode == Mode::RELATIVE && !meshEntity)
  {
    for (size_t k = 0; k < weightsA.size(); ++k)
      if (!(std::abs(weightsA[k] - weightsB[k]) < myFraction))
        return false;
    return true;
  }
  stk::math::Vector3d separation = stk::math::Vector3d::ZERO;
  for (size_t k = 0; k < simplex.coords.size(); ++k)
    separation += (weightsA[k] - weightsB[k]) * simplex.coords[k];
  const double distance = separation.length();
  if (distance == 0.) return true;
  const CaptureStencil & reference = meshEntity ? *meshEntity : simplex;
  return is_within(distance,
      scale_at(reference, location_in_simplex(simplex.coords, weightsA), diameter_of(reference.coords)));
}

std::vector<double> CaptureTolerance::weights_kept_off_near_facets(const CaptureStencil & simplex,
    const std::vector<double> & weights,
    const std::optional<CaptureStencil> & meshEntity) const
{
  // The weight at which the point is just the tolerance from each facet.
  std::vector<double> facetWeights(weights.size(), myFraction);
  if (myMode != Mode::RELATIVE || meshEntity)
  {
    const stk::math::Vector3d location = location_in_simplex(simplex.coords, weights);
    for (size_t j = 0; j < weights.size(); ++j)
    {
      const double height = height_of_simplex_vertex(simplex.coords, j);
      const double relativeReference = meshEntity ? diameter_of(meshEntity->coords) : height;
      const double reference = reference_length(scale_at(meshEntity ? *meshEntity : simplex, location, relativeReference));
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
    const std::vector<stk::math::Vector3d> & neighborCoords,
    const std::optional<stk::mesh::Entity> & node) const
{
  if (myMode == Mode::NODAL)
  {
    STK_ThrowRequireMsg(node, "A nodal capture tolerance needs the node.");
    return is_within(distance, CaptureScale{nodal_size(*node)});
  }
  double shortestEdgeLength = neighborCoords.empty() ? 0. : std::numeric_limits<double>::max();
  for (auto & neighbor : neighborCoords)
    shortestEdgeLength = std::min(shortestEdgeLength, (neighbor - nodeCoords).length());
  return is_within(distance, CaptureScale{shortestEdgeLength});
}

bool CaptureTolerance::is_near_line_through_segment(const CaptureStencil & segment,
    const stk::math::Vector3d & point,
    const std::optional<CaptureStencil> & meshEntity) const
{
  STK_ThrowAssert(segment.coords.size() == 2);
  const CaptureStencil & reference = meshEntity ? *meshEntity : segment;
  const stk::math::Vector3d along = segment.coords[1] - segment.coords[0];
  const double length = along.length();
  const stk::math::Vector3d fromStart = point - segment.coords[0];
  if (length == 0.)
    return is_within(fromStart.length(), scale_at(reference, point, 0.));
  const stk::math::Vector3d normalPart = fromStart - (Dot(fromStart, along) / (length * length)) * along;
  const double distance = normalPart.length();
  if (distance == 0.) return true;
  return is_within(distance, scale_at(reference, point, meshEntity ? diameter_of(meshEntity->coords) : length));
}

bool CaptureTolerance::is_near_geometry(const stk::math::Vector3d & x,
    const LocalGeometryOfPoint & geometry,
    const DistanceFromGeometry & distanceFromGeometry,
    const CaptureStencil & stencil) const
{
  const CaptureScale scale = scale_at(stencil, x, diameter_of(stencil.coords));
  const stk::math::Vector3d projection = geometry.projection_of(x);
  if (!is_within((x - projection).length(), scale)) return false;
  const stk::math::Vector3d midpoint = 0.5 * (projection + geometry.location());
  return is_within((midpoint - geometry.location()).length(), scale) ||
      is_within(distanceFromGeometry(midpoint), scale);
}

std::optional<double> CaptureTolerance::farthest_distance_near_geometry_for_every_stencil() const
{
  if (myMode != Mode::RELATIVE_TO_LENGTH_SCALE) return std::nullopt;
  return myFraction * myLengthScale;
}

std::optional<double> CaptureTolerance::farthest_distance_near_geometry_in_mesh(const stk::mesh::BulkData & mesh) const
{
  if (myMode != Mode::NODAL) return farthest_distance_near_geometry_for_every_stencil();
  double localLargest = 0.;
  for (const stk::mesh::Bucket * bucket :
      mesh.get_buckets(stk::topology::NODE_RANK, mesh.mesh_meta_data().locally_owned_part()))
  {
    if (!bucket->field_data_is_allocated(myNodalSizes.field())) continue;
    const double * sizes = field_data<double>(myNodalSizes, *bucket);
    for (size_t i = 0; i < bucket->size(); ++i)
      localLargest = std::max(localLargest, sizes[i]);
  }
  double largest = 0.;
  stk::all_reduce_max(mesh.parallel(), &localLargest, &largest, 1);
  return myFraction * largest;
}

double CaptureTolerance::farthest_distance_near_geometry_at_node(const stk::mesh::Entity node) const
{
  STK_ThrowRequireMsg(myMode != Mode::RELATIVE, "A relative capture tolerance has no length at a node alone.");
  return myFraction * (myMode == Mode::NODAL ? nodal_size(node) : myLengthScale);
}

double CaptureTolerance::farthest_distance_near_geometry(const CaptureStencil & stencil) const
{
  if (myMode == Mode::NODAL)
  {
    STK_ThrowRequireMsg(!stencil.nodes.empty(), "A nodal capture tolerance needs the nodes of the stencil.");
    double largest = 0.;
    for (const stk::mesh::Entity node : stencil.nodes)
      largest = std::max(largest, nodal_size(node));
    return myFraction * largest;
  }
  return myFraction * reference_length(CaptureScale{diameter_of(stencil.coords)});
}

}
