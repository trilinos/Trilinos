// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_GEOMETRY_AKRI_CAPTURETOLERANCE_HPP_
#define KRINO_KRINO_GEOMETRY_AKRI_CAPTURETOLERANCE_HPP_

#include <array>
#include <iosfwd>
#include <optional>
#include <vector>

#include <stk_math/StkVector.hpp>

namespace krino {

// When a point is close enough to geometry (a node, an edge, a face) to be captured by it: a physical distance near
// the point is within a tolerance there, a fraction of a physical length.
// - relative: of the size of the mesh entity the decision is about, which each decision measures from the coordinates
//   it is given, so callers give geometry, never a reference length;
// - relative to a length scale: of a constant length given by the user (capture_length_scale).
// Every decision depends only on its arguments, so it is the same on every processor that has the same entity.
class CaptureTolerance
{
public:
  // A fraction of 0 captures nothing.  A relative fraction must be less than 0.5, so that a point is captured by at
  // most one end of an edge that is its own reference.
  static CaptureTolerance relative(const double fraction);
  static CaptureTolerance relative_to_length_scale(const double fraction, const double lengthScale);
  // Points the same to roundoff, as the same point found twice: not the user's capture tolerance.
  static CaptureTolerance roundoff();

  // The same fraction, of this length scale instead (of whatever it was relative to).
  CaptureTolerance with_length_scale(const double lengthScale) const;

  bool captures_anything() const { return myFraction > 0.; }
  bool operator==(const CaptureTolerance &) const = default;

  // Not a capture decision: the parametric precision of the search for crossings along an edge, finer than any
  // capture by the tolerance (a tenth of its fraction), and at most 1e-6.
  double crossing_search_precision() const;

  // The end of an edge (the coordinates of its ends) that a point on it at position (0 at end 0, 1 at end 1) is
  // captured by: the end it is within tolerance of, or, where the tolerance is more than half of the edge, the nearer
  // end; none if neither.  For a relative tolerance, the reference is the diameter of the mesh entity holding the edge
  // (the coordinates of its nodes), the same for every edge in the entity; an edge that is itself a mesh edge (no
  // meshEntityCoords) is its own reference.
  std::optional<int> captured_end_of_edge_in_mesh_entity(const std::array<stk::math::Vector3d, 2> & edgeCoords,
      const double position,
      const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const;

  // Whether a point in a simplex (an edge, a triangle or a tet, by the coordinates of its vertices), at these weights
  // on them, is within tolerance of the simplex's facet opposite vertex j: its distance from the facet, w_j times
  // the vertex's height above it.  For a relative tolerance, the reference is the diameter of the mesh entity holding
  // the simplex (the coordinates of its nodes), so the same for every simplex in it.  A simplex that is itself the
  // mesh entity (no meshEntityCoords) is its own reference, as the weight measures it (the height), so the test is on
  // the weight alone.
  bool is_near_facet_of_simplex(const std::vector<stk::math::Vector3d> & simplexCoords,
      const std::vector<double> & weights,
      const size_t j,
      const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const;

  // Whether a point in a simplex, at these weights, is within tolerance of vertex i: its distance from the vertex.  For
  // a relative tolerance, the reference is the diameter of the mesh entity holding the simplex; a simplex that is itself the mesh entity (no meshEntityCoords) is its own reference, so the
  // test is on the weight alone (the other weights together below the fraction).
  bool is_at_vertex_of_simplex(const std::vector<stk::math::Vector3d> & simplexCoords,
      const std::vector<double> & weights,
      const size_t i,
      const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const;

  // Whether two points in a simplex, at these weights on its vertices, are within tolerance of each other: the
  // distance between them.  For a relative tolerance, the reference is the diameter of the mesh entity holding the
  // simplex; a simplex that is itself the mesh entity (no meshEntityCoords) is its own reference, so the test is on the
  // weights alone (each differs by less than the fraction).
  bool are_at_same_place_in_simplex(const std::vector<stk::math::Vector3d> & simplexCoords,
      const std::vector<double> & weightsA,
      const std::vector<double> & weightsB,
      const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const;

  // The weights of a point in a simplex moved off the facets it is near (is_near_facet_of_simplex) to just the
  // tolerance from them, the others lowered in proportion to keep the sum: where a cut of the point could be, for
  // estimating its quality.  A point near every facet is left where it is.
  std::vector<double> weights_kept_off_near_facets(const std::vector<stk::math::Vector3d> & simplexCoords,
      const std::vector<double> & weights,
      const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const;

  // Whether a point is within tolerance of the line through a segment: its distance from the line.  For a relative
  // tolerance, the reference is the diameter of the mesh entity holding the segment; without one, the segment's
  // length.
  bool is_near_line_through_segment(const std::array<stk::math::Vector3d, 2> & segment,
      const stk::math::Vector3d & point,
      const std::optional<std::vector<stk::math::Vector3d>> & meshEntityCoords) const;

  // Whether a distance at a node (as of the node from a surface, or of its move) is within tolerance there: for a
  // relative tolerance, of the shortest edge from the node (to these neighbors).  Not for a node without edges.
  bool is_within_tolerance_at_node(const double distance,
      const stk::math::Vector3d & nodeCoords,
      const std::vector<stk::math::Vector3d> & neighborCoords) const;

private:
  // What a distance near a point is compared with: the physical reference length that a relative tolerance is a
  // fraction of, the size of the entity the decision is about, as each geometric decision above measures it.  (For a
  // nodal mode later: also the point's stencil, to interpolate a nodal size.)
  struct CaptureScale
  {
    double referenceLength;
  };

  bool is_within(const double distance, const CaptureScale & scale) const;
  std::optional<int> captured_end_of_edge(const double position, const double edgeLength, const CaptureScale & scale) const;

  enum class Mode
  {
    RELATIVE,
    RELATIVE_TO_LENGTH_SCALE
  };
  CaptureTolerance(const Mode mode, const double fraction, const double lengthScale);
  double reference_length(const CaptureScale & scale) const;

  Mode myMode;
  double myFraction;
  double myLengthScale;
  friend std::ostream & operator<<(std::ostream & os, const CaptureTolerance & tolerance);
};

std::ostream & operator<<(std::ostream & os, const CaptureTolerance & tolerance);

}

#endif /* KRINO_KRINO_GEOMETRY_AKRI_CAPTURETOLERANCE_HPP_ */
