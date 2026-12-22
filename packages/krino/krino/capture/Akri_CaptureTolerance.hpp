// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_CAPTURE_AKRI_CAPTURETOLERANCE_HPP_
#define KRINO_KRINO_CAPTURE_AKRI_CAPTURETOLERANCE_HPP_

#include <array>
#include <functional>
#include <iosfwd>
#include <optional>
#include <span>
#include <vector>

#include <stk_math/StkVector.hpp>
#include <stk_mesh/base/Entity.hpp>

#include <Akri_FieldRef.hpp>

namespace krino {

class LocalGeometryOfPoint;

// The mesh nodes a capture decision is about or relative to (a simplex, a stencil, the mesh entity holding a leaf
// simplex), as a view of the caller's vectors: their coordinates and, for a nodal tolerance, the nodes themselves in
// the same order, whose sizes the tolerance reads from its field and interpolates at the decision's location (from the
// mesh entity a decision is relative to, or else from the geometry it is about).  From coordinates alone only where the
// nodes are not mesh nodes, as for the other tolerances.  A view: an argument only, never kept (a local made from
// temporaries would dangle).
struct CaptureStencil
{
  // Without nodes, which a nodal tolerance rejects: explicit, so that a caller chooses it.
  explicit CaptureStencil(const std::vector<stk::math::Vector3d> & coordinates) : coords(coordinates) {}
  CaptureStencil(const std::vector<stk::math::Vector3d> & coordinates, const std::vector<stk::mesh::Entity> & meshNodes)
      : coords(coordinates), nodes(meshNodes)
  {
  }
  std::span<const stk::math::Vector3d> coords;
  std::span<const stk::mesh::Entity> nodes;
};

// The coordinates and nodes of a capture stencil the caller builds and keeps (as the mesh entity holding a leaf
// simplex), viewed as a CaptureStencil where a decision takes one.
struct OwnedCaptureStencil
{
  std::vector<stk::math::Vector3d> coords;
  std::vector<stk::mesh::Entity> nodes;
  operator CaptureStencil() const { return CaptureStencil(coords, nodes); }
};

// When a point is close enough to geometry (a node, an edge, a face) to be captured by it: a physical distance near
// the point is within a tolerance there, a fraction of a physical length.
// - relative: of the size of the mesh entity the decision is about, which each decision measures from the coordinates
//   it is given, so callers give geometry, never a reference length;
// - relative to a length scale: of a constant length given by the user (capture_length_scale);
// - nodal: of the sizes in a nodal field at the mesh nodes the decision is relative to, interpolated at the decision's
//   location, so the same at a location whichever entity holding it decides.
// Every decision depends only on its arguments, so it is the same on every processor that has the same entity.
class CaptureTolerance
{
public:
  // A fraction of 0 captures nothing.  A relative fraction must be less than 0.5, so that a point is captured by at
  // most one end of an edge that is its own reference.
  static CaptureTolerance relative(const double fraction);
  static CaptureTolerance relative_to_length_scale(const double fraction, const double lengthScale);
  static CaptureTolerance nodal(const double fraction, const FieldRef nodalSizes);
  // Points the same to roundoff, as the same point found twice: not the user's capture tolerance.
  static CaptureTolerance roundoff();

  // The same fraction, of this length scale instead (of whatever it was relative to).
  CaptureTolerance with_length_scale(const double lengthScale) const;
  // The same fraction, of these nodal sizes instead.
  CaptureTolerance with_nodal_sizes(const FieldRef nodalSizes) const;
  bool is_nodal() const { return myMode == Mode::NODAL; }

  bool captures_anything() const { return myFraction > 0.; }
  bool operator==(const CaptureTolerance &) const = default;

  // Not a capture decision: the parametric precision of the search for crossings along an edge, finer than any
  // capture by the tolerance (a tenth of its fraction), and at most 1e-6.
  double crossing_search_precision() const;

  // The end of an edge (its two nodes) that a point on it at position (0 at end 0, 1 at end 1) is captured by: the end
  // it is within tolerance of, or, where the tolerance is more than half of the edge (or the edge has no length and the
  // tolerance captures anything), the nearer end, end 0 at the middle; none if neither.  For the same end whichever
  // way an element gives the edge, the caller orders its ends (captured_end_of_edge_in_coordinate_order).
  // For a relative tolerance, the reference is the diameter of the mesh entity holding the edge (the coordinates of its
  // nodes), the same for every edge in the entity; an edge that is itself a mesh edge (no meshEntity) is its own
  // reference.
  std::optional<int> captured_end_of_edge(const CaptureStencil & edge,
      const double position,
      const std::optional<CaptureStencil> & meshEntity) const;

  // Whether a point in a simplex (an edge, a triangle or a tet, by the coordinates of its vertices), at these weights
  // on them, is within tolerance of the simplex's facet opposite vertex j: its distance from the facet, w_j times
  // the vertex's height above it.  For a relative tolerance, the reference is the diameter of the mesh entity holding
  // the simplex (the coordinates of its nodes), so the same for every simplex in it.  A simplex that is itself the
  // mesh entity (no meshEntity) is its own reference, as the weight measures it (the height), so the test is on
  // the weight alone.
  bool is_near_facet_of_simplex(const CaptureStencil & simplex,
      const std::vector<double> & weights,
      const size_t j,
      const std::optional<CaptureStencil> & meshEntity) const;

  // Whether a point in a simplex, at these weights, is within tolerance of vertex i: its distance from the vertex.  For
  // a relative tolerance, the reference is the diameter of the mesh entity holding the simplex; a simplex that is
  // itself the mesh entity (no meshEntity) is its own reference, so the test is on the weight alone (the other weights
  // together below the fraction).
  bool is_at_vertex_of_simplex(const CaptureStencil & simplex,
      const std::vector<double> & weights,
      const size_t i,
      const std::optional<CaptureStencil> & meshEntity) const;

  // Whether two points in a simplex, at these weights on its vertices, are within tolerance of each other: the
  // distance between them.  For a relative tolerance, the reference is the diameter of the mesh entity holding the
  // simplex; a simplex that is itself the mesh entity (no meshEntity) is its own reference, so the test is on the
  // weights alone (each differs by less than the fraction).
  bool are_at_same_place_in_simplex(const CaptureStencil & simplex,
      const std::vector<double> & weightsA,
      const std::vector<double> & weightsB,
      const std::optional<CaptureStencil> & meshEntity) const;

  // The weights of a point in a simplex moved off the facets it is near (is_near_facet_of_simplex) to just the
  // tolerance from them, the others lowered in proportion to keep the sum: where a cut of the point could be, for
  // estimating its quality.  A point near every facet is left where it is.
  std::vector<double> weights_kept_off_near_facets(const CaptureStencil & simplex,
      const std::vector<double> & weights,
      const std::optional<CaptureStencil> & meshEntity) const;

  // Whether a point is within tolerance of the line through a segment: its distance from the line.  For a relative
  // tolerance, the reference is the diameter of the mesh entity holding the segment; without one, the segment's
  // length.
  bool is_near_line_through_segment(const CaptureStencil & segment,
      const stk::math::Vector3d & point,
      const std::optional<CaptureStencil> & meshEntity) const;

  // Whether a distance at a node (as of the node from a surface, or of its move) is within tolerance there: for a
  // relative tolerance, of the shortest edge from the node (to these neighbors); for a nodal one, of the node's size
  // (the node is needed then).  Not for a node without edges.
  bool is_within_tolerance_at_node(const double distance,
      const stk::math::Vector3d & nodeCoords,
      const std::vector<stk::math::Vector3d> & neighborCoords,
      const std::optional<stk::mesh::Entity> & node = std::nullopt) const;

  // The distance from geometry, at a location; where the geometry is farther than a search for it went, any distance
  // at least that far.
  using DistanceFromGeometry = std::function<double(const stk::math::Vector3d &)>;

  // Whether x is near geometry, as where a thin gap or layer closes (morph's test): x is within tolerance of the
  // geometry as linearized at a point on it, and the geometry is within tolerance at the midpoint between that point
  // and the projection of x onto the linearization (or that midpoint is within tolerance of the point), so the
  // geometry does not turn away between them.  For a relative tolerance, the reference is the diameter of the stencil
  // of the decision (the coordinates of its nodes).
  bool is_near_geometry(const stk::math::Vector3d & x,
      const LocalGeometryOfPoint & geometry,
      const DistanceFromGeometry & distanceFromGeometry,
      const CaptureStencil & stencil) const;

  // Not a capture decision: a distance beyond which is_near_geometry is false for this stencil, for limiting a
  // search for geometry near a point.
  double farthest_distance_near_geometry(const CaptureStencil & stencil) const;
  // The same for every stencil, where it does not depend on the stencil (relative to a length scale); else nullopt.
  std::optional<double> farthest_distance_near_geometry_for_every_stencil() const;
  // Collective.  A bound of farthest_distance_near_geometry for every stencil of the mesh's nodes: for a nodal
  // tolerance from the largest nodal size of the owned nodes on any processor; else as for every stencil.
  std::optional<double> farthest_distance_near_geometry_in_mesh(const stk::mesh::BulkData & mesh) const;
  // The farthest distance near geometry at a node, for a search from it: relative to a length scale, of the length;
  // nodal, of the node's size.  Not for a relative tolerance, which has no length at a node alone.
  double farthest_distance_near_geometry_at_node(const stk::mesh::Entity node) const;

private:
  // What a distance near a point is compared with: the physical reference length that a relative tolerance is a
  // fraction of, the size of the entity the decision is about, as each geometric decision above measures it, or for a
  // nodal tolerance the nodal size interpolated at the decision's location.
  struct CaptureScale
  {
    double referenceLength;
  };

  bool is_within(const double distance, const CaptureScale & scale) const;
  std::optional<int> end_within_scale(const double position, const double edgeLength, const CaptureScale & scale) const;

  enum class Mode
  {
    RELATIVE,
    RELATIVE_TO_LENGTH_SCALE,
    NODAL
  };
  // For a nodal tolerance, the reference at a location: the stencil's sizes interpolated there; else the given
  // reference length (unused relative to a length scale).
  CaptureScale scale_at(const CaptureStencil & stencil,
      const stk::math::Vector3d & location,
      const double relativeReference) const;
  CaptureTolerance(const Mode mode,
      const double fraction,
      const double lengthScale,
      const FieldRef nodalSizes = FieldRef());
  double nodal_size(const stk::mesh::Entity node) const;
  double interpolated_nodal_size(const CaptureStencil & stencil, const stk::math::Vector3d & location) const;
  double reference_length(const CaptureScale & scale) const;

  Mode myMode;
  double myFraction;
  double myLengthScale;
  FieldRef myNodalSizes;
  friend std::ostream & operator<<(std::ostream & os, const CaptureTolerance & tolerance);
};

std::ostream & operator<<(std::ostream & os, const CaptureTolerance & tolerance);

}

#endif /* KRINO_KRINO_CAPTURE_AKRI_CAPTURETOLERANCE_HPP_ */
