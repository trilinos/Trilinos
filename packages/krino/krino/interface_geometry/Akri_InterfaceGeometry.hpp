// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef AKRI_INTERFACEGEOMETRY_H_
#define AKRI_INTERFACEGEOMETRY_H_

#include <Akri_DomainInfo.hpp>
#include <Akri_Element_Cutter.hpp>
#include <Akri_Intersection_Points.hpp>
#include <Akri_ThinFeatureMerge.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <string>

#include <stk_math/StkVector.hpp>
#include <Akri_Surface_Identifier.hpp>
#include <Akri_BoundingBox.hpp>
#include <functional>
#include <memory>
#include <optional>

namespace krino {

class CubitJournal;
class InterfaceID;
class PhaseTag;
class SnapInfo;

class ElementCutter
{
public:
  virtual ~ElementCutter() {}
  // The DomainInfo of the geometry that built the cutter, as it was then.
  const DomainInfo & get_domain_info() const { return *myDomainInfo; }
  virtual std::vector<InterfaceID> get_sorted_cutting_interfaces() const = 0;
  virtual std::vector<int> get_interface_signs_based_on_crossings(const std::vector<stk::math::Vector3d> & elemNodesCoords,
    const std::vector<const DomainsOfPoint *> & elemNodesSnappedDomains) const = 0;
  virtual void fill_tetrahedron_face_interior_intersections(const std::array<int,3> & faceNodeOrdinals,
    const ElementIntersectionPointFilter & intersectionPointFilter,
    std::vector<ElementIntersection> & faceIntersections) const = 0;
  virtual void fill_tetrahedron_face_interior_intersections(const std::array<stk::math::Vector3d,3> & faceNodes,
    const ElementIntersectionPointFilter & intersectionPointFilter,
    std::vector<ElementIntersection> & intersections) const = 0;
  virtual bool might_have_interior_or_face_intersections() const = 0;
  virtual void fill_interior_intersections(const ElementIntersectionPointFilter & intersectionPointFilter, std::vector<ElementIntersection> & intersections) const = 0;
  virtual std::string visualize(const stk::mesh::BulkData & mesh) const = 0;
  // The side of the interface of an element it does not cross, at the coordinates of its nodes, of which those
  // capturing the interface are marked.
  virtual int interface_sign_for_uncrossed_element(const InterfaceID interface,
      const std::vector<stk::math::Vector3d> & elemNodesCoords,
      const std::vector<bool> & isNodeOnInterface) const = 0;
  virtual std::pair<int, double> interface_edge_crossing_sign_and_position(const InterfaceID interface, const std::array<stk::math::Vector3d,2> & edgeNodeCoords) const = 0;
  // The positions along the edge between the given global coordinates, from the first, of every
  // crossing of the interface, if there are crossings that the signs at its ends do not show, as
  // where it crosses the surface twice, with or without sharp features; none otherwise, and by
  // default.  Global coordinates, so that every element with the edge gets the same answer.
  // With an end on the interface (EndsOnInterface::SOME), the signs at the ends show no crossing: every crossing is
  // one they do not show.
  virtual void fill_multiple_edge_crossing_positions(const InterfaceID /*interface*/,
      const std::array<stk::math::Vector3d, 2> & /*edgeNodeGlobalCoords*/,
      const EndsOnInterface /*endsOnInterface*/,
      std::vector<double> & positions) const
  {
    positions.clear();
  }
  // The domains of a crossing of the interface at these global coordinates (as
  // fill_multiple_edge_crossing_positions finds them): by default those of the interface's surfaces.
  virtual DomainsOfPoint domains_of_interface_crossing(const InterfaceID interface,
      const stk::math::Vector3d & globalCoords) const;
  // Whether the interface's surface has sharp features identified to cut
  // (Surface::has_identified_sharp_features); none by default.
  virtual bool interface_has_identified_sharp_features(const InterfaceID /*interface*/) const { return false; }
  virtual int get_starting_phase_for_cutting_surfaces() const = 0;
  // Whether the interface is where its plane crosses at these parametric coordinates: no other
  // phase is smaller there.  A crossing that is not real is a fake crossing.
  virtual bool interface_crossing_is_real(
      const InterfaceID & /*interface*/, const stk::math::Vector3d & /*pCoords*/) const
  {
    return true;
  }

protected:
  explicit ElementCutter(std::shared_ptr<const DomainInfo> domainInfo) : myDomainInfo(std::move(domainInfo)) {}

private:
  std::shared_ptr<const DomainInfo> myDomainInfo;
};

class InterfaceGeometry {
public:
  InterfaceGeometry() {}

  static bool element_with_nodal_distance_intersects_distance_interval(const std::vector<double> & elemNodeDist, const std::array<double,2> & loAndHi);

  virtual ~InterfaceGeometry() {}
  virtual bool might_have_interior_or_face_intersections() const = 0;
  virtual void prepare_to_decompose_elements(const stk::mesh::BulkData & mesh,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains) const = 0;
  virtual void prepare_to_intersect_elements(const stk::mesh::BulkData & mesh) const = 0;
  virtual void prepare_to_intersect_elements(const stk::mesh::BulkData & mesh,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains) const = 0;
  virtual void prepare_to_intersect_elements(const stk::mesh::BulkData & mesh,
    const std::vector<stk::mesh::Entity> & elementsToIntersect,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains) const = 0;

  virtual std::vector<stk::mesh::Entity> get_possibly_cut_elements(const stk::mesh::BulkData & mesh) const = 0;
  virtual void fill_elements_that_intersect_distance_interval(const stk::mesh::BulkData & mesh, const Surface_Identifier surfaceIdentifier, const std::array<double,2> loAndHi, std::vector<stk::mesh::Entity> & elementsThaIntersectInterval) const = 0;

  virtual bool snapped_elements_may_have_new_intersections() const = 0;

  virtual std::vector<IntersectionPoint> get_edge_intersection_points(const stk::mesh::BulkData & mesh,
      const NodeToCapturedDomainsMap & nodesToCapturedDomains) const = 0;
  // The edge intersection points and, with sharp features, the crossings of the edges that the
  // signs at their ends do not show.
  virtual std::vector<IntersectionPoint>
  get_all_edge_intersection_points(const stk::mesh::BulkData & mesh) const
  {
    return get_edge_intersection_points(mesh, NodeToCapturedDomainsMap{});
  }
  // With sharp features, the node's distance from the interface, as nodes at its features are without
  // a crossing of their edges.  Otherwise not known here: none.
  virtual std::optional<double> distance_from_sharp_featured_interface(const stk::mesh::BulkData & /*mesh*/,
      const stk::mesh::Entity /*node*/,
      const InterfaceID /*interface*/) const
  {
    return std::nullopt;
  }

  // For the thin-feature rules (decide_thin_feature_merge), the geometry of a point on these domains at x, and the
  // nearest geometry of higher priority that does not meet them, each within searchDistance (see
  // Akri_ThinFeatureGeometry).  By default none: level sets are not queried at points.
  virtual std::optional<GeometryOfDomains> geometry_of_point(const DomainsOfPoint & /*domains*/,
      const stk::math::Vector3d & /*x*/,
      const double /*searchDistance*/) const
  {
    return std::nullopt;
  }
  virtual std::optional<GeometryOfDomains> nearest_geometry_with_priority_over(const DomainsOfPoint & /*pointDomains*/,
      const stk::math::Vector3d & /*x*/,
      const double /*searchDistance*/) const
  {
    return std::nullopt;
  }
  // The nearest geometry, within searchDistance, of the domains that isIncluded accepts.
  virtual std::optional<GeometryOfDomains> nearest_geometry_of_domains(const std::function<bool(DomainId)> & /*isIncluded*/,
      const stk::math::Vector3d & /*x*/,
      const double /*searchDistance*/) const
  {
    return std::nullopt;
  }

  // For debugging: adds the surfaces in the region to the journal, each in the group named by
  // surfaceGroupName.  By default nothing (level sets are not drawn).
  virtual void add_surfaces_to_journal(CubitJournal & /*journal*/,
      const BoundingBox & /*region*/,
      const std::function<std::string(const Surface_Identifier)> & /*surfaceGroupName*/) const
  {
  }

  virtual void append_element_intersection_points(const stk::mesh::BulkData & mesh,
    const NodeToCapturedDomainsMap & nodesToCapturedDomains,
    const std::vector<stk::mesh::Entity> & elementsToIntersect,
    const IntersectionPointFilter & intersectionPointFilter,
    std::vector<IntersectionPoint> & intersectionPoints) const = 0;

  virtual const std::vector<Surface_Identifier> & get_surface_identifiers() const = 0;

  // FIXME: Temporary methods
  virtual void store_phase_for_uncut_elements(const stk::mesh::BulkData & mesh) const = 0;
  virtual void store_phase_for_elements_that_will_be_uncut_after_snapping(const stk::mesh::BulkData & mesh,
      const std::vector<IntersectionPoint> & intersectionPoints,
      const std::vector<SnapInfo> & independentSnapInfos,
      const NodeToCapturedDomainsMap & nodesToCapturedDomains) const = 0;

  virtual const ElementToDomainMap & get_phase_for_uncut_elements() const = 0;

  virtual std::unique_ptr<ElementCutter> build_element_cutter(const stk::mesh::BulkData & mesh,
    stk::mesh::Entity element,
    const std::function<bool(const std::array<unsigned,4> &)> & intersectingPlanesDiagonalPicker) const = 0;

  virtual PhaseTag get_starting_phase(const ElementCutter * cutter) const = 0;

  virtual void set_do_update_geometry_when_mesh_changes(const bool /*flag*/) const {}

  // While set, intersection points are found on quadratic elements as on the linear elements of
  // their vertices, as snapping treats them; decomposition still uses the quadratic elements.
  virtual void set_intersect_quadratic_elements_as_linear(const bool /*flag*/) const {}

  virtual double estimate_curvature_times_element_size(const stk::mesh::BulkData & mesh, stk::mesh::Entity element) const { return 0.; }

  virtual stk::math::Vector3d compute_interface_normal(const stk::mesh::BulkData & mesh, const Surface_Identifier surfaceIdentifier, const stk::mesh::Entity element) const { return stk::math::Vector3d::ZERO; }

  // The velocity of an intersection point on the edge between the given nodes for a uniform
  // increase of the interface's level set ((x1-x0) / (phi0-phi1)), or zero if unknown.
  virtual stk::math::Vector3d edge_intersection_point_velocity(const stk::mesh::BulkData & /*mesh*/,
      const stk::mesh::Entity /*node0*/,
      const stk::mesh::Entity /*node1*/) const
  {
    return stk::math::Vector3d::ZERO;
  }

  // Collective.  Prepares the domains of the surfaces (Akri_DomainInfo.hpp), the same on every processor, building them
  // again only if the spatial dimension or the surfaces' domains might have changed (domain_revisions), and keeping
  // them if they come out the same.  Each geometry calls it in its prepare steps, after preparing its surfaces.  The
  // DomainIds are valid until the domains change: a moving faceted surface can number its domains differently at
  // each step.
  void prepare_domain_info(const unsigned spatialDim) const;
  // The domains as last prepared; throws if they were not.  A reference is valid until they change.
  const DomainInfo & get_domain_info() const;
  // The same, shared, for what keeps it beyond the geometry's next rebuild of it (cutters, CDMesh).
  std::shared_ptr<const DomainInfo> get_shared_domain_info() const;

protected:
  // By default each surface as one domain of each dimension below the spatial dimension.
  virtual DomainInfo build_domain_info(const unsigned spatialDim) const
  {
    return DomainInfo::one_domain_of_each_dimension_per_surface(spatialDim, get_surface_identifiers().size());
  }
  // One value per surface that changes when its domains might have (a count of their builds); by default 0 for each,
  // for surfaces whose domains are fixed.
  virtual std::vector<size_t> domain_revisions() const { return std::vector<size_t>(get_surface_identifiers().size(), 0); }

private:
  mutable std::shared_ptr<const DomainInfo> myDomainInfo;
  mutable std::vector<size_t> myDomainInfoRevisions;
};

inline bool InterfaceGeometry::element_with_nodal_distance_intersects_distance_interval(const std::vector<double> & elemNodeDist, const std::array<double,2> & loAndHi)
{
  bool allLo = true;
  bool allHi = true;
  for(double dist : elemNodeDist)
  {
    if (dist >= loAndHi[0]) allLo = false;
    if (dist <= loAndHi[1]) allHi = false;
  }
  return !allLo && !allHi;
}

}

#endif // AKRI_INTERFACEGEOMETRY_H_
