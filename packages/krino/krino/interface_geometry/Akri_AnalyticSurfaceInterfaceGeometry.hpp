// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_AnalyticSurfaceInterfaceGeometry_h
#define Akri_AnalyticSurfaceInterfaceGeometry_h

#include <Akri_DetermineNodeSign.hpp>
#include <Akri_InterfaceGeometry.hpp>
#include <Akri_InterfaceID.hpp>
#include <Akri_Surface.hpp>
#include <Akri_Surface_Identifier.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Part.hpp>

namespace krino {

class CDFEM_Support;
class Phase_Support;
class FieldRef;

// Every crossing of the surface along the segment (see Surface::fill_segment_crossings), if it
// crosses more often than the signs of the distances at its ends show (once if they are opposite,
// otherwise not at all); none otherwise.  An end within edgeCrossingTol times the length of the
// segment of the surface is on it.  With an end on the surface by its domains (EndsOnInterface::SOME), as a node captured
// on it, the signs show no crossing.  Depends only on the geometry and the ends, so it is the same for every element
// with the edge.
void fill_multiple_segment_crossings(const Surface & surface,
    const stk::math::Vector3d & x0,
    const stk::math::Vector3d & x1,
    const double edgeCrossingTol,
    const EndsOnInterface endsOnInterface,
    std::vector<double> & crossingPositions);

class SurfaceElementCutter : public ElementCutter
{
public:
  SurfaceElementCutter(std::shared_ptr<const DomainInfo> domainInfo,
    const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    stk::mesh::Entity element,
    const std::vector<const Surface *> & surfaces,
    const std::vector<int8_t> & elementSigns,
    const bool mightHaveInteriorOrFaceCrossings,
    const double edgeTol);
  virtual ~SurfaceElementCutter() {}

  virtual bool might_have_interior_or_face_intersections() const override { return myMightHaveInteriorOrFaceCrossings; }
  virtual void fill_interior_intersections(const ElementIntersectionPointFilter & intersectionPointFilter, std::vector<ElementIntersection> & intersections) const override;
  virtual std::vector<InterfaceID> get_sorted_cutting_interfaces() const override;
  virtual std::vector<int> get_interface_signs_based_on_crossings(const std::vector<stk::math::Vector3d> & elemNodesCoords,
    const std::vector<const DomainsOfPoint *> & elemNodesSnappedDomains) const override;
  virtual void fill_tetrahedron_face_interior_intersections(const std::array<int,3> & faceNodeOrdinals,
      const ElementIntersectionPointFilter & intersectionPointFilter,
      std::vector<ElementIntersection> & faceIntersections) const override;
  virtual void fill_tetrahedron_face_interior_intersections(const std::array<stk::math::Vector3d,3> & faceNodeParamCoords,
    const ElementIntersectionPointFilter & intersectionPointFilter,
    std::vector<ElementIntersection> & faceIntersections) const override;
  virtual std::string visualize(const stk::mesh::BulkData & /*mesh*/) const override { std::string empty; return empty; }
  virtual int interface_sign_for_uncrossed_element(const InterfaceID interface,
      const std::vector<stk::math::Vector3d> & elemNodesCoords,
      const std::vector<bool> & isNodeOnInterface) const override;
  virtual std::pair<int, double> interface_edge_crossing_sign_and_position(const InterfaceID interface, const std::array<stk::math::Vector3d,2> & edgeNodeCoords) const override;
  virtual void fill_multiple_edge_crossing_positions(const InterfaceID interface,
      const std::array<stk::math::Vector3d, 2> & edgeNodeGlobalCoords,
      const EndsOnInterface endsOnInterface,
      std::vector<double> & positions) const override;
  virtual bool interface_has_identified_sharp_features(const InterfaceID interface) const override;
  // The patch of the interface's surface at the crossing (patch_of_point_on_surface).
  virtual DomainsOfPoint domains_of_interface_crossing(const InterfaceID interface,
      const stk::math::Vector3d & globalCoords) const override;
  virtual int get_starting_phase_for_cutting_surfaces() const override { return 0; }

  const std::vector<int8_t> & get_element_signs() const { return myElementSigns; }

private:
  const Surface & get_surface(const InterfaceID interface) const;
  stk::math::Vector3d parametric_to_global_coordinates(const stk::math::Vector3d & pCoords) const;
  std::vector<stk::math::Vector3d> parametric_to_global_coordinates(const std::vector<stk::math::Vector3d> & nodesParamCoords) const;
  void append_triangle_intersections(const std::array<stk::math::Vector3d,3> & triCoords, const ElementIntersectionPointFilter & intersectionPointFilter, std::vector<ElementIntersection> & intersections) const;

  const ParametricElement & myParametricElem;
  std::vector<stk::math::Vector3d> myElementNodeCoords;
  const std::vector<const Surface*> & mySurfaces;
  std::vector<int8_t> myElementSigns;
  bool myMightHaveInteriorOrFaceCrossings;
  double myEdgeCrossingTol;
};

class AnalyticSurfaceInterfaceGeometry : public InterfaceGeometry {

public:
  AnalyticSurfaceInterfaceGeometry(const stk::mesh::Part & activePart,
    const CDFEM_Support & cdfemSupport,
    const Phase_Support & phaseSupport);
  AnalyticSurfaceInterfaceGeometry(const std::vector<Surface_Identifier> & surfaceIdentifiers,
    const std::vector<const Surface*> & surfaces,
    const stk::mesh::Part & activePart,
    const CDFEM_Support & cdfemSupport,
    const Phase_Support & phaseSupport);

  virtual ~AnalyticSurfaceInterfaceGeometry() {}

  void add_surface(const Surface_Identifier surfaceIdentifier, const Surface & surface, const stk::mesh::Selector & surfaceElementSelector);
  // The time the surfaces are prepared at, for those that change with time; 0 unless set.
  void set_time(const double time) { myTime = time; }

  virtual bool might_have_interior_or_face_intersections() const override { return true; }

  virtual void prepare_to_decompose_elements(const stk::mesh::BulkData & mesh,
    const NodeToCapturedDomainsMap & nodesToSnappedDomains) const override;
  virtual void prepare_to_intersect_elements(const stk::mesh::BulkData & mesh) const override;
  virtual void prepare_to_intersect_elements(const stk::mesh::BulkData & mesh,
    const NodeToCapturedDomainsMap & nodesToSnappedDomains) const override;
  virtual void prepare_to_intersect_elements(const stk::mesh::BulkData & mesh,
    const std::vector<stk::mesh::Entity> & elementsToIntersect,
    const NodeToCapturedDomainsMap & nodesToSnappedDomains) const override;

  virtual std::vector<stk::mesh::Entity> get_possibly_cut_elements(const stk::mesh::BulkData & mesh) const override;
  virtual void fill_elements_that_intersect_distance_interval(const stk::mesh::BulkData & mesh, const Surface_Identifier surfaceIdentifier, const std::array<double,2> loAndHi, std::vector<stk::mesh::Entity> & elementsThaIntersectInterval) const override;

  virtual bool snapped_elements_may_have_new_intersections() const override;

  virtual std::vector<IntersectionPoint> get_edge_intersection_points(const stk::mesh::BulkData & mesh,
      const NodeToCapturedDomainsMap & nodesToSnappedDomains) const override;
  virtual std::vector<IntersectionPoint>
  get_all_edge_intersection_points(const stk::mesh::BulkData & mesh) const override;
  virtual void add_surfaces_to_journal(CubitJournal & journal,
      const BoundingBox & region,
      const std::function<std::string(const Surface_Identifier)> & surfaceGroupName) const override;
  virtual std::optional<double> distance_from_sharp_featured_interface(const stk::mesh::BulkData & mesh,
      const stk::mesh::Entity node,
      const InterfaceID interface) const override;
  // Of the surfaces (geometry_of_point_on_surfaces, nearest_geometry_with_priority_over in Akri_ThinFeatureGeometry).
  virtual std::optional<GeometryOfDomains> geometry_of_point(const DomainsOfPoint & domains,
      const stk::math::Vector3d & x,
      const double searchDistance) const override;
  virtual std::optional<GeometryOfDomains> nearest_geometry_with_priority_over(const DomainsOfPoint & pointDomains,
      const stk::math::Vector3d & x,
      const double searchDistance) const override;
  virtual std::optional<GeometryOfDomains> nearest_geometry_of_domains(const std::function<bool(DomainId)> & isIncluded,
      const stk::math::Vector3d & x,
      const double searchDistance) const override;
  virtual void append_element_intersection_points(const stk::mesh::BulkData & mesh,
    const NodeToCapturedDomainsMap & nodesToSnappedDomains,
    const std::vector<stk::mesh::Entity> & elementsToIntersect,
    const IntersectionPointFilter & intersectionPointFilter,
    std::vector<IntersectionPoint> & intersectionPoints) const override;

  virtual void store_phase_for_uncut_elements(const stk::mesh::BulkData & /*mesh*/) const override {}
  virtual void store_phase_for_elements_that_will_be_uncut_after_snapping(const stk::mesh::BulkData & mesh,
      const std::vector<IntersectionPoint> & intersectionPoints,
      const std::vector<SnapInfo> & independentSnapInfos,
      const NodeToCapturedDomainsMap & nodesToSnappedDomains) const override;
  virtual const ElementToDomainMap & get_phase_for_uncut_elements() const override { return myUncutElementPhases; }

  virtual std::unique_ptr<ElementCutter> build_element_cutter(const stk::mesh::BulkData & mesh,
    stk::mesh::Entity element,
    const std::function<bool(const std::array<unsigned,4> &)> & intersectingPlanesDiagonalPicker) const override;

  virtual PhaseTag get_starting_phase(const ElementCutter * cutter) const override;

  const std::vector<Surface_Identifier> & get_surface_identifiers() const override { return mySurfaceIdentifiers; }
  FieldRef get_coordinates_field(const stk::mesh::BulkData & mesh) const;

  virtual double estimate_curvature_times_element_size(const stk::mesh::BulkData & mesh, stk::mesh::Entity element) const override;

  virtual stk::math::Vector3d compute_interface_normal(const stk::mesh::BulkData & mesh, const Surface_Identifier surfaceIdentifier, const stk::mesh::Entity element) const override;

protected:
  const stk::mesh::Part & get_active_part() const { return myActivePart; }
  const CDFEM_Support & get_cdfem_support() const { return myCdfemSupport; }
  const Phase_Support & get_phase_support() const { return myPhaseSupport; }
  void set_elements_to_intersect_and_prepare_to_compute_with_surfaces(const stk::mesh::BulkData & mesh,
      const std::vector<stk::mesh::Entity> & elementsToIntersect) const;

  stk::mesh::Selector get_mesh_parent_element_selector() const;
  std::vector<stk::mesh::Entity> get_mesh_parent_elements(const stk::mesh::BulkData & mesh) const;
  void set_node_signs(NodeToSignsMap & nodesToSigns) const;
  void set_node_signs_from_surfaces(const stk::mesh::BulkData & mesh, const std::vector<stk::mesh::Selector> & perSurfaceElementSelector, const NodeToCapturedDomainsMap & nodesToCapturedDomains) const;
  // The domains of the surfaces: a faceted surface with domains its patches, curves and corners, any other surface one
  // of each dimension (add_domains_of_surface).
  virtual DomainInfo build_domain_info(const unsigned spatialDim) const override;
  // The revisions of the faceted surfaces' domains (domains_revision_of_surface).
  virtual std::vector<size_t> domain_revisions() const override;

private:
  unsigned get_index_of_surface_with_identifer(const Surface_Identifier surfaceIdentifier) const;
  bool does_element_possibly_have_cut_edge(const stk::mesh::BulkData & mesh, stk::topology elemTopology, const stk::mesh::Entity elem, const std::vector<stk::math::Vector3d> & elemNodeCoords, std::vector<double> & elemNodeDistWorkspace) const;
  bool have_enough_surfaces_to_have_interior_intersections_or_multiple_crossings() const;

  std::vector<const Surface*> mySurfaces;
  bool myMightHaveInteriorOrFaceCrossings;
  const stk::mesh::Part & myActivePart;
  const CDFEM_Support & myCdfemSupport;
  const Phase_Support & myPhaseSupport;
  std::vector<Surface_Identifier> mySurfaceIdentifiers;
  double myEdgeCrossingTol;
  double myTime{0.};
  mutable NodeToSignsMap myNodesToSigns;
  mutable ElementToDomainMap myUncutElementPhases;
  mutable std::vector<stk::mesh::Entity> myElementsToIntersect;
  mutable std::vector<stk::mesh::Selector> mySurfaceElementSelectors;
};

} // namespace krino

#endif
