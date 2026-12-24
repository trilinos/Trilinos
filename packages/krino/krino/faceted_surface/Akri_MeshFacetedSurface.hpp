// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_FACETED_SURFACE_AKRI_MESHFACETEDSURFACE_HPP_
#define KRINO_KRINO_FACETED_SURFACE_AKRI_MESHFACETEDSURFACE_HPP_

#include <Akri_DistributedWindingNumber.hpp>
#include <Akri_Facet.hpp>
#include <Akri_FacetCoordinates.hpp>
#include <Akri_FacetMesh.hpp>
#include <Akri_FacetMeshChecks.hpp>
#include <Akri_FacetMeshDomains.hpp>
#include <Akri_SearchTree.hpp>
#include <Akri_Surface.hpp>
#include <stk_math/StkVector.hpp>
#include <stk_util/parallel/Parallel.hpp>

#include <array>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace krino
{

class MeetingFacetedSurfaces;

// How a faceted surface takes the sign of its distance: from the closest facet, or the pseudo normal at its closest
// edge or vertex (the default), or from the generalized winding number of all of the facets (see
// DistributedWindingNumber), which stays correct where solids of a facet soup touch or overlap.
enum class FacetedSurfaceSignMethod
{
  PSEUDO_NORMAL,
  WINDING_NUMBER
};

// A faceted surface (triangles in 3D, segments in 2D) whose facets either share vertices
// (connected) or each have their own copies of their vertices (an unconnected soup).  Each
// processor owns the facets build_local_facets gives it at the first prepare_to_compute (by default
// the ones it was constructed with), or at every prepare_to_compute for a subclass that rebuilds
// them.  Every prepare_to_compute then copies to each processor the remote facets within the narrow
// band of its query points, with their vertex ids, so that a vertex id names one local vertex
// shared by all the local facets that use it.
class MeshFacetedSurface
    : public SurfaceThatTakesAdvantageOfNarrowBandAndThereforeMightHaveWrongSign
{
public:
  // Collective.  The facets this processor owns, each given by the global ids of its vertices (3
  // per triangle in 3D, the first 2 of each entry per segment in 2D), and the coordinates of every
  // vertex those facets use.  A vertex id names the same vertex on every processor that uses it.
  // haveConnectedSurface says that facets meeting at a point share its vertex: the sign at a
  // closest point on an edge or vertex then comes from the facets sharing it.  Otherwise (for
  // example when coincident vertices have different ids) it comes from the facets near the closest
  // point.
  MeshFacetedSurface(const stk::ParallelMachine comm,
      const unsigned dim,
      const std::vector<std::pair<FacetVertexId, stk::math::Vector3d>> & vertexIdsAndCoords,
      const std::vector<std::array<FacetVertexId, 3>> & facetVertexIds,
      const bool haveConnectedSurface = true);
  // As above, with vertex ids being indices (from 0) into vertices, which must then be the same on
  // every processor.
  MeshFacetedSurface(const stk::ParallelMachine comm,
      const unsigned dim,
      const std::vector<stk::math::Vector3d> & vertices,
      const std::vector<std::array<unsigned, 3>> & facetVertexIndices,
      const bool haveConnectedSurface = true);
  // As the first constructor, with the velocity of each vertex: vertexVelocities[i] is that of
  // vertexIdsAndCoords[i].
  MeshFacetedSurface(const stk::ParallelMachine comm,
      const unsigned dim,
      const std::vector<std::pair<FacetVertexId, stk::math::Vector3d>> & vertexIdsAndCoords,
      const std::vector<std::array<FacetVertexId, 3>> & facetVertexIds,
      const std::vector<stk::math::Vector3d> & vertexVelocities,
      const bool haveConnectedSurface = true);
  // Collective.  The facets this processor owns, each given by the coordinates of its dim vertices
  // in order, with no shared vertices: the sign comes from the facets near the closest point, and
  // the facets are stored without vertex ids.
  MeshFacetedSurface(const stk::ParallelMachine comm,
      const unsigned dim,
      const std::vector<stk::math::Vector3d> & facetVertexCoords);
  virtual ~MeshFacetedSurface();
  // Not copyable: a group of MeetingFacetedSurfaces refers to its members.
  MeshFacetedSurface(const MeshFacetedSurface &) = delete;
  MeshFacetedSurface & operator=(const MeshFacetedSurface &) = delete;

  virtual Surface_Type type() const override
  {
    return (myMesh.spatial_dimension() == 3) ? FACETED_SURFACE_3D : FACETED_SURFACE_2D;
  }
  virtual size_t storage_size() const override;
  virtual void prepare_to_compute(
      const double time, const BoundingBox & pointBbox, const double truncationLength) override;
  virtual double possibly_truncated_point_signed_distance(const stk::math::Vector3d & x,
      const double truncationLength,
      const double farFieldValue) const override;
  virtual std::pair<int, double> compute_intersection_with_segment(const stk::math::Vector3d & pt0,
      const stk::math::Vector3d & pt1,
      const double edgeCrossingTol) const override;
  // Every crossing of the segment with the facets near it, as where a segment crosses the surface
  // twice beside a sharp edge.
  virtual void fill_segment_crossings(const stk::math::Vector3d & pt0,
      const stk::math::Vector3d & pt1,
      const double edgeCrossingTol,
      std::vector<double> & crossingPositions) const override;
  virtual bool can_approximate_closest_point_normal() const override { return true; }
  virtual stk::math::Vector3d closest_point_normal(const stk::math::Vector3d & x) const override;
  // The facets searched by queries (owned and copied here by the last prepare_to_compute) whose
  // bounding boxes meet the region: the facets krino uses there.
  virtual void add_to_journal(CubitJournal & journal, const BoundingBox & region) const override;

  stk::math::Vector3d closest_point(const stk::math::Vector3d & x) const;
  // The velocity at the closest point on the surface, interpolated from its facet's vertices; zero
  // if there are no facets nearby.  Requires vertex velocities.
  stk::math::Vector3d velocity_at_closest_point(const stk::math::Vector3d & x) const;
  double point_unsigned_distance(const stk::math::Vector3d & x,
      const double truncationLength,
      const double farFieldValue) const;

  unsigned spatial_dimension() const { return myMesh.spatial_dimension(); }
  // Whether facets meeting at a point share its vertex (see the constructors).
  bool has_connected_surface() const { return myHaveConnectedSurface; }

  // Replace all the facets with these owned ones now, as the constructors give them: with no shared
  // vertices, or sharing vertices by id.  The vertex velocities, if any, are dropped, and so are
  // the ghosts until the next prepare_to_compute, which also removes coincident facets and checks
  // watertightness if asked.  Not for subclasses that build their own facets.
  void set_facets(const FacetCoordinates & facets);
  void set_facets(const FacetMesh::VertexIdsAndCoords & vertexIdsAndCoords,
      const FacetMesh::FacetVertexIds & facetVertexIds,
      const bool haveConnectedSurface = true);
  // The coordinates of this processor's owned facets.
  FacetCoordinates owned_facet_coordinates() const;
  // Collective.  The global and local numbers of owned facets and their global areas (lengths in
  // 2D).
  std::string print_sizes() const;
  // The queries below are valid after the first prepare_to_compute, which builds the surface, or
  // after set_facets.
  const FacetMesh & facet_mesh() const { return myMesh; }
  size_t num_owned_facets() const { return myMesh.num_owned_facets(); }
  // Collective.  The number of distinct vertices of the facets over all processors.
  size_t global_num_vertices() const { return myMesh.global_num_vertices(); }
  // Facets copied to this processor by the last prepare_to_compute.
  size_t num_ghosted_facets() const { return myMesh.num_ghosted_facets(); }
  // Facets searched by queries after the last prepare_to_compute (owned and ghosted).
  size_t num_searched_facets() const { return myNumSearchedFacets; }

  // Applied to the owned facets each time they are built: coincident
  // facets are removed, then a warning is given for edges not shared by exactly two facets
  // (restricted to the box, if given).  A connected surface matches facets and edges by their
  // vertex ids, otherwise they are matched by location.
  void set_remove_coincident_facets(const bool flag) { myRemoveCoincidentFacets = flag; }
  // The sign method of the signed distances (the unsigned distance, closest point and normals are the same for both).
  // The winding number is built, collectively, by each prepare_to_compute that builds the search trees, for its
  // query box.
  void set_sign_method(const FacetedSurfaceSignMethod method);
  FacetedSurfaceSignMethod get_sign_method() const { return mySignMethod; }
  void set_check_watertight(const bool flag) { myCheckWatertight = flag; }
  void set_watertight_bounding_box(const BoundingBox & bbox) { myWatertightBbox = bbox; }
  bool get_check_watertight() const { return myCheckWatertight; }
  const std::optional<BoundingBox> & get_watertight_bounding_box() const
  {
    return myWatertightBbox;
  }

  // Sharp features, off unless a feature angle (in degrees, as in Akri_SharpFeatureCalcs) is set (or see below):
  // the feature edges (3D) and corners of a connected surface, as find_sharp_features_by_vertex_ids
  // finds them each time the owned facets are built.  The surface then reports the feature edges
  // crossing a triangle and the corners in a tetrahedron (in a triangle in 2D), at which CDFEM cuts
  // the elements.  A surface of a group of MeetingFacetedSurfaces also has the features where the
  // domains its facets meet change, with or without a feature angle.
  void set_sharp_feature_angle(const double featureAngleInDegrees);
  // Makes the open boundary edges (3D) or ends (2D) sharp features, and turns sharp features on, with or
  // without a feature angle (without one, only the topology makes features).
  void set_open_boundary_edges_are_sharp_features();
  virtual bool has_edges() const override { return are_sharp_features_found() && spatial_dimension() == 3; }
  virtual bool has_corners() const override { return are_sharp_features_found(); }
  // Whether any processor found a feature edge or corner when the sharp features were last found.
  // Only those found at the feature angle: domain junctions and open boundary edges alone don't identify the
  // surface's own sharp edges and corners.
  virtual bool has_identified_sharp_features() const override { return myHaveFoundAnySharpFeaturesAtAngle; }
  virtual void fill_triangle_intersection_parametric_coordinates(
      const std::array<stk::math::Vector3d, 3> & triNodes,
      std::vector<stk::math::Vector3d> & intParamCoords) const override;
  virtual void fill_tetrahedon_intersection_parametric_coordinates(
      const std::array<stk::math::Vector3d, 4> & tetNodes,
      std::vector<stk::math::Vector3d> & intParamCoords) const override;
  // As above, with the domain of the feature each point is on (its curve or corner, as an index of domains()), or -1
  // if the domains were not built.
  void fill_triangle_intersection_parametric_coordinates_and_domains(const std::array<stk::math::Vector3d, 3> & triNodes,
      std::vector<stk::math::Vector3d> & intParamCoords,
      std::vector<int> & featureDomains) const;
  void fill_tetrahedon_intersection_parametric_coordinates_and_domains(const std::array<stk::math::Vector3d, 4> & tetNodes,
      std::vector<stk::math::Vector3d> & intParamCoords,
      std::vector<int> & featureDomains) const;
  // The patch (an index of domains()) of the local facet closest to x, ties broken as the distance breaks them (by
  // facet centroid), so the same for any decomposition; -1 if the domains were not built or no facet is near.
  int patch_of_closest_facet(const stk::math::Vector3d & x) const;
  // The closest point on a domain of the surface: the domain (an index of domains()), the point, its distance, and the
  // direction of the domain there: the normal of the closest facet on a patch, the direction of the closest feature
  // edge on a curve, zero at a corner.
  struct ClosestPointOnDomain
  {
    int domain;
    stk::math::Vector3d closestPoint;
    double distance;
    stk::math::Vector3d direction;
  };
  // The closest point to x, closer than maxDistance, on the domains that isDomainIncluded accepts, after
  // prepare_to_compute; nullopt if there is none, or the domains were not built.  On a patch it is on its closest facet,
  // on a curve (3D) on its closest feature edge, at a corner the corner.  Ties in distance go to the lower dimension,
  // then the lower domain, then the facet or edge with the lower centroid (x, then y, then z), so that the result
  // depends on neither the decomposition nor the order of the facets, as long as every facet and feature within
  // maxDistance of x is here: for x in the query box, maxDistance at most the minimum query padding.
  std::optional<ClosestPointOnDomain> closest_point_on_domains(const stk::math::Vector3d & x,
      const double maxDistance,
      const std::function<bool(int)> & isDomainIncluded) const;
  // Each prepare_to_compute copies here the facets and sharp features within at least this distance of its query box
  // (more, as the distances need), for closest_point_on_domains.
  void set_minimum_query_padding(const double padding);
  // The sharp features near this processor's query points, after prepare_to_compute.
  const FacetMeshSharpFeatures & local_sharp_features() const { return myLocalSharpFeatures; }
  // The patches, curves and corners of a connected surface (merged vertices), after prepare_to_compute, else
  // nullptr.  The local facets have their patches (facet_mesh().facet_patch), and the local sharp features their
  // domains.
  const FacetMeshDomains * domains() const { return myDomains.get(); }
  // The number of times the domains were built (or found absent), so that what numbers them across surfaces knows
  // when to number them again.  Unchanged as long as the facets and their sharp features are.
  size_t domains_revision() const { return myDomainsRevision; }

protected:
  using VertexIdsAndCoords = FacetMesh::VertexIdsAndCoords;
  using FacetVertexIds = FacetMesh::FacetVertexIds;

  stk::ParallelMachine parallel_comm() const { return myMesh.comm(); }

  // An empty surface whose facets come from build_local_facets, called by the first
  // prepare_to_compute, or by every one with rebuildOwnedFacetsEachPrepare (for facets that follow
  // a changing mesh).
  MeshFacetedSurface(const stk::ParallelMachine comm,
      const unsigned dim,
      const bool haveConnectedSurface,
      const FacetMeshOptions & meshOptions = FacetMeshOptions{},
      const bool rebuildOwnedFacetsEachPrepare = false);

  // Collective.  Called by prepare_to_compute (once, or every time if rebuilding), with every
  // processor's query box: the facets this processor will own and the coordinates of their
  // vertices.
  virtual void build_local_facets(const std::vector<BoundingBox> & procQueryBboxes,
      VertexIdsAndCoords & vertexIdsAndCoords,
      FacetVertexIds & facetVertexIds);

private:
  friend class MeetingFacetedSurfaces;

  // Whether sharp features are found: with a feature angle, with open boundary edges as features, or where the
  // domain meets others.
  bool are_sharp_features_found() const
  {
    return myCosSharpFeatureAngle || myAreOpenBoundaryEdgesFeatures || myMeetingSurfaces;
  }
  void require_connected_surface_for_sharp_features() const;
  // Collective.  Builds the owned facets if they have not been, or are rebuilt each time, then removes
  // coincident ones and checks watertightness, as asked, if not done since they were built.
  void build_and_check_owned_facets(const BoundingBox & pointBbox);
  // Collective.  Finds the sharp features of the owned facets, if not done since they or the criteria
  // changed.
  void find_sharp_features_if_needed();
  // Collective.  Builds the domains of a connected surface from its owned facets and the sharp features found here.
  void build_domains();
  // The label of each owned facet (see label_facets_by_meeting_mesh) for finding its sharp features.
  void set_meeting_labels(std::vector<int> labels);
  // Joins the group of surfaces whose domains meet, leaving any it was in; its sharp features are found again.
  void join_meeting_surfaces(const std::shared_ptr<MeetingFacetedSurfaces> & group);

  template <class FACET>
  std::vector<FACET> build_facets(const std::vector<unsigned> & facets) const;
  // The pseudo normal at the vertex or edge of closestFacet where the closest point (with these
  // weights) lies, from the facets that share it.
  template <class FACET>
  stk::math::Vector3d compute_connected_pseudo_normal(
      const unsigned closestFacet, const stk::math::Vector3d & closestPtWeights) const;
  template <class FACET>
  stk::math::Vector3d
  compute_pseudo_normal_at_closest_point(const std::vector<FacetDistanceQuery<FACET>> & queries,
      const FacetDistanceQuery<FACET> & closestQuery,
      const unsigned closestFacet) const;
  template <class FACET>
  double point_distance(const stk::math::Vector3d & x,
      const double truncationLength,
      const double farFieldValue,
      const bool computeSignedDistance) const;
  // The distance to the closest facet, negative where the winding number of all of the facets is on the inside of
  // their orientation (above 0.5 for outward facets, above -0.5 for inward ones).
  // Collective.
  void build_winding_number(const BoundingBox & pointBbox);
  // Where the segment crosses the winding number's level 0.5 (in the facets' orientation), as a position along it in
  // [0, 1], or -1 if its ends are on the same side: where the side changes without a facet crossing the segment, as
  // across a hole in an open surface, so the surface spans the hole there.
  double winding_number_crossing_position(const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1, const double tol) const;
  // Whether x is on the negative side by the winding number (kept for each point asked about).
  bool is_on_negative_side_by_winding_number(const stk::math::Vector3d & x) const;
  // The crossing (sign of pt1's side and position) of a segment no facet crosses, where its ends' winding-number
  // sides differ, else (0, -1).
  std::pair<int, double> winding_number_crossing_of_segment_away_from_facets(
      const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1, const double tol) const;
  template <class FACET>
  double signed_distance_from_winding_number(
      const stk::math::Vector3d & x, const FacetDistanceQuery<FACET> & closestQuery) const;
  template <class FACET>
  stk::math::Vector3d
  closest_point_or_normal(const stk::math::Vector3d & x, const bool computeNormal) const;
  template <class FACET>
  stk::math::Vector3d velocity_at_closest_point_for_facets(const stk::math::Vector3d & x) const;
  template <class FACET>
  int patch_of_closest_facet_for_facets(const stk::math::Vector3d & x) const;
  template <class FACET>
  std::optional<ClosestPointOnDomain> closest_point_on_patches(const stk::math::Vector3d & x,
      const double maxDistance,
      const std::function<bool(int)> & isDomainIncluded) const;
  std::optional<ClosestPointOnDomain> closest_point_on_curves_or_corners(const stk::math::Vector3d & x,
      const double maxDistance,
      const std::function<bool(int)> & isDomainIncluded) const;
  template <class FACET>
  std::pair<int, double> compute_intersection_with_segment_for_facets(
      const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1) const;
  template <class FACET>
  void fill_segment_crossings_for_facets(const stk::math::Vector3d & pt0,
      const stk::math::Vector3d & pt1,
      const double edgeCrossingTol,
      std::vector<double> & crossingPositions) const;
  void build_search_tree(const BoundingBox & localPaddedQueryBbox);
  // Collective.  Gives each processor the sharp features within its box, and builds their search
  // trees.
  void distribute_sharp_features(const std::vector<BoundingBox> & procBboxes);
  void given_facets_were_set();
  // Collective.  Whether the ghosts, search trees and local sharp features of the last
  // prepare_to_compute serve these queries too, so that they need not be built again: the owned facets
  // are the same, and on every processor the query box is inside the one they were built for, with the
  // same truncation length (as while snapping moves the nodes toward the surface).
  bool is_last_preparation_valid_for(const BoundingBox & pointBbox, const double truncationLength) const;
  std::vector<unsigned>
  find_nearest_facets(const stk::math::Vector3d & x, const double maxSearchRadius) const;

  FacetMesh myMesh;
  bool myHaveConnectedSurface;

  // Built by prepare_to_compute over the facets (owned and ghosted) within the local narrow band.
  std::unique_ptr<SearchTree<unsigned>> myTree;
  bool myRebuildOwnedFacetsEachPrepare{false};
  bool myHaveBuiltOwnedFacets{false};
  bool myHaveCheckedOwnedFacets{false};
  bool myRemoveCoincidentFacets{false};
  FacetedSurfaceSignMethod mySignMethod{FacetedSurfaceSignMethod::PSEUDO_NORMAL};
  // Built with the search trees by prepare_to_compute, with the winding-number sign method, and the side (whether
  // negative) of each point it has been evaluated at since.
  std::unique_ptr<DistributedWindingNumber> myWindingNumber;
  struct ExactPointHash
  {
    size_t operator()(const stk::math::Vector3d & x) const
    {
      size_t hash = 0;
      for (unsigned d = 0; d < 3; ++d)
        hash = hash * 1000003u ^ std::hash<double>()((x[d] == 0.) ? 0. : x[d]);
      return hash;
    }
  };
  mutable std::unordered_map<stk::math::Vector3d, bool, ExactPointHash> myWindingNumberSides;
  // The distances of the points asked about since the last preparation, by the exact query: a point is asked about
  // many times (by each edge it is an end of, and again in each snapping iteration), and each answer is the same.
  struct DistanceQuery
  {
    stk::math::Vector3d x;
    double truncationLength;
    double farFieldValue;
    bool isSigned;
    bool operator==(const DistanceQuery & other) const
    {
      return x == other.x && truncationLength == other.truncationLength && farFieldValue == other.farFieldValue &&
          isSigned == other.isSigned;
    }
  };
  struct DistanceQueryHash
  {
    size_t operator()(const DistanceQuery & query) const
    {
      size_t hash = ExactPointHash()(query.x);
      hash = hash * 1000003u ^ std::hash<double>()(query.truncationLength);
      hash = hash * 1000003u ^ std::hash<double>()(query.farFieldValue);
      return 2 * hash + (query.isSigned ? 1 : 0);
    }
  };
  mutable std::unordered_map<DistanceQuery, double, DistanceQueryHash> myPointDistances;
  double cached_point_distance(const stk::math::Vector3d & x,
      const double truncationLength,
      const double farFieldValue,
      const bool isSigned) const;
  bool myCheckWatertight{false};
  std::optional<BoundingBox> myWatertightBbox;
  VertexIdsAndCoords myGivenVertexIdsAndCoords;
  FacetVertexIds myGivenFacetVertexIds;
  std::vector<stk::math::Vector3d> myGivenVertexVelocities;
  size_t myNumSearchedFacets{0};
  double myMinimumQueryPadding{0.};

  std::optional<double> myCosSharpFeatureAngle;
  bool myAreOpenBoundaryEdgesFeatures{false};
  std::shared_ptr<MeetingFacetedSurfaces> myMeetingSurfaces;
  std::vector<int> myMeetingLabels;
  bool myHaveFoundSharpFeatures{false};
  bool myHaveFoundAnySharpFeatures{false};
  bool myHaveFoundAnySharpFeaturesAtAngle{false};
  FacetMeshSharpFeatures mySharpFeaturesFoundHere; // each found by one processor
  FacetMeshSharpFeatures myLocalSharpFeatures;
  std::unique_ptr<FacetMeshDomains> myDomains;
  size_t myDomainsRevision{0};
  std::unique_ptr<SearchTree<unsigned>> myFeatureEdgeTree;
  std::unique_ptr<SearchTree<unsigned>> myCornerTree;
  // The query box and truncation length of the last prepare_to_compute that built the ghosts, search
  // trees and local sharp features, if the owned facets have not changed since.
  struct PreparedQuery
  {
    BoundingBox pointBbox;
    double truncationLength;
  };
  std::optional<PreparedQuery> myPreparedQuery;
  // The prepared query and what was computed with it no longer hold (the facets, their features or the sign changed).
  void forget_prepared_query();
};

// Faceted surfaces bounding domains that meet where they have facets at exactly the same locations (as
// mating surfaces do), whose sharp features include the edges and corners where the domains their facets
// meet change, unioned with those sharper than each surface's feature angle, if it has one (see
// find_sharp_features_by_vertex_ids).  When any of them is first prepared, the owned facets of every one
// are built, and labeled with the surfaces they meet (label_facets_by_meeting_mesh); again if any is given
// new facets.  The surfaces must be connected, not rebuild their facets at each prepare_to_compute, and
// outlive the group.
// A group of faceted surfaces whose domains meet, each respecting the sharp features where its domain meets the
// others.  Each member holds the group (shared), and the group refers to its members, which leave it when they join
// another group or are destroyed, so that it refers only to living surfaces.
class MeetingFacetedSurfaces
{
public:
  // Makes the surfaces a group (each leaving any group it was in).  They must be connected and not rebuilt as they
  // move.
  static void respect_sharp_features_where_domains_meet(const std::vector<MeshFacetedSurface *> & surfaces);

  // Collective.  Builds the owned facets of every surface and labels them, unless done since they changed.
  void label_where_domains_meet_if_needed(const BoundingBox & pointBbox);
  void facets_changed() { myHaveLabeled = false; }

  void add_surface(MeshFacetedSurface * surface);
  void remove_surface(const MeshFacetedSurface * surface);

private:
  std::vector<MeshFacetedSurface *> mySurfaces;
  bool myHaveLabeled{false};
};

// For each MeshFacetedSurface among the surfaces that checks watertightness but has no
// watertight bounding box, default its restriction box to bbox.  Other surfaces are ignored.
void default_watertight_bounding_box_from_domain(
    const std::vector<std::shared_ptr<Surface>> & surfaces, const BoundingBox & bbox);

} // namespace krino

#endif /* KRINO_KRINO_FACETED_SURFACE_AKRI_MESHFACETEDSURFACE_HPP_ */
