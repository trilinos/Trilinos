// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_CubitJournal.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_MathUtil.hpp>
#include <Akri_QualityMetric.hpp>
#include <Akri_Segment.hpp>
#include <Akri_Facet.hpp>
#include <Akri_FacetMeshChecks.hpp>
#include <Akri_FacetedSurfaceCalcs.hpp>
#include <Akri_IntersectionUtils.hpp>
#include <Akri_Sign.hpp>
#include <Akri_SurfaceIntersectionFromSignedDistance.hpp>
#include <Akri_Triangle.hpp>

#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>
#include <stk_util/environment/WallTime.hpp>
#include <stk_util/util/ReportHandler.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>

namespace krino
{

static std::vector<std::pair<FacetVertexId, stk::math::Vector3d>>
vertex_ids_and_coords_from_indices(const std::vector<stk::math::Vector3d> & vertices)
{
  std::vector<std::pair<FacetVertexId, stk::math::Vector3d>> vertexIdsAndCoords;
  vertexIdsAndCoords.reserve(vertices.size());
  for (size_t i = 0; i < vertices.size(); ++i)
    vertexIdsAndCoords.emplace_back(i + 1, vertices[i]);
  return vertexIdsAndCoords;
}

static std::vector<std::array<FacetVertexId, 3>>
facet_vertex_ids_from_indices(const std::vector<std::array<unsigned, 3>> & facetVertexIndices)
{
  std::vector<std::array<FacetVertexId, 3>> facetVertexIds;
  facetVertexIds.reserve(facetVertexIndices.size());
  for (auto & facet : facetVertexIndices)
    facetVertexIds.push_back({{facet[0] + 1, facet[1] + 1, facet[2] + 1}});
  return facetVertexIds;
}

MeshFacetedSurface::MeshFacetedSurface(const stk::ParallelMachine comm,
    const unsigned dim,
    const std::vector<stk::math::Vector3d> & vertices,
    const std::vector<std::array<unsigned, 3>> & facetVertexIndices,
    const bool haveConnectedSurface)
    : MeshFacetedSurface(comm,
          dim,
          vertex_ids_and_coords_from_indices(vertices),
          facet_vertex_ids_from_indices(facetVertexIndices),
          haveConnectedSurface)
{
}

MeshFacetedSurface::MeshFacetedSurface(const stk::ParallelMachine comm,
    const unsigned dim,
    const std::vector<std::pair<FacetVertexId, stk::math::Vector3d>> & vertexIdsAndCoords,
    const std::vector<std::array<FacetVertexId, 3>> & facetVertexIds,
    const bool haveConnectedSurface)
    : MeshFacetedSurface(comm, dim, haveConnectedSurface)
{
  myGivenVertexIdsAndCoords = vertexIdsAndCoords;
  myGivenFacetVertexIds = facetVertexIds;
}

MeshFacetedSurface::MeshFacetedSurface(const stk::ParallelMachine comm,
    const unsigned dim,
    const std::vector<std::pair<FacetVertexId, stk::math::Vector3d>> & vertexIdsAndCoords,
    const std::vector<std::array<FacetVertexId, 3>> & facetVertexIds,
    const std::vector<stk::math::Vector3d> & vertexVelocities,
    const bool haveConnectedSurface)
    : MeshFacetedSurface(
          comm, dim, haveConnectedSurface, FacetMeshOptions{.withVertexVelocities = true})
{
  myGivenVertexIdsAndCoords = vertexIdsAndCoords;
  myGivenFacetVertexIds = facetVertexIds;
  myGivenVertexVelocities = vertexVelocities;
}

MeshFacetedSurface::MeshFacetedSurface(const stk::ParallelMachine comm,
    const unsigned dim,
    const std::vector<stk::math::Vector3d> & facetVertexCoords)
    : MeshFacetedSurface(comm, dim, false, FacetMeshOptions{.sharedVertices = false})
{
  myMesh.set_owned_facets_from_coordinates(facetVertexCoords);
  given_facets_were_set();
}

MeshFacetedSurface::MeshFacetedSurface(const stk::ParallelMachine comm,
    const unsigned dim,
    const bool haveConnectedSurface,
    const FacetMeshOptions & meshOptions,
    const bool rebuildOwnedFacetsEachPrepare)
    : myMesh(comm, dim, meshOptions),
      myHaveConnectedSurface(haveConnectedSurface),
      myRebuildOwnedFacetsEachPrepare(rebuildOwnedFacetsEachPrepare)
{
}

void MeshFacetedSurface::set_facets(const FacetCoordinates & facets)
{
  const unsigned dim = myMesh.spatial_dimension();
  STK_ThrowRequireMsg(facets.spatial_dimension() == dim,
      "MeshFacetedSurface of dimension " << dim << " given facets of dimension "
                                         << facets.spatial_dimension() << ".");
  if (myMesh.has_shared_vertices() || myMesh.has_vertex_velocities())
    myMesh = FacetMesh(myMesh.comm(), dim, FacetMeshOptions{.sharedVertices = false});
  myHaveConnectedSurface = false;
  myMesh.set_owned_facets_from_coordinates(facets.coordinates());
  given_facets_were_set();
}

void MeshFacetedSurface::set_facets(const FacetMesh::VertexIdsAndCoords & vertexIdsAndCoords,
    const FacetMesh::FacetVertexIds & facetVertexIds,
    const bool haveConnectedSurface)
{
  if (!myMesh.has_shared_vertices() || myMesh.has_vertex_velocities())
    myMesh = FacetMesh(myMesh.comm(), myMesh.spatial_dimension());
  myHaveConnectedSurface = haveConnectedSurface;
  myMesh.set_owned_facets(vertexIdsAndCoords, facetVertexIds);
  given_facets_were_set();
}

void MeshFacetedSurface::given_facets_were_set()
{
  myGivenVertexIdsAndCoords.clear();
  myGivenFacetVertexIds.clear();
  myGivenVertexVelocities.clear();
  myHaveBuiltOwnedFacets = true;
  myHaveCheckedOwnedFacets = false;
  forget_prepared_query();
  if (myMeetingSurfaces) myMeetingSurfaces->facets_changed();
}

bool MeshFacetedSurface::is_last_preparation_valid_for(const BoundingBox & pointBbox, const double truncationLength) const
{
  const bool isValidHere = myPreparedQuery && myPreparedQuery->truncationLength == truncationLength &&
      (!pointBbox.valid() || (myPreparedQuery->pointBbox.valid() && myPreparedQuery->pointBbox.contains(pointBbox)));
  return stk::is_true_on_all_procs(parallel_comm(), isValidHere);
}

FacetCoordinates MeshFacetedSurface::owned_facet_coordinates() const
{
  const unsigned dim = myMesh.spatial_dimension();
  FacetCoordinates facets(dim);
  for (unsigned f = 0; f < myMesh.num_owned_facets(); ++f)
  {
    const auto v = myMesh.facet_vertices(f);
    if (dim == 3)
      facets.emplace_back_3d(myMesh.vertex_coordinates(v[0]),
          myMesh.vertex_coordinates(v[1]),
          myMesh.vertex_coordinates(v[2]));
    else
      facets.emplace_back_2d(myMesh.vertex_coordinates(v[0]), myMesh.vertex_coordinates(v[1]));
  }
  return facets;
}

template <class FACET>
static void accumulate_owned_facet_areas(
    const FacetMesh & mesh, double & minArea, double & maxArea, double & totalArea)
{
  for (unsigned f = 0; f < mesh.num_owned_facets(); ++f)
  {
    const double area = mesh.make_facet<FACET>(f).facet_area();
    totalArea += area;
    minArea = std::min(area, minArea);
    maxArea = std::max(area, maxArea);
  }
}

std::string MeshFacetedSurface::print_sizes() const
{
  const stk::ParallelMachine comm = myMesh.comm();
  const unsigned localNumFacets = myMesh.num_owned_facets();
  unsigned numFacets = 0;
  stk::all_reduce_sum(comm, &localNumFacets, &numFacets, 1);

  double localTotalArea = 0.0;
  double localMaxArea = -1.0;
  double localMinArea = std::numeric_limits<double>::max();
  if (myMesh.spatial_dimension() == 3)
    accumulate_owned_facet_areas<Facet3d>(myMesh, localMinArea, localMaxArea, localTotalArea);
  else
    accumulate_owned_facet_areas<Facet2d>(myMesh, localMinArea, localMaxArea, localTotalArea);
  double minArea = 0., maxArea = 0., totalArea = 0.;
  stk::all_reduce_min(comm, &localMinArea, &minArea, 1);
  stk::all_reduce_max(comm, &localMaxArea, &maxArea, 1);
  stk::all_reduce_sum(comm, &localTotalArea, &totalArea, 1);

  std::ostringstream out;
  out << "\t " << "Global sizes: { " << numFacets << " facets on }" << std::endl;
  out << "\t " << "Local sizes: { " << localNumFacets << " facets on }" << std::endl;
  out << "\t Global areas: { Min = " << minArea << ", Max = " << maxArea
      << ", Total = " << totalArea << " }" << std::endl;
  return out.str();
}

void MeshFacetedSurface::build_local_facets(const std::vector<BoundingBox> & /*procQueryBboxes*/,
    VertexIdsAndCoords & vertexIdsAndCoords,
    FacetVertexIds & facetVertexIds)
{
  vertexIdsAndCoords.swap(myGivenVertexIdsAndCoords);
  facetVertexIds.swap(myGivenFacetVertexIds);
}

MeshFacetedSurface::~MeshFacetedSurface()
{
  if (myMeetingSurfaces) myMeetingSurfaces->remove_surface(this);
}

void MeshFacetedSurface::join_meeting_surfaces(const std::shared_ptr<MeetingFacetedSurfaces> & group)
{
  STK_ThrowRequireMsg(myHaveConnectedSurface && myMesh.has_shared_vertices(),
      "Sharp features where domains meet are only supported for connected faceted surfaces (with merged vertices).");
  STK_ThrowRequireMsg(!myRebuildOwnedFacetsEachPrepare,
      "Sharp features where domains meet are not supported for faceted surfaces that are rebuilt as they move.");
  if (myMeetingSurfaces) myMeetingSurfaces->remove_surface(this);
  myMeetingSurfaces = group;
  group->add_surface(this);
  myHaveFoundSharpFeatures = false;
}

void MeshFacetedSurface::build_search_tree(const BoundingBox & localPaddedQueryBbox)
{
  std::vector<unsigned> facetsInBand;
  for (unsigned facet = 0; facet < myMesh.num_facets(); ++facet)
    if (myMesh.facet_bounding_box(facet).intersects(localPaddedQueryBbox))
      facetsInBand.push_back(facet);
  myNumSearchedFacets = facetsInBand.size();

  myTree = std::make_unique<SearchTree<unsigned>>(
      facetsInBand,
      [&](const unsigned facet) { return myMesh.facet_centroid(facet); },
      [&](const unsigned facet, BoundingBox & bbox)
      {
        for (unsigned n = 0; n < myMesh.spatial_dimension(); ++n)
          bbox.accommodate(myMesh.vertex_coordinates(myMesh.facet_vertices(facet)[n]));
      });
}

void MeshFacetedSurface::build_and_check_owned_facets(const BoundingBox & pointBbox)
{
  if (!myHaveBuiltOwnedFacets || myRebuildOwnedFacetsEachPrepare)
  {
    std::vector<BoundingBox> procQueryBboxes;
    BoundingBox::gather_bboxes(pointBbox, procQueryBboxes);
    VertexIdsAndCoords vertexIdsAndCoords;
    FacetVertexIds facetVertexIds;
    build_local_facets(procQueryBboxes, vertexIdsAndCoords, facetVertexIds);
    myMesh.set_owned_facets(vertexIdsAndCoords, facetVertexIds, myGivenVertexVelocities);
    myGivenVertexVelocities.clear();
    myHaveBuiltOwnedFacets = true;
    myHaveCheckedOwnedFacets = false;
  }

  if (!myHaveCheckedOwnedFacets)
  {
    forget_prepared_query();
    myHaveFoundSharpFeatures = false;
    // With connected facets (merged vertices) facets and edges are matched by their vertex ids,
    // otherwise by location.
    if (myRemoveCoincidentFacets)
    {
      const size_t numRemoved = myHaveConnectedSurface ?
          remove_coincident_facets_by_vertex_ids(myMesh) :
          remove_coincident_facets_by_location(myMesh);
      if (numRemoved > 0)
        krinolog << "Removed " << numRemoved << " redundant coincident facets." << stk::diag::dendl;
    }
    if (myCheckWatertight)
      report_non_watertight_edges(myMesh.comm(),
          myHaveConnectedSurface ?
              find_non_watertight_edges_by_vertex_ids(myMesh, myWatertightBbox) :
              find_non_watertight_edges_by_location(myMesh, myWatertightBbox));
    myHaveCheckedOwnedFacets = true;
  }
}

void MeshFacetedSurface::find_sharp_features_if_needed()
{
  if (myHaveFoundSharpFeatures) return;
  forget_prepared_query();
  mySharpFeaturesFoundHere = are_sharp_features_found() ?
      find_sharp_features_by_vertex_ids(
          myMesh, SharpFeatureCriteria{myCosSharpFeatureAngle, myAreOpenBoundaryEdgesFeatures, myMeetingLabels}) :
      FacetMeshSharpFeatures{};
  myHaveFoundAnySharpFeatures = are_sharp_features_found() &&
      stk::is_true_on_any_proc(myMesh.comm(),
          !mySharpFeaturesFoundHere.edges.empty() || !mySharpFeaturesFoundHere.corners.empty());

  // Whether any are there at the angle alone: the features found are those of every criterion together, so with
  // topological criteria too, look again with the angle only.
  // (Collective: myMeetingLabels has one label per owned facet, so it can be empty on some processors.)
  const bool hasTopologicalCriteria =
      myAreOpenBoundaryEdgesFeatures || stk::is_true_on_any_proc(myMesh.comm(), !myMeetingLabels.empty());
  if (!myCosSharpFeatureAngle || !myHaveFoundAnySharpFeatures)
    myHaveFoundAnySharpFeaturesAtAngle = false;
  else if (!hasTopologicalCriteria)
    myHaveFoundAnySharpFeaturesAtAngle = true;
  else
  {
    const FacetMeshSharpFeatures atAngle =
        find_sharp_features_by_vertex_ids(myMesh, SharpFeatureCriteria{myCosSharpFeatureAngle, false, {}});
    myHaveFoundAnySharpFeaturesAtAngle =
        stk::is_true_on_any_proc(myMesh.comm(), !atAngle.edges.empty() || !atAngle.corners.empty());
  }
  build_domains();
  myHaveFoundSharpFeatures = true;
}

void MeshFacetedSurface::build_domains()
{
  ++myDomainsRevision;
  myDomains.reset();
  if (!myHaveConnectedSurface || !myMesh.has_shared_vertices()) return;
  myDomains = std::make_unique<FacetMeshDomains>(build_facet_mesh_domains(myMesh, mySharpFeaturesFoundHere));
  myMesh.set_owned_facet_patches(myDomains->ownedFacetPatches);
  for (auto & edge : mySharpFeaturesFoundHere.edges)
    edge.domain = myDomains->curve_domain(myDomains->curveOfFeatureEdge.at(edge.vertexIds));
  for (auto & corner : mySharpFeaturesFoundHere.corners)
    corner.domain = myDomains->corner_domain(myDomains->cornerOfVertex.at(corner.vertexId));
}

void MeshFacetedSurface::set_meeting_labels(std::vector<int> labels)
{
  myMeetingLabels = std::move(labels);
  myHaveFoundSharpFeatures = false;
}

void MeshFacetedSurface::prepare_to_compute(
    const double /*time*/, const BoundingBox & pointBbox, const double truncationLength)
{
  if (myMeetingSurfaces) myMeetingSurfaces->label_where_domains_meet_if_needed(pointBbox);
  build_and_check_owned_facets(pointBbox);
  find_sharp_features_if_needed();

  if (is_last_preparation_valid_for(pointBbox, truncationLength)) return;
  myPointDistances.clear();

  // Prepared for the points' box padded by a twentieth of its diagonal, so that the points can move a little, as the
  // nodes on a processor's boundary do when they are snapped, without the facets being ghosted and searched again.
  BoundingBox preparedBbox = pointBbox;
  if (preparedBbox.valid()) preparedBbox.pad(0.05 * std::sqrt(preparedBbox.size_squared()));

  const std::vector<BoundingBox> procPaddedQueryBboxes = fill_processor_bounding_boxes(
      myMesh.owned_facets_bounding_box(), preparedBbox, truncationLength, myMinimumQueryPadding);
  myMesh.update_ghost_facets(procPaddedQueryBboxes);
  build_search_tree(procPaddedQueryBboxes[stk::parallel_machine_rank(myMesh.comm())]);
  if (are_sharp_features_found()) distribute_sharp_features(procPaddedQueryBboxes);
  if (FacetedSurfaceSignMethod::WINDING_NUMBER == mySignMethod)
    build_winding_number(preparedBbox);
  myPreparedQuery = PreparedQuery{preparedBbox, truncationLength};
}

void MeshFacetedSurface::forget_prepared_query()
{
  myPreparedQuery.reset();
  myPointDistances.clear();
}

void MeshFacetedSurface::require_connected_surface_for_sharp_features() const
{
  STK_ThrowRequireMsg(myHaveConnectedSurface && myMesh.has_shared_vertices(),
      "Sharp features are only supported for connected faceted surfaces (with merged vertices).");
}

void MeshFacetedSurface::set_sharp_feature_angle(const double featureAngleInDegrees)
{
  require_connected_surface_for_sharp_features();
  myCosSharpFeatureAngle = std::cos(featureAngleInDegrees * std::numbers::pi / 180.);
  myHaveFoundSharpFeatures = false; // find the features at the next prepare_to_compute
}

void MeshFacetedSurface::set_open_boundary_edges_are_sharp_features()
{
  require_connected_surface_for_sharp_features();
  myAreOpenBoundaryEdgesFeatures = true;
  myHaveFoundSharpFeatures = false; // find the features at the next prepare_to_compute
}

void MeetingFacetedSurfaces::respect_sharp_features_where_domains_meet(const std::vector<MeshFacetedSurface *> & surfaces)
{
  auto group = std::make_shared<MeetingFacetedSurfaces>();
  for (auto * surface : surfaces)
    surface->join_meeting_surfaces(group);
}

void MeetingFacetedSurfaces::add_surface(MeshFacetedSurface * surface)
{
  mySurfaces.push_back(surface);
  myHaveLabeled = false;
}

void MeetingFacetedSurfaces::remove_surface(const MeshFacetedSurface * surface)
{
  mySurfaces.erase(std::remove(mySurfaces.begin(), mySurfaces.end(), surface), mySurfaces.end());
  myHaveLabeled = false;
}

void MeetingFacetedSurfaces::label_where_domains_meet_if_needed(const BoundingBox & pointBbox)
{
  if (myHaveLabeled) return;
  std::vector<const FacetMesh *> meshes;
  for (auto * surface : mySurfaces)
  {
    surface->build_and_check_owned_facets(pointBbox);
    meshes.push_back(&surface->facet_mesh());
  }
  std::vector<std::vector<int>> labels = label_facets_by_meeting_mesh(meshes);
  for (size_t i = 0; i < mySurfaces.size(); ++i)
    mySurfaces[i]->set_meeting_labels(std::move(labels[i]));
  myHaveLabeled = true;
}

static BoundingBox bounding_box_of_points(const std::initializer_list<stk::math::Vector3d> & points)
{
  BoundingBox bbox;
  for (auto & point : points)
    bbox.accommodate(point);
  return bbox;
}

void MeshFacetedSurface::distribute_sharp_features(const std::vector<BoundingBox> & procBboxes)
{
  const int numProcs = procBboxes.size();
  stk::CommSparse commSparse(myMesh.comm());
  stk::pack_and_communicate(commSparse,
      [&]()
      {
        for (int proc = 0; proc < numProcs; ++proc)
        {
          stk::CommBuffer & buffer = commSparse.send_buffer(proc);
          for (auto & edge : mySharpFeaturesFoundHere.edges)
            if (procBboxes[proc].intersects(
                    bounding_box_of_points({edge.coords[0], edge.coords[1]})))
            {
              buffer.pack(true);
              buffer.pack(edge);
            }
          for (auto & corner : mySharpFeaturesFoundHere.corners)
            if (procBboxes[proc].contains(corner.coords))
            {
              buffer.pack(false);
              buffer.pack(corner);
            }
        }
      });

  myLocalSharpFeatures.edges.clear();
  myLocalSharpFeatures.corners.clear();
  stk::unpack_communications(commSparse,
      [&](int proc)
      {
        stk::CommBuffer & buffer = commSparse.recv_buffer(proc);
        while (buffer.remaining())
        {
          bool isEdge = false;
          buffer.unpack(isEdge);
          if (isEdge)
            buffer.unpack(myLocalSharpFeatures.edges.emplace_back());
          else
            buffer.unpack(myLocalSharpFeatures.corners.emplace_back());
        }
      });

  const auto & edges = myLocalSharpFeatures.edges;
  std::vector<unsigned> edgeIndices(edges.size());
  std::iota(edgeIndices.begin(), edgeIndices.end(), 0);
  myFeatureEdgeTree = std::make_unique<SearchTree<unsigned>>(
      edgeIndices,
      [&](const unsigned e) { return 0.5 * (edges[e].coords[0] + edges[e].coords[1]); },
      [&](const unsigned e, BoundingBox & bbox)
      {
        bbox.accommodate(edges[e].coords[0]);
        bbox.accommodate(edges[e].coords[1]);
      });
  const auto & corners = myLocalSharpFeatures.corners;
  std::vector<unsigned> cornerIndices(corners.size());
  std::iota(cornerIndices.begin(), cornerIndices.end(), 0);
  myCornerTree = std::make_unique<SearchTree<unsigned>>(
      cornerIndices,
      [&](const unsigned c) { return corners[c].coords; },
      [&](const unsigned c, BoundingBox & bbox) { bbox.accommodate(corners[c].coords); });
}

void MeshFacetedSurface::fill_triangle_intersection_parametric_coordinates(
    const std::array<stk::math::Vector3d, 3> & triNodes,
    std::vector<stk::math::Vector3d> & intParamCoords) const
{
  std::vector<int> featureDomains;
  fill_triangle_intersection_parametric_coordinates_and_domains(triNodes, intParamCoords, featureDomains);
}

void MeshFacetedSurface::fill_triangle_intersection_parametric_coordinates_and_domains(
    const std::array<stk::math::Vector3d, 3> & triNodes,
    std::vector<stk::math::Vector3d> & intParamCoords,
    std::vector<int> & featureDomains) const
{
  intParamCoords.clear();
  featureDomains.clear();
  if (!are_sharp_features_found()) return;
  STK_ThrowRequireMsg(myCornerTree,
      "MeshFacetedSurface: call prepare_to_compute before finding sharp feature intersections.");
  BoundingBox triBbox = bounding_box_of_points({triNodes[0], triNodes[1], triNodes[2]});
  triBbox.pad_epsilon();
  std::vector<unsigned> candidates;
  if (spatial_dimension() == 3)
  {
    // The feature edges crossing the triangle (a face of a tetrahedron).
    myFeatureEdgeTree->get_intersecting_entities(triBbox, candidates);
    const auto [triArea, triNormal] = CalcTriangle3<double>::area_and_normal(triNodes);
    for (const unsigned e : candidates)
    {
      const FacetMeshSharpFeatures::Edge & edge = myLocalSharpFeatures.edges[e];
      append_triangle_edge_intersection_parametric_coordinates(
          triNodes, triArea, triNormal, edge.coords[0], edge.coords[1], intParamCoords);
      featureDomains.resize(intParamCoords.size(), edge.domain);
    }
  }
  else
  {
    // The corners in the triangle (a 2D element).
    myCornerTree->get_intersecting_entities(triBbox, candidates);
    for (const unsigned c : candidates)
    {
      const FacetMeshSharpFeatures::Corner & corner = myLocalSharpFeatures.corners[c];
      append_triangle_intersection_parametric_coordinates(triNodes, corner.coords, intParamCoords);
      featureDomains.resize(intParamCoords.size(), corner.domain);
    }
  }
}

void MeshFacetedSurface::fill_tetrahedon_intersection_parametric_coordinates(
    const std::array<stk::math::Vector3d, 4> & tetNodes,
    std::vector<stk::math::Vector3d> & intParamCoords) const
{
  std::vector<int> featureDomains;
  fill_tetrahedon_intersection_parametric_coordinates_and_domains(tetNodes, intParamCoords, featureDomains);
}

void MeshFacetedSurface::fill_tetrahedon_intersection_parametric_coordinates_and_domains(
    const std::array<stk::math::Vector3d, 4> & tetNodes,
    std::vector<stk::math::Vector3d> & intParamCoords,
    std::vector<int> & featureDomains) const
{
  intParamCoords.clear();
  featureDomains.clear();
  if (!are_sharp_features_found()) return;
  STK_ThrowRequireMsg(myCornerTree,
      "MeshFacetedSurface: call prepare_to_compute before finding sharp feature intersections.");
  BoundingBox tetBbox =
      bounding_box_of_points({tetNodes[0], tetNodes[1], tetNodes[2], tetNodes[3]});
  tetBbox.pad_epsilon();
  std::vector<unsigned> candidates;
  myCornerTree->get_intersecting_entities(tetBbox, candidates);
  for (const unsigned c : candidates)
  {
    const FacetMeshSharpFeatures::Corner & corner = myLocalSharpFeatures.corners[c];
    append_tetrahedron_intersection_parametric_coordinates(tetNodes, corner.coords, intParamCoords);
    featureDomains.resize(intParamCoords.size(), corner.domain);
  }
}

std::vector<unsigned> MeshFacetedSurface::find_nearest_facets(
    const stk::math::Vector3d & x, const double maxSearchRadius) const
{
  STK_ThrowRequireMsg(
      myTree, "MeshFacetedSurface: call prepare_to_compute before computing distances.");
  std::vector<unsigned> nearestFacets;
  myTree->find_closest_entities(x, nearestFacets, maxSearchRadius);
  return nearestFacets;
}

template <class FACET>
std::vector<FACET> MeshFacetedSurface::build_facets(const std::vector<unsigned> & facets) const
{
  std::vector<FACET> result;
  result.reserve(facets.size());
  for (auto facet : facets)
    result.push_back(myMesh.make_facet<FACET>(facet));
  return result;
}

void MeshFacetedSurface::add_to_journal(CubitJournal & journal, const BoundingBox & region) const
{
  if (!myTree) return;
  std::vector<unsigned> facetsInRegion;
  myTree->get_intersecting_entities(region, facetsInRegion);
  journal.add_comment(std::to_string(facetsInRegion.size()) + " facets of a faceted surface");
  if (spatial_dimension() == 3)
  {
    for (const Facet3d & facet : build_facets<Facet3d>(facetsInRegion))
      journal.add_tri({{facet.facet_vertex(0), facet.facet_vertex(1), facet.facet_vertex(2)}});
  }
  else
  {
    for (const Facet2d & facet : build_facets<Facet2d>(facetsInRegion))
      journal.add_segment(facet.facet_vertex(0), facet.facet_vertex(1));
  }
}

template <class FACET>
static std::vector<const FACET *> pointers_to(const std::vector<FACET> & facets)
{
  std::vector<const FACET *> facetPtrs;
  facetPtrs.reserve(facets.size());
  for (auto & facet : facets)
    facetPtrs.push_back(&facet);
  return facetPtrs;
}

template <class FACET>
stk::math::Vector3d MeshFacetedSurface::compute_connected_pseudo_normal(
    const unsigned closestFacet, const stk::math::Vector3d & closestPtWeights) const
{
  // The closest point is on the vertex or edge of closestFacet given by its vertices with
  // non-negligible weight (the tolerance of is_closest_point_on_facet_edge_or_vertex).
  constexpr double edgeTol = 1.e-6;
  const auto & closestFacetVertices = myMesh.facet_vertices(closestFacet);
  std::array<unsigned, 2> featureVertices{{0, 0}};
  unsigned numFeatureVertices = 0;
  for (int n = 0; n < FACET::DIM; ++n)
    if (closestPtWeights[n] >= edgeTol)
      featureVertices[numFeatureVertices++] = closestFacetVertices[n];
  STK_ThrowRequire(numFeatureVertices == 1 || numFeatureVertices == 2);
  const bool isVertex = numFeatureVertices == 1;

  // Every facet sharing the vertex or edge is on this processor: it contains the closest point,
  // which is inside the padded query box, so it is owned or ghosted here.
  stk::math::Vector3d pseudoNormal = stk::math::Vector3d::ZERO;
  const unsigned vertex = featureVertices[0];
  for (const unsigned facetIndex : myMesh.vertex_facets(vertex))
  {
    const auto facetVertices = myMesh.facet_vertices(facetIndex);
    if (!isVertex &&
        std::find(facetVertices.begin(), facetVertices.end(), featureVertices[1]) ==
            facetVertices.end())
      continue;

    const FACET facet = myMesh.make_facet<FACET>(facetIndex);
    if (facet.degenerate()) continue;

    if constexpr (3 == FACET::DIM)
    {
      if (isVertex)
      {
        // Weight by the facet's angle at the vertex.
        const int n0 =
            std::find(facetVertices.begin(), facetVertices.end(), vertex) - facetVertices.begin();
        const stk::math::Vector3d edge0 = facet.facet_vertex((n0 + 1) % 3) - facet.facet_vertex(n0);
        const stk::math::Vector3d edge1 = facet.facet_vertex((n0 + 2) % 3) - facet.facet_vertex(n0);
        const double cosAngle =
            std::clamp(Dot(edge0, edge1) / (edge0.length() * edge1.length()), -1., 1.);
        pseudoNormal += facet.facet_normal() * std::acos(cosAngle);
        continue;
      }
    }
    pseudoNormal += facet.facet_normal();
  }
  return pseudoNormal;
}

template <class FACET>
stk::math::Vector3d MeshFacetedSurface::compute_pseudo_normal_at_closest_point(
    const std::vector<FacetDistanceQuery<FACET>> & queries,
    const FacetDistanceQuery<FACET> & closestQuery,
    const unsigned closestFacet) const
{
  if (myHaveConnectedSurface)
    return compute_connected_pseudo_normal<FACET>(
        closestFacet, closestQuery.closest_point_weights());
  return compute_pseudo_normal(queries, closestQuery);
}

template <class FACET>
double MeshFacetedSurface::point_distance(const stk::math::Vector3d & x,
    const double truncationLength,
    const double farFieldValue,
    const bool computeSignedDistance) const
{
  const std::vector<unsigned> nearestFacetIndices = find_nearest_facets(x, truncationLength);
  const std::vector<FACET> nearestFacets = build_facets<FACET>(nearestFacetIndices);
  if (!computeSignedDistance || nearestFacets.empty())
    return point_distance_given_nearest_facets(
        x, pointers_to(nearestFacets), truncationLength, farFieldValue, computeSignedDistance);

  const std::vector<FacetDistanceQuery<FACET>> queries =
      build_distance_queries(x, pointers_to(nearestFacets));
  STK_ThrowRequireMsg(
      !queries.empty(), "All facets are degenerate in MeshFacetedSurface::point_distance.");
  const FacetDistanceQuery<FACET> & closestQuery = find_closest_facet(queries);
  const unsigned closestFacet = nearestFacetIndices[&closestQuery.facet() - nearestFacets.data()];

  const double dist = (FacetedSurfaceSignMethod::WINDING_NUMBER == mySignMethod) ?
      signed_distance_from_winding_number(x, closestQuery) :
      signed_distance_given_closest_facet(x,
          closestQuery,
          [&]()
          {
            return compute_pseudo_normal_at_closest_point<FACET>(queries, closestQuery, closestFacet);
          });
  return (0.0 != truncationLength && std::abs(dist) > truncationLength) ? farFieldValue : dist;
}

template <class FACET>
double MeshFacetedSurface::signed_distance_from_winding_number(
    const stk::math::Vector3d & x, const FacetDistanceQuery<FACET> & closestQuery) const
{
  STK_ThrowRequireMsg(myWindingNumber, "The winding number of a faceted surface is built by prepare_to_compute.");
  if (is_point_on_closest_facet(closestQuery)) return 0.0;
  const double dist = std::sqrt(closestQuery.distance_squared());
  return is_on_negative_side_by_winding_number(x) ? -dist : dist;
}

void MeshFacetedSurface::build_winding_number(const BoundingBox & pointBbox)
{
  const double startTime = stk::wall_time();
  myWindingNumber = DistributedWindingNumber::build(myMesh, pointBbox);
  myWindingNumberSides.clear();
  const size_t numClusters = myWindingNumber->num_remote_clusters();
  const size_t numFacets = myWindingNumber->num_remote_facets();
  size_t maxNumClusters = 0, maxNumFacets = 0;
  stk::all_reduce_max(myMesh.comm(), &numClusters, &maxNumClusters, 1);
  stk::all_reduce_max(myMesh.comm(), &numFacets, &maxNumFacets, 1);
  krinolog << "Built the winding number of a faceted surface in " << stk::wall_time() - startTime
           << " s: at most " << maxNumClusters << " remote clusters and " << maxNumFacets << " remote facets on a processor."
           << stk::diag::dendl;
}

bool MeshFacetedSurface::is_on_negative_side_by_winding_number(const stk::math::Vector3d & x) const
{
  STK_ThrowRequireMsg(myWindingNumber, "The winding number of a faceted surface is built by prepare_to_compute.");
  // A point is asked about many times (by each edge and element it is in), so its side is kept.
  const auto [iter, isNew] = myWindingNumberSides.try_emplace(x, false);
  if (isNew) iter->second = myWindingNumber->winding_number(x) > 0.5 * myWindingNumber->facet_orientation();
  return iter->second;
}

std::pair<int, double> MeshFacetedSurface::winding_number_crossing_of_segment_away_from_facets(
    const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1, const double tol) const
{
  const bool isNegative0 = is_on_negative_side_by_winding_number(pt0);
  const bool isNegative1 = is_on_negative_side_by_winding_number(pt1);
  if (isNegative0 == isNegative1) return {0, -1.};
  const double position = winding_number_crossing_position(pt0, pt1, tol);
  if (position < 0.) return {0, -1.};
  return {isNegative1 ? -1 : 1, position};
}

double MeshFacetedSurface::winding_number_crossing_position(
    const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1, const double tol) const
{
  STK_ThrowRequireMsg(myWindingNumber, "The winding number of a faceted surface is built by prepare_to_compute.");
  const double level = 0.5 * myWindingNumber->facet_orientation();
  const auto negative_inside = [&](const double position)
  { return level - myWindingNumber->winding_number((1. - position) * pt0 + position * pt1); };
  const double f0 = negative_inside(0.);
  const double f1 = negative_inside(1.);
  if (!sign_change(f0, f1)) return -1.;
  const auto [isFound, position] = find_root(negative_inside, 0., 1., f0, f1, 100, tol);
  return isFound ? position : -1.;
}

void MeshFacetedSurface::set_sign_method(const FacetedSurfaceSignMethod method)
{
  if (method == mySignMethod) return;
  mySignMethod = method;
  myWindingNumber.reset();
  myWindingNumberSides.clear();
  forget_prepared_query();
}

double MeshFacetedSurface::possibly_truncated_point_signed_distance(
    const stk::math::Vector3d & x, const double truncationLength, const double farFieldValue) const
{
  return cached_point_distance(x, truncationLength, farFieldValue, true);
}

double MeshFacetedSurface::cached_point_distance(
    const stk::math::Vector3d & x, const double truncationLength, const double farFieldValue, const bool isSigned) const
{
  const auto [iter, isNew] = myPointDistances.try_emplace(DistanceQuery{x, truncationLength, farFieldValue, isSigned}, 0.);
  if (isNew)
    iter->second = (myMesh.spatial_dimension() == 3) ?
        point_distance<Facet3d>(x, truncationLength, farFieldValue, isSigned) :
        point_distance<Facet2d>(x, truncationLength, farFieldValue, isSigned);
  return iter->second;
}

double MeshFacetedSurface::point_unsigned_distance(
    const stk::math::Vector3d & x, const double truncationLength, const double farFieldValue) const
{
  return cached_point_distance(x, truncationLength, farFieldValue, false);
}

template <class FACET>
stk::math::Vector3d MeshFacetedSurface::closest_point_or_normal(
    const stk::math::Vector3d & x, const bool computeNormal) const
{
  const std::vector<unsigned> nearestFacetIndices = find_nearest_facets(x, 0.);
  const std::vector<FACET> nearestFacets = build_facets<FACET>(nearestFacetIndices);
  if (nearestFacets.empty()) return stk::math::Vector3d::ZERO;
  if (!computeNormal) return compute_closest_point(x, pointers_to(nearestFacets));

  const std::vector<FacetDistanceQuery<FACET>> queries =
      build_distance_queries(x, pointers_to(nearestFacets));
  STK_ThrowRequireMsg(!queries.empty(),
      "All facets are degenerate in MeshFacetedSurface::closest_point_or_normal.");
  const FacetDistanceQuery<FACET> & closestQuery = find_closest_facet(queries);
  const unsigned closestFacet = nearestFacetIndices[&closestQuery.facet() - nearestFacets.data()];

  return closest_point_normal_given_closest_facet(x,
      closestQuery,
      [&]()
      {
        return compute_pseudo_normal_at_closest_point<FACET>(queries, closestQuery, closestFacet);
      });
}

stk::math::Vector3d MeshFacetedSurface::closest_point(const stk::math::Vector3d & x) const
{
  return (myMesh.spatial_dimension() == 3) ? closest_point_or_normal<Facet3d>(x, false) :
                                             closest_point_or_normal<Facet2d>(x, false);
}

template <class FACET>
stk::math::Vector3d
MeshFacetedSurface::velocity_at_closest_point_for_facets(const stk::math::Vector3d & x) const
{
  const std::vector<unsigned> nearestFacetIndices = find_nearest_facets(x, 0.);
  const std::vector<FACET> nearestFacets = build_facets<FACET>(nearestFacetIndices);
  if (nearestFacets.empty()) return stk::math::Vector3d::ZERO;
  const std::vector<FacetDistanceQuery<FACET>> queries =
      build_distance_queries(x, pointers_to(nearestFacets));
  STK_ThrowRequireMsg(!queries.empty(),
      "All facets are degenerate in MeshFacetedSurface::velocity_at_closest_point.");
  return find_closest_facet(queries).facet().velocity_at_closest_point(x);
}

template <class FACET>
int MeshFacetedSurface::patch_of_closest_facet_for_facets(const stk::math::Vector3d & x) const
{
  const std::vector<unsigned> nearestFacetIndices = find_nearest_facets(x, 0.);
  const std::vector<FACET> nearestFacets = build_facets<FACET>(nearestFacetIndices);
  const std::vector<FacetDistanceQuery<FACET>> queries = build_distance_queries(x, pointers_to(nearestFacets));
  if (queries.empty()) return -1;
  const FACET * closest = &find_closest_facet(queries).facet();
  return myMesh.facet_patch(nearestFacetIndices[closest - nearestFacets.data()]);
}

int MeshFacetedSurface::patch_of_closest_facet(const stk::math::Vector3d & x) const
{
  if (!myDomains || !myTree) return -1;
  return (myMesh.spatial_dimension() == 3) ? patch_of_closest_facet_for_facets<Facet3d>(x) :
                                             patch_of_closest_facet_for_facets<Facet2d>(x);
}

void MeshFacetedSurface::set_minimum_query_padding(const double padding)
{
  if (padding == myMinimumQueryPadding) return;
  myMinimumQueryPadding = padding;
  forget_prepared_query();
}

namespace {

using ClosestPointOnDomain = MeshFacetedSurface::ClosestPointOnDomain;

bool is_closer_point_on_domain(const ClosestPointOnDomain & a,
    const int dimensionA,
    const ClosestPointOnDomain & b,
    const int dimensionB)
{
  if (a.distance != b.distance) return a.distance < b.distance;
  if (dimensionA != dimensionB) return dimensionA < dimensionB;
  return a.domain < b.domain;
}

BoundingBox bounding_box_within_distance(const stk::math::Vector3d & x, const double distance)
{
  BoundingBox box;
  box.accommodate(x);
  box.pad(distance);
  box.pad_epsilon(); // the box is in single precision: never smaller than the distance
  return box;
}

}

template <class FACET>
std::optional<ClosestPointOnDomain> MeshFacetedSurface::closest_point_on_patches(const stk::math::Vector3d & x,
    const double maxDistance,
    const std::function<bool(int)> & isDomainIncluded) const
{
  std::vector<unsigned> candidates;
  myTree->get_intersecting_entities(bounding_box_within_distance(x, maxDistance), candidates);
  std::erase_if(candidates, [&](const unsigned facet) { return !isDomainIncluded(myMesh.facet_patch(facet)); });
  if (candidates.empty()) return std::nullopt;

  // The closest facet of each patch, ties broken by centroid (is_closer), and of those the closest patch.
  const std::vector<FACET> facets = build_facets<FACET>(candidates);
  std::optional<ClosestPointOnDomain> closest;
  stk::math::Vector3d closestCentroid;
  for (size_t i = 0; i < facets.size(); ++i)
  {
    const FacetDistanceQuery<FACET> query(facets[i], x);
    const int patch = myMesh.facet_patch(candidates[i]);
    const ClosestPointOnDomain candidate{patch, query.closest_point(), std::sqrt(query.distance_squared()), facets[i].facet_normal()};
    const stk::math::Vector3d centroid = facets[i].centroid();
    constexpr int patchDimension = 2; // the same for every candidate here
    const bool isCloser = !closest || is_closer_point_on_domain(candidate, patchDimension, *closest, patchDimension) ||
        (!is_closer_point_on_domain(*closest, patchDimension, candidate, patchDimension) &&
            is_less_than_in_x_then_y_then_z(centroid, closestCentroid));
    if (isCloser)
    {
      closest = candidate;
      closestCentroid = centroid;
    }
  }
  if (!(closest->distance < maxDistance)) return std::nullopt;
  return closest;
}

std::optional<ClosestPointOnDomain> MeshFacetedSurface::closest_point_on_curves_or_corners(const stk::math::Vector3d & x,
    const double maxDistance,
    const std::function<bool(int)> & isDomainIncluded) const
{
  const BoundingBox box = bounding_box_within_distance(x, maxDistance);
  std::optional<ClosestPointOnDomain> closest;
  int closestDimension = 0;
  stk::math::Vector3d closestCentroid;
  const auto consider = [&](const ClosestPointOnDomain & candidate, const int dimension, const stk::math::Vector3d & centroid)
  {
    if (!(candidate.distance < maxDistance) || !isDomainIncluded(candidate.domain)) return;
    const bool isCloser = !closest || is_closer_point_on_domain(candidate, dimension, *closest, closestDimension) ||
        (!is_closer_point_on_domain(*closest, closestDimension, candidate, dimension) &&
            is_less_than_in_x_then_y_then_z(centroid, closestCentroid));
    if (isCloser)
    {
      closest = candidate;
      closestDimension = dimension;
      closestCentroid = centroid;
    }
  };

  std::vector<unsigned> candidates;
  if (myFeatureEdgeTree)
  {
    myFeatureEdgeTree->get_intersecting_entities(box, candidates);
    for (const unsigned e : candidates)
    {
      const FacetMeshSharpFeatures::Edge & edge = myLocalSharpFeatures.edges[e];
      stk::math::Vector3d closestPoint;
      double position = 0.;
      CalcSegment3<double>::closest_point_and_parametric_coord(edge.coords[0], edge.coords[1], x, closestPoint, position);
      consider({edge.domain, closestPoint, (x - closestPoint).length(), edge.coords[1] - edge.coords[0]},
          1,
          0.5 * (edge.coords[0] + edge.coords[1]));
    }
  }
  if (myCornerTree)
  {
    candidates.clear();
    myCornerTree->get_intersecting_entities(box, candidates);
    for (const unsigned c : candidates)
    {
      const FacetMeshSharpFeatures::Corner & corner = myLocalSharpFeatures.corners[c];
      consider({corner.domain, corner.coords, (x - corner.coords).length(), stk::math::Vector3d::ZERO}, 0, corner.coords);
    }
  }
  return closest;
}

std::optional<ClosestPointOnDomain> MeshFacetedSurface::closest_point_on_domains(const stk::math::Vector3d & x,
    const double maxDistance,
    const std::function<bool(int)> & isDomainIncluded) const
{
  if (!myDomains || !myTree) return std::nullopt;
  const std::optional<ClosestPointOnDomain> onFeature = closest_point_on_curves_or_corners(x, maxDistance, isDomainIncluded);
  const std::optional<ClosestPointOnDomain> onPatch = (myMesh.spatial_dimension() == 3) ?
      closest_point_on_patches<Facet3d>(x, maxDistance, isDomainIncluded) :
      closest_point_on_patches<Facet2d>(x, maxDistance, isDomainIncluded);
  if (!onPatch) return onFeature;
  if (!onFeature) return onPatch;
  // A feature has lower dimension than a patch, so it wins a tie.
  return (onPatch->distance < onFeature->distance) ? onPatch : onFeature;
}

stk::math::Vector3d
MeshFacetedSurface::velocity_at_closest_point(const stk::math::Vector3d & x) const
{
  STK_ThrowRequireMsg(myMesh.has_vertex_velocities(),
      "MeshFacetedSurface::velocity_at_closest_point requires vertex velocities.");
  return (myMesh.spatial_dimension() == 3) ?
      velocity_at_closest_point_for_facets<FacetWithVelocity3d>(x) :
      velocity_at_closest_point_for_facets<FacetWithVelocity2d>(x);
}

stk::math::Vector3d MeshFacetedSurface::closest_point_normal(const stk::math::Vector3d & x) const
{
  return (myMesh.spatial_dimension() == 3) ? closest_point_or_normal<Facet3d>(x, true) :
                                             closest_point_or_normal<Facet2d>(x, true);
}

template <class FACET>
std::pair<int, double> MeshFacetedSurface::compute_intersection_with_segment_for_facets(
    const stk::math::Vector3d & pt0, const stk::math::Vector3d & pt1) const
{
  // An end farther from the facets than the segment is long cannot be on a crossing segment, so its
  // distance is not computed beyond that.  But an end the facets put on them (distance 0, within roundoff of
  // a facet) makes the segment cross wherever the other end is on the other side, and that end can be just
  // beyond the segment's length (the other end on the far side of the facet by up to that roundoff), so
  // then the other end's distance is computed in full.
  const double narrowBand = (pt0 - pt1).length();
  const auto is_far = [narrowBand](const double dist) { return dist == narrowBand; };

  constexpr double tightEnoughTolToCalcDistanceAtSignedDistCrossing = 0.001;
  // An end farther from every facet than the segment is long means no facet crosses it, but with the winding
  // number its side can still change, as across a hole in an open surface.
  const bool isWindingNumber = FacetedSurfaceSignMethod::WINDING_NUMBER == mySignMethod;
  const auto crossing_away_from_facets = [&]()
  {
    return isWindingNumber ?
        winding_number_crossing_of_segment_away_from_facets(pt0, pt1, tightEnoughTolToCalcDistanceAtSignedDistCrossing) :
        std::pair<int, double>{0, -1.};
  };

  double dist0 = possibly_truncated_point_signed_distance(pt0, narrowBand, narrowBand);
  double dist1 = possibly_truncated_point_signed_distance(pt1, narrowBand, narrowBand);
  if (is_far(dist0) && is_far(dist1)) return crossing_away_from_facets();
  if (is_far(dist0))
  {
    if (dist1 != 0.) return crossing_away_from_facets();
    dist0 = point_signed_distance(pt0);
  }
  else if (is_far(dist1))
  {
    if (dist0 != 0.) return crossing_away_from_facets();
    dist1 = point_signed_distance(pt1);
  }

  if (sign_change(dist0, dist1))
  {
    constexpr double looseEnoughTolToHandleSmallGaps = 0.05;

    BoundingBox segmentBbox;
    segmentBbox.accommodate(pt0);
    segmentBbox.accommodate(pt1);
    segmentBbox.pad_epsilon();
    std::vector<unsigned> candidateFacets;
    myTree->get_intersecting_entities(segmentBbox, candidateFacets);
    const std::vector<FACET> candidates = build_facets<FACET>(candidateFacets);

    const double intersectionLoc =
        compute_intersection_between_surface_facets_and_edge(pointers_to(candidates), pt0, pt1);
    if (intersectionLoc >= 0.) return {sign(dist1), intersectionLoc};
    if (FacetedSurfaceSignMethod::WINDING_NUMBER == mySignMethod)
    {
      // An end on the facets (distance 0) is where the segment crosses, as the signed distance has it, though the
      // winding number there does not show it: its facet adds no solid angle, so it is about 0 or 1, not 0.5.
      if (dist0 == 0.) return {sign(dist1), 0.};
      if (dist1 == 0.) return {sign(dist1), 1.};
      const double windingNumberLoc = winding_number_crossing_position(pt0, pt1, tightEnoughTolToCalcDistanceAtSignedDistCrossing);
      if (windingNumberLoc >= 0.) return {sign(dist1), windingNumberLoc};
      return {0, -1.};
    }
    auto [crossingSign, linearCrossingLoc] =
        compute_surface_intersection_with_crossed_segment_from_signed_distance(
            *this, pt0, pt1, dist0, dist1, tightEnoughTolToCalcDistanceAtSignedDistCrossing);
    const stk::math::Vector3d linearCrossingCoords =
        (1. - linearCrossingLoc) * pt0 + linearCrossingLoc * pt1;
    const double crossingDist = point_signed_distance(linearCrossingCoords);
    if (std::abs(crossingDist) < looseEnoughTolToHandleSmallGaps * (pt1 - pt0).length())
      return {sign(dist1), linearCrossingLoc};
  }
  return {0, -1.};
}

std::pair<int, double>
MeshFacetedSurface::compute_intersection_with_segment(const stk::math::Vector3d & pt0,
    const stk::math::Vector3d & pt1,
    const double /*edgeCrossingTol*/) const
{
  return (myMesh.spatial_dimension() == 3) ?
      compute_intersection_with_segment_for_facets<Facet3d>(pt0, pt1) :
      compute_intersection_with_segment_for_facets<Facet2d>(pt0, pt1);
}

template <class FACET>
void MeshFacetedSurface::fill_segment_crossings_for_facets(const stk::math::Vector3d & pt0,
    const stk::math::Vector3d & pt1,
    const double edgeCrossingTol,
    std::vector<double> & crossingPositions) const
{
  crossingPositions.clear();
  if (!myTree) return;

  BoundingBox segmentBbox;
  segmentBbox.accommodate(pt0);
  segmentBbox.accommodate(pt1);
  segmentBbox.pad_epsilon();
  std::vector<unsigned> candidateFacets;
  myTree->get_intersecting_entities(segmentBbox, candidateFacets);

  std::vector<std::pair<double, int>> positionsAndSigns;
  for (const FACET & facet : build_facets<FACET>(candidateFacets))
  {
    const auto [crossingSign, position] = compute_facet_edge_intersection(facet, pt0, pt1);
    if (crossingSign != 0 && position > edgeCrossingTol && position < 1. - edgeCrossingTol)
      positionsAndSigns.emplace_back(position, crossingSign);
  }
  std::sort(positionsAndSigns.begin(), positionsAndSigns.end());

  // Along the segment the crossings of a closed surface alternate between entering and leaving.
  // The facets are enlarged, so those sharing an edge where the segment crosses both report the
  // crossing: keep the first of each run in the same direction.
  int previousSign = 0;
  for (const auto & [position, crossingSign] : positionsAndSigns)
  {
    if (crossingSign != previousSign) crossingPositions.push_back(position);
    previousSign = crossingSign;
  }
}

void MeshFacetedSurface::fill_segment_crossings(const stk::math::Vector3d & pt0,
    const stk::math::Vector3d & pt1,
    const double edgeCrossingTol,
    std::vector<double> & crossingPositions) const
{
  if (myMesh.spatial_dimension() == 3)
    fill_segment_crossings_for_facets<Facet3d>(pt0, pt1, edgeCrossingTol, crossingPositions);
  else
    fill_segment_crossings_for_facets<Facet2d>(pt0, pt1, edgeCrossingTol, crossingPositions);
}

size_t MeshFacetedSurface::storage_size() const
{
  return sizeof(MeshFacetedSurface) + myMesh.storage_size() + (myTree ? myTree->storage_size() : 0);
}

void default_watertight_bounding_box_from_domain(
    const std::vector<std::shared_ptr<Surface>> & surfaces, const BoundingBox & bbox)
{
  for (const std::shared_ptr<Surface> & surf : surfaces)
  {
    MeshFacetedSurface * facetedSurface = dynamic_cast<MeshFacetedSurface *>(surf.get());
    if (facetedSurface && facetedSurface->get_check_watertight() &&
        !facetedSurface->get_watertight_bounding_box().has_value())
      facetedSurface->set_watertight_bounding_box(bbox);
  }
}

} // namespace krino
