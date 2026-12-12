// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_FacetMeshChecks.hpp>

#include <Akri_FNV1aHash.hpp>
#include <Akri_Facet.hpp>
#include <Akri_FacetMesh.hpp>
#include <Akri_FacetedSurfaceCalcs.hpp>
#include <Akri_RendezvousByKey.hpp>
#include <Akri_SharpFeatureCalcs.hpp>
#include <Akri_SharpFeaturesOfLabeledElements.hpp>

#include <stk_util/environment/RuntimeWarning.hpp>
#include <stk_util/parallel/ParallelReduce.hpp>
#include <stk_util/util/ReportHandler.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <map>
#include <numbers>
#include <tuple>
#include <vector>

namespace krino
{

namespace
{

// The facet's vertex ids, sorted (with 0 after the 2 ids of a segment), and whether that is an even
// permutation of their order in the facet.
std::pair<std::array<FacetVertexId, 3>, bool>
sorted_vertex_ids(const FacetMesh & mesh, const unsigned facet)
{
  std::array<FacetVertexId, 3> ids{{0, 0, 0}};
  const unsigned dim = mesh.spatial_dimension();
  for (unsigned n = 0; n < dim; ++n)
    ids[n] = mesh.vertex_id(mesh.facet_vertices(facet)[n]);
  // Count the swaps of a bubble sort for the permutation parity.
  bool isEven = true;
  for (unsigned i = 0; i < dim; ++i)
    for (unsigned j = 0; j + 1 < dim - i; ++j)
      if (ids[j + 1] < ids[j])
      {
        std::swap(ids[j], ids[j + 1]);
        isEven = !isEven;
      }
  return {ids, isEven};
}

template <class DATA> struct RendezvousFacet
{
  int proc;
  unsigned facet;
  DATA data;
};

// Each owned facet goes, with its key and data, to a rendezvous processor for its key, which gives
// each group of facets with the same key, ordered by (processor, facet) so the result does not
// depend on the order of arrival, to find_removed, and returns the ones it says to remove to their
// processors.  Returns the global number removed.
template <class KEY, class DATA, class KEY_AND_DATA, class FIND_REMOVED>
size_t remove_owned_facets_found_at_rendezvous(
    FacetMesh & mesh, const KEY_AND_DATA & key_and_data, const FIND_REMOVED & find_removed)
{
  const int numProcs = stk::parallel_machine_size(mesh.comm());
  // Each processor sends its facets in order, so a record's position is its facet.
  std::vector<std::pair<KEY, DATA>> keysAndData;
  for (unsigned facet = 0; facet < mesh.num_owned_facets(); ++facet)
  {
    const auto [key, data] = key_and_data(facet);
    keysAndData.push_back({key, data});
  }
  const auto groups =
      gather_at_rendezvous(mesh.comm(), keysAndData, [&](const KEY & key) { return int(fnv1a_hash(key) % numProcs); });

  const auto removedFlags = send_to_local_indices<bool>(mesh.comm(),
      mesh.num_owned_facets(),
      [&](const auto & send)
      {
        for (auto & [key, contributions] : groups)
        {
          if (contributions.size() < 2) continue;
          std::vector<RendezvousFacet<DATA>> members;
          for (auto & contribution : contributions)
            members.push_back({contribution.proc, unsigned(contribution.position), contribution.record});
          const std::vector<bool> isRemoved = find_removed(members);
          for (size_t m = 0; m < members.size(); ++m)
            if (isRemoved[m]) send(members[m].proc, members[m].facet, true);
        }
      });

  std::vector<bool> isRemoved(mesh.num_owned_facets(), false);
  size_t numRemoved = 0;
  for (size_t facet = 0; facet < mesh.num_owned_facets(); ++facet)
    if (!removedFlags[facet].empty())
    {
      isRemoved[facet] = true;
      ++numRemoved;
    }

  size_t globalNumRemoved = 0;
  stk::all_reduce_sum(mesh.comm(), &numRemoved, &globalNumRemoved, 1);
  if (globalNumRemoved > 0) mesh.remove_owned_facets(isRemoved);
  return globalNumRemoved;
}

// The facet with these vertex coordinates (3 per vertex, in order).
template <class FACET> FACET make_facet(const std::array<double, 9> & coords)
{
  auto vertex = [&](const unsigned v)
  { return stk::math::Vector3d(coords[3 * v], coords[3 * v + 1], coords[3 * v + 2]); };
  if constexpr (FACET::DIM == 3)
    return FACET(vertex(0), vertex(1), vertex(2));
  else
    return FACET(vertex(0), vertex(1));
}

template <class FACET> size_t remove_coincident_facets_by_location_for_dim(FacetMesh & mesh)
{
  // Each facet is sent with its vertices' coordinates, from which the rendezvous processor decides
  // as find_coincident_facets_to_remove does for all the facets together.
  auto key_and_coordinates = [&](const unsigned facet)
  {
    const FACET ownedFacet = mesh.make_facet<FACET>(facet);
    std::array<double, 9> coords{};
    for (int v = 0; v < FACET::DIM; ++v)
      for (int d = 0; d < 3; ++d)
        coords[3 * v + d] = ownedFacet.facet_vertex(v)[d];
    return std::pair{coincident_facet_key(ownedFacet), coords};
  };
  auto find_removed = [](const std::vector<RendezvousFacet<std::array<double, 9>>> & members)
  {
    std::vector<FACET> facets;
    facets.reserve(members.size());
    for (auto & member : members)
      facets.push_back(make_facet<FACET>(member.data));
    std::vector<const FACET *> group;
    for (auto & facet : facets)
      group.push_back(&facet);
    return find_coincident_group_facets_to_remove(group);
  };
  return remove_owned_facets_found_at_rendezvous<std::array<long long, 9>, std::array<double, 9>>(
      mesh, key_and_coordinates, find_removed);
}

template <class FACET>
std::vector<std::array<stk::math::Vector3d, 2>> find_non_watertight_edges_by_location_for_dim(
    const FacetMesh & mesh, const std::optional<BoundingBox> & restrictBbox)
{
  // The owned facets are made as they are used, rather than all stored.
  const std::function<FACET(size_t)> owned_facet = [&](const size_t facet)
  { return mesh.make_facet<FACET>(facet); };
  const double cellSize = compute_global_edge_quantization_cell_size<FACET>(
      mesh.comm(), mesh.num_owned_facets(), owned_facet);
  return find_non_watertight_edges<FACET>(
      mesh.num_owned_facets(), owned_facet, mesh.comm(), cellSize, restrictBbox);
}

// The facet's vertex coordinates, exactly, sorted by vertex (lexicographically), with whether that is an
// even permutation of their order in the facet, and with -0 made +0 so equal coordinates have the same bits.
std::pair<std::array<double, 9>, bool> sorted_exact_vertex_coordinates(const FacetMesh & mesh, const unsigned facet)
{
  const unsigned dim = mesh.spatial_dimension();
  std::array<std::array<double, 3>, 3> vertices{};
  for (unsigned n = 0; n < dim; ++n)
  {
    const stk::math::Vector3d & x = mesh.vertex_coordinates(mesh.facet_vertices(facet)[n]);
    for (unsigned d = 0; d < 3; ++d)
      vertices[n][d] = x[d] + 0.;
  }
  bool isEven = true;
  for (unsigned i = 0; i < dim; ++i)
    for (unsigned j = 0; j + 1 < dim - i; ++j)
      if (vertices[j + 1] < vertices[j])
      {
        std::swap(vertices[j], vertices[j + 1]);
        isEven = !isEven;
      }
  std::array<double, 9> key{};
  for (unsigned n = 0; n < 3; ++n)
    for (unsigned d = 0; d < 3; ++d)
      key[3 * n + d] = vertices[n][d];
  return {key, isEven};
}

size_t hash_exact_coordinates(const std::array<double, 9> & key)
{
  std::array<std::uint64_t, 9> bits;
  std::memcpy(bits.data(), key.data(), sizeof(bits));
  return fnv1a_hash(bits);
}

struct MeshFacetAtRendezvous
{
  int proc;
  int mesh;
  unsigned facet;
  bool isEven;
};

// What the facets at one location say about how their domains meet, counted over the locations.
struct MeetingCounts
{
  size_t numWithMoreThanTwoFacets{0};
  size_t numWithTwoFacetsOfOneMesh{0};
  size_t numPairsWithSameOrientation{0};
};

// The labels of the facets with the same exact location, from all the meshes: the other mesh's index for
// a pair of facets of two meshes, otherwise -1, with what is wrong counted.
std::vector<int> labels_of_facets_at_one_location(const std::vector<MeshFacetAtRendezvous> & members, MeetingCounts & counts)
{
  if (members.size() > 2)
  {
    ++counts.numWithMoreThanTwoFacets;
    return std::vector<int>(members.size(), -1);
  }
  if (members.size() < 2) return {-1};
  if (members[0].mesh == members[1].mesh)
  {
    ++counts.numWithTwoFacetsOfOneMesh;
    return {-1, -1};
  }
  if (members[0].isEven == members[1].isEven) ++counts.numPairsWithSameOrientation;
  // Each facet of the pair is labeled with the other's mesh: the domain it meets.
  return {members[1].mesh, members[0].mesh};
}

} // namespace

std::vector<std::vector<int>> label_facets_by_meeting_mesh(const std::vector<const FacetMesh *> & meshes)
{
  std::vector<std::vector<int>> labels;
  if (meshes.empty()) return labels;
  for (auto * mesh : meshes)
    labels.emplace_back(mesh->num_owned_facets(), -1);
  const stk::ParallelMachine comm = meshes.front()->comm();
  const int numProcs = stk::parallel_machine_size(comm);

  // Each facet of each mesh goes to a rendezvous processor for its exact location; a record's position is its facet
  // counted over the meshes, mesh by mesh.
  struct MeshFacet
  {
    int mesh;
    unsigned facet;
    bool isEven;
  };
  std::vector<std::pair<std::array<double, 9>, MeshFacet>> locationsAndFacets;
  std::vector<size_t> firstPositionOfMesh;
  for (int m = 0; m < int(meshes.size()); ++m)
  {
    firstPositionOfMesh.push_back(locationsAndFacets.size());
    for (unsigned facet = 0; facet < meshes[m]->num_owned_facets(); ++facet)
    {
      const auto [key, isEven] = sorted_exact_vertex_coordinates(*meshes[m], facet);
      locationsAndFacets.push_back({key, MeshFacet{m, facet, isEven}});
    }
  }
  const auto groups = gather_at_rendezvous(comm,
      locationsAndFacets,
      [&](const std::array<double, 9> & key) { return int(hash_exact_coordinates(key) % numProcs); });

  MeetingCounts counts;
  const auto labelsOfPositions = send_to_local_indices<int>(comm,
      locationsAndFacets.size(),
      [&](const auto & send)
      {
        for (auto & [key, contributions] : groups)
        {
          if (contributions.size() < 2) continue;
          std::vector<MeshFacetAtRendezvous> members;
          for (auto & contribution : contributions)
            members.push_back(
                {contribution.proc, contribution.record.mesh, contribution.record.facet, contribution.record.isEven});
          const std::vector<int> groupLabels = labels_of_facets_at_one_location(members, counts);
          for (size_t i = 0; i < contributions.size(); ++i)
            send(contributions[i].proc, contributions[i].position, groupLabels[i]);
        }
      });
  for (int m = 0; m < int(meshes.size()); ++m)
    for (unsigned facet = 0; facet < meshes[m]->num_owned_facets(); ++facet)
    {
      const auto & received = labelsOfPositions[firstPositionOfMesh[m] + facet];
      if (!received.empty()) labels[m][facet] = received.back();
    }

  const std::array<size_t, 3> local{{counts.numWithMoreThanTwoFacets, counts.numWithTwoFacetsOfOneMesh, counts.numPairsWithSameOrientation}};
  std::array<size_t, 3> global{};
  stk::all_reduce_sum(comm, local.data(), global.data(), 3);
  STK_ThrowRequireMsg(global[0] == 0,
      "At " << global[0] << " locations, three or more facets of bounding surfaces coincide: a facet of a faceted "
      "domain can meet only one other domain.");
  STK_ThrowRequireMsg(global[1] == 0,
      "At " << global[1] << " locations, two facets of one bounding surface coincide (consider remove_coincident_facets).");
  if (global[2] > 0)
    stk::RuntimeWarningAdHoc() << global[2]
        << " pairs of facets of different bounding surfaces at the same location have the same orientation: "
           "their domains overlap there rather than meet.";
  return labels;
}

size_t remove_coincident_facets_by_vertex_ids(FacetMesh & mesh)
{
  STK_ThrowRequireMsg(mesh.has_shared_vertices(),
      "remove_coincident_facets_by_vertex_ids needs shared vertices; use "
      "remove_coincident_facets_by_location.");
  // Each owned facet goes to a rendezvous processor for its sorted vertex ids, with whether they
  // are an even permutation of its vertices (its orientation).
  auto ids_and_orientation = [&](const unsigned facet) { return sorted_vertex_ids(mesh, facet); };
  auto find_removed = [](const std::vector<RendezvousFacet<bool>> & members)
  {
    // Keep one facet of the more common orientation, the first by (processor, facet), or none if
    // the orientations balance.
    const size_t numEven = std::count_if(
        members.begin(), members.end(), [](const RendezvousFacet<bool> & m) { return m.data; });
    const size_t numOdd = members.size() - numEven;
    std::vector<bool> isRemoved(members.size(), true);
    if (numEven != numOdd)
    {
      const auto kept = std::find_if(members.begin(),
          members.end(),
          [&](const RendezvousFacet<bool> & m) { return m.data == (numEven > numOdd); });
      isRemoved[kept - members.begin()] = false;
    }
    return isRemoved;
  };
  return remove_owned_facets_found_at_rendezvous<std::array<FacetVertexId, 3>, bool>(
      mesh, ids_and_orientation, find_removed);
}

std::vector<std::array<stk::math::Vector3d, 2>> find_non_watertight_edges_by_vertex_ids(
    const FacetMesh & mesh, const std::optional<BoundingBox> & restrictBbox)
{
  STK_ThrowRequireMsg(mesh.has_shared_vertices(),
      "find_non_watertight_edges_by_vertex_ids needs shared vertices; use "
      "find_non_watertight_edges_by_location.");
  // Each edge (sorted vertex ids, a vertex in 2D) of an owned facet goes to a rendezvous processor,
  // which counts its facets over all processors.
  const int numProcs = stk::parallel_machine_size(mesh.comm());
  const unsigned dim = mesh.spatial_dimension();
  auto for_each_owned_edge = [&](const auto & fn)
  {
    for (unsigned facet = 0; facet < mesh.num_owned_facets(); ++facet)
    {
      const auto & vertices = mesh.facet_vertices(facet);
      for (unsigned e = 0; e < dim; ++e)
      {
        // A 3D edge's two vertices, or a 2D segment's vertex (as both ends).
        std::array<unsigned, 2> edge{{vertices[e], vertices[(e + 1) % dim]}};
        if (dim == 2) edge[1] = edge[0];
        if (mesh.vertex_id(edge[1]) < mesh.vertex_id(edge[0])) std::swap(edge[0], edge[1]);
        fn(edge);
      }
    }
  };

  using EdgeCoords = std::array<stk::math::Vector3d, 2>;
  std::vector<std::pair<std::array<FacetVertexId, 2>, EdgeCoords>> edgesAndCoords;
  for_each_owned_edge(
      [&](const std::array<unsigned, 2> & edge)
      {
        edgesAndCoords.push_back({{{mesh.vertex_id(edge[0]), mesh.vertex_id(edge[1])}},
            {{mesh.vertex_coordinates(edge[0]), mesh.vertex_coordinates(edge[1])}}});
      });
  // The rendezvous processor of an edge is that of its ids with a 0 appended, as it always was.
  const auto atEdges = gather_at_rendezvous(mesh.comm(),
      edgesAndCoords,
      [&](const std::array<FacetVertexId, 2> & key)
      { return int(fnv1a_hash(std::array<FacetVertexId, 3>{{key[0], key[1], 0}}) % numProcs); });

  struct EdgeCount
  {
    int count{0};
    EdgeCoords coords;
  };
  std::map<std::pair<FacetVertexId, FacetVertexId>, EdgeCount> edgeCounts;
  for (auto & [key, contributions] : atEdges)
  {
    EdgeCount & edgeCount = edgeCounts[{key[0], key[1]}];
    edgeCount.count = contributions.size();
    edgeCount.coords = contributions.back().record;
  }

  std::vector<std::array<stk::math::Vector3d, 2>> badEdges;
  for (auto & [key, edgeCount] : edgeCounts)
    if (edgeCount.count != 2 &&
        is_reportable_non_watertight_edge(edgeCount.coords, restrictBbox, 0.))
      badEdges.push_back(edgeCount.coords);
  return badEdges;
}

size_t remove_coincident_facets_by_location(FacetMesh & mesh)
{
  return (mesh.spatial_dimension() == 3) ?
      remove_coincident_facets_by_location_for_dim<Facet3d>(mesh) :
      remove_coincident_facets_by_location_for_dim<Facet2d>(mesh);
}

std::vector<std::array<stk::math::Vector3d, 2>> find_non_watertight_edges_by_location(
    const FacetMesh & mesh, const std::optional<BoundingBox> & restrictBbox)
{
  return (mesh.spatial_dimension() == 3) ?
      find_non_watertight_edges_by_location_for_dim<Facet3d>(mesh, restrictBbox) :
      find_non_watertight_edges_by_location_for_dim<Facet2d>(mesh, restrictBbox);
}

namespace
{

// The label of a facet as an element: {j} where it meets surface j, {} where it meets elsewhere or without labels.
SurfaceElementLabel element_label_of_facet(const SharpFeatureCriteria & criteria, const unsigned facet)
{
  const int label = criteria.meetingLabels.empty() ? -1 : criteria.meetingLabels[facet];
  return (label < 0) ? SurfaceElementLabel{} : SurfaceElementLabel{label};
}

std::vector<LabeledSurfaceElement> labeled_elements_of_owned_facets(const FacetMesh & mesh, const SharpFeatureCriteria & criteria)
{
  const unsigned numVertices = mesh.spatial_dimension();
  std::vector<LabeledSurfaceElement> elements;
  elements.reserve(mesh.num_owned_facets());
  for (unsigned facet = 0; facet < mesh.num_owned_facets(); ++facet)
  {
    const auto facetVertices = mesh.facet_vertices(facet);
    LabeledSurfaceElement element;
    for (unsigned n = 0; n < numVertices; ++n)
    {
      element.vertexIds.push_back(mesh.vertex_id(facetVertices[n]));
      element.vertexCoords.push_back(mesh.vertex_coordinates(facetVertices[n]));
    }
    element.label = element_label_of_facet(criteria, facet);
    elements.push_back(std::move(element));
  }
  return elements;
}

// The rules of SharpFeatureCriteria: corners where the label pairs change, and where a feature curve turns
// sharper than the feature angle, if any.
SharpFeatureRules rules_of_criteria(const SharpFeatureCriteria & criteria)
{
  SharpFeatureRules rules;
  rules.cosFeatureAngle = criteria.cosFeatureAngle;
  rules.areOpenEdgesFeatures = criteria.areOpenBoundaryEdgesFeatures;
  rules.areLabelPairChangesCorners = true;
  rules.cosCurveTurnCorner = criteria.cosFeatureAngle;
  return rules;
}

} // namespace

FacetMeshSharpFeatures find_sharp_features_by_vertex_ids(const FacetMesh & mesh, const SharpFeatureCriteria & criteria)
{
  STK_ThrowRequireMsg(mesh.has_shared_vertices(),
      "find_sharp_features_by_vertex_ids needs shared vertices (a connected surface).");
  STK_ThrowRequireMsg(criteria.meetingLabels.empty() || criteria.meetingLabels.size() == mesh.num_owned_facets(),
      "find_sharp_features_by_vertex_ids needs a meeting label for each owned facet, or none.");
  const SharpFeaturesOfLabeledElements found = find_sharp_features_of_labeled_elements(mesh.comm(),
      mesh.spatial_dimension(), labeled_elements_of_owned_facets(mesh, criteria), GivenSharpFeatures{}, rules_of_criteria(criteria));
  FacetMeshSharpFeatures features;
  for (auto & edge : found.edges)
    features.edges.push_back({edge.vertexIds, edge.coords, -1});
  for (auto & corner : found.corners)
    features.corners.push_back({corner.vertexId, corner.coords, -1});
  return features;
}

FacetMeshSharpFeatures find_sharp_features_by_vertex_ids(
    const FacetMesh & mesh, const double cosFeatureAngle, const bool areOpenBoundaryEdgesFeatures)
{
  return find_sharp_features_by_vertex_ids(mesh, SharpFeatureCriteria{cosFeatureAngle, areOpenBoundaryEdgesFeatures, {}});
}

} // namespace krino
