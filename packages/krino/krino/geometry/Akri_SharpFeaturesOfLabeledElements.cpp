// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_SharpFeaturesOfLabeledElements.hpp>

#include <Akri_FNV1aHash.hpp>

#include <algorithm>
#include <map>
#include <set>
#include <variant>

#include <Akri_RendezvousByKey.hpp>
#include <Akri_SharpFeatureCalcs.hpp>
#include <stk_util/util/ReportHandler.hpp>

namespace krino {

// Packing of the sharp features for the rendezvous helpers, in namespace krino so that they are found for these types.
void pack_value(stk::CommBuffer & buffer, const SharpFeaturesOfLabeledElements::Edge & edge)
{
  pack_value(buffer, edge.vertexIds);
  pack_value(buffer, edge.coords);
  pack_value(buffer, edge.labels);
}

void unpack_value(stk::CommBuffer & buffer, SharpFeaturesOfLabeledElements::Edge & edge)
{
  unpack_value(buffer, edge.vertexIds);
  unpack_value(buffer, edge.coords);
  unpack_value(buffer, edge.labels);
}

void pack_value(stk::CommBuffer & buffer, const SharpFeaturesOfLabeledElements::Corner & corner)
{
  pack_value(buffer, corner.vertexId);
  pack_value(buffer, corner.coords);
}

void unpack_value(stk::CommBuffer & buffer, SharpFeaturesOfLabeledElements::Corner & corner)
{
  unpack_value(buffer, corner.vertexId);
  unpack_value(buffer, corner.coords);
}

namespace {

using EdgeKey = std::array<SurfaceVertexId, 2>;
using FeatureEdge = SharpFeaturesOfLabeledElements::Edge;
using FeatureCorner = SharpFeaturesOfLabeledElements::Corner;

// The rendezvous processor of an edge or a vertex, by its vertex ids.
template <size_t N> int rendezvous_processor(const std::array<SurfaceVertexId, N> & ids, const int numProcs)
{
  return fnv1a_hash(ids) % numProcs;
}

int vertex_rendezvous_processor(const SurfaceVertexId id, const int numProcs)
{
  return rendezvous_processor(std::array<SurfaceVertexId, 1>{{id}}, numProcs);
}

std::vector<SurfaceElementLabel> sorted_unique(std::vector<SurfaceElementLabel> labels)
{
  std::sort(labels.begin(), labels.end());
  labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
  return labels;
}

// The point of the element off its edge from vertex i0 to i1: the average of its other vertices.
stk::math::Vector3d point_of_element_off_edge(const LabeledSurfaceElement & element, const size_t i0, const size_t i1)
{
  stk::math::Vector3d sum = stk::math::Vector3d::ZERO;
  size_t numOff = 0;
  for (size_t i = 0; i < element.vertexIds.size(); ++i)
  {
    if (i == i0 || i == i1) continue;
    sum += element.vertexCoords[i];
    ++numOff;
  }
  return sum / numOff;
}

bool is_sharper_than(const double cosAngle, const std::optional<double> & cosFeatureAngle)
{
  return cosFeatureAngle && is_angle_sharper_than_feature_angle(cosAngle, *cosFeatureAngle);
}

// The edges of the elements (3D) at their rendezvous processors: each edge's ends, its elements' points off it and
// labels, and whether it is given.
struct EdgeOfElements
{
  std::array<stk::math::Vector3d, 2> coords;
  std::vector<stk::math::Vector3d> pointsOffEdge;
  std::vector<SurfaceElementLabel> labels;
  bool isGiven{false};
};

// An element's edge at its rendezvous processor: its ends, the element's point off it, and its label.
struct ElementAtEdge
{
  std::array<stk::math::Vector3d, 2> coords;
  stk::math::Vector3d pointOffEdge;
  SurfaceElementLabel label;
};

void pack_value(stk::CommBuffer & buffer, const ElementAtEdge & value)
{
  krino::pack_value(buffer, value.coords);
  krino::pack_value(buffer, value.pointOffEdge);
  krino::pack_value(buffer, value.label);
}

void unpack_value(stk::CommBuffer & buffer, ElementAtEdge & value)
{
  krino::unpack_value(buffer, value.coords);
  krino::unpack_value(buffer, value.pointOffEdge);
  krino::unpack_value(buffer, value.label);
}

// An edge given as a feature, at its rendezvous processor.
struct GivenEdge
{
};

// Collective.  The feature edges (3D), each at its rendezvous processor.
std::vector<FeatureEdge> find_feature_edges(const stk::ParallelMachine comm,
    const std::vector<LabeledSurfaceElement> & elements,
    const GivenSharpFeatures & givenFeatures,
    const SharpFeatureRules & rules)
{
  using AtEdge = std::variant<ElementAtEdge, GivenEdge>;
  const int numProcs = stk::parallel_machine_size(comm);
  std::vector<std::pair<EdgeKey, AtEdge>> keysAndRecords;
  for (auto & element : elements)
  {
    const size_t numVertices = element.vertexIds.size();
    for (size_t i = 0; i < numVertices; ++i)
    {
      size_t i0 = i;
      size_t i1 = (i + 1) % numVertices;
      if (element.vertexIds[i1] < element.vertexIds[i0]) std::swap(i0, i1);
      const EdgeKey key{{element.vertexIds[i0], element.vertexIds[i1]}};
      ElementAtEdge elementEdge;
      elementEdge.coords = {{element.vertexCoords[i0], element.vertexCoords[i1]}};
      elementEdge.pointOffEdge = point_of_element_off_edge(element, i0, i1);
      elementEdge.label = element.label;
      keysAndRecords.push_back({key, elementEdge});
    }
  }
  for (auto edge : givenFeatures.edges)
  {
    if (edge[1] < edge[0]) std::swap(edge[0], edge[1]);
    keysAndRecords.push_back({edge, GivenEdge{}});
  }
  const auto atEdges = gather_at_rendezvous(
      comm, keysAndRecords, [&](const EdgeKey & key) { return rendezvous_processor(key, numProcs); });

  std::map<EdgeKey, EdgeOfElements> edges;
  for (auto & [key, contributions] : atEdges)
  {
    EdgeOfElements & edge = edges[key];
    for (auto & contribution : contributions)
    {
      if (std::holds_alternative<GivenEdge>(contribution.record))
      {
        edge.isGiven = true;
        continue;
      }
      const ElementAtEdge & elementAtEdge = std::get<ElementAtEdge>(contribution.record);
      edge.coords = elementAtEdge.coords;
      edge.pointsOffEdge.push_back(elementAtEdge.pointOffEdge);
      edge.labels.push_back(elementAtEdge.label);
    }
  }

  std::vector<FeatureEdge> featureEdges;
  for (auto & [key, edge] : edges)
  {
    const size_t numElements = edge.pointsOffEdge.size();
    if (numElements == 0) continue; // given, but no element has it
    std::vector<SurfaceElementLabel> labels = sorted_unique(edge.labels);
    const bool isFeature = edge.isGiven ||
        ((numElements == 1) ? rules.areOpenEdgesFeatures :
                              (numElements > 2) || labels.size() > 1 ||
                (numElements == 2 &&
                    is_sharper_than(cosine_of_angle_between_triangles_at_edge(
                                        edge.coords[0], edge.coords[1], edge.pointsOffEdge[0], edge.pointsOffEdge[1]),
                        rules.cosFeatureAngle)));
    if (isFeature) featureEdges.push_back({key, edge.coords, std::move(labels)});
  }
  return featureEdges;
}

// A vertex at its rendezvous processor: its feature edges (3D) or segments (2D, each as an edge from the vertex,
// with its element's label), whether it is a given corner, and the processors that want its features.
struct VertexOfFeatures
{
  stk::math::Vector3d coords;
  bool hasCoords{false};
  std::vector<FeatureEdge> edges;
  bool isGiven{false};
  std::vector<int> wantingProcs;
};

stk::math::Vector3d other_end(const FeatureEdge & edge, const SurfaceVertexId vertexId)
{
  return (edge.vertexIds[0] == vertexId) ? edge.coords[1] : edge.coords[0];
}

double cosine_of_turn_at_vertex(const VertexOfFeatures & vertex, const SurfaceVertexId vertexId)
{
  return cosine_of_angle_between_segments_at_vertex(
      vertex.coords, other_end(vertex.edges[0], vertexId), other_end(vertex.edges[1], vertexId));
}

bool is_corner_3d(const VertexOfFeatures & vertex, const SurfaceVertexId vertexId, const SharpFeatureRules & rules)
{
  if (vertex.isGiven) return true;
  const size_t numEdges = vertex.edges.size();
  if (numEdges == 0) return false;
  if (numEdges != 2) return true;
  const bool doEdgesSeparateSameLabels = vertex.edges[0].labels == vertex.edges[1].labels;
  if (rules.areLabelPairChangesCorners && !doEdgesSeparateSameLabels) return true;
  return is_sharper_than(cosine_of_turn_at_vertex(vertex, vertexId), rules.cosCurveTurnCorner);
}

bool is_corner_2d(const VertexOfFeatures & vertex, const SurfaceVertexId vertexId, const SharpFeatureRules & rules)
{
  if (vertex.isGiven) return true;
  const size_t numSegments = vertex.edges.size();
  if (numSegments == 0) return false;
  if (numSegments == 1) return rules.areOpenEdgesFeatures;
  if (numSegments > 2) return true;
  return vertex.edges[0].labels != vertex.edges[1].labels ||
      is_sharper_than(cosine_of_turn_at_vertex(vertex, vertexId), rules.cosFeatureAngle);
}

// Collective.  The features at their vertices' rendezvous processors: each corner there, and, if wantedVertices,
// the feature edges and corners sent to the processors that want them.
// A corner given as a feature, with its coordinates, and a processor that wants a vertex's features, at the vertex's
// rendezvous processor.
struct GivenCorner
{
  stk::math::Vector3d coords;
};

void pack_value(stk::CommBuffer & buffer, const GivenCorner & value) { krino::pack_value(buffer, value.coords); }
void unpack_value(stk::CommBuffer & buffer, GivenCorner & value) { krino::unpack_value(buffer, value.coords); }

struct WantedVertex
{
};

SharpFeaturesOfLabeledElements find_features_at_vertex_rendezvous(const stk::ParallelMachine comm,
    const unsigned spatialDim,
    const std::vector<LabeledSurfaceElement> & elements,
    const std::vector<FeatureEdge> & featureEdges,
    const GivenSharpFeatures & givenFeatures,
    const SharpFeatureRules & rules,
    const std::vector<SurfaceVertexId> * wantedVertices)
{
  // At a vertex: a feature edge (3D) or segment (2D) ending there, a given corner, or a processor wanting its features.
  using AtVertex = std::variant<FeatureEdge, GivenCorner, WantedVertex>;
  const int numProcs = stk::parallel_machine_size(comm);
  std::vector<std::pair<SurfaceVertexId, AtVertex>> keysAndRecords;
  auto add_edge_end = [&](const SurfaceVertexId vertexId, const FeatureEdge & edge)
  { keysAndRecords.push_back({vertexId, edge}); };
  if (spatialDim == 3)
  {
    for (auto & edge : featureEdges)
    {
      add_edge_end(edge.vertexIds[0], edge);
      add_edge_end(edge.vertexIds[1], edge);
    }
  }
  else
  {
    for (auto & segment : elements)
    {
      const FeatureEdge edge{{{segment.vertexIds[0], segment.vertexIds[1]}},
          {{segment.vertexCoords[0], segment.vertexCoords[1]}},
          {segment.label}};
      add_edge_end(segment.vertexIds[0], edge);
      add_edge_end(segment.vertexIds[1], edge);
    }
  }
  for (auto & [vertexId, coords] : givenFeatures.corners)
    keysAndRecords.push_back({vertexId, GivenCorner{coords}});
  if (wantedVertices)
    for (auto vertexId : *wantedVertices)
      keysAndRecords.push_back({vertexId, WantedVertex{}});
  const auto atVertices = gather_at_rendezvous(
      comm, keysAndRecords, [&](const SurfaceVertexId vertexId) { return vertex_rendezvous_processor(vertexId, numProcs); });

  std::map<SurfaceVertexId, VertexOfFeatures> vertices;
  for (auto & [vertexId, contributions] : atVertices)
  {
    VertexOfFeatures & vertex = vertices[vertexId];
    for (auto & contribution : contributions)
    {
      if (std::holds_alternative<FeatureEdge>(contribution.record))
      {
        const FeatureEdge & edge = std::get<FeatureEdge>(contribution.record);
        vertex.coords = (edge.vertexIds[0] == vertexId) ? edge.coords[0] : edge.coords[1];
        vertex.hasCoords = true;
        vertex.edges.push_back(edge);
      }
      else if (std::holds_alternative<GivenCorner>(contribution.record))
      {
        vertex.coords = std::get<GivenCorner>(contribution.record).coords;
        vertex.hasCoords = true;
        vertex.isGiven = true;
      }
      else
      {
        vertex.wantingProcs.push_back(contribution.proc);
      }
    }
  }

  SharpFeaturesOfLabeledElements atRendezvous;
  std::map<SurfaceVertexId, bool> isCornerOfVertex;
  for (auto & [vertexId, vertex] : vertices)
  {
    if (!vertex.hasCoords) continue; // wanted, but no feature
    const bool isCorner = (spatialDim == 3) ? is_corner_3d(vertex, vertexId, rules) : is_corner_2d(vertex, vertexId, rules);
    isCornerOfVertex[vertexId] = isCorner;
    if (isCorner) atRendezvous.corners.push_back({vertexId, vertex.coords});
  }
  if (!wantedVertices) return atRendezvous;

  // To a wanting processor, the feature edges (3D) and the corner at a vertex it wants.
  using ToWanting = std::variant<FeatureEdge, FeatureCorner>;
  const std::vector<ToWanting> received = exchange_values<ToWanting>(comm,
      [&](const auto & send)
      {
        for (auto & [vertexId, vertex] : vertices)
        {
          if (!vertex.hasCoords) continue;
          for (const int proc : vertex.wantingProcs)
          {
            if (spatialDim == 3)
              for (auto & edge : vertex.edges)
                send(proc, ToWanting(edge));
            if (isCornerOfVertex[vertexId])
              send(proc, ToWanting(FeatureCorner{vertexId, vertex.coords}));
          }
        }
      });

  std::map<EdgeKey, FeatureEdge> wantedEdges;
  std::map<SurfaceVertexId, stk::math::Vector3d> wantedCorners;
  for (auto & value : received)
  {
    if (std::holds_alternative<FeatureEdge>(value))
    {
      const FeatureEdge & edge = std::get<FeatureEdge>(value);
      wantedEdges.emplace(edge.vertexIds, edge);
    }
    else
    {
      const FeatureCorner & corner = std::get<FeatureCorner>(value);
      wantedCorners[corner.vertexId] = corner.coords;
    }
  }

  SharpFeaturesOfLabeledElements wanted;
  for (auto & [key, edge] : wantedEdges)
    wanted.edges.push_back(std::move(edge));
  for (auto & [vertexId, coords] : wantedCorners)
    wanted.corners.push_back({vertexId, coords});
  return wanted;
}

void check_elements(const unsigned spatialDim, const std::vector<LabeledSurfaceElement> & elements)
{
  STK_ThrowRequireMsg(spatialDim == 2 || spatialDim == 3, "Sharp features of labeled elements are in 2D or 3D.");
  for (auto & element : elements)
  {
    STK_ThrowRequireMsg(element.vertexIds.size() == element.vertexCoords.size(),
        "A labeled surface element needs a location for each vertex.");
    STK_ThrowRequireMsg((spatialDim == 2) ? element.vertexIds.size() == 2 : element.vertexIds.size() >= 3,
        "A labeled surface element is a segment in 2D and a polygon of 3 or more vertices in 3D.");
  }
}

SharpFeaturesOfLabeledElements find_features(const stk::ParallelMachine comm,
    const unsigned spatialDim,
    const std::vector<LabeledSurfaceElement> & elements,
    const GivenSharpFeatures & givenFeatures,
    const SharpFeatureRules & rules,
    const std::vector<SurfaceVertexId> * wantedVertices)
{
  check_elements(spatialDim, elements);
  std::vector<FeatureEdge> featureEdges;
  if (spatialDim == 3) featureEdges = find_feature_edges(comm, elements, givenFeatures, rules);
  SharpFeaturesOfLabeledElements features =
      find_features_at_vertex_rendezvous(comm, spatialDim, elements, featureEdges, givenFeatures, rules, wantedVertices);
  if (!wantedVertices) features.edges = std::move(featureEdges);
  return features;
}

} // namespace

SharpFeaturesOfLabeledElements find_sharp_features_of_labeled_elements(const stk::ParallelMachine comm,
    const unsigned spatialDim,
    const std::vector<LabeledSurfaceElement> & elements,
    const GivenSharpFeatures & givenFeatures,
    const SharpFeatureRules & rules)
{
  return find_features(comm, spatialDim, elements, givenFeatures, rules, nullptr);
}

SharpFeaturesOfLabeledElements find_sharp_features_at_vertices(const stk::ParallelMachine comm,
    const unsigned spatialDim,
    const std::vector<LabeledSurfaceElement> & elements,
    const GivenSharpFeatures & givenFeatures,
    const SharpFeatureRules & rules,
    const std::vector<SurfaceVertexId> & wantedVertices)
{
  return find_features(comm, spatialDim, elements, givenFeatures, rules, &wantedVertices);
}

} // namespace krino
