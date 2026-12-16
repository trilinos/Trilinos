// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshTopologySharpFeatures.hpp>

#include <algorithm>
#include <array>
#include <map>
#include <set>

#include <Akri_MeshFieldAccess.hpp>
#include <Akri_SharpFeaturesOfLabeledElements.hpp>
#include <stk_io/IossBridge.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_util/util/ReportHandler.hpp>

namespace krino {

namespace {

// The ordinals of the side-rank parts (other than stk's topology root parts) of a side: the
// surface it is in.
using SurfaceKey = std::vector<unsigned>;

SurfaceKey get_surface_key(const stk::mesh::BulkData & mesh, const stk::mesh::Entity side)
{
  const stk::mesh::EntityRank sideRank = mesh.mesh_meta_data().side_rank();
  SurfaceKey key;
  for (auto * part : mesh.bucket(side).supersets())
    if (part->primary_entity_rank() == sideRank && !stk::mesh::is_topology_root_part(*part))
      key.push_back(part->mesh_meta_data_ordinal());
  std::sort(key.begin(), key.end());
  return key;
}

bool side_has_selected_element(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector, const stk::mesh::Entity side)
{
  const stk::mesh::Entity * elems = mesh.begin_elements(side);
  for (unsigned i = 0; i < mesh.num_elements(side); ++i)
    if (elementSelector(mesh.bucket(elems[i])))
      return true;
  return false;
}

bool node_is_in_a_nodeset(const stk::mesh::BulkData & mesh, const stk::mesh::Entity node)
{
  for (auto * part : mesh.bucket(node).supersets())
    if (part->primary_entity_rank() == stk::topology::NODE_RANK && stk::io::is_part_io_part(*part) &&
        !stk::mesh::is_topology_root_part(*part))
      return true;
  return false;
}

struct NodeSide
{
  stk::mesh::Entity side;
  SurfaceKey surface;
};

// The node's sides that are on a surface and have a selected element.
std::vector<NodeSide> get_node_surface_sides(const stk::mesh::BulkData & mesh, const stk::mesh::Selector & elementSelector, const stk::mesh::Entity node)
{
  const stk::mesh::EntityRank sideRank = mesh.mesh_meta_data().side_rank();
  std::vector<NodeSide> nodeSides;
  const stk::mesh::Entity * sides = mesh.begin(node, sideRank);
  for (unsigned i = 0; i < mesh.num_connectivity(node, sideRank); ++i)
  {
    if (!side_has_selected_element(mesh, elementSelector, sides[i])) continue;
    SurfaceKey surface = get_surface_key(mesh, sides[i]);
    if (!surface.empty())
      nodeSides.push_back({sides[i], std::move(surface)});
  }
  return nodeSides;
}

stk::math::Vector3d node_location(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Entity node)
{
  return get_vector_field(mesh, coordsField, node, mesh.mesh_meta_data().spatial_dimension());
}

// The unit tangent of a curve through the node with these two neighbors on it, or zero if they are in
// the same direction from the node.
stk::math::Vector3d curve_tangent(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Entity node,
    const std::array<stk::mesh::Entity, 2> & neighbors)
{
  const stk::math::Vector3d x = node_location(mesh, coordsField, node);
  const stk::math::Vector3d tangent = (node_location(mesh, coordsField, neighbors[0]) - x).unit_vector() -
      (node_location(mesh, coordsField, neighbors[1]) - x).unit_vector();
  const double length = tangent.length();
  return (length > 0.) ? tangent / length : stk::math::Vector3d::ZERO;
}

// The area vector of a side from its vertices, in order (by the right-hand rule): the sum of the triangles fanning
// from its first vertex, relative to it, so that it doesn't lose precision away from the origin.
stk::math::Vector3d side_area_vector(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Entity side)
{
  const unsigned numVertices = mesh.bucket(side).topology().base().num_nodes();
  const stk::mesh::Entity * sideNodes = mesh.begin_nodes(side);
  const stk::math::Vector3d x0 = node_location(mesh, coordsField, sideNodes[0]);
  stk::math::Vector3d areaVector = stk::math::Vector3d::ZERO;
  for (unsigned i = 1; i + 1 < numVertices; ++i)
    areaVector += 0.5 * Cross(node_location(mesh, coordsField, sideNodes[i]) - x0, node_location(mesh, coordsField, sideNodes[i + 1]) - x0);
  return areaVector;
}

// The vertices before and after the node in the side's vertices, in their (cyclic) order.
std::array<stk::mesh::Entity, 2> vertices_before_and_after_node_in_side(const stk::mesh::BulkData & mesh,
    const stk::mesh::Entity side,
    const stk::mesh::Entity node)
{
  const unsigned numVertices = mesh.bucket(side).topology().base().num_nodes();
  const stk::mesh::Entity * sideNodes = mesh.begin_nodes(side);
  for (unsigned i = 0; i < numVertices; ++i)
    if (sideNodes[i] == node)
      return {{sideNodes[(i + numVertices - 1) % numVertices], sideNodes[(i + 1) % numVertices]}};
  STK_ThrowErrorMsg("Node " << mesh.identifier(node) << " is not a vertex of side " << mesh.identifier(side) << ".");
  return {{stk::mesh::Entity(), stk::mesh::Entity()}};
}

bool is_lexicographically_less(const stk::math::Vector3d & a, const stk::math::Vector3d & b)
{
  return std::lexicographical_compare(a.data(), a.data() + 3, b.data(), b.data() + 3);
}

// The normal of a surface at a node: the sum of the area vectors of the node's sides in it, oriented consistently by
// the topology alone.  Two sides that share an edge of the node are consistently oriented where they go along it in
// opposite directions, so each side is flipped to agree with a neighbor already oriented, across the fan of sides
// around the node, which needs no blocks, ids or angles.  Its sign is arbitrary, which smoothing within the plane
// doesn't mind.  Where separate fans of the surface touch at the node, each fan's sum is flipped to agree with the
// sum of the fans before it.  The sides are visited and summed in the order of their centroids' coordinates, the same
// on every processor.
stk::math::Vector3d topologically_oriented_normal(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Entity node,
    const std::vector<stk::mesh::Entity> & nodeSides)
{
  struct OrientableSide
  {
    stk::math::Vector3d centroid;
    stk::math::Vector3d areaVector;
    std::array<stk::mesh::Entity, 2> verticesBeforeAndAfter;
    int orientation{0};
  };
  std::vector<OrientableSide> sides;
  for (auto side : nodeSides)
  {
    const unsigned numVertices = mesh.bucket(side).topology().base().num_nodes();
    stk::math::Vector3d centroid = stk::math::Vector3d::ZERO;
    for (unsigned i = 0; i < numVertices; ++i)
      centroid += node_location(mesh, coordsField, mesh.begin_nodes(side)[i]);
    sides.push_back({centroid / numVertices, side_area_vector(mesh, coordsField, side), vertices_before_and_after_node_in_side(mesh, side, node)});
  }
  std::sort(sides.begin(), sides.end(),
      [](const OrientableSide & a, const OrientableSide & b) { return is_lexicographically_less(a.centroid, b.centroid); });

  // The orientation of side b relative to side a (1 or -1) if they share an edge of the node, else 0.
  auto relative_orientation = [](const OrientableSide & a, const OrientableSide & b)
  {
    const auto & [aBefore, aAfter] = a.verticesBeforeAndAfter;
    const auto & [bBefore, bAfter] = b.verticesBeforeAndAfter;
    if (aAfter == bBefore || aBefore == bAfter) return 1;
    if (aAfter == bAfter || aBefore == bBefore) return -1;
    return 0;
  };

  stk::math::Vector3d normal = stk::math::Vector3d::ZERO;
  for (size_t seed = 0; seed < sides.size(); ++seed)
  {
    if (sides[seed].orientation != 0) continue;
    std::vector<size_t> fan{seed};
    sides[seed].orientation = 1;
    for (size_t i = 0; i < fan.size(); ++i)
      for (size_t j = 0; j < sides.size(); ++j)
        if (sides[j].orientation == 0)
          if (const int relative = relative_orientation(sides[fan[i]], sides[j]))
          {
            sides[j].orientation = relative * sides[fan[i]].orientation;
            fan.push_back(j);
          }
    std::sort(fan.begin(), fan.end());
    stk::math::Vector3d fanNormal = stk::math::Vector3d::ZERO;
    for (size_t i : fan)
      fanNormal += double(sides[i].orientation) * sides[i].areaVector;
    normal += (Dot(fanNormal, normal) < 0.) ? -fanNormal : fanNormal;
  }
  return normal;
}

SmoothingDirection fixed_smoothing_direction(const stk::mesh::Entity node)
{
  return {node, SmoothingDirection::FIXED, stk::math::Vector3d::ZERO};
}

SmoothingDirection smoothing_direction_3D(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Entity node,
    const std::vector<NodeSide> & nodeSides, std::vector<stk::mesh::Entity> featureEdgeNeighbors, const bool isCorner)
{
  if (isCorner) return fixed_smoothing_direction(node);

  // In a fixed order on this processor; the tangent's sign doesn't matter for sliding along it.
  std::sort(featureEdgeNeighbors.begin(), featureEdgeNeighbors.end());

  if (featureEdgeNeighbors.empty())
  {
    // Every side of the node is in one surface around it (unless separate fans of a surface touch at it).
    for (auto && nodeSide : nodeSides)
      if (nodeSide.surface != nodeSides[0].surface) return fixed_smoothing_direction(node);
    std::vector<stk::mesh::Entity> sides;
    for (auto && nodeSide : nodeSides)
      sides.push_back(nodeSide.side);
    const stk::math::Vector3d normal = topologically_oriented_normal(mesh, coordsField, node, sides);
    const double length = normal.length();
    if (length == 0.) return fixed_smoothing_direction(node);
    return {node, SmoothingDirection::SMOOTH_IN_PLANE, normal / length};
  }

  if (featureEdgeNeighbors.size() == 2)
  {
    const stk::math::Vector3d tangent = curve_tangent(mesh, coordsField, node, {{featureEdgeNeighbors[0], featureEdgeNeighbors[1]}});
    if (tangent.length() == 0.) return fixed_smoothing_direction(node);
    return {node, SmoothingDirection::SMOOTH_ALONG_TANGENT, tangent};
  }

  return fixed_smoothing_direction(node);
}

SmoothingDirection smoothing_direction_2D(const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Entity node,
    const std::vector<NodeSide> & nodeSides, const bool isCorner)
{
  if (isCorner) return fixed_smoothing_direction(node);

  std::array<stk::mesh::Entity, 2> neighbors;
  for (unsigned i = 0; i < 2; ++i)
  {
    const stk::mesh::Entity * segmentNodes = mesh.begin_nodes(nodeSides[i].side);
    neighbors[i] = (segmentNodes[0] == node) ? segmentNodes[1] : segmentNodes[0];
  }
  const stk::math::Vector3d tangent = curve_tangent(mesh, coordsField, node, neighbors);
  if (tangent.length() == 0.) return fixed_smoothing_direction(node);
  return {node, SmoothingDirection::SMOOTH_ALONG_TANGENT, tangent};
}

// The locally owned sides on a surface with a selected element, as labeled elements: their vertices, and their surface.
std::vector<LabeledSurfaceElement> labeled_elements_of_owned_surface_sides(
    const stk::mesh::BulkData & mesh, const FieldRef coordsField, const stk::mesh::Selector & elementSelector)
{
  const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  std::vector<LabeledSurfaceElement> elements;
  for (auto * bucket : mesh.get_buckets(meta.side_rank(), meta.locally_owned_part()))
  {
    const unsigned numVertices = bucket->topology().base().num_nodes();
    for (auto side : *bucket)
    {
      if (!side_has_selected_element(mesh, elementSelector, side)) continue;
      const SurfaceKey surface = get_surface_key(mesh, side);
      if (surface.empty()) continue;
      LabeledSurfaceElement element;
      const stk::mesh::Entity * sideNodes = mesh.begin_nodes(side);
      for (unsigned i = 0; i < numVertices; ++i)
      {
        element.vertexIds.push_back(mesh.identifier(sideNodes[i]));
        element.vertexCoords.push_back(node_location(mesh, coordsField, sideNodes[i]));
      }
      element.label.assign(surface.begin(), surface.end());
      elements.push_back(std::move(element));
    }
  }
  return elements;
}

// The edges in edge-rank parts (other than stk's topology root parts), by the ids of their nodes.
GivenSharpFeatures edges_in_edge_parts(const stk::mesh::BulkData & mesh)
{
  GivenSharpFeatures given;
  for (auto * bucket : mesh.buckets(stk::topology::EDGE_RANK))
  {
    const bool isInAnEdgePart = std::any_of(bucket->supersets().begin(), bucket->supersets().end(),
        [](const stk::mesh::Part * part)
        { return part->primary_entity_rank() == stk::topology::EDGE_RANK && !stk::mesh::is_topology_root_part(*part); });
    if (!isInAnEdgePart) continue;
    for (auto edge : *bucket)
    {
      const stk::mesh::Entity * edgeNodes = mesh.begin_nodes(edge);
      given.edges.push_back({{mesh.identifier(edgeNodes[0]), mesh.identifier(edgeNodes[1])}});
    }
  }
  return given;
}

// The rules of the mesh topology's features: open edges are features, and a vertex is a corner where other than two
// feature edges (segments in 2D) meet, where its two feature edges separate different pairs of surfaces (in 2D, where
// its segments' surfaces differ), or, with a feature angle, where they turn sharper than it.  (With open edges features,
// two feature edges at a vertex always separate the same surfaces, so label pair changes are corners only as
// faceted surfaces make them, for one set of rules.)
SharpFeatureRules rules_of_mesh_topology(const std::optional<double> cosFeatureAngle)
{
  SharpFeatureRules rules;
  rules.cosFeatureAngle = cosFeatureAngle;
  rules.cosCurveTurnCorner = cosFeatureAngle;
  rules.areLabelPairChangesCorners = true;
  rules.areOpenEdgesFeatures = true;
  return rules;
}

}

std::vector<SmoothingDirection> compute_smoothing_directions_from_mesh_topology(const stk::mesh::BulkData & mesh,
    const FieldRef coordsField,
    const stk::mesh::Selector & elementSelector,
    const std::optional<double> cosFeatureAngle)
{
  STK_ThrowRequireMsg(mesh.parallel_size() == 1 || mesh.is_automatic_aura_on(),
      "Finding the smoothing directions on more than one processor needs the aura, for the sides of the shared nodes.");

  const stk::mesh::MetaData & meta = mesh.mesh_meta_data();
  const unsigned dim = meta.spatial_dimension();
  const stk::mesh::Selector ownedOrSharedSelectedNodes = elementSelector & (meta.locally_owned_part() | meta.globally_shared_part());

  std::vector<SurfaceVertexId> wantedVertices;
  for (auto * bucket : mesh.get_buckets(stk::topology::NODE_RANK, ownedOrSharedSelectedNodes))
    for (auto node : *bucket)
      if (!get_node_surface_sides(mesh, elementSelector, node).empty())
        wantedVertices.push_back(mesh.identifier(node));

  const SharpFeaturesOfLabeledElements features = find_sharp_features_at_vertices(mesh.parallel(),
      dim,
      labeled_elements_of_owned_surface_sides(mesh, coordsField, elementSelector),
      edges_in_edge_parts(mesh),
      rules_of_mesh_topology(cosFeatureAngle),
      wantedVertices);
  std::map<SurfaceVertexId, std::vector<SurfaceVertexId>> featureEdgeNeighbors;
  for (auto & edge : features.edges)
  {
    featureEdgeNeighbors[edge.vertexIds[0]].push_back(edge.vertexIds[1]);
    featureEdgeNeighbors[edge.vertexIds[1]].push_back(edge.vertexIds[0]);
  }
  std::set<SurfaceVertexId> corners;
  for (auto & corner : features.corners)
    corners.insert(corner.vertexId);

  std::vector<SmoothingDirection> smoothingDirections;
  for (auto * bucket : mesh.get_buckets(stk::topology::NODE_RANK, ownedOrSharedSelectedNodes))
  {
    for (auto node : *bucket)
    {
      const std::vector<NodeSide> nodeSides = get_node_surface_sides(mesh, elementSelector, node);
      const bool isInANodeset = node_is_in_a_nodeset(mesh, node);
      if (nodeSides.empty() && !isInANodeset) continue;

      const SurfaceVertexId id = mesh.identifier(node);
      if (isInANodeset)
      {
        smoothingDirections.push_back(fixed_smoothing_direction(node));
      }
      else if (dim == 3)
      {
        std::vector<stk::mesh::Entity> neighbors;
        auto iter = featureEdgeNeighbors.find(id);
        if (iter != featureEdgeNeighbors.end())
          for (auto neighborId : iter->second)
            neighbors.push_back(mesh.get_entity(stk::topology::NODE_RANK, neighborId));
        smoothingDirections.push_back(smoothing_direction_3D(mesh, coordsField, node, nodeSides, std::move(neighbors), corners.count(id) > 0));
      }
      else
      {
        smoothingDirections.push_back(smoothing_direction_2D(mesh, coordsField, node, nodeSides, corners.count(id) > 0));
      }
    }
  }

  std::sort(smoothingDirections.begin(), smoothingDirections.end(),
      [&mesh](const SmoothingDirection & a, const SmoothingDirection & b) { return mesh.identifier(a.node) < mesh.identifier(b.node); });
  return smoothingDirections;
}


}
