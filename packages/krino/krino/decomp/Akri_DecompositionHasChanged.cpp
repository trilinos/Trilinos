// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include <Akri_CDFEM_Parent_Edges.hpp>
#include <Akri_CDFEM_Support.hpp>
#include <Akri_CDMesh_Utils.hpp>
#include <Akri_DecompositionHasChanged.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_InterfaceGeometry.hpp>
#include <Akri_Intersection_Points.hpp>
#include <Akri_MeshCommunication.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_StkMeshEntities.hpp>
#include <Akri_NodeToCapturedDomains.hpp>
#include <Akri_ParentsToChildMapper.hpp>
#include <Akri_Phase_Support.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/parallel/ParallelReduceBool.hpp>

namespace krino {

static bool owned_nodes_are_handled_by_other_procs(const stk::mesh::BulkData & mesh,
    const std::vector<stk::mesh::Entity> & interfaceNodesWithoutMatchingCrossing,
    const std::vector<stk::mesh::Entity> & interfaceNodesWithMatchingCrossing)
{
  stk::CommSparse commSparse(mesh.parallel());
  pack_entities_for_owning_proc(mesh, interfaceNodesWithMatchingCrossing, commSparse);
  std::set<stk::mesh::Entity> ownedNodesWithRemoteMatchingCrossing;
  unpack_entities_from_other_procs(mesh, ownedNodesWithRemoteMatchingCrossing, commSparse);

  for (auto node : interfaceNodesWithoutMatchingCrossing)
    if (mesh.bucket(node).owned() && ownedNodesWithRemoteMatchingCrossing.count(node) == 0)
      return false;

  return true;
}

static std::array<stk::math::Vector3d, 2> mesh_edge_coordinates(
    const stk::mesh::BulkData & mesh, const stk::mesh::Entity node0, const stk::mesh::Entity node1)
{
  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
  return {{get_vector_field(mesh, coordsField, node0, dim), get_vector_field(mesh, coordsField, node1, dim)}};
}

// The nodes of the mesh edge of the crossing, its ends and the child nodes on it, at the same place as the crossing
// along the edge, within the capture tolerance (the edge is its own reference): those that can represent it.
static void fill_edge_nodes_at_same_place_as_crossing(const stk::mesh::BulkData & mesh,
    const CaptureTolerance & tolerance,
    const ParentsToChildMapper & parentToChildMapper,
    const EdgeIntersection & edgeCrossing,
    std::vector<stk::mesh::Entity> & nodesAtSamePlace)
{
  std::vector<stk::mesh::Entity> parentEdgeNodes;
  std::vector<double> parentEdgeNodePositions;
  fill_edge_nodes_and_positions(mesh, edgeCrossing.nodes[0], edgeCrossing.nodes[1], parentToChildMapper, parentEdgeNodes, parentEdgeNodePositions);

  const double crossingPosition = edgeCrossing.crossingLocation;
  const std::array<stk::math::Vector3d, 2> edgeCoords = mesh_edge_coordinates(mesh, edgeCrossing.nodes[0], edgeCrossing.nodes[1]);
  const std::vector<stk::math::Vector3d> edgeSimplex{edgeCoords[0], edgeCoords[1]};
  const std::vector<stk::mesh::Entity> edgeSimplexNodes{edgeCrossing.nodes[0], edgeCrossing.nodes[1]};
  nodesAtSamePlace.clear();
  for (size_t iNode=0; iNode<parentEdgeNodes.size(); ++iNode)
    if (tolerance.are_at_same_place_in_simplex(CaptureStencil(edgeSimplex, edgeSimplexNodes),
            {1. - parentEdgeNodePositions[iNode], parentEdgeNodePositions[iNode]},
            {1. - crossingPosition, crossingPosition},
            std::nullopt))
      nodesAtSamePlace.push_back(parentEdgeNodes[iNode]);
}

// A crossing of a mesh edge has a node of the edge (an end or a child node) on its interface.  Where on the edge is
// checked from the other side, by every interface node being within the capture tolerance of a crossing
// (interface_nodes_have_matching_edge_crossing).  Not by the decomposition's decision of where the crossing goes
// (captured by an end or cut), which changes with roundoff at the threshold of capture: a crossing the decomposition
// cut needs no new decomposition when it moves to within the tolerance of an end.  Nor by the crossing being within the
// tolerance of the node: the node of a crossing of a surface can be farther, where a sharp-feature point or merging
// put it.
static bool edge_crossing_has_interface_node_on_its_edge(const stk::mesh::BulkData & mesh,
    const Phase_Support & phaseSupport,
    const std::vector<Surface_Identifier> & surfaceIDs,
    const ParentsToChildMapper & parentToChildMapper,
    const EdgeIntersection & edgeCrossing)
{
  std::vector<stk::mesh::Entity> edgeNodesIncludingChildren;
  fill_edge_nodes(mesh, edgeCrossing.nodes[0], edgeCrossing.nodes[1], parentToChildMapper, edgeNodesIncludingChildren);
  for (auto node : edgeNodesIncludingChildren)
    if (node_is_on_interface(mesh, phaseSupport, surfaceIDs, node, edgeCrossing.interface))
      return true;
  return false;
}

static bool edges_with_crossings_have_matching_interface_nodes(const stk::mesh::BulkData & mesh,
    const DomainInfo & domainInfo,
    const Phase_Support & phaseSupport,
    const std::vector<Surface_Identifier> & surfaceIDs,
    const ParentsToChildMapper & parentToChildMapper,
    const std::vector<IntersectionPoint> & edgeIntersections)
{
  bool edgesWithCrossingHaveMatchingInterfaceNodes = true;
  for (auto && edgeIntersection : edgeIntersections)
  {
    const EdgeIntersection edge(domainInfo, edgeIntersection);
    if (!edge_crossing_has_interface_node_on_its_edge(mesh, phaseSupport, surfaceIDs, parentToChildMapper, edge))
    {
      edgesWithCrossingHaveMatchingInterfaceNodes = false;
      break;
    }
  }
  return stk::is_true_on_all_procs(mesh.parallel(), edgesWithCrossingHaveMatchingInterfaceNodes);
}

static std::map<stk::mesh::Entity, std::set<InterfaceID>> build_nodes_to_interfaces_within_tolerance(const stk::mesh::BulkData & mesh,
    const DomainInfo & domainInfo,
    const CDFEM_Support & cdfemSupport,
    const std::vector<IntersectionPoint> & edgeIntersections,
    const ParentsToChildMapper & parentToChildMapper)
{
  const CaptureTolerance & tolerance = cdfemSupport.get_capture_tolerance();
  std::vector<stk::mesh::Entity> nodesAtSamePlace;
  std::map<stk::mesh::Entity, std::set<InterfaceID>> nodesToInterfacesWithinTolerance;
  for (auto && edgeIntersection : edgeIntersections)
  {
    const EdgeIntersection edgeCrossing(domainInfo, edgeIntersection);
    fill_edge_nodes_at_same_place_as_crossing(mesh, tolerance, parentToChildMapper, edgeCrossing, nodesAtSamePlace);
    for (auto node : nodesAtSamePlace)
      nodesToInterfacesWithinTolerance[node].insert(edgeCrossing.interface);
  }
  return nodesToInterfacesWithinTolerance;
}

static bool node_has_matching_interface_within_tolerance(const stk::mesh::BulkData & mesh,
    const Phase_Support & phaseSupport,
    const std::vector<Surface_Identifier> & surfaceIDs,
    const stk::mesh::Entity node,
    const std::map<stk::mesh::Entity, std::set<InterfaceID>> & nodesToInterfacesWithinTolerance)
{
  const auto mapIter = nodesToInterfacesWithinTolerance.find(node);
  if (mapIter == nodesToInterfacesWithinTolerance.end())
    return false;

  const PhaseTag nodePhase = determine_phase_for_entity(mesh, node, phaseSupport);
  const auto & nodeInterfacesWithinTolerance = mapIter->second;
  for (auto && interfaceWithinTolerance : nodeInterfacesWithinTolerance)
    if (is_node_with_phase_on_interface(mesh, phaseSupport, surfaceIDs, node, nodePhase, interfaceWithinTolerance))
      return true;

  return false;
}

void fill_neighbor_nodes(const stk::mesh::BulkData & mesh,
    stk::mesh::Entity node,
    const stk::mesh::Selector & elementSelector,
    std::vector<stk::mesh::Entity> & neighborNodes);

static std::vector<stk::math::Vector3d> coordinates_of_neighbor_nodes(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const stk::mesh::Entity node)
{
  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();
  std::vector<stk::mesh::Entity> neighborNodes;
  fill_neighbor_nodes(mesh, node, elementSelector, neighborNodes);
  std::vector<stk::math::Vector3d> neighborCoords;
  neighborCoords.reserve(neighborNodes.size());
  for (auto && nbr : neighborNodes)
    neighborCoords.push_back(get_vector_field(mesh, coordsField, nbr, dim));
  return neighborCoords;
}

// Nodes at sharp features, such as a corner, can be on the interface without a crossing of their
// edges there.
static bool node_is_on_sharp_featured_interface_of_its_phase(const stk::mesh::BulkData & mesh,
    const InterfaceGeometry & interfaceGeometry,
    const stk::mesh::Part & activePart,
    const Phase_Support & phaseSupport,
    const std::vector<Surface_Identifier> & surfaceIDs,
    const CaptureTolerance & tolerance,
    const stk::mesh::Entity node)
{
  const PhaseTag nodePhase = determine_phase_for_entity(mesh, node, phaseSupport);
  const stk::math::Vector3d nodeCoords =
      get_vector_field(mesh, FieldRef(mesh.mesh_meta_data().coordinate_field()), node, mesh.mesh_meta_data().spatial_dimension());
  const std::vector<stk::math::Vector3d> neighborCoords = coordinates_of_neighbor_nodes(mesh, activePart, node);
  for (size_t i = 0; i < surfaceIDs.size(); ++i)
  {
    const InterfaceID interface(i, i);
    if (!is_node_with_phase_on_interface(mesh, phaseSupport, surfaceIDs, node, nodePhase, interface))
      continue;
    const std::optional<double> distance = interfaceGeometry.distance_from_sharp_featured_interface(mesh, node, interface);
    if (distance && tolerance.is_within_tolerance_at_node(*distance, nodeCoords, neighborCoords, node))
      return true;
  }
  return false;
}

static void
fill_interface_nodes_with_and_without_matching_crossing(const stk::mesh::BulkData & mesh,
    const InterfaceGeometry & interfaceGeometry,
    const stk::mesh::Part & activePart,
    const CDFEM_Support & cdfemSupport,
    const Phase_Support & phaseSupport,
    const std::vector<Surface_Identifier> & surfaceIDs,
    const ParentsToChildMapper & parentToChildMapper,
    const std::vector<IntersectionPoint> & edgeIntersections,
    std::vector<stk::mesh::Entity> & interfaceNodesWithMatchingCrossing,
    std::vector<stk::mesh::Entity> & interfaceNodesWithoutMatchingCrossing)
{
  interfaceNodesWithMatchingCrossing.clear();
  interfaceNodesWithoutMatchingCrossing.clear();

  const std::map<stk::mesh::Entity, std::set<InterfaceID>> nodesToInterfacesWithinTolerance = build_nodes_to_interfaces_within_tolerance(mesh, interfaceGeometry.get_domain_info(), cdfemSupport, edgeIntersections, parentToChildMapper);

  for ( auto && bucket : mesh.buckets(stk::topology::NODE_RANK) )
  {
    if (nodes_are_on_any_interface(mesh, phaseSupport, *bucket))
    {
      for ( auto && node : *bucket )
      {
        if (node_has_matching_interface_within_tolerance(
                mesh, phaseSupport, surfaceIDs, node, nodesToInterfacesWithinTolerance) ||
            node_is_on_sharp_featured_interface_of_its_phase(mesh,
                interfaceGeometry,
                activePart,
                phaseSupport,
                surfaceIDs,
                cdfemSupport.get_capture_tolerance(),
                node))
          interfaceNodesWithMatchingCrossing.push_back(node);
        else
          interfaceNodesWithoutMatchingCrossing.push_back(node);
      }
    }
  }
}

static bool interface_nodes_have_matching_edge_crossing(const stk::mesh::BulkData & mesh,
    const InterfaceGeometry & interfaceGeometry,
    const stk::mesh::Part & activePart,
    const CDFEM_Support & cdfemSupport,
    const Phase_Support & phaseSupport,
    const std::vector<Surface_Identifier> & surfaceIDs,
    const ParentsToChildMapper & parentToChildMapper,
    const std::vector<IntersectionPoint> & edgeIntersections)
{
  std::vector<stk::mesh::Entity> interfaceNodesWithMatchingCrossing;
  std::vector<stk::mesh::Entity> interfaceNodesWithoutMatchingCrossing;
  fill_interface_nodes_with_and_without_matching_crossing(mesh,
      interfaceGeometry,
      activePart,
      cdfemSupport,
      phaseSupport,
      surfaceIDs,
      parentToChildMapper,
      edgeIntersections,
      interfaceNodesWithMatchingCrossing,
      interfaceNodesWithoutMatchingCrossing);

  if (stk::is_true_on_all_procs(mesh.parallel(), interfaceNodesWithoutMatchingCrossing.empty()))
    return true;

  bool allOwnedNotSharedInterfaceNodesHaveMatchingEdgeCrossing = true;
  for (auto node : interfaceNodesWithoutMatchingCrossing)
  {
    if (mesh.bucket(node).owned() && !mesh.bucket(node).shared())
    {
      allOwnedNotSharedInterfaceNodesHaveMatchingEdgeCrossing = false;
      break;
    }
  }

  if (!stk::is_true_on_all_procs(mesh.parallel(), allOwnedNotSharedInterfaceNodesHaveMatchingEdgeCrossing))
    return false;

  const bool allInterfaceNodesHaveMatchingEdgeCrossing =
      owned_nodes_are_handled_by_other_procs(mesh, interfaceNodesWithoutMatchingCrossing, interfaceNodesWithMatchingCrossing);

  return stk::is_true_on_all_procs(mesh.parallel(), allInterfaceNodesHaveMatchingEdgeCrossing);
}

void fill_neighbor_nodes(const stk::mesh::BulkData & mesh,
    stk::mesh::Entity node,
    const stk::mesh::Selector & elementSelector,
    std::vector<stk::mesh::Entity> & neighborNodes)
{
  neighborNodes.clear();
  for (auto element : StkMeshEntities{mesh.begin_elements(node), mesh.end_elements(node)})
    if (elementSelector(mesh.bucket(element)))
      for (auto nbr : StkMeshEntities{mesh.begin_nodes(element), mesh.end_nodes(element)})
        if (nbr != node)
          neighborNodes.push_back(nbr);
  stk::util::sort_and_unique(neighborNodes);
}

static bool snap_displacements_at_node_are_small_compared_to_parent_edges(const stk::mesh::BulkData & mesh,
    stk::mesh::Entity node,
    FieldRef cdfemSnapField,
    FieldRef coordsField,
    const stk::mesh::Selector & parentElementSelector,
    const CaptureTolerance & tolerance)
{
  const int dim = mesh.mesh_meta_data().spatial_dimension();
  auto snapData = cdfemSnapField.data<double>();
  auto coordsData = coordsField.data<double>();
  const stk::math::Vector3d snapDisplacements(snapData.entity_values(node), dim);
  const double snapDisplacementLength = snapDisplacements.length();
  if (snapDisplacementLength == 0.) return true;
  const stk::math::Vector3d nodeCoords(coordsData.entity_values(node), dim);
  // Small compared to every edge at the node: within the tolerance at the node, of its shortest edge.
  const std::vector<stk::math::Vector3d> neighborCoords = coordinates_of_neighbor_nodes(mesh, parentElementSelector, node);
  return neighborCoords.empty() || tolerance.is_within_tolerance_at_node(snapDisplacementLength, nodeCoords, neighborCoords, node);
}

static bool locally_snap_displacements_are_small_on_nodes_with_interfaces(const stk::mesh::BulkData & mesh,
    const stk::mesh::Part & activePart,
    const CDFEM_Support & cdfemSupport,
    const Phase_Support & phaseSupport)
{
  FieldRef cdfemSnapField = cdfemSupport.get_cdfem_snap_displacements_field();
  if (cdfemSnapField.valid())
  {
    const CaptureTolerance & tolerance = cdfemSupport.get_capture_tolerance();
    FieldRef oldCdfemSnapField = cdfemSupport.get_cdfem_snap_displacements_field().field_state(stk::mesh::StateOld);
    const stk::mesh::Selector ownedParentElementSelector = get_potential_cdfem_parent_element_selector(activePart, cdfemSupport) & mesh.mesh_meta_data().locally_owned_part();
    const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());
    for ( auto && bucket : mesh.buckets(stk::topology::NODE_RANK) )
      if (bucket->field_data_is_allocated(oldCdfemSnapField) && nodes_are_on_any_interface(mesh, phaseSupport, *bucket))
        for ( auto && node : *bucket )
          if (!snap_displacements_at_node_are_small_compared_to_parent_edges(mesh, node, oldCdfemSnapField, coordsField, ownedParentElementSelector, tolerance))
            return false;
  }
  return true;
}

static bool snap_displacements_are_small_on_nodes_with_interfaces(const stk::mesh::BulkData & mesh,
    const stk::mesh::Part & activePart,
    const CDFEM_Support & cdfemSupport,
    const Phase_Support & phaseSupport)
{
  return stk::is_true_on_all_procs(mesh.parallel(), locally_snap_displacements_are_small_on_nodes_with_interfaces(mesh, activePart, cdfemSupport, phaseSupport));
}

bool decomposition_has_changed(const stk::mesh::BulkData & mesh,
    const InterfaceGeometry & interfaceGeometry,
    const stk::mesh::Part & activePart,
    const CDFEM_Support & cdfemSupport,
    const Phase_Support & phaseSupport)
{
  if (!snap_displacements_are_small_on_nodes_with_interfaces(mesh, activePart, cdfemSupport, phaseSupport))
    return true;

  const std::vector<IntersectionPoint> edgeIntersections =
      interfaceGeometry.get_all_edge_intersection_points(mesh);

  const bool addHigherOrderMidSideNodes = false;
  ParentsToChildMapper parentToChildMapper;
  parentToChildMapper.build_map(mesh, activePart, cdfemSupport, addHigherOrderMidSideNodes);

  const std::vector<Surface_Identifier> & surfaceIDs = interfaceGeometry.get_surface_identifiers();

  if (edges_with_crossings_have_matching_interface_nodes(
          mesh, interfaceGeometry.get_domain_info(), phaseSupport, surfaceIDs, parentToChildMapper, edgeIntersections) &&
      interface_nodes_have_matching_edge_crossing(mesh,
          interfaceGeometry,
          activePart,
          cdfemSupport,
          phaseSupport,
          surfaceIDs,
          parentToChildMapper,
          edgeIntersections))
  {
    return false;
  }

  return true;
}


} // namespace
