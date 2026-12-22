// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_SnapToNode.hpp>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_ThinFeatureGeometry.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_InterfaceGeometry.hpp>
#include <Akri_Intersection_Points.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/parallel/CommSparse.hpp>
#include <stk_util/util/SortAndUnique.hpp>
#include <map>
#include <optional>
#include <vector>

namespace krino {

static void determine_node_snapping_from_intersection_points(const stk::mesh::BulkData & mesh,
    const InterfaceGeometry & interfaceGeometry,
    const std::vector<IntersectionPoint> & intersectionPoints,
    const CaptureTolerance & tolerance,
    const bool doMergeThinFeatures,
    NodeToCapturedDomainsMap & nodesToCapturedDomains)
{
  const DomainInfo & domainInfo = interfaceGeometry.get_domain_info();
  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();

  // A node snapped to points is on their domains, merged with those it was on (merged_domains_of_point): a node snapped
  // to a point on a sharp feature is on that feature.
  for (auto && intersectionPoint : intersectionPoints)
  {
    // Decided where the point was built, the processor with all of its stencil's nodes (without aura, as when only
    // cutting, the owner of one node may not have the others); the owners merge the results.
    if (!intersectionPoint.is_owned()) continue;
    const auto & nodes = intersectionPoint.get_nodes();
    const auto & weights = intersectionPoint.get_weights();
    // The point's stencil is the mesh entity it is on, its own reference.
    std::vector<stk::math::Vector3d> nodeCoords;
    for (auto node : nodes)
      nodeCoords.push_back(get_vector_field(mesh, coordsField, node, dim));
    const CaptureStencil stencil(nodeCoords, nodes);
    // Merging thin features, a point with nearby geometry of higher priority is dropped, as that geometry represents
    // it: it captures only a node beside that geometry too (which is on both, as at mating surfaces).  Another node
    // keeps its side, as when the crossing goes to the end representing the geometry of higher priority.
    std::optional<bool> isPointNearGeometryOfHigherPriority;
    stk::math::Vector3d location = stk::math::Vector3d::ZERO;
    for (size_t i = 0; i < nodes.size(); ++i)
      location += weights[i] * nodeCoords[i];
    for (size_t nodeIndex=0; nodeIndex<nodes.size(); ++nodeIndex)
    {
      if (tolerance.is_at_vertex_of_simplex(stencil, weights, nodeIndex, std::nullopt))
      {
        if (doMergeThinFeatures)
        {
          if (!isPointNearGeometryOfHigherPriority)
            isPointNearGeometryOfHigherPriority = is_point_near_geometry_of_higher_priority(
                interfaceGeometry, tolerance, intersectionPoint.get_domains(), location, stencil);
          if (*isPointNearGeometryOfHigherPriority &&
              !is_point_near_geometry_of_higher_priority(
                  interfaceGeometry, tolerance, intersectionPoint.get_domains(), nodeCoords[nodeIndex], stencil))
            continue;
          // Nor does it capture a node nearer geometry that doesn't meet it, across a gap wider than the tolerance:
          // the node is on the nearer side, and the gap closes by its width, not by where the node is in it.
          if (!can_node_be_on_domains_beside_nearest_geometry(interfaceGeometry,
                  intersectionPoint.get_domains(),
                  nodeCoords[nodeIndex],
                  tolerance.farthest_distance_near_geometry(stencil)))
            continue;
        }
        if (krinolog.shouldPrint(LOG_DEBUG))
        {
          krinolog << "Snapping node " << debug_output(mesh, intersectionPoint) << " to " << mesh.identifier(nodes[nodeIndex]) << stk::diag::dendl;
        }

        DomainsOfPoint & nodeDomains = nodesToCapturedDomains[nodes[nodeIndex]];
        nodeDomains = merged_domains_of_point(domainInfo, nodeDomains, intersectionPoint.get_domains());
      }
    }
  }
}

// The domains of the nodes captured by points built on other processors, merged at the nodes' owners.
static void merge_node_captured_domains_at_owners(const stk::mesh::BulkData & mesh,
    const DomainInfo & domainInfo,
    NodeToCapturedDomainsMap & nodesToCapturedDomains)
{
  stk::CommSparse commSparse(mesh.parallel());
  stk::pack_and_communicate(commSparse,[&]()
  {
    for (auto && [node, domains] : nodesToCapturedDomains)
    {
      const int owner = mesh.parallel_owner_rank(node);
      if (owner == mesh.parallel_rank()) continue;
      commSparse.send_buffer(owner).pack(mesh.identifier(node));
      commSparse.send_buffer(owner).pack(domains.get_codimension());
      commSparse.send_buffer(owner).pack(domains.get_sorted_domains().size());
      for (const DomainId domain : domains.get_sorted_domains())
        commSparse.send_buffer(owner).pack(domain);
    }
  });
  std::vector<DomainId> receivedDomains;
  stk::unpack_communications(commSparse, [&](int procId)
  {
    stk::CommBuffer & buffer = commSparse.recv_buffer(procId);
    while (buffer.remaining())
    {
      stk::mesh::EntityId nodeId;
      buffer.unpack(nodeId);
      int codimension = 0;
      buffer.unpack(codimension);
      size_t numDomains;
      buffer.unpack(numDomains);
      receivedDomains.resize(numDomains);
      for (auto && domain : receivedDomains)
        buffer.unpack(domain);
      const stk::mesh::Entity node = mesh.get_entity(stk::topology::NODE_RANK, nodeId);
      DomainsOfPoint & nodeDomains = nodesToCapturedDomains[node];
      nodeDomains = merged_domains_of_point(domainInfo, nodeDomains, DomainsOfPoint(receivedDomains, codimension));
    }
  });
}

void snap_to_node(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const InterfaceGeometry & interfaceGeometry,
    const CaptureTolerance & tolerance,
    const bool doMergeThinFeatures,
    NodeToCapturedDomainsMap & nodesToCapturedDomains)
{
    const std::vector<IntersectionPoint> intersectionPoints = build_uncaptured_intersection_points(mesh, elementSelector, interfaceGeometry, nodesToCapturedDomains);

    determine_node_snapping_from_intersection_points(mesh, interfaceGeometry, intersectionPoints, tolerance, doMergeThinFeatures, nodesToCapturedDomains);
    merge_node_captured_domains_at_owners(mesh, interfaceGeometry.get_domain_info(), nodesToCapturedDomains);
    communicate_node_captured_domains_for_all_nodes(mesh, nodesToCapturedDomains);
}

}


