// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_SnapToNode.hpp>

#include <Akri_CaptureTolerance.hpp>
#include <Akri_CaptureTolerance.hpp>
#include <Akri_FieldRef.hpp>
#include <Akri_MeshFieldAccess.hpp>
#include <Akri_DiagWriter.hpp>
#include <Akri_InterfaceGeometry.hpp>
#include <Akri_Intersection_Points.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_util/util/SortAndUnique.hpp>
#include <map>
#include <optional>
#include <vector>

namespace krino {

static void determine_node_snapping_from_intersection_points(const stk::mesh::BulkData & mesh,
    const DomainInfo & domainInfo,
    const std::vector<IntersectionPoint> & intersectionPoints,
    const CaptureTolerance & tolerance,
    NodeToCapturedDomainsMap & nodesToCapturedDomains)
{
  const FieldRef coordsField(mesh.mesh_meta_data().coordinate_field());
  const unsigned dim = mesh.mesh_meta_data().spatial_dimension();

  // A node snapped to points is on their domains, merged with those it was on (merged_domains_of_point): a node snapped
  // to a point on a sharp feature is on that feature.
  for (auto && intersectionPoint : intersectionPoints)
  {
    const auto & nodes = intersectionPoint.get_nodes();
    const auto & weights = intersectionPoint.get_weights();
    // The point's stencil is the mesh entity it is on, its own reference.
    std::vector<stk::math::Vector3d> nodeCoords;
    for (auto node : nodes)
      nodeCoords.push_back(get_vector_field(mesh, coordsField, node, dim));
    for (size_t nodeIndex=0; nodeIndex<nodes.size(); ++nodeIndex)
    {
      if (tolerance.is_at_vertex_of_simplex(nodeCoords, weights, nodeIndex, std::nullopt))
      {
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

void snap_to_node(const stk::mesh::BulkData & mesh,
    const stk::mesh::Selector & elementSelector,
    const InterfaceGeometry & interfaceGeometry,
    const CaptureTolerance & tolerance,
    NodeToCapturedDomainsMap & nodesToCapturedDomains)
{
    const std::vector<IntersectionPoint> intersectionPoints = build_uncaptured_intersection_points(mesh, elementSelector, interfaceGeometry, nodesToCapturedDomains);

    const DomainInfo & domainInfo = interfaceGeometry.get_domain_info();
    determine_node_snapping_from_intersection_points(mesh, domainInfo, intersectionPoints, tolerance, nodesToCapturedDomains);
    communicate_node_captured_domains_for_all_nodes(mesh, nodesToCapturedDomains);
}

}


