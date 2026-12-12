// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_SurfaceDomains.hpp>

#include <vector>

#include <Akri_DomainInfo.hpp>
#include <Akri_FacetMeshDomains.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <stk_util/util/ReportHandler.hpp>

namespace krino {

// How many dimensions the surface's domains are above those of the mesh's: 1 for a 3D surface sliced by a 2D mesh.
static unsigned dimensions_above_the_mesh(const MeshFacetedSurface & faceted, const unsigned spatialDim)
{
  return faceted.spatial_dimension() - spatialDim;
}

const MeshFacetedSurface * faceted_surface_with_domains(const Surface & surface, const unsigned spatialDim)
{
  const auto * faceted = dynamic_cast<const MeshFacetedSurface *>(&surface);
  if (!faceted || !faceted->domains() || faceted->domains()->num_patches() == 0) return nullptr;
  const bool isSameDimension = faceted->spatial_dimension() == spatialDim;
  const bool isSlicedBy2dMesh = faceted->spatial_dimension() == 3 && spatialDim == 2;
  return (isSameDimension || isSlicedBy2dMesh) ? faceted : nullptr;
}

size_t domains_revision_of_surface(const Surface & surface)
{
  const auto * faceted = dynamic_cast<const MeshFacetedSurface *>(&surface);
  return faceted ? faceted->domains_revision() : 0;
}

void add_domains_of_surface(DomainInfoBuilder & builder, const int surfaceIndex, const Surface & surface)
{
  const MeshFacetedSurface * faceted = faceted_surface_with_domains(surface, builder.spatial_dimension());
  if (!faceted)
  {
    builder.add_surface_with_one_domain_of_each_dimension(surfaceIndex);
    return;
  }

  // FacetMeshDomains lists each domain after those it bounds, as the builder needs them, and the corners last, so
  // a slice that drops them keeps the others' indices.
  const FacetMeshDomains & facetedDomains = *faceted->domains();
  const int dimensionsAbove = dimensions_above_the_mesh(*faceted, builder.spatial_dimension());
  std::vector<DomainId> idOfDomain;
  idOfDomain.reserve(facetedDomains.domains.size());
  for (const FacetMeshDomains::Domain & domain : facetedDomains.domains)
  {
    const int dimension = domain.dimension - dimensionsAbove;
    if (dimension < 0) break;
    std::vector<DomainId> boundedIds;
    boundedIds.reserve(domain.boundedDomains.size());
    for (const int bounded : domain.boundedDomains)
      boundedIds.push_back(idOfDomain.at(bounded));
    idOfDomain.push_back(builder.add_domain(surfaceIndex, dimension, domain.priorityKey, boundedIds));
  }
}

DomainsOfPoint patch_of_point_on_surface(const DomainInfo & domainInfo,
    const int surfaceIndex,
    const Surface & surface,
    const stk::math::Vector3d & x)
{
  constexpr int patchCodimension = 1;
  const MeshFacetedSurface * faceted = faceted_surface_with_domains(surface, domainInfo.spatial_dimension());
  if (!faceted)
    return DomainsOfPoint({domainInfo.domain_of_surface_with_dimension(surfaceIndex, domainInfo.spatial_dimension() - 1)},
        patchCodimension);
  const int patch = faceted->patch_of_closest_facet(x);
  STK_ThrowRequireMsg(patch >= 0, "No local facet of a faceted surface near a point on it.");
  return DomainsOfPoint({domainInfo.first_domain_of_surface(surfaceIndex) + patch}, patchCodimension);
}

DomainsOfPoint domains_of_point_on_feature(const DomainInfo & domainInfo, const int surfaceIndex, const int featureDomain)
{
  STK_ThrowRequireMsg(featureDomain >= 0 && featureDomain < int(domainInfo.num_domains_of_surface(surfaceIndex)),
      "A sharp feature of a faceted surface without its domain, or a corner of a surface sliced by a 2D mesh.");
  const DomainId domain = domainInfo.first_domain_of_surface(surfaceIndex) + featureDomain;
  return DomainsOfPoint({domain}, int(domainInfo.spatial_dimension()) - domainInfo.dimension(domain));
}

}
