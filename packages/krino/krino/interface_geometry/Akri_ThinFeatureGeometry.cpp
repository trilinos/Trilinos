// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_ThinFeatureGeometry.hpp>

#include <Akri_InterfaceGeometry.hpp>
#include <Akri_MeshFacetedSurface.hpp>
#include <Akri_Surface.hpp>
#include <Akri_SurfaceDomains.hpp>

#include <algorithm>
#include <cmath>
#include <functional>

namespace krino {

namespace {

// The faceted surface with domains that answers for the surface's domains, in the domains' dimension (not one sliced
// by a 2D mesh), else nullptr.
const MeshFacetedSurface * faceted_surface_answering(const Surface & surface, const unsigned spatialDim)
{
  const MeshFacetedSurface * faceted = faceted_surface_with_domains(surface, spatialDim);
  return (faceted && faceted->spatial_dimension() == spatialDim) ? faceted : nullptr;
}

int codimension_of_domain(const DomainInfo & domainInfo, const DomainId domain)
{
  return int(domainInfo.spatial_dimension()) - domainInfo.dimension(domain);
}

int local_index_of_domain(const DomainInfo & domainInfo, const DomainId domain)
{
  return domain - domainInfo.first_domain_of_surface(domainInfo.surface(domain));
}

bool is_patch(const DomainInfo & domainInfo, const DomainId domain)
{
  return 1 == codimension_of_domain(domainInfo, domain);
}

// The distance of a location from a domain of a faceted surface, or searchDistance if it is not that near.
CaptureTolerance::DistanceFromGeometry distance_from_faceted_domain(const MeshFacetedSurface & faceted,
    const int localDomain,
    const double searchDistance)
{
  return [&faceted, localDomain, searchDistance](const stk::math::Vector3d & location)
  {
    const auto closest = faceted.closest_point_on_domains(
        location, searchDistance, [localDomain](const int domain) { return domain == localDomain; });
    return closest ? closest->distance : searchDistance;
  };
}

// The distance of a location from a surface, or searchDistance if it is not that near.
CaptureTolerance::DistanceFromGeometry distance_from_surface(const Surface & surface, const double searchDistance)
{
  return [&surface, searchDistance](const stk::math::Vector3d & location)
  { return std::min(searchDistance, std::abs(surface.possibly_truncated_point_signed_distance(location, searchDistance, searchDistance))); };
}

struct NearestGeometry
{
  DomainId domain;
  stk::math::Vector3d closestPoint;
  double distance;
  CaptureTolerance::DistanceFromGeometry distanceFrom;
};

std::optional<NearestGeometry> nearest_geometry_on_surface(const Surface & surface,
    const int surfaceIndex,
    const DomainInfo & domainInfo,
    const std::function<bool(DomainId)> & canTakePoint,
    const stk::math::Vector3d & x,
    const double searchDistance)
{
  const DomainId firstDomain = domainInfo.first_domain_of_surface(surfaceIndex);
  if (const MeshFacetedSurface * faceted = faceted_surface_answering(surface, domainInfo.spatial_dimension()))
  {
    const auto closest = faceted->closest_point_on_domains(
        x, searchDistance, [&](const int localDomain) { return canTakePoint(firstDomain + localDomain); });
    if (!closest) return std::nullopt;
    return NearestGeometry{firstDomain + closest->domain,
        closest->closestPoint,
        closest->distance,
        distance_from_faceted_domain(*faceted, closest->domain, searchDistance)};
  }
  if (faceted_surface_with_domains(surface, domainInfo.spatial_dimension()) || !surface.can_approximate_closest_point_normal())
    return std::nullopt;
  const DomainId patch = domainInfo.domain_of_surface_with_dimension(surfaceIndex, domainInfo.spatial_dimension() - 1);
  if (!canTakePoint(patch)) return std::nullopt;
  const double signedDistance = surface.possibly_truncated_point_signed_distance(x, searchDistance, searchDistance);
  if (!(std::abs(signedDistance) < searchDistance)) return std::nullopt;
  // The closest-point normal points toward the positive side.
  const stk::math::Vector3d closestPoint = x - signedDistance * surface.closest_point_normal(x);
  return NearestGeometry{patch, closestPoint, std::abs(signedDistance), distance_from_surface(surface, searchDistance)};
}

}

std::optional<GeometryOfDomains> geometry_of_point_on_surfaces(const std::vector<const Surface *> & surfaces,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const stk::math::Vector3d & x,
    const double searchDistance)
{
  if (domains.is_empty()) return std::nullopt;
  const DomainId domain = domainInfo.highest_priority_domain(domains);
  if (codimension_of_domain(domainInfo, domain) != domains.get_codimension()) return std::nullopt;
  const Surface & surface = *surfaces.at(domainInfo.surface(domain));

  if (const MeshFacetedSurface * faceted = faceted_surface_answering(surface, domainInfo.spatial_dimension()))
  {
    const int localDomain = local_index_of_domain(domainInfo, domain);
    const auto closest = faceted->closest_point_on_domains(
        x, searchDistance, [localDomain](const int d) { return d == localDomain; });
    if (!closest) return std::nullopt;
    const int codimension = codimension_of_domain(domainInfo, domain);
    const bool isPoint = codimension == int(domainInfo.spatial_dimension());
    const LocalGeometryOfPoint local = isPoint ? LocalGeometryOfPoint::point(x) :
        (codimension == 1) ? LocalGeometryOfPoint::tangent_plane(x, closest->direction) :
                             LocalGeometryOfPoint::tangent_line(x, closest->direction);
    return GeometryOfDomains{domains, local, distance_from_faceted_domain(*faceted, localDomain, searchDistance)};
  }

  if (faceted_surface_with_domains(surface, domainInfo.spatial_dimension()) || !is_patch(domainInfo, domain) ||
      !surface.can_approximate_closest_point_normal())
    return std::nullopt;
  return GeometryOfDomains{domains,
      LocalGeometryOfPoint::tangent_plane(x, surface.closest_point_normal(x)),
      distance_from_surface(surface, searchDistance)};
}

std::optional<GeometryOfDomains> nearest_geometry_with_priority_over(const std::vector<const Surface *> & surfaces,
    const DomainInfo & domainInfo,
    const DomainsOfPoint & pointDomains,
    const stk::math::Vector3d & x,
    const double searchDistance)
{
  if (pointDomains.is_empty()) return std::nullopt;
  const DomainId pointDomain = domainInfo.highest_priority_domain(pointDomains);
  const auto canTakePoint = [&](const DomainId domain)
  {
    return domainInfo.does_have_priority_over(domain, pointDomain) &&
        !do_any_domains_meet(domainInfo, DomainsOfPoint({domain}, codimension_of_domain(domainInfo, domain)), pointDomains);
  };
  return nearest_geometry_of_domains(surfaces, domainInfo, canTakePoint, x, searchDistance);
}

std::optional<GeometryOfDomains> nearest_geometry_of_domains(const std::vector<const Surface *> & surfaces,
    const DomainInfo & domainInfo,
    const std::function<bool(DomainId)> & isIncluded,
    const stk::math::Vector3d & x,
    const double searchDistance)
{
  std::optional<NearestGeometry> nearest;
  for (size_t s = 0; s < surfaces.size(); ++s)
  {
    const auto onSurface = nearest_geometry_on_surface(*surfaces[s], int(s), domainInfo, isIncluded, x, searchDistance);
    if (onSurface &&
        (!nearest || onSurface->distance < nearest->distance ||
            (onSurface->distance == nearest->distance && domainInfo.does_have_priority_over(onSurface->domain, nearest->domain))))
      nearest = onSurface;
  }
  if (!nearest) return std::nullopt;
  return GeometryOfDomains{DomainsOfPoint({nearest->domain}, codimension_of_domain(domainInfo, nearest->domain)),
      LocalGeometryOfPoint::point(nearest->closestPoint),
      nearest->distanceFrom};
}

bool is_point_near_geometry_of_higher_priority(const InterfaceGeometry & geometry,
    const CaptureTolerance & tolerance,
    const DomainsOfPoint & domains,
    const stk::math::Vector3d & x,
    const CaptureStencil & stencil)
{
  if (domains.is_empty()) return false;
  const double searchDistance = tolerance.farthest_distance_near_geometry(stencil);
  const GeometryOfDomains point{
      domains, LocalGeometryOfPoint::point(x), [x](const stk::math::Vector3d & y) { return (y - x).length(); }};
  const ThinFeatureMerge merge = decide_thin_feature_merge(geometry.get_domain_info(),
      tolerance,
      point,
      stencil,
      {},
      {},
      geometry.nearest_geometry_with_priority_over(domains, x, searchDistance));
  return merge.action == ThinFeatureMergeAction::DROP_FOR_NEARBY_GEOMETRY;
}

std::optional<DomainsOfPoint> domains_capturing_node_beside_thin_geometry(const InterfaceGeometry & geometry,
    const stk::math::Vector3d & x,
    const double searchDistance)
{
  const DomainInfo & domainInfo = geometry.get_domain_info();
  const auto nearest = geometry.nearest_geometry_of_domains([](const DomainId) { return true; }, x, searchDistance);
  if (!nearest) return std::nullopt;
  const auto other = geometry.nearest_geometry_of_domains(
      [&](const DomainId domain)
      {
        return !do_any_domains_meet(
            domainInfo, DomainsOfPoint({domain}, codimension_of_domain(domainInfo, domain)), nearest->domains);
      },
      x,
      searchDistance);
  if (!other) return std::nullopt;
  // The gap closes by its width: the other geometry within the distance of the node's closest point on the nearest.
  if (!geometry.nearest_geometry_of_domains(
          [&](const DomainId domain) { return std::ranges::binary_search(other->domains.get_sorted_domains(), domain); },
          nearest->local.location(),
          searchDistance))
    return std::nullopt;

  const auto & nearestDomains = nearest->domains;
  DomainsOfPoint highest = domainInfo.does_have_priority_over(domainInfo.highest_priority_domain(other->domains),
                               domainInfo.highest_priority_domain(nearestDomains)) ?
      other->domains :
      nearestDomains;
  DomainsOfPoint all = merged_domains_of_point(domainInfo, nearestDomains, other->domains);
  while (const auto higher = geometry.nearest_geometry_with_priority_over(highest, x, searchDistance))
  {
    highest = higher->domains;
    all = merged_domains_of_point(domainInfo, all, highest);
  }
  return all;
}

bool can_node_be_on_domains_beside_nearest_geometry(const InterfaceGeometry & geometry,
    const DomainsOfPoint & domains,
    const stk::math::Vector3d & x,
    const double searchDistance)
{
  if (domains.is_empty()) return true;
  const auto nearest = geometry.nearest_geometry_of_domains([](const DomainId) { return true; }, x, searchDistance);
  if (!nearest || do_any_domains_meet(geometry.get_domain_info(), nearest->domains, domains)) return true;
  return geometry
      .nearest_geometry_of_domains(
          [&](const DomainId domain) { return std::ranges::binary_search(domains.get_sorted_domains(), domain); },
          nearest->local.location(),
          searchDistance)
      .has_value();
}

}
