// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_DomainInfo.hpp>

#include <algorithm>
#include <numeric>
#include <utility>

#include <stk_util/util/ReportHandler.hpp>

namespace krino {

DomainInfo DomainInfo::one_domain_of_each_dimension_per_surface(const unsigned spatialDim, const unsigned numSurfaces)
{
  DomainInfoBuilder builder(spatialDim);
  for (unsigned surface = 0; surface < numSurfaces; ++surface)
    builder.add_surface_with_one_domain_of_each_dimension(surface);
  return builder.build();
}

DomainId DomainInfoBuilder::add_domain(const int surface,
    const int dimension,
    const PriorityKey & priorityKey,
    const std::vector<DomainId> & boundedDomains)
{
  const int currentSurface = int(myInfo.num_surfaces()) - 1;
  STK_ThrowRequireMsg(surface == currentSurface || surface == currentSurface + 1,
      "Domains must be added surface by surface, in order; got surface " << surface << " after " << currentSurface);
  STK_ThrowRequire(dimension >= 0 && dimension < int(myInfo.mySpatialDim));
  if (surface == currentSurface + 1)
    myInfo.mySurfaceFirstDomains.push_back(myInfo.mySurfaceFirstDomains.back());
  const DomainId domain = myInfo.mySurfaces.size();

  std::vector<DomainId> bounded;
  for (const DomainId boundedDomain : boundedDomains)
  {
    STK_ThrowRequireMsg(boundedDomain >= myInfo.mySurfaceFirstDomains[surface] && boundedDomain < domain &&
            myInfo.myDimensions[boundedDomain] > dimension,
        "Domain " << domain << " can only bound domains of its surface, added before it, of higher dimension.");
    bounded.push_back(boundedDomain);
    bounded.insert(bounded.end(), myBounded[boundedDomain].begin(), myBounded[boundedDomain].end());
  }
  std::sort(bounded.begin(), bounded.end());
  bounded.erase(std::unique(bounded.begin(), bounded.end()), bounded.end());

  myInfo.mySurfaces.push_back(surface);
  myInfo.myDimensions.push_back(dimension);
  myBounded.push_back(std::move(bounded));
  myPriorityKeys.push_back(priorityKey);
  ++myInfo.mySurfaceFirstDomains.back();
  return domain;
}

void DomainInfoBuilder::add_surface_with_one_domain_of_each_dimension(const int surface)
{
  STK_ThrowRequire(surface == int(myInfo.num_surfaces()));
  const PriorityKey key{{0., 0., 0.}}; // one domain of each dimension: the surface alone orders them
  std::vector<DomainId> higherDomains;
  for (int dimension = int(myInfo.mySpatialDim) - 1; dimension >= 0; --dimension)
    higherDomains.push_back(add_domain(surface, dimension, key, higherDomains));
}

DomainInfo DomainInfoBuilder::build()
{
  DomainInfo info = std::move(myInfo);
  info.myBoundedOffsets.assign(1, 0);
  for (const auto & bounded : myBounded)
  {
    info.myBounded.insert(info.myBounded.end(), bounded.begin(), bounded.end());
    info.myBoundedOffsets.push_back(info.myBounded.size());
  }
  std::vector<std::vector<DomainId>> boundaries(myBounded.size());
  for (DomainId boundary = 0; boundary < DomainId(myBounded.size()); ++boundary)
    for (const DomainId bounded : myBounded[boundary])
      boundaries[bounded].push_back(boundary); // in increasing order of boundary, so sorted
  info.myBoundaryOffsets.assign(1, 0);
  for (const auto & domainBoundaries : boundaries)
  {
    info.myBoundaries.insert(info.myBoundaries.end(), domainBoundaries.begin(), domainBoundaries.end());
    info.myBoundaryOffsets.push_back(info.myBoundaries.size());
  }
  info.assign_priority_ranks(myPriorityKeys);
  myInfo = DomainInfo();
  myInfo.mySpatialDim = info.mySpatialDim;
  myBounded.clear();
  myPriorityKeys.clear();
  return info;
}

void DomainInfo::assign_priority_ranks(const std::vector<PriorityKey> & keys)
{
  STK_ThrowRequire(keys.size() == mySurfaces.size());
  std::vector<DomainId> order(mySurfaces.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
      [&](const DomainId a, const DomainId b)
      {
        if (myDimensions[a] != myDimensions[b]) return myDimensions[a] < myDimensions[b];
        if (mySurfaces[a] != mySurfaces[b]) return mySurfaces[a] < mySurfaces[b];
        if (keys[a] != keys[b]) return keys[a] < keys[b];
        return a < b;
      });
  myPriorityRanks.assign(mySurfaces.size(), 0);
  for (size_t rank = 0; rank < order.size(); ++rank)
    myPriorityRanks[order[rank]] = rank;
}

DomainId DomainInfo::highest_priority_domain(const DomainsOfPoint & domains) const
{
  const auto & sortedDomains = domains.get_sorted_domains();
  STK_ThrowRequire(!sortedDomains.empty());
  return *std::min_element(sortedDomains.begin(), sortedDomains.end(),
      [&](const DomainId a, const DomainId b) { return does_have_priority_over(a, b); });
}

bool DomainInfo::does_bound(const DomainId boundary, const DomainId bounded) const
{
  const auto boundedDomains = bounded_domains(boundary); // sorted
  return std::binary_search(boundedDomains.begin(), boundedDomains.end(), bounded);
}

DomainId DomainInfo::domain_of_surface_with_dimension(const int surface, const int dimension) const
{
  STK_ThrowAssert(dimension >= 0 && dimension < int(mySpatialDim));
  STK_ThrowRequireMsg(num_domains_of_surface(surface) == mySpatialDim,
      "Surface " << surface << " does not have one domain of each dimension, so its domain of dimension " << dimension
                 << " is not defined.");
  const DomainId domain = mySurfaceFirstDomains[surface] + (mySpatialDim - 1 - dimension);
  STK_ThrowAssert(mySurfaces[domain] == surface && myDimensions[domain] == dimension);
  return domain;
}

DomainsOfPoint::DomainsOfPoint(const std::vector<DomainId> & sortedDomains, const int codimension)
    : mySortedDomains(sortedDomains),
      myCodimension(codimension)
{
  STK_ThrowAssert(std::is_sorted(mySortedDomains.begin(), mySortedDomains.end()) &&
      std::adjacent_find(mySortedDomains.begin(), mySortedDomains.end()) == mySortedDomains.end());
}

bool DomainsOfPoint::operator<(const DomainsOfPoint & other) const
{
  if (myCodimension != other.myCodimension) return myCodimension < other.myCodimension;
  return mySortedDomains < other.mySortedDomains;
}

bool do_node_domains_capture_point_domains(const DomainInfo & domainInfo,
    const DomainsOfPoint & nodeDomains,
    const DomainsOfPoint & pointDomains)
{
  if (nodeDomains.get_codimension() < pointDomains.get_codimension()) return false;
  const auto & nodeSorted = nodeDomains.get_sorted_domains();
  for (const DomainId pointDomain : pointDomains.get_sorted_domains())
  {
    const bool isCovered = std::binary_search(nodeSorted.begin(), nodeSorted.end(), pointDomain) ||
        std::any_of(nodeSorted.begin(), nodeSorted.end(),
            [&](const DomainId nodeDomain) { return domainInfo.does_bound(nodeDomain, pointDomain); });
    if (!isCovered) return false;
  }
  return true;
}

bool do_domains_meet(const DomainInfo & domainInfo, const DomainId domain, const DomainId otherDomain)
{
  if (domain == otherDomain) return true;
  if (domainInfo.surface(domain) != domainInfo.surface(otherDomain)) return false;
  if (domainInfo.does_bound(domain, otherDomain) || domainInfo.does_bound(otherDomain, domain)) return true;
  const auto boundaries = domainInfo.boundary_domains(domain);
  const auto otherBoundaries = domainInfo.boundary_domains(otherDomain);
  auto iter = boundaries.begin();
  auto otherIter = otherBoundaries.begin();
  while (iter != boundaries.end() && otherIter != otherBoundaries.end())
  {
    if (*iter == *otherIter) return true;
    if (*iter < *otherIter) ++iter;
    else ++otherIter;
  }
  return false;
}

bool do_any_domains_meet(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const DomainsOfPoint & otherDomains)
{
  for (const DomainId domain : domains.get_sorted_domains())
    for (const DomainId otherDomain : otherDomains.get_sorted_domains())
      if (do_domains_meet(domainInfo, domain, otherDomain))
        return true;
  return false;
}

bool is_on_surface(const DomainInfo & domainInfo, const DomainsOfPoint & domains, const int surface)
{
  const auto & sortedDomains = domains.get_sorted_domains();
  return std::any_of(sortedDomains.begin(), sortedDomains.end(),
      [&](const DomainId domain) { return domainInfo.surface(domain) == surface; });
}

bool is_on_every_surface_of(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const DomainsOfPoint & otherDomains)
{
  for (const DomainId otherDomain : otherDomains.get_sorted_domains())
    if (!is_on_surface(domainInfo, domains, domainInfo.surface(otherDomain)))
      return false;
  return true;
}

static int codimension_of_domain(const DomainInfo & domainInfo, const DomainId domain)
{
  return int(domainInfo.spatial_dimension()) - domainInfo.dimension(domain);
}

int sum_of_codimensions_of_domains(const DomainInfo & domainInfo, const DomainsOfPoint & domains)
{
  int sum = 0;
  for (const DomainId domain : domains.get_sorted_domains())
    sum += codimension_of_domain(domainInfo, domain);
  return sum;
}

static int codimension_of_sorted_domains(const DomainInfo & domainInfo, const std::vector<DomainId> & sortedDomains)
{
  STK_ThrowAssert(!sortedDomains.empty());
  int sum = 0;
  bool areAllOnOneSurface = true;
  for (const DomainId domain : sortedDomains)
  {
    sum += codimension_of_domain(domainInfo, domain);
    areAllOnOneSurface = areAllOnOneSurface && domainInfo.surface(domain) == domainInfo.surface(sortedDomains.front());
  }
  return areAllOnOneSurface ? sum : sum - 1;
}

DomainsOfPoint merged_domains_of_point(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const DomainsOfPoint & otherDomains)
{
  std::vector<DomainId> unionDomains;
  std::set_union(domains.get_sorted_domains().begin(),
      domains.get_sorted_domains().end(),
      otherDomains.get_sorted_domains().begin(),
      otherDomains.get_sorted_domains().end(),
      std::back_inserter(unionDomains));
  if (unionDomains.empty()) return DomainsOfPoint();
  const std::vector<DomainId> allDomains = unionDomains;
  std::erase_if(unionDomains,
      [&](const DomainId domain)
      {
        return std::any_of(allDomains.begin(), allDomains.end(),
            [&](const DomainId other) { return domainInfo.does_bound(other, domain); });
      });
  // Each input's codimension was given by what made it; the node is constrained at least as much as either.
  const int codimension = std::min(std::max(domains.get_codimension(), otherDomains.get_codimension()),
      int(domainInfo.spatial_dimension()));
  return DomainsOfPoint(unionDomains, codimension);
}

std::vector<int> sorted_surfaces_of_domains(const DomainInfo & domainInfo, const DomainsOfPoint & domains)
{
  std::vector<int> surfaces;
  for (const DomainId domain : domains.get_sorted_domains())
    surfaces.push_back(domainInfo.surface(domain));
  std::sort(surfaces.begin(), surfaces.end());
  surfaces.erase(std::unique(surfaces.begin(), surfaces.end()), surfaces.end());
  return surfaces;
}

DomainsOfPoint domains_of_point_from_sorted_surfaces_with_repeats(const DomainInfo & domainInfo,
    const std::vector<int> & sortedSurfacesWithRepeats)
{
  if (sortedSurfacesWithRepeats.empty()) return DomainsOfPoint();
  // Runs of each surface in the sorted input: a surface repeated k times is its domain of codimension k.  Its
  // domains are consecutive by surface, so the domains come out sorted.
  std::vector<DomainId> domains;
  domains.reserve(sortedSurfacesWithRepeats.size());
  const unsigned dim = domainInfo.spatial_dimension();
  for (size_t begin = 0; begin < sortedSurfacesWithRepeats.size();)
  {
    const int surface = sortedSurfacesWithRepeats[begin];
    size_t end = begin + 1;
    while (end < sortedSurfacesWithRepeats.size() && sortedSurfacesWithRepeats[end] == surface) ++end;
    const int repeats = end - begin;
    STK_ThrowRequireMsg(repeats <= int(dim),
        "Surface " << surface << " repeated more than the spatial dimension in sorted domains.");
    domains.push_back(domainInfo.domain_of_surface_with_dimension(surface, dim - repeats));
    begin = end;
  }
  return DomainsOfPoint(domains, codimension_of_sorted_domains(domainInfo, domains));
}

std::vector<int> sorted_surfaces_with_repeats_from_domains_of_point(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains)
{
  // The domains are sorted, and a surface's domains are consecutive, so the surfaces come out sorted.
  std::vector<int> surfaces;
  surfaces.reserve(domains.get_sorted_domains().size() * domainInfo.spatial_dimension());
  for (const DomainId domain : domains.get_sorted_domains())
  {
    const int repeats = domainInfo.spatial_dimension() - domainInfo.dimension(domain);
    surfaces.insert(surfaces.end(), repeats, domainInfo.surface(domain));
  }
  STK_ThrowAssert(std::is_sorted(surfaces.begin(), surfaces.end()));
  return surfaces;
}

}
