// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_DOMAINS_AKRI_DOMAININFO_HPP_
#define KRINO_KRINO_DOMAINS_AKRI_DOMAININFO_HPP_

#include <array>
#include <span>
#include <vector>

namespace krino {

class DomainsOfPoint;
class DomainInfoBuilder;

// A domain is one patch, curve or corner of one surface (an analytic or faceted surface, a level set, or the boundary
// of a phase), registered up front.  A patch is a connected piece of a surface between its curves (in 2D, between its
// corners).  What an intersection point or a node is on is the set of domains it is on, with
// its codimension (DomainsOfPoint).
using DomainId = int;

// The domains of the surfaces: for each, its surface, its dimension, and the domains of the same surface it bounds (a
// corner bounds the curves and patches at it, a curve the patches at it).  It is the same on every processor, since
// domains are communicated and ordered as ints.
class DomainInfo
{
public:
  // Each surface as one domain of each dimension below the spatial dimension (in 3D, a patch, a curve and a corner;
  // in 2D, a patch and a corner), each lower one bounding the higher ones: the domains of today's sorted domains, where
  // a surface repeated k times is its domain of codimension k.
  static DomainInfo one_domain_of_each_dimension_per_surface(const unsigned spatialDim, const unsigned numSurfaces);

  unsigned spatial_dimension() const { return mySpatialDim; }
  size_t num_domains() const { return mySurfaces.size(); }
  int surface(const DomainId domain) const { return mySurfaces[domain]; }
  int dimension(const DomainId domain) const { return myDimensions[domain]; }
  // The domains of the same surface that this one bounds.
  std::span<const DomainId> bounded_domains(const DomainId domain) const
  {
    return {myBounded.data() + myBoundedOffsets[domain], myBounded.data() + myBoundedOffsets[domain + 1]};
  }
  bool does_bound(const DomainId boundary, const DomainId bounded) const;
  // The domains of the same surface that bound this one (the inverse of bounded_domains), sorted.
  std::span<const DomainId> boundary_domains(const DomainId domain) const
  {
    return {myBoundaries.data() + myBoundaryOffsets[domain], myBoundaries.data() + myBoundaryOffsets[domain + 1]};
  }
  // The domains of a surface are consecutive.
  size_t num_surfaces() const { return mySurfaceFirstDomains.size() - 1; }
  DomainId first_domain_of_surface(const int surface) const { return mySurfaceFirstDomains[surface]; }
  size_t num_domains_of_surface(const int surface) const
  {
    return mySurfaceFirstDomains[surface + 1] - mySurfaceFirstDomains[surface];
  }
  // The domain of the surface with this dimension, for surfaces with one of each dimension (throws for others).
  DomainId domain_of_surface_with_dimension(const int surface, const int dimension) const;

  // Priority, for choosing between geometry, such as which of two close domains a point goes to: a lower rank has
  // priority.  The ranks order the domains by dimension (corners, then curves, then patches), then by surface, then by
  // the priority key given for each domain within its surface (DomainInfoBuilder), then by DomainId, so they are the
  // same on every processor.  Keys of different surfaces (say coordinates and surface indices) are never compared.
  int priority_rank(const DomainId domain) const { return myPriorityRanks[domain]; }
  bool does_have_priority_over(const DomainId domain, const DomainId otherDomain) const
  {
    return myPriorityRanks[domain] < myPriorityRanks[otherDomain];
  }
  // The domain of the point with the most priority; requires a point on some domain.
  DomainId highest_priority_domain(const DomainsOfPoint & domains) const;

  bool operator==(const DomainInfo & other) const = default;

private:
  friend class DomainInfoBuilder;
  using PriorityKey = std::array<double, 3>;
  void assign_priority_ranks(const std::vector<PriorityKey> & keys);

  unsigned mySpatialDim{0};
  std::vector<DomainId> mySurfaceFirstDomains{0};
  std::vector<int> mySurfaces;
  std::vector<int> myDimensions;
  std::vector<size_t> myBoundedOffsets;
  std::vector<DomainId> myBounded;
  std::vector<size_t> myBoundaryOffsets;
  std::vector<DomainId> myBoundaries;
  std::vector<int> myPriorityRanks;
};

// Builds a DomainInfo surface by surface, in surface order (0, 1, ...), each surface's domains from the highest
// dimension down, so that what a domain bounds is added before it.  The domains must be added in the same order on
// every processor (for example by their priority keys), so that the DomainIds are the same everywhere.
class DomainInfoBuilder
{
public:
  using PriorityKey = std::array<double, 3>;

  explicit DomainInfoBuilder(const unsigned spatialDim) { myInfo.mySpatialDim = spatialDim; }
  unsigned spatial_dimension() const { return myInfo.mySpatialDim; }

  // Adds a domain of the surface, the current one or the next, with this dimension and priority key (such as its
  // lowest vertex coordinates), bounding these domains of the surface already added, which have higher dimension.
  // It also bounds what those bound: a corner given its curves bounds their patches too.
  DomainId add_domain(const int surface,
      const int dimension,
      const PriorityKey & priorityKey,
      const std::vector<DomainId> & boundedDomains);

  // Adds the next surface as one domain of each dimension, each lower one bounding the higher ones.
  void add_surface_with_one_domain_of_each_dimension(const int surface);

  DomainInfo build();

private:
  DomainInfo myInfo;
  std::vector<std::vector<DomainId>> myBounded;
  std::vector<PriorityKey> myPriorityKeys;
};

// What an intersection point or a node is on: the sorted domains, and the codimension (how many independent
// constraints locate it).  The codimension is given by what made the point, since it cannot be found from the
// domains: the coincident patches of two mating surfaces are one constraint, two surfaces crossing are two.
class DomainsOfPoint
{
public:
  DomainsOfPoint() = default;
  DomainsOfPoint(const std::vector<DomainId> & sortedDomains, const int codimension);

  const std::vector<DomainId> & get_sorted_domains() const { return mySortedDomains; }
  int get_codimension() const { return myCodimension; }
  bool is_empty() const { return mySortedDomains.empty(); }

  bool operator==(const DomainsOfPoint & other) const = default;
  bool operator<(const DomainsOfPoint & other) const;

private:
  std::vector<DomainId> mySortedDomains;
  int myCodimension{0};
};

// Whether a node on these domains captures a point on those: its codimension is at least the point's, and each
// domain of the point is one of the node's or is bounded by one of them.
bool do_node_domains_capture_point_domains(const DomainInfo & domainInfo,
    const DomainsOfPoint & nodeDomains,
    const DomainsOfPoint & pointDomains);

// Whether two domains meet in the topology of their surface: they are the same, one bounds the other, or a third bounds
// both (two patches at a curve or a corner, a curve and a patch at its corner).  Domains of different surfaces never
// meet: how close they are is geometry, not topology.  Domains that meet are close near where they meet by
// construction, so the rules for thin features leave them to the rules for sharp features.
bool do_domains_meet(const DomainInfo & domainInfo, const DomainId domain, const DomainId otherDomain);

// Whether a domain of one point meets a domain of the other (do_domains_meet).
bool do_any_domains_meet(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const DomainsOfPoint & otherDomains);

// Whether one of the domains is of the surface.
bool is_on_surface(const DomainInfo & domainInfo, const DomainsOfPoint & domains, const int surface);

// Whether the domains are on every surface that the other domains are on, whatever the domains of each surface: the
// weaker capture rule used where a node on a surface counts as on its sharp features.
bool is_on_every_surface_of(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const DomainsOfPoint & otherDomains);

// The sum of the codimensions of the domains: the number of constraints of the point counted surface by surface.
int sum_of_codimensions_of_domains(const DomainInfo & domainInfo, const DomainsOfPoint & domains);

// The domains of a node on both: their union, without the domains bounded by another of it.  The codimension is the
// larger of the two, at most the spatial dimension: what made each point gave its codimension, and the domains alone
// cannot tell two crossing surfaces (more constraints) from two coincident ones (the same).
DomainsOfPoint merged_domains_of_point(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains,
    const DomainsOfPoint & otherDomains);

// The surfaces of the domains, sorted and unique.
std::vector<int> sorted_surfaces_of_domains(const DomainInfo & domainInfo, const DomainsOfPoint & domains);

// For surfaces with one domain of each dimension, whose points are found as the sorted surfaces that meet there,
// with repeats ({0}, {0,0}, {0,0,0}, {0,1}, {0,0,1}, ...): a surface repeated k times is its domain of codimension k,
// and the codimension is the sum of those, less one for several surfaces.
DomainsOfPoint domains_of_point_from_sorted_surfaces_with_repeats(const DomainInfo & domainInfo,
    const std::vector<int> & sortedSurfacesWithRepeats);
// The inverse, for tests written with the sorted surfaces with repeats.
std::vector<int> sorted_surfaces_with_repeats_from_domains_of_point(const DomainInfo & domainInfo,
    const DomainsOfPoint & domains);

}

#endif /* KRINO_KRINO_DOMAINS_AKRI_DOMAININFO_HPP_ */
