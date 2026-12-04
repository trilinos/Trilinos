// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef KRINO_KRINO_UNIT_TEST_UTILS_AKRI_UNIT_DOMAINSOFPOINT_HPP_
#define KRINO_KRINO_UNIT_TEST_UTILS_AKRI_UNIT_DOMAINSOFPOINT_HPP_

#include <vector>

#include <Akri_DomainInfo.hpp>
#include <Akri_Intersection_Points.hpp>

namespace krino {

// The domains of up to 8 surfaces in 3D, one of each dimension per surface, for tests without a geometry.
inline const DomainInfo & test_domain_info_3d()
{
  static const DomainInfo info = DomainInfo::one_domain_of_each_dimension_per_surface(3, 8);
  return info;
}

// An intersection point with the domains given as the sorted surfaces with repeats ({0}, {0,0}, {0,1}, ...).
inline IntersectionPoint test_intersection_point(const bool owned,
    const std::vector<stk::mesh::Entity> & nodes,
    const std::vector<double> & weights,
    const std::vector<int> & sortedSurfacesWithRepeats,
    const DomainInfo & domainInfo = test_domain_info_3d())
{
  return IntersectionPoint(owned, nodes, weights, domains_of_point_from_sorted_surfaces_with_repeats(domainInfo, sortedSurfacesWithRepeats));
}

// The domains of the point as the sorted surfaces with repeats.
inline std::vector<int> test_sorted_surfaces(const IntersectionPoint & point, const DomainInfo & domainInfo = test_domain_info_3d())
{
  return sorted_surfaces_with_repeats_from_domains_of_point(domainInfo, point.get_domains());
}

}

#endif /* KRINO_KRINO_UNIT_TEST_UTILS_AKRI_UNIT_DOMAINSOFPOINT_HPP_ */
