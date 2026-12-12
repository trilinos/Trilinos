// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_InterfaceGeometry.hpp>

#include <Akri_InterfaceID.hpp>
#include <stk_util/util/ReportHandler.hpp>

#include <vector>

namespace krino {

DomainsOfPoint ElementCutter::domains_of_interface_crossing(const InterfaceID interface,
    const stk::math::Vector3d & /*globalCoords*/) const
{
  std::vector<int> sortedSurfaces;
  interface.fill_sorted_domains(sortedSurfaces);
  return domains_of_point_from_sorted_surfaces_with_repeats(get_domain_info(), sortedSurfaces);
}

void InterfaceGeometry::prepare_domain_info(const unsigned spatialDim) const
{
  const std::vector<size_t> revisions = domain_revisions();
  if (myDomainInfo && myDomainInfo->spatial_dimension() == spatialDim && myDomainInfoRevisions == revisions) return;
  myDomainInfoRevisions = revisions;
  // Built again the same (as a moving surface's are within a step), the domains keep their object, so that references
  // to them stay valid.
  DomainInfo domainInfo = build_domain_info(spatialDim);
  if (myDomainInfo && *myDomainInfo == domainInfo) return;
  myDomainInfo = std::make_shared<const DomainInfo>(std::move(domainInfo));
}

const DomainInfo & InterfaceGeometry::get_domain_info() const
{
  STK_ThrowRequireMsg(myDomainInfo, "The domains of an interface geometry are used before its prepare steps prepared them.");
  return *myDomainInfo;
}

std::shared_ptr<const DomainInfo> InterfaceGeometry::get_shared_domain_info() const
{
  STK_ThrowRequireMsg(myDomainInfo, "The domains of an interface geometry are used before its prepare steps prepared them.");
  STK_ThrowAssertMsg(myDomainInfoRevisions.size() == get_surface_identifiers().size(),
      "The surfaces of an interface geometry changed after its domains were prepared.");
  return myDomainInfo;
}

}
