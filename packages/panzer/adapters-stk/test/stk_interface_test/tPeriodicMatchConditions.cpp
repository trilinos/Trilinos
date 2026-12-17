// @HEADER
// *****************************************************************************
//           Panzer: A partial differential equation assembly
//       engine for strongly coupled complex multiphysics systems
//
// Copyright 2011 NTESS and the Panzer contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_ConfigDefs.hpp>
#include <Teuchos_UnitTestHarness.hpp>
#include "Teuchos_Tuple.hpp"

#include "Panzer_STK_PeriodicBC_MatchConditions.hpp"

#include <string>
#include <vector>

namespace {

  // Build a point whose two in-plane coordinates are (u,v) and whose
  // normal coordinate is w, for the plane spanned by index0 and index1.
  Teuchos::Tuple<double,3> planePoint(int index0, int index1,
                                      double u, double v, double w)
  {
    Teuchos::Tuple<double,3> p;
    p[index0] = u;
    p[index1] = v;
    p[3-index0-index1] = w;
    return p;
  }

}

// The "relative" option scales the tolerance by the distance between
// the two points in the plane normal direction (the domain length).
TEUCHOS_UNIT_TEST(PeriodicMatchConditions, PlaneMatcher_relative)
{
  using panzer_stk::PlaneMatcher;

  const int planes[3][2] = {{0,1},{1,2},{0,2}};

  for (const auto & plane : planes) {
    const int i0 = plane[0];
    const int i1 = plane[1];
    out << "Plane (" << i0 << "," << i1 << ")" << std::endl;

    // Small domain: relative tolerance must tighten the match
    {
      const double L = 1.0e-6;
      const double offset = 1.0e-9;
      const auto a  = planePoint(i0,i1,0.25e-6,0.5e-6,0.0);
      const auto b  = planePoint(i0,i1,0.25e-6,0.5e-6,L);
      const auto bu = planePoint(i0,i1,0.25e-6+offset,0.5e-6,L);
      const auto bv = planePoint(i0,i1,0.25e-6,0.5e-6+offset,L);

      std::vector<std::string> params{"1e-6"};
      PlaneMatcher absolute(i0,i1,params);
      TEST_ASSERT(absolute(a,b));
      TEST_ASSERT(absolute(a,bu));
      TEST_ASSERT(absolute(a,bv));

      // effective tolerance is 1e-6*L = 1e-12 < offset
      params.push_back("relative");
      PlaneMatcher relative(i0,i1,params);
      TEST_ASSERT(relative(a,b));
      TEST_ASSERT(!relative(a,bu));
      TEST_ASSERT(!relative(a,bv));
    }

    // Large domain: relative tolerance must loosen the match
    {
      const double L = 1.0e3;
      const double offset = 1.0e-6;
      const auto a  = planePoint(i0,i1,250.0,500.0,0.0);
      const auto bu = planePoint(i0,i1,250.0+offset,500.0,L);
      const auto bv = planePoint(i0,i1,250.0,500.0+offset,L);

      std::vector<std::string> params{"1e-8"};
      PlaneMatcher absolute(i0,i1,params);
      TEST_ASSERT(!absolute(a,bu));
      TEST_ASSERT(!absolute(a,bv));

      // effective tolerance is 1e-8*L = 1e-5 > offset
      params.push_back("relative");
      PlaneMatcher relative(i0,i1,params);
      TEST_ASSERT(relative(a,bu));
      TEST_ASSERT(relative(a,bv));
    }
  }
}
