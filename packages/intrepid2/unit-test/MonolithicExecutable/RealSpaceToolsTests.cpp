// @HEADER
// *****************************************************************************
//                           Intrepid2 Package
//
// Copyright 2007 NTESS and the Intrepid2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/** \file   RealSpaceToolsTests.cpp
    \brief  Tests against the RealSpaceTools class.
    \author Nathan V. Roberts.
 */

#include "Teuchos_UnitTestHarness.hpp"

#include "Intrepid2_RealSpaceTools.hpp"
#include "Intrepid2_TestUtils.hpp"

#ifdef HAVE_INTREPID2_SACADO
#include "Sacado.hpp"
#endif

#include <Kokkos_Core.hpp>

namespace
{
  using namespace Intrepid2;

  template <ordinal_type D>
  KOKKOS_INLINE_FUNCTION
  double diagonalDeterminant()
  {
    typedef Kokkos::DynRankView<double, Kokkos::MemoryUnmanaged> jac_type;
        
    double jac[D*D];
    jac_type jac_view(jac,D,D);

    for (int d1=0; d1<D; d1++)
      for (int d2=0; d2<D; d2++)
        jac_view(d1,d2) = (d1 == d2) ? 2.0 : 0.0;
    
    double det=Intrepid2::RealSpaceTools<>::Serial::det<D,jac_type>(jac_view);
    return det;
  }

  KOKKOS_INLINE_FUNCTION
  double diagonalDeterminant(const Kokkos::DynRankView<double,DefaultTestDeviceType> &jac_view)
  {
    auto dim = jac_view.extent_int(0);
    typedef Kokkos::DynRankView<double,DefaultTestDeviceType> jac_type;
    
    for (int d1=0; d1<dim; d1++)
      for (int d2=0; d2<dim; d2++)
        jac_view(d1,d2) = (d1 == d2) ? 2.0 : 0.0;
    
    double det=Intrepid2::RealSpaceTools<>::Serial::det<jac_type>(jac_view);
    return det;
  }

  template<int D>
  double getDiagonalDeterminant()
  {
    using ExecSpace = DefaultTestDeviceType::execution_space;
    Kokkos::DynRankView<double,DefaultTestDeviceType> detView("detView",1);
    
    Kokkos::RangePolicy<ExecSpace> policy(ExecSpace(), 0, 1);
    Kokkos::parallel_for("determinant invocation", policy,
    KOKKOS_LAMBDA(int) {
      detView(0) = diagonalDeterminant<D>();
    });
    auto detViewHost = getHostCopy(detView);
    return detViewHost(0);
  }

  double getDiagonalDeterminant(int dim)
  {
    using ExecSpace = DefaultTestDeviceType::execution_space;
    
    Kokkos::DynRankView<double,DefaultTestDeviceType> detView("detView",1);
    Kokkos::DynRankView<double,DefaultTestDeviceType> jacView("jacView",dim,dim);
    
    Kokkos::RangePolicy<ExecSpace> policy(ExecSpace(), 0, 1);
    
    Kokkos::parallel_for("determinant invocation", policy,
    KOKKOS_LAMBDA(int) {
      detView(0) = diagonalDeterminant(jacView);
    });
    auto detViewHost = getHostCopy(detView);
    return detViewHost(0);
  }

  template<int D>
  void testDiagonalDeterminant(Teuchos::FancyOStream &out, bool &success)
  {
    double relTol = 1.e-14;
    double expectedDeterminant = 1.0;
    for (int d=0; d<D; d++)
    {
      expectedDeterminant *= 2.0;
    }
    
    double det = getDiagonalDeterminant(D);
    TEST_FLOATING_EQUALITY(expectedDeterminant, det, relTol);
    
    det = getDiagonalDeterminant<D>();
    TEST_FLOATING_EQUALITY(expectedDeterminant, det, relTol);
  }

  template<int D>
  std::vector<std::vector<double>> getDiagonalInverse(double value)
  {
    using ViewType = Kokkos::DynRankView<double,DefaultTestDeviceType>;
    
    const int numPoints = 1;
    
    ViewType invView("invView",numPoints,D,D);
    ViewType matView("matView",numPoints,D,D);
    
    auto matViewHost = getHostCopy(matView);
    
    const int pointOrdinal=0;
    for (int d1=0; d1<D; d1++)
    {
      for (int d2=0; d2<D; d2++)
      {
        matViewHost(pointOrdinal,d1,d2) = (d1 == d2) ? value : 0.0;
      }
    }
    Kokkos::deep_copy(matView,matViewHost);
    
    Intrepid2::RealSpaceTools<DefaultTestDeviceType>::inverse<D,ViewType,ViewType>(invView,matView);
    
    auto invViewHost = getHostCopy(invView);
    std::vector<std::vector<double>> inverse;
    for (int d1=0; d1<D; d1++)
    {
      inverse.push_back(std::vector<double>());
      for (int d2=0; d2<D; d2++)
      {
        inverse[d1].push_back(invViewHost(pointOrdinal,d1,d2));
      }
    }
    return inverse;
  }

  std::vector<std::vector<double>> getDiagonalInverse(int dim, double value)
  {
    using ViewType = Kokkos::DynRankView<double,DefaultTestDeviceType>;
    
    const int numPoints = 1;
    
    ViewType invView("invView",numPoints,dim,dim);
    ViewType matView("matView",numPoints,dim,dim);
    
    auto matViewHost = getHostCopy(matView);
    
    const int pointOrdinal=0;
    for (int d1=0; d1<dim; d1++)
    {
      for (int d2=0; d2<dim; d2++)
      {
        matViewHost(pointOrdinal,d1,d2) = (d1 == d2) ? value : 0.0;
      }
    }
    Kokkos::deep_copy(matView,matViewHost);
    
    Intrepid2::RealSpaceTools<DefaultTestDeviceType>::inverse<ViewType,ViewType>(invView,matView);
    
    auto invViewHost = getHostCopy(invView);
    std::vector<std::vector<double>> inverse;
    for (int d1=0; d1<dim; d1++)
    {
      inverse.push_back(std::vector<double>());
      for (int d2=0; d2<dim; d2++)
      {
        inverse[d1].push_back(invViewHost(pointOrdinal,d1,d2));
      }
    }
    return inverse;
  }

  template<int D>
  void testDiagonalInverse(Teuchos::FancyOStream &out, bool &success)
  {
    double relTol = 1.e-14;
    const double val = 2.0;
    
    auto inv = getDiagonalInverse(D, val);
    for (int d1=0; d1<D; d1++)
    {
      for (int d2=0; d2<D; d2++)
      {
        double expectedInverseVal = (d1==d2) ? 1./val : 0.0;
        TEST_FLOATING_EQUALITY(expectedInverseVal, inv[d1][d2], relTol);
      }
    }
    
    inv = getDiagonalInverse<D>(val);
    for (int d1=0; d1<D; d1++)
    {
      for (int d2=0; d2<D; d2++)
      {
        double expectedInverseVal = (d1==d2) ? 1./val : 0.0;
        TEST_FLOATING_EQUALITY(expectedInverseVal, inv[d1][d2], relTol);
      }
    }
  }

  TEUCHOS_UNIT_TEST( RealSpaceTools, Det1D )
  {
    const int DIMENSION = 1;
    testDiagonalDeterminant<DIMENSION>(out, success);
  }

  TEUCHOS_UNIT_TEST( RealSpaceTools, Det2D )
  {
    const int DIMENSION = 2;
    testDiagonalDeterminant<DIMENSION>(out, success);
  }

  TEUCHOS_UNIT_TEST( RealSpaceTools, Det3D )
  {
    const int DIMENSION = 3;
    testDiagonalDeterminant<DIMENSION>(out, success);
  }

  TEUCHOS_UNIT_TEST( RealSpaceTools, Inv1D )
  {
    const int DIMENSION = 1;
    testDiagonalInverse<DIMENSION>(out, success);
  }

  TEUCHOS_UNIT_TEST( RealSpaceTools, Inv2D )
  {
    const int DIMENSION = 2;
    testDiagonalInverse<DIMENSION>(out, success);
  }

  TEUCHOS_UNIT_TEST( RealSpaceTools, Inv3D )
  {
    const int DIMENSION = 3;
    testDiagonalInverse<DIMENSION>(out, success);
  }

  TEUCHOS_UNIT_TEST( RealSpaceTools, NonDiagonalDetAndInverse )
  {
    using ViewType = Kokkos::DynRankView<double,DefaultTestDeviceType>;
    const double tol = 1.0e-13;

    // 2D rank-3 asymmetric matrices
    {
      const int numPts = 4;
      ViewType mats("mats2d", numPts, 2, 2);
      ViewType invs("invs2d", numPts, 2, 2);
      ViewType dets("dets2d", numPts);
      ViewType invDets("invDets2d", numPts);
      auto matsH = Kokkos::create_mirror_view(Kokkos::HostSpace(), mats);
      for (int p = 0; p < numPts; ++p) {
        const double s = 1.0 + 0.3 * p;
        matsH(p, 0, 0) =  2.5 * s; matsH(p, 0, 1) = -0.7 + 0.1 * p;
        matsH(p, 1, 0) =  0.4 - 0.2 * p; matsH(p, 1, 1) = -3.1 * s;
      }
      Kokkos::deep_copy(mats, matsH);

      RealSpaceTools<DefaultTestDeviceType>::det(dets, mats);
      RealSpaceTools<DefaultTestDeviceType>::inverse(invs, mats);
      RealSpaceTools<DefaultTestDeviceType>::det(invDets, invs);

      auto invsH = getHostCopy(invs);
      auto detsH = getHostCopy(dets);
      auto invDetsH = getHostCopy(invDets);
      for (int p = 0; p < numPts; ++p) {
        const double expectedDet = matsH(p,0,0)*matsH(p,1,1) - matsH(p,0,1)*matsH(p,1,0);
        TEST_FLOATING_EQUALITY(detsH(p), expectedDet, tol);
        TEST_FLOATING_EQUALITY(detsH(p) * invDetsH(p), 1.0, tol);
        for (int r = 0; r < 2; ++r) {
          for (int c = 0; c < 2; ++c) {
            double prod = 0.0;
            for (int k = 0; k < 2; ++k) prod += matsH(p, r, k) * invsH(p, k, c);
            TEST_COMPARE(std::abs(prod - (r == c ? 1.0 : 0.0)), <=, tol);
          }
        }
      }
    }

    // 3D rank-4 asymmetric matrices (C, P, 3, 3) exercising all off-diagonal cofactors
    {
      const int C = 3, P = 4;
      ViewType mats("mats3d", C, P, 3, 3);
      ViewType invs("invs3d", C, P, 3, 3);
      ViewType dets("dets3d", C, P);
      ViewType invDets("invDets3d", C, P);
      auto matsH = Kokkos::create_mirror_view(Kokkos::HostSpace(), mats);
      for (int cl = 0; cl < C; ++cl) {
        for (int pt = 0; pt < P; ++pt) {
          const double a = 2.0 + 0.4 * cl;
          const double b = -0.3 + 0.17 * pt;
          const double c = 0.5 - 0.11 * cl;
          matsH(cl, pt, 0, 0) =  a;       matsH(cl, pt, 0, 1) =  b;       matsH(cl, pt, 0, 2) =  c;
          matsH(cl, pt, 1, 0) = -0.6 + c; matsH(cl, pt, 1, 1) = -3.2 - b; matsH(cl, pt, 1, 2) =  0.25 * a;
          matsH(cl, pt, 2, 0) =  0.35;    matsH(cl, pt, 2, 1) = -0.45;    matsH(cl, pt, 2, 2) =  2.7 + 0.2 * pt;
        }
      }
      Kokkos::deep_copy(mats, matsH);

      RealSpaceTools<DefaultTestDeviceType>::det(dets, mats);
      RealSpaceTools<DefaultTestDeviceType>::inverse(invs, mats);
      RealSpaceTools<DefaultTestDeviceType>::det(invDets, invs);

      auto invsH = getHostCopy(invs);
      auto detsH = getHostCopy(dets);
      auto invDetsH = getHostCopy(invDets);
      for (int cl = 0; cl < C; ++cl) {
        for (int pt = 0; pt < P; ++pt) {
          TEST_FLOATING_EQUALITY(detsH(cl, pt) * invDetsH(cl, pt), 1.0, tol);
          for (int r = 0; r < 3; ++r) {
            for (int col = 0; col < 3; ++col) {
              double prod = 0.0;
              for (int k = 0; k < 3; ++k) prod += matsH(cl, pt, r, k) * invsH(cl, pt, k, col);
              TEST_COMPARE(std::abs(prod - (r == col ? 1.0 : 0.0)), <=, tol);
            }
          }
        }
      }
    }

#ifdef HAVE_INTREPID2_SACADO
    // Verify derivative consistency d(J * J^-1)/dx == 0 with SFad<double, 4>
    {
      using FadT = Sacado::Fad::SFad<double, 4>;
      using HostDev = Kokkos::Device<Kokkos::Serial, Kokkos::HostSpace>;
      constexpr int fadSize = 4 + 1;
      Kokkos::DynRankView<FadT, HostDev> mats("fadMats3d", 2, 3, 3, fadSize);
      Kokkos::DynRankView<FadT, HostDev> invs("fadInvs3d", 2, 3, 3, fadSize);
      Kokkos::DynRankView<FadT, HostDev> dets("fadDets3d", 2, fadSize);
      for (int p = 0; p < 2; ++p) {
        for (int r = 0; r < 3; ++r) {
          for (int c = 0; c < 3; ++c) {
            FadT entry(4, (r == c ? (3.0 + p) : (0.2 * (r + 1) - 0.15 * (c + 1))));
            for (int d = 0; d < 4; ++d) entry.fastAccessDx(d) = 0.05 * (r * 3 + c + d + 1);
            mats(p, r, c) = entry;
          }
        }
      }
      RealSpaceTools<HostDev>::det(dets, mats);
      RealSpaceTools<HostDev>::inverse(invs, mats);
      for (int p = 0; p < 2; ++p) {
        for (int r = 0; r < 3; ++r) {
          for (int c = 0; c < 3; ++c) {
            FadT prod(4, 0.0);
            for (int k = 0; k < 3; ++k) prod += mats(p, r, k) * invs(p, k, c);
            TEST_COMPARE(std::abs(prod.val() - (r == c ? 1.0 : 0.0)), <=, tol);
            for (int d = 0; d < 4; ++d) {
              TEST_COMPARE(std::abs(prod.dx(d)), <=, tol);
            }
          }
        }
      }
    }
#endif
  }
} // namespace
