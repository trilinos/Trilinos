// @HEADER
// *****************************************************************************
//                           Intrepid2 Package
//
// Copyright 2007 NTESS and the Intrepid2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/** \file   KernelsTests.cpp
    \brief  Unit tests for Intrepid2::Kernels::Serial small-matrix determinant and inverse.
 */

#include "Teuchos_UnitTestHarness.hpp"

#include "Intrepid2_Kernels.hpp"
#include "Intrepid2_TestUtils.hpp"

#ifdef HAVE_INTREPID2_SACADO
#include "Sacado.hpp"
#endif

#include <Kokkos_Core.hpp>
#include <cmath>

namespace
{
  using namespace Intrepid2;

  template<typename Scalar>
  void testSmallMatrixDetAndInv(Scalar tol, Teuchos::FancyOStream &out, bool &success)
  {
    using HostDev = Kokkos::Device<Kokkos::Serial, Kokkos::HostSpace>;

    // 1x1
    {
      Kokkos::View<Scalar[1][1], HostDev> mat("m1"), inv("i1");
      mat(0, 0) = Scalar(2.5);
      const Scalar det = Kernels::Serial::determinant(mat);
      Kernels::Serial::inverse(inv, mat);
      TEST_FLOATING_EQUALITY(det, Scalar(2.5), tol);
      TEST_FLOATING_EQUALITY(mat(0, 0) * inv(0, 0), Scalar(1.0), tol);
    }

    // 2x2 asymmetric
    {
      Kokkos::View<Scalar[2][2], HostDev> mat("m2"), inv("i2");
      mat(0, 0) = Scalar(3.2);  mat(0, 1) = Scalar(-0.7);
      mat(1, 0) = Scalar(0.5);  mat(1, 1) = Scalar(-2.8);
      const Scalar det = Kernels::Serial::determinant(mat);
      Kernels::Serial::inverse(inv, mat);
      const Scalar invDet = Kernels::Serial::determinant(inv);
      const Scalar expectedDet = Scalar(3.2) * Scalar(-2.8) - Scalar(-0.7) * Scalar(0.5);
      TEST_FLOATING_EQUALITY(det, expectedDet, tol);
      TEST_FLOATING_EQUALITY(det * invDet, Scalar(1.0), tol);
      for (int r = 0; r < 2; ++r) {
        for (int c = 0; c < 2; ++c) {
          Scalar prod = Scalar(0);
          for (int k = 0; k < 2; ++k) prod += mat(r, k) * inv(k, c);
          TEST_COMPARE(std::abs(prod - (r == c ? Scalar(1) : Scalar(0))), <=, tol);
        }
      }
    }

    // 3x3 asymmetric exercising all 9 cofactors
    {
      Kokkos::View<Scalar[3][3], HostDev> mat("m3"), inv("i3");
      mat(0, 0) = Scalar(2.7);  mat(0, 1) = Scalar(-0.4); mat(0, 2) = Scalar(0.6);
      mat(1, 0) = Scalar(0.35); mat(1, 1) = Scalar(-3.1); mat(1, 2) = Scalar(0.5);
      mat(2, 0) = Scalar(-0.2); mat(2, 1) = Scalar(0.45); mat(2, 2) = Scalar(2.9);

      const Scalar det = Kernels::Serial::determinant(mat);
      Kernels::Serial::inverse(inv, mat);
      const Scalar invDet = Kernels::Serial::determinant(inv);

      const Scalar refDet =
          mat(0,0)*mat(1,1)*mat(2,2) + mat(1,0)*mat(2,1)*mat(0,2) + mat(2,0)*mat(0,1)*mat(1,2)
        - mat(2,0)*mat(1,1)*mat(0,2) - mat(0,0)*mat(2,1)*mat(1,2) - mat(1,0)*mat(0,1)*mat(2,2);
      TEST_FLOATING_EQUALITY(det, refDet, tol);
      TEST_FLOATING_EQUALITY(det * invDet, Scalar(1.0), tol);

      for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
          Scalar prod = Scalar(0);
          for (int k = 0; k < 3; ++k) prod += mat(r, k) * inv(k, c);
          TEST_COMPARE(std::abs(prod - (r == c ? Scalar(1) : Scalar(0))), <=, tol);
        }
      }
    }
  }

  TEUCHOS_UNIT_TEST( Kernels, SerialDetAndInvDouble )
  {
    testSmallMatrixDetAndInv<double>(1.0e-13, out, success);
  }

  TEUCHOS_UNIT_TEST( Kernels, SerialDetAndInvFloat )
  {
    testSmallMatrixDetAndInv<float>(1.0e-5f, out, success);
  }

#ifdef HAVE_INTREPID2_SACADO
  TEUCHOS_UNIT_TEST( Kernels, SerialDetAndInvSFad )
  {
    using FadT = Sacado::Fad::SFad<double, 4>;
    using HostDev = Kokkos::Device<Kokkos::Serial, Kokkos::HostSpace>;
    const double tol = 1.0e-13;
    constexpr int fadSize = 4 + 1;

    Kokkos::View<FadT**, HostDev> mat("fadMat3", 3, 3, fadSize);
    Kokkos::View<FadT**, HostDev> inv("fadInv3", 3, 3, fadSize);
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        FadT entry(4, (r == c ? 3.0 + 0.5 * r : 0.25 * (r + 1) - 0.15 * (c + 1)));
        for (int d = 0; d < 4; ++d) entry.fastAccessDx(d) = 0.04 * (r * 3 + c + d + 1);
        mat(r, c) = entry;
      }
    }
    const FadT det = Kernels::Serial::determinant(mat);
    Kernels::Serial::inverse(inv, mat);
    const FadT invDet = Kernels::Serial::determinant(inv);
    const FadT detProd = det * invDet;
    TEST_COMPARE(std::abs(detProd.val() - 1.0), <=, tol);
    for (int d = 0; d < 4; ++d) {
      TEST_COMPARE(std::abs(detProd.dx(d)), <=, tol);
    }
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        FadT prod(4, 0.0);
        for (int k = 0; k < 3; ++k) prod += mat(r, k) * inv(k, c);
        TEST_COMPARE(std::abs(prod.val() - (r == c ? 1.0 : 0.0)), <=, tol);
        for (int d = 0; d < 4; ++d) {
          TEST_COMPARE(std::abs(prod.dx(d)), <=, tol);
        }
      }
    }
  }
#endif
} // namespace
