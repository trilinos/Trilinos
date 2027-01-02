// @HEADER
// *****************************************************************************
//                           Sacado Package
//
// Copyright 2006 NTESS and the Sacado contributors.
// SPDX-License-Identifier: LGPL-2.1-or-later
// *****************************************************************************
// @HEADER

#include "Teuchos_UnitTestHarness.hpp"
#include "Teuchos_UnitTestRepository.hpp"
#include "Teuchos_GlobalMPISession.hpp"

#include "Sacado_No_Kokkos.hpp"
#include "Sacado_Fad_DVFad.hpp"
#include "Sacado_Fad_ViewFad.hpp"

#include <cmath>
#include <vector>

namespace {

// Minimal scalar wrapper to count std::exp evaluations via ADL.
struct TrackedDouble {
  double v;
  static int exp_calls;

  TrackedDouble() : v(0.0) {}
  TrackedDouble(double x) : v(x) {}

  TrackedDouble operator+(const TrackedDouble& o) const { return TrackedDouble(v + o.v); }
  TrackedDouble operator*(const TrackedDouble& o) const { return TrackedDouble(v * o.v); }
};

int TrackedDouble::exp_calls = 0;

TrackedDouble exp(const TrackedDouble& x) {
  ++TrackedDouble::exp_calls;
  return TrackedDouble(std::exp(x.v));
}

template <typename FadType>
void check_exp_and_mul_aliasing(int n, Teuchos::FancyOStream& out, bool& success) {
  const double tol = 1.0e-14;

  FadType a(n, 0.75);
  FadType b(n, -1.25);
  for (int i = 0; i < n; ++i) {
    a.fastAccessDx(i) = 0.25 * (i + 1);
    b.fastAccessDx(i) = -0.15 * (i + 2);
  }

  // Self-aliasing exp: a = exp(a)
  FadType a_exp = a;
  a_exp = exp(a_exp);
  const double expected_ev = std::exp(0.75);
  TEST_FLOATING_EQUALITY(a_exp.val(), expected_ev, tol);
  for (int i = 0; i < n; ++i) {
    TEST_FLOATING_EQUALITY(a_exp.dx(i), expected_ev * a.dx(i), tol);
  }

  // Self-aliasing mul: a = a * b, b = a * b, a = a * a
  FadType lhs = a;
  lhs = lhs * b;
  TEST_FLOATING_EQUALITY(lhs.val(), a.val() * b.val(), tol);
  for (int i = 0; i < n; ++i) {
    TEST_FLOATING_EQUALITY(lhs.dx(i), a.val() * b.dx(i) + a.dx(i) * b.val(), tol);
  }

  FadType rhs = b;
  rhs = a * rhs;
  TEST_FLOATING_EQUALITY(rhs.val(), a.val() * b.val(), tol);
  for (int i = 0; i < n; ++i) {
    TEST_FLOATING_EQUALITY(rhs.dx(i), a.val() * b.dx(i) + a.dx(i) * b.val(), tol);
  }

  FadType sq = a;
  sq = sq * sq;
  TEST_FLOATING_EQUALITY(sq.val(), a.val() * a.val(), tol);
  for (int i = 0; i < n; ++i) {
    TEST_FLOATING_EQUALITY(sq.dx(i), 2.0 * a.val() * a.dx(i), tol);
  }
}

TEUCHOS_UNIT_TEST( ExprAssignTests, ExpSingleEvaluation )
{
  success = true;
  constexpr int n = 8;

  // SFad: exp() must be called once per assignment, not (n + 1) times.
  {
    using FadT = Sacado::Fad::SFad<TrackedDouble, n>;
    FadT x(n, TrackedDouble(0.5));
    for (int i = 0; i < n; ++i) x.fastAccessDx(i) = TrackedDouble(0.1 * (i + 1));

    TrackedDouble::exp_calls = 0;
    FadT y = exp(x);
    TEST_EQUALITY_CONST(TrackedDouble::exp_calls, 1);
    TEST_FLOATING_EQUALITY(y.val().v, std::exp(0.5), 1.0e-14);
    for (int i = 0; i < n; ++i) {
      TEST_FLOATING_EQUALITY(y.dx(i).v, std::exp(0.5) * 0.1 * (i + 1), 1.0e-14);
    }

    TrackedDouble::exp_calls = 0;
    y = exp(x);
    TEST_EQUALITY_CONST(TrackedDouble::exp_calls, 1);
  }

  // DFad: exp() must be called once per assignment.
  {
    using FadT = Sacado::Fad::DFad<TrackedDouble>;
    FadT x(n, TrackedDouble(-0.3));
    for (int i = 0; i < n; ++i) x.fastAccessDx(i) = TrackedDouble(0.2 * (i + 1));

    TrackedDouble::exp_calls = 0;
    FadT y;
    y = exp(x);
    TEST_EQUALITY_CONST(TrackedDouble::exp_calls, 1);
    TEST_FLOATING_EQUALITY(y.val().v, std::exp(-0.3), 1.0e-14);
    for (int i = 0; i < n; ++i) {
      TEST_FLOATING_EQUALITY(y.dx(i).v, std::exp(-0.3) * 0.2 * (i + 1), 1.0e-14);
    }
  }

  // SLFad: exp() must be called once per assignment.
  {
    using FadT = Sacado::Fad::SLFad<TrackedDouble, 16>;
    FadT x(n, TrackedDouble(1.1));
    for (int i = 0; i < n; ++i) x.fastAccessDx(i) = TrackedDouble(-0.05 * (i + 1));

    TrackedDouble::exp_calls = 0;
    FadT y;
    y = exp(x);
    TEST_EQUALITY_CONST(TrackedDouble::exp_calls, 1);
    TEST_FLOATING_EQUALITY(y.val().v, std::exp(1.1), 1.0e-14);
    for (int i = 0; i < n; ++i) {
      TEST_FLOATING_EQUALITY(y.dx(i).v, std::exp(1.1) * (-0.05 * (i + 1)), 1.0e-14);
    }
  }
}

TEUCHOS_UNIT_TEST( ExprAssignTests, AliasingAndMixedSizes )
{
  success = true;
  constexpr int n = 8;

  check_exp_and_mul_aliasing<Sacado::Fad::SFad<double, n>>(n, out, success);
  check_exp_and_mul_aliasing<Sacado::Fad::DFad<double>>(n, out, success);
  check_exp_and_mul_aliasing<Sacado::Fad::SLFad<double, 16>>(n, out, success);
  check_exp_and_mul_aliasing<Sacado::Fad::DVFad<double>>(n, out, success);

  // Mixed-size DFad (zero-derivative operand and aliasing resize)
  {
    using DFad = Sacado::Fad::DFad<double>;
    DFad c0(3.0);
    DFad x(n, 2.0);
    for (int i = 0; i < n; ++i) x.fastAccessDx(i) = 0.5 * (i + 1);

    DFad y;
    y = exp(c0);
    TEST_EQUALITY_CONST(y.size(), 0);
    TEST_FLOATING_EQUALITY(y.val(), std::exp(3.0), 1.0e-14);

    DFad p1 = c0;
    p1 = p1 * x;
    TEST_EQUALITY_CONST(p1.size(), n);
    TEST_FLOATING_EQUALITY(p1.val(), 6.0, 1.0e-14);
    for (int i = 0; i < n; ++i) {
      TEST_FLOATING_EQUALITY(p1.dx(i), 3.0 * x.dx(i), 1.0e-14);
    }

    DFad p2 = c0;
    p2 = x * p2;
    TEST_EQUALITY_CONST(p2.size(), n);
    TEST_FLOATING_EQUALITY(p2.val(), 6.0, 1.0e-14);
    for (int i = 0; i < n; ++i) {
      TEST_FLOATING_EQUALITY(p2.dx(i), 3.0 * x.dx(i), 1.0e-14);
    }

    // ViewFad with sz > xsz == 0 (ViewStorage keeps its fixed view size)
    std::vector<double> buf(n + 1, 99.0);
    Sacado::Fad::ViewFad<double, 0, 1, Sacado::Fad::DFad<double>> vf(buf.data(), n, 1);
    vf = exp(c0);
    TEST_FLOATING_EQUALITY(vf.val(), std::exp(3.0), 1.0e-14);
    for (int i = 0; i < n; ++i) {
      TEST_EQUALITY_CONST(vf.dx(i), 0.0);
    }

    for (int i = 0; i < n + 1; ++i) buf[i] = 99.0;
    vf = c0 * c0;
    TEST_FLOATING_EQUALITY(vf.val(), 9.0, 1.0e-14);
    for (int i = 0; i < n; ++i) {
      TEST_EQUALITY_CONST(vf.dx(i), 0.0);
    }
  }

  // Nested SFad<SFad<double, 4>, 4>
  {
    using Inner = Sacado::Fad::SFad<double, 4>;
    using Outer = Sacado::Fad::SFad<Inner, 4>;
    Outer a(4, Inner(4, 0.5));
    Outer b(4, Inner(4, -0.75));
    for (int i = 0; i < 4; ++i) {
      a.val().fastAccessDx(i) = 0.1 * (i + 1);
      b.val().fastAccessDx(i) = -0.2 * (i + 1);
      a.fastAccessDx(i) = Inner(4, 0.3 * (i + 1));
      b.fastAccessDx(i) = Inner(4, 0.4 * (i + 1));
      for (int j = 0; j < 4; ++j) {
        a.fastAccessDx(i).fastAccessDx(j) = 0.05 * (i + 1) * (j + 1);
        b.fastAccessDx(i).fastAccessDx(j) = -0.03 * (i + 1) * (j + 1);
      }
    }
    Outer e = exp(a);
    Outer m = a * b;
    const double ev = std::exp(0.5);
    TEST_FLOATING_EQUALITY(e.val().val(), ev, 1.0e-14);
    TEST_FLOATING_EQUALITY(m.val().val(), 0.5 * (-0.75), 1.0e-14);
    for (int i = 0; i < 4; ++i) {
      TEST_FLOATING_EQUALITY(e.dx(i).val(), ev * a.dx(i).val(), 1.0e-14);
      TEST_FLOATING_EQUALITY(
        m.dx(i).val(),
        a.val().val() * b.dx(i).val() + a.dx(i).val() * b.val().val(),
        1.0e-14);
    }
  }
}

} // namespace

int main( int argc, char* argv[] ) {
  Teuchos::GlobalMPISession mpiSession(&argc, &argv);
  return Teuchos::UnitTestRepository::runUnitTestsFromMain(argc, argv);
}
