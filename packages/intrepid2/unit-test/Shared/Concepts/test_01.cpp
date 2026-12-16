// @HEADER
// *****************************************************************************
//                           Intrepid2 Package
//
// Copyright 2007 NTESS and the Intrepid2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/** \file   test_01.cpp
    \brief  Compile-time tests of the concepts and checks in Intrepid2_Concepts.hpp.

    Everything is checked with static_assert, so this test fails at compile time.  It is built in every
    configuration, so it also covers the overloads used only when Intrepid2_ENFORCE_SINGLE_VALUE_TYPE is OFF.
*/

#include "Intrepid2_Concepts.hpp"

#include <iostream>

namespace {

  // SameReferenceValueType: exact match, const is significant.
  static_assert( Intrepid2::SameReferenceValueType<double, double>);
  static_assert(!Intrepid2::SameReferenceValueType<double, float>);
  static_assert(!Intrepid2::SameReferenceValueType<double, const double>);

  // SameValueTypeIgnoringConst: const and volatile are ignored, and any number of types is accepted.
  static_assert( Intrepid2::SameValueTypeIgnoringConst<double>);
  static_assert( Intrepid2::SameValueTypeIgnoringConst<const double, double>);
  static_assert( Intrepid2::SameValueTypeIgnoringConst<double, const volatile double>);
  static_assert( Intrepid2::SameValueTypeIgnoringConst<double, const double, double>);
  static_assert(!Intrepid2::SameValueTypeIgnoringConst<double, float>);
  static_assert(!Intrepid2::SameValueTypeIgnoringConst<double, double, float>);
  static_assert(!Intrepid2::SameValueTypeIgnoringConst<float, double, double>);

  // The overloads used when the single-value-type requirement is not enforced.  The ones for different types
  // are deprecated (when Intrepid2_SHOW_DEPRECATED_WARNINGS is ON); calling them here is intended.
  static_assert(Intrepid2::Impl::checkReferenceValueTypes<double, double>());
  static_assert(Intrepid2::Impl::checkSameValueTypes<const double, double>());
  static_assert(Intrepid2::Impl::checkSameValueTypes<double, const double, double>());
#if defined(__GNUC__)
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
  static_assert(Intrepid2::Impl::checkReferenceValueTypes<double, float>());
  static_assert(Intrepid2::Impl::checkSameValueTypes<double, double, float>());
#if defined(__GNUC__)
#  pragma GCC diagnostic pop
#endif

  // The check macros, as configured (enforcing or not), accept matching types.
  INTREPID2_CHECK_SAME_REFERENCE_VALUE_TYPE(double, double);
  INTREPID2_CHECK_SAME_VALUE_TYPE(const double, double, double);

}

int main() {
  std::cout << "End Result: TEST PASSED\n";
  return 0;
}
