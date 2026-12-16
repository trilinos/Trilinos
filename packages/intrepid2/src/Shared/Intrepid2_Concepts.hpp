// @HEADER
// *****************************************************************************
//                           Intrepid2 Package
//
// Copyright 2007 NTESS and the Intrepid2 contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/** \file   Intrepid2_Concepts.hpp
    \brief  C++20 concepts used to constrain Intrepid2 templates.
*/

#ifndef __INTREPID2_CONCEPTS_HPP__
#define __INTREPID2_CONCEPTS_HPP__

#include "Intrepid2_ConfigDefs.hpp"

#include <concepts>
#include <type_traits>

/** \def   INTREPID2_SINGLE_VALUE_TYPE_DEPRECATED(MSG)
    \brief Marks the Impl::check* overloads for different types as deprecated with message \p MSG (a string literal) when
           Intrepid2_SHOW_DEPRECATED_WARNINGS is ON; expands to nothing otherwise.

    INTREPID2_DEPRECATED_MSG is not used because it stringizes its argument (#MSG), which would wrap these
    string-literal messages in escaped quotes.  The overloads stay distinguishable by their constraints
    either way.
*/
#ifdef HAVE_INTREPID2_SHOW_DEPRECATED_WARNINGS
#  define INTREPID2_SINGLE_VALUE_TYPE_DEPRECATED(MSG) [[deprecated(MSG)]]
#else
#  define INTREPID2_SINGLE_VALUE_TYPE_DEPRECATED(MSG)
#endif

namespace Intrepid2 {

  /** \brief Satisfied when two value types used to represent reference-element quantities are the same.

      Quantities defined on the reference element (reference basis values, reference points, cubature
      points and weights) need a single value type.  Basis and Cubature historically took two value-type
      template arguments (output/point and point/weight, respectively); using two different types is
      deprecated, and the second argument will be removed in a future release.
  */
  template<typename ValueType1, typename ValueType2>
  concept SameReferenceValueType = std::same_as<ValueType1, ValueType2>;

  /** \brief Satisfied when all the given value types are the same, ignoring const and volatile.

      Used for functions whose view arguments represent the same quantity: input and output of
      OrientationTools, and basis coefficients and target-function values in ProjectionTools and
      LagrangianInterpolation.  Read-only input views usually have a const value type, so const is ignored.
  */
  template<typename ValueType, typename... OtherValueTypes>
  concept SameValueTypeIgnoringConst = (std::same_as<std::remove_cv_t<ValueType>, std::remove_cv_t<OtherValueTypes>> && ...);

  namespace Impl {
    /** \brief Used by Basis and Cubature to issue a deprecation warning when they are instantiated with two
               different value types and the single-value-type requirement is not enforced.
    */
    template<typename ValueType1, typename ValueType2>
      requires SameReferenceValueType<ValueType1, ValueType2>
    constexpr bool checkReferenceValueTypes() { return true; }

    template<typename ValueType1, typename ValueType2>
      requires (!SameReferenceValueType<ValueType1, ValueType2>)
    INTREPID2_SINGLE_VALUE_TYPE_DEPRECATED(
      "Intrepid2: using different value types for the template arguments of Basis (output and point types) "
      "or Cubature (point and weight types) is deprecated and will not be supported in a future release; "
      "use the same type for both. If your application requires different types, please contact the "
      "Intrepid2 developers (https://github.com/trilinos/Trilinos/issues).")
    constexpr bool checkReferenceValueTypes() { return true; }

    /** \brief Used by OrientationTools, ProjectionTools and LagrangianInterpolation to issue a deprecation warning
               when called with views of different value types and the single-value-type requirement is not enforced.
    */
    template<typename ValueType, typename... OtherValueTypes>
      requires SameValueTypeIgnoringConst<ValueType, OtherValueTypes...>
    constexpr bool checkSameValueTypes() { return true; }

    template<typename ValueType, typename... OtherValueTypes>
      requires (!SameValueTypeIgnoringConst<ValueType, OtherValueTypes...>)
    INTREPID2_SINGLE_VALUE_TYPE_DEPRECATED(
      "Intrepid2: calling OrientationTools, ProjectionTools or LagrangianInterpolation with input and output "
      "views of different value types is deprecated and will not be supported in a future release; "
      "use the same value type for both. If your application requires different types, please contact the "
      "Intrepid2 developers (https://github.com/trilinos/Trilinos/issues).")
    constexpr bool checkSameValueTypes() { return true; }
  }

} // namespace Intrepid2

#if defined(HAVE_INTREPID2_ENFORCE_SINGLE_VALUE_TYPE) || defined(INTREPID2_HIDE_DEPRECATED_CODE)
#  define INTREPID2_ENFORCES_SINGLE_VALUE_TYPE
#endif

/** \def   INTREPID2_CHECK_SAME_REFERENCE_VALUE_TYPE(ValueType1, ValueType2)
    \brief Placed in the body of Basis and Cubature to check that their two value-type template arguments are
           the same type.

    When the single-value-type requirement is enforced (Intrepid2_ENFORCE_SINGLE_VALUE_TYPE or
    Intrepid2_HIDE_DEPRECATED_CODE is ON), different types are a compile error with a message explaining how to
    keep building.  Otherwise they compile with a deprecation warning.  The check is a static_assert rather than a
    requires-clause so that the error can carry that message; it fires when the class is instantiated, which
    every concrete basis and cubature rule does through its base class.
*/
#ifdef INTREPID2_ENFORCES_SINGLE_VALUE_TYPE
#  define INTREPID2_CHECK_SAME_REFERENCE_VALUE_TYPE(ValueType1, ValueType2) \
     static_assert(::Intrepid2::SameReferenceValueType<ValueType1, ValueType2>, \
       "Intrepid2: Basis (output and point types) and Cubature (point and weight types) must use the same value type. " \
       "To keep building code that uses different types, configure with Intrepid2_ENFORCE_SINGLE_VALUE_TYPE=OFF; " \
       "this support is deprecated and will be removed. If your application requires different types, " \
       "please contact the Intrepid2 developers (https://github.com/trilinos/Trilinos/issues).")
#else
#  define INTREPID2_CHECK_SAME_REFERENCE_VALUE_TYPE(ValueType1, ValueType2) \
     static_assert(::Intrepid2::Impl::checkReferenceValueTypes<ValueType1, ValueType2>())
#endif

/** \def   INTREPID2_CHECK_SAME_VALUE_TYPE(...)
    \brief Placed in the body of OrientationTools, ProjectionTools and LagrangianInterpolation functions to check
           that their input and output views have the same value type (ignoring const).

    Same behavior as INTREPID2_CHECK_SAME_REFERENCE_VALUE_TYPE: a compile error with an explanatory message when the
    single-value-type requirement is enforced, a deprecation warning otherwise.
*/
#ifdef INTREPID2_ENFORCES_SINGLE_VALUE_TYPE
#  define INTREPID2_CHECK_SAME_VALUE_TYPE(...) \
     static_assert(::Intrepid2::SameValueTypeIgnoringConst<__VA_ARGS__>, \
       "Intrepid2: OrientationTools, ProjectionTools and LagrangianInterpolation require input and output views " \
       "with the same value type (ignoring const). To keep building code that uses different types, configure with " \
       "Intrepid2_ENFORCE_SINGLE_VALUE_TYPE=OFF; this support is deprecated and will be removed. If your application " \
       "requires different types, please contact the Intrepid2 developers (https://github.com/trilinos/Trilinos/issues).")
#else
#  define INTREPID2_CHECK_SAME_VALUE_TYPE(...) \
     static_assert(::Intrepid2::Impl::checkSameValueTypes<__VA_ARGS__>())
#endif

#endif
