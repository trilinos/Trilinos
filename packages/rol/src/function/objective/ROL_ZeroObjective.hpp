// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef ROL_ZEROOBJECTIVE_H
#define ROL_ZEROOBJECTIVE_H

#include "ROL_Objective.hpp"

/** @ingroup func_group
    \class ROL::ZeroObjective
    \brief Provides the interface to evaluate the zero objective function.

        ---
*/


namespace ROL {

template<typename Real>
class ZeroObjective : public Objective<Real> {
private:
 
public:
  ZeroObjective() {}
  
  Real value( const Vector<Real> &x, Real &tol ) {
    return static_cast<Real>(0);
  }

  void gradient( Vector<Real> &g, const Vector<Real> &x, Real &tol ) {
    g.zero();
  }

  Real dirDeriv( const Vector<Real> &x, const Vector<Real> &d, Real &tol ) {
    return static_cast<Real>(0);
  }

  void hessVec( Vector<Real> &hv, const Vector<Real> &v, const Vector<Real> &x, Real &tol ) {
    hv.zero();
  }

  void prox( Vector<Real> &Pv, const Vector<Real> &v, Real t, Real &tol){
    Pv.set(v);
  }

  void conjugateProx( Vector<Real> &Pv, const Vector<Real> &v, Real t, Real &tol){
    Pv.setScalar(static_cast<Real>(0));
  }
  
  Real conjugateValue( const Vector<Real> &x, Real &tol ) {
    const Real tol0(1e-2*std::sqrt(ROL_EPSILON<Real>()));
    return (x.norm()<=tol0 ? static_cast<Real>(0) : ROL_INF<Real>());
  }

}; // class ZeroObjective

} // namespace ROL

#endif
