// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  example_04.cpp
    \brief Shows how to solve a finite minimax problem.
*/

#include "ROL_TypeN_TrustRegionAlgorithm.hpp"
#include "ROL_Types.hpp"
#include "ROL_StdVector.hpp"
#include "ROL_StdObjective.hpp"
#include "ROL_StdConstraint.hpp"
#include "ROL_ZeroObjective.hpp"

#include "ROL_Stream.hpp"
#include "ROL_GlobalMPISession.hpp"

#include <iostream>
#include <algorithm>

template<typename Real>
class VectorObjective1 : public ROL::StdConstraint<Real> {
public:
  VectorObjective1() {}
  void value(std::vector<Real>& c, const std::vector<Real>& x, Real& tol) {
    const Real two(2), four(4);
    c[0] = std::pow(x[0],two)+std::pow(x[1],four);
    c[1] = std::pow(two-x[0],two)+std::pow(two-x[1],two);
    c[2] = two*std::exp(-x[0]+x[1]);
  }
  void applyJacobian(std::vector<Real>& jv, const std::vector<Real>& v, const std::vector<Real>& x, Real& tol) {
    const Real two(2), three(3);
    jv[0] = two*(x[0]*v[0]+two*std::pow(x[1],three)*v[1]);
    jv[1] = two*((x[0]-two)*v[0]+(x[1]-two)*v[1]);
    jv[2] = two*std::exp(-x[0]+x[1])*(-v[0]+v[1]);
  }
  void applyAdjointJacobian(std::vector<Real>& jv, const std::vector<Real>& v, const std::vector<Real>& x, Real& tol) {
    const Real two(2), three(3), eterm(std::exp(x[1]-x[0]));
    jv[0] = two*(x[0]*v[0]+(x[0]-two)*v[1]-eterm*v[2]);
    jv[1] = two*(two*std::pow(x[1],three)*v[0]+(x[1]-two)*v[1]+eterm*v[2]);
  }
  void applyAdjointHessian(std::vector<Real>& hv, const std::vector<Real>& u, const std::vector<Real>& v, const std::vector<Real>& x, Real& tol) {
    const Real two(2), six(6), eterm(std::exp(x[1]-x[0]));
    hv[0] = two*((u[0]+u[1]+eterm*u[2])*v[0] - eterm*u[2]*v[1]);
    hv[1] = two*((six*std::pow(x[1],two)*u[0]+u[1]+eterm*u[2])*v[1]-eterm*u[2]*v[0]);
  }
};

template<typename Real>
class VectorObjective2 : public ROL::StdConstraint<Real> {
public:
  VectorObjective2() {}
  void value(std::vector<Real>& c, const std::vector<Real>& x, Real& tol) {
    const Real two(2), four(4);
    c[0] = std::pow(x[0],four)+std::pow(x[1],two);
    c[1] = std::pow(two-x[0],two)+std::pow(two-x[1],two);
    c[2] = two*std::exp(-x[0]+x[1]);
  }
  void applyJacobian(std::vector<Real>& jv, const std::vector<Real>& v, const std::vector<Real>& x, Real& tol) {
    const Real two(2), three(3);
    jv[0] = two*(two*std::pow(x[0],three)*v[0]+x[1]*v[1]);
    jv[1] = two*((x[0]-two)*v[0]+(x[1]-two)*v[1]);
    jv[2] = two*std::exp(-x[0]+x[1])*(-v[0]+v[1]);
  }
  void applyAdjointJacobian(std::vector<Real>& jv, const std::vector<Real>& v, const std::vector<Real>& x, Real& tol) {
    const Real two(2), three(3), eterm(std::exp(x[1]-x[0]));
    jv[0] = two*(two*std::pow(x[0],three)*v[0]+(x[0]-two)*v[1]-eterm*v[2]);
    jv[1] = two*(x[1]*v[0]+(x[1]-two)*v[1]+eterm*v[2]);
  }
  void applyAdjointHessian(std::vector<Real>& hv, const std::vector<Real>& u, const std::vector<Real>& v, const std::vector<Real>& x, Real& tol) {
    const Real two(2), six(6), eterm(std::exp(x[1]-x[0]));
    hv[0] = two*((six*std::pow(x[0],two)*u[0]+u[1]+eterm*u[2])*v[0]-eterm*u[2]*v[1]);
    hv[1] = two*((u[0]+u[1]+eterm*u[2])*v[1]-eterm*u[2]*v[0]);
  }
};

template<typename Real>
class Phi1 : public ROL::StdObjective<Real> {
public:
  Phi1() {}
  Real value(const std::vector<Real>& x, Real& tol) {
    return std::max(x[0],std::max(x[1],x[2]));
  }
  void gradient(std::vector<Real>& g, const std::vector<Real>& x, Real& tol) {
    const Real zero(0), one(1);
    if (x[0] >= std::max(x[1],x[2])) {
      g[0] = one; g[1] = zero; g[2] = zero;
    }
    else if (x[1] >= std::max(x[0],x[2])) {
      g[0] = zero; g[1] = one; g[2] = zero;
    }
    else if (x[2] >= std::max(x[0],x[1])) {
      g[0] = zero; g[1] = zero; g[2] = one;
    }
  }
  Real sgn(Real x) const {
    const Real zero(0), one(1);
    return (x < zero ? -one : one);
  }
  void prox(std::vector<Real>& p, const std::vector<Real>& v, Real t, Real& tol) {
    const Real zero(0);
    std::vector<Real> y(v);
    std::transform(y.begin(), y.end(), y.begin(), [](Real val) { return -val; });
    std::sort(y.begin(),y.end());
    Real y0 = y[0], y1 = y[1];
    Real res0(t-(std::max(zero,v[0]+y0)+std::max(zero,v[1]+y0)+std::max(zero,v[2]+y0)));
    Real res1(t-(std::max(zero,v[0]+y1)+std::max(zero,v[1]+y1)+std::max(zero,v[2]+y1)));
    if (sgn(res0)==sgn(res1)) {
      y0 = y1;
      y1 = y[2];
      res0 = res1;
      res1 = (t-(std::max(zero,v[0]+y1)+std::max(zero,v[1]+y1)+std::max(zero,v[2]+y1)));
    }
    Real lam(0);
    if (res1 > zero)
      lam = (t-(v[0]+v[1]+v[2]))/static_cast<Real>(3);
    else {
      Real slope = (res1-res0)/(y1-y0);
      lam = -(res0-slope*y0)/slope;
    }
    p[0] = v[0]-std::max(zero,v[0]+lam);
    p[1] = v[1]-std::max(zero,v[1]+lam);
    p[2] = v[2]-std::max(zero,v[2]+lam);
  }
  Real conjugateValue(const std::vector<Real>& x, Real& tol) {
    const Real zero(0), one(1);
    const Real tol0(1e-2*std::sqrt(ROL::ROL_EPSILON<Real>()));
    Real res = one - (x[0] + x[1] + x[2]);
    Real xmin = std::min(x[0],std::min(x[1],x[2]));
    if (std::abs(res) < tol0 && xmin >= -tol0) return zero;
    return 1e-2*ROL::ROL_INF<Real>();
  }
  void conjugateProx(std::vector<Real>& p, const std::vector<Real>& v, Real t, Real& tol) {
    const Real zero(0), one(1);
    std::vector<Real> y(v);
    std::transform(y.begin(), y.end(), y.begin(), [](Real val) { return -val; });
    std::sort(y.begin(),y.end());
    Real y0 = y[0], y1 = y[1];
    Real res0(one-(std::max(zero,v[0]+y0)+std::max(zero,v[1]+y0)+std::max(zero,v[2]+y0)));
    Real res1(one-(std::max(zero,v[0]+y1)+std::max(zero,v[1]+y1)+std::max(zero,v[2]+y1)));
    if (sgn(res0)==sgn(res1)) {
      y0 = y1;
      y1 = y[2];
      res0 = res1;
      res1 = (one-(std::max(zero,v[0]+y1)+std::max(zero,v[1]+y1)+std::max(zero,v[2]+y1)));
    }
    Real lam(0);
    if (res1 > zero)
      lam = (one-(v[0]+v[1]+v[2]))/static_cast<Real>(3);
    else {
      Real slope = (res1-res0)/(y1-y0);
      lam = -(res0-slope*y0)/slope;
    }
    p[0] = std::max(zero,v[0]+lam);
    p[1] = std::max(zero,v[1]+lam);
    p[2] = std::max(zero,v[2]+lam);
  }
};

typedef double RealT;

int main(int argc, char *argv[]) {

  ROL::GlobalMPISession mpiSession(&argc, &argv);

  // This little trick lets us print to std::cout only if a (dummy) command-line argument is provided.
  int iprint = argc - 1;
  ROL::Ptr<std::ostream> outStream;
  ROL::nullstream bhs; // outputs nothing
  if (iprint > 0)
    outStream = ROL::makePtrFromRef(std::cout);
  else
    outStream = ROL::makePtrFromRef(bhs);

  int errorFlag  = 0;

  // *** Example body.

  try {
    // Initialize objective function.
    bool ex2 = false;
    int xdim = 2, ydim = 3;
    ROL::Ptr<ROL::Objective<RealT>>  f0   = ROL::makePtr<ROL::ZeroObjective<RealT>>();
    ROL::Ptr<ROL::Objective<RealT>>  phi0 = ROL::makePtr<ROL::ZeroObjective<RealT>>();
    ROL::Ptr<ROL::Constraint<RealT>> f1   = ROL::makePtr<VectorObjective1<RealT>>();
    ROL::Ptr<ROL::Objective<RealT>>  phi1 = ROL::makePtr<Phi1<RealT>>();
    if (ex2) f1 = ROL::makePtr<VectorObjective2<RealT>>();

    // Initialize iteration vectors.
    auto x_ptr = ROL::makePtr<std::vector<RealT>>(xdim, 0.0);
    (*x_ptr)[0] = 1.0; (*x_ptr)[1] = -0.1;
    auto x = ROL::makePtr<ROL::StdVector<RealT>>(x_ptr);
    auto y = ROL::makePtr<ROL::StdVector<RealT>>(ydim, 0.0);
    auto z_ptr = ROL::makePtr<std::vector<RealT>>(xdim, 0.0);
    (*z_ptr)[0] = 1.13904; (*z_ptr)[1] = 0.89956;
    if (ex2) { (*z_ptr)[0] = 1.0; (*z_ptr)[1] = 1.0; }
    auto z = ROL::makePtr<ROL::StdVector<RealT>>(z_ptr);
    auto d = ROL::makePtr<ROL::StdVector<RealT>>(xdim, 0.0);

    RealT tol(1e-10), gam(0.1);
    auto yr = y->clone();
    yr->randomize(-1.0,1.0);
    auto py = y->clone();
    auto pc = y->clone();
    auto sy = y->clone();
    auto e  = y->clone();
    sy->set(*yr);
    sy->scale(1.0/gam);
    phi1->prox(*py,*yr,gam,tol);
    phi1->conjugateProx(*pc,*sy,1.0/gam,tol);
    e->set(*yr);
    e->axpy(-1.0,*py);
    e->axpy(-gam,*pc);
    *outStream << "  Norm of y:       "      << yr->norm() << std::endl;
    *outStream << "  Norm of prox(y): "      << py->norm() << std::endl;
    *outStream << "  Norm of prox*(r/gam): " << pc->norm() << std::endl;
    *outStream << "  Prox Error:      "      << e->norm() << std::endl;

    // Algorithmic input parameters.
    std::string filename = "input.xml";
    auto parlist = ROL::getParametersFromXmlFile( filename );
    auto algo = ROL::makePtr<ROL::TypeN::TrustRegionAlgorithm<RealT>>(*parlist);
    algo->run(*x,*f0,*phi0,*f1,*phi1,*y,*outStream);

    // Compute error
    d->set(*x); d->axpy(-1.0,*z);
    RealT error = d->norm();
    *outStream << "\nAbsolute Error: " << error << "\n";
    *outStream <<   "Relative Error: " << error/z->norm() << "\n";
    errorFlag = ((error > 1e-3) ? 1 : 0);
  }
  catch (std::logic_error& err) {
    *outStream << err.what() << "\n";
    errorFlag = -1000;
  }; // end try

  if (errorFlag != 0)
    std::cout << "End Result: TEST FAILED\n";
  else
    std::cout << "End Result: TEST PASSED\n";

  return 0;

}

