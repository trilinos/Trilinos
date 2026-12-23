// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  test_01.cpp
    \brief Test StatusTest input mechanism in OptimizationSolver.
*/

#include "ROL_StdObjective.hpp"
#include "ROL_LinearConstraint.hpp"
#include "ROL_Problem.hpp"
#include "ROL_Solver.hpp"
#include "ROL_BatchManager.hpp"
#include "ROL_UserInputGenerator.hpp"
#include "ROL_Stream.hpp"

#include "ROL_OED_Factory.hpp"
#include "ROL_OED_StdMomentOperator.hpp"

#include "ROL_GlobalMPISession.hpp"

#include <iostream>

template<typename Real>
class PolynomialModel : public ROL::StdObjective<Real> {
private:
  const unsigned deg_;

public:
  PolynomialModel(unsigned deg = 2) : deg_(deg) {}

  Real value(const std::vector<Real> &theta, Real &tol) override {
    Real val(0), xpow(1);
    for (unsigned i = 0u; i <= deg_; ++i) {
      val  += theta[i] * xpow;
      xpow *= ROL::Objective<Real>::getParameter()[0];
    }
    return val;
  }

  void gradient(std::vector<Real> &g, const std::vector<Real> &theta, Real &tol) override {
    Real xpow(1);
    for (unsigned i = 0u; i <= deg_; ++i) {
      g[i]  = xpow;
      xpow *= ROL::Objective<Real>::getParameter()[0];
    }
  }
};

template<typename Real>
class PolynomialNoise : public ROL::OED::Noise<Real> {
private:
  const Real alpha_;

public:
  PolynomialNoise(Real alpha = Real(1)) : alpha_(alpha) {}

  Real evaluate(const std::vector<Real> &x) const override {
    return std::exp(alpha_ * std::abs(x[0])) / std::exp(alpha_);
  }

  bool isHomoscedastic() const override { return false; }
};

template<typename Real>
class RegularizationOperator : public ROL::LinearOperator<Real> {
private:
  const Real alpha_;

public:
  RegularizationOperator(Real alpha = Real(1)) : alpha_(alpha) {}

  void apply(ROL::Vector<Real> &Px, const ROL::Vector<Real> &x, Real &tol) const override {
    Px.set(x);
    Px.scale(alpha_);
  }

  void applyInverse(ROL::Vector<Real> &Px, const ROL::Vector<Real> &x, Real &tol) const override {
    Px.set(x);
    Px.scale(static_cast<Real>(1)/alpha_);
  }

  void applyAdjoint(ROL::Vector<Real> &Px, const ROL::Vector<Real> &x, Real &tol) const override {
    apply(Px,x,tol);
  }

  void applyAdjointInverse(ROL::Vector<Real> &Px, const ROL::Vector<Real> &x, Real &tol) const override {
    applyInverse(Px,x,tol);
  }
};

template<typename Real>
class AdjacencyMatrix : public ROL::LinearOperator<Real> {
private:
  unsigned size_, radius_;

public:
  AdjacencyMatrix(unsigned size, unsigned radius)
    : size_(size), radius_(radius) {}

  void apply(ROL::Vector<Real>& Tx, const ROL::Vector<Real>& x, Real& tol) const override final {
    auto Txp = dynamic_cast<ROL::StdVector<Real>&>(Tx).getVector();
    const auto xp = dynamic_cast<const ROL::StdVector<Real>&>(x).getVector();
    unsigned jmin(0), jmax(0);
    for (unsigned i=0u; i<size_; ++i) {
      jmin = (i < radius_ ? 0u : i-radius_);
      jmax = (i+radius_ > size_-1u ? size_-1u : i+radius_);
      (*Txp)[i] = static_cast<Real>(0);
      for (unsigned j=jmin; j<=jmax; ++j)
        (*Txp)[i] += (*xp)[j];
    }
  }

  void applyAdjoint(ROL::Vector<Real>& Tx, const ROL::Vector<Real>& x, Real& tol) const override final {
    apply(Tx,x,tol);
  }
};

typedef double RealT;

int main(int argc, char *argv[]) {

  ROL::GlobalMPISession mpiSession(&argc, &argv);

  // This little trick lets us print to std::cout only if a (dummy) command-line argument is provided.
  int iprint     = argc - 1;
  ROL::Ptr<std::ostream> outStream;
  ROL::nullstream bhs; // outputs nothing
  if (iprint > 0)
    outStream = ROL::makePtrFromRef(std::cout);
  else
    outStream = ROL::makePtrFromRef(bhs);

  int errorFlag  = 0;

  // *** Test body.

  try {
    std::string filename = "input_11.xml";
    auto parlist = ROL::getParametersFromXmlFile( filename );

    // Setup parameter vector and polynomial model
    const RealT alpha = parlist->sublist("Problem").get("Noise Decay Rate", 5.0);
    const int deg = parlist->sublist("Problem").get("Polynomial Degree", 5);
    auto theta = ROL::makePtr<ROL::StdVector<RealT>>(deg+1,1);
    auto model = ROL::makePtr<PolynomialModel<RealT>>(deg);
    auto noise = ROL::makePtr<PolynomialNoise<RealT>>(alpha);

    // Setup experiment sample generator
    const RealT lb = parlist->sublist("Problem").get("X Lower Bound", -1.0);
    const RealT ub = parlist->sublist("Problem").get("X Upper Bound",  1.0);
    const int nsamp = parlist->sublist("Problem").get("Number of Samples", 100);
    std::ofstream ptfile, wtfile;
    ptfile.open("points.txt");
    wtfile.open("weights.txt");
    for (int i = 0; i < nsamp; ++i) {
      ptfile << std::scientific << std::setprecision(16);
      wtfile << std::scientific << std::setprecision(16);
      ptfile << (ub - lb) * static_cast<RealT>(i) / static_cast<RealT>(nsamp - 1) + lb << std::endl;
      wtfile << static_cast<RealT>(1) / static_cast<RealT>(nsamp)                      << std::endl;
    }
    ptfile.close();
    wtfile.close();
    auto bman = ROL::makePtr<ROL::BatchManager<RealT>>();
    auto sampler = ROL::makePtr<ROL::UserInputGenerator<RealT>>("points.txt","weights.txt",nsamp,1,bman);

    // Setup factory
    bool homNoise = true;
    std::string regType = "Least Squares";
    std::string ocType = parlist->sublist("OED").get("Optimality Type","A");
    auto type = ROL::OED::StringToRegressionType(regType);
    auto M = ROL::makePtr<ROL::OED::StdMomentOperator<RealT>>(type,(homNoise ? ROL::nullPtr : noise));
    bool addTik = parlist->sublist("Problem").get("Use Tikhonov",false);
    if (addTik) {
      const RealT beta = parlist->sublist("Problem").get("Tikhonov Parameter",1e-4);
      auto P = ROL::makePtr<RegularizationOperator<RealT>>(beta);
      M->setPerturbation(P);
    }
    bool useBudgetEquality = parlist->sublist("Problem").get("Use Budget Equality Constraint",true);
    parlist->sublist("OED").set("Use Binary Penalty Transformation",true);
    parlist->sublist("OED").sublist("Binary Penalty Transformation").set("Strength Value",8.0);
    parlist->sublist("OED").sublist("Binary Penalty Transformation").set("Type",2);
    auto factory = ROL::makePtr<ROL::OED::Factory<RealT>>(model,sampler,theta,M,*parlist);
    auto cost = factory->createDesignVector();
    cost->setScalar(static_cast<RealT>(1));
    RealT budget = parlist->sublist("Problem").get("Budget",5.0);
    factory->setBudgetConstraint(cost,budget,useBudgetEquality);

    // Build adjacency constraint
    auto AdjMat = ROL::makePtr<AdjacencyMatrix<RealT>>(static_cast<unsigned>(cost->dimension()),2u);
    auto AdjVec = factory->createDesignVector();
    AdjVec->setScalar(static_cast<RealT>(-1));
    auto AdjCon = ROL::makePtr<ROL::LinearConstraint<RealT>>(AdjMat,AdjVec);
    auto AdjZer = factory->createDesignVector();
    AdjZer->zero();
    auto AdjBnd = ROL::makePtr<ROL::Bounds<RealT>>(*AdjZer,false);
    auto AdjMul = factory->createDesignVector();
    AdjMul->zero();

    // Generate optimization problem
    auto problem = factory->get(*parlist,sampler);
    problem->addLinearConstraint("Adjacency Constraint",AdjCon,AdjMul,AdjBnd);
    parlist->sublist("General").sublist("Polyhedral Projection").set("Type","Semismooth Newton");
    problem->setProjectionAlgorithm(*parlist);
    problem->finalize(true,true,*outStream);
    auto test = factory->createDesignVector();
    test->randomize(0,1);
    problem->check(true,*outStream,test,0.1);

    // Setup ROL solver
    std::clock_t timer = std::clock();
    auto solver = ROL::makePtr<ROL::Solver<RealT>>(problem,*parlist);
    solver->solve(*outStream);
    *outStream << "  " << ocType << "-optimal design time:      "
               << static_cast<RealT>(std::clock()-timer)/static_cast<RealT>(CLOCKS_PER_SEC)
               << " seconds" << std::endl;
    factory->profile(*outStream);

    auto rnd = ROL::Elementwise::Round<RealT>();
    auto x = problem->getPrimalOptimizationVector();
    auto xbin = x->clone();
    xbin->set(*x);
    xbin->applyUnary(rnd);
    xbin->axpy(-1.0,*x);
    *outStream << std::endl;
    *outStream << "  Distance to Binary: " << xbin->norm();
    *outStream << std::endl;

    std::stringstream dname;
    dname << ocType << "_optimal_design_ex14";
    factory->printDesign(dname.str());
  }
  catch (std::logic_error& err) {
    *outStream << err.what() << std::endl;
    errorFlag = -1000;
  }; // end try

  if (errorFlag != 0)
    std::cout << "End Result: TEST FAILED" << std::endl;
  else
    std::cout << "End Result: TEST PASSED" << std::endl;

  return 0;

}
