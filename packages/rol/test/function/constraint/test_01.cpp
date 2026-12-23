// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  test_01.cpp
    \brief Test ConstraintFromObjective and ObjectiveFromConstraint
           which will help test ConstraintManager and Problem
*/

#include "ROL_SimpleEqConstrained.hpp"

#include "ROL_ConstraintFromObjective.hpp"
#include "ROL_ObjectiveFromConstraint.hpp"

#include "ROL_Problem.hpp"
#include "ROL_Solver.hpp"

#include "ROL_Stream.hpp"
#include "ROL_GlobalMPISession.hpp"

#include <iostream>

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

  // Save the format state of the original std::cout.
  ROL::nullstream oldFormatState;
  oldFormatState.copyfmt(std::cout);

  int errorFlag = 0;

  RealT tol = std::sqrt(ROL::ROL_EPSILON<RealT>());

  // *** Test body.
  try {

    const int xdim = 5;
    const int cdim = 3;
    
    // Optimization vector
    const auto c  = ROL::makePtr<ROL::StdVector<RealT>>(ROL::makePtr<std::vector<RealT>>(cdim));
    const auto e0 = c->basis(0);
    const auto e1 = c->basis(1);
    const auto e2 = c->basis(2);
 
    // Exact solution
    auto error = ROL::makePtr<ROL::StdVector<RealT>>(ROL::makePtr<std::vector<RealT>>(xdim));
    
    ROL::ZOO::getSimpleEqConstrained<RealT> SEC;
    const auto obj = SEC.getObjective();
    const auto con = SEC.getEqualityConstraint();
    const auto x   = SEC.getInitialGuess();
    const auto sol = SEC.getSolution();

    error->set(*sol);

    // Extract constraint components to make objectives
    const auto obj_0 = ROL::makePtr<ROL::ObjectiveFromConstraint<RealT>>( con, *e0 );
    const auto obj_1 = ROL::makePtr<ROL::ObjectiveFromConstraint<RealT>>( con, *e1 );
    const auto obj_2 = ROL::makePtr<ROL::ObjectiveFromConstraint<RealT>>( con, *e2 );

    // Create separate constraints from the objectives
    auto con_0 = ROL::makePtr<ROL::ConstraintFromObjective<RealT>>( obj_0 );
    auto con_1 = ROL::makePtr<ROL::ConstraintFromObjective<RealT>>( obj_1 );
    auto con_2 = ROL::makePtr<ROL::ConstraintFromObjective<RealT>>( obj_2 );

    // Lagrange multipliers
    auto l0 = ROL::makePtr<ROL::SingletonVector<RealT>>(0);
    auto l1 = ROL::makePtr<ROL::SingletonVector<RealT>>(0);
    auto l2 = ROL::makePtr<ROL::SingletonVector<RealT>>(0);

    // Create optimization problem
    const auto opt = ROL::makePtr<ROL::Problem<RealT>>(obj,x);
    opt->addConstraint("Equality 0",con_0,l0);
    opt->addConstraint("Equality 1",con_1,l1);
    opt->addConstraint("Equality 2",con_2,l2);
    opt->finalize(false,true,*outStream);
    opt->check(true,*outStream);

    // Define algorithm.
    ROL::ParameterList parlist;
    std::string stepname = "Composite Step";
    parlist.sublist("Step").set("Type",stepname);
    parlist.sublist("Step").sublist(stepname).sublist("Optimality System Solver").set("Nominal Relative Tolerance",1.e-4);
    parlist.sublist("Step").sublist(stepname).sublist("Optimality System Solver").set("Fix Tolerance",true);
    parlist.sublist("Step").sublist(stepname).sublist("Tangential Subproblem Solver").set("Iteration Limit",20);
    parlist.sublist("Step").sublist(stepname).sublist("Tangential Subproblem Solver").set("Relative Tolerance",1e-2);
    parlist.sublist("Step").sublist(stepname).set("Output Level",0);
    parlist.sublist("Status Test").set("Gradient Tolerance",1.e-12);
    parlist.sublist("Status Test").set("Constraint Tolerance",1.e-12);
    parlist.sublist("Status Test").set("Step Tolerance",1.e-18);
    parlist.sublist("Status Test").set("Iteration Limit",100);

    ROL::Solver<RealT> solver( opt, parlist );

    solver.solve( *outStream );

    error->axpy(-1.0,*x);
    RealT error_norm = error->norm();
    
    *outStream << "\n\n Relative norm of final optimization vector error: " << error_norm << std::endl;
    
    if(error_norm>tol) 
      ++errorFlag;

  }
  catch (std::logic_error& err) {
    *outStream << err.what() << "\n";
    errorFlag = -1000;
  }; // end try

  if (errorFlag != 0)
    std::cout << "End Result: TEST FAILED\n";
  else
    std::cout << "End Result: TEST PASSED\n";

  // reset format state of std::cout
  std::cout.copyfmt(oldFormatState);

  return 0;

}

