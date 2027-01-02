// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  test_02.cpp
    \brief Test creating a LineSearch using an externally provided 
           scalar minimization function. 
*/
#include "ROL_GlobalMPISession.hpp"

#include "ROL_GlobalMPISession.hpp"

#include "ROL_TypeU_LineSearchAlgorithm.hpp"
#include "ROL_StdVector.hpp"
#include "ROL_Zakharov.hpp"


typedef double RealT;

int main(int argc, char *argv[] ) {

  ROL::GlobalMPISession mpiSession(&argc, &argv);

  // This little trick lets us print to std::cout only if a (dummy) command-line argument is provided.
  int iprint     = argc - 1;
  ROL::Ptr<std::ostream> outStream;
  ROL::nullstream bhs; // outputs nothing
  if (iprint > 0)
    outStream = ROL::makePtrFromRef(std::cout);
  else
    outStream = ROL::makePtrFromRef(bhs);

  // Save the format state of the original std::cout.
  ROL::nullstream oldFormatState;
  oldFormatState.copyfmt(std::cout);

  int errorFlag  = 0;

  // *** Test body.
  try {

    int dim = 10;
   
    ROL::Ptr<std::vector<RealT>> x_ptr = ROL::makePtr<std::vector<RealT>>( dim, 0.0 );
    ROL::Ptr<std::vector<RealT>> k_ptr = ROL::makePtr<std::vector<RealT>>( dim, 0.0 );

    for (int i=0; i<dim; i++) {
      (*x_ptr)[i] = 2;
      (*k_ptr)[i] = i+1.0;
    }

    ROL::Ptr<ROL::Vector<RealT>> k = ROL::makePtr<ROL::StdVector<RealT>>(k_ptr);
    ROL::StdVector<RealT> x(x_ptr);

    ROL::ZOO::Objective_Zakharov<RealT> obj(k);

    ROL::ParameterList parlist;
    parlist.sublist("Step").sublist("Line Search").sublist("Line-Search Method").set("Type","Bisection");
    parlist.sublist("Step").sublist("Line Search").sublist("Line-Search Method").sublist("Bisection").set("Tolerance",1.e-10);
    parlist.sublist("Step").sublist("Line Search").sublist("Line-Search Method").sublist("Bisection").set("Iteration Limit",1000);

    const auto algo = ROL::makePtr<ROL::TypeU::LineSearchAlgorithm<RealT>>(parlist);
 
    algo->run(x, obj, *outStream);

    RealT abserr = x.norm();

    *outStream << std::scientific << "\n   Absolute Error: " << abserr << std::endl;
    if ( abserr > sqrt(ROL::ROL_EPSILON<RealT>()) ) {
      errorFlag += 1;
    }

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


