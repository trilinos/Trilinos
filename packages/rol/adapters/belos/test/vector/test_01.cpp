// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  example_01.cpp
    \brief Shows how to use Belos in for a Krylov-Newton method    
    \author Created by G. von Winckel
*/


#include "ROL_Zakharov.hpp"
#include "ROL_BelosKrylov.hpp"
#include "ROL_TypeU_LineSearchAlgorithm.hpp"

#include "ROL_Stream.hpp"
#include "ROL_GlobalMPISession.hpp"
#include "Teuchos_XMLParameterListHelpers.hpp"

#include <cstdlib>

typedef double RealT;

int main(int argc, char *argv[]) {

  ROL::GlobalMPISession mpiSession(&argc, &argv,0);

  // This little trick lets us print to std::cout only if a (dummy) command-line argument is provided.
  int iprint     = argc - 1;
  ROL::Ptr<std::ostream> outStream;
  ROL::nullstream bhs; // outputs nothing
  if (iprint > 0)
    outStream = ROL::makePtrFromRef(std::cout);
  else
    outStream = ROL::makePtrFromRef(bhs);

  int errorFlag  = 0;

  // *** Example body.

  try {
    int dim = 10;

    ROL::Ptr<ROL::TypeU::Algorithm<RealT>> algo;

    const auto parlist = Teuchos::rcp( new Teuchos::ParameterList() );
    std::string paramfile = "parameters.xml";
    Teuchos::updateParametersFromXmlFile(paramfile,parlist.ptr());

    // Iteration Vector 
    const auto x_ptr = ROL::makePtr<std::vector<RealT>>(dim, 0.0);

    // Vector of natural numbers
    const auto k_ptr = ROL::makePtr<std::vector<RealT>>(dim, 0.0);

    for (int i=0; i<dim; i++) {
      (*x_ptr)[i] = 4;
      (*k_ptr)[i] = i+1.0;
    }

    ROL::Ptr<ROL::Vector<RealT>> k = ROL::makePtr<ROL::StdVector<RealT>>(k_ptr);
    ROL::StdVector<RealT> x(x_ptr);

    ROL::ZOO::Objective_Zakharov<RealT> obj(k);

    // Make a Belos-Krylov solver if specified
    if(parlist->get("Use Belos",false)) { 
      ROL::Ptr<ROL::Krylov<RealT>> krylov = ROL::makePtr<ROL::BelosKrylov<RealT>>(*parlist);   
      ROL::Ptr<ROL::DescentDirection_U<RealT>> descent = ROL::makePtr<ROL::NewtonKrylov_U<RealT>>(*parlist,krylov,ROL::nullPtr);
      algo = ROL::makePtr<ROL::TypeU::LineSearchAlgorithm<RealT>>(*parlist,ROL::nullPtr,descent);  
    }
    else { // Otherwise use ROL's default
      algo = ROL::makePtr<ROL::TypeU::LineSearchAlgorithm<RealT>>(*parlist);
    }

    // Define Algorithm
    ROL::TypeU::LineSearchAlgorithm<RealT> algols(*parlist);

    // Run Algorithm
    algols.run(x, obj, *outStream);

    // Get True Solution
    ROL::Ptr<std::vector<RealT> > xtrue_ptr = ROL::makePtr<std::vector<RealT>>(dim, 0.0);
    ROL::StdVector<RealT> xtrue(xtrue_ptr);
      
    // Compute Error
    x.axpy(-1.0, xtrue);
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

  return 0;

}

