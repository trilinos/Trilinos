// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  test_06.cpp
    \brief Test ProfiledVector interface.
*/

#include "ROL_ProfiledVector.hpp"
#include "ROL_StdVector.hpp"
#include "ROL_Zakharov.hpp"
#include "ROL_Stream.hpp"
#include "ROL_TypeU_TrustRegionAlgorithm.hpp"

#include "ROL_GlobalMPISession.hpp"

typedef int    OrdinalT;
typedef double RealT;

template<>
ROL::VectorFunctionCalls<int>
ROL::ProfiledVector<int,RealT>::functionCalls_ = ROL::VectorFunctionCalls<int>();

int main(int argc, char *argv[]) {

  ROL::GlobalMPISession mpiSession(&argc, &argv,0);

  int iprint     = argc - 1;
  ROL::Ptr<std::ostream> outStream;
  ROL::nullstream bhs; // outputs nothing
  if (iprint > 0)
    outStream = ROL::makePtrFromRef(std::cout);
  else
    outStream = ROL::makePtrFromRef(bhs);

  int errorFlag = 0;

  try {
    // Dimension of the optimization vector
    int dim = 10;

    std::string paramfile = "parameters.xml";
    auto parlist = ROL::getParametersFromXmlFile(paramfile);

    // Define algorithm.
    const auto algo = ROL::makePtr<ROL::TypeU::TrustRegionAlgorithm<RealT>>(*parlist);

    ROL::Ptr<std::vector<RealT>> x_ptr = ROL::makePtr<std::vector<RealT>>(dim,1.0);
    ROL::Ptr<std::vector<RealT>> k_ptr = ROL::makePtr<std::vector<RealT>>(dim);

    for(int i=0;i<dim;++i) {
      (*k_ptr)[i] = 1.0 + i;
    }

    ROL::Ptr<ROL::Vector<RealT>> xs = ROL::makePtr<ROL::StdVector<RealT>>(x_ptr);
    ROL::Ptr<ROL::Vector<RealT>> ks = ROL::makePtr<ROL::StdVector<RealT>>(k_ptr);

    // Create ProfiledVector objects
    ROL::ProfiledVector<int,RealT> xpf(xs);
    ROL::Ptr<ROL::Vector<RealT>> kpf = ROL::makePtr<ROL::ProfiledVector<int,RealT>>(ks);

    ROL::ZOO::Objective_Zakharov<RealT> obj(kpf);

    // Run algorithm.
    algo->run(xpf, obj, *outStream);

    // Display number of function calls
    ROL::printVectorFunctionCalls(xpf, *outStream);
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
