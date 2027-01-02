// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  example_03.cpp
    \brief Shows how to solve a steady Burgers' optimal control problem using
           full-space methods.
*/

#include "ROL_ParameterList.hpp"
#include "ROL_TypeN_TrustRegionAlgorithm.hpp"

#include "ROL_Reduced_Objective_SimOpt.hpp"
#include "ROL_ZeroObjective.hpp"
#include "ROL_AVaRObjective.hpp"
#include "ROL_ConstraintFromSampledObjective.hpp"

#include "ROL_MonteCarloGenerator.hpp"
#include "ROL_UserInputGenerator.hpp"

#include "ROL_Stream.hpp"
#include "ROL_GlobalMPISession.hpp"
#include "Teuchos_Comm.hpp"
#include "Teuchos_DefaultComm.hpp"
#include "Teuchos_CommHelpers.hpp"

#include <iostream>
#include <algorithm>

#include "example_11.hpp"

typedef double RealT;
typedef H1VectorPrimal<RealT> PrimalStateVector;
typedef H1VectorDual<RealT>   DualStateVector;
typedef L2VectorPrimal<RealT> PrimalControlVector;
typedef L2VectorDual<RealT>   DualControlVector;
typedef H1VectorDual<RealT>   PrimalConstraintVector;
typedef H1VectorPrimal<RealT> DualConstraintVector;

int main(int argc, char *argv[]) {

  ROL::GlobalMPISession mpiSession(&argc, &argv);

  auto comm = ROL::toPtr(Teuchos::DefaultComm<int>::getComm());

  // This little trick lets us print to std::cout only if a (dummy) command-line argument is provided.
  int iprint = argc - 1;
  bool print = (iprint>0);
  ROL::Ptr<std::ostream> outStream;
  ROL::nullstream bhs; // outputs nothing
  if (print)
    outStream = ROL::makePtrFromRef(std::cout);
  else
    outStream = ROL::makePtrFromRef(bhs);
    
  bool print0 = print && !comm->getRank();
  ROL::Ptr<std::ostream> outStream0;
  if (print0)
    outStream0 = ROL::makePtrFromRef(std::cout); 
  else
    outStream0 = ROL::makePtrFromRef(bhs);

  int errorFlag  = 0;

  // *** Example body.

  try {
    /*************************************************************************/
    /************* INITIALIZE BURGERS FEM CLASS ******************************/
    /*************************************************************************/
    int nx      = 256;   // Set spatial discretization.
    RealT alpha = 1.e-3; // Set penalty parameter.
    RealT nl    = 1.0;   // Nonlinearity parameter (1 = Burgers, 0 = linear).
    RealT cH1   = 1.0;   // Scale for derivative term in H1 norm.
    RealT cL2   = 0.0;   // Scale for mass term in H1 norm.
    auto fem = ROL::makePtr<BurgersFEM<RealT>>(nx,nl,cH1,cL2);
    fem->test_inverse_mass(*outStream0);
    fem->test_inverse_H1(*outStream0);
    /*************************************************************************/
    /************* INITIALIZE SIMOPT OBJECTIVE FUNCTION **********************/
    /*************************************************************************/
    auto ud_ptr = ROL::makePtr<std::vector<RealT>>(nx, 1.0);
    auto ud     = ROL::makePtr<L2VectorPrimal<RealT>>(ud_ptr,fem);
    auto pobj   = ROL::makePtr<Objective_BurgersTracking<RealT>>(fem,ud);
    auto f0     = ROL::makePtr<Objective_BurgersPenalty<RealT>>(fem,alpha);
    auto phi0   = ROL::makePtr<ROL::ZeroObjective<RealT>>();
    /*************************************************************************/
    /************* INITIALIZE SIMOPT EQUALITY CONSTRAINT *********************/
    /*************************************************************************/
    bool hess = true;
    auto pcon = ROL::makePtr<Constraint_BurgersControl<RealT>>(fem,hess);
    /*************************************************************************/
    /************* INITIALIZE VECTOR STORAGE *********************************/
    /*************************************************************************/
    // INITIALIZE CONTROL VECTORS
    auto z_ptr  = ROL::makePtr<std::vector<RealT>>(nx+2, 1.0);
    auto gz_ptr = ROL::makePtr<std::vector<RealT>>(nx+2, 1.0);
    auto yz_ptr = ROL::makePtr<std::vector<RealT>>(nx+2, 1.0);
    for (int i=0; i<nx+2; i++)
      (*yz_ptr)[i] = 2.0*random<RealT>(comm)-1.0;
    auto zp  = ROL::makePtr<PrimalControlVector>(z_ptr,fem);
    auto gzp = ROL::makePtr<DualControlVector>(gz_ptr,fem);
    auto yzp = ROL::makePtr<PrimalControlVector>(yz_ptr,fem);
    // INITIALIZE STATE VECTORS
    auto u_ptr  = ROL::makePtr<std::vector<RealT>>(nx, 1.0);
    auto gu_ptr = ROL::makePtr<std::vector<RealT>>(nx, 1.0);
    auto up  = ROL::makePtr<PrimalStateVector>(u_ptr,fem);
    auto gup = ROL::makePtr<DualStateVector>(gu_ptr,fem);
    // INITIALIZE CONSTRAINT VECTORS
    auto c_ptr = ROL::makePtr<std::vector<RealT>>(nx, 1.0);
    auto l_ptr = ROL::makePtr<std::vector<RealT>>(nx, 1.0);
    for (int i=0; i<nx; i++)
      (*l_ptr)[i] = random<RealT>(comm);
    auto cp = ROL::makePtr<PrimalConstraintVector>(c_ptr,fem);
    auto lp = ROL::makePtr<DualConstraintVector>(l_ptr,fem);
    /*************************************************************************/
    /************* INITIALIZE SAMPLE GENERATOR *******************************/
    /*************************************************************************/
    int dim = 4, nSamp = 10000;
    std::vector<RealT> tmp(2,0.0); tmp[0] = -1.0; tmp[1] = 1.0;
    std::vector<std::vector<RealT>> bounds(dim,tmp);
    auto bman = ROL::makePtr<L2VectorBatchManager<RealT,int>>(comm);
    //auto sampler = ROL::makePtr<ROL::MonteCarloGenerator<RealT>>(
    //      nSamp,bounds,bman,false,false,100);
    auto sampler = ROL::makePtr<ROL::UserInputGenerator<RealT>>("pts.txt","wts.txt",nSamp,dim,bman);
    /*************************************************************************/
    /************* INITIALIZE RISK-AVERSE OBJECTIVE FUNCTION *****************/
    /*************************************************************************/
    bool storage = true, fdhess = false;
    auto robj = ROL::makePtr<ROL::Reduced_Objective_SimOpt<RealT>>(
          pobj,pcon,up,zp,lp,gup,gzp,cp,storage,fdhess);
    auto f1 = ROL::makePtr<ROL::ConstraintFromSampledObjective<RealT>>(robj,sampler);
    ROL::Ptr<ROL::Objective<RealT>> phi1
      = ROL::makePtr<ROL::AVaRObjective<RealT>>(sampler,0.9,0.75);
    auto y = f1->buildRangeVector();
    /*************************************************************************/
    /************* CHECK DERIVATIVES AND CONSISTENCY *************************/
    /*************************************************************************/
    // CHECK OBJECTIVE DERIVATIVES
    bool derivcheck = false;
    if (derivcheck) {
      int nranks = sampler->numBatches();
      for (int pid = 0; pid < nranks; pid++) {
        if ( pid == sampler->batchID() ) {
          for (int i = sampler->start(); i < sampler->numMySamples(); i++) {
            *outStream << "Sample " << i << "  Rank " << sampler->batchID() << "\n";
            *outStream << "(" << sampler->getMyPoint(i)[0] << ", "
                              << sampler->getMyPoint(i)[1] << ", "
                              << sampler->getMyPoint(i)[2] << ", "
                              << sampler->getMyPoint(i)[3] << ")\n";
            pcon->setParameter(sampler->getMyPoint(i));
            pcon->checkSolve(*up,*zp,*cp,print,*outStream);
            robj->setParameter(sampler->getMyPoint(i));
            *outStream << "\n";
            robj->checkGradient(*zp,*gzp,*yzp,print,*outStream);
            robj->checkHessVec(*zp,*gzp,*yzp,print,*outStream);
            *outStream << "\n\n";
          }
        }
        comm->barrier();
      }
      RealT tol(1e-10), gam(0.1);
      auto yr = y->clone();
      yr->randomize(-100.0,100.0);
      auto py = y->clone();
      auto pc = y->dual().clone();
      auto sy = y->clone();
      auto e  = y->clone();
      sy->set(*yr);
      sy->scale(1.0/gam);
      phi1->prox(*py,*yr,gam,tol);
      phi1->conjugateProx(*pc,sy->dual(),1.0/gam,tol);
      e->set(*yr);
      e->axpy(-1.0,*py);
      e->axpy(-gam,pc->dual());
      *outStream0 << "Test Proximity Operator"  << std::endl;
      *outStream0 << "  Norm of y:       "      << yr->norm() << std::endl;
      *outStream0 << "  Norm of prox(y): "      << py->norm() << std::endl;
      *outStream0 << "  Norm of prox*(y/gam): " << pc->norm() << std::endl;
      *outStream0 << "  Prox Error:      "      << e->norm() << std::endl;
      *outStream0 << std::endl;
      phi1->gradient(*pc,*yr,tol);
      RealT phi1yr = phi1->value(*yr,tol);
      RealT phi1st = phi1->conjugateValue(*pc,tol);
      RealT dot    = pc->apply(*yr);
      *outStream0 << "Test Conjugate Value" << std::endl;
      *outStream0 << "  Value:            " << phi1yr << std::endl;
      *outStream0 << "  Conjugate Value:  " << phi1st << std::endl;
      *outStream0 << "  Product:          " << dot << std::endl;
      *outStream0 << "  Error:            " << std::abs(dot-phi1yr-phi1st) << std::endl;
      *outStream0 << std::endl;
      f1->checkApplyJacobian(*zp,*yzp,*yr,true,*outStream0);
      f1->checkAdjointConsistencyJacobian(*pc,*yzp,*zp,true,*outStream0);
      f1->checkApplyAdjointHessian(*zp,*pc,*yzp,*gzp,true,*outStream0);
    }
    /*************************************************************************/
    /************* RUN OPTIMIZATION ******************************************/
    /*************************************************************************/
    // READ IN XML INPUT
    std::string filename = "input.xml";
    auto parlist = ROL::getParametersFromXmlFile( filename );
    // DEFINE ALGORITHM
    ROL::TypeN::TrustRegionAlgorithm<RealT> algo(*parlist);
    // RUN OPTIMIZATION
    zp->zero();
    algo.run(*zp, *f0, *phi0, *f1, *phi1, *y, *outStream0);
    /*************************************************************************/
    /************* PRINT CONTROL AND STATE TO SCREEN *************************/
    /*************************************************************************/
    *outStream0 << std::endl;
    for ( int i = 0; i < nx+2; i++ ) {
      *outStream0 << std::scientific << std::setprecision(10);
      *outStream0 << std::setw(20) << std::left << (RealT)i/((RealT)nx+1.0);
      *outStream0 << std::setw(20) << std::left << (*z_ptr)[i];
      *outStream0 << std::endl;
    }
  }
  catch (std::logic_error& err) {
    *outStream << err.what() << std::endl;
    errorFlag = -1000;
  }; // end try

  comm->barrier();
  if (errorFlag != 0)
    std::cout << "End Result: TEST FAILED\n";
  else
    std::cout << "End Result: TEST PASSED\n";

  return 0;
}
