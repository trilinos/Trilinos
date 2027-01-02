// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef ROL_PARETOSAMPLER_HPP
#define ROL_PARETOSAMPLER_HPP

#include <algorithm>
#include <ctime>
#include <numeric>
#include <random>
#include <vector>

#include "ROL_StatusTest.hpp"
#include "ROL_MultiObjectiveFactory.hpp"
#include "ROL_UniformSimplexGenerator.hpp"
#include "ROL_Equispaced2dGenerator.hpp"

namespace ROL {

template<typename Real>
class ParetoSampler {
private:
  const Ptr<BatchManager<Real>> bman_;
  std::vector<ParetoData<Real>> samples_;
  std::vector<std::string>      labels_;

public:
  ParetoSampler(const Ptr<BatchManager<Real>>& bman = nullPtr)
    : bman_(bman==nullPtr ? makePtr<BatchManager<Real>>() : bman) {}

  void run(const Ptr<MultiObjectiveFactory<Real>>& factory,
           ParameterList& parlist,
           std::ostream& outStream = std::cout,
           const Ptr<StatusTest<Real>> &status = nullPtr,
           bool combineStatus = true,
           bool reset = false) {
    if (reset) samples_.clear();
    const Real zero(0), one(1);
    const unsigned nobj = factory->getNumObjectives();
    const int batchid = bman_->batchID();
    const int nbatch = bman_->numBatches();
    // Compute endpoints
    labels_ = factory->getObjectiveLabels();
    auto x0 = factory->getOptimizationVector()->clone();
    x0->set(*factory->getOptimizationVector());
    const bool initGuess = !parlist.sublist("Multi-Objective").sublist("Pareto Sampler").get("Warm Start",false);
    auto pdsol = factory->getEndPoints(parlist,outStream,initGuess,x0,status,combineStatus);
    int frac   = nobj / nbatch;
    int rem    = nobj % nbatch;
    int N      = frac + ((batchid < rem) ? 1 : 0);
    int offset = 0;
    for (int i = 0; i < batchid; ++i) offset += frac + ((i < rem) ? 1 : 0);
    for (int i = 0; i < N; ++i) samples_.push_back(pdsol[offset+i]);
    // Compute random samples
    const int nsamp = parlist.sublist("Multi-Objective").sublist("Pareto Sampler").get("Number of Points",10);
    const bool useTrig = parlist.sublist("Multi-Objective").sublist("Pareto Sampler").get("Use Trigonometric Spacing",false);
    if (nobj > 1u && nsamp > 0) {
      Ptr<SampleGenerator<Real>> sampler;
      if (nobj == 2u) sampler = makePtr<Equispaced2dGenerator<Real>>(nsamp,bman_,useTrig);
      else            sampler = makePtr<UniformSimplexGenerator<Real>>(nsamp,nobj,bman_);
      std::vector<Real> fail(sampler->numMySamples(),zero), lam(nobj);
      Real tottime(0);
      for (int i = 0; i < sampler->numMySamples(); ++i) {
        // Generate simplex sample
        lam = sampler->getMyPoint(i);
        // Solve scalarized problem
        auto problem = factory->makeScalarProblem(lam,parlist,outStream,initGuess,x0,status,combineStatus);
        //x0->randomize(1.0,2.0);
        problem->finalize(false,true,outStream);
        //problem->check(true,outStream,x0,0.1);
        auto solver = makePtr<Solver<Real>>(problem,parlist);
        auto timer = std::clock();
        solver->solve(outStream,status,combineStatus);
        Real time = static_cast<Real>(std::clock()-timer)/static_cast<Real>(CLOCKS_PER_SEC);
        outStream << "Optimization Time: " << time << " seconds" << std::endl;
        tottime += time;
        fail[i] = solver->getAlgorithmState()->statusFlag==EXITSTATUS_CONVERGED ? zero : one;
        // Store Pareto data
        auto x = factory->getOptimizationVector();
        auto val = factory->evaluateObjectiveVector(*x);
        ParetoData<Real> pd(x,lam,val,solver->getAlgorithmState()->statusFlag);
        samples_.push_back(pd);
      }
      Real nfail = std::reduce(fail.begin(),fail.end()), gtime(0), gfail(0);
      bman_->sumAll(&tottime,&gtime,1);
      bman_->sumAll(&nfail,&gfail,1);
      if (bman_->batchID()==0) {
        outStream << std::endl;
        outStream << "ROL::ParetoSampler Performance Summary" << std::endl;
        outStream << "  Total Number of Samples:        " << nsamp << std::endl;
        outStream << "  Total Number of Batches:        " << nbatch << std::endl;
        outStream << "  Total Time:                     " << gtime << " seconds" << std::endl;
        outStream << "  Average Time Per Sample:        " << gtime / static_cast<Real>(nsamp) << " seconds" << std::endl;
        outStream << "  Average Time Per Batch:         " << gtime / static_cast<Real>(nbatch) << " seconds" << std::endl;
        outStream << "  Total Number of Failed Samples: " << gfail << std::endl;
        outStream << std::endl;
      }
    }
  }

  void print(std::string file, bool printColumnHeader=false) const {
    // Gather data to root batch
    const unsigned nobj = samples_[0].values.size();
    const unsigned nsamp = samples_.size();
    const unsigned lsize = nobj*nsamp;
    std::vector<Real> val(lsize);
    for (unsigned i=0; i<nsamp; ++i) {
      for (unsigned j=0; j<nobj; ++j) val[i*nobj+j] = samples_[i].values[j];
    }
    Real lcnt(nsamp), gcnt(0);
    bman_->sumAll(&lcnt,&gcnt,1);
    const unsigned nsampg = (unsigned)gcnt;
    const unsigned gsize = nobj*nsampg;
    std::vector<Real> valg(gsize);
    bman_->gather(&val[0],lsize,&valg[0],gsize,0);
    // Print to out stream
    if (bman_->batchID()==0) {
      std::ofstream os;
      os.open(file);
      os << std::scientific << std::setprecision(15);
      if (printColumnHeader) {
        for (unsigned j=0; j<nobj; ++j)
          os << std::right << std::setw(25) << labels_[j];
        os << std::endl;
      }
      for (unsigned i=0; i<nsampg; ++i) {
        for (unsigned j=0; j<nobj; ++j) os << std::right << std::setw(25) << valg[i*nobj+j];
        os << std::endl;
      }
      os.close();
    }
  }

  const std::vector<ParetoData<Real>>& getParetoData() const {
    return samples_;
  }

};

}

#endif
