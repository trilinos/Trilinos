// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/*! \file  test_03.cpp
    \brief Test ROL::OED::GreedyObjectiveRiskNeutral and the risk-neutral greedy algorithms
           (GreedyAlgorithmRiskNeutral{A,C,D,E,I}).
*/

#include "ROL_StdObjective.hpp"
#include "ROL_ConstraintFromObjective.hpp"
#include "ROL_SingletonVector.hpp"
#include "ROL_BatchManager.hpp"
#include "ROL_UserInputGenerator.hpp"
#include "ROL_Stream.hpp"

#include "ROL_OED_GreedyAlgorithm.hpp"
#include "ROL_OED_Factory.hpp"
#include "ROL_OED_StdMomentOperator.hpp"

#include "ROL_GlobalMPISession.hpp"

#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <iostream>

template<typename Real>
class PolynomialModel : public ROL::StdObjective<Real> {
private:
  const unsigned deg_;

public:
  PolynomialModel(unsigned deg = 2) : deg_(deg) {}

  Real value(const std::vector<Real> &theta, Real &tol) override {
    Real val(0), xpow(1);
    for (unsigned i = 0; i <= deg_; ++i) {
      val  += theta[i] * xpow;
      xpow *= ROL::Objective<Real>::getParameter()[0];
    }
    return val;
  }

  void gradient(std::vector<Real> &g, const std::vector<Real> &theta, Real &tol) override {
    Real xpow(1);
    for (unsigned i = 0; i <= deg_; ++i) {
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

typedef double RealT;

int main(int argc, char *argv[]) {

  ROL::GlobalMPISession mpiSession(&argc, &argv);

  int iprint = argc - 1;
  ROL::Ptr<std::ostream> outStream;
  ROL::nullstream bhs;
  if (iprint > 0)
    outStream = ROL::makePtrFromRef(std::cout);
  else
    outStream = ROL::makePtrFromRef(bhs);

  int errorFlag = 0;
  const RealT errtol = static_cast<RealT>(1e2)*std::sqrt(ROL::ROL_EPSILON<RealT>());

  try {
    // Candidate experiments: x_i in [-1, 1], shared by both parameter samples.
    const int deg = 3, nsamp = 21;
    std::ofstream ptfile("points_03.txt"), wtfile("weights_03.txt");
    for (int i = 0; i < nsamp; ++i) {
      ptfile << static_cast<RealT>(2*i)/static_cast<RealT>(nsamp-1) - static_cast<RealT>(1) << std::endl;
      wtfile << static_cast<RealT>(1)/static_cast<RealT>(nsamp) << std::endl;
    }
    ptfile.close();
    wtfile.close();
    auto bman    = ROL::makePtr<ROL::BatchManager<RealT>>();
    auto sampler = ROL::makePtr<ROL::UserInputGenerator<RealT>>("points_03.txt","weights_03.txt",nsamp,1,bman);
    auto theta   = ROL::makePtr<ROL::StdVector<RealT>>(deg+1,1);
    auto model   = ROL::makePtr<PolynomialModel<RealT>>(deg);

    // Two "samples" with different information: homoscedastic and heteroscedastic noise.
    auto type = ROL::OED::StringToRegressionType("Least Squares");
    auto P  = ROL::makePtr<RegularizationOperator<RealT>>(1e-2);
    auto M1 = ROL::makePtr<ROL::OED::StdMomentOperator<RealT>>(type,ROL::nullPtr);
    auto M2 = ROL::makePtr<ROL::OED::StdMomentOperator<RealT>>(type,ROL::makePtr<PolynomialNoise<RealT>>(3.0));
    M1->setPerturbation(P);
    M2->setPerturbation(P);
    M1->generateFactors(model,theta,sampler);
    M2->generateFactors(model,theta,sampler);

    ROL::ParameterList list;
    list.sublist("OED").set("Optimality Type","D");
    auto factory = ROL::makePtr<ROL::OED::Factory<RealT>>(model,sampler,theta,M1,list);
    auto wfull = factory->createDesignVector(); wfull->setScalar(1);
    auto wpart = factory->createDesignVector(); wpart->setScalar(1);
    const unsigned ind = 4;
    (*ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(wpart)->getVector())[ind] = 0;

    // 1. One objective with weight 1 reproduces D-optimality, with a logarithmic increment.
    for (bool del : {false, true}) {
      auto d  = ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M1,del);
      auto rn = ROL::makePtr<ROL::OED::GreedyObjectiveRiskNeutral<RealT>>(
          std::vector<ROL::Ptr<ROL::OED::GreedyObjective<RealT>>>{d}, std::vector<RealT>{1});
      auto& w = del ? *wfull : *wpart;
      d->update(w); rn->update(w);
      const RealT inc = d->computeIncrement(w,ind);
      const RealT logInc = del ? -std::log(1-inc) : std::log(1+inc);
      const RealT err = std::max(std::abs(rn->value(w)-d->value(w)), std::abs(rn->computeIncrement(w,ind)-logInc));
      *outStream << "  single sample, " << (del ? "deletion" : "addition") << ": error " << err << std::endl;
      if (err > errtol) errorFlag++;
    }

    // 2. Two weighted objectives: the value is the weighted sum, and the increment is the change
    //    in value from adding (removing) experiment ind.
    const std::vector<RealT> wts{0.3, 0.7};
    for (bool del : {false, true}) {
      std::vector<ROL::Ptr<ROL::OED::GreedyObjective<RealT>>> objs{
          ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M1,del),
          ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M2,del)};
      auto rn = ROL::makePtr<ROL::OED::GreedyObjectiveRiskNeutral<RealT>>(objs,wts);
      rn->update(*wpart);
      const RealT vpart = rn->value(*wpart);
      RealT vsum(0);
      for (unsigned k = 0; k < 2; ++k) { objs[k]->update(*wpart); vsum += wts[k]*objs[k]->value(*wpart); }
      rn->update(*wfull);
      const RealT vfull = rn->value(*wfull);
      rn->update(del ? *wfull : *wpart);
      const RealT inc = rn->computeIncrement(del ? *wfull : *wpart,ind);
      // Value is -sum w log det: adding ind lowers it by inc; removing ind raises it by inc.
      const RealT err = std::max(std::abs(vpart-vsum), std::abs((vpart-vfull)-inc));
      *outStream << "  two samples, " << (del ? "deletion" : "addition") << ": value " << vfull
                 << ", increment " << inc << ", error " << err << std::endl;
      if (err > errtol) errorFlag++;
    }

    // 3. Greedy addition: the first selected experiment maximizes the weighted log det increment.
    list.sublist("OED").sublist("Greedy").set("Use Deletion",false);
    auto cost = factory->createDesignVector(); cost->setScalar(1);
    std::vector<ROL::Ptr<ROL::OED::GreedyObjective<RealT>>> objs{
        ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M1,false),
        ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M2,false)};
    auto design = ROL::OED::GreedyAlgorithmRiskNeutral<RealT,unsigned>(objs,wts,cost,4.0,list,ROL::nullPtr,*outStream);
    const auto& wd = *ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(design)->getVector();
    RealT nsel(0);
    for (auto v : wd) nsel += v;
    auto rn = ROL::makePtr<ROL::OED::GreedyObjectiveRiskNeutral<RealT>>(objs,wts);
    auto wzero = factory->createDesignVector(); wzero->zero();
    rn->update(*wzero);
    int best = -1; RealT bestInc(0);
    for (int i = 0; i < nsamp; ++i) {
      const RealT inc = rn->computeIncrement(*wzero,i);
      if (best < 0 || inc > bestInc) { best = i; bestInc = inc; }
    }
    // Brute force over single-experiment designs. The candidates are symmetric in x, so several
    // can tie; compare values, and accept any maximizer.
    std::vector<RealT> brute(nsamp);
    RealT bestBrute(-1e300);
    for (int i = 0; i < nsamp; ++i) {
      auto wi = factory->createDesignVector(); wi->zero();
      (*ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(wi)->getVector())[i] = 1;
      rn->update(*wi);
      brute[i] = -rn->value(*wi);
      bestBrute = std::max(bestBrute, brute[i]);
    }
    rn->update(*wzero);
    const RealT v0 = -rn->value(*wzero);
    bool designHasMaximizer = false;
    int numMaximizers = 0;
    for (int i = 0; i < nsamp; ++i) {
      if (bestBrute - brute[i] <= errtol*std::max(RealT(1),std::abs(bestBrute))) {
        ++numMaximizers;
        designHasMaximizer = designHasMaximizer || wd[i] == 1;
      }
    }
    const RealT incErr = std::abs((v0 + bestInc) - bestBrute);
    *outStream << "  greedy: " << nsel << " experiments selected; " << numMaximizers << " candidates maximize the"
               << " first-step value; |value(0) + max increment - best value| = " << incErr
               << "; design contains a maximizer: " << designHasMaximizer << std::endl;
    if (std::abs(nsel-4) > errtol || incErr > errtol*std::max(RealT(1),std::abs(bestBrute)) ||
        bestBrute - brute[best] > errtol*std::max(RealT(1),std::abs(bestBrute)) || !designHasMaximizer) errorFlag++;

    // 4. GreedyAlgorithmRiskNeutralD (one model, observation, parameter, and moment operator per
    //    sample) gives the same design as the objective-based path above.
    // A scalar-output model as a constraint, the way the objective-based API wraps it.
    ROL::Ptr<ROL::Constraint<RealT>> cmodel = ROL::makePtr<ROL::ConstraintFromObjective<RealT>>(model);
    ROL::Ptr<ROL::Vector<RealT>> obs = ROL::makePtr<ROL::SingletonVector<RealT>>();
    auto C1 = ROL::makePtr<ROL::OED::StdMomentOperator<RealT>>(type,ROL::nullPtr);
    auto C2 = ROL::makePtr<ROL::OED::StdMomentOperator<RealT>>(type,ROL::makePtr<PolynomialNoise<RealT>>(3.0));
    C1->setPerturbation(P);
    C2->setPerturbation(P);
    auto cdesign = ROL::OED::GreedyAlgorithmRiskNeutralD<RealT,unsigned>(
        std::vector<ROL::Ptr<ROL::Constraint<RealT>>>{cmodel,cmodel}, std::vector<ROL::Ptr<ROL::Vector<RealT>>>{obs,obs},
        sampler, std::vector<ROL::Ptr<ROL::Vector<RealT>>>{theta,theta},
        std::vector<ROL::Ptr<ROL::OED::MomentOperator<RealT>>>{C1,C2}, wts, cost, 4.0, list, ROL::nullPtr, *outStream);
    auto cdiff = cdesign->clone(); cdiff->set(*cdesign); cdiff->axpy(-1,*design);
    *outStream << "  GreedyAlgorithmRiskNeutralD: design difference " << cdiff->norm() << std::endl;
    if (cdiff->norm() > errtol) errorFlag++;

    // 5. Nonuniform costs, one sample with weight 1: the greedy step ranks candidates by the log
    //    determinant ratio per unit cost, which can differ from GreedyObjectiveD's (ratio - 1) per
    //    unit cost (here GreedyObjectiveD selects a different design).
    auto ncost = factory->createDesignVector();
    {
      auto& cd = *ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(ncost)->getVector();
      for (int i = 0; i < nsamp; ++i)
        cd[i] = 0.2 + 1.6*std::abs(static_cast<RealT>(2*i)/static_cast<RealT>(nsamp-1) - static_cast<RealT>(1));
    }
    const auto& cd = *ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(ncost)->getVector();
    auto d2  = ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M2,false);
    auto rn2 = ROL::makePtr<ROL::OED::GreedyObjectiveRiskNeutral<RealT>>(
        std::vector<ROL::Ptr<ROL::OED::GreedyObjective<RealT>>>{d2}, std::vector<RealT>{1});
    auto rdesign = ROL::OED::GreedyAlgorithmRiskNeutral<RealT,unsigned>(
        std::vector<ROL::Ptr<ROL::OED::GreedyObjective<RealT>>>{d2}, std::vector<RealT>{1}, ncost, 2.0, list,
        ROL::nullPtr, *outStream);
    auto ddesign = ROL::OED::GreedyAlgorithm<RealT,unsigned>(d2, ncost, 2.0, list, ROL::nullPtr, *outStream);
    rn2->update(*wzero);
    int bestPerCost = -1; RealT bestRatio(0);
    for (int i = 0; i < nsamp; ++i) {
      const RealT r = rn2->computeIncrement(*wzero,i) / cd[i];
      if (bestPerCost < 0 || r > bestRatio) { bestPerCost = i; bestRatio = r; }
    }
    const auto& rd = *ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(rdesign)->getVector();
    const auto& dd = *ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(ddesign)->getVector();
    *outStream << "  nonuniform cost: risk-neutral selects";
    for (int i = 0; i < nsamp; ++i) if (rd[i] == 1) *outStream << " " << i;
    *outStream << ", GreedyObjectiveD selects";
    for (int i = 0; i < nsamp; ++i) if (dd[i] == 1) *outStream << " " << i;
    *outStream << "; best log ratio per cost: " << bestPerCost << std::endl;
    // The designs must differ. This check flips if GreedyObjectiveD adopts the log ratio too.
    bool sameDesign = true;
    for (int i = 0; i < nsamp; ++i) sameDesign = sameDesign && (rd[i] == dd[i]);
    if (rd[bestPerCost] != 1 || sameDesign) errorFlag++;

    // 6. GreedyAlgorithmRiskNeutral{A,C,E,I}, with nonuniform costs:
    //    a. one sample with weight 1 gives the same design as the single-sample algorithm, since
    //       for these criteria the risk-neutral increment equals the single-sample increment;
    //    b. two weighted samples give the same design as GreedyAlgorithmRiskNeutral applied to
    //       objectives built by hand.
    {
      auto makeOp = [&](bool hetero) {
        auto M = ROL::makePtr<ROL::OED::StdMomentOperator<RealT>>(type,
            hetero ? ROL::makePtr<PolynomialNoise<RealT>>(3.0) : ROL::Ptr<PolynomialNoise<RealT>>());
        M->setPerturbation(P);
        return M;
      };
      using Op   = ROL::Ptr<ROL::OED::MomentOperator<RealT>>;
      using Obj  = ROL::Ptr<ROL::OED::GreedyObjective<RealT>>;
      using Vecs = std::vector<ROL::Ptr<ROL::Vector<RealT>>>;
      ROL::Ptr<ROL::Vector<RealT>> copt = ROL::makePtr<ROL::StdVector<RealT>>(ROL::makePtr<std::vector<RealT>>(std::vector<RealT>{1.0,0.5,0.25,0.125}));
      const std::vector<RealT> tweight(deg+1,1);
      const RealT budget = 2.0;
      // Single-sample algorithm.
      auto runSingle = [&](char crit, const Op& M) -> ROL::Ptr<ROL::Vector<RealT>> {
        switch (crit) {
          case 'A': return ROL::OED::GreedyAlgorithmA<RealT,unsigned>(cmodel,obs,sampler,theta,M,ncost,budget,list,ROL::nullPtr,*outStream);
          case 'C': return ROL::OED::GreedyAlgorithmC<RealT,unsigned>(cmodel,obs,sampler,theta,M,copt,ncost,budget,list,ROL::nullPtr,*outStream);
          case 'E': return ROL::OED::GreedyAlgorithmE<RealT,unsigned>(cmodel,obs,sampler,theta,M,ncost,budget,list,ROL::nullPtr,*outStream);
          default:  return ROL::OED::GreedyAlgorithmI<RealT,unsigned>(cmodel,obs,sampler,theta,M,cmodel,obs,sampler,ncost,budget,list,ROL::nullPtr,*outStream);
        }
      };
      // Risk-neutral algorithm over the given moment operators (one per sample).
      auto runRiskNeutral = [&](char crit, const std::vector<Op>& Ms, const std::vector<RealT>& w) -> ROL::Ptr<ROL::Vector<RealT>> {
        const std::vector<ROL::Ptr<ROL::Constraint<RealT>>> models(Ms.size(),cmodel);
        const Vecs obsv(Ms.size(),obs), thetav(Ms.size(),theta);
        switch (crit) {
          case 'A': return ROL::OED::GreedyAlgorithmRiskNeutralA<RealT,unsigned>(models,obsv,sampler,thetav,Ms,w,ncost,budget,list,ROL::nullPtr,*outStream);
          case 'C': return ROL::OED::GreedyAlgorithmRiskNeutralC<RealT,unsigned>(models,obsv,sampler,thetav,Ms,w,copt,ncost,budget,list,ROL::nullPtr,*outStream);
          case 'E': return ROL::OED::GreedyAlgorithmRiskNeutralE<RealT,unsigned>(models,obsv,sampler,thetav,Ms,w,ncost,budget,list,ROL::nullPtr,*outStream);
          default:  return ROL::OED::GreedyAlgorithmRiskNeutralI<RealT,unsigned>(models,obsv,sampler,thetav,Ms,w,cmodel,obs,sampler,ncost,budget,list,ROL::nullPtr,*outStream);
        }
      };
      // Objective for one sample, built by hand.
      auto makeObj = [&](char crit, const Op& M) -> Obj {
        M->generateFactors(cmodel,theta,obs,sampler);
        auto ts = ROL::makePtr<ROL::OED::TraceSampler<RealT>>(theta);
        switch (crit) {
          case 'A': return ROL::makePtr<ROL::OED::GreedyObjectiveA<RealT>>(M,ts,tweight,false);
          case 'C': return ROL::makePtr<ROL::OED::GreedyObjectiveC<RealT>>(M,copt,false);
          case 'E': return ROL::makePtr<ROL::OED::GreedyObjectiveE<RealT>>(M,false,0,-1.0);
          default:  return ROL::makePtr<ROL::OED::GreedyObjectiveI<RealT>>(M,
                        ROL::makePtr<ROL::OED::Factors<RealT>>(cmodel,theta,obs,sampler),sampler,ts,tweight,false);
        }
      };
      auto diff = [](const ROL::Vector<RealT>& a, const ROL::Vector<RealT>& b) {
        auto d = a.clone(); d->set(a); d->axpy(-1,b); return d->norm();
      };
      // GreedyObjectiveE starts its power iterations from a random vector, and from an empty
      // design many E-increments tie, so its designs depend on the random state: reseed before
      // each pair of runs that must agree (both construct their objectives in the same order).
      for (char crit : {'A','C','E','I'}) {
        std::srand(1234);
        auto single = runSingle(crit,makeOp(true));
        std::srand(1234);
        auto oneSample    = runRiskNeutral(crit,{makeOp(true)},{1.0});
        std::srand(4321);
        auto twoSamples    = runRiskNeutral(crit,{makeOp(false),makeOp(true)},wts);
        std::srand(4321);
        auto hand   = ROL::OED::GreedyAlgorithmRiskNeutral<RealT,unsigned>(
            std::vector<Obj>{makeObj(crit,makeOp(false)),makeObj(crit,makeOp(true))},wts,ncost,budget,list,ROL::nullPtr,*outStream);
        const RealT e1 = diff(*oneSample,*single), e2 = diff(*twoSamples,*hand);
        RealT nselTwo(0);
        for (auto v : *ROL::staticPtrCast<ROL::ProbabilityVector<RealT>>(twoSamples)->getVector()) nselTwo += v;
        *outStream << "  GreedyAlgorithmRiskNeutral" << crit << ": one sample vs. GreedyAlgorithm" << crit
                   << " difference " << e1 << "; two samples vs. hand-built objectives difference " << e2
                   << "; " << nselTwo << " experiments selected" << std::endl;
        if (e1 > errtol || e2 > errtol || nselTwo < 1) errorFlag++;
      }
      // Mismatched sizes are rejected.
      bool threw = false;
      try { runRiskNeutral('A',{makeOp(false),makeOp(true)},{1.0}); }
      catch (const std::invalid_argument&) { threw = true; }
      *outStream << "  GreedyAlgorithmRiskNeutralA rejects mismatched sizes: " << threw << std::endl;
      if (!threw) errorFlag++;
    }

    // 7. Invalid inputs are rejected with std::invalid_argument.
    {
      using Obj = ROL::OED::GreedyObjective<RealT>;
      auto add = ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M1,false);
      auto del = ROL::makePtr<ROL::OED::GreedyObjectiveD<RealT>>(M1,true);
      const std::vector<std::pair<std::string,std::pair<std::vector<ROL::Ptr<Obj>>,std::vector<RealT>>>> bad{
        {"no objectives",           {{},          {}}},
        {"size mismatch",           {{add},       {0.5,0.5}}},
        {"nonpositive weight",      {{add,add},   {1.0,0.0}}},
        {"null objective",          {{add,ROL::nullPtr}, {0.5,0.5}}},
        {"mixed addition/deletion", {{add,del},   {0.5,0.5}}}};
      for (const auto& [what, input] : bad) {
        bool threw = false;
        try { ROL::OED::GreedyObjectiveRiskNeutral<RealT>(input.first,input.second); }
        catch (const std::invalid_argument&) { threw = true; }
        *outStream << "  rejects " << what << ": " << threw << std::endl;
        if (!threw) errorFlag++;
      }
    }
  }

  catch (std::logic_error& err) {
    *outStream << err.what() << "\n";
    errorFlag = -1000;
  };

  if (errorFlag != 0) std::cout << "End Result: TEST FAILED\n";
  else                std::cout << "End Result: TEST PASSED\n";

  return 0;
}
