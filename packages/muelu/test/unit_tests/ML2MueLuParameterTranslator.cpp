// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_ScalarTraits.hpp>

#include <MueLu_config.hpp>

#include <MueLu_TestHelpers.hpp>
#include <MueLu_Version.hpp>

#include <MueLu_ML2MueLuParameterTranslator.hpp>
#include <MueLu_ParameterListInterpreter.hpp>

namespace MueLuTests {

bool compareLists(Teuchos::ParameterList& L1, Teuchos::ParameterList& L2) {
  return Teuchos::haveSameValuesSorted(L1, L2, true);
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, SA) {
  // SetDefaults(SA)
  Teuchos::ParameterList List, goldList;
  MueLu::ML2MueLuParameterTranslator::SetDefaults("SA", List);

  // Gold list
  goldList.set("parameterlist: syntax", "ml");
  goldList.set("default values", "SA");
  goldList.set("max levels", 10);
  goldList.set("prec type", "MGV");
  goldList.set("increasing or decreasing", "increasing");
  goldList.set("aggregation: type", "Uncoupled-MIS");
  goldList.set("aggregation: damping factor", 1.333);
  goldList.set("eigen-analysis: type", "cg");
  goldList.set("eigen-analysis: iterations", 10);
  goldList.set("smoother: sweeps", 2);
  goldList.set("smoother: damping factor", 1.0);
  goldList.set("smoother: pre or post", "both");
  goldList.set("smoother: type", "symmetric Gauss-Seidel");
  goldList.set("coarse: type", "Amesos-KLU");
  goldList.set("coarse: max size", 128);
  goldList.set("coarse: pre or post", "post");
  goldList.set("coarse: sweeps", 1);
  goldList.set("coarse: split communicator", false);

  TEST_EQUALITY(compareLists(List, goldList), true);
}  // SA

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, SA_plus_translate) {
  // SetDefaults(SA)
  Teuchos::ParameterList List, goldList, dummy;
  MueLu::ML2MueLuParameterTranslator::SetDefaults("SA", List);

  std::string syntaxStr = "parameterlist: syntax";
  TEST_EQUALITY(List.isParameter(syntaxStr), true);
  std::string listStr = List.get<std::string>(syntaxStr);
  TEST_EQUALITY(listStr, "ml");

  List.remove(syntaxStr);
  List = *MueLu::ML2MueLuParameterTranslator::translate(List, "");

  std::cout << "\n-----------------------\n"
            << List << std::endl;

  // gold list
  goldList.set("aggregation: type", "uncoupled");
  goldList.set("aggregation: backend", "host");
  goldList.set("aggregation: match ML phase1", true);
  goldList.set("aggregation: match ML phase2a", true);
  goldList.set("aggregation: match ML phase2b", true);
  goldList.set("aggregation: use ml scaling of drop tol", true);
  goldList.set("max levels", 10);
  goldList.set("cycle type", "V");
  goldList.set("sa: damping factor", 1.333);
  goldList.set("sa: diagonal replacement tolerance", 0.);
  goldList.set("sa: eigenvalue estimate num iterations", 10);
  goldList.set("smoother: type", "RELAXATION");
  goldList.set("smoother: pre or post", "both");
  goldList.set("repartition: partitioner", "zoltan");
  goldList.set("repartition: remap parts", false);
  goldList.set("repartition: start level", 2);
  goldList.set("repartition: put on single proc", 5000);
  goldList.set("coarse: type", "klu");
  goldList.set("coarse: max size", 128);
  goldList.sublist("smoother: params").set("relaxation: type", "Symmetric Gauss-Seidel");
  goldList.sublist("smoother: params").set("relaxation: sweeps", 2);
  goldList.sublist("smoother: params").set("relaxation: damping factor", 1.0);
  goldList.set("coarse: params", dummy);

  std::cout << "\n-----------------------\n"
            << goldList << std::endl;

  TEST_EQUALITY(compareLists(List, goldList), true);

}  // SA_plus_translate

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, SA_plus_translate_plus_MueLu) {
  // SetDefaults(SA)
  Teuchos::ParameterList List, goldList, dummy;
  MueLu::ML2MueLuParameterTranslator::SetDefaults("SA", List);

  std::string syntaxStr = "parameterlist: syntax";
  TEST_EQUALITY(List.isParameter(syntaxStr), true);
  std::string listStr = List.get<std::string>(syntaxStr);
  TEST_EQUALITY(listStr, "ml");

  List.remove(syntaxStr);
  List.set("aggregation: strength-of-connection: measure", "unscaled");

  List = *MueLu::ML2MueLuParameterTranslator::translate(List, "");

  std::cout << "\n-----------------------\n"
            << List << std::endl;

  // gold list
  goldList.set("aggregation: type", "uncoupled");
  goldList.set("aggregation: backend", "host");
  goldList.set("aggregation: match ML phase1", true);
  goldList.set("aggregation: match ML phase2a", true);
  goldList.set("aggregation: match ML phase2b", true);
  goldList.set("aggregation: use ml scaling of drop tol", true);
  goldList.set("aggregation: strength-of-connection: measure", "unscaled");
  goldList.set("max levels", 10);
  goldList.set("cycle type", "V");
  goldList.set("sa: damping factor", 1.333);
  goldList.set("sa: diagonal replacement tolerance", 0.);
  goldList.set("sa: eigenvalue estimate num iterations", 10);
  goldList.set("smoother: type", "RELAXATION");
  goldList.set("smoother: pre or post", "both");
  goldList.set("repartition: start level", 2);
  goldList.set("repartition: put on single proc", 5000);
  goldList.set("repartition: partitioner", "zoltan");
  goldList.set("repartition: remap parts", false);
  goldList.set("coarse: type", "klu");
  goldList.set("coarse: max size", 128);
  goldList.sublist("smoother: params").set("relaxation: type", "Symmetric Gauss-Seidel");
  goldList.sublist("smoother: params").set("relaxation: sweeps", 2);
  goldList.sublist("smoother: params").set("relaxation: damping factor", 1.0);
  goldList.set("coarse: params", dummy);

  std::cout << "\n-----------------------\n"
            << goldList << std::endl;

  TEST_EQUALITY(compareLists(List, goldList), true);

}  // SA_plus_translate

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, Maxwell1_translate) {
  Teuchos::ParameterList List, goldList, dummy;
  MueLu::ML2MueLuParameterTranslator::SetDefaults("Maxwell", List);

  std::string syntaxStr = "parameterlist: syntax";
  TEST_EQUALITY(List.isParameter(syntaxStr), true);
  std::string listStr = List.get<std::string>(syntaxStr);
  TEST_EQUALITY(listStr, "ml");

  List.remove(syntaxStr);

  List = *MueLu::ML2MueLuParameterTranslator::translate(List, "Maxwell");

  std::cout << "\n-----------------------\n"
            << List << std::endl;

  // gold list
  goldList.set("maxwell1: nodal smoother fix zero diagonal threshold", 1e-10);

  goldList.sublist("maxwell1: 11list").set("multigrid algorithm", "smoothed reitzinger");
  goldList.sublist("maxwell1: 11list").set("aggregation: type", "uncoupled");
  goldList.sublist("maxwell1: 11list").set("coarse: type", "klu");
  goldList.sublist("maxwell1: 11list").set("cycle type", "V");
  goldList.sublist("maxwell1: 11list").set("smoother: pre or post", "both");
  goldList.sublist("maxwell1: 11list").set("smoother: type", "HIPTMAIR");
  goldList.sublist("maxwell1: 11list").sublist("smoother: params").set("hiptmair: smoother type 1", "CHEBYSHEV");
  goldList.sublist("maxwell1: 11list").sublist("smoother: params").sublist("hiptmair: smoother list 1").set("chebyshev: degree", 4);
  goldList.sublist("maxwell1: 11list").sublist("smoother: params").sublist("hiptmair: smoother list 1").set("chebyshev: ratio eigenvalue", 20.0);
  goldList.sublist("maxwell1: 11list").sublist("smoother: params").set("hiptmair: smoother type 2", "CHEBYSHEV");
  goldList.sublist("maxwell1: 11list").sublist("smoother: params").sublist("hiptmair: smoother list 2").set("chebyshev: degree", 4);
  goldList.sublist("maxwell1: 11list").sublist("smoother: params").sublist("hiptmair: smoother list 2").set("chebyshev: ratio eigenvalue", 20.0);
  goldList.sublist("maxwell1: 11list").set("sa: damping factor", 1.333);
  goldList.sublist("maxwell1: 11list").set("sa: use edge matrix for smoothing", true);
  goldList.sublist("maxwell1: 11list").set("use kokkos refactor", false);
  goldList.sublist("maxwell1: 11list").set("coarse: params", dummy);

  goldList.sublist("maxwell1: 22list").set("use kokkos refactor", false);
  goldList.sublist("maxwell1: 22list").set("max levels", 10);
  goldList.sublist("maxwell1: 22list").set("coarse: max size", 128);
  goldList.sublist("maxwell1: 22list").set("sa: diagonal replacement tolerance", 0.);
  goldList.sublist("maxwell1: 22list").set("sa: eigenvalue estimate num iterations", 10);
  goldList.sublist("maxwell1: 22list").set("aggregation: use ml scaling of drop tol", true);
  goldList.sublist("maxwell1: 22list").set("aggregation: min agg size", 3);
  goldList.sublist("maxwell1: 22list").set("aggregation: match ML phase1", true);
  goldList.sublist("maxwell1: 22list").set("aggregation: match ML phase2a", true);
  goldList.sublist("maxwell1: 22list").set("aggregation: match ML phase2b", true);
  goldList.sublist("maxwell1: 22list").set("tentative: constant column sums", false);
  goldList.sublist("maxwell1: 22list").set("tentative: calculate qr", false);
  goldList.sublist("maxwell1: 22list").set("multigrid algorithm", "unsmoothed");
  goldList.sublist("maxwell1: 22list").set("aggregation: type", "uncoupled");
  goldList.sublist("maxwell1: 22list").set("aggregation: backend", "host");
  goldList.sublist("maxwell1: 22list").set("repartition: partitioner", "zoltan");
  goldList.sublist("maxwell1: 22list").set("repartition: remap parts", false);
  goldList.sublist("maxwell1: 22list").set("smoother: type", "none");
  goldList.sublist("maxwell1: 22list").set("coarse: type", "none");
  goldList.sublist("maxwell1: 22list").set("rap: fix zero diagonals", true);
  goldList.sublist("maxwell1: 22list").set("rap: fix zero diagonals threshold", 1e-10);

  std::cout << "\n-----------------------\n"
            << goldList << std::endl;

  TEST_EQUALITY(compareLists(List, goldList), true);

}  // Maxwell1_translate

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, RefMaxwell) {
  // SetDefaults(SA)
  Teuchos::ParameterList List, goldList;
  MueLu::ML2MueLuParameterTranslator::SetDefaultsRefMaxwell(List);

  // Gold list
  goldList.set("parameterlist: syntax", "ml");
  goldList.set("default values", "RefMaxwell");
  goldList.set("max levels", 10);
  goldList.set("prec type", "MGV");
  goldList.set("increasing or decreasing", "decreasing");
  goldList.set("aggregation: type", "Uncoupled-MIS");
  goldList.set("aggregation: damping factor", 1.333);
  goldList.set("eigen-analysis: type", "cg");
  goldList.set("eigen-analysis: iterations", 10);
  goldList.set("aggregation: edge prolongator drop threshold", 0.0);
  goldList.set("smoother: sweeps", 2);
  goldList.set("smoother: damping factor", 1.0);
  goldList.set("smoother: pre or post", "both");
  goldList.set("smoother: type", "Chebyshev");
  goldList.set("smoother: Hiptmair efficient symmetric", true);
  goldList.set("subsmoother: type", "Chebyshev");
  goldList.set("subsmoother: Chebyshev alpha", 20.0);
  goldList.set("subsmoother: node sweeps", 4);
  goldList.set("subsmoother: edge sweeps", 4);
  goldList.set("coarse: type", "Amesos-KLU");
  goldList.set("coarse: max size", 128);
  goldList.set("coarse: pre or post", "post");
  goldList.set("coarse: sweeps", 1);
  goldList.set("refmaxwell: 11solver", "edge matrix free");
  goldList.set("refmaxwell: 22solver", "multilevel");
  goldList.set("refmaxwell: mode", "additive");
  goldList.set("zero starting solution", false);
  goldList.sublist("refmaxwell: 11list").set("default values", "SA");
  goldList.sublist("refmaxwell: 11list").set("max levels", 10);
  goldList.sublist("refmaxwell: 11list").set("prec type", "MGV");
  goldList.sublist("refmaxwell: 11list").set("increasing or decreasing", "increasing");
  goldList.sublist("refmaxwell: 11list").set("aggregation: type", "Uncoupled");
  goldList.sublist("refmaxwell: 11list").set("aggregation: damping factor", 0.0);
  goldList.sublist("refmaxwell: 11list").set("eigen-analysis: type", "cg");
  goldList.sublist("refmaxwell: 11list").set("eigen-analysis: iterations", 10);
  goldList.sublist("refmaxwell: 11list").set("smoother: sweeps", 0);
  goldList.sublist("refmaxwell: 11list").set("smoother: damping factor", 1.0);
  goldList.sublist("refmaxwell: 11list").set("smoother: pre or post", "both");
  goldList.sublist("refmaxwell: 11list").set("smoother: type", "symmetric Gauss-Seidel");
  goldList.sublist("refmaxwell: 11list").set("coarse: type", "Amesos-KLU");
  goldList.sublist("refmaxwell: 11list").set("coarse: max size", 128);
  goldList.sublist("refmaxwell: 11list").set("coarse: pre or post", "post");
  goldList.sublist("refmaxwell: 11list").set("coarse: sweeps", 1);
  goldList.sublist("refmaxwell: 11list").set("coarse: split communicator", false);
  goldList.sublist("refmaxwell: 11list").set("cycle applications", 1);
  goldList.sublist("refmaxwell: 11list").set("aggregation: threshold", 0.01);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("default values", "SA");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("max levels", 10);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("prec type", "MGV");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("increasing or decreasing", "increasing");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("aggregation: type", "Uncoupled-MIS");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("aggregation: damping factor", 1.333);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("eigen-analysis: type", "cg");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("eigen-analysis: iterations", 10);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("smoother: sweeps", 2);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("smoother: damping factor", 1.0);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("smoother: pre or post", "both");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("smoother: type", "Chebyshev");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("coarse: type", "Amesos-KLU");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("coarse: max size", 128);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("coarse: pre or post", "post");
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("coarse: sweeps", 1);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("coarse: split communicator", false);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("cycle applications", 1);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("aggregation: threshold", 0.01);
  goldList.sublist("refmaxwell: 11list").sublist("edge matrix free: coarse").set("ML label", "coarse (1,1) block");
  goldList.sublist("refmaxwell: 22list").set("default values", "SA");
  goldList.sublist("refmaxwell: 22list").set("max levels", 10);
  goldList.sublist("refmaxwell: 22list").set("prec type", "MGV");
  goldList.sublist("refmaxwell: 22list").set("increasing or decreasing", "increasing");
  goldList.sublist("refmaxwell: 22list").set("aggregation: type", "Uncoupled");
  goldList.sublist("refmaxwell: 22list").set("aggregation: damping factor", 1.333);
  goldList.sublist("refmaxwell: 22list").set("eigen-analysis: type", "cg");
  goldList.sublist("refmaxwell: 22list").set("eigen-analysis: iterations", 10);
  goldList.sublist("refmaxwell: 22list").set("smoother: sweeps", 2);
  goldList.sublist("refmaxwell: 22list").set("smoother: damping factor", 1.0);
  goldList.sublist("refmaxwell: 22list").set("smoother: pre or post", "both");
  goldList.sublist("refmaxwell: 22list").set("smoother: type", "Chebyshev");
  goldList.sublist("refmaxwell: 22list").set("coarse: type", "Amesos-KLU");
  goldList.sublist("refmaxwell: 22list").set("coarse: max size", 128);
  goldList.sublist("refmaxwell: 22list").set("coarse: pre or post", "post");
  goldList.sublist("refmaxwell: 22list").set("coarse: sweeps", 1);
  goldList.sublist("refmaxwell: 22list").set("coarse: split communicator", false);
  goldList.sublist("refmaxwell: 22list").set("cycle applications", 1);
  goldList.sublist("refmaxwell: 22list").set("aggregation: threshold", 0.01);
  goldList.sublist("refmaxwell: 22list").set("ML label", "(2,2) block");

  TEST_EQUALITY(compareLists(List, goldList), true);
}

//
// Level-specific aggregation parameters
//
// ML "aggregation: X (level N)" controls the aggregation of level N. In MueLu, the aggregation of level N
// is done by the factory manager of level N+1, so the translator writes these parameters to "level N+1".
//

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_threshold) {
  Teuchos::ParameterList List;
  List.set("max levels", 4);
  List.set("aggregation: threshold (level 0)", 0.02);
  List.set("aggregation: threshold (level 1)", 0.0);

  Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
  std::cout << "\n-----------------------\n"
            << res << std::endl;

  TEST_EQUALITY(res.isParameter("aggregation: drop tol"), false);
  TEST_EQUALITY(res.isSublist("level 0"), false);
  TEST_EQUALITY(res.isSublist("level 1"), true);
  TEST_EQUALITY(res.isSublist("level 2"), true);
  TEST_EQUALITY(res.sublist("level 1").get<double>("aggregation: drop tol"), 0.02);
  TEST_EQUALITY(res.sublist("level 2").get<double>("aggregation: drop tol"), 0.0);
  TEST_EQUALITY(res.sublist("level 1").numParams(), 1);
  TEST_EQUALITY(res.sublist("level 2").numParams(), 1);

  // Global ML settings stay global
  TEST_EQUALITY(res.get<bool>("aggregation: use ml scaling of drop tol"), true);
  TEST_EQUALITY(res.sublist("level 1").isParameter("aggregation: use ml scaling of drop tol"), false);
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_sublist) {
  // An explicit "aggregation: list (level N)" sublist is equivalent to "(level N)" parameters
  Teuchos::ParameterList List;
  List.set("max levels", 4);
  List.sublist("aggregation: list (level 1)").set("aggregation: threshold", 0.05);
  List.sublist("aggregation: list (level 1)").set("aggregation: damping factor", 0.0);

  Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
  std::cout << "\n-----------------------\n"
            << res << std::endl;

  TEST_EQUALITY(res.isSublist("level 1"), false);
  TEST_EQUALITY(res.isSublist("level 2"), true);
  TEST_EQUALITY(res.sublist("level 2").get<double>("aggregation: drop tol"), 0.05);
  TEST_EQUALITY(res.sublist("level 2").get<double>("sa: damping factor"), 0.0);
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_mergedWithSmoother) {
  // Smoother levels are not shifted, aggregation levels are. Smoother (level 1) and aggregation (level 0)
  // both end up in MueLu "level 1", which has to be a single sublist.
  Teuchos::ParameterList List;
  List.set("max levels", 4);
  List.set("smoother: type (level 1)", "Jacobi");
  List.set("aggregation: threshold (level 0)", 0.02);

  Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
  std::cout << "\n-----------------------\n"
            << res << std::endl;

  TEST_EQUALITY(res.isSublist("level 1"), true);
  TEST_EQUALITY(res.sublist("level 1").get<std::string>("smoother: type"), "RELAXATION");
  TEST_EQUALITY(res.sublist("level 1").get<double>("aggregation: drop tol"), 0.02);
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_type) {
  Teuchos::ParameterList List;
  List.set("max levels", 4);
  List.set("aggregation: type", "Uncoupled");
  List.set("aggregation: type (level 1)", "mis");

  Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
  std::cout << "\n-----------------------\n"
            << res << std::endl;

  TEST_EQUALITY(res.get<std::string>("aggregation: type"), "uncoupled");
  TEST_EQUALITY(res.get<std::string>("aggregation: backend"), "host");
  TEST_EQUALITY(res.sublist("level 2").get<std::string>("aggregation: type"), "mis");
  TEST_EQUALITY(res.sublist("level 2").get<std::string>("aggregation: backend"), "host");
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_auxGlobalOnLocalOff) {
  Teuchos::ParameterList List;
  List.set("max levels", 4);
  List.set("aggregation: aux: enable", true);
  List.set("aggregation: aux: threshold", 0.1);
  List.set("aggregation: threshold", 0.01);
  List.set("aggregation: aux: enable (level 0)", false);

  Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
  std::cout << "\n-----------------------\n"
            << res << std::endl;

  // top level: aux threshold wins
  TEST_EQUALITY(res.get<std::string>("aggregation: drop scheme"), "distance laplacian");
  TEST_EQUALITY(res.get<double>("aggregation: drop tol"), 0.1);
  // level: aux switched off, falls back to the global non-aux threshold
  TEST_EQUALITY(res.sublist("level 1").get<std::string>("aggregation: drop scheme"), "classical");
  TEST_EQUALITY(res.sublist("level 1").get<double>("aggregation: drop tol"), 0.01);
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_auxGlobalOffLocalOn) {
  Teuchos::ParameterList List;
  List.set("max levels", 4);
  List.set("aggregation: threshold", 0.01);
  List.set("aggregation: aux: enable (level 1)", true);
  List.set("aggregation: aux: threshold (level 1)", 0.2);

  Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
  std::cout << "\n-----------------------\n"
            << res << std::endl;

  TEST_EQUALITY(res.isParameter("aggregation: drop scheme"), false);
  TEST_EQUALITY(res.get<double>("aggregation: drop tol"), 0.01);
  TEST_EQUALITY(res.sublist("level 2").get<std::string>("aggregation: drop scheme"), "distance laplacian");
  TEST_EQUALITY(res.sublist("level 2").get<double>("aggregation: drop tol"), 0.2);
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_auxLocalThresholdOnly) {
  {
    // aux enabled globally: a level-specific aux threshold overrides the global one
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: aux: enable", true);
    List.set("aggregation: aux: threshold", 0.1);
    List.set("aggregation: aux: threshold (level 0)", 0.3);

    Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
    std::cout << "\n-----------------------\n"
              << res << std::endl;

    TEST_EQUALITY(res.get<double>("aggregation: drop tol"), 0.1);
    TEST_EQUALITY(res.sublist("level 1").isParameter("aggregation: drop scheme"), false);
    TEST_EQUALITY(res.sublist("level 1").get<double>("aggregation: drop tol"), 0.3);
  }
  {
    // aux disabled: a level-specific aux threshold is ignored, as in ML
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: aux: threshold (level 0)", 0.3);

    Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
    std::cout << "\n-----------------------\n"
              << res << std::endl;

    TEST_EQUALITY(res.isSublist("level 1"), true);
    TEST_EQUALITY(res.sublist("level 1").numParams(), 0);
  }
  {
    // aux enabled globally: a level-specific (non-aux) threshold overrides the inherited aux threshold
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: aux: enable", true);
    List.set("aggregation: aux: threshold", 0.1);
    List.set("aggregation: threshold (level 0)", 0.05);

    Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
    TEST_EQUALITY(res.sublist("level 1").get<double>("aggregation: drop tol"), 0.05);
  }
  {
    // aux enabled: setting both thresholds on one level is a conflict
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: aux: enable", true);
    List.set("aggregation: aux: threshold (level 0)", 0.3);
    List.set("aggregation: threshold (level 0)", 0.05);
    TEST_THROW(MueLu::ML2MueLuParameterTranslator::translate(List, ""), MueLu::Exceptions::RuntimeError);
  }
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_errors) {
  {
    // unknown key
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: bogus (level 1)", 1);
    TEST_THROW(MueLu::ML2MueLuParameterTranslator::translate(List, ""), MueLu::Exceptions::RuntimeError);
  }
  {
    // ML parameter without MueLu equivalent
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: nodes per aggregate (level 0)", 27);
    TEST_THROW(MueLu::ML2MueLuParameterTranslator::translate(List, ""), MueLu::Exceptions::RuntimeError);
  }
  {
    // unsupported aggregation type
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: type (level 0)", "METIS");
    TEST_THROW(MueLu::ML2MueLuParameterTranslator::translate(List, ""), MueLu::Exceptions::RuntimeError);
  }
  {
    // ML level 3 maps to MueLu level 4, which does not exist with 4 levels
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: threshold (level 3)", 0.01);
    TEST_THROW(MueLu::ML2MueLuParameterTranslator::translate(List, ""), MueLu::Exceptions::RuntimeError);
  }
  {
    // ML level 2 maps to MueLu level 3, which is fine with 4 levels
    Teuchos::ParameterList List;
    List.set("max levels", 4);
    List.set("aggregation: threshold (level 2)", 0.01);
    TEST_NOTHROW(MueLu::ML2MueLuParameterTranslator::translate(List, ""));
  }
  {
    // without "max levels" the MueLu default is used
    const int defaultMaxLevels = MueLu::MasterList::getDefault<int>("max levels");
    Teuchos::ParameterList List;
    List.set("aggregation: threshold (level " + Teuchos::toString(defaultMaxLevels - 1) + ")", 0.01);
    TEST_THROW(MueLu::ML2MueLuParameterTranslator::translate(List, ""), MueLu::Exceptions::RuntimeError);
  }
}

TEUCHOS_UNIT_TEST(ML2MueLuParameterTranslator, LevelAggregation_noLevelKeysUnchanged) {
  // Without level-specific aggregation parameters no level sublists are created
  Teuchos::ParameterList List;
  MueLu::ML2MueLuParameterTranslator::SetDefaults("SA", List);
  List.remove("parameterlist: syntax");
  List.set("aggregation: threshold", 0.02);

  Teuchos::ParameterList res = *MueLu::ML2MueLuParameterTranslator::translate(List, "");
  std::cout << "\n-----------------------\n"
            << res << std::endl;

  TEST_EQUALITY(res.get<double>("aggregation: drop tol"), 0.02);
  for (int levelID = 0; levelID < 10; levelID++)
    TEST_EQUALITY(res.isSublist("level " + Teuchos::toString(levelID)), false);
}

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(ML2MueLuParameterTranslator, LevelAggregation_shift, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include <MueLu_UseShortNames.hpp>
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);
  MUELU_TEST_ONLY_FOR(Xpetra::UseTpetra) {
    using MT = typename Teuchos::ScalarTraits<Scalar>::magnitudeType;

    RCP<const Teuchos::Comm<int> > comm = TestHelpers::Parameters::getDefaultComm();
    RCP<Matrix> A                       = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(300);

    // ML: unsmoothed prolongator for the aggregation of ML level 0
    Teuchos::ParameterList mlList;
    mlList.set("max levels", 3);
    mlList.set("aggregation: type", "Uncoupled");
    mlList.set("aggregation: damping factor", 1.333);
    mlList.set("aggregation: damping factor (level 0)", 0.0);
    mlList.set("coarse: max size", 10);
    Teuchos::ParameterList translatedList = *MueLu::ML2MueLuParameterTranslator::translate(mlList, "");

    // Hand-written MueLu equivalent: the prolongator from level 0 to level 1 is built on MueLu level 1
    Teuchos::ParameterList handList = translatedList;
    handList.remove("level 1");
    handList.sublist("level 1").set("sa: damping factor", 0.0);

    // Reference with smoothed prolongators everywhere
    Teuchos::ParameterList refList = translatedList;
    refList.remove("level 1");

    auto setup = [&](Teuchos::ParameterList& params) {
      params.set("smoother: type", "none");
      params.set("coarse: type", "none");
      params.set("use kokkos refactor", false);
      MueLu::ParameterListInterpreter mueluFactory<Scalar, LocalOrdinal, GlobalOrdinal, Node>(params, comm);
      RCP<Hierarchy> H = mueluFactory.CreateHierarchy();
      H->GetLevel(0)->Set("A", A);
      mueluFactory.SetupHierarchy(*H);
      return H;
    };

    RCP<Hierarchy> Htranslated = setup(translatedList);
    RCP<Hierarchy> Hhand       = setup(handList);
    RCP<Hierarchy> Href        = setup(refList);

    TEST_EQUALITY(Htranslated->GetNumLevels(), Hhand->GetNumLevels());
    TEST_EQUALITY(Htranslated->GetNumLevels(), 3);
    if (Htranslated->GetNumLevels() != Hhand->GetNumLevels() || Htranslated->GetNumLevels() < 3)
      return;

    const MT tol = 100 * Teuchos::ScalarTraits<MT>::eps();
    for (int j = 1; j < Htranslated->GetNumLevels(); j++) {
      RCP<Matrix> At = Htranslated->GetLevel(j)->template Get<RCP<Matrix> >("A");
      RCP<Matrix> Ah = Hhand->GetLevel(j)->template Get<RCP<Matrix> >("A");
      TEST_EQUALITY(At->getGlobalNumRows(), Ah->getGlobalNumRows());

      RCP<Matrix> Pt = Htranslated->GetLevel(j)->template Get<RCP<Matrix> >("P");
      RCP<Matrix> Ph = Hhand->GetLevel(j)->template Get<RCP<Matrix> >("P");
      TEST_FLOATING_EQUALITY(Pt->getFrobeniusNorm(), Ph->getFrobeniusNorm(), tol);
      TEST_EQUALITY(Pt->getGlobalNumEntries(), Ph->getGlobalNumEntries());

      if (j == 1) {
        // the level-specific setting took effect on the first prolongator (tentative P has fewer entries than smoothed P)
        RCP<Matrix> Pr = Href->GetLevel(j)->template Get<RCP<Matrix> >("P");
        TEST_COMPARE(Pt->getGlobalNumEntries(), <, Pr->getGlobalNumEntries());
      }
    }
  }
}

#define MUELU_ETI_GROUP(Scalar, LocalOrdinal, GlobalOrdinal, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(ML2MueLuParameterTranslator, LevelAggregation_shift, Scalar, LocalOrdinal, GlobalOrdinal, Node)

#include <MueLu_ETI_4arg.hpp>

}  // namespace MueLuTests
