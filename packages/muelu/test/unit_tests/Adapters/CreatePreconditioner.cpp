// @HEADER
// *****************************************************************************
//        MueLu: A package for multigrid based preconditioning
//
// Copyright 2012 NTESS and the MueLu contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include <cstdio>
#include <Teuchos_UnitTestHarness.hpp>
#include <Teuchos_XMLParameterListHelpers.hpp>

#include "MueLu_TestHelpers.hpp"
#include "MueLu_Version.hpp"

#include <Xpetra_MultiVectorFactory.hpp>
#include <Xpetra_MapFactory.hpp>

#include "MueLu_FactoryManagerBase.hpp"
#include "MueLu_Hierarchy.hpp"
#include "MueLu_PFactory.hpp"
#include "MueLu_SaPFactory.hpp"
#include "MueLu_TransPFactory.hpp"
#include "MueLu_RAPFactory.hpp"
#include "MueLu_TrilinosSmoother.hpp"
#include "MueLu_SmootherFactory.hpp"
#include "MueLu_TentativePFactory.hpp"
#include "MueLu_Utilities.hpp"

#include "MueLu_CreateTpetraPreconditioner.hpp"
#include "MueLu_AutotuneBridge.hpp"
#include "MueLu_TpetraOperator.hpp"

// #endif

namespace MueLuTests {

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, CreatePreconditioner, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  out << "version: " << MueLu::Version() << std::endl;

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib           = TestHelpers::Parameters::getLib();
  RCP<const Teuchos::Comm<int> > comm = TestHelpers::Parameters::getDefaultComm();

  std::string xmlFileName = "test.xml";

  if (lib == Xpetra::UseTpetra) {
#if defined(HAVE_MUELU_TPETRA_INST_INT_INT)
    typedef Tpetra::CrsMatrix<SC, LO, GO, NO> tpetra_crsmatrix_type;
    typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;
    typedef Tpetra::MultiVector<SC, LO, GO, NO> tpetra_multivector_type;
    typedef Xpetra::MultiVector<real_type, LO, GO, NO> dMultiVector;
    typedef Tpetra::MultiVector<real_type, LO, GO, NO> dtpetra_multivector_type;

    // Matrix
    GO nx              = 1000;
    RCP<Matrix> Op     = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx * comm->getSize(), lib);
    RCP<const Map> map = Op->getRowMap();

    // Normalized RHS
    RCP<MultiVector> RHS1 = MultiVectorFactory::Build(map, 1);
    RHS1->setSeed(846930886);
    RHS1->randomize();
    Teuchos::Array<typename Teuchos::ScalarTraits<SC>::magnitudeType> norms(1);
    RHS1->norm2(norms);
    RHS1->scale(1 / norms[0]);

    // Zero initial guess
    RCP<MultiVector> X1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
    X1->putScalar(Teuchos::ScalarTraits<SC>::zero());

#if defined(HAVE_MUELU_ZOLTAN) && defined(HAVE_MPI)
    Teuchos::ParameterList galeriList;
    galeriList.set("nx", nx);
    RCP<RealValuedMultiVector> coordinates = Galeri::Xpetra::Utils::CreateCartesianCoordinates<real_type, LO, GO, Map, RealValuedMultiVector>("1D", Op->getRowMap(), galeriList);
    RCP<MultiVector> nullspace             = Xpetra::MultiVectorFactory<SC, LO, GO, NO>::Build(Op->getDomainMap(), 1);
    nullspace->putScalar(Teuchos::ScalarTraits<SC>::one());

    RCP<tpetra_crsmatrix_type> tpA = toTpetra(Op);

    out << "========== Create Preconditioner from xmlFile ==========" << std::endl;
    out << "xmlFileName: " << xmlFileName << std::endl;
    RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH = MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), xmlFileName);
    tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
    out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;

#endif

#else
    std::cout << "Skip PetraOperator::CreatePreconditioner: Tpetra is not available (with GO=int enabled)" << std::endl;
#endif  // #if defined(HAVE_MUELU_TPETRA_INST_INT_INT)

  } else {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

}  // CreatePreconditioner

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, CreatePreconditioner_XMLOnList, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  out << "version: " << MueLu::Version() << std::endl;

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib           = TestHelpers::Parameters::getLib();
  RCP<const Teuchos::Comm<int> > comm = TestHelpers::Parameters::getDefaultComm();

  Teuchos::ParameterList mylist;
  mylist.set("xml parameter file", "test.xml");

  if (lib == Xpetra::UseTpetra) {
#if defined(HAVE_MUELU_TPETRA_INST_INT_INT)
    typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;

    // Matrix
    GO nx              = 1000;
    RCP<Matrix> Op     = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx * comm->getSize(), lib);
    RCP<const Map> map = Op->getRowMap();

    // Normalized RHS
    RCP<MultiVector> RHS1 = MultiVectorFactory::Build(map, 1);
    RHS1->setSeed(846930886);
    RHS1->randomize();
    Teuchos::Array<typename Teuchos::ScalarTraits<SC>::magnitudeType> norms(1);
    RHS1->norm2(norms);
    RHS1->scale(1 / norms[0]);

    // Zero initial guess
    RCP<MultiVector> X1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
    X1->putScalar(Teuchos::ScalarTraits<SC>::zero());

#if defined(HAVE_MUELU_ZOLTAN) && defined(HAVE_MPI)
    Teuchos::ParameterList galeriList;
    galeriList.set("nx", nx);
    RCP<RealValuedMultiVector> coordinates = Galeri::Xpetra::Utils::CreateCartesianCoordinates<real_type, LO, GO, Map, RealValuedMultiVector>("1D", Op->getRowMap(), galeriList);
    RCP<MultiVector> nullspace             = Xpetra::MultiVectorFactory<SC, LO, GO, NO>::Build(Op->getDomainMap(), 1);
    nullspace->putScalar(Teuchos::ScalarTraits<SC>::one());

    RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA = toTpetra(Op);

    RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH = MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), mylist);
    tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
    out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;

    mylist.set("xml parameter file", "testWithRebalance.xml");

    RCP<Tpetra::MultiVector<real_type, LO, GO, NO> > tpcoordinates = toTpetra(coordinates);
    RCP<Tpetra::MultiVector<SC, LO, GO, NO> > tpnullspace          = toTpetra(nullspace);

    std::string mueluXML = mylist.get("xml parameter file", "");
    Teuchos::ParameterList mueluList;
    Teuchos::updateParametersFromXmlFileAndBroadcast(mueluXML, Teuchos::Ptr<Teuchos::ParameterList>(&mueluList), *map->getComm());
    Teuchos::ParameterList& userParamList = mueluList.sublist("user data");
    userParamList.set<RCP<Tpetra::MultiVector<real_type, LO, GO, NO> > >("Coordinates", tpcoordinates);
    userParamList.set<RCP<Tpetra::MultiVector<SC, LO, GO, NO> > >("Nullspace", tpnullspace);
    tH = MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), mueluList);
    X1->putScalar(Teuchos::ScalarTraits<SC>::zero());
    tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
    out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;

#endif

#else
    std::cout << "Skip PetraOperator::CreatePreconditioner_XMLOnList: Tpetra is not available (with GO=int enabled)" << std::endl;
#endif  // #if defined(HAVE_MUELU_TPETRA_INST_INT_INT)

  } else {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

}  // CreatePreconditioner_XMLOnList

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, CreatePreconditioner_PDESystem, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  out << "version: " << MueLu::Version() << std::endl;

  using Teuchos::RCP;

#if defined(HAVE_MUELU_ZOLTAN) && defined(HAVE_MPI)

  Xpetra::UnderlyingLib lib           = TestHelpers::Parameters::getLib();
  RCP<const Teuchos::Comm<int> > comm = TestHelpers::Parameters::getDefaultComm();

  for (int k = 0; k < 2; k++) {
    std::string xmlFileName;
    if (k == 0) xmlFileName = "testPDE.xml";
    if (k == 1) xmlFileName = "testPDE1.xml";

    if (lib == Xpetra::UseTpetra) {
#if defined(HAVE_MUELU_TPETRA_INST_INT_INT)
      typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;

      int numPDEs = 3;

      // Matrix
      GO nx              = 972;
      RCP<Matrix> Op     = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx * comm->getSize(), lib);
      RCP<const Map> map = Op->getRowMap();

      Teuchos::ParameterList clist;
      clist.set("nx", (nx * comm->getSize()) / numPDEs);
      RCP<const Map> cmap           = MapFactory::Build(lib, Teuchos::as<size_t>((nx * comm->getSize()) / numPDEs), Teuchos::as<int>(0), comm);
      RCP<dMultiVector> coordinates = Galeri::Xpetra::Utils::CreateCartesianCoordinates<real_type, LO, GO, Map, dMultiVector>("1D", cmap, clist);
      RCP<MultiVector> nullspace    = Xpetra::MultiVectorFactory<SC, LO, GO, NO>::Build(Op->getDomainMap(), numPDEs);
      if (numPDEs == 1) {
        nullspace->putScalar(Teuchos::ScalarTraits<Scalar>::one());
      } else {
        for (int i = 0; i < numPDEs; i++) {
          Teuchos::ArrayRCP<Scalar> nsData = nullspace->getDataNonConst(i);
          for (int j = 0; j < nsData.size(); j++) {
            GlobalOrdinal GID = Op->getDomainMap()->getGlobalElement(j) - Op->getDomainMap()->getIndexBase();
            if ((GID - i) % numPDEs == 0)
              nsData[j] = Teuchos::ScalarTraits<Scalar>::one();
          }
        }
      }

      // Normalized RHS
      RCP<MultiVector> RHS1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
      RHS1->setSeed(846930886);
      RHS1->randomize();
      Teuchos::Array<typename Teuchos::ScalarTraits<SC>::magnitudeType> norms(1);
      RHS1->norm2(norms);
      RHS1->scale(1 / norms[0]);

      // Zero initial guess
      RCP<MultiVector> X1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
      X1->putScalar(Teuchos::ScalarTraits<SC>::zero());

      RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA                    = toTpetra(Op);
      RCP<Tpetra::MultiVector<real_type, LO, GO, NO> > tpcoordinates = toTpetra(coordinates);
      RCP<Tpetra::MultiVector<SC, LO, GO, NO> > tpnullspace          = toTpetra(nullspace);

      Teuchos::ParameterList paramList;
      Teuchos::updateParametersFromXmlFileAndBroadcast(xmlFileName, Teuchos::Ptr<Teuchos::ParameterList>(&paramList), *tpA->getDomainMap()->getComm());
      Teuchos::ParameterList& userParamList = paramList.sublist("user data");
      userParamList.set<RCP<Tpetra::MultiVector<real_type, LO, GO, NO> > >("Coordinates", tpcoordinates);
      userParamList.set<RCP<Tpetra::MultiVector<SC, LO, GO, NO> > >("Nullspace", tpnullspace);
      RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH = MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), paramList);
      tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
      out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;
#else
      std::cout << "Skip PetraOperator::CreatePreconditioner_PDESystem: Tpetra is not available (with GO=int enabled)" << std::endl;
#endif  // #if defined(HAVE_MUELU_TPETRA_INST_INT_INT)

    } else {
      TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
    }
  }
#endif  // defined(HAVE_MUELU_ZOLTAN) && defined(HAVE_MPI)
}

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, ReusePreconditioner, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  out << "version: " << MueLu::Version() << std::endl;

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib           = TestHelpers::Parameters::getLib();
  RCP<const Teuchos::Comm<int> > comm = TestHelpers::Parameters::getDefaultComm();

  std::string xmlFileName = "testReuse.xml";

  if (lib == Xpetra::UseTpetra) {
#if defined(HAVE_MUELU_TPETRA_INST_INT_INT)
    typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;

    // Matrix
    GO nx              = 1000;
    RCP<Matrix> Op     = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx * comm->getSize(), lib);
    RCP<const Map> map = Op->getRowMap();

    // Normalized RHS
    RCP<MultiVector> RHS1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
    RHS1->setSeed(846930886);
    RHS1->randomize();
    Teuchos::Array<typename Teuchos::ScalarTraits<SC>::magnitudeType> norms(1);
    RHS1->norm2(norms);
    RHS1->scale(1 / norms[0]);

    // Zero initial guess
    RCP<MultiVector> X1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
    X1->putScalar(Teuchos::ScalarTraits<SC>::zero());

    RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA = toTpetra(Op);

    RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH = MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), xmlFileName);
    tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
    out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;

    // Reuse preconditioner
    MueLu::ReuseTpetraPreconditioner(tpA, *tH);

    X1->putScalar(Teuchos::ScalarTraits<SC>::zero());
    tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
    out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;
#else
    std::cout << "Skip PetraOperator::ReusePreconditioner: Tpetra is not available (with GO=int enabled)" << std::endl;
#endif  // #if defined(HAVE_MUELU_TPETRA_INST_INT_INT)

  } else {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }
}

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, ReusePreconditioner2, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  out << "version: " << MueLu::Version() << std::endl;

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  using Teuchos::null;
  using Teuchos::RCP;
  typedef MueLu::Utilities<SC, LO, GO, NO> Utils;

  Xpetra::UnderlyingLib lib           = TestHelpers::Parameters::getLib();
  RCP<const Teuchos::Comm<int> > comm = TestHelpers::Parameters::getDefaultComm();

  Teuchos::ParameterList params;
  params.set("aggregation: type", "uncoupled");
  params.set("aggregation: drop tol", 0.02);
  params.set("coarse: max size", Teuchos::as<int>(500));

  if (lib == Xpetra::UseTpetra) {
    typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;

    // Matrix
    std::string matrixFile("TestMatrices/fuego0.mm");
    RCP<const Map> rowmap = MapFactory::Build(lib, Teuchos::as<size_t>(1500), Teuchos::as<int>(0), comm);
    RCP<Matrix> Op        = Xpetra::IO<SC, LO, GO, Node>::Read(matrixFile, rowmap, null, null, null);
    RCP<const Map> map    = Op->getRowMap();

    // Normalized RHS
    RCP<MultiVector> RHS1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
    RHS1->setSeed(846930886);
    RHS1->randomize();
    Teuchos::Array<typename Teuchos::ScalarTraits<SC>::magnitudeType> norms(1);
    RHS1->norm2(norms);
    RHS1->scale(1 / norms[0]);

    // Zero initial guess
    RCP<MultiVector> X1 = MultiVectorFactory::Build(Op->getRowMap(), 1);
    X1->putScalar(Teuchos::ScalarTraits<SC>::zero());

    RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA    = toTpetra(Op);
    RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH = MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), params);
    tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
    out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;

    // Reuse preconditioner

    matrixFile                                   = "TestMatrices/fuego1.mm";
    RCP<Matrix> Op2                              = Xpetra::IO<SC, LO, GO, Node>::Read(matrixFile, rowmap, null, null, null);
    RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA2 = toTpetra(Op2);

    MueLu::ReuseTpetraPreconditioner(tpA2, *tH);

    X1->putScalar(Teuchos::ScalarTraits<SC>::zero());
    tH->apply(*(toTpetra(RHS1)), *(toTpetra(X1)));
    out << "after apply, ||b-A*x||_2 = " << std::setiosflags(std::ios::fixed) << std::setprecision(10) << Utils::ResidualNorm(*Op, *X1, *RHS1) << std::endl;
  } else {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }
}

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, CreatePreconditioner_AutotuneList, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;

  GO nx                                       = 125;
  RCP<Matrix> Op                              = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);
  RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA = toTpetra(Op);

  Teuchos::ParameterList params;
  params.set("verbosity", "none");
  params.set("max levels", 3);
  params.set("coarse: max size", Teuchos::as<int>(100));
  params.set("smoother: type", "RELAXATION");
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("backend", "fixed");
  gt.set("objective", "setup time");
  gt.sublist("evaluation").set("measure solve", false);
  auto& search    = gt.sublist("search space");
  auto& maxLevels = search.sublist("max levels");
  maxLevels.set("type", "integer");
  maxLevels.set("min", 2);
  maxLevels.set("max", 3);
  maxLevels.set("initial value", 2);

  RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH =
      MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), params);

  TEST_ASSERT(!tH.is_null());
  TEST_ASSERT(tH->GetHierarchy() != Teuchos::null);
}

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, StartupTuning_AutotuneTuneOnlyResult, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  GO nx          = 125;
  RCP<Matrix> Op = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);

  Teuchos::ParameterList params;
  params.set("verbosity", "none");
  params.set("max levels", 3);
  params.set("coarse: max size", Teuchos::as<int>(100));
  params.set("smoother: type", "RELAXATION");
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("mode", "tune-only");
  gt.set("backend", "fixed");
  gt.set("objective", "setup time");
  gt.set("max evaluations", 1);
  gt.sublist("evaluation").set("measure solve", false);
  auto& search    = gt.sublist("search space");
  auto& maxLevels = search.sublist("max levels");
  maxLevels.set("type", "integer");
  maxLevels.set("min", 2);
  maxLevels.set("max", 3);
  maxLevels.set("initial value", 2);

  const auto spec       = MueLu::Autotune::ParseAndValidateAutotuneList(params);
  const auto baseParams = MueLu::Autotune::StripAutotuneSublist(params);
  const auto result     = MueLu::Autotune::RunStartupTuning<SC, LO, GO, NO>(Op, baseParams, params, spec);

  TEST_EQUALITY(result.status, "success");
  TEST_EQUALITY(result.evaluationsPerformed, 1);
  TEST_EQUALITY(result.history.size(), Teuchos::as<size_t>(1));
  TEST_ASSERT(result.hasBestCandidate);
  TEST_ASSERT(result.hasRetainedHierarchy);
  TEST_ASSERT(!result.bestHierarchy.is_null());
  TEST_EQUALITY(Teuchos::any_cast<int>(result.bestCandidate.at("max levels")), 2);
  TEST_EQUALITY(result.bestParameterList.template get<int>("max levels"), 2);
}

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, StartupTuning_AutotuneWriteTunedDeck, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;

  GO nx                                       = 125;
  RCP<Matrix> Op                              = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);
  RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA = toTpetra(Op);
  auto comm                                   = Op->getDomainMap()->getComm();

  const std::string deckFile = "autotune_tuned_deck_" + Teuchos::ScalarTraits<SC>::name() + ".xml";
  if (comm->getRank() == 0) std::remove(deckFile.c_str());

  Teuchos::ParameterList params;
  params.set("verbosity", "none");
  params.set("max levels", 3);
  params.set("coarse: max size", Teuchos::as<int>(100));
  params.set("smoother: type", "RELAXATION");
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("mode", "tune-only");
  gt.set("backend", "fixed");
  gt.set("objective", "setup time");
  gt.set("max evaluations", 1);
  gt.set("write tuned deck", deckFile);
  gt.sublist("evaluation").set("measure solve", false);
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("smoother: params||relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 4);
  sweeps.set("initial value", 3);

  const auto spec       = MueLu::Autotune::ParseAndValidateAutotuneList(params);
  const auto baseParams = MueLu::Autotune::StripAutotuneSublist(params);
  const auto result     = MueLu::Autotune::RunStartupTuning<SC, LO, GO, NO>(Op, baseParams, params, spec);
  TEST_EQUALITY(result.status, "success");
  comm->barrier();

  auto deck = Teuchos::getParametersFromXmlFile(deckFile);
  TEST_ASSERT(!deck->isSublist("autotune"));
  TEST_EQUALITY(deck->sublist("smoother: params").get<int>("relaxation: sweeps"), 3);
  TEST_EQUALITY(deck->get<int>("max levels"), 3);

  RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH =
      MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), *deck);
  TEST_ASSERT(!tH.is_null());

  comm->barrier();
  if (comm->getRank() == 0) std::remove(deckFile.c_str());
}

#ifdef HAVE_MUELU_BELOS
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, CreatePreconditioner_AutotuneSolveTimeList, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  typedef Tpetra::Operator<SC, LO, GO, NO> tpetra_operator_type;

  GO nx                                       = 125;
  RCP<Matrix> Op                              = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);
  RCP<Tpetra::CrsMatrix<SC, LO, GO, NO> > tpA = toTpetra(Op);

  Teuchos::ParameterList params;
  params.set("verbosity", "none");
  params.set("max levels", 3);
  params.set("coarse: max size", Teuchos::as<int>(100));
  params.set("smoother: type", "RELAXATION");
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("backend", "fixed");
  gt.set("objective", "solve time");
  auto& eval = gt.sublist("evaluation");
  eval.set("solver", "cg");
  eval.set("tolerance", 1.0e-8);
  eval.set("max iterations", 50);
  eval.set("measure setup", true);
  eval.set("measure solve", true);
  auto& search = gt.sublist("search space");
  auto& sweeps = search.sublist("smoother: params||relaxation: sweeps");
  sweeps.set("type", "integer");
  sweeps.set("min", 1);
  sweeps.set("max", 2);
  sweeps.set("initial value", 1);

  RCP<MueLu::TpetraOperator<SC, LO, GO, NO> > tH =
      MueLu::CreateTpetraPreconditioner<SC, LO, GO, NO>(RCP<tpetra_operator_type>(tpA), params);

  TEST_ASSERT(!tH.is_null());
  TEST_ASSERT(tH->GetHierarchy() != Teuchos::null);
}
#endif

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, StartupTuning_AutotuneOpenModeEvaluator, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  GO nx          = 125;
  RCP<Matrix> Op = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);

  Teuchos::ParameterList params;
  params.set("verbosity", "none");
  params.set("max levels", 3);
  params.set("coarse: max size", Teuchos::as<int>(10));
  params.set("smoother: type", "RELAXATION");
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  MueLu::Autotune::ParsedSpec spec;
  spec.enabled                  = true;
  spec.search_mode              = MueLu::Autotune::SearchMode::Open;
  spec.objective                = MueLu::Autotune::Objective::SetupTime;
  spec.evaluation.measure_solve = false;

  using Evaluator = MueLu::Autotune::MueLuHierarchyEvaluator<SC, LO, GO, NO>;
  {
    // A valid candidate reports global hierarchy statistics.
    Evaluator evaluator(Op, params, params, spec);
    MueLu::Autotune::Candidate c;
    c["smoother: params||relaxation: sweeps"] = 2;
    const auto r                              = evaluator.evaluate(c);
    TEST_EQUALITY(r.status, "success");
    TEST_ASSERT(r.hierarchy.available);
    TEST_ASSERT(r.hierarchy.levels >= 2);
    TEST_EQUALITY(r.hierarchy.rowsPerLevel.size(), Teuchos::as<size_t>(r.hierarchy.levels));
    TEST_EQUALITY(r.hierarchy.rowsPerLevel[0], static_cast<double>(nx));
    TEST_EQUALITY(r.hierarchy.nnzPerLevel[0], static_cast<double>(Op->getGlobalNumEntries()));
    TEST_ASSERT(r.hierarchy.operatorComplexity >= 1.0);
    TEST_EQUALITY(r.hierarchy.coarseSolver, MueLu::MasterList::getDefault<std::string>("coarse: type"));
    TEST_ASSERT(evaluator.hasBest());
  }
  {
    // MueLu's own validation rejects the candidate before setup: "invalid".
    Evaluator evaluator(Op, params, params, spec);
    MueLu::Autotune::Candidate c;
    c["multigrid algorithm"] = std::string("bogus");
    const auto r             = evaluator.evaluate(c);
    out << r.message << std::endl;
    TEST_EQUALITY(r.status, "invalid");
    TEST_ASSERT(r.message.find("multigrid algorithm") != std::string::npos);
    TEST_ASSERT(!r.hierarchy.available);
    TEST_ASSERT(!evaluator.hasBest());
    TEST_EQUALITY(evaluator.history().size(), Teuchos::as<size_t>(1));
    TEST_EQUALITY(evaluator.history()[0].evaluationIndex, -1);
  }
  {
    // In declared mode the same error stays a plain failure.
    auto declared        = spec;
    declared.search_mode = MueLu::Autotune::SearchMode::Declared;
    Evaluator evaluator(Op, params, params, declared);
    MueLu::Autotune::Candidate c;
    c["multigrid algorithm"] = std::string("bogus");
    TEST_EQUALITY(evaluator.evaluate(c).status, "failed");
  }
  {
    // Soft time limit: setup over the limit skips the solve and fails.
    auto limited                      = spec;
    limited.max_seconds_per_candidate = 1.0e-12;
    Evaluator evaluator(Op, params, params, limited);
    const auto r = evaluator.evaluate(MueLu::Autotune::Candidate());
    out << r.message << std::endl;
    TEST_EQUALITY(r.status, "failed");
    TEST_ASSERT(r.message.find("max seconds per candidate") != std::string::npos);
    TEST_ASSERT(!evaluator.hasBest());
  }
}

#ifdef HAVE_MUELU_BELOS
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, StartupTuning_AutotuneVerifyBestCandidate, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  GO nx          = 125;
  RCP<Matrix> Op = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);

  Teuchos::ParameterList params;
  params.set("verbosity", "none");
  params.set("max levels", 3);
  params.set("coarse: max size", Teuchos::as<int>(10));
  params.set("smoother: type", "RELAXATION");
  params.sublist("smoother: params").set("relaxation: type", "Jacobi");
  params.sublist("smoother: params").set("relaxation: sweeps", 1);
  // Undamped Jacobi (1.0) is already on the edge of indefinite here; the
  // check rejects it too.
  params.sublist("smoother: params").set("relaxation: damping factor", 0.6);

  // Setup-time objective: without the check, a fast but useless
  // preconditioner would be kept.
  MueLu::Autotune::ParsedSpec spec;
  spec.enabled                   = true;
  spec.search_mode               = MueLu::Autotune::SearchMode::Open;
  spec.objective                 = MueLu::Autotune::Objective::SetupTime;
  spec.evaluation.measure_solve  = false;
  spec.evaluation.max_iterations = 50;

  // Jacobi damped by 3 amplifies high-frequency error: the V-cycle diverges.
  MueLu::Autotune::Candidate bad;
  bad["smoother: params||relaxation: damping factor"] = 3.0;

  using Evaluator = MueLu::Autotune::MueLuHierarchyEvaluator<SC, LO, GO, NO>;
  {
    Evaluator evaluator(Op, params, params, spec);
    const auto r = evaluator.evaluate(bad);
    out << r.message << std::endl;
    TEST_EQUALITY(r.status, "failed");
    TEST_ASSERT(r.message.find("random right-hand side") != std::string::npos);
    TEST_ASSERT(!evaluator.hasBest());

    // The baseline passes the check and is kept.
    const auto b = evaluator.evaluateBaseline();
    TEST_EQUALITY(b.status, "success");
    TEST_ASSERT(evaluator.hasBest());
    TEST_ASSERT(evaluator.history().back().baseline);
    TEST_ASSERT(evaluator.history().back().retainedAsBest);
  }
  {
    auto unchecked                  = spec;
    unchecked.verify_best_candidate = false;
    Evaluator evaluator(Op, params, params, unchecked);
    TEST_EQUALITY(evaluator.evaluate(bad).status, "success");
    TEST_ASSERT(evaluator.hasBest());
  }
}
#define MUELU_AUTOTUNE_VERIFY_ETI(Scalar, LO, GO, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, StartupTuning_AutotuneVerifyBestCandidate, Scalar, LO, GO, Node)
#else
#define MUELU_AUTOTUNE_VERIFY_ETI(Scalar, LO, GO, Node)
#endif

TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, StartupTuning_AutotuneProblemFacts, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  GO nx          = 125;
  RCP<Matrix> Op = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);
  auto comm      = Op->getDomainMap()->getComm();

  Teuchos::ParameterList params;
  params.sublist("user data").set("Coordinates", Teuchos::rcp(new int(0)));
  MueLu::Autotune::ParsedSpec spec;
  spec.problem_description = "1D Poisson";

  const auto facts = MueLu::Autotune::ComputeProblemFacts<SC, LO, GO, NO>(Op, params, params, spec);
  TEST_ASSERT(facts.available);
  TEST_EQUALITY(facts.description, "1D Poisson");
  TEST_EQUALITY(facts.globalRows, static_cast<double>(nx));
  TEST_EQUALITY(facts.globalNnz, static_cast<double>(3 * nx - 2));
  TEST_EQUALITY(facts.nnzPerRowMax, 3.0);
  TEST_EQUALITY(facts.blockSize, 1);
  TEST_EQUALITY(facts.numRanks, comm->getSize());
  TEST_ASSERT(!facts.executionSpace.empty());
  TEST_EQUALITY(facts.userData.size(), Teuchos::as<size_t>(1));
  TEST_ASSERT(facts.hasSymmetryEstimate);
  TEST_ASSERT(facts.symmetryEstimate < 1.0e-12);
}

#if defined(HAVE_MUELU_AUTOTUNE_WORKER) && defined(MUELU_AUTOTUNE_FAKE_WORKER)
TEUCHOS_UNIT_TEST_TEMPLATE_4_DECL(PetraOperator, StartupTuning_AutotuneOpenModeFakeWorker, Scalar, LocalOrdinal, GlobalOrdinal, Node) {
#include "MueLu_UseShortNames.hpp"
  MUELU_TESTING_SET_OSTREAM;
  MUELU_TESTING_LIMIT_SCOPE(Scalar, GlobalOrdinal, Node);

  using Teuchos::RCP;

  Xpetra::UnderlyingLib lib = TestHelpers::Parameters::getLib();
  if (lib != Xpetra::UseTpetra) {
    TEUCHOS_TEST_FOR_EXCEPTION(true, MueLu::Exceptions::InvalidArgument, "Unknown Xpetra lib");
  }

  if (Teuchos::ScalarTraits<SC>::isComplex)
    return;

  GO nx          = 125;
  RCP<Matrix> Op = TestHelpers::TestFactory<SC, LO, GO, NO>::Build1DPoisson(nx, lib);

  Teuchos::ParameterList params;
  params.set("verbosity", "none");
  params.set("max levels", 3);
  params.set("coarse: max size", Teuchos::as<int>(10));
  params.set("smoother: type", "RELAXATION");
  params.sublist("smoother: params").set("relaxation: sweeps", 1);

  auto& gt = params.sublist("autotune");
  gt.set("enabled", true);
  gt.set("mode", "tune-only");
  gt.set("objective", "setup time");
  gt.set("max evaluations", 2);
  gt.set("problem description", "1D Poisson");
  gt.sublist("evaluation").set("measure solve", false);
  gt.sublist("worker").set("argv", Teuchos::Array<std::string>{"python3", MUELU_AUTOTUNE_FAKE_WORKER, "--script", "basic"});
  gt.sublist("worker").set("request timeout seconds", 30);

  const auto spec       = MueLu::Autotune::ParseAndValidateAutotuneList(params);
  const auto baseParams = MueLu::Autotune::StripAutotuneSublist(params);
  const auto result     = MueLu::Autotune::RunStartupTuning<SC, LO, GO, NO>(Op, baseParams, params, spec);

  TEST_EQUALITY(result.status, "success");
  TEST_EQUALITY(result.evaluationsPerformed, 2);
  // The unchanged base deck is evaluated first and uses no budget.
  TEST_EQUALITY(result.history.size(), Teuchos::as<size_t>(4));
  if (result.history.size() == 4) {
    TEST_ASSERT(result.history[0].baseline);
    TEST_EQUALITY(result.history[0].candidateId, "baseline");
    TEST_EQUALITY(result.history[0].evaluationIndex, -1);
    TEST_EQUALITY(result.history[0].result.status, "success");
    TEST_EQUALITY(result.history[1].result.status, "success");
    TEST_EQUALITY(result.history[2].result.status, "invalid");
    TEST_EQUALITY(result.history[2].evaluationIndex, -1);
    TEST_EQUALITY(result.history[3].result.status, "success");
  }
  TEST_ASSERT(result.hasBestCandidate);
  TEST_ASSERT(!result.bestHierarchy.is_null());
}
#define MUELU_AUTOTUNE_WORKER_ETI(Scalar, LO, GO, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, StartupTuning_AutotuneOpenModeFakeWorker, Scalar, LO, GO, Node)
#else
#define MUELU_AUTOTUNE_WORKER_ETI(Scalar, LO, GO, Node)
#endif

#ifdef HAVE_MUELU_BELOS
#define MUELU_AUTOTUNE_SOLVE_ETI(Scalar, LO, GO, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, CreatePreconditioner_AutotuneSolveTimeList, Scalar, LO, GO, Node)
#else
#define MUELU_AUTOTUNE_SOLVE_ETI(Scalar, LO, GO, Node)
#endif

#define MUELU_ETI_GROUP(Scalar, LO, GO, Node)                                                                        \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, CreatePreconditioner, Scalar, LO, GO, Node)                    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, CreatePreconditioner_XMLOnList, Scalar, LO, GO, Node)          \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, CreatePreconditioner_PDESystem, Scalar, LO, GO, Node)          \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, ReusePreconditioner, Scalar, LO, GO, Node)                     \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, ReusePreconditioner2, Scalar, LO, GO, Node)                    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, CreatePreconditioner_AutotuneList, Scalar, LO, GO, Node)       \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, StartupTuning_AutotuneTuneOnlyResult, Scalar, LO, GO, Node)    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, StartupTuning_AutotuneWriteTunedDeck, Scalar, LO, GO, Node)    \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, StartupTuning_AutotuneOpenModeEvaluator, Scalar, LO, GO, Node) \
  TEUCHOS_UNIT_TEST_TEMPLATE_4_INSTANT(PetraOperator, StartupTuning_AutotuneProblemFacts, Scalar, LO, GO, Node)      \
  MUELU_AUTOTUNE_WORKER_ETI(Scalar, LO, GO, Node)                                                                    \
  MUELU_AUTOTUNE_VERIFY_ETI(Scalar, LO, GO, Node)                                                                    \
  MUELU_AUTOTUNE_SOLVE_ETI(Scalar, LO, GO, Node)

#include <MueLu_ETI_4arg.hpp>

}  // namespace MueLuTests

// #endif
