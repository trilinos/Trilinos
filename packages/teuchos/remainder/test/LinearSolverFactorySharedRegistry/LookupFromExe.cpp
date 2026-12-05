// @HEADER
// *****************************************************************************
//                    Teuchos: Common Tools Package
//
// Copyright 2004 NTESS and the Teuchos contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/// \file
/// \brief Lookup side of the shared-registry test.
///
/// The factory this executable looks for is registered only in
/// RegisterInLibrary.cpp, which is built into a separate shared library.
/// If the registry ever goes back to being a static data member of the
/// LinearSolverFactoryRepository class template, then this executable gets its
/// own copy of that member, PE/COFF never merges the two copies, and the
/// lookup below fails.

#include "Probe.hpp"
#include "Teuchos_UnitTestHarness.hpp"

#include <memory>
#include <ostream>
#include <stdexcept>
#include <string>

namespace {

using other_factory_type = Trilinos::Details::LinearSolverFactory
  <TeuchosRemainderTest::ProbeMV, TeuchosRemainderTest::ProbeOP,
   TeuchosRemainderTest::ProbeOtherNorm>;
using other_repository_type = Trilinos::Details::Impl::LinearSolverFactoryRepository
  <TeuchosRemainderTest::ProbeMV, TeuchosRemainderTest::ProbeOP,
   TeuchosRemainderTest::ProbeOtherNorm>;

TEUCHOS_UNIT_TEST( LinearSolverFactorySharedRegistry, FactoryFromLibraryIsVisibleInExe )
{
  out << "Look up, from this executable, the factory that the probe library "
    "registered" << std::endl;

  // Nothing in this executable registers the probe factory.  The call below
  // keeps the probe library in this executable's import table, which the
  // linker would otherwise drop as unused, so the loader loads the DLL before
  // main() and its static initializer registers the factory.
  TeuchosRemainderTest::probeLibraryAnchor ();

  // getLinearSolver is the function that reported the defect to users: with no
  // factory in view it throws std::invalid_argument, and that is what used to
  // fail Ifpack2 on Windows.  With the registry shared between the two images
  // the lookup succeeds, the probe factory is reached, and it throws its own
  // std::logic_error, which is what this test looks for.  Sibling types first:
  // std::invalid_argument derives from std::logic_error.
  bool reachedProbeFactory = false;
  try {
    Trilinos::Details::getLinearSolver
      <TeuchosRemainderTest::ProbeMV, TeuchosRemainderTest::ProbeOP,
       TeuchosRemainderTest::ProbeNorm> (TeuchosRemainderTest::probePackageName,
                                         "probe");
  }
  catch (const std::invalid_argument& e) {
    out << "getLinearSolver threw std::invalid_argument, so the lookup did not "
      "see the factory that the probe library registered: " << e.what ()
        << std::endl;
  }
  catch (const std::logic_error&) {
    reachedProbeFactory = true;
  }
  TEST_ASSERT( reachedProbeFactory );

  // This is the exact signature of the defect: the package-name registry says
  // the package did register (that set lives in teuchosremainder, so every
  // image sees the same one), while the factory map that the lookup consults
  // says it did not.  Pre-fix, this assertion held and the lookup above threw,
  // which is what produced "Package is valid, but it never registered".
  TEST_ASSERT( Trilinos::Details::Impl::registeredSomeLinearSolverFactory (
                 TeuchosRemainderTest::probePackageName) );
}

TEUCHOS_UNIT_TEST( LinearSolverFactorySharedRegistry, AnotherTypeDoesNotFindTheFactory )
{
  out << "The registry is keyed by the template parameters as well as by the "
    "package name" << std::endl;

  TeuchosRemainderTest::probeLibraryAnchor ();

  // The probe library registered <ProbeMV, ProbeOP, ProbeNorm> under this
  // package name, and nothing registered <ProbeMV, ProbeOP, ProbeOtherNorm>.
  // A lookup that came back non-null here would hand the caller a factory of
  // the wrong type, and the first virtual call through it would be undefined
  // behaviour.
  const std::shared_ptr<other_factory_type> factory =
    other_repository_type::getFactory (TeuchosRemainderTest::probePackageName);
  TEST_ASSERT( factory.get () == nullptr );
}

} // namespace (anonymous)
