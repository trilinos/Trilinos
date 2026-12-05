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

#include "ProbeTypes.hpp"
#include "Teuchos_UnitTestHarness.hpp"

#include <memory>
#include <string>

namespace {

using factory_type = Trilinos::Details::LinearSolverFactory
  <TeuchosRemainderTest::ProbeMV, TeuchosRemainderTest::ProbeOP,
   TeuchosRemainderTest::ProbeNorm>;
using repository_type = Trilinos::Details::Impl::LinearSolverFactoryRepository
  <TeuchosRemainderTest::ProbeMV, TeuchosRemainderTest::ProbeOP,
   TeuchosRemainderTest::ProbeNorm>;

TEUCHOS_UNIT_TEST( LinearSolverFactorySharedRegistry, FactoryFromLibraryIsVisibleInExe )
{
  out << "Look up, from this executable, the factory that the probe library "
    "registered" << std::endl;

  // Nothing in this executable registers the probe factory.  Touching the
  // library makes the loader load it, which runs its static initializer.
  TeuchosRemainderTest::probeLibraryAnchor ();

  const std::shared_ptr<factory_type> factory =
    repository_type::getFactory (TeuchosRemainderTest::probePackageName);
  TEST_ASSERT( factory.get () != nullptr );

  // This is the exact signature of the defect: the package-name registry says
  // the package did register (that set lives in teuchosremainder, so every
  // image sees the same one), while the factory map that the lookup consults
  // says it did not.  Pre-fix, this assertion held and the one above failed,
  // which is what produced "Package is valid, but it never registered".
  TEST_ASSERT( Trilinos::Details::Impl::registeredSomeLinearSolverFactory (
                 TeuchosRemainderTest::probePackageName) );
}

TEUCHOS_UNIT_TEST( LinearSolverFactorySharedRegistry, UnregisteredPackageIsNotFound )
{
  out << "Sanity check: the registry does not invent factories for names that "
    "nobody registered" << std::endl;

  const std::shared_ptr<factory_type> factory =
    repository_type::getFactory ("TeuchosLinearSolverFactoryProbeNotRegistered");
  TEST_ASSERT( factory.get () == nullptr );
}

} // namespace (anonymous)
