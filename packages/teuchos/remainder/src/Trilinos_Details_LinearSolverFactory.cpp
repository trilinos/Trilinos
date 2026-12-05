// @HEADER
// *****************************************************************************
//                    Teuchos: Common Tools Package
//
// Copyright 2004 NTESS and the Teuchos contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "Trilinos_Details_LinearSolverFactory.hpp"
#include <map>
#include <set>

namespace Trilinos {
namespace Details {
namespace Impl {

namespace { // (anonymous)

// All package names that registerLinearSolverFactory has seen,
// for any combination of template parameters MV and OP.
static std::set<std::string>* packageNames_ = NULL;

// atexit() hook for freeing packageNames_.
void freePackageNames ()
{
  if (packageNames_ != NULL) {
    delete packageNames_;
    packageNames_ = NULL;
  }
}

void createPackageNames ()
{
  if (packageNames_ == NULL) {
    packageNames_ = new std::set<std::string> ();
    // It _is_ possible for atexit() to fail (e.g., because it ran
    // out of memory for storing callbacks).  We could throw an
    // exception here in that case, but I think it's better just
    // to let the minor memory leak happen.
    (void) atexit (freePackageNames);
  }
}

// One type-erased registry for the whole process.
//
// LinearSolverFactoryRepository keeps its factories in a static data member of
// a class template, and every Windows DLL or EXE that instantiates the template
// gets its own copy of that member.  A factory registered in one DLL (Amesos2
// registers inside amesos2.dll) is then invisible to a lookup from another
// image (Ifpack2 looks up from ifpack2.dll).  ELF merges those copies,
// PE/COFF does not, so the storage lives here instead: a single non-template
// map in teuchosremainder.dll that every image calls into.
//
// The map is keyed by the type names of MV, OP and NormType plus the package
// name, and holds std::shared_ptr<void> so that one map can serve every
// instantiation.
std::map<std::string, std::shared_ptr<void>, std::less<> >&
erasedFactories ()
{
  // Deliberately never freed: the factories' deleters belong to the DLLs that
  // created them, and those may already be unloaded when this library detaches
  // at exit.  A function-local static gives thread-safe lazy initialisation
  // without a file-scope pointer or an atexit() hook.
  static std::map<std::string, std::shared_ptr<void>, std::less<> >* factories =
    new std::map<std::string, std::shared_ptr<void>, std::less<> > ();
  return *factories;
}

} // namespace (anonymous)

void storeLinearSolverFactory (std::string_view key,
                               const std::shared_ptr<void>& factory)
{
  auto& factories = erasedFactories ();
  // Registration stays first-come, first-served, as it was before.
  if (factories.find (key) == factories.end ()) {
    factories.emplace (std::string (key), factory);
  }
}

std::shared_ptr<void>
retrieveLinearSolverFactory (std::string_view key)
{
  const auto& factories = erasedFactories ();
  const auto it = factories.find (key);
  return it == factories.end () ? nullptr : it->second;
}

bool rememberRegisteredSomeLinearSolverFactory (const std::string& packageName)
{
  createPackageNames ();
  TEUCHOS_TEST_FOR_EXCEPTION
    (packageNames_ == NULL, std::logic_error, "Trilinos::Details::"
     "Impl::rememberRegisteredSomeLinearSolverFactory: "
     "Should never get here!  packageNames_ is NULL.");

  std::pair<std::set<std::string>::iterator, bool> ret =
    packageNames_->insert (packageName);
  // ret.second is true if the item was NOT in the set before.
  return ! ret.second;
}

bool registeredSomeLinearSolverFactory (const std::string& packageName)
{
  createPackageNames ();
  TEUCHOS_TEST_FOR_EXCEPTION
    (packageNames_ == NULL, std::logic_error, "Trilinos::Details::"
     "Impl::rememberRegisteredSomeLinearSolverFactory: "
     "Should never get here!  packageNames_ is NULL.");

  std::set<std::string>::const_iterator it = packageNames_->find (packageName);
  return it != packageNames_->end ();
}

bool haveLinearSolverFactoryRunTimeRegistration ()
{
#if defined(TRILINOS_HAVE_LINEAR_SOLVER_FACTORY_REGISTRATION)
  return true;
#else // NOT defined(TRILINOS_HAVE_LINEAR_SOLVER_FACTORY_REGISTRATION)
  return false;
#endif // defined(TRILINOS_HAVE_LINEAR_SOLVER_FACTORY_REGISTRATION)
}

} // namespace Impl
} // namespace Details
} // namespace Trilinos


