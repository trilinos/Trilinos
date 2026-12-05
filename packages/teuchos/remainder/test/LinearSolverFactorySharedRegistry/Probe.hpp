// @HEADER
// *****************************************************************************
//                    Teuchos: Common Tools Package
//
// Copyright 2004 NTESS and the Teuchos contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#ifndef TRILINOS_DETAILS_LINEAR_SOLVER_FACTORY_PROBE_HPP
#define TRILINOS_DETAILS_LINEAR_SOLVER_FACTORY_PROBE_HPP

#include "Trilinos_Details_LinearSolver.hpp"
#include "Trilinos_Details_LinearSolverFactory.hpp"

#include <memory>
#include <stdexcept>
#include <string>

namespace TeuchosRemainderTest {

/// \brief Stand-ins for a solver package's (multi)vector, operator and
///   residual norm types.
///
/// The test only asks whether the registry is shared between two modules, so
/// these types just need to be complete and distinct: TypeNameTraits names
/// them, and the registry keys factories by those names.  ProbeOtherNorm is a
/// second norm type, there to check that the key depends on the template
/// parameters and not only on the package name.
struct ProbeMV {};
struct ProbeOP {};
struct ProbeNorm {};
struct ProbeOtherNorm {};

/// \brief Name under which the probe library registers its factory.
///
/// Deliberately not the name of a real Trilinos package.
inline constexpr char probePackageName[] = "TeuchosLinearSolverFactoryProbe";

/// \brief Factory that never creates a solver.
///
/// What matters here is whether a lookup can see the factory that another
/// module registered, not what the factory would create.
class ProbeFactory : public Trilinos::Details::LinearSolverFactory
  <ProbeMV, ProbeOP, ProbeNorm> {
public:
  Teuchos::RCP<Trilinos::Details::LinearSolver<ProbeMV, ProbeOP, ProbeNorm> >
  getLinearSolver (const std::string& /* solverName */) override
  {
    throw std::logic_error ("ProbeFactory::getLinearSolver: this test never "
                            "creates solvers.");
  }
};

/// \brief Function the test executable calls so that the probe library lands in
///   its import table.
///
/// The executable uses no other symbol from this library, and the linker drops
/// an import that nothing references, so without this call the DLL would never
/// be loaded, its static initializer would never run, and nothing would be
/// registered.  Loading the library is what registers the factory.
void probeLibraryAnchor ();

} // namespace TeuchosRemainderTest

#endif // TRILINOS_DETAILS_LINEAR_SOLVER_FACTORY_PROBE_HPP
