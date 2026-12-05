// @HEADER
// *****************************************************************************
//                    Teuchos: Common Tools Package
//
// Copyright 2004 NTESS and the Teuchos contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

/// \file
/// \brief Registration side of the shared-registry test.
///
/// This file is built into a separate shared library, so that the
/// registration below happens in a different module than the lookup in
/// LookupFromExe.cpp.

#include "ProbeTypes.hpp"

namespace TeuchosRemainderTest {
namespace {

/// \brief Registers the probe factory when the loader loads this library.
///
/// Trilinos expects packages to register before main() runs, which is exactly
/// when static initializers of a shared library run.
struct ProbeRegistration {
  ProbeRegistration ()
  {
    Trilinos::Details::registerLinearSolverFactory
      <ProbeMV, ProbeOP, ProbeNorm> (probePackageName,
                                     std::make_shared<ProbeFactory> ());
  }
};

ProbeRegistration probeRegistration;

} // namespace (anonymous)

void probeLibraryAnchor () {}

} // namespace TeuchosRemainderTest
