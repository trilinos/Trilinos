# The bug this test guards against only exists when the registering module and
# the looking-up module are different images.  In a static build both live in
# one image, where the linker merges the two copies of the class template's
# static data member, so the test would pass even with the bug present.
IF(BUILD_SHARED_LIBS)

  # Registration side: a separate shared library, so that the registration
  # really happens in another module than the lookup.
  TRIBITS_ADD_LIBRARY(
    teuchosremainder_linsolfactory_probe
    SOURCES RegisterInLibrary.cpp
    TESTONLY
    )

  # Lookup side: the test executable.
  TRIBITS_ADD_EXECUTABLE_AND_TEST(
    LinearSolverFactorySharedRegistry
    SOURCES
      LookupFromExe.cpp
      ${TEUCHOS_STD_UNIT_TEST_MAIN}
    TESTONLYLIBS teuchosremainder_linsolfactory_probe
    COMM serial mpi
    STANDARD_PASS_OUTPUT
    )

ENDIF()
