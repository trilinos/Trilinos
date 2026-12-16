
TRIBITS_INCLUDE_DIRECTORIES(${${PACKAGE_NAME}_SOURCE_DIR})
TRIBITS_INCLUDE_DIRECTORIES(${CMAKE_CURRENT_BINARY_DIR})
TRIBITS_INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR})
TRIBITS_INCLUDE_DIRECTORIES(${${PACKAGE_NAME}_SOURCE_DIR}/krino/unit_test_utils)

FILE(GLOB SOURCES *.cpp)

# Akri_Unit_CDMesh.cpp exercises rebalance_utils::rebalance_mesh / have_parmetis
# and includes Akri_MeshClone.hpp (mesh_clone), which sit above krino_decomp.
# Under TriBITS the whole krino package is auto-linked, so those intra-package
# libs are not listed here (doing so is deprecated).  The SierraCMake and bjam
# builds do not auto-link the package, so they list rebalance_utils/mesh_clone
# explicitly on this test target.  krino_lib (external-only) is never used.
TRIBITS_ADD_EXECUTABLE(
    krino_decomp_utest
    SOURCES ${SOURCES}
    COMM serial mpi
    NOEXEPREFIX NOEXESUFFIX
    TESTONLYLIBS krino_unit_test_utils_lib)

# Tests in suites named Heavy* (the decompositions of faceted surfaces with sharp features, and their invariance to
# ids and processors) take most of the time of these tests: about a minute in an optimized build on 4 processors, and
# over 10 minutes in a debug build.  So they run in a test of their own, on 4 processors only, and only in optimized
# builds.  (Sierra's tests run them in every build.)  Put a test that takes seconds in a Heavy suite.
TRIBITS_ADD_TEST(krino_decomp_utest
    NAME Krino_Basic
    ARGS "--gtest_filter=-*Random*:*Study*:Heavy*"
    COMM serial mpi
    NUM_MPI_PROCS 1-4
    NOEXEPREFIX NOEXESUFFIX)

IF (NOT ${PROJECT_NAME}_ENABLE_DEBUG)
  TRIBITS_ADD_TEST(krino_decomp_utest
      NAME Krino_Decomposition_Heavy
      ARGS "--gtest_filter=Heavy*-*Random*:*Study*"
      COMM mpi
      NUM_MPI_PROCS 4
      NOEXEPREFIX NOEXESUFFIX)
ENDIF()

TRIBITS_ADD_TEST(krino_decomp_utest
    NAME Krino_Robustness
    ARGS "--gtest_filter=*Random*"
    COMM serial mpi
    NUM_MPI_PROCS 1-4
    NOEXEPREFIX NOEXESUFFIX)
