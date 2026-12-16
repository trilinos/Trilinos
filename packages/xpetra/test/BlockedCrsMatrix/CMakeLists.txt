TRIBITS_ADD_EXECUTABLE_AND_TEST(
  BlockedCrsMatrix_Merge_UnitTests
  SOURCES
    BlockedCrsMatrix_Merge_UnitTests.cpp
    ../Xpetra_UnitTests.cpp
  COMM serial mpi
  NUM_MPI_PROCS 4
  STANDARD_PASS_OUTPUT
  )
