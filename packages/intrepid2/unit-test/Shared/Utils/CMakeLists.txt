# Compile-time checks of the type traits in Intrepid2_Utils.hpp.
TRIBITS_ADD_EXECUTABLE_AND_TEST(
  Test_01
  SOURCES test_01.cpp
  NUM_MPI_PROCS 1
  PASS_REGULAR_EXPRESSION "TEST PASSED"
  ADD_DIR_TO_NAME
  )
