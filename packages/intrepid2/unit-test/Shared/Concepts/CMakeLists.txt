# Compile-time checks of the concepts in Intrepid2_Concepts.hpp; built in
# every configuration, including the default Intrepid2_ENFORCE_SINGLE_VALUE_TYPE=ON.
TRIBITS_ADD_EXECUTABLE_AND_TEST(
  Test_01
  SOURCES test_01.cpp
  NUM_MPI_PROCS 1
  PASS_REGULAR_EXPRESSION "TEST PASSED"
  ADD_DIR_TO_NAME
  )
