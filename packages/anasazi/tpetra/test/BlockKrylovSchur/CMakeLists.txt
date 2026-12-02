
TRIBITS_ADD_EXECUTABLE_AND_TEST(
  Tpetra_BlockKrylovSchur_Lap_test
  SOURCES cxx_main_lap.cpp 
  ARGS 
    "--verbose"
    "--verbose --ortho=ICGS"
  COMM serial mpi
  )

IF(${PACKAGE_NAME}_ENABLE_Amesos2)

TRIBITS_ADD_EXECUTABLE_AND_TEST(
  Tpetra_BlockKrylovSchur_qevp_test
  SOURCES cxx_qevp.cpp
  ARGS
    "--verbose"
  COMM serial mpi
  )

  TRIBITS_COPY_FILES_TO_BINARY_DIR(Tpetra_BlockKrylovSchur_CopyFiles
    SOURCE_DIR ${PACKAGE_SOURCE_DIR}/testmatrices
    SOURCE_FILES linearized_qevp_A.hb linearized_qevp_B.hb
    EXEDEPS Tpetra_BlockKrylovSchur_qevp_test
    )

ENDIF()

IF (Tpetra_INST_COMPLEX_DOUBLE)
  TRIBITS_ADD_EXECUTABLE_AND_TEST(
    Tpetra_BlockKrylovSchur_Complex_test
    SOURCES cxx_main_complex.cpp
    ARGS
    "--herm --verbose"
    "--nonherm --verbose"
    COMM serial mpi
    )

  TRIBITS_COPY_FILES_TO_BINARY_DIR(Tpetra_BlockKrylovSchur_ComplexCopyFiles
    SOURCE_DIR ${PACKAGE_SOURCE_DIR}/testmatrices
    SOURCE_FILES mhd1280a.cua mhd1280b.cua mhd1280a.mtx mhd1280b.mtx
    EXEDEPS Tpetra_BlockKrylovSchur_Complex_test
    )
ENDIF ()
