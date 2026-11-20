TRIBITS_ADD_EXECUTABLE(
	geometricpreconditioner
	SOURCES main.cpp
)

TRIBITS_COPY_FILES_TO_BINARY_DIR(geometricpreconditionerCopyFiles
    DEST_FILES ParameterList.xml
    SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}
    DEST_DIR ${CMAKE_CURRENT_BINARY_DIR}
    EXEDEPS geometricpreconditioner
)

###########################
# GeometricPreconditioner #
###########################
## Tpetra
TRIBITS_ADD_TEST(
geometricpreconditioner
NAME test_geometricpreconditioner
ARGS ""
COMM mpi
NUM_MPI_PROCS 2
)
