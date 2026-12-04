ADD_SUBDIRECTORY(VerySimple)

IF(${PACKAGE_NAME}_ENABLE_Xpetra)
  TRIBITS_ADD_EXECUTABLE(
    CreateCrsGraphFromStencil
    SOURCES CreateCrsGraphFromStencil.cpp
    COMM serial mpi
  )

  FOREACH(TEST_NAME
      Serial1DThreePoint
      Serial2DFivePoint
      Serial3DSevenPoint
      Serial2DNinePointTwoDofs)
    TRIBITS_ADD_TEST(
      CreateCrsGraphFromStencil
      NAME CreateCrsGraphFromStencil_${TEST_NAME}
      ARGS ${TEST_NAME}
      COMM serial mpi
      NUM_MPI_PROCS 1
      STANDARD_PASS_OUTPUT
    )
  ENDFOREACH()

  FOREACH(TEST_NAME
      Mpi2DFivePoint
      Mpi2DNinePointTwoDofs
      Mpi3D27PointThreeDofs
      Mpi3DBrick27Point)
    TRIBITS_ADD_TEST(
      CreateCrsGraphFromStencil
      NAME CreateCrsGraphFromStencil_${TEST_NAME}
      ARGS ${TEST_NAME}
      COMM mpi
      NUM_MPI_PROCS 4
      STANDARD_PASS_OUTPUT
    )
  ENDFOREACH()

  TRIBITS_ADD_EXECUTABLE(
    CreateCrsGraphFromStencilGaleriPerformance
    SOURCES CreateCrsGraphFromStencilGaleriPerformance.cpp
    COMM mpi
    CATEGORIES BASIC PERFORMANCE
  )

  SET(GALERI_MESH_SIZE 300)
  SET(GALERI_ELASTICITY_MESH_SIZE 70)
  IF(Kokkos_ENABLE_CUDA OR
     Kokkos_ENABLE_HIP OR
     Kokkos_ENABLE_SYCL OR
     Kokkos_ENABLE_OPENMPTARGET OR
     Kokkos_ENABLE_OPENACC)
    SET(GALERI_MESH_SIZE 600)
    SET(GALERI_ELASTICITY_MESH_SIZE 150)
  ENDIF()
  SET(GALERI_STENCIL_ARGS
      "--nx=${GALERI_MESH_SIZE} --ny=${GALERI_MESH_SIZE} --nz=${GALERI_MESH_SIZE}")

  TRIBITS_ADD_TEST(
    CreateCrsGraphFromStencilGaleriPerformance
    NAME Galeri_Scalar7Point_Performance
    ARGS "${GALERI_STENCIL_ARGS}"
    COMM mpi
    NUM_MPI_PROCS 4
    STANDARD_PASS_OUTPUT
    RUN_SERIAL
    CATEGORIES PERFORMANCE
  )

  TRIBITS_ADD_EXECUTABLE(
    CreateCrsGraphFromStencilTpetraPerformance
    SOURCES CreateCrsGraphFromStencilTpetraPerformance.cpp
    COMM mpi
    CATEGORIES BASIC PERFORMANCE
  )

  TRIBITS_ADD_TEST(
    CreateCrsGraphFromStencilTpetraPerformance
    NAME Tpetra_Scalar7Point_Performance
    ARGS "${GALERI_STENCIL_ARGS}"
    COMM mpi
    NUM_MPI_PROCS 4
    STANDARD_PASS_OUTPUT
    RUN_SERIAL
    CATEGORIES PERFORMANCE
  )
  SET(GALERI_ELASTICITY_ARGS
      "--problem=Elasticity3D --nx=${GALERI_ELASTICITY_MESH_SIZE} --ny=${GALERI_ELASTICITY_MESH_SIZE} --nz=${GALERI_ELASTICITY_MESH_SIZE}")

  FOREACH(IMPLEMENTATION Galeri Tpetra)
    TRIBITS_ADD_TEST(
      CreateCrsGraphFromStencil${IMPLEMENTATION}Performance
      NAME ${IMPLEMENTATION}_Elasticity3D_Performance
      ARGS "${GALERI_ELASTICITY_ARGS}"
      COMM mpi
      NUM_MPI_PROCS 4
      STANDARD_PASS_OUTPUT
      RUN_SERIAL
      CATEGORIES PERFORMANCE
    )
  ENDFOREACH()

ENDIF()


IF(${PACKAGE_NAME}_ENABLE_Xpetra AND NOT ${PROJECT_NAME}_ENABLE_EXPLICIT_INSTANTIATION)
    
    TRIBITS_ADD_EXECUTABLE_AND_TEST(
      bug_5851
      SOURCES bug_5851.cpp
      NUM_MPI_PROCS 4
      COMM serial mpi
      )

ENDIF()

