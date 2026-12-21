ASSERT_DEFINED(Python3_EXECUTABLE)

TRIBITS_COPY_FILES_TO_BINARY_DIR(
  MueLuGPTunePythonDemo_cp
  SOURCE_FILES
    diffusion_gptune_demo.py
    fake_muelu_tuning_worker.py
    muelu_gptune_worker.py
    muelu_llm_worker.py
)

IF(Python3_EXECUTABLE)
  SET(MUELU_GPTUNE_DEMO_PYTHONPATH "$ENV{PYTHONPATH}")
  IF(NOT "${${PACKAGE_NAME}_AUTOTUNE_PYTHONPATH}" STREQUAL "")
    # Use the GPTune path by itself when provided.  Appending the ambient
    # PYTHONPATH can mix this test's Python with incompatible site-packages
    # from the Trilinos build environment.
    SET(MUELU_GPTUNE_DEMO_PYTHONPATH "${${PACKAGE_NAME}_AUTOTUNE_PYTHONPATH}")
  ENDIF()

  IF(${PACKAGE_NAME}_ENABLE_GPTUNE_PYTHON_DEMO)
  TRIBITS_ADD_TEST(
    ${Python3_EXECUTABLE}
    NOEXEPREFIX
    NOEXESUFFIX
    NAME GPTunePythonIntegration
    ARGS "diffusion_gptune_demo.py --muelu-driver $<TARGET_FILE:${PACKAGE_NAME}_Driver> --work-dir GPTunePythonIntegrationWork --nx 24 --ny 24 --nrun 4"
    NUM_MPI_PROCS 1
    COMM serial mpi
    CATEGORIES BASIC
    PASS_REGULAR_EXPRESSION "GPTUNE_DEMO_(BEST|SKIP)"
    ENVIRONMENT "PYTHONPATH=${MUELU_GPTUNE_DEMO_PYTHONPATH}"
  )
  ENDIF()

  IF(${PACKAGE_NAME}_ENABLE_AUTOTUNE_WORKER)
    # MueLu-owned tuning driven purely by the autotune sublist of an XML input.
    CONFIGURE_FILE(gptune_worker_poisson.xml.in
                   ${CMAKE_CURRENT_BINARY_DIR}/gptune_worker_poisson.xml @ONLY)
    # Same problem with candidates proposed by an LLM.  Not registered as a
    # test because it needs network access and API credentials.
    CONFIGURE_FILE(llm_worker_poisson.xml.in
                   ${CMAKE_CURRENT_BINARY_DIR}/llm_worker_poisson.xml @ONLY)
    CONFIGURE_FILE(llm_open_poisson.xml.in
                   ${CMAKE_CURRENT_BINARY_DIR}/llm_open_poisson.xml @ONLY)

    # Open mode (no search space) driven by the deterministic fake worker.
    CONFIGURE_FILE(open_worker_poisson.xml.in
                   ${CMAKE_CURRENT_BINARY_DIR}/open_worker_poisson.xml @ONLY)
    FOREACH(NP 1 2)
      TRIBITS_ADD_TEST(
        Driver
        NAME AutotuneOpenModeFakeWorker
        DIRECTORY ../scaling
        ARGS "--xml=open_worker_poisson.xml --matrixType=Laplace2D --nx=60 --ny=60"
        NUM_MPI_PROCS ${NP}
        COMM serial mpi
        PASS_REGULAR_EXPRESSION "FAKE_OPEN_SCRIPT_OK"
        FAIL_REGULAR_EXPRESSION "FAKE_OPEN_SCRIPT_MISMATCH"
      )
    ENDFOREACH()

    TRIBITS_ADD_TEST(
      Driver
      NAME AutotuneWorkerXMLPoisson
      DIRECTORY ../scaling
      ARGS "--xml=gptune_worker_poisson.xml --matrixType=Laplace2D --nx=60 --ny=60"
      NUM_MPI_PROCS 2
      COMM serial mpi
      PASS_REGULAR_EXPRESSION "Belos converged"
      ENVIRONMENT "PYTHONPATH=${MUELU_GPTUNE_DEMO_PYTHONPATH}"
    )
  ENDIF()
ENDIF()
