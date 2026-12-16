
TRIBITS_INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR})
TRIBITS_INCLUDE_DIRECTORIES(${PARENT_PACKAGE_SOURCE_DIR}/disc-fe/test/equation_set)
TRIBITS_INCLUDE_DIRECTORIES(${PARENT_PACKAGE_SOURCE_DIR}/disc-fe/test/closure_model)
TRIBITS_INCLUDE_DIRECTORIES(${PACKAGE_SOURCE_DIR}/test/bcstrategy)

SET(main_driver_SOURCES
  user_app_NOXObserverFactory.hpp
  user_app_NOXObserver_WriteToExodus.hpp
  user_app_NOXObserver_NeumannBCAnalyticSystemTest.hpp
  )

TRIBITS_ADD_EXECUTABLE(
  main_driver
  SOURCES main_driver.cpp ${main_driver_SOURCES}
  )

TRIBITS_ADD_EXECUTABLE(
  xml_to_yaml
  SOURCES Panzer_xml_to_yaml.cpp
  )

TRIBITS_ADD_EXECUTABLE(
  write_exodus_initial_condition
  SOURCES write_exodus_initial_condition.cpp ${PANZER_UNIT_TEST_MAIN}
  )

TRIBITS_COPY_FILES_TO_BINARY_DIR(main_driver_files
  SOURCE_FILES
    energy-ss.xml
    energy-ss-tp.xml
    energy-ss-tp-classic-workset-evaluation.xml
    energy-ss-tp-fe-assembly.xml
    energy-ss-point-calc.xml
    energy-ss-tp-delay-prec.xml
    energy-ss-loca-eigenvalue.xml
    energy-ss-blocked.xml
    energy-transient-tempus-blocked.xml
    energy-transient-tempus-opt-blocked-fd-deriv.xml
    energy-transient-tempus-opt-blocked-analytic-deriv.xml
    energy-transient-tempus-opt-nonblocked-analytic-deriv.xml
    energy-transient-tempus-opt-blocked-probe-analytic-deriv.xml
    rol_params.xml
    energy-neumann.xml
    energy-ss-blocked-tp.xml
    energy-ss-blocked-tp-fe-assembly.xml
    periodic_wedge.xml
    periodic_wedge.pam
    energy-periodic-32bit-limit.xml
    energy-ss-tp-multiblock-ic-bc-issue.xml
    energy-ss-tp-multiblock-ic-bc-issue.jou
    energy-ss-tp-multiblock-ic-bc-issue.gen
    make-mesh.sh
    do-runs-multiblock.sh
    set_seacas_decomp.sh
    energy-load-cell-data.xml
  EXEDEPS main_driver xml_to_yaml
  )

IF(PANZER_HAVE_EPETRA_STACK)
  TRIBITS_ADD_ADVANCED_TEST(
    main_driver_energy-ss
    TEST_0 EXEC main_driver
      ARGS  --i=energy-ss.xml --exodus-io-num-procs=1
      PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
      XHOST trilinos-test.sandia.gov trilinos-test2.sandia.gov zan.sandia.gov
    )

  TRIBITS_ADD_ADVANCED_TEST(
    main_driver_energy-ss-blocked
    TEST_0 EXEC main_driver
      ARGS  --i=energy-ss-blocked.xml
      PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    )
ENDIF(PANZER_HAVE_EPETRA_STACK)

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-tp
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-tp.xml --exodus-io-num-procs=1
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-tp-classic-workset-evaluation
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-tp-classic-workset-evaluation.xml --exodus-io-num-procs=1 --classic-workset-evaluation
    PASS_REGULAR_EXPRESSION_ALL "Workset evaluation mode: classic" "panzer::MainDriver run completed."
  )

# Assembling the Jacobian into a Tpetra::FECrsMatrix.  Tested against
# analytic solution and the classic assembly path.
TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-tp-FEAssembly
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-tp-fe-assembly.xml --exodus-io-num-procs=1 --assembly=fe
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    NUM_MPI_PROCS 2
    OUTPUT_FILE main_driver-FEAssembly-fe.out
  TEST_1 EXEC main_driver
    ARGS  --i=energy-ss-tp-fe-assembly.xml --exodus-io-num-procs=1 --assembly=classic
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    NUM_MPI_PROCS 2
    OUTPUT_FILE main_driver-FEAssembly-classic.out
  TEST_2 CMND python3
    ARGS ${PACKAGE_SOURCE_DIR}/example/utilities/compareAssemblyModes.py
         main_driver-FEAssembly-fe.out
         main_driver-FEAssembly-classic.out
         "Temperature Integral=0.5"
    PASS_REGULAR_EXPRESSION "Test Passed"
  COMM mpi
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-point-calc
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-point-calc.xml --exodus-io-num-procs=1 --point-calc
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    NUM_MPI_PROCS 4
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-tp-delay-prec
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-tp-delay-prec.xml
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-loca-eigenvalue
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-loca-eigenvalue.xml
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-blocked-tp
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-blocked-tp.xml
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
  )

# Blocked counterpart of main_driver_energy-ss-tp-FEAssembly: assembles each block of the
# Jacobian into a Tpetra::FECrsMatrix.  Tested against the analytic solution and the classic
# assembly path.  The four responses cover all four blocks of the field order.
TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-blocked-tp-FEAssembly
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-blocked-tp-fe-assembly.xml --assembly=fe
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    NUM_MPI_PROCS 2
    OUTPUT_FILE main_driver-blocked-FEAssembly-fe.out
  TEST_1 EXEC main_driver
    ARGS  --i=energy-ss-blocked-tp-fe-assembly.xml --assembly=classic
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    NUM_MPI_PROCS 2
    OUTPUT_FILE main_driver-blocked-FEAssembly-classic.out
  TEST_2 CMND python3
    ARGS ${PACKAGE_SOURCE_DIR}/example/utilities/compareAssemblyModes.py
         main_driver-blocked-FEAssembly-fe.out
         main_driver-blocked-FEAssembly-classic.out
         "T0 Integral=0.5"
         "T2 Integral=0.5"
         "T3 Integral=0.5"
         "T4 Integral=0.5"
    PASS_REGULAR_EXPRESSION "Test Passed"
  COMM mpi
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-periodic-32bit-limit
  TEST_0 EXEC main_driver
    ARGS  --i=energy-periodic-32bit-limit.xml
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-neumann
  TEST_0 EXEC main_driver
    ARGS  --i=energy-neumann.xml --flux-calc
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    NUM_MPI_PROCS 1
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy-ss-tp-multiblock-ic-bc-issue
  TEST_0 EXEC main_driver
    ARGS  --i=energy-ss-tp-multiblock-ic-bc-issue.xml --time
    PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    NUM_MPI_PROCS 2
    ENVIRONMENT IOSS_PROPERTIES=DECOMPOSITION_METHOD=rib
  )

TRIBITS_ADD_ADVANCED_TEST(
  main_driver_energy_load_cell_data
  TEST_0 EXEC write_exodus_initial_condition
    NUM_MPI_PROCS 1
    STANDARD_PASS_OUTPUT
  TEST_1 EXEC main_driver
    ARGS  --i=energy-load-cell-data.xml --time
    PASS_REGULAR_EXPRESSION ": 0.970"
    NUM_MPI_PROCS 2
    ENVIRONMENT IOSS_PROPERTIES=DECOMPOSITION_METHOD=rib
  )

IF(${PACKAGE_NAME}_ENABLE_Teko)
  IF(${PACKAGE_NAME}_ENABLE_Tempus)
    # Simple Tempus transient test
    TRIBITS_ADD_ADVANCED_TEST(
      main_driver_energy-transient-tempus-blocked
      TEST_0 EXEC main_driver
        ARGS  --i=energy-transient-tempus-blocked.xml
        PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
      )

    # Optimization with ROL (currently doesn't support GPU devices)
    IF(${PACKAGE_NAME}_ENABLE_ROL AND NOT Kokkos_ENABLE_CUDA AND NOT Kokkos_ENABLE_HIP)
      TRIBITS_ADD_EXECUTABLE(
        main_driver_opt
        SOURCES main_driver_opt.cpp ${main_driver_SOURCES} user_app_ROLTempusReducedObjective.hpp user_app_TransientObjective.hpp user_app_TransientObjective_impl.hpp user_app_TransientObjective.cpp user_app_Utilities.hpp user_app_Utilities.cpp
      )
      # Only run in opt builds. It is too slow for debug builds and we
      # get random timeouts.  Also protect against case sensitivity in
      # the build type.
      option(PANZER_THIS_IS_AN_OPT_BUILD
       "Enable the transient optimization tests (automatically disabled for Debug builds)."
       TRUE)
      string(TOUPPER "${CMAKE_BUILD_TYPE}" _panzer_build_type_upper_case)
      IF (_panzer_build_type_upper_case STREQUAL "DEBUG")
        set(PANZER_THIS_IS_AN_OPT_BUILD FALSE)
      ENDIF()
      TRIBITS_ADD_ADVANCED_TEST(
        main_driver_energy-transient-tempus-opt-blocked-fd-deriv
        EXCLUDE_IF_NOT_TRUE PANZER_THIS_IS_AN_OPT_BUILD
        TEST_0 EXEC main_driver_opt
          ARGS --i=energy-transient-tempus-opt-blocked-fd-deriv.xml
          PASS_REGULAR_EXPRESSION "panzer::MainDriverOpt run completed."
          NUM_MPI_PROCS 4
        )
      TRIBITS_ADD_ADVANCED_TEST(
        main_driver_energy-transient-tempus-opt-blocked-analytic-deriv
        EXCLUDE_IF_NOT_TRUE PANZER_THIS_IS_AN_OPT_BUILD
        TEST_0 EXEC main_driver_opt
          ARGS --i=energy-transient-tempus-opt-blocked-analytic-deriv.xml
          PASS_REGULAR_EXPRESSION "panzer::MainDriverOpt run completed."
          NUM_MPI_PROCS 4
        )
      # Same problem on a single (non-blocked) field order, so the plain
      # TpetraLinearObjFactory and GatherSolution/GatherTangent_Tpetra are
      # covered rather than only their blocked counterparts.
      TRIBITS_ADD_ADVANCED_TEST(
        main_driver_energy-transient-tempus-opt-nonblocked-analytic-deriv
        EXCLUDE_IF_NOT_TRUE PANZER_THIS_IS_AN_OPT_BUILD
        TEST_0 EXEC main_driver_opt
          ARGS --i=energy-transient-tempus-opt-nonblocked-analytic-deriv.xml
          PASS_REGULAR_EXPRESSION "panzer::MainDriverOpt run completed."
          NUM_MPI_PROCS 4
        )
      # Objective driven by a probe response on TEST_TEMPERATURE, which lives in
      # a non-zero block of the product vector, so the blocked probe derivative
      # scatter is exercised.
      TRIBITS_ADD_ADVANCED_TEST(
        main_driver_energy-transient-tempus-opt-blocked-probe-analytic-deriv
        EXCLUDE_IF_NOT_TRUE PANZER_THIS_IS_AN_OPT_BUILD
        TEST_0 EXEC main_driver_opt
          ARGS --i=energy-transient-tempus-opt-blocked-probe-analytic-deriv.xml
          PASS_REGULAR_EXPRESSION "panzer::MainDriverOpt run completed."
          NUM_MPI_PROCS 4
        )
    ENDIF()

  ENDIF()
ENDIF()

IF(${PACKAGE_NAME}_ENABLE_Pamgen)
  TRIBITS_ADD_ADVANCED_TEST(
    periodic_wedge
    TEST_0 EXEC main_driver
      ARGS  --i=periodic_wedge.xml
      PASS_REGULAR_EXPRESSION "panzer::MainDriver run completed."
    )
ENDIF()
