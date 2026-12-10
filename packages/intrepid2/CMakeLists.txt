

#
# A) Define the package
#

TRIBITS_PACKAGE(Intrepid2)

#
# B) Set up package-specific options
#

TRIBITS_ADD_OPTION_AND_DEFINE(${PACKAGE_NAME}_ENABLE_DEBUG
  HAVE_INTREPID2_DEBUG
  "Enable a host of runtime debug checking."
  ${${PROJECT_NAME}_ENABLE_DEBUG}
  )

IF(${PACKAGE_NAME}_ENABLE_DEBUG_INF_CHECK_OVERRIDE)
  ## override the inf flag when it is needed e.g., refactoring dyn rank view
  TRIBITS_ADD_OPTION_AND_DEFINE(${PACKAGE_NAME}_ENABLE_DEBUG_INF_CHECK
    HAVE_INTREPID2_DEBUG_INF_CHECK
    "Enable a host of runtime debug checking for infs and nans."
    ${${PROJECT_NAME}_ENABLE_DEBUG})
ELSE()
  ## unless override is enabled, inf check is turned off by default
  TRIBITS_ADD_OPTION_AND_DEFINE(${PACKAGE_NAME}_ENABLE_DEBUG_INF_CHECK
    HAVE_INTREPID2_DEBUG_INF_CHECK
    "Enable a host of runtime debug checking for infs and nans."
    OFF)
ENDIF()   

# Defines Intrepid2_SHOW_DEPRECATED_WARNINGS and Intrepid2_HIDE_DEPRECATED_CODE
# (defaults taken from the corresponding Trilinos_* options); used by
# TRIBITS_CONFIGURE_FILE to define INTREPID2_DEPRECATED, INTREPID2_DEPRECATED_MSG
# and INTREPID2_HIDE_DEPRECATED_CODE in Intrepid2_config.h.
TRIBITS_ADD_SHOW_DEPRECATED_WARNINGS_OPTION()
# Exported so that deprecation warnings Intrepid2 issues without
# INTREPID2_DEPRECATED_MSG (see Intrepid2_Concepts.hpp) also honor the option.
SET(HAVE_INTREPID2_SHOW_DEPRECATED_WARNINGS ${${PACKAGE_NAME}_SHOW_DEPRECATED_WARNINGS})

# Basis and Cubature are moving to a single value-type template argument, and
# OrientationTools, ProjectionTools and LagrangianInterpolation to a single
# value type for their input and output views.  When ON, using different value
# types is a compile error; when OFF, it compiles with a deprecation warning.
TRIBITS_ADD_OPTION_AND_DEFINE(${PACKAGE_NAME}_ENFORCE_SINGLE_VALUE_TYPE
  HAVE_INTREPID2_ENFORCE_SINGLE_VALUE_TYPE
  "Require a single value type for the template arguments of Basis (output/point) and Cubature (point/weight), and for the input and output views of OrientationTools, ProjectionTools and LagrangianInterpolation."
  ON
  )
IF(${PACKAGE_NAME}_HIDE_DEPRECATED_CODE AND NOT ${PACKAGE_NAME}_ENFORCE_SINGLE_VALUE_TYPE)
  MESSAGE(STATUS "${PACKAGE_NAME}_HIDE_DEPRECATED_CODE=ON forces ${PACKAGE_NAME}_ENFORCE_SINGLE_VALUE_TYPE=ON")
  SET(${PACKAGE_NAME}_ENFORCE_SINGLE_VALUE_TYPE ON)
  SET(HAVE_INTREPID2_ENFORCE_SINGLE_VALUE_TYPE ON)
ENDIF()

#
# C) Add the libraries, tests, and examples
#
ADD_SUBDIRECTORY(src)

TRIBITS_ADD_TEST_DIRECTORIES(unit-test)

# performance tests 
TRIBITS_ADD_EXAMPLE_DIRECTORIES(perf-test)

#
# D) Do standard postprocessing
#

TRIBITS_PACKAGE_POSTPROCESS()
