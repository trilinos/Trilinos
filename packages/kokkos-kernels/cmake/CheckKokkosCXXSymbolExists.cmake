include(CheckSourceCompiles)
include(CMakePushCheckState)

# Check whether $symbol is declared after #including $file, compiling with
# Kokkos' usage requirements in the language Kokkos sources are compiled as
# (CXX, or CUDA/HIP/SYCL with Kokkos_ENABLE_COMPILE_AS_CMAKE_LANGUAGE).
# Set $out to 1 if it is declared, and to "" otherwise.
# symbol can be the name of a macro.

function(check_kokkos_cxx_symbol_exists symbol file out)
  cmake_push_check_state(RESET)

  # Language Kokkos sources are compiled as. Kokkos_COMPILE_LANGUAGE is set by
  # an installed KokkosConfig.cmake; for an in-tree Kokkos (e.g. Trilinos)
  # mirror the selection logic from Kokkos' top-level CMakeLists.txt.
  if(Kokkos_COMPILE_LANGUAGE)
    set(_lang "${Kokkos_COMPILE_LANGUAGE}")
  elseif(Kokkos_ENABLE_COMPILE_AS_CMAKE_LANGUAGE AND Kokkos_ENABLE_CUDA)
    set(_lang CUDA)
  elseif(Kokkos_ENABLE_COMPILE_AS_CMAKE_LANGUAGE AND Kokkos_ENABLE_HIP)
    set(_lang HIP)
  elseif(Kokkos_ENABLE_COMPILE_AS_CMAKE_LANGUAGE AND Kokkos_ENABLE_SYCL)
    set(_lang SYCL)
  else()
    set(_lang CXX)
  endif()

  # Build a static library instead of an executable to skip linking, which
  # would need Kokkos' libraries and link options that may only be understood
  # by the device compiler.
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  # Archiving still runs ranlib, but a test project enabling only CUDA (and
  # not CXX) does not detect it, leaving an empty command that fails.
  # Reuse this project's ranlib.
  list(APPEND CMAKE_TRY_COMPILE_PLATFORM_VARIABLES CMAKE_RANLIB)

  # When CMAKE_CXX_COMPILER is not nvcc_wrapper, Kokkos routes compilation
  # through kokkos_launch_compiler via the global RULE_LAUNCH_COMPILE property,
  # which try_compile does not inherit. Forward it as a compiler launcher.
  get_property(_launcher GLOBAL PROPERTY RULE_LAUNCH_COMPILE)
  if(_launcher)
    separate_arguments(CMAKE_${_lang}_COMPILER_LAUNCHER UNIX_COMMAND "${_launcher}")
    list(APPEND CMAKE_TRY_COMPILE_PLATFORM_VARIABLES CMAKE_${_lang}_COMPILER_LAUNCHER)
  endif()

  # Expose kokkoscore's usage requirements through an imported interface
  # target that try_compile can consume. With an in-tree Kokkos (Trilinos
  # package build), Kokkos::kokkos is an ALIAS of a regular target, which
  # try_compile cannot use directly. With an installed Kokkos, the copy lets us
  # adjust the C++ standard feature for a CUDA/HIP-only test project.
  if(TARGET Kokkos::kokkoscore)
    set(_core Kokkos::kokkoscore)
  else()
    set(_core kokkoscore)
  endif()
  set(_adapter _kokkos_cxx_symbol_check_usage)
  if(NOT TARGET "${_adapter}")
    add_library("${_adapter}" INTERFACE IMPORTED)
  endif()

  # Copy properties verbatim so CMake evaluates generator expressions
  # (e.g. $<COMPILE_LANGUAGE:CUDA>) and handles option quoting.
  foreach(_prop IN ITEMS
      INTERFACE_INCLUDE_DIRECTORIES
      INTERFACE_SYSTEM_INCLUDE_DIRECTORIES
      INTERFACE_COMPILE_DEFINITIONS
      INTERFACE_COMPILE_OPTIONS
      INTERFACE_COMPILE_FEATURES
      INTERFACE_LINK_OPTIONS
      INTERFACE_LINK_DIRECTORIES)
    get_target_property(_value ${_core} "${_prop}")
    if(_value STREQUAL "_value-NOTFOUND")
      set(_value "")
    endif()
    # The test project only enables ${_lang}, so a cxx_std_NN requirement
    # cannot be satisfied there; use the equivalent ${_lang} feature.
    if(_prop STREQUAL "INTERFACE_COMPILE_FEATURES" AND _lang MATCHES "^(CUDA|HIP)$")
      string(TOLOWER "${_lang}" _lang_lower)
      string(REPLACE "cxx_std_" "${_lang_lower}_std_" _value "${_value}")
    endif()
    set_property(TARGET "${_adapter}" PROPERTY "${_prop}" "${_value}")
  endforeach()

  # Retain only directly named imported dependencies, such as Kokkos::CUDA
  # and Kokkos::mdspan. Ordinary in-tree targets cannot be consumed by
  # try_compile, and plain library names are irrelevant since we only compile.
  set(_imported_deps "")
  get_target_property(_deps ${_core} INTERFACE_LINK_LIBRARIES)
  foreach(_dep IN LISTS _deps)
    if(TARGET "${_dep}")
      get_target_property(_dep_imported "${_dep}" IMPORTED)
      if(_dep_imported)
        list(APPEND _imported_deps "${_dep}")
      endif()
    endif()
  endforeach()
  set_property(TARGET "${_adapter}" PROPERTY INTERFACE_LINK_LIBRARIES "${_imported_deps}")

  set(CMAKE_REQUIRED_LIBRARIES "${_adapter}")

  # Try to compile the same source as cmake uses for check_cxx_symbol_exists()
  # (but here we use language _lang from Kokkos_COMPILE_LANGUAGE, if set)
  check_source_compiles(${_lang} "
#include <${file}>
int main(int argc, char** argv) {
  (void)argv;
#ifndef ${symbol}
  return ((int*)(&${symbol}))[argc];
#else
  (void)argc;
  return 0;
#endif
}
" "${out}")

  cmake_pop_check_state()

  # Explicitly expose the result to the caller, in addition to the
  # cache entry maintained by check_source_compiles.
  set("${out}" "${${out}}" PARENT_SCOPE)
endfunction()
