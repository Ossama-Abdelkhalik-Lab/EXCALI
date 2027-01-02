cmake_minimum_required(VERSION 3.20)
project(ExCALI VERSION 0.1.0 LANGUAGES Fortran)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(EXCALI_BASE_FLAGS -ffree-line-length-none -fno-fast-math)
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM" AND UNIX)
    # By default ifx may reorder sums, assume there are no NaNs and flush tiny
    # numbers to zero. The solver relies on the order and on its NaN checks.
    set(EXCALI_BASE_FLAGS -fp-model=precise -no-ftz)
else()
    message(FATAL_ERROR "ExCALI is built and tested with GNU Fortran, and with Intel's ifx on Linux")
endif()
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(excali_top_level ON)
else()
    set(excali_top_level OFF)      # included by another project with add_subdirectory
endif()
option(EXCALI_OPENMP "Solve large batches on several threads" ON)
option(EXCALI_BUILD_TESTS "Build the tests and the example" ${excali_top_level})
option(EXCALI_BUILD_PREVIOUS "Build the previous versions, ExCALI v0 and v1.1" OFF)
# Extra Fortran flags, appended after each library's own (-O3 and
# EXCALI_BASE_FLAGS). CMAKE_Fortran_FLAGS come first
# on the command line, so -fno-fast-math silently resets any flag there that
# -ffast-math controls (e.g. -fno-trapping-math); pass such flags here.
set(EXCALI_EXTRA_FLAGS "" CACHE STRING "Fortran flags appended after every library's own")
separate_arguments(EXCALI_EXTRA_FLAGS_LIST NATIVE_COMMAND "${EXCALI_EXTRA_FLAGS}")
# The solver's speed flags. Both keep IEEE results and the solver's NaN checks:
# -fno-trapping-math lets branches around divisions and square roots be
# if-converted (floating-point exception flags may be raised speculatively),
# -finline-limit=2000 inlines the stage helpers. Measured in docs/HISTORY.md
# (2026-12-02). EXCALI_EXTRA_FLAGS comes after and can undo them.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(EXCALI_SPEED_FLAGS -fno-trapping-math -finline-limit=2000)
endif()
if(EXCALI_OPENMP)
    find_package(OpenMP REQUIRED COMPONENTS Fortran)
endif()

# excali: Fortran library. excali_c: the same solver behind the C interface
# (include/excali.h), a shared library that python/excali.py loads.
add_library(excali src/excali_solver.f90)
add_library(excali_c SHARED src/excali_solver.f90 src/excali_c.f90)
target_include_directories(excali_c PUBLIC "${PROJECT_SOURCE_DIR}/include")
foreach(lib excali excali_c)
    set(modules "${PROJECT_BINARY_DIR}/${lib}_modules")
    file(MAKE_DIRECTORY "${modules}")
    set_target_properties(${lib} PROPERTIES Fortran_MODULE_DIRECTORY "${modules}")
    target_include_directories(${lib} PUBLIC "${modules}")
    target_compile_options(${lib} PRIVATE -O3 ${EXCALI_BASE_FLAGS}
        ${EXCALI_SPEED_FLAGS} ${EXCALI_EXTRA_FLAGS_LIST})
    if(EXCALI_OPENMP)
        target_link_libraries(${lib} PRIVATE OpenMP::OpenMP_Fortran)
    endif()
endforeach()

if(EXCALI_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
    add_executable(excali_example examples/transfer.f90)
    target_link_libraries(excali_example PRIVATE excali)
endif()
if(EXCALI_BUILD_PREVIOUS)
    add_subdirectory(previous_versions)
endif()
