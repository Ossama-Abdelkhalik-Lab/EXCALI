add_executable(test_excali test_excali_standalone.f90)
target_link_libraries(test_excali PRIVATE excali)
target_compile_options(test_excali PRIVATE ${EXCALI_BASE_FLAGS})
add_test(NAME excali_truth COMMAND test_excali)

# excali_batch on several threads against one thread: bit-identical.
add_executable(test_excali_threads test_excali_threads.f90)
target_link_libraries(test_excali_threads PRIVATE excali)
if(EXCALI_OPENMP)
    target_link_libraries(test_excali_threads PRIVATE OpenMP::OpenMP_Fortran)
endif()
add_test(NAME excali_threads COMMAND test_excali_threads)

add_executable(test_excali_jacobian test_excali_jacobian.f90)
target_link_libraries(test_excali_jacobian PRIVATE excali)
target_compile_options(test_excali_jacobian PRIVATE ${EXCALI_BASE_FLAGS})
add_test(NAME excali_jacobian COMMAND test_excali_jacobian "${CMAKE_CURRENT_SOURCE_DIR}/data/jacobian_reference.txt")

# The C entry points against direct Fortran calls (excali_c_ref.f90).
enable_language(C)
add_executable(test_excali_c test_excali_c.c excali_c_ref.f90)
target_link_libraries(test_excali_c PRIVATE excali_c m)
set_target_properties(test_excali_c PROPERTIES LINKER_LANGUAGE Fortran)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
    target_link_options(test_excali_c PRIVATE -nofor-main)      # the main program is in C
endif()
add_test(NAME excali_c_api COMMAND test_excali_c)

# The tables against their generator; skipped without Python, numpy or mpmath.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME excali_tables COMMAND Python3::Interpreter "${PROJECT_SOURCE_DIR}/tools/gen_starters.py" --check)
    set_tests_properties(excali_tables PROPERTIES SKIP_RETURN_CODE 77)
endif()
