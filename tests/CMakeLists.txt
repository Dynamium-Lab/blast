include(FetchContent)
FetchContent_Declare(
        catch
        GIT_REPOSITORY https://github.com/catchorg/Catch2.git
        GIT_TAG v2.13.10
)
FetchContent_MakeAvailable(catch)

# nanobench powers the (optional) benchmarks; only fetched when building them.
if (BLAST_BUILD_BENCHMARKS)
    FetchContent_Declare(
            nanobench
            GIT_REPOSITORY https://github.com/martinus/nanobench.git
            GIT_TAG v4.3.11
    )
    FetchContent_MakeAvailable(nanobench)
endif ()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/tests/CMake/Modules/")
include(ParseAndAddCatchTests)

# Usage: add_blast_target(target_name source_file [TEST | BENCH])
function(add_blast_target target_name source_file type)
    add_executable(${target_name} ${source_file})
    target_compile_features(${target_name} PRIVATE cxx_std_17)

    # PRIVATE: machine-specific tuning for dev targets only, never leaks to
    # downstream consumers of the blast library.
    if (MSVC)
        target_compile_options(${target_name} PRIVATE /arch:AVX2)
    else ()
        target_compile_options(${target_name} PRIVATE -march=native)
    endif ()

    # tests/ is the include root for test_helper/, etc.
    target_include_directories(${target_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

    # Base dependencies. Tests use Catch2; benchmarks use nanobench.
    target_link_libraries(${target_name} PRIVATE blast)
    if ("${type}" STREQUAL "BENCH")
        target_link_libraries(${target_name} PRIVATE nanobench)
    else ()
        target_link_libraries(${target_name} PRIVATE Catch2::Catch2)
    endif ()

    # Conditional Tracy logic
    if (ENABLE_TRACY)
        target_link_libraries(${target_name} PRIVATE TracyClient)
        target_compile_definitions(${target_name} PRIVATE TRACY_ENABLE TRACY_NO_EXIT)
    endif ()

    # The external-NLopt backend builds nlopt as a shared library; copy it beside
    # the executable so it is found at runtime. No-op for the in-house SQP backend
    # (no nlopt target exists there).
    if (NOT BLAST_USE_NATIVE_SQP)
        add_custom_command(TARGET ${target_name} POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                $<TARGET_FILE:nlopt> $<TARGET_FILE_DIR:${target_name}>)
    endif ()

    # If marked as a TEST, register it with CTest
    if ("${type}" STREQUAL "TEST")
        add_test(NAME ${target_name}_test COMMAND ${target_name})
    endif ()
endfunction()

# note: Add new benchmark files as follows :
# NAME_OF_BENCHMARK BENCHMARK_TARGET_LOCATION
# List of benchmarks with their source files
set(BENCHMARKS
        bench_core benchmarks/bench_core.cpp
)

# note: Add new tests files as follows :
# NAME_OF_TEST TEST_TARGET_LOCATION
# List of tests with their source files
set(TESTS

        # Container
        test_objmatrix container/test_objmatrix.cpp

        # Manipulator
        test_generic_gen3 manipulators/test_generic_gen3.cpp
        test_generic_ur5e manipulators/test_generic_ur5e.cpp
        test_manipulator_constructor manipulators/test_manipulator_constructor.cpp

        # Optimization
        test_constraints optimization/test_constraints.cpp
        test_task optimization/test_task.cpp
        test_custom optimization/test_custom.cpp
        test_optimization_basic optimization/test_optimization_basic.cpp
        test_optimization_task_violation optimization/test_optimization_task_violation.cpp
        test_optimization_tolerance_no_penetration optimization/test_optimization_tolerance_no_penetration.cpp
        test_optimization_tightening_contract optimization/test_optimization_tightening_contract.cpp
        test_collision_gradient_capsule optimization/test_collision_gradient_capsule.cpp
        test_optimization_smoothness optimization/test_optimization_smoothness.cpp
        test_gradients_with_segments optimization/test_gradients_with_segments.cpp
        test_decision_bounds optimization/test_decision_bounds.cpp
        test_initial_guess_from_path optimization/test_initial_guess_from_path.cpp
        test_dense_validation optimization/test_dense_validation.cpp
        test_skip_dense_validation optimization/test_dense_validation.cpp # BLAST_SKIP_DENSE_VALIDATION=1, set below

        # Math
        test_math_matrix math/test_matrix.cpp
        test_math_mat3 math/test_mat3.cpp
        test_math_array math/test_array.cpp
        test_misc math/test_misc.cpp
        test_math_vec3 math/test_vec3.cpp

        # World
        test_primitives world/test_primitives.cpp
        test_broadphase world/test_broadphase.cpp
        test_dynamic_box world/test_dynamic_box.cpp
        # test_gjk_epa world/test_gjk_epa.cpp

        # Trajectory
        test_bspline trajectory/test_bsplines.cpp
        test_polynomial trajectory/test_polynomial.cpp
)

# Loop through and add benchmarks (opt-in via BLAST_BUILD_BENCHMARKS)
if (BLAST_BUILD_BENCHMARKS)
    while (BENCHMARKS)
        list(POP_FRONT BENCHMARKS target_name)
        list(POP_FRONT BENCHMARKS source_file)
        add_blast_target(${target_name} ${source_file} "BENCH")
    endwhile ()
endif ()

# Loop through and add tests
while (TESTS)
    list(POP_FRONT TESTS target_name)
    list(POP_FRONT TESTS source_file)
    add_blast_target(${target_name} ${source_file} "TEST")
endwhile ()

# Same source as test_dense_validation, built with the dense validation compiled out.
target_compile_definitions(test_skip_dense_validation PRIVATE BLAST_SKIP_DENSE_VALIDATION=1)
