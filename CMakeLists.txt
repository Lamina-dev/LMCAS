cmake_minimum_required(VERSION 3.26)
project(LMCAS LANGUAGES C CXX)

include(GNUInstallDirs)
option(BUILD_TESTING "Build tests" OFF)
option(LMCAS_BUILD_TESTS "Build kernel tests" ${PROJECT_IS_TOP_LEVEL})
option(LMCAS_BUILD_CLI "Build the kernel command line tool" ${PROJECT_IS_TOP_LEVEL})
option(LMCAS_BUILD_MIGRATION_TOOLS "Build the offline migration tool" ${PROJECT_IS_TOP_LEVEL})
include(CTest)
configure_file(Doxyfile.in Doxyfile @ONLY)
option(LMCAS_KERNEL_BUILD_SHARED "Build the shared CAS kernel" ON)
option(LMCAS_KERNEL_WARNINGS_AS_ERRORS "Treat kernel warnings as errors" OFF)
option(LMCAS_KERNEL_PROFILE "Enable per-thread development performance counters" OFF)
option(LMCAS_KERNEL_BUILD_BENCHMARKS "Build development profiling tools" OFF)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib")
add_subdirectory(LMMC)

set(_kernel_sources
    src/core/aggregate.cpp src/core/collections.cpp src/core/context.cpp src/core/expression.cpp
    src/core/expression_order.cpp src/core/functions.cpp src/core/nary_arithmetic.cpp src/core/number.cpp
    src/core/numbers.cpp src/core/remainder.cpp src/core/scalar_tasks.cpp
    src/parsing/codec.cpp src/parsing/parse.cpp
    src/numeric/binary64.cpp src/numeric/fft.cpp src/numeric/functions_circular.cpp
    src/numeric/functions_numeric.cpp src/numeric/functions_special.cpp src/numeric/interpolation.cpp
    src/numeric/optimization.cpp src/numeric/root_search.cpp src/numeric/roots.cpp src/numeric/rounding.cpp
    src/semantics/api.cpp src/semantics/assumption_codec.cpp src/semantics/assumption_scopes.cpp
    src/semantics/assumptions.cpp src/semantics/bindings.cpp src/semantics/calls.cpp
    src/semantics/domain.cpp src/semantics/equivalence.cpp src/semantics/equivalence_profiles.cpp
    src/semantics/facts.cpp src/semantics/inference.cpp src/semantics/logarithms.cpp
    src/semantics/normalization.cpp src/semantics/number_domains.cpp src/semantics/periodicity.cpp
    src/semantics/piecewise.cpp src/semantics/properties.cpp src/semantics/radicals.cpp
    src/semantics/real_order.cpp src/semantics/reasoning.cpp src/semantics/relations.cpp
    src/semantics/rewrite.cpp src/semantics/rules.cpp src/semantics/sets.cpp src/semantics/trigonometry.cpp
    src/calculus/integration/algebraic.cpp src/calculus/integration/antiderivative.cpp
    src/calculus/integration/differential.cpp src/calculus/integration/elementary.cpp
    src/calculus/integration/exponential.cpp src/calculus/integration/hermite.cpp
    src/calculus/integration/integral.cpp src/calculus/integration/integral_domain.cpp
    src/calculus/integration/integral_interval.cpp src/calculus/integration/primitive.cpp
    src/calculus/integration/rational.cpp
    src/transforms/convolution.cpp src/transforms/fourier.cpp
    src/transforms/inverse_laplace.cpp src/transforms/laplace.cpp src/transforms/support.cpp
    src/transforms/z.cpp
    src/calculus/asymptotes.cpp src/calculus/complex_analysis.cpp src/calculus/continuity.cpp
    src/calculus/differentials.cpp src/calculus/differentiation.cpp src/calculus/evaluate.cpp
    src/calculus/extrema.cpp src/calculus/inverse.cpp src/calculus/numeric.cpp src/calculus/summation.cpp
    src/calculus/gosper.cpp src/calculus/zeilberger.cpp
    src/calculus/limits/finite.cpp src/calculus/limits/infinity.cpp src/calculus/limits/limit.cpp
    src/calculus/series/arithmetic.cpp src/calculus/series/asymptotic.cpp
    src/calculus/series/convergence.cpp src/calculus/series/fourier.cpp src/calculus/series/laurent.cpp
    src/calculus/series/puiseux.cpp src/calculus/series/sequence_limits.cpp
    src/algebra/algebraic.cpp src/algebra/algebraic_arithmetic.cpp src/algebra/algebraic_reduce.cpp
    src/algebra/algebraization.cpp src/algebra/complex_forms.cpp src/algebra/expand.cpp
    src/algebra/factor_polynomial.cpp src/algebra/factorization.cpp src/algebra/ideal_f4.cpp
    src/algebra/ideal_f5.cpp src/algebra/ideal_modular.cpp src/algebra/ideals.cpp src/algebra/modular.cpp
    src/algebra/multivariate.cpp src/algebra/multivariate_factor.cpp src/algebra/multivariate_gcd.cpp
    src/algebra/polynomial.cpp src/algebra/polynomial_resultant.cpp src/algebra/rational.cpp
    src/algebra/root_complex.cpp src/algebra/root_real.cpp src/algebra/rur.cpp src/algebra/tasks.cpp
    src/algebra/transcendental_factor.cpp
    src/geometry/affine.cpp src/geometry/calculus.cpp src/geometry/differential.cpp
    src/geometry/surface.cpp src/geometry/vector_integrals.cpp src/geometry/vectors.cpp
    src/equations/equation.cpp src/equations/inequalities.cpp src/equations/parametric_inequalities.cpp
    src/equations/parametric_roots.cpp src/equations/parametric_system.cpp src/equations/polynomial.cpp
    src/equations/polynomial_system.cpp src/equations/solution_region.cpp src/equations/solution_set.cpp
    src/equations/transcendental.cpp
    src/ode/classification.cpp src/ode/first_order.cpp src/ode/integrating_factor.cpp
    src/ode/kovacic.cpp src/ode/linear.cpp
    src/ode/numeric.cpp src/ode/reduction.cpp src/ode/solution.cpp src/ode/system.cpp
    src/statistics/exact.cpp src/statistics/numeric.cpp src/statistics/random.cpp
    src/linear_algebra/exact.cpp src/linear_algebra/numeric.cpp src/linear_algebra/sparse.cpp
    src/linear_algebra/sparse_arithmetic.cpp src/linear_algebra/sparse_numeric.cpp
    src/linear_algebra/sparse_eigen.cpp
    src/linear_algebra/sparse_solve.cpp src/linear_algebra/sparse_svd.cpp src/linear_algebra/tensor.cpp
    src/units/quantity.cpp src/units/units.cpp)
if(LMCAS_KERNEL_BUILD_SHARED)
    add_library(lmcas_kernel SHARED ${_kernel_sources})
else()
    add_library(lmcas_kernel STATIC ${_kernel_sources})
    target_compile_definitions(lmcas_kernel PUBLIC LMCAS_KERNEL_STATIC_DEFINE)
endif()
add_library(LMCASKernel::kernel ALIAS lmcas_kernel)
set_target_properties(lmcas_kernel PROPERTIES
    CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO
    CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN YES POSITION_INDEPENDENT_CODE ON)
target_compile_definitions(lmcas_kernel PRIVATE LMCAS_KERNEL_BUILD)
if(LMCAS_KERNEL_PROFILE)
    target_sources(lmcas_kernel PRIVATE src/core/profile.cpp)
    target_compile_definitions(lmcas_kernel PRIVATE LMCAS_KERNEL_PROFILE)
endif()
target_include_directories(lmcas_kernel
    PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include"
    PRIVATE src)
target_link_libraries(lmcas_kernel PRIVATE LMMCDecimal::decimal LMMCNumeric::numeric)
target_compile_options(lmcas_kernel PRIVATE -Wall -Wextra -Wpedantic)
if(LMCAS_KERNEL_WARNINGS_AS_ERRORS)
    target_compile_options(lmcas_kernel PRIVATE -Werror)
endif()
if(APPLE)
    set_target_properties(lmcas_kernel PROPERTIES
        MACOSX_RPATH ON INSTALL_NAME_DIR "@rpath" INSTALL_RPATH "@loader_path")
elseif(UNIX)
    set_target_properties(lmcas_kernel PROPERTIES INSTALL_RPATH "$ORIGIN")
endif()

if(LMCAS_KERNEL_BUILD_SHARED AND CMAKE_EXECUTABLE_FORMAT STREQUAL "ELF")
    set(_exports "${CMAKE_CURRENT_BINARY_DIR}/kernel.map")
    # The linker confines libstdc++'s explicitly visible instantiations to this library.
    file(WRITE "${_exports}" "{\n  global:\n    extern \"C++\" { lmcas::*; };\n    _ZTIN5lmcas7FailureE;\n    _ZTSN5lmcas7FailureE;\n  local: *;\n};\n")
    target_link_options(lmcas_kernel PRIVATE "LINKER:--version-script,${_exports}")
    set_property(TARGET lmcas_kernel APPEND PROPERTY LINK_DEPENDS "${_exports}")
elseif(LMCAS_KERNEL_BUILD_SHARED AND APPLE)
    set(_exports "${CMAKE_CURRENT_BINARY_DIR}/kernel.unexports")
    # Confine libc++ RTTI while preserving platform-specific Failure visibility.
    file(WRITE "${_exports}" "__ZT[IS]NSt*\n")
    target_link_options(lmcas_kernel PRIVATE "LINKER:-unexported_symbols_list,${_exports}")
    set_property(TARGET lmcas_kernel APPEND PROPERTY LINK_DEPENDS "${_exports}")
endif()

set(_kernel_tools)
if(LMCAS_BUILD_CLI)
    add_executable(lmcas_cli tools/cli.cpp tools/cli_help.cpp tools/cli_ode.cpp tools/cli_analysis.cpp
        tools/cli_geometry.cpp tools/cli_calculus.cpp tools/cli_numeric.cpp tools/cli_solve.cpp
        tools/cli_sampling.cpp tools/cli_optimization.cpp tools/cli_statistics.cpp tools/cli_random.cpp
        tools/cli_decomposition.cpp tools/cli_matrix_operations.cpp tools/cli_tensor.cpp tools/cli_sparse.cpp)
    list(APPEND _kernel_tools lmcas_cli)
endif()
if(LMCAS_BUILD_MIGRATION_TOOLS)
    add_executable(lmcas_migrate tools/migrate.cpp tools/offline_migration.cpp)
    list(APPEND _kernel_tools lmcas_migrate)
endif()
if(WIN32 AND _kernel_tools)
    set(_tool_dlls)
    foreach(_library IN ITEMS lmmc_numeric lmmc_decimal liblmmp)
        get_target_property(_type ${_library} TYPE)
        if(_type STREQUAL "SHARED_LIBRARY")
            list(APPEND _tool_dlls $<TARGET_FILE:${_library}>)
        endif()
    endforeach()
    if(_tool_dlls)
        list(GET _kernel_tools 0 _first_tool)
        add_custom_target(lmcas_tool_dlls
            COMMAND ${CMAKE_COMMAND} -E copy_if_different ${_tool_dlls} $<TARGET_FILE_DIR:${_first_tool}>
            VERBATIM)
    endif()
endif()
foreach(_tool IN LISTS _kernel_tools)
    target_link_libraries(${_tool} PRIVATE LMCASKernel::kernel)
    target_compile_features(${_tool} PRIVATE cxx_std_17)
    if(TARGET lmcas_tool_dlls)
        add_dependencies(${_tool} lmcas_tool_dlls)
    endif()
    if(APPLE)
        set_target_properties(${_tool} PROPERTIES INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}")
    elseif(UNIX)
        set_target_properties(${_tool} PROPERTIES INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
    endif()
endforeach()

if(BUILD_TESTING AND LMCAS_BUILD_TESTS)
    get_filename_component(_kernel_compiler_directory "${CMAKE_CXX_COMPILER}" DIRECTORY)
    set(_kernel_test_environment
        "PATH=path_list_prepend:$<TARGET_FILE_DIR:lmcas_kernel>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_numeric>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_decimal>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmp>;PATH=path_list_prepend:${_kernel_compiler_directory}")
    add_subdirectory(tests)
    foreach(_name context semantics calculus_inverse limit_graph binary64 rounding algebraic_boundary
                  numeric_ode numeric_calculus numeric_optimization numeric_root_search
                  primitive_elementary primitive_rational primitive_partial offline_migration)
        add_executable(test_kernel_${_name} tests/test_${_name}.cpp)
        target_compile_features(test_kernel_${_name} PRIVATE cxx_std_17)
        target_include_directories(test_kernel_${_name} PRIVATE src include)
        if(_name STREQUAL "context")
            # Private owner tests compile their implementation instead of exporting internals.
            target_sources(test_kernel_${_name} PRIVATE src/core/context.cpp)
            target_compile_definitions(test_kernel_${_name} PRIVATE LMCAS_KERNEL_STATIC_DEFINE)
            target_link_libraries(test_kernel_${_name} PRIVATE LMMCDecimal::decimal)
        else()
            target_link_libraries(test_kernel_${_name} PRIVATE LMCASKernel::kernel)
        endif()
        target_compile_options(test_kernel_${_name} PRIVATE -Wall -Wextra -Wpedantic)
        if(LMCAS_KERNEL_WARNINGS_AS_ERRORS)
            target_compile_options(test_kernel_${_name} PRIVATE -Werror)
        endif()
        if(_name STREQUAL "offline_migration")
            target_sources(test_kernel_${_name} PRIVATE tools/offline_migration.cpp)
            add_test(NAME test_kernel_${_name} COMMAND test_kernel_${_name}
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/migration")
        else()
            add_test(NAME test_kernel_${_name} COMMAND test_kernel_${_name})
        endif()
        set_tests_properties(test_kernel_${_name} PROPERTIES TIMEOUT 0
            ENVIRONMENT_MODIFICATION "${_kernel_test_environment}")
    endforeach()
    if(NOT LMCAS_KERNEL_BUILD_SHARED)
        target_link_libraries(test_kernel_semantics PRIVATE LMMCDecimal::decimal)
    endif()
    target_link_libraries(test_kernel_binary64 PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_algebraic_boundary PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_numeric_calculus PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_numeric_ode PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_numeric_optimization PRIVATE LMMCDecimal::decimal)
    find_package(Threads REQUIRED)
    target_link_libraries(test_kernel_calculus_inverse PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_rounding PRIVATE Threads::Threads LMMCDecimal::decimal)
    set_tests_properties(test_kernel_numeric_calculus PROPERTIES LABELS math-quick)
    set(_command_tests)
    if(_kernel_tools)
        find_package(Python3 COMPONENTS Interpreter REQUIRED)
    endif()
    if(LMCAS_BUILD_CLI)
        add_executable(test_kernel_requests tests/corpus/requests.cpp)
        target_compile_features(test_kernel_requests PRIVATE cxx_std_17)
        target_link_libraries(test_kernel_requests PRIVATE LMCASKernel::kernel)
        add_test(NAME test_kernel_corpus COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/corpus/replay.py"
            --api "$<TARGET_FILE:test_kernel_requests>" --cli "$<TARGET_FILE:lmcas_cli>")
        set_tests_properties(test_kernel_corpus PROPERTIES LABELS corpus)
        add_test(NAME test_kernel_cli COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli.py" "$<TARGET_FILE:lmcas_cli>")
        list(APPEND _command_tests test_kernel_cli test_kernel_corpus)
    endif()
    if(LMCAS_BUILD_MIGRATION_TOOLS)
        add_test(NAME test_kernel_migrate_command COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_migrate.py" "$<TARGET_FILE:lmcas_migrate>"
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/migration")
        list(APPEND _command_tests test_kernel_migrate_command)
    endif()
    if(_command_tests)
        set_tests_properties(${_command_tests} PROPERTIES TIMEOUT 0
            ENVIRONMENT_MODIFICATION "${_kernel_test_environment}")
    endif()
endif()

if(LMCAS_KERNEL_BUILD_BENCHMARKS)
    add_executable(lmcas_benchmark tools/profiling/benchmark.cpp)
    target_include_directories(lmcas_benchmark PRIVATE src)
    target_link_libraries(lmcas_benchmark PRIVATE LMCASKernel::kernel)
    target_compile_features(lmcas_benchmark PRIVATE cxx_std_17)
    target_compile_options(lmcas_benchmark PRIVATE -Wall -Wextra -Wpedantic)
    if(LMCAS_KERNEL_WARNINGS_AS_ERRORS)
        target_compile_options(lmcas_benchmark PRIVATE -Werror)
    endif()
    if(LMCAS_KERNEL_PROFILE)
        target_compile_definitions(lmcas_benchmark PRIVATE LMCAS_KERNEL_PROFILE)
    endif()
    if(BUILD_TESTING AND LMCAS_BUILD_TESTS)
        find_package(Python3 COMPONENTS Interpreter REQUIRED)
        find_package(Threads REQUIRED)
        add_executable(test_kernel_profile tools/profiling/test_profile.cpp)
        target_include_directories(test_kernel_profile PRIVATE src)
        target_link_libraries(test_kernel_profile PRIVATE LMCASKernel::kernel Threads::Threads)
        target_compile_features(test_kernel_profile PRIVATE cxx_std_17)
        if(LMCAS_KERNEL_PROFILE)
            target_compile_definitions(test_kernel_profile PRIVATE LMCAS_KERNEL_PROFILE)
        endif()
        add_test(NAME test_kernel_profile COMMAND test_kernel_profile)
        add_test(NAME test_kernel_profile_tools COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/tools/profiling/test_tools.py")
        set_tests_properties(test_kernel_profile test_kernel_profile_tools PROPERTIES LABELS performance TIMEOUT 30
            ENVIRONMENT_MODIFICATION
                "PATH=path_list_prepend:$<TARGET_FILE_DIR:lmcas_kernel>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_numeric>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_decimal>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmp>;PATH=path_list_prepend:${_kernel_compiler_directory}")
        find_program(LMCAS_GDB_EXECUTABLE gdb)
        if(LMCAS_GDB_EXECUTABLE)
            add_executable(lmcas_gdb_probe tools/profiling/gdb_probe.cpp)
            target_include_directories(lmcas_gdb_probe PRIVATE src)
            target_link_libraries(lmcas_gdb_probe PRIVATE LMCASKernel::kernel LMMCDecimal::decimal LMMCNumeric::numeric)
            target_compile_features(lmcas_gdb_probe PRIVATE cxx_std_17)
            target_compile_options(lmcas_gdb_probe PRIVATE -O0 -g)
            add_test(NAME test_kernel_profile_gdb COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/tools/profiling/test_gdb.py"
                "${LMCAS_GDB_EXECUTABLE}" "$<TARGET_FILE:lmcas_gdb_probe>")
            set_tests_properties(test_kernel_profile_gdb PROPERTIES LABELS performance TIMEOUT 30
                ENVIRONMENT_MODIFICATION
                    "PATH=path_list_prepend:$<TARGET_FILE_DIR:lmcas_kernel>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_numeric>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_decimal>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmp>;PATH=path_list_prepend:${_kernel_compiler_directory}")
        endif()
    endif()
endif()
