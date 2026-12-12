cmake_minimum_required(VERSION 3.26)
project(LMCAS LANGUAGES C CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
option(BUILD_TESTING "Build SDK tests" OFF)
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

set(_kernel_sources src/context.cpp src/number.cpp src/expression.cpp src/parse.cpp src/codec.cpp
    src/binary64.cpp src/nary_arithmetic.cpp
    src/functions.cpp src/functions_circular.cpp src/functions_special.cpp src/functions_numeric.cpp
    src/rounding.cpp src/semantics.cpp src/rules.cpp src/integral.cpp src/integral_transform.cpp
    src/calculus_differentials.cpp src/calculus_inverse.cpp src/limit.cpp src/limit_finite.cpp src/limit_escape.cpp
    src/calculus_continuity.cpp src/calculus_asymptotes.cpp src/calculus_antiderivative.cpp src/calculus_evaluate.cpp
    src/summation.cpp
    src/series_arithmetic.cpp src/series_convergence.cpp src/series_sequence_limits.cpp
    src/series_laurent.cpp src/series_asymptotic.cpp src/series_fourier.cpp
    src/transform_support.cpp src/transform_laplace.cpp src/transform_inverse_laplace.cpp
    src/transform_fourier.cpp src/transform_convolution.cpp src/transform_z.cpp
    src/complex_analysis.cpp src/complex_forms.cpp
    src/geometry_affine.cpp src/differential_geometry.cpp
    src/geometry_surface.cpp
    src/integral_domain.cpp
    src/geometric_calculus.cpp src/vector_integrals.cpp
    src/polynomial_resultant.cpp
    src/algebraic_arithmetic.cpp
    src/polynomial_system.cpp src/extrema.cpp
    src/ode_linear.cpp src/ode_reduction.cpp src/ode_system.cpp src/number_ode.cpp
    src/number_calculus.cpp src/numeric_roots.cpp src/numeric_root_search.cpp
    src/numeric_fft.cpp src/numeric_interpolation.cpp
    src/number_optimization.cpp
    src/number_statistics.cpp src/statistics_exact.cpp src/random.cpp
    src/numeric_linear_algebra.cpp src/tensor.cpp
    src/sparse.cpp src/sparse_arithmetic.cpp src/sparse_solve.cpp src/sparse_numeric.cpp
    src/ode_first_order.cpp src/ode_integrating_factor.cpp src/ode_classification.cpp src/real_primitive.cpp
    src/real_primitive_elementary.cpp src/real_primitive_rational.cpp
    src/numbers.cpp src/remainder.cpp src/scalar_tasks.cpp src/expand.cpp src/differentiation.cpp
    src/modular.cpp src/linear_algebra.cpp
    src/algebra_tasks.cpp src/equivalence_profiles.cpp
    src/parametric_system.cpp src/parametric_roots.cpp
    src/semantic_properties.cpp src/semantic_assumptions.cpp
    src/semantic_periodicity.cpp src/assumption_scopes.cpp src/assumption_codec.cpp
    src/rational.cpp src/polynomial.cpp src/factorization.cpp src/ideals.cpp src/multivariate.cpp
    src/multivariate_gcd.cpp src/algebraization.cpp src/factor_polynomial.cpp
    src/algebraic.cpp src/algebraic_reduce.cpp src/root_real.cpp src/root_complex.cpp
    src/solve_polynomial.cpp src/multivariate_factor.cpp src/collections.cpp src/expression_order.cpp
    src/transcendental_factor.cpp src/solve_transcendental.cpp
    src/sets.cpp src/real_order.cpp src/inequalities.cpp src/number_domains.cpp src/parametric_inequalities.cpp
    src/relations.cpp src/units.cpp src/quantity.cpp src/geometry_vectors.cpp src/aggregate.cpp src/piecewise.cpp)
if(LMCAS_KERNEL_BUILD_SHARED)
    add_library(lmcas_kernel SHARED ${_kernel_sources})
else()
    add_library(lmcas_kernel STATIC ${_kernel_sources})
    target_compile_definitions(lmcas_kernel PUBLIC LMCAS_KERNEL_STATIC_DEFINE)
endif()
add_library(LMCASKernel::kernel ALIAS lmcas_kernel)
set_target_properties(lmcas_kernel PROPERTIES
    EXPORT_NAME kernel CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO
    CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN YES POSITION_INDEPENDENT_CODE ON)
target_compile_definitions(lmcas_kernel PRIVATE LMCAS_KERNEL_BUILD)
if(LMCAS_KERNEL_PROFILE)
    target_sources(lmcas_kernel PRIVATE src/profile.cpp)
    target_compile_definitions(lmcas_kernel PRIVATE LMCAS_KERNEL_PROFILE)
endif()
target_include_directories(lmcas_kernel
    PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
           $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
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

add_executable(lmcas_cli tools/cli.cpp tools/cli_ode.cpp tools/cli_analysis.cpp tools/cli_geometry.cpp tools/cli_calculus.cpp tools/cli_numeric.cpp tools/cli_solve.cpp tools/cli_sampling.cpp tools/cli_optimization.cpp tools/cli_statistics.cpp tools/cli_random.cpp tools/cli_decomposition.cpp tools/cli_matrix_operations.cpp tools/cli_tensor.cpp tools/cli_sparse.cpp)
target_link_libraries(lmcas_cli PRIVATE LMCASKernel::kernel)
target_compile_features(lmcas_cli PRIVATE cxx_std_17)
add_executable(lmcas_migrate tools/migrate.cpp tools/offline_migration.cpp)
target_link_libraries(lmcas_migrate PRIVATE LMCASKernel::kernel)
target_compile_features(lmcas_migrate PRIVATE cxx_std_17)
if(APPLE)
    set_target_properties(lmcas_cli lmcas_migrate PROPERTIES INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}")
elseif(UNIX)
    set_target_properties(lmcas_cli lmcas_migrate PROPERTIES INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
endif()

install(TARGETS lmcas_kernel EXPORT LMCASKernelTargets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(TARGETS lmcas_cli lmcas_migrate RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES include/lmcas/export.hpp include/lmcas/outcome.hpp include/lmcas/context.hpp
    include/lmcas/expression.hpp include/lmcas/text.hpp include/lmcas/functions.hpp include/lmcas/semantics.hpp
    include/lmcas/rules.hpp include/lmcas/calculus.hpp include/lmcas/numbers.hpp include/lmcas/algebra.hpp
    include/lmcas/scalar_tasks.hpp include/lmcas/equivalence.hpp include/lmcas/parametric_system.hpp
    include/lmcas/modular.hpp include/lmcas/linear_algebra.hpp include/lmcas/rational.hpp include/lmcas/polynomial.hpp
    include/lmcas/factorization.hpp include/lmcas/ideals.hpp include/lmcas/multivariate.hpp
    include/lmcas/algebraization.hpp include/lmcas/algebraic.hpp
    include/lmcas/solve.hpp include/lmcas/multivariate_factor.hpp include/lmcas/collections.hpp
    include/lmcas/transcendental_factor.hpp include/lmcas/transcendental.hpp
    include/lmcas/sets.hpp include/lmcas/inequalities.hpp include/lmcas/relations.hpp include/lmcas/units.hpp
    include/lmcas/quantity.hpp include/lmcas/geometry.hpp include/lmcas/piecewise.hpp include/lmcas/ode.hpp
    include/lmcas/numeric_ode.hpp include/lmcas/ode_first_order.hpp include/lmcas/ode_classification.hpp
    include/lmcas/ode_system.hpp include/lmcas/ode_reduction.hpp
    include/lmcas/numeric_function.hpp include/lmcas/numeric_quadrature.hpp include/lmcas/numeric_root.hpp
    include/lmcas/fft.hpp include/lmcas/interpolation.hpp
    include/lmcas/numeric_optimization.hpp
    include/lmcas/statistics.hpp include/lmcas/random.hpp
    include/lmcas/numeric_linear_algebra.hpp include/lmcas/tensor.hpp
    include/lmcas/sparse.hpp include/lmcas/sparse_iterative.hpp
    include/lmcas/summation.hpp
    include/lmcas/series.hpp include/lmcas/transforms.hpp
    include/lmcas/expansions.hpp
    include/lmcas/affine_geometry.hpp include/lmcas/differential_geometry.hpp include/lmcas/complex_analysis.hpp
    include/lmcas/surface_geometry.hpp
    include/lmcas/geometric_calculus.hpp include/lmcas/vector_integrals.hpp
    include/lmcas/polynomial_system.hpp include/lmcas/extrema.hpp
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/lmcas)
install(EXPORT LMCASKernelTargets NAMESPACE LMCASKernel::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/LMCASKernel)
configure_package_config_file(cmake/LMCASKernelConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/LMCASKernelConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/LMCASKernel)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/LMCASKernelConfig.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/LMCASKernel)

if(BUILD_TESTING)
    enable_testing()
    get_filename_component(_kernel_compiler_directory "${CMAKE_CXX_COMPILER}" DIRECTORY)
    foreach(_name context number expression text semantics complex functions elementary_functions special_functions special_function_semantics special_function_calculus function_algorithm_consumers rounding symbolic rules infinity integral summation series_arithmetic series_convergence series_sequence_limits series_laurent series_asymptotic series_fourier transforms complex_analysis complex_forms geometry_affine differential_geometry geometry_surface geometric_calculus vector_integrals integers expand differentiation elementary_calculus calculus_differentials calculus_inverse calculus_fields calculus_continuity limit_finite limit_tail limit_graph ode_linear ode_reduction_linear numeric_ode numeric_calculus ode_first_order ode_integrating_factor ode_classification modular linear_algebra rational polynomial factorization ideals matrix_decomposition multivariate multivariate_gcd matrix_spectral matrix_eigensystems matrix_condition algebraization factor_polynomial algebraic_real algebraic_complex algebraic_boundary polynomial_solutions polynomial_system extrema multivariate_factor collections sets real_endpoints inequalities number_domains parametric_inequalities relations units quantity geometry_vectors piecewise
                  primitive_graph primitive_elementary primitive_rational primitive_partial
                  transcendental_factor transcendental numeric_root_search fft interpolation numeric_optimization statistics random
                  matrix_operations numeric_linear_algebra tensor sparse sparse_iterative
                  binary64 nary_arithmetic binding_graph assumption_properties offline_migration)
        add_executable(test_kernel_${_name} tests/test_${_name}.cpp)
        target_compile_features(test_kernel_${_name} PRIVATE cxx_std_17)
        target_include_directories(test_kernel_${_name} PRIVATE src include)
        if(_name STREQUAL "context")
            # Private owner tests compile their implementation instead of exporting internals.
            target_sources(test_kernel_${_name} PRIVATE src/context.cpp)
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
            ENVIRONMENT_MODIFICATION
                "PATH=path_list_prepend:$<TARGET_FILE_DIR:lmcas_kernel>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_numeric>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_decimal>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmp>;PATH=path_list_prepend:${_kernel_compiler_directory}")
    endforeach()
    target_link_libraries(test_kernel_binary64 PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_algebraic_boundary PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_numeric_calculus PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_numeric_ode PRIVATE LMMCDecimal::decimal)
    target_link_libraries(test_kernel_numeric_optimization PRIVATE LMMCDecimal::decimal)
    find_package(Threads REQUIRED)
    target_link_libraries(test_kernel_sparse PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_geometry_affine PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_differential_geometry PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_geometry_surface PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_geometric_calculus PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_vector_integrals PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_polynomial_system PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_extrema PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_polynomial_solutions PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_transcendental PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_transcendental_factor PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_real_endpoints PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_inequalities PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_number_domains PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_parametric_inequalities PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_calculus_differentials PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_matrix_eigensystems PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_calculus_inverse PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_rounding PRIVATE Threads::Threads LMMCDecimal::decimal)
    target_link_libraries(test_kernel_limit_finite PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_elementary_calculus PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_ode_linear PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_calculus_fields PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_calculus_continuity PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_relations PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_units PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_quantity PRIVATE Threads::Threads)
    target_link_libraries(test_kernel_geometry_vectors PRIVATE Threads::Threads)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    add_test(NAME test_kernel_cli COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli.py" "$<TARGET_FILE:lmcas_cli>")
    add_test(NAME test_kernel_migrate_command COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_migrate.py" "$<TARGET_FILE:lmcas_migrate>"
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/migration")
    set_tests_properties(test_kernel_cli test_kernel_migrate_command PROPERTIES TIMEOUT 0
        ENVIRONMENT_MODIFICATION
            "PATH=path_list_prepend:$<TARGET_FILE_DIR:lmcas_kernel>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_numeric>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmc_decimal>;PATH=path_list_prepend:$<TARGET_FILE_DIR:lmmp>;PATH=path_list_prepend:${_kernel_compiler_directory}")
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
    if(BUILD_TESTING)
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
