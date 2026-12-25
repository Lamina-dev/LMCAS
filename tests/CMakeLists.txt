find_package(Threads REQUIRED)

function(add_kernel_tests domain)
    set(_target test_kernel_${domain}_tests)
    list(TRANSFORM ARGN APPEND ".cpp" OUTPUT_VARIABLE _sources)
    # Each source exports its path with / replaced by _, e.g. unit_test_number.
    create_test_sourcelist(_driver ${_target}.cpp ${_sources})
    add_executable(${_target} ${_driver})
    target_compile_features(${_target} PRIVATE cxx_std_17)
    target_include_directories(${_target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    target_link_libraries(${_target} PRIVATE LMCASKernel::kernel Threads::Threads)
    target_compile_options(${_target} PRIVATE -Wall -Wextra -Wpedantic)
    if(LMCAS_KERNEL_WARNINGS_AS_ERRORS)
        target_compile_options(${_target} PRIVATE -Werror)
    endif()

    foreach(_case IN LISTS ARGN)
        get_filename_component(_name "${_case}" NAME)
        string(REGEX REPLACE "^test_" "test_kernel_" _name "${_name}")
        add_test(NAME ${_name} COMMAND ${_target} "${_case}")
        set_tests_properties(${_name} PROPERTIES TIMEOUT 0
            ENVIRONMENT_MODIFICATION "${_kernel_test_environment}")
    endforeach()
endfunction()

add_kernel_tests(values
    unit/test_number
    unit/test_expression
    unit/test_text
    unit/test_complex
    robustness/test_infinity
    robustness/test_nary_arithmetic)
add_kernel_tests(symbolic
    unit/test_symbolic
    unit/test_rules
    unit/test_binding_graph
    properties/test_assumption_properties
    unit/test_piecewise)
add_kernel_tests(functions
    unit/test_functions
    unit/test_elementary_functions
    unit/test_special_functions
    unit/test_special_function_semantics
    unit/test_special_function_calculus
    regression/test_function_algorithm_consumers)
add_kernel_tests(arithmetic
    unit/test_integers
    unit/test_modular
    unit/test_rational)
add_kernel_tests(polynomials
    unit/test_polynomial
    properties/test_factorization
    properties/test_factor_polynomial
    unit/test_algebraization
    unit/test_multivariate
    unit/test_multivariate_gcd
    properties/test_multivariate_factor
    properties/test_ideals)
add_kernel_tests(solving
    unit/test_algebraic_real
    unit/test_algebraic_complex
    unit/test_polynomial_solutions
    regression/test_polynomial_system
    unit/test_extrema
    unit/test_transcendental_factor
    unit/test_transcendental)
add_kernel_tests(sets
    unit/test_collections
    unit/test_sets
    robustness/test_real_endpoints
    unit/test_inequalities
    unit/test_number_domains
    unit/test_parametric_inequalities
    unit/test_relations)
add_kernel_tests(calculus
    properties/test_expand
    properties/test_differentiation
    unit/test_elementary_calculus
    regression/test_calculus_differentials
    properties/test_calculus_fields
    unit/test_calculus_continuity
    unit/test_limit_finite
    unit/test_limit_tail
    unit/test_integral
    regression/test_primitive_graph)
add_kernel_tests(series
    unit/test_summation
    properties/test_series_arithmetic
    unit/test_series_convergence
    unit/test_series_sequence_limits
    unit/test_series_laurent
    unit/test_series_asymptotic
    unit/test_series_fourier
    properties/test_transforms)
add_kernel_tests(complex
    unit/test_complex_analysis
    unit/test_complex_forms)
add_kernel_tests(geometry
    unit/test_geometry_affine
    unit/test_differential_geometry
    unit/test_geometry_surface
    unit/test_geometric_calculus
    regression/test_vector_integrals
    unit/test_geometry_vectors
    unit/test_units
    unit/test_quantity)
add_kernel_tests(ode
    regression/test_ode_linear
    unit/test_ode_reduction_linear
    unit/test_ode_first_order
    properties/test_ode_integrating_factor
    unit/test_ode_classification)
add_kernel_tests(matrix
    properties/test_linear_algebra
    properties/test_matrix_decomposition
    unit/test_matrix_spectral
    unit/test_matrix_eigensystems
    robustness/test_matrix_condition
    unit/test_matrix_operations)
add_kernel_tests(arrays
    unit/test_numeric_linear_algebra
    unit/test_tensor
    unit/test_sparse
    unit/test_sparse_iterative)
add_kernel_tests(numeric
    unit/test_fft
    unit/test_interpolation
    unit/test_statistics
    unit/test_random)

set_tests_properties(test_kernel_polynomial_solutions PROPERTIES LABELS math-quick)
