#include <lmcas/text.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/multivariate_factor.hpp>
#include <lmcas/inequalities.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/units.hpp>
#include <lmcas/geometry.hpp>

#include "cli_common.hpp"
#include "cli_ode.hpp"
#include "cli_analysis.hpp"
#include "cli_geometry.hpp"
#include "cli_calculus.hpp"
#include "cli_numeric.hpp"
#include "cli_solve.hpp"
#include "cli_sampling.hpp"
#include "cli_optimization.hpp"
#include "cli_statistics.hpp"
#include "cli_random.hpp"
#include "cli_decomposition.hpp"
#include "cli_matrix_operations.hpp"
#include "cli_tensor.hpp"
#include "cli_sparse.hpp"

#include <charconv>
#include <cstdio>
#include <iostream>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {

const char *error_name(lmcas::ErrorCode code) noexcept {
    using lmcas::ErrorCode;
    switch (code) {
    case ErrorCode::InvalidArgument: return "InvalidArgument";
    case ErrorCode::Domain: return "Domain";
    case ErrorCode::ResourceLimit: return "ResourceLimit";
    case ErrorCode::AllocationFailure: return "AllocationFailure";
    case ErrorCode::Cancelled: return "Cancelled";
    case ErrorCode::WrongThread: return "WrongThread";
    case ErrorCode::UnknownName: return "UnknownName";
    case ErrorCode::CorruptEncoding: return "CorruptEncoding";
    case ErrorCode::NumericalRange: return "NumericalRange";
    case ErrorCode::Nonconvergence: return "Nonconvergence";
    case ErrorCode::ConflictingRules: return "ConflictingRules";
    case ErrorCode::InternalInvariant: return "InternalInvariant";
    case ErrorCode::InvalidPatternVariables: return "InvalidPatternVariables";
    }
    return "InternalInvariant";
}

int fail(const lmcas::Failure &failure) noexcept {
    std::fprintf(stderr, "%s at byte %zu: %s (status=0x%04x)\n",
                 error_name(failure.code), failure.offset, failure.message,
                 static_cast<unsigned>(failure.numeric_status));
    return 1;
}

int usage() noexcept {
    std::fputs("usage: lmcas_cli {eval|encode|decode|truth|unit_factor|dot|cross|project|scalar_project|mixed|integrate|differentiate|limit|continuity_at|asymptotes|implicit_differentiate|total_differential|jacobian|hessian|divergence|curl|laplacian|directional_derivative|preimages|inverse_derivative|expand|det|inv|rank|rref|nullspace|matmul|solve_left|solve_right|eigenvalues|roots|factor|inequality|parametric_inequality|set_normalize|set_union|set_intersection|set_difference|set_symmetric_difference|set_complement|set_contains|set_subset|set_empty|set_entire_line} TEXT [--right TEXT] [--third TEXT] [--variable NAME] [--parameter NAME] [--domain real|complex] [--relation gt|ge|lt|le] [--order COUNT] [--precision DIGITS] [--status]\n"
               "TEXT '-' reads standard input; binary matrix/set tasks, vector geometry and inverse calculus require --right. Mixed products also require --third. Roots and preimages require one --variable and --domain; inverse derivatives use one --variable and the unique real preimage. Continuity uses one --variable and --right point; asymptotes uses one --variable. Field derivatives use ordered --variable coordinates; directional derivatives require --right direction and accept positive --order (default 1). Inequalities require one --variable and --relation against zero. Implicit differentiation requires independent and dependent --variable in that order; total differentials and factor accept repeated --variable. Parametric inequalities accept repeated --parameter. --precision approximates value results and rounds final matrix/vector components; factor and proof queries retain exact contracts.\n",
               stderr);
    std::fputs("ODE commands (all accept --status and TEXT '-' on stdin):\n"
               "  symbolic ODE initial data: [--initial-time TEXT --initial-state VECTOR]\n"
               "  ode_constant_coefficients|ode_euler|ode_linear COEFFICIENT_VECTOR --right FORCING --variable X\n"
               "  ode_laplace COEFFICIENT_VECTOR --right FORCING --variable T --variable S --initial-time 0 --initial-state VECTOR\n"
               "  ode_system MATRIX --variable T\n"
               "  ode_reduce RHS --variable X --variable Y --variable VELOCITY\n"
               "  ode_curve M --right N --variable X --variable Y\n"
               "  ode_linear_first_order P --right Q --variable X\n"
               "  ode_variation Y1 --right Y2 --third FORCING --variable X\n"
               "  ode_separable|ode_homogeneous RHS --variable X --variable Y\n"
               "  ode_bernoulli P --right Q --variable X --variable Y --exponent INT64\n"
               "  ode_exact M --right N --variable X --variable Y\n"
               "  ode_integrating_factor M --right N --variable X --variable Y\n"
               "  ode_classify_first_order RHS --variable X --variable Y\n"
               "  ode_recognize_first_order RHS --strategy separable|linear|homogeneous|bernoulli --variable X --variable Y\n"
               "  ode_recognize_exact M --right N --variable X --variable Y\n"
               "    These first-order symbolic commands accept --domain real|complex (default real).\n"
               "  ode_classify_higher_order COEFFICIENT_VECTOR --variable X\n"
               "  ode_recognize_higher_order COEFFICIENT_VECTOR --strategy constant|euler --variable X\n"
               "  ode_ivp RHS_VECTOR --variable T --variable Y... --initial-time TEXT --initial-state VECTOR\n"
               "    --times VECTOR --method euler|rk4|cash_karp|implicit_euler|trapezoidal|sdirk4|grk4t\n"
               "    --precision POSITIVE --step TEXT --atol TEXT --rtol TEXT --max-steps UNSIGNED --max-newton UNSIGNED\n"
               "    [--min-step TEXT] [--max-step TEXT] [--safety TEXT]\n"
               "ODE coefficients descend by derivative order. Frobenius order may be zero; Bernoulli exponents 0 and 1 fail.\n"
               "IVP variables are distinct and ordered time then state; vectors use vector(...). Minimum step defaults to exact zero;\n"
               "absent maximum step is unbounded and absent safety uses the native default 0.9. Symbolic ODE tasks reject --precision.\n",
               stderr);
    std::fputs("Series and transform commands (all accept --status and TEXT '-' on stdin):\n"
               "  sum|product SCOPED_EXPRESSION\n"
               "  add_series COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR\n"
               "  multiply_series|compose_series COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR [--order POSITIVE]\n"
               "  Omit --order for prefixes with unknown tails.\n"
               "  convergence_radius TERM_OR_COMPLETE_COEFFICIENT_VECTOR --variable INDEX\n"
               "  convergence_test|lim_sup|lim_inf TERM --variable INDEX\n"
               "  laplace|inverse_laplace|fourier|inverse_fourier|z_transform TEXT --variable INPUT --variable OUTPUT\n"
               "  convolve TEXT --right TEXT --variable X\n"
               "  laurent_series TEXT --variable Z --right CENTER --negative-order N --order N\n"
               "  series|asymptotic_series TEXT --variable X --order N\n"
               "  series_coefficient TEXT --variable X --right INDEX\n"
               "  implicit_differentiate VECTOR --variable X --variable Y...\n"
               "  jordan MATRIX\n"
               "  fourier_series TEXT --variable X --right PERIOD --order HARMONICS\n"
               "Coefficient order is the positive count retained; expansion orders are nonnegative.\n"
               "These tasks reject --precision.\n",
               stderr);
    std::fputs("Complex commands: real_part, imag_part, conjugate, modulus, argument;\n"
               "  complex_add|complex_subtract|complex_multiply|complex_divide|polar_form TEXT --right TEXT\n"
               "  nth_roots TEXT --order N; quadratic_roots A --right B --third C\n"
               "  circle_locus|perpendicular_bisector_locus TEXT --right TEXT --variable Z\n"
               "  residue|cauchy_integral TEXT --right CENTER --variable Z [--order N for cauchy_integral]\n"
               "  is_analytic TEXT --variable Z\n"
               "Geometry commands:\n"
               "  line_from_points POINT --right POINT; plane_from_points POINT --right POINT --third POINT\n"
               "  line_plane_intersection LINE --right PLANE; point_plane_distance POINT --right PLANE\n"
               "  skew_lines_distance LINE --right LINE; dihedral_angle PLANE --right PLANE; angle VECTOR --right VECTOR\n"
               "  lie_derivative TEXT --right FIELD --variable X ... --order N\n"
               "  exterior_derivative COEFFICIENTS --variable X ... --order DEGREE\n"
               "  surface_normal|tangent_plane TEXT --right POINT --variable X --variable Y --variable Z\n"
               "LINE is matrix(2,3,point...,direction...); PLANE is vector(nx,ny,nz,constant).\n"
               "Numeric results accept --precision.\n", stderr);
    std::fputs("Geometric calculus and finite-system commands (all accept --status and TEXT '-' on stdin):\n"
               "  antiderivative|curvature|inflection_candidates|inflection_points TEXT --variable X\n"
               "  curvature_parametric X_OF_T --right Y_OF_T --variable T\n"
               "  arc_length|volume_of_revolution TEXT --integration-domain 'vector(X,LOWER,UPPER)'\n"
               "  surface_area_of_revolution TEXT --integration-domain 'vector(X,LOWER,UPPER)' --axis independent|dependent\n"
               "  integrate_multiple TEXT [--integration-domain 'vector(X,LOWER,UPPER)' ...]\n"
               "  curve_integral_scalar|curve_integral_vector FIELD --right PARAMETRIZATION --variable X --variable Y [--variable Z]\n"
               "    --integration-domain 'vector(T,LOWER,UPPER)'\n"
               "  surface_integral_scalar|surface_integral_vector|stokes_theorem FIELD --right PARAMETRIZATION\n"
               "    --variable X --variable Y --variable Z --integration-domain OUTER --integration-domain INNER\n"
               "  greens_theorem FIELD --variable X --variable Y --integration-domain OUTER --integration-domain INNER\n"
               "  greens_theorem_area PARAMETRIZATION --integration-domain 'vector(T,LOWER,UPPER)'\n"
               "  divergence_theorem FIELD --variable X --variable Y --variable Z\n"
               "    --integration-domain OUTERMOST --integration-domain MIDDLE --integration-domain INNERMOST\n"
               "  polynomial_system EQUATION_VECTOR --variable X ... --domain real|complex\n"
               "  find_extrema TEXT --variable X ...\n"
               "  lagrange_candidates OBJECTIVE --right CONSTRAINT_VECTOR --variable X ...\n"
               "Domains are vector(variable,lower,upper). integrate_multiple takes inner-first domains (possibly none);\n"
               "surface/theorem domains are outer-first. Divergence domains match the coordinate order.\n"
               "Parametrizations and vector fields use vector(...); system equations and constraints denote zero.\n"
               "inflection_points requires a concavity change; inflection_candidates lists regular zeros of f''.\n"
               "Extrema include coordinates, real family parameters and classification. Empty candidate sets are complete;\n"
               "unknown tasks remain unevaluated. Polynomial systems return finite_solutions(...) or no_solutions.\n"
               "Numeric scalar tasks accept final-rounding --precision; both inflection commands, polynomial_system,\n"
               "find_extrema and lagrange_candidates reject it. Theorem commands compute formulas, not topological hypotheses.\n",
               stderr);
    std::fputs("Decimal numerical commands require --variable X and --precision POSITIVE:\n"
               "  quadrature TEXT --method trapezoid|simpson|legendre|adaptive_simpson|romberg|tanh_sinh|hermite|laguerre\n"
               "    --max-evaluations COUNT [--lower TEXT --upper TEXT]\n"
               "    fixed: --panels COUNT; Gaussian: --order COUNT; adaptive: --atol TEXT --rtol TEXT\n"
               "    adaptive Simpson: --max-depth COUNT; Romberg/tanh-sinh: --max-levels COUNT\n"
               "  numeric_root TEXT --method bisection|newton|secant [--lower TEXT --upper TEXT]\n"
               "    [--initial TEXT] [--second-initial TEXT] [--derivative TEXT | --derivative-step TEXT]\n"
               "  numeric_roots TEXT [--initial TEXT] [--max-roots COUNT] [--derivative-step TEXT]\n"
               "    Both root commands require --ftol TEXT --step-atol TEXT --step-rtol TEXT\n"
               "    --min-derivative TEXT --max-iterations COUNT.\n"
               "Bounds are required except for weighted Gaussian rules. Numerical stops retain completed estimates;\n"
               "error estimates describe numerical estimators. numeric_roots distinguishes complete polynomial roots\n"
               "from a local Newton attempt. All three commands accept --status and TEXT '-' on stdin.\n", stderr);
    std::fputs("Bounded real root commands also require --variable X and --precision POSITIVE:\n"
               "  isolate_roots|search_roots TEXT --lower TEXT --upper TEXT --min-width TEXT --max-depth COUNT\n"
               "    [--max-intervals COUNT]; search_roots also accepts --max-roots COUNT and requires\n"
               "    --ftol TEXT --step-atol TEXT --step-rtol TEXT --min-derivative TEXT --max-iterations COUNT.\n"
               "Certified intervals retain root counts; search caps retain unresolved intervals.\n", stderr);
    std::fputs("Exact real solution commands require one --variable NAME:\n"
               "  transcendental|factor_transcendental|substitution_polynomial TEXT\n"
               "Periodic families bind integer parameters; preimage retains unresolved original predicates.\n", stderr);
    std::fputs("Sampled-data commands require --precision POSITIVE:\n"
               "  fft|inverse_fft VECTOR [--algorithm auto|radix4]; fft_pad VECTOR\n"
               "  interpolate VALUES --nodes VECTOR --query VECTOR --method linear|lagrange|spline|pchip|akima\n"
               "    [--boundary natural|clamped|not_a_knot|periodic]\n"
               "    Clamped: --derivative-left TEXT --derivative-right TEXT;\n"
               "    periodic: --periodic-tolerance TEXT; Akima: --akima-tolerance TEXT.\n"
               "  interpolate_grid MATRIX --x-nodes VECTOR --y-nodes VECTOR --query-x VECTOR --query-y VECTOR\n"
               "    --method bilinear|bicubic\n", stderr);
    std::fputs("Nonlinear tasks require --precision POSITIVE and one --variable per initial component:\n"
               "  newton_system|broyden|levenberg_marquardt VECTOR; lbfgs|gradient_descent SCALAR\n"
               "  --initial VECTOR --absolute-tolerance TEXT --relative-tolerance TEXT --max-iterations COUNT\n"
               "  Newton/LM: optional --jacobian MATRIX; LBFGS/gradient descent: --gradient VECTOR.\n"
               "  LBFGS/gradient descent/LM require --max-trials COUNT; LBFGS: --history COUNT; LM: --damping TEXT.\n", stderr);
    std::fputs("Statistics tasks require --precision POSITIVE:\n"
               "  statistics VECTOR --method NAME [--paired VECTOR] [--probability TEXT]\n"
               "  statistics_matrix MATRIX --method NAME; histogram VECTOR --bins COUNT\n"
               "  distribution PARAMETERS_VECTOR --family NAME --operation density|cdf|quantile\n"
               "    Continuous: --argument TEXT; discrete: --count COUNT; binomial: --trials COUNT.\n"
               "    CDF and quantile require --max-iterations COUNT.\n", stderr);
    std::fputs("Random tasks require --seed UNSIGNED; optional --jump COUNT and --long-jump COUNT:\n"
               "  random PARAMETERS --family NAME --precision POSITIVE [--trials COUNT]\n"
               "  random_vector vector(LOWER,UPPER) --count COUNT --precision POSITIVE\n"
               "  random_words vector() --count COUNT; random_integer vector() --lower INT --upper INT\n"
               "  random_shuffle VECTOR; random_choice VECTOR\n", stderr);
    std::fputs("Numerical decompositions require --precision POSITIVE and --max-iterations COUNT:\n"
               "  svd_numeric MATRIX; eigen_numeric MATRIX --method symmetric|general --vectors true|false\n"
               "  pinv_numeric MATRIX --tolerance TEXT; effective_rank MATRIX --tolerance TEXT\n", stderr);
    std::fputs("Exact stored-value matrix tasks (optional --precision):\n"
               "  eigenvectors MATRIX\n"
               "  identity SIZE; diagonal VECTOR; adjoint MATRIX; matrix_power MATRIX --exponent INTEGER\n"
               "  elementwise LEFT --right RIGHT --operation add|subtract|multiply|divide|power\n"
               "  solve_triangular MATRIX --right RHS --upper true|false --unit true|false\n"
               "  least_squares MATRIX --right RHS; cholesky_solve LOWER --right RHS\n"
               "  lu_solve UPPER --lower LOWER --permutation MATRIX --right RHS\n"
               "  qr_solve UPPER --orthogonal MATRIX --right RHS\n", stderr);
    std::fputs("Tensor tasks (optional --precision):\n"
               "  tensor_from_flat VECTOR --shape VECTOR; tensor_shape TENSOR; tensor_elements TENSOR\n"
               "  tensor_at TENSOR --indices VECTOR; tensor_reshape TENSOR --shape VECTOR\n"
               "  tensor_permute TENSOR --axes VECTOR; tensor_slice TENSOR --begin VECTOR --end VECTOR\n"
               "  tensor_contract LEFT --right RIGHT --left-axes VECTOR --right-axes VECTOR\n"
               "  tensor_mode_product TENSOR --right MATRIX --axis INTEGER\n"
               "  tensor_elementwise LEFT --right RIGHT --operation add|subtract|multiply|divide|power\n"
               "  tensor_scale TENSOR --right SCALAR; tensor_sum_axis TENSOR --axis INTEGER\n"
               "  tensor_norm TENSOR; tensor_sum TENSOR; tensor_minimum TENSOR; tensor_maximum TENSOR\n", stderr);
    std::fputs("Sparse tasks use dense MATRIX input, or a three-column triplet MATRIX with --rows N --columns N:\n"
               "  sparse_from_dense MATRIX [--epsilon TEXT]; sparse_from_triplets TRIPLETS --rows N --columns N\n"
               "  sparse_to_dense MATRIX; sparse_diagonal MATRIX; sparse_element MATRIX --row N --column N\n"
               "  sparse_transpose MATRIX; sparse_norm MATRIX; sparse_scale MATRIX --scalar TEXT\n"
               "  sparse_add|sparse_subtract|sparse_product MATRIX --right MATRIX\n"
               "  sparse_multiply MATRIX --right VECTOR_OR_MATRIX; sparse_solve MATRIX --right VECTOR --method lu|cholesky\n"
               "  sparse_same_structure MATRIX --right MATRIX; sparse_hash MATRIX\n"
               "  sparse_iterative|sparse_operator MATRIX --right VECTOR --method cg|bicgstab|gmres|minres|lsqr --precision N\n"
               "  iterative options: --absolute-tolerance TEXT --relative-tolerance TEXT --maximum-iterations N\n"
               "  --restart N --preconditioner none|jacobi|ilu0|ilut --drop-tolerance TEXT --maximum-fill N --initial VECTOR\n", stderr);
    return 2;
}

} // namespace

int main(int argc, char **argv) try {
    if (argc < 3) return usage();
    const std::string_view mode(argv[1]);
    const bool binary_matrix = mode == "matmul" || mode == "solve_left" || mode == "solve_right";
    const bool matrix_task = binary_matrix || mode == "det" || mode == "inv" ||
        mode == "rref" || mode == "nullspace" || mode == "eigenvalues";
    const bool binary_set = mode == "set_union" || mode == "set_intersection" ||
        mode == "set_difference" || mode == "set_symmetric_difference";
    const bool set_task = binary_set || mode == "set_normalize" || mode == "set_complement";
    const bool binary_set_query = mode == "set_contains" || mode == "set_subset";
    const bool set_query = binary_set_query || mode == "set_empty" || mode == "set_entire_line";
    const bool inequality_task = mode == "inequality" || mode == "parametric_inequality";
    const bool inverse_task = mode == "preimages" || mode == "inverse_derivative";
    const bool limit_analysis = mode == "continuity_at" || mode == "asymptotes";
    const bool binary_calculus = inverse_task || mode == "continuity_at" || mode == "directional_derivative";
    const bool differential_task = mode == "implicit_differentiate" || mode == "total_differential" ||
        mode == "inverse_derivative" || mode == "jacobian" || mode == "hessian" || mode == "divergence" ||
        mode == "curl" || mode == "laplacian" || mode == "directional_derivative";
    const bool geometry_task = mode == "dot" || mode == "cross" || mode == "project" ||
        mode == "scalar_project" || mode == "mixed";
    const bool ode_ivp = mode == "ode_ivp";
    const bool ode_first_classification = mode == "ode_classify_first_order" || mode == "ode_recognize_first_order";
    const bool ode_higher_classification = mode == "ode_classify_higher_order" || mode == "ode_recognize_higher_order";
    const bool ode_two_variables = mode == "ode_separable" || mode == "ode_homogeneous" ||
        mode == "ode_bernoulli" || mode == "ode_exact" || mode == "ode_integrating_factor" ||
        mode == "ode_recognize_exact" || mode == "ode_curve" || ode_first_classification;
    const bool ode_task = ode_ivp || ode_two_variables || mode == "ode_constant_coefficients" ||
        mode == "ode_euler" || mode == "ode_linear" || mode == "ode_reduce" ||
        mode == "ode_laplace" || mode == "ode_system" ||
        mode == "ode_linear_first_order" || mode == "ode_variation" || ode_higher_classification;
    const bool ode_domain = ode_two_variables || mode == "ode_linear_first_order" || mode == "ode_variation";
    const bool ode_binary = ode_task && !ode_ivp && !ode_first_classification && !ode_higher_classification &&
        mode != "ode_separable" && mode != "ode_homogeneous" && mode != "ode_system" && mode != "ode_reduce";
    const bool ode_third = mode == "ode_variation";
    const bool ode_initial = ode_task && !ode_first_classification && !ode_higher_classification &&
        mode != "ode_integrating_factor" && mode != "ode_recognize_exact";
    const bool series_ordered = mode == "multiply_series" || mode == "compose_series";
    const bool series_arithmetic = series_ordered || mode == "add_series";
    const bool series_query = mode == "convergence_radius" || mode == "convergence_test" ||
        mode == "lim_sup" || mode == "lim_inf";
    const bool spectral_transform = mode == "laplace" || mode == "inverse_laplace" ||
        mode == "fourier" || mode == "inverse_fourier" || mode == "z_transform";
    const bool expansion_task = mode == "laurent_series" || mode == "asymptotic_series" ||
        mode == "series" || mode == "fourier_series";
    const bool analysis_ordered = series_ordered || expansion_task;
    const bool analysis_binary = series_arithmetic || mode == "convolve" ||
        mode == "laurent_series" || mode == "fourier_series" || mode == "series_coefficient";
    const bool analysis_task = analysis_binary || series_query || spectral_transform || expansion_task ||
        mode == "sum" || mode == "product";
    const bool complex_variable = mode == "circle_locus" || mode == "perpendicular_bisector_locus" ||
        mode == "residue" || mode == "cauchy_integral" || mode == "is_analytic";
    const bool complex_ordered = mode == "nth_roots" || mode == "cauchy_integral";
    const bool complex_binary = mode == "complex_add" || mode == "complex_subtract" ||
        mode == "complex_multiply" || mode == "complex_divide" || mode == "polar_form" ||
        mode == "quadratic_roots" || (complex_variable && mode != "is_analytic");
    const bool complex_task = complex_binary || complex_ordered || complex_variable ||
        mode == "real_part" || mode == "imag_part" || mode == "conjugate" ||
        mode == "modulus" || mode == "argument";
    const bool surface_task = mode == "surface_normal" || mode == "tangent_plane";
    const bool geometry_ordered = mode == "lie_derivative" || mode == "exterior_derivative";
    const bool geometry_variables = surface_task || geometry_ordered;
    const bool geometry_binary = mode == "line_from_points" || mode == "plane_from_points" ||
        mode == "line_plane_intersection" || mode == "point_plane_distance" || mode == "skew_lines_distance" ||
        mode == "dihedral_angle" || mode == "angle" || mode == "lie_derivative" ||
        mode == "surface_normal" || mode == "tangent_plane";
    const bool geometry_extended = geometry_binary || geometry_variables;
    const bool extended_third = mode == "quadratic_roots" || mode == "plane_from_points";
    const bool curve_integral = mode == "curve_integral_scalar" || mode == "curve_integral_vector";
    const bool surface_integral = mode == "surface_integral_scalar" || mode == "surface_integral_vector" ||
        mode == "stokes_theorem";
    const bool inflections = mode == "inflection_candidates" || mode == "inflection_points";
    const bool calculus_single_variable = mode == "curvature" || mode == "curvature_parametric" ||
        inflections || mode == "antiderivative";
    const bool calculus_candidates = inflections || mode == "polynomial_system" ||
        mode == "find_extrema" || mode == "lagrange_candidates";
    const bool calculus_variables = calculus_single_variable || calculus_candidates || curve_integral ||
        surface_integral || mode == "greens_theorem" || mode == "divergence_theorem";
    const bool calculus_domains = curve_integral || surface_integral || mode == "arc_length" ||
        mode == "volume_of_revolution" || mode == "surface_area_of_revolution" || mode == "integrate_multiple" ||
        mode == "greens_theorem" || mode == "greens_theorem_area" || mode == "divergence_theorem";
    const bool calculus_binary = curve_integral || surface_integral ||
        mode == "curvature_parametric" || mode == "lagrange_candidates";
    const bool calculus_task = calculus_variables || calculus_domains;
    const bool numeric_task = mode == "quadrature" || mode == "numeric_root" || mode == "numeric_roots" ||
        mode == "isolate_roots" || mode == "search_roots";
    const bool transcendental_task = mode == "transcendental" || mode == "factor_transcendental" ||
        mode == "substitution_polynomial";
    const bool sampling_task = mode == "fft" || mode == "inverse_fft" || mode == "fft_pad" ||
        mode == "interpolate" || mode == "interpolate_grid";
    const bool optimization_task = mode == "newton_system" || mode == "broyden" || mode == "lbfgs" ||
        mode == "levenberg_marquardt" || mode == "gradient_descent";
    const bool statistics_task = mode == "statistics" || mode == "statistics_matrix" ||
        mode == "histogram" || mode == "distribution";
    const bool random_numeric = mode == "random" || mode == "random_vector";
    const bool random_task = random_numeric || mode == "random_words" || mode == "random_integer" ||
        mode == "random_shuffle" || mode == "random_choice";
    const bool decomposition_task = mode == "svd_numeric" || mode == "eigen_numeric" ||
        mode == "pinv_numeric" || mode == "effective_rank";
    const bool matrix_operations_task = lmcas_cli::matrix_operation(mode);
    const bool tensor_operations_task = lmcas_cli::tensor_operation(mode);
    const bool sparse_operations_task = lmcas_cli::sparse_operation(mode);
    if (mode != "eval" && mode != "encode" && mode != "decode" && mode != "truth" && mode != "integrate" &&
        mode != "differentiate" && mode != "limit" && mode != "expand" && mode != "roots" && mode != "factor" &&
        !inequality_task && !matrix_task && !differential_task && !inverse_task &&
        !limit_analysis && !set_task && !set_query && !geometry_task && !ode_task && !analysis_task &&
        !complex_task && !geometry_extended && !calculus_task && !numeric_task && !transcendental_task &&
        !sampling_task && !optimization_task && !statistics_task && !random_task && !decomposition_task &&
        !matrix_operations_task && !tensor_operations_task && !sparse_operations_task && mode != "unit_factor")
        return usage();
    std::int64_t precision = 0;
    std::size_t order = 1;
    bool show_status = false;
    std::optional<std::string_view> right_text;
    std::optional<std::string_view> third_text;
    std::vector<std::string_view> variable_names;
    std::vector<std::string_view> parameter_names;
    std::optional<lmcas::solve::RootDomain> root_domain;
    std::optional<lmcas::solve::InequalityRelation> relation;
    std::string_view relation_name;
    lmcas_cli::OdeOptions ode_options;
    lmcas_cli::NumericOptions numeric_options;
    lmcas_cli::SamplingOptions sampling_options;
    lmcas_cli::OptimizationOptions optimization_options;
    lmcas_cli::StatisticsOptions statistics_options;
    lmcas_cli::RandomOptions random_options;
    lmcas_cli::DecompositionOptions decomposition_options;
    lmcas_cli::MatrixOptions matrix_options;
    lmcas_cli::TensorOptions tensor_options;
    lmcas_cli::SparseOptions sparse_options;
    std::optional<std::size_t> analysis_order;
    std::optional<std::size_t> negative_order;
    std::vector<std::string_view> integration_domain_texts;
    std::optional<lmcas::calculus::RevolutionAxis> axis;
    for (int i = 3; i < argc; ++i) {
        const std::string_view option(argv[i]);
        if (option == "--status") {
            show_status = true;
        } else if (option == "--precision" && i + 1 < argc) {
            const std::string_view digits(argv[++i]);
            const auto result = std::from_chars(digits.data(), digits.data() + digits.size(), precision);
            if (result.ec != std::errc{} || result.ptr != digits.data() + digits.size() || precision <= 0)
                return usage();
        } else if (numeric_task && i + 1 < argc &&
                   lmcas_cli::numeric_option(numeric_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (sampling_task && i + 1 < argc &&
                   lmcas_cli::sampling_option(sampling_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (optimization_task && i + 1 < argc &&
                   lmcas_cli::optimization_option(optimization_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (statistics_task && i + 1 < argc &&
                   lmcas_cli::statistics_option(statistics_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (random_task && i + 1 < argc &&
                   lmcas_cli::random_option(random_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (decomposition_task && i + 1 < argc &&
                   lmcas_cli::decomposition_option(decomposition_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (matrix_operations_task && i + 1 < argc &&
                   lmcas_cli::matrix_option(matrix_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (tensor_operations_task && i + 1 < argc &&
                   lmcas_cli::tensor_option(tensor_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (sparse_operations_task && i + 1 < argc &&
                   lmcas_cli::sparse_option(sparse_options, mode, option, argv[i + 1])) {
            ++i;
        } else if (option == "--strategy" && i + 1 < argc && mode == "ode_recognize_first_order" &&
                   !ode_options.first_order_kind) {
            const std::string_view name(argv[++i]);
            if (name == "separable") ode_options.first_order_kind = lmcas::ode::FirstOrderKind::Separable;
            else if (name == "linear") ode_options.first_order_kind = lmcas::ode::FirstOrderKind::Linear;
            else if (name == "homogeneous") ode_options.first_order_kind = lmcas::ode::FirstOrderKind::Homogeneous;
            else if (name == "bernoulli") ode_options.first_order_kind = lmcas::ode::FirstOrderKind::Bernoulli;
            else return usage();
        } else if (option == "--strategy" && i + 1 < argc && mode == "ode_recognize_higher_order" &&
                   !ode_options.higher_order_kind) {
            const std::string_view name(argv[++i]);
            if (name == "constant") ode_options.higher_order_kind = lmcas::ode::HigherOrderKind::ConstantCoefficient;
            else if (name == "euler") ode_options.higher_order_kind = lmcas::ode::HigherOrderKind::Euler;
            else return usage();
        } else if (option == "--order" && i + 1 < argc &&
                   (analysis_ordered || complex_ordered || geometry_ordered)) {
            if (analysis_order) return usage();
            const std::string_view count(argv[++i]);
            std::size_t value;
            const auto result = std::from_chars(count.data(), count.data() + count.size(), value);
            if (result.ec != std::errc{} || result.ptr != count.data() + count.size() || (series_ordered && !value))
                return usage();
            analysis_order = value;
        } else if (option == "--negative-order" && i + 1 < argc && mode == "laurent_series" && !negative_order) {
            const std::string_view count(argv[++i]);
            std::size_t value;
            const auto result = std::from_chars(count.data(), count.data() + count.size(), value);
            if (result.ec != std::errc{} || result.ptr != count.data() + count.size()) return usage();
            negative_order = value;
        } else if (option == "--exponent" && i + 1 < argc && mode == "ode_bernoulli" && !ode_options.exponent) {
            const std::string_view count(argv[++i]);
            std::int64_t value;
            const auto result = std::from_chars(count.data(), count.data() + count.size(), value);
            if (result.ec != std::errc{} || result.ptr != count.data() + count.size()) return usage();
            ode_options.exponent = value;
        } else if (option == "--method" && i + 1 < argc && ode_ivp && !ode_options.method) {
            const std::string_view method(argv[++i]);
            using lmcas::ode::Method;
            if (method == "euler") ode_options.method = Method::Euler;
            else if (method == "rk4") ode_options.method = Method::RK4;
            else if (method == "cash_karp") ode_options.method = Method::CashKarp;
            else if (method == "implicit_euler") ode_options.method = Method::ImplicitEuler;
            else if (method == "trapezoidal") ode_options.method = Method::Trapezoidal;
            else if (method == "sdirk4") ode_options.method = Method::SDIRK4;
            else if (method == "grk4t") ode_options.method = Method::GRK4T;
            else return usage();
        } else if (ode_ivp && i + 1 < argc && (option == "--max-steps" || option == "--max-newton")) {
            auto &field = option == "--max-steps" ? ode_options.maximum_steps : ode_options.maximum_newton_iterations;
            if (field) return usage();
            const std::string_view count(argv[++i]);
            std::size_t value;
            const auto result = std::from_chars(count.data(), count.data() + count.size(), value);
            if (result.ec != std::errc{} || result.ptr != count.data() + count.size()) return usage();
            field = value;
        } else if (i + 1 < argc && ((ode_initial && (option == "--initial-time" || option == "--initial-state")) ||
                   (ode_ivp && (option == "--times" || option == "--step" || option == "--min-step" ||
                   option == "--max-step" || option == "--atol" || option == "--rtol" || option == "--safety")))) {
            auto &field = option == "--initial-time" ? ode_options.initial_time :
                option == "--initial-state" ? ode_options.initial_state :
                option == "--times" ? ode_options.times :
                option == "--step" ? ode_options.step :
                option == "--min-step" ? ode_options.minimum_step :
                option == "--max-step" ? ode_options.maximum_step :
                option == "--atol" ? ode_options.absolute_tolerance :
                option == "--rtol" ? ode_options.relative_tolerance : ode_options.safety;
            if (field) return usage();
            field = argv[++i];
        } else if (option == "--order" && i + 1 < argc && mode == "directional_derivative") {
            const std::string_view count(argv[++i]);
            const auto result = std::from_chars(count.data(), count.data() + count.size(), order);
            if (result.ec != std::errc{} || result.ptr != count.data() + count.size() || order == 0)
                return usage();
        } else if (option == "--right" && i + 1 < argc &&
                   (binary_matrix || binary_set || binary_set_query || binary_calculus || geometry_task ||
                    ode_binary || analysis_binary || complex_binary || geometry_binary || calculus_binary ||
                    mode == "unit_factor") && !right_text) {
            right_text = argv[++i];
        } else if (option == "--third" && i + 1 < argc && (mode == "mixed" || ode_third || extended_third) && !third_text) {
            third_text = argv[++i];
        } else if (option == "--variable" && i + 1 < argc &&
                   (mode == "roots" || mode == "factor" || inequality_task || differential_task || inverse_task ||
                    limit_analysis || ode_task || analysis_task || complex_variable || geometry_variables || calculus_variables ||
                    numeric_task || transcendental_task || optimization_task)) {
            variable_names.emplace_back(argv[++i]);
        } else if (option == "--parameter" && i + 1 < argc && mode == "parametric_inequality") {
            parameter_names.emplace_back(argv[++i]);
        } else if (option == "--integration-domain" && i + 1 < argc && calculus_domains) {
            integration_domain_texts.emplace_back(argv[++i]);
        } else if (option == "--axis" && i + 1 < argc && mode == "surface_area_of_revolution" && !axis) {
            const std::string_view name(argv[++i]);
            if (name == "independent") axis = lmcas::calculus::RevolutionAxis::Independent;
            else if (name == "dependent") axis = lmcas::calculus::RevolutionAxis::Dependent;
            else return usage();
        } else if (option == "--domain" && i + 1 < argc && ode_domain && !ode_options.domain) {
            const std::string_view domain(argv[++i]);
            if (domain == "real") ode_options.domain = lmcas::BindingDomain::Real;
            else if (domain == "complex") ode_options.domain = lmcas::BindingDomain::Complex;
            else return usage();
        } else if (option == "--domain" && i + 1 < argc &&
                   (mode == "roots" || mode == "preimages" || mode == "polynomial_system") && !root_domain) {
            const std::string_view domain(argv[++i]);
            if (domain == "real") root_domain = lmcas::solve::RootDomain::Real;
            else if (domain == "complex") root_domain = lmcas::solve::RootDomain::Complex;
            else return usage();
        } else if (option == "--relation" && i + 1 < argc && inequality_task && !relation) {
            relation_name = argv[++i];
            if (relation_name == "gt") relation = lmcas::solve::InequalityRelation::Greater;
            else if (relation_name == "ge") relation = lmcas::solve::InequalityRelation::GreaterEqual;
            else if (relation_name == "lt") relation = lmcas::solve::InequalityRelation::Less;
            else if (relation_name == "le") relation = lmcas::solve::InequalityRelation::LessEqual;
            else return usage();
        } else {
            return usage();
        }
    }
    if ((binary_matrix || binary_set || binary_set_query || binary_calculus || geometry_task ||
         ode_binary || analysis_binary || complex_binary || geometry_binary || calculus_binary ||
         mode == "unit_factor") && !right_text) return usage();
    if ((mode == "mixed" || ode_third || extended_third) && !third_text) return usage();
    if ((mode == "roots" || mode == "preimages") && (variable_names.size() != 1 || !root_domain)) return usage();
    if (numeric_task && (!precision || variable_names.size() != 1)) return usage();
    if (sampling_task && !precision) return usage();
    if (optimization_task && (!precision || variable_names.empty())) return usage();
    if (statistics_task && !precision) return usage();
    if (random_task && (!random_options.seed || (random_numeric ? !precision : precision != 0))) return usage();
    if (decomposition_task && (!precision || !decomposition_options.iterations)) return usage();
    if (transcendental_task && (precision || variable_names.size() != 1)) return usage();
    if ((mode == "inverse_derivative" || limit_analysis) && variable_names.size() != 1) return usage();
    if (inequality_task && (variable_names.size() != 1 || !relation)) return usage();
    if (mode == "implicit_differentiate" && variable_names.size() < 2) return usage();
    if ((mode == "factor" || set_query || mode == "truth" || mode == "continuity_at") && precision) return usage();
    const auto ode_arity = mode == "ode_reduce" ? 3u : (ode_two_variables || mode == "ode_laplace") ? 2u : 1u;
    if (ode_task && !ode_ivp && (precision || variable_names.size() != ode_arity)) return usage();
    if (mode == "ode_laplace" && !ode_options.initial_time) return usage();
    if (analysis_task && (precision || variable_names.size() !=
        (series_arithmetic || mode == "sum" || mode == "product" ? 0u : spectral_transform ? 2u : 1u))) return usage();
    if ((expansion_task || complex_ordered || geometry_ordered) && !analysis_order)
        return usage();
    if (complex_task && variable_names.size() != (complex_variable ? 1u : 0u)) return usage();
    if (surface_task && variable_names.size() != 3) return usage();
    if (geometry_ordered && variable_names.empty()) return usage();
    if (mode == "is_analytic" && precision) return usage();
    if (calculus_candidates && precision) return usage();
    if (calculus_single_variable && variable_names.size() != 1) return usage();
    if (calculus_variables && variable_names.empty()) return usage();
    if (curve_integral && variable_names.size() != 2 && variable_names.size() != 3) return usage();
    if ((surface_integral || mode == "divergence_theorem") && variable_names.size() != 3) return usage();
    if (mode == "greens_theorem" && variable_names.size() != 2) return usage();
    if (mode == "polynomial_system" && !root_domain) return usage();
    if (mode == "surface_area_of_revolution" && !axis) return usage();
    if (calculus_domains && mode != "integrate_multiple" && integration_domain_texts.size() !=
        (surface_integral || mode == "greens_theorem" ? 2u : mode == "divergence_theorem" ? 3u : 1u)) return usage();
    if (mode == "laurent_series" && !negative_order) return usage();
    if (mode == "ode_bernoulli" && !ode_options.exponent) return usage();
    if (bool(ode_options.initial_time) != bool(ode_options.initial_state)) return usage();
    if (mode == "ode_recognize_first_order" && !ode_options.first_order_kind) return usage();
    if (mode == "ode_recognize_higher_order" && !ode_options.higher_order_kind) return usage();
    if (ode_ivp && (!precision || variable_names.empty() || !ode_options.method ||
        !ode_options.initial_time || !ode_options.initial_state || !ode_options.times ||
        !ode_options.step || !ode_options.absolute_tolerance || !ode_options.relative_tolerance ||
        !ode_options.maximum_steps || !ode_options.maximum_newton_iterations)) return usage();
#ifdef _WIN32
    if (std::string_view(argv[2]) == "-" && _setmode(_fileno(stdin), _O_BINARY) == -1)
        return fail({lmcas::ErrorCode::InvalidArgument, "failed to set binary input mode"});
    if (mode == "encode" && _setmode(_fileno(stdout), _O_BINARY) == -1)
        return fail({lmcas::ErrorCode::InvalidArgument, "failed to set binary output mode"});
#endif
    lmcas::NumericalPolicy policy;
    if (precision) policy.precision = precision;
    lmcas::Context context({}, policy);
    std::string input_storage;
    std::string_view input(argv[2]);
    if (input == "-") {
        char buffer[4096];
        while (std::cin.read(buffer, sizeof buffer) || std::cin.gcount()) {
            const auto count = static_cast<std::size_t>(std::cin.gcount());
            if (count > context.budget().max_input_bytes - input_storage.size())
                return fail({lmcas::ErrorCode::ResourceLimit, "input byte budget exhausted"});
            input_storage.append(buffer, count);
        }
        if (std::cin.bad()) return fail({lmcas::ErrorCode::InvalidArgument, "failed to read input"});
        input = input_storage;
    }
    auto value = mode == "unit_factor" ? lmcas::units::conversion_factor(input, *right_text, context) :
        mode == "decode" ? lmcas::decode(input, context) : lmcas::parse(input, context);
    if (!value) return fail(value.error());
    std::vector<lmcas::Expression> variables;
    variables.reserve(variable_names.size());
    for (auto name : variable_names) {
        auto variable = lmcas::symbol(name, context);
        if (!variable) return fail(variable.error());
        variables.push_back(std::move(variable).value());
    }
    std::optional<lmcas::Expression> right;
    if (right_text && mode != "unit_factor") {
        auto parsed = lmcas::parse(*right_text, context);
        if (!parsed) return fail(parsed.error());
        right = std::move(parsed).value();
    }
    std::optional<lmcas::Expression> third;
    if (third_text) {
        auto parsed = lmcas::parse(*third_text, context);
        if (!parsed) return fail(parsed.error());
        third = std::move(parsed).value();
    }
    std::vector<lmcas::IntegrationDomain> integration_domains;
    integration_domains.reserve(integration_domain_texts.size());
    for (const auto text : integration_domain_texts) {
        auto parsed = lmcas::parse(text, context);
        if (!parsed) return fail(parsed.error());
        if (parsed.value().kind() != lmcas::ExpressionKind::Vector || parsed.value().child_count() != 3)
            return fail({lmcas::ErrorCode::InvalidArgument, "integration domain must be vector(variable,lower,upper)"});
        auto variable = parsed.value().child(0);
        auto lower = parsed.value().child(1);
        auto upper = parsed.value().child(2);
        if (!variable) return fail(variable.error());
        if (!lower) return fail(lower.error());
        if (!upper) return fail(upper.error());
        if (variable.value().kind() != lmcas::ExpressionKind::Symbol)
            return fail({lmcas::ErrorCode::InvalidArgument, "integration domain variable must be a symbol"});
        integration_domains.push_back({std::move(variable).value(), std::move(lower).value(), std::move(upper).value()});
    }
    if (numeric_task || ode_task || analysis_task || complex_task || geometry_extended || calculus_task ||
        transcendental_task || sampling_task || optimization_task || statistics_task || random_task ||
        decomposition_task || matrix_operations_task || tensor_operations_task || sparse_operations_task) {
        auto output = sparse_operations_task ? lmcas_cli::sparse_command(
            mode, value.value(), sparse_options, precision, context) :
            tensor_operations_task ? lmcas_cli::tensor_command(
            mode, value.value(), tensor_options, precision, context) :
            matrix_operations_task ? lmcas_cli::matrix_command(
            mode, value.value(), matrix_options, precision, context) :
            decomposition_task ? lmcas_cli::decomposition_command(
            mode, value.value(), decomposition_options, precision, context) :
            random_task ? lmcas_cli::random_command(
            mode, value.value(), random_options, precision, context) :
            statistics_task ? lmcas_cli::statistics_command(
            mode, value.value(), statistics_options, precision, context) :
            optimization_task ? lmcas_cli::optimization_command(
            mode, value.value(), variables, optimization_options, precision, context) :
            sampling_task ? lmcas_cli::sampling_command(mode, value.value(), sampling_options, precision, context) :
            transcendental_task ? lmcas_cli::solve_command(mode, value.value(), variables.front(), context) :
            numeric_task ?
            lmcas_cli::numeric_command(mode, value.value(), variables.front(), numeric_options, precision, context) :
            ode_task ?
            lmcas_cli::ode_command(mode, value.value(), variables, right, third, ode_options, precision, context) :
            analysis_task ? lmcas_cli::analysis_command(mode, value.value(), variables, right, analysis_order, negative_order, context) :
            complex_task ? lmcas_cli::complex_command(mode, value.value(), variables, right, third, analysis_order, precision, context) :
            calculus_task ? lmcas_cli::calculus_command(mode, value.value(), variables, right, integration_domains,
                                                       axis, root_domain, precision, context) :
            lmcas_cli::geometry_command(mode, value.value(), variables, right, third, analysis_order, precision, context);
        if (!output) return fail(output.error());
        std::cout << output.value() << '\n';
        if (show_status)
            std::fprintf(stderr, "status=0x%04x steps=%zu\n",
                         static_cast<unsigned>(context.numeric_status()), context.steps_used());
        return std::cout ? 0 : 1;
    }
    if (mode == "roots" || mode == "preimages" || mode == "factor" || inequality_task || limit_analysis) {
        std::vector<lmcas::Expression> parameters;
        parameters.reserve(parameter_names.size());
        for (auto name : parameter_names) {
            auto parameter = lmcas::symbol(name, context);
            if (!parameter) return fail(parameter.error());
            parameters.push_back(std::move(parameter).value());
        }
        std::string output;
        const auto render = [&](lmcas::Expression expression) -> lmcas::Outcome<std::string> {
            if (precision) {
                auto rounded = lmcas::approximate(std::move(expression), precision, context);
                if (!rounded) return rounded.error();
                expression = std::move(rounded).value();
            }
            return lmcas::display(expression, context);
        };
        bool unsupported = false;
        if (mode == "continuity_at") {
            auto result = lmcas::calculus::continuity_at(value.value(), variables.front(), *right, context);
            if (!result) return fail(result.error());
            if (!result.value()) unsupported = true;
            else {
                switch (*result.value()) {
                case lmcas::calculus::Continuity::Continuous: output = "continuous"; break;
                case lmcas::calculus::Continuity::Removable: output = "removable"; break;
                case lmcas::calculus::Continuity::Jump: output = "jump"; break;
                case lmcas::calculus::Continuity::Essential: output = "essential"; break;
                }
            }
        } else if (mode == "asymptotes") {
            auto result = lmcas::calculus::asymptotes(value.value(), variables.front(), context);
            if (!result) return fail(result.error());
            if (!result.value()) unsupported = true;
            else {
                output = "asymptotes(vertical(";
                for (std::size_t i = 0; i < result.value()->vertical.size(); ++i) {
                    auto point = render(result.value()->vertical[i]);
                    if (!point) return fail(point.error());
                    if (i) output += ',';
                    output += point.value();
                }
                output += "),horizontal(";
                for (std::size_t i = 0; i < result.value()->horizontal.size(); ++i) {
                    auto height = render(result.value()->horizontal[i]);
                    if (!height) return fail(height.error());
                    if (i) output += ',';
                    output += height.value();
                }
                output += "),oblique(";
                for (std::size_t i = 0; i < result.value()->oblique.size(); ++i) {
                    const auto &line = result.value()->oblique[i];
                    auto slope = render(line.slope), intercept = render(line.intercept);
                    if (!slope) return fail(slope.error());
                    if (!intercept) return fail(intercept.error());
                    if (i) output += ',';
                    output += "line(" + slope.value() + ',' + intercept.value() + ')';
                }
                output += "))";
                output = lmcas_cli::conditional(std::move(output), result.value()->conditions, context);
            }
        } else if (mode == "parametric_inequality") {
            auto result = lmcas::solve::parametric_inequality(value.value(), variables.front(), parameters, *relation, context);
            if (!result) return fail(result.error());
            if (!result.value()) unsupported = true;
            else {
                output = "interval_cases(";
                for (std::size_t i = 0; i < result.value()->size(); ++i) {
                    const auto &branch = (*result.value())[i];
                    auto text = render(branch.intervals);
                    if (!text) return fail(text.error());
                    if (i) output += ',';
                    output += "case(" + text.value();
                    for (const auto &condition : branch.conditions) {
                        output += ',';
                        lmcas_cli::condition(output, condition, context);
                    }
                    output += ')';
                }
                output += ')';
            }
        } else if (mode == "inequality") {
            auto result = lmcas::solve::rational_inequality(value.value(), variables.front(), *relation, context);
            if (!result) return fail(result.error());
            if (!result.value()) unsupported = true;
            else {
                auto text = render(std::move(result.value()->intervals));
                if (!text) return fail(text.error());
                output = lmcas_cli::conditional(std::move(text).value(), result.value()->conditions, context);
            }
        } else if (mode == "roots" || mode == "preimages") {
            auto result = mode == "roots" ? lmcas::solve::polynomial(value.value(), variables.front(), *root_domain, context) :
                lmcas::calculus::preimages(value.value(), variables.front(), *right, *root_domain, context);
            if (!result) return fail(result.error());
            if (!result.value()) unsupported = true;
            else if (const auto *all = std::get_if<lmcas::solve::AllPolynomialSolutions>(&*result.value()))
                output = all->domain == lmcas::solve::RootDomain::Real ? "all_solutions(real)" : "all_solutions(complex)";
            else if (std::holds_alternative<lmcas::solve::NoPolynomialSolutions>(*result.value()))
                output = "no_solutions";
            else {
                output = "finite_solutions(";
                const auto &roots = std::get<lmcas::solve::FinitePolynomialSolutions>(*result.value()).roots;
                for (std::size_t i = 0; i < roots.size(); ++i) {
                    auto root = render(roots[i].value);
                    if (!root) return fail(root.error());
                    if (i) output += ',';
                    output += "root(" + root.value() + ',' + std::to_string(roots[i].multiplicity) + ')';
                }
                output += ')';
            }
            if (result.value())
                output = lmcas_cli::conditional(std::move(output), lmcas::solve::conditions(*result.value()), context);
        } else {
            auto result = lmcas::algebra::factor_multivariate(value.value(), variables,
                lmcas::algebra::MonomialOrder::Lex, context);
            if (!result) return fail(result.error());
            std::vector<lmcas::semantics::Condition> premises;
            if (!result.value() && variables.size() == 1) {
                auto projected = lmcas::algebra::factor_polynomial(value.value(), variables.front(), context);
                if (!projected) return fail(projected.error());
                if (projected.value()) {
                    auto &parts = *projected.value();
                    auto &polynomial = parts.factorization;
                    premises = std::move(polynomial.conditions);
                    lmcas::algebra::MultivariateFactorization factors{std::move(polynomial.coefficient), {},
                        std::move(parts.remaining_cofactor), parts.completeness};
                    factors.factors.reserve(polynomial.factors.size());
                    for (auto &factor : polynomial.factors) {
                        auto count = lmcas::numbers::from_unsigned(factor.multiplicity, context);
                        if (!count) return fail(count.error());
                        factors.factors.push_back({std::move(factor.expression), std::move(count).value()});
                    }
                    result.value() = std::move(factors);
                }
            }
            if (!result.value()) unsupported = true;
            else {
                const auto &factorization = *result.value();
                auto coefficient = render(factorization.coefficient);
                if (!coefficient) return fail(coefficient.error());
                auto remaining = render(factorization.remaining_cofactor);
                if (!remaining) return fail(remaining.error());
                output = factorization.completeness == lmcas::algebra::FactorizationCompleteness::Complete ?
                    "factorization(complete," : "factorization(incomplete,";
                output += coefficient.value() + ',' + remaining.value();
                for (const auto &factor : factorization.factors) {
                    auto expression = render(factor.expression), multiplicity = render(factor.multiplicity);
                    if (!expression) return fail(expression.error());
                    if (!multiplicity) return fail(multiplicity.error());
                    output += ",factor(" + expression.value() + ',' + multiplicity.value() + ')';
                }
                output += ')';
                output = lmcas_cli::conditional(std::move(output), premises, context);
            }
        }
        if (unsupported) {
            auto expression = lmcas::display(value.value(), context);
            if (!expression) return fail(expression.error());
            output = "unevaluated(";
            if (precision) output += "approximate(";
            output += std::string(mode) + '(' + expression.value();
            for (const auto &variable : variables) {
                auto name = lmcas::display(variable, context);
                if (!name) return fail(name.error());
                output += ',' + name.value();
            }
            if (right) {
                auto target = lmcas::display(*right, context);
                if (!target) return fail(target.error());
                output += ',' + target.value();
            }
            if (root_domain) output += *root_domain == lmcas::solve::RootDomain::Real ? ",real" : ",complex";
            if (relation) output += ',' + std::string(relation_name);
            if (mode == "parametric_inequality") {
                output += ",parameters(";
                for (std::size_t i = 0; i < parameters.size(); ++i) {
                    auto name = lmcas::display(parameters[i], context);
                    if (!name) return fail(name.error());
                    if (i) output += ',';
                    output += name.value();
                }
                output += ')';
            }
            output += ')';
            if (precision) output += ',' + std::to_string(precision) + ')';
            output += ')';
        }
        std::cout << output << '\n';
        if (show_status)
            std::fprintf(stderr, "status=0x%04x steps=%zu\n",
                         static_cast<unsigned>(context.numeric_status()), context.steps_used());
        return std::cout ? 0 : 1;
    }
    std::optional<lmcas::semantics::Result> operation;
    bool unresolved = false;
    if (set_query || mode == "truth") {
        auto result = mode == "truth" ? lmcas::relations::truth(value.value(), context) :
            mode == "set_contains" ? lmcas::sets::contains(value.value(), *right, context) :
            mode == "set_subset" ? lmcas::sets::subset(value.value(), *right, context) :
            mode == "set_empty" ? lmcas::sets::is_empty(value.value(), context) :
            lmcas::sets::is_entire_line(value.value(), context);
        if (!result) return fail(result.error());
        const auto verdict = result.value().verdict();
        std::cout << (verdict == lmcas::semantics::Verdict::Proven ? "proven" :
            verdict == lmcas::semantics::Verdict::Disproven ? "disproven" : "undetermined") << '\n';
        if (show_status)
            std::fprintf(stderr, "status=0x%04x steps=%zu\n",
                         static_cast<unsigned>(context.numeric_status()), context.steps_used());
        return std::cout ? 0 : 1;
    }
    if (set_task) {
        auto result = mode == "set_normalize" ? lmcas::sets::normalize(value.value(), context) :
            mode == "set_complement" ? lmcas::sets::complement(value.value(), context) :
            mode == "set_union" ? lmcas::sets::unite(value.value(), *right, context) :
            mode == "set_intersection" ? lmcas::sets::intersect(value.value(), *right, context) :
            mode == "set_difference" ? lmcas::sets::difference(value.value(), *right, context) :
            lmcas::sets::symmetric_difference(value.value(), *right, context);
        if (!result) return fail(result.error());
        if (result.value()) value = std::move(*result.value());
        else unresolved = true;
    }
    if (matrix_task) {
        auto result = mode == "det" ? lmcas::linear_algebra::determinant(value.value(), context) :
            mode == "inv" ? lmcas::linear_algebra::inverse(value.value(), context) :
            mode == "rref" ? lmcas::linear_algebra::rref(value.value(), context) :
            mode == "nullspace" ? lmcas::linear_algebra::nullspace(value.value(), context) :
            mode == "eigenvalues" ? lmcas::linear_algebra::eigenvalues(value.value(), context) :
            mode == "matmul" ? lmcas::linear_algebra::multiply(value.value(), *right, context) :
            mode == "solve_left" ? lmcas::linear_algebra::solve_left(value.value(), *right, context) :
            lmcas::linear_algebra::solve_right(value.value(), *right, context);
        if (!result) return fail(result.error());
        if (result.value()) value = std::move(*result.value());
        else unresolved = true;
    }
    if (geometry_task) {
        auto result = mode == "dot" ? lmcas::geometry::dot(value.value(), *right, context) :
            mode == "cross" ? lmcas::geometry::cross(value.value(), *right, context) :
            mode == "project" ? lmcas::geometry::project(value.value(), *right, context) :
            mode == "scalar_project" ? lmcas::geometry::scalar_project(value.value(), *right, context) :
            lmcas::geometry::mixed(value.value(), *right, *third, context);
        if (!result) return fail(result.error());
        if (result.value()) {
            operation.emplace(std::move(*result.value()));
            value = operation->expression();
        } else unresolved = true;
    }
    if (differential_task) {
        if (mode == "implicit_differentiate" || mode == "inverse_derivative") {
            auto result = mode == "inverse_derivative" ?
                lmcas::calculus::inverse_derivative(value.value(), variables.front(), *right, context) :
                variables.size() == 2 && value.value().kind() != lmcas::ExpressionKind::Vector ?
                lmcas::calculus::implicit_differentiate(value.value(), variables[0], variables[1], context) :
                lmcas::calculus::implicit_differentiate(value.value(), variables[0],
                    std::vector<lmcas::Expression>(variables.begin() + 1, variables.end()), context);
            if (!result) return fail(result.error());
            if (result.value()) operation.emplace(std::move(*result.value()));
            else unresolved = true;
        } else {
            auto result = mode == "jacobian" ? lmcas::calculus::jacobian(value.value(), variables, context) :
                mode == "hessian" ? lmcas::calculus::hessian(value.value(), variables, context) :
                mode == "divergence" ? lmcas::calculus::divergence(value.value(), variables, context) :
                mode == "curl" ? lmcas::calculus::curl(value.value(), variables, context) :
                mode == "laplacian" ? lmcas::calculus::laplacian(value.value(), variables, context) :
                mode == "directional_derivative" ?
                    lmcas::calculus::directional_derivative(value.value(), variables, *right, order, context) :
                lmcas::calculus::total_differential(value.value(), variables, context);
            if (!result) return fail(result.error());
            operation.emplace(std::move(result).value());
        }
        if (operation) value = operation->expression();
    }
    if (mode == "limit") {
        auto result = lmcas::calculus::limit(value.value(), context);
        if (!result) return fail(result.error());
        if (std::holds_alternative<lmcas::calculus::LimitDoesNotExist>(result.value())) {
            std::cout << "does_not_exist\n";
            if (show_status)
                std::fprintf(stderr, "status=0x%04x steps=%zu\n",
                             static_cast<unsigned>(context.numeric_status()), context.steps_used());
            return std::cout ? 0 : 1;
        }
        operation.emplace(std::get<lmcas::semantics::Result>(std::move(result).value()));
        value = operation->expression();
    }
    if (mode == "integrate" || mode == "differentiate" || mode == "expand") {
        auto result = mode == "integrate" ? lmcas::calculus::integrate(value.value(), context) :
            mode == "differentiate" ? lmcas::calculus::differentiate(value.value(), context) :
            lmcas::algebra::expand(value.value(), context);
        if (!result) return fail(result.error());
        operation.emplace(std::move(result).value());
        value = operation->expression();
    }
    if (precision && !unresolved) {
        value = matrix_task || geometry_task ? lmcas::round_result(std::move(value).value(), precision, context) :
            lmcas::approximate(std::move(value).value(), precision, context);
        if (!value) return fail(value.error());
    }
    auto text = mode == "encode" ? lmcas::encode(value.value(), context)
                                  : lmcas::display(value.value(), context);
    if (!text) return fail(text.error());
    if (unresolved) {
        std::cout << "unevaluated(";
        if (precision) std::cout << "approximate(";
        std::cout << mode << '(';
    }
    if (operation && operation->kind() == lmcas::semantics::ResultKind::Conditional)
        std::cout << "conditional(";
    else if (operation && operation->kind() == lmcas::semantics::ResultKind::Unevaluated)
        std::cout << "unevaluated(";
    std::cout << text.value();
    if (unresolved) {
        for (const auto &variable : variables) {
            auto name = lmcas::display(variable, context);
            if (!name) return fail(name.error());
            std::cout << ',' << name.value();
        }
        if (right) {
            auto rhs = lmcas::display(*right, context);
            if (!rhs) return fail(rhs.error());
            std::cout << ',' << rhs.value();
        }
        if (third) {
            auto rhs = lmcas::display(*third, context);
            if (!rhs) return fail(rhs.error());
            std::cout << ',' << rhs.value();
        }
        std::cout << ')';
        if (precision) std::cout << ',' << precision << ')';
        std::cout << ')';
    }
    if (operation) {
        for (const auto &condition : operation->conditions()) {
            text.value().clear();
            lmcas_cli::condition(text.value(), condition, context);
            std::cout << ',' << text.value();
        }
        if (operation->kind() != lmcas::semantics::ResultKind::Value) std::cout << ')';
    }
    if (mode != "encode") std::cout << '\n';
    if (show_status)
        std::fprintf(stderr, "status=0x%04x steps=%zu\n",
                     static_cast<unsigned>(context.numeric_status()), context.steps_used());
    return std::cout ? 0 : 1;
} catch (const std::bad_alloc &) {
    return fail({lmcas::ErrorCode::AllocationFailure, "allocation failed"});
} catch (const std::length_error &) {
    return fail({lmcas::ErrorCode::ResourceLimit, "container size is not representable"});
}
