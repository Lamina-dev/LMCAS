#include "cli_help.hpp"

#include <iostream>

namespace lmcas_cli {
namespace {

struct Command {
    std::string_view name;
    std::string_view arguments;
    std::string_view precision;
    std::string_view detail = {};
    std::string_view options = {};
};

constexpr std::string_view exact = "";
constexpr std::string_view optional = " [--precision DIGITS]";
constexpr std::string_view required = " --precision DIGITS";
constexpr std::string_view coordinates = "Repeat --variable in coordinate order.";
constexpr std::string_view real_solutions =
    "Periodic families use integer parameters. Unresolved preimages retain the original predicate.";
constexpr std::string_view coefficients =
    "Use ascending coefficients. --order is the positive count to retain; omit it for an unknown tail.";
constexpr std::string_view line_plane =
    "LINE = matrix(2,3,point...,direction...); PLANE = vector(nx,ny,nz,constant).";
constexpr std::string_view curve =
    "FIELD --right PARAMETRIZATION --variable X --variable Y [--variable Z] --integration-domain DOMAIN";
constexpr std::string_view surface =
    "FIELD --right PARAMETRIZATION --variable X --variable Y --variable Z --integration-domain OUTER --integration-domain INNER";
constexpr std::string_view domains =
    "Use vector(variable,lower,upper) for each domain and vector(...) for parametrizations and vector fields.";
constexpr std::string_view theorem =
    "Use vector(variable,lower,upper) for each domain and vector(...) for parametrizations and vector fields.\n"
    "Computes the formula without checking topological hypotheses.";
constexpr std::string_view ode_coefficients = "List coefficients in descending derivative order.";
constexpr std::string_view ode_linear =
    "COEFFICIENT_VECTOR --right FORCING --variable X [--initial-time TIME --initial-state VECTOR]";
constexpr std::string_view ode_initial =
    "Optional initial data: --initial-time TIME --initial-state VECTOR. The default domain is real.";
constexpr std::string_view ode_pair = "M --right N --variable X --variable Y [--domain real|complex]";
constexpr std::string_view ode_rhs = "RHS --variable X --variable Y [--domain real|complex]";
constexpr std::string_view root_controls =
    "CONTROLS: --ftol F --step-atol A --step-rtol R --min-derivative D --max-iterations COUNT";
constexpr std::string_view optimization =
    "Repeat --variable once per initial component.\n"
    "CONTROLS: --absolute-tolerance A --relative-tolerance R --max-iterations COUNT";
constexpr std::string_view jumps = "Optional stream offsets: --jump COUNT and --long-jump COUNT.";
constexpr std::string_view elementwise = "LEFT --right RIGHT --operation add|subtract|multiply|divide|power";
constexpr std::string_view reduction = "TENSOR [--axis N | --axes VECTOR] [--keepdims true|false]";
constexpr std::string_view determinant =
    "det is a command, not a constructor. Use lmcas_cli det 'matrix(2,2,1,2,3,4)', not eval 'det(...)'.";
constexpr std::string_view tensor_input =
    "Use tensor(vector(2,2,3),1,2,3,4,5,6,7,8,9,10,11,12) in an expression.\n"
    "tensor_from_flat is a command. Pipe its output to another command with '-' as input:\n"
    "  lmcas_cli tensor_from_flat 'vector(1,2,3,4,5,6,7,8,9,10,11,12)' --shape 'vector(2,2,3)' |";
constexpr std::string_view sparse_input =
    "Use dense input [--epsilon VALUE] or a three-column triplet matrix with --rows N --columns N.";
constexpr std::string_view iterative = "MATRIX --right VECTOR --method cg|bicgstab|gmres|minres|lsqr|lsmr";
constexpr std::string_view iterative_options =
    "Options: --absolute-tolerance A --relative-tolerance R --maximum-iterations N --restart N\n"
    "         --preconditioner none|jacobi|ilu0|ilut --drop-tolerance T --maximum-fill N --initial VECTOR";

constexpr Command commands[] = {
    {"eval", "EXPR", optional,
     "--precision applies approximate(EXPR,DIGITS) with final rounding.\n"
     "For final rounding use evalf(EXPR,DIGITS) or evalf(EXPR,DIGITS,mode=\"final\").\n"
     "For stepwise rounding use evalf(EXPR,DIGITS,mode=\"step\"). For example:\n"
     "  lmcas_cli eval 'evalf(zeta(100),45,mode=\"step\")'", determinant},
    {"simplify", "EXPR", optional, "Simplify while preserving any conditions on the result."},
    {"expand", "EXPR", optional},
    {"factor", "EXPR [VAR ...]", exact, "Factor exactly. List variables in the desired order."},
    {"diff", "EXPR VAR [--at POINT] [--domain real|complex]", optional,
     "Differentiate with respect to VAR (real by default). Use --at to evaluate at a point."},
    {"integrate", "EXPR VAR [LOWER UPPER]", optional,
     "Supply both bounds for a definite integral. Without bounds: [--at POINT] [--domain real|complex]."},
    {"limit", "EXPR VAR POINT [--side left|right|both] [--domain real|complex]", optional,
     "The default is a two-sided real limit."},
    {"solve", "EXPR VAR [--domain real|complex]", optional,
     "Solve an equation or set EXPR equal to zero. The default domain is real. Use roots for multiplicities."},
    {"roots", "EXPR VAR [--domain real|complex]", optional,
     "Find polynomial roots with multiplicities. The default domain is real."},
    {"truth", "PREDICATE", exact},
    {"unit_factor", "FROM_UNIT --right TO_UNIT", optional},
    {"encode", "EXPR", optional, "Write the encoded graph to standard output."},
    {"decode", "GRAPH", optional, "Read an encoded graph, for example: lmcas_cli decode -"},

    {"inequality", "EXPR --variable X --relation gt|ge|lt|le", optional, "Compare EXPR with zero."},
    {"parametric_inequality", "EXPR --variable X --relation gt|ge|lt|le [--parameter NAME ...]", optional,
     "Compare EXPR with zero. Repeat --parameter for each parameter."},
    {"factor_transcendental", "EXPR --variable X", exact, real_solutions},
    {"substitution_polynomial", "EXPR --variable X", exact, real_solutions},
    {"polynomial_system", "EQUATION_VECTOR --variable X ... --domain real|complex", exact,
     "Set each vector entry equal to zero. Results include finite solutions, solution components or no_solutions."},
    {"set_normalize", "SET", optional},
    {"set_union", "SET --right SET", optional},
    {"set_intersection", "SET --right SET", optional},
    {"set_difference", "SET --right SET", optional},
    {"set_symmetric_difference", "SET --right SET", optional},
    {"set_complement", "SET", optional},
    {"set_contains", "SET --right ELEMENT", exact},
    {"set_subset", "SET --right SET", exact},
    {"set_empty", "SET", exact},
    {"set_entire_line", "SET", exact},

    {"continuity_at", "EXPR --variable X --right POINT", exact},
    {"asymptotes", "EXPR --variable X", optional},
    {"preimages", "EXPR --right TARGET --variable X --domain real|complex", optional},
    {"inverse_derivative", "EXPR --right TARGET --variable X", optional, "Requires a unique real preimage."},
    {"implicit_differentiate", "EXPR_OR_VECTOR --variable X --variable Y ...", optional,
     "Give the independent variable first, then the dependent variables."},
    {"total_differential", "EXPR [--variable X ...]", optional, coordinates},
    {"jacobian", "VECTOR --variable X ...", optional, coordinates},
    {"hessian", "EXPR --variable X ...", optional, coordinates},
    {"divergence", "VECTOR --variable X ...", optional, coordinates},
    {"curl", "VECTOR --variable X ...", optional, coordinates},
    {"laplacian", "EXPR --variable X ...", optional, coordinates},
    {"directional_derivative", "EXPR --right DIRECTION --variable X ... [--order N]", optional,
     "Repeat --variable in coordinate order. The order must be positive and defaults to 1."},
    {"find_extrema", "EXPR --variable X ...", exact,
     "Lists coordinates, real family parameters and classification. An empty result differs from unevaluated."},
    {"lagrange_candidates", "OBJECTIVE --right CONSTRAINT_VECTOR --variable X ...", exact,
     "Set each constraint equal to zero. An empty result differs from unevaluated."},
    {"inflection_candidates", "EXPR --variable X", exact, "List regular zeros of the second derivative."},
    {"inflection_points", "EXPR --variable X", exact, "Require a change in concavity."},
    {"curvature", "EXPR --variable X", optional},
    {"curvature_parametric", "X_OF_T --right Y_OF_T --variable T", optional},
    {"arc_length", "EXPR --integration-domain 'vector(X,LOWER,UPPER)'", optional},
    {"volume_of_revolution", "EXPR --integration-domain 'vector(X,LOWER,UPPER)'", optional},
    {"surface_area_of_revolution", "EXPR --integration-domain 'vector(X,LOWER,UPPER)' --axis independent|dependent", optional},
    {"integrate_multiple", "EXPR [--integration-domain 'vector(X,LOWER,UPPER)' ...]", optional,
     "Repeat --integration-domain from innermost to outermost."},
    {"curve_integral_scalar", curve, optional, domains},
    {"curve_integral_vector", curve, optional, domains},
    {"surface_integral_scalar", surface, optional, domains},
    {"surface_integral_vector", surface, optional, domains},
    {"stokes_theorem", surface, optional, theorem},
    {"greens_theorem", "FIELD --variable X --variable Y --integration-domain OUTER --integration-domain INNER", optional, theorem},
    {"greens_theorem_area", "PARAMETRIZATION --integration-domain 'vector(T,LOWER,UPPER)'", optional, theorem},
    {"divergence_theorem", "FIELD --variable X --variable Y --variable Z --integration-domain OUTER "
     "--integration-domain MIDDLE --integration-domain INNER", optional, theorem,
     "List domains in coordinate order."},

    {"series", "EXPR VAR ORDER", exact, "Expand at 0 from the right. ORDER is nonnegative."},
    {"asymptotic_series", "EXPR VAR ORDER", exact,
     "Expand at positive infinity. ORDER is nonnegative.\n"
     "  lmcas_cli asymptotic_series 'exp(exp(-1/x))' x 5\n"
     "Read the nested products in 1/x as a polynomial through degree 5, with remainder O((1/x)^6)."},
    {"differentiate_series", "EXPR VAR ORDER", exact, "Differentiate before truncating at 0+. ORDER is nonnegative."},
    {"integrate_series", "EXPR VAR ORDER", exact, "Integrate at 0+ up to an additive constant. ORDER is nonnegative."},
    {"inverse_series", "EXPR VAR ORDER", exact, "Revert a series vanishing at zero. ORDER is nonnegative."},
    {"puiseux", "EXPR X Y CENTER ORDER", exact,
     "Expand branches of the polynomial EXPR = 0 in Y as X approaches CENTER from the right. ORDER is nonnegative."},
    {"laurent_series", "EXPR VAR CENTER NEGATIVE_ORDER ORDER", exact, "Both orders are nonnegative."},
    {"series_coefficient", "EXPR VAR INDEX", exact,
     "Extract the coefficient of VAR^INDEX at zero. Integer indices may be signed; symbolic indices are nonnegative."},
    {"compare_scales", "LEFT RIGHT VAR", exact,
     "Compare magnitudes at 0+: -1 for smaller order of magnitude, 0 for equal, 1 for larger."},
    {"sum", "SCOPED_EXPRESSION", exact},
    {"product", "SCOPED_EXPRESSION", exact},
    {"add_series", "COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR", exact},
    {"multiply_series", "COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR [--order N]", exact, coefficients},
    {"compose_series", "COEFFICIENT_VECTOR --right COEFFICIENT_VECTOR [--order N]", exact, coefficients},
    {"revert_series", "COEFFICIENT_VECTOR [--order N]", exact, coefficients},
    {"convergence_radius", "TERM_OR_COMPLETE_COEFFICIENT_VECTOR --variable INDEX", exact},
    {"convergence_test", "TERM --variable INDEX", exact},
    {"lim_sup", "TERM --variable INDEX", exact},
    {"lim_inf", "TERM --variable INDEX", exact},
    {"laplace", "EXPR --variable INPUT --variable OUTPUT", exact},
    {"inverse_laplace", "EXPR --variable INPUT --variable OUTPUT", exact},
    {"fourier", "EXPR --variable INPUT --variable OUTPUT", exact},
    {"inverse_fourier", "EXPR --variable INPUT --variable OUTPUT", exact},
    {"z_transform", "EXPR --variable INPUT --variable OUTPUT", exact},
    {"convolve", "EXPR --right EXPR --variable X", exact},
    {"fourier_series", "EXPR --variable X --right PERIOD --order HARMONICS", exact},
    {"intersection_multiplicity", "'vector(F,G)' --variable X --variable Y --right 'vector(X0,Y0)'", exact},

    {"real_part", "EXPR", optional},
    {"imag_part", "EXPR", optional},
    {"conjugate", "EXPR", optional},
    {"modulus", "EXPR", optional},
    {"argument", "EXPR", optional},
    {"complex_add", "LEFT --right RIGHT", optional},
    {"complex_subtract", "LEFT --right RIGHT", optional},
    {"complex_multiply", "LEFT --right RIGHT", optional},
    {"complex_divide", "LEFT --right RIGHT", optional},
    {"polar_form", "MODULUS --right ARGUMENT", optional},
    {"nth_roots", "EXPR --order N", optional},
    {"quadratic_roots", "A --right B --third C", optional},
    {"circle_locus", "CENTER --right RADIUS --variable Z", optional},
    {"perpendicular_bisector_locus", "POINT --right POINT --variable Z", optional},
    {"residue", "EXPR --right CENTER --variable Z", optional},
    {"cauchy_integral", "EXPR --right CENTER --variable Z --order N", optional},
    {"is_analytic", "EXPR --variable Z", exact},

    {"dot", "VECTOR --right VECTOR", optional},
    {"cross", "VECTOR --right VECTOR", optional},
    {"project", "VECTOR --right VECTOR", optional},
    {"scalar_project", "VECTOR --right VECTOR", optional},
    {"mixed", "VECTOR --right VECTOR --third VECTOR", optional},
    {"angle", "VECTOR --right VECTOR", optional},
    {"line_from_points", "POINT --right POINT", optional, line_plane},
    {"plane_from_points", "POINT --right POINT --third POINT", optional, line_plane},
    {"line_plane_intersection", "LINE --right PLANE", optional, line_plane},
    {"point_plane_distance", "POINT --right PLANE", optional, line_plane},
    {"skew_lines_distance", "LINE --right LINE", optional, line_plane},
    {"dihedral_angle", "PLANE --right PLANE", optional, line_plane},
    {"lie_derivative", "EXPR --right FIELD --variable X ... --order N", optional, coordinates},
    {"exterior_derivative", "COEFFICIENTS --variable X ... --order DEGREE", optional, coordinates},
    {"surface_normal", "EXPR --right POINT --variable X --variable Y --variable Z", optional},
    {"tangent_plane", "EXPR --right POINT --variable X --variable Y --variable Z", optional},

    {"ode_constant_coefficients", ode_linear, exact, ode_coefficients},
    {"ode_euler", ode_linear, exact, ode_coefficients},
    {"ode_linear", ode_linear, exact, ode_coefficients},
    {"ode_laplace", "COEFFICIENT_VECTOR --right FORCING --variable T --variable S --initial-time 0 --initial-state VECTOR",
     exact, ode_coefficients},
    {"ode_system", "MATRIX --variable T [--initial-time TIME --initial-state VECTOR]", exact},
    {"ode_reduce", "RHS --variable X --variable Y --variable VELOCITY [--initial-time TIME --initial-state VECTOR]", exact},
    {"ode_curve", ode_pair, exact, ode_initial},
    {"ode_linear_first_order", "P --right Q --variable X [--domain real|complex]", exact, ode_initial},
    {"ode_variation", "Y1 --right Y2 --third FORCING --variable X [--domain real|complex]", exact, ode_initial},
    {"ode_separable", ode_rhs, exact, ode_initial},
    {"ode_homogeneous", ode_rhs, exact, ode_initial},
    {"ode_bernoulli", "P --right Q --variable X --variable Y --exponent INT64 [--domain real|complex]", exact,
     ode_initial, "The exponent cannot be 0 or 1."},
    {"ode_exact", ode_pair, exact, ode_initial},
    {"ode_integrating_factor", ode_pair, exact, "The default domain is real."},
    {"ode_classify_first_order", ode_rhs, exact, "The default domain is real."},
    {"ode_recognize_first_order", "RHS --strategy separable|linear|homogeneous|bernoulli --variable X --variable Y "
     "[--domain real|complex]", exact, "The default domain is real."},
    {"ode_recognize_exact", ode_pair, exact, "The default domain is real."},
    {"ode_classify_higher_order", "COEFFICIENT_VECTOR --variable X", exact, ode_coefficients},
    {"ode_recognize_higher_order", "COEFFICIENT_VECTOR --strategy constant|euler --variable X", exact, ode_coefficients},
    {"ode_ivp", "RHS_VECTOR --variable T --variable Y ... --method NAME CONTROLS", required,
     "Methods: euler, rk4, cash_karp, implicit_euler, trapezoidal, sdirk4, grk4t.\n"
     "CONTROLS: --initial-time TIME --initial-state VECTOR --times VECTOR --step STEP\n"
     "          --atol A --rtol R --max-steps COUNT --max-newton COUNT\n"
     "Options: --min-step STEP (0), --max-step STEP (unbounded), --safety VALUE (0.9).\n"
     "Use vector(...) and distinct variables in time, then state order."},

    {"quadrature", "EXPR --variable X --method NAME --max-evaluations COUNT CONTROLS", required,
     "Use --lower A --upper B except for hermite and laguerre. Method controls:\n"
     "  trapezoid, simpson: --panels COUNT\n"
     "  legendre, hermite, laguerre: --order COUNT\n"
     "  adaptive_simpson, gauss_kronrod: --atol A --rtol R --max-depth COUNT\n"
     "  romberg, tanh_sinh: --atol A --rtol R --max-levels COUNT\n"
     "Stops retain completed estimates. Numerical error estimates are not certified bounds."},
    {"numeric_root", "EXPR --variable X --method bisection|newton|secant CONTROLS", required, root_controls,
     "  bisection: --lower A --upper B\n"
     "  newton: --initial X [--lower A --upper B] (--derivative EXPR | --derivative-step H)\n"
     "  secant: --initial X --second-initial Y\n"
     "Stops retain completed estimates."},
    {"numeric_roots", "EXPR --variable X CONTROLS [--initial X] [--max-roots N] [--derivative-step H]", required,
     root_controls, "Distinguishes complete polynomial roots from a local Newton attempt."},
    {"isolate_roots", "EXPR --variable X --lower A --upper B --min-width W --max-depth N [--max-intervals N]", required,
     "Isolate real roots in a bounded interval. Unresolved intervals remain in the result."},
    {"search_roots", "EXPR --variable X --lower A --upper B --min-width W --max-depth N CONTROLS", required,
     root_controls, "Options: --max-intervals N --max-roots N --derivative-step H. Search caps retain unresolved intervals."},
    {"fft", "VECTOR [--algorithm auto|radix4]", required},
    {"inverse_fft", "VECTOR [--algorithm auto|radix4]", required},
    {"fft_pad", "VECTOR", required},
    {"interpolate", "VALUES --nodes VECTOR --query VECTOR --method linear|lagrange|spline|pchip|akima", required,
     "Spline: [--boundary natural|clamped|not_a_knot|periodic].\n"
     "Clamped: --derivative-left L --derivative-right R. Periodic: --periodic-tolerance T.\n"
     "Akima: --akima-tolerance T."},
    {"interpolate_grid", "MATRIX --x-nodes VECTOR --y-nodes VECTOR --query-x VECTOR --query-y VECTOR "
     "--method bilinear|bicubic", required},
    {"newton_system", "VECTOR --variable X ... --initial VECTOR CONTROLS [--jacobian MATRIX]", required, optimization},
    {"broyden", "VECTOR --variable X ... --initial VECTOR CONTROLS", required, optimization},
    {"levenberg_marquardt", "VECTOR --variable X ... --initial VECTOR CONTROLS --max-trials N --damping D", required,
     optimization, "For m residuals in n variables: [--jacobian MATRIX(m,n)] [--lower VECTOR] [--upper VECTOR]."},
    {"lbfgs", "SCALAR --variable X ... --initial VECTOR --gradient VECTOR CONTROLS --max-trials N --history N",
     required, optimization},
    {"gradient_descent", "SCALAR --variable X ... --initial VECTOR --gradient VECTOR CONTROLS --max-trials N",
     required, optimization},

    {"statistics", "VECTOR --method NAME [--paired VECTOR] [--probability P]", required,
     "Methods: mean, median, quantile (--probability P), variance_population, variance_sample,\n"
     "stddev_population, stddev_sample. For --paired: covariance_population, covariance_sample,\n"
     "correlation_population, correlation_sample."},
    {"statistics_matrix", "MATRIX --method NAME", required,
     "Methods: column_mean, covariance_population, covariance_sample, correlation_population, correlation_sample."},
    {"histogram", "VECTOR --bins COUNT", required},
    {"distribution", "PARAMETERS_VECTOR --family NAME --operation density|cdf|quantile", required,
     "Continuous (normal, student_t, chi_squared, f, gamma, beta): --argument VALUE.\n"
     "Discrete (binomial, poisson): --count N. Binomial also needs --trials N.\n"
     "CDF and quantile require --max-iterations COUNT."},
    {"random", "PARAMETERS_VECTOR --family NAME --seed UNSIGNED [--trials COUNT]", required, jumps,
     "Families: uniform, normal, exponential, gamma, beta, chi_squared, student_t, f, poisson,\n"
     "binomial (requires --trials COUNT)."},
    {"random_vector", "'vector(LOWER,UPPER)' --count COUNT --seed UNSIGNED", required, jumps},
    {"random_words", "'vector()' --count COUNT --seed UNSIGNED", exact, jumps},
    {"random_integer", "'vector()' --lower INT --upper INT --seed UNSIGNED", exact, jumps},
    {"random_shuffle", "VECTOR --seed UNSIGNED", exact, jumps},
    {"random_choice", "VECTOR --seed UNSIGNED", exact, jumps},

    {"det", "MATRIX", optional, determinant},
    {"inv", "MATRIX", optional},
    {"rank", "MATRIX", optional},
    {"rref", "MATRIX", optional},
    {"nullspace", "MATRIX", optional},
    {"matmul", "MATRIX --right MATRIX", optional},
    {"solve_left", "MATRIX --right RHS", optional},
    {"solve_right", "MATRIX --right RHS", optional},
    {"eigenvalues", "MATRIX", optional},
    {"eigenvectors", "MATRIX", optional},
    {"jordan", "MATRIX", optional},
    {"identity", "SIZE", optional},
    {"diagonal", "VECTOR", optional},
    {"adjoint", "MATRIX", optional},
    {"matrix_power", "MATRIX --exponent INTEGER", optional},
    {"elementwise", elementwise, optional},
    {"solve_triangular", "MATRIX --right RHS --upper true|false --unit true|false", optional},
    {"least_squares", "MATRIX --right RHS", optional},
    {"cholesky_solve", "LOWER --right RHS", optional},
    {"lu_solve", "UPPER --lower LOWER --permutation MATRIX --right RHS", optional},
    {"qr_solve", "UPPER --orthogonal MATRIX --right RHS", optional},
    {"svd_numeric", "MATRIX --max-iterations COUNT", required},
    {"eigen_numeric", "MATRIX --method symmetric|general --vectors true|false --max-iterations COUNT", required},
    {"pinv_numeric", "MATRIX --tolerance T --max-iterations COUNT", required},
    {"effective_rank", "MATRIX --tolerance T --max-iterations COUNT", required},

    {"tensor_from_flat", "VECTOR --shape VECTOR", optional, tensor_input,
     "    lmcas_cli tensor_norm -"},
    {"tensor_shape", "TENSOR", optional},
    {"tensor_elements", "TENSOR", optional},
    {"tensor_at", "TENSOR --indices VECTOR", optional},
    {"tensor_reshape", "TENSOR --shape VECTOR", optional},
    {"tensor_permute", "TENSOR --axes VECTOR", optional},
    {"tensor_slice", "TENSOR --begin VECTOR --end VECTOR", optional},
    {"tensor_contract", "LEFT --right RIGHT --left-axes VECTOR --right-axes VECTOR", optional},
    {"tensor_mode_product", "TENSOR --right MATRIX --axis INTEGER", optional},
    {"tensor_elementwise", elementwise, optional},
    {"tensor_scale", "TENSOR --right SCALAR", optional},
    {"tensor_sum_axis", "TENSOR (--axis N | --axes VECTOR) [--keepdims true|false]", optional, tensor_input,
     "    lmcas_cli tensor_sum_axis - --axes 'vector(0,2)' --keepdims false\n"
     "Axes are zero-based. Use either --axis or --axes, not both."},
    {"tensor_norm", reduction, optional, tensor_input, "    lmcas_cli tensor_norm -"},
    {"tensor_sum", reduction, optional},
    {"tensor_minimum", reduction, optional},
    {"tensor_maximum", reduction, optional},

    {"sparse_from_dense", "MATRIX [--epsilon VALUE]", optional},
    {"sparse_from_triplets", "TRIPLETS --rows N --columns N", optional, "Use a three-column matrix of row, column, value."},
    {"sparse_to_dense", "MATRIX", optional, sparse_input},
    {"sparse_diagonal", "MATRIX", optional, sparse_input},
    {"sparse_element", "MATRIX --row N --column N", optional, sparse_input},
    {"sparse_transpose", "MATRIX", optional, sparse_input},
    {"sparse_norm", "MATRIX", optional, sparse_input},
    {"sparse_scale", "MATRIX --scalar VALUE", optional, sparse_input},
    {"sparse_add", "MATRIX --right MATRIX", optional, sparse_input},
    {"sparse_subtract", "MATRIX --right MATRIX", optional, sparse_input},
    {"sparse_product", "MATRIX --right MATRIX", optional, sparse_input},
    {"sparse_multiply", "MATRIX --right VECTOR_OR_MATRIX", optional, sparse_input},
    {"sparse_solve", "MATRIX --right VECTOR_OR_MATRIX --method lu|cholesky|qr", optional, sparse_input},
    {"sparse_lu", "MATRIX", optional, sparse_input},
    {"sparse_qr", "MATRIX", optional, sparse_input},
    {"sparse_rank", "MATRIX", optional, sparse_input},
    {"sparse_stored_count", "MATRIX", optional, sparse_input},
    {"sparse_nonzero_count", "MATRIX", optional, sparse_input},
    {"sparse_svd", "MATRIX --maximum-sweeps N", required, sparse_input},
    {"sparse_diagnostics", "MATRIX --maximum-sweeps N --tolerance T", required, sparse_input},
    {"sparse_same_structure", "MATRIX --right MATRIX", optional, sparse_input},
    {"sparse_hash", "MATRIX", optional, sparse_input},
    {"sparse_iterative", iterative, required, sparse_input, iterative_options},
    {"sparse_operator", iterative, required, sparse_input, iterative_options},
};

const Command *command(std::string_view mode) {
    for (const auto &entry : commands)
        if (entry.name == mode) return &entry;
    return nullptr;
}

constexpr std::string_view overview = "usage: lmcas_cli COMMAND [ARGUMENTS] [OPTIONS]\n";
constexpr std::string_view common = "Use '-' for the first input to read stdin. --status writes numeric status to stderr.\n";

void syntax(std::ostream &out, const Command &entry) {
    out << entry.name << ' ' << entry.arguments << entry.precision;
}

} // namespace

bool known_command(std::string_view mode) {
    return command(mode) != nullptr;
}

int help(std::string_view mode) {
    if (mode.empty()) {
        std::cout << overview <<
            "\nExamples:\n"
            "  lmcas_cli eval 'sqrt(2)' --precision 30\n"
            "  lmcas_cli simplify 'x/x'\n"
            "  lmcas_cli factor 'x^2-1' x\n"
            "  lmcas_cli diff 'sin(x)' x\n"
            "  lmcas_cli integrate 'x^2' x 0 1\n"
            "  lmcas_cli limit 'sin(x)/x' x 0\n"
            "  lmcas_cli solve 'x^2-1' x\n"
            "  lmcas_cli series 'exp(x)' x 4\n"
            "  lmcas_cli det 'matrix(2,2,1,2,3,4)'\n\n"
            "Pass commands such as det and tensor_norm before the input. Use constructors such as\n"
            "matrix(...) and tensor(vector(...),...) inside expressions. See 'lmcas_cli help tensor_from_flat'.\n"
            << common <<
            "Use 'lmcas_cli help COMMAND' or 'lmcas_cli COMMAND --help' for details.\n"
            "Use 'lmcas_cli help all' to list every command.\n";
    } else if (mode == "all") {
        std::cout << overview << common << "Use 'lmcas_cli help COMMAND' for options and controls.\n\n";
        for (const auto &entry : commands) {
            std::cout << "  ";
            syntax(std::cout, entry);
            std::cout << '\n';
        }
    } else {
        const auto *entry = command(mode);
        if (!entry) return usage(mode);
        std::cout << "usage: lmcas_cli ";
        syntax(std::cout, *entry);
        std::cout << " [--status]\n";
        if (!entry->detail.empty()) std::cout << entry->detail << '\n';
        if (!entry->options.empty()) std::cout << entry->options << '\n';
        if (entry->precision != exact) std::cout << "DIGITS is a positive count of significant decimal digits.\n";
        std::cout << common;
    }
    return 0;
}

int usage(std::string_view mode, std::string_view detail, std::string_view token) {
    const auto *entry = command(mode);
    if (detail.empty()) detail = entry ? "invalid arguments" : mode.empty() ? "missing command" : "unknown command";
    if (!entry && token.empty()) token = mode;
    std::cerr << "error: " << detail;
    if (!token.empty()) std::cerr << ": " << token;
    std::cerr << '\n';
    if (entry) {
        std::cerr << "usage: lmcas_cli ";
        syntax(std::cerr, *entry);
        std::cerr << " [--status]\nTry 'lmcas_cli help " << mode << "'.\n";
    } else {
        std::cerr << overview << "Try 'lmcas_cli --help' or 'lmcas_cli help all'.\n";
    }
    return 2;
}

} // namespace lmcas_cli
