#include "cli_numeric.hpp"
#include "cli_common.hpp"

#include <charconv>

namespace lmcas_cli {
namespace {
using namespace lmcas;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
bool set(std::optional<std::string_view> &field, std::string_view value) {
    if (field) return false;
    field = value;
    return true;
}
bool set(std::optional<std::size_t> &field, std::string_view text) {
    if (field) return false;
    std::size_t value;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size()) return false;
    field = value;
    return true;
}
template<class T>
const T &required(const std::optional<T> &value, const char *name) {
    if (!value) throw Failure{ErrorCode::InvalidArgument, name};
    return *value;
}
Expression parsed(const std::optional<std::string_view> &value, const char *name, Context &context) {
    return take(parse(required(value, name), context));
}
std::optional<Expression> parsed(const std::optional<std::string_view> &value, Context &context) {
    if (value) return take(parse(*value, context));
    return std::nullopt;
}
numeric::QuadratureMethod quadrature_method(std::string_view name) {
    using M = numeric::QuadratureMethod;
    if (name == "trapezoid") return M::Trapezoid;
    if (name == "simpson") return M::Simpson;
    if (name == "legendre") return M::Legendre;
    if (name == "adaptive_simpson") return M::AdaptiveSimpson;
    if (name == "gauss_kronrod") return M::GaussKronrod;
    if (name == "romberg") return M::Romberg;
    if (name == "tanh_sinh") return M::TanhSinh;
    if (name == "hermite") return M::Hermite;
    if (name == "laguerre") return M::Laguerre;
    throw Failure{ErrorCode::InvalidArgument, "unknown quadrature method"};
}
numeric::RootMethod root_method(std::string_view name) {
    using M = numeric::RootMethod;
    if (name == "bisection") return M::Bisection;
    if (name == "newton") return M::Newton;
    if (name == "secant") return M::Secant;
    throw Failure{ErrorCode::InvalidArgument, "unknown root method"};
}
const char *stop(numeric::QuadratureStop value) {
    using S = numeric::QuadratureStop;
    switch (value) {
    case S::Complete: return "complete";
    case S::EvaluationLimit: return "evaluation_limit";
    case S::DepthLimit: return "depth_limit";
    case S::LevelLimit: return "level_limit";
    case S::RoundoffLimit: return "roundoff_limit";
    }
    throw Failure{ErrorCode::InternalInvariant, "unknown quadrature stop"};
}
const char *stop(numeric::RootStop value) {
    using S = numeric::RootStop;
    switch (value) {
    case S::ResidualTolerance: return "residual_tolerance";
    case S::BracketTolerance: return "bracket_tolerance";
    case S::StepTolerance: return "step_tolerance";
    case S::IterationLimit: return "iteration_limit";
    case S::DerivativeLimit: return "derivative_limit";
    case S::SecantLimit: return "secant_limit";
    case S::RoundoffLimit: return "roundoff_limit";
    case S::StepSizeLimit: return "step_size_limit";
    case S::Stagnation: return "stagnation";
    }
    throw Failure{ErrorCode::InternalInvariant, "unknown root stop"};
}
std::string render(const numeric::QuadratureEstimate &value, Context &context) {
    std::string result = std::string("quadrature(") + stop(value.stop);
    result += ",value=" + (value.value ? display_value(*value.value, context) : "none");
    result += ",error=" + (value.absolute_error ? display_value(*value.absolute_error, context) : "none");
    return result + ",evaluations=" + std::to_string(value.evaluations) +
        ",refinements=" + std::to_string(value.refinements) +
        ",error_kind=" + (!value.absolute_error ? "none" : value.evaluations ? "estimated" : "exact") + ')';
}
std::string render(const numeric::RootEstimate &value, Context &context) {
    std::string result = std::string("numeric_root(") + stop(value.stop);
    if (value.point) {
        result += ",value=" + display_value(value.point->value, context);
        result += ",function_value=" + display_value(value.point->function_value, context);
        result += ",residual=" + display_value(value.point->absolute_residual, context);
    } else result += ",point=none";
    return result + ",iterations=" + std::to_string(value.iterations) +
        ",evaluations=" + std::to_string(value.function_evaluations) +
        ",derivative_evaluations=" + std::to_string(value.derivative_evaluations) +
        ",converged=" + (value.converged() ? "true" : "false") + ')';
}
numeric::RootControls controls(const NumericOptions &options, Context &context) {
    return {parsed(options.residual_tolerance, "--ftol", context),
        parsed(options.step_absolute_tolerance, "--step-atol", context),
        parsed(options.step_relative_tolerance, "--step-rtol", context),
        parsed(options.minimum_derivative, "--min-derivative", context),
        parsed(options.derivative_step, context), required(options.maximum_iterations, "--max-iterations")};
}
std::string interval(const numeric::RootInterval &value, Context &context) {
    return std::string("interval(") + display_value(value.lower, context) + ',' +
        display_value(value.upper, context) + (value.unique ? ",unique)" : ",unresolved)");
}
} // namespace

bool numeric_option(NumericOptions &o, std::string_view mode, std::string_view option, std::string_view value) {
    const bool quadrature = mode == "quadrature";
    if (option == "--method") return (quadrature || mode == "numeric_root") && set(o.method, value);
    if (option == "--lower") return mode != "numeric_roots" && set(o.lower, value);
    if (option == "--upper") return mode != "numeric_roots" && set(o.upper, value);
    if (mode == "isolate_roots" || mode == "search_roots") {
        if (option == "--min-width") return set(o.minimum_width, value);
        if (option == "--max-depth") return set(o.maximum_depth, value);
        if (option == "--max-intervals") return set(o.maximum_intervals, value);
        if (mode == "isolate_roots") return false;
    }
    if (quadrature) {
        if (option == "--panels") return set(o.panels, value);
        if (option == "--order") return set(o.order, value);
        if (option == "--atol") return set(o.absolute_tolerance, value);
        if (option == "--rtol") return set(o.relative_tolerance, value);
        if (option == "--max-depth") return set(o.maximum_depth, value);
        if (option == "--max-levels") return set(o.maximum_levels, value);
        if (option == "--max-evaluations") return set(o.maximum_evaluations, value);
    } else {
        if (option == "--initial") return mode != "search_roots" && set(o.initial, value);
        if (option == "--second-initial") return mode == "numeric_root" && set(o.second_initial, value);
        if (option == "--derivative") return mode == "numeric_root" && set(o.derivative, value);
        if (option == "--ftol") return set(o.residual_tolerance, value);
        if (option == "--step-atol") return set(o.step_absolute_tolerance, value);
        if (option == "--step-rtol") return set(o.step_relative_tolerance, value);
        if (option == "--min-derivative") return set(o.minimum_derivative, value);
        if (option == "--derivative-step") return set(o.derivative_step, value);
        if (option == "--max-iterations") return set(o.maximum_iterations, value);
        if (option == "--max-roots") return (mode == "numeric_roots" || mode == "search_roots") && set(o.maximum_roots, value);
    }
    return false;
}

Outcome<std::string> numeric_command(std::string_view mode, const Expression &input,
    const Expression &variable, const NumericOptions &options, std::int64_t precision, Context &context) try {
    if (mode == "quadrature") {
        const auto method = quadrature_method(required(options.method, "--method"));
        const bool fixed = method == numeric::QuadratureMethod::Trapezoid || method == numeric::QuadratureMethod::Simpson;
        const bool gaussian = method == numeric::QuadratureMethod::Legendre ||
            method == numeric::QuadratureMethod::Hermite || method == numeric::QuadratureMethod::Laguerre;
        const bool adaptive = !fixed && !gaussian;
        const bool depth = method == numeric::QuadratureMethod::AdaptiveSimpson ||
            method == numeric::QuadratureMethod::GaussKronrod;
        const bool weighted = method == numeric::QuadratureMethod::Hermite || method == numeric::QuadratureMethod::Laguerre;
        numeric::QuadratureControls selected{
            fixed ? required(options.panels, "--panels") : 0,
            gaussian ? required(options.order, "--order") : 0,
            adaptive ? std::optional<Expression>(parsed(options.absolute_tolerance, "--atol", context)) : std::nullopt,
            adaptive ? std::optional<Expression>(parsed(options.relative_tolerance, "--rtol", context)) : std::nullopt,
            depth ? required(options.maximum_depth, "--max-depth") : 0,
            adaptive && !depth ? required(options.maximum_levels, "--max-levels") : 0,
            required(options.maximum_evaluations, "--max-evaluations")};
        numeric::QuadratureProblem request{method, std::move(selected), take(numeric::scalar_function(input, variable, context)),
            weighted ? std::nullopt : std::optional<Expression>(parsed(options.lower, "--lower", context)),
            weighted ? std::nullopt : std::optional<Expression>(parsed(options.upper, "--upper", context))};
        return render(take(numeric::quadrature(request, precision, context)), context);
    }
    if (mode == "isolate_roots" || mode == "search_roots") {
        const numeric::IsolationControls isolation{parsed(options.minimum_width, "--min-width", context),
            required(options.maximum_depth, "--max-depth"), options.maximum_intervals};
        const auto lower = parsed(options.lower, "--lower", context), upper = parsed(options.upper, "--upper", context);
        if (mode == "isolate_roots") {
            const auto result = take(numeric::isolate_roots(input, variable, lower, upper, isolation, precision, context));
            std::string output = result.complete ? "root_isolation(complete" : "root_isolation(incomplete";
            for (const auto &entry : result.intervals) output += ',' + interval(entry, context);
            output += ')';
            return conditional(std::move(output), result.conditions, context);
        }
        const auto result = take(numeric::search_roots(input, variable, lower, upper, isolation,
            controls(options, context), options.maximum_roots, precision, context));
        std::string output = result.complete ? "bounded_roots(complete" : "bounded_roots(incomplete";
        for (const auto &root : result.roots)
            output += ",root(" + display_value(root.value, context) + ",function_value=" +
                display_value(root.function_value, context) + ",residual=" + display_value(root.absolute_residual, context) + ')';
        for (const auto &entry : result.unresolved) output += ',' + interval(entry, context);
        output += ')';
        return conditional(std::move(output), result.conditions, context);
    }
    auto selected = controls(options, context);
    if (mode == "numeric_roots") {
        const auto result = take(numeric::roots(input, variable, selected, parsed(options.initial, context),
            options.maximum_roots, precision, context));
        if (const auto *local = std::get_if<numeric::RootEstimate>(&result)) return render(*local, context);
        if (const auto *all = std::get_if<solve::AllPolynomialSolutions>(&result))
            return conditional("all_real_roots", all->conditions, context);
        const auto &finite = std::get<numeric::FiniteRootApproximations>(result);
        std::string output = finite.complete ? "numeric_roots(complete" : "numeric_roots(incomplete";
        for (const auto &root : finite.roots)
            output += ",root(" + display_value(root.value, context) + ',' + std::to_string(root.multiplicity) + ')';
        output += ')';
        return conditional(std::move(output), finite.conditions, context);
    }
    numeric::Callback derivative;
    if (options.derivative)
        derivative = take(numeric::scalar_function(take(parse(*options.derivative, context)), variable, context));
    numeric::RootProblem request{root_method(required(options.method, "--method")), std::move(selected),
        take(numeric::scalar_function(input, variable, context)), std::move(derivative),
        parsed(options.initial, context), parsed(options.second_initial, context),
        parsed(options.lower, context), parsed(options.upper, context)};
    return render(take(numeric::root(request, precision, context)), context);
} catch (const Failure &error) {
    return error;
}

} // namespace lmcas_cli
