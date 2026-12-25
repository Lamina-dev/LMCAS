#include "cli_optimization.hpp"
#include "cli_common.hpp"

#include <lmcas/rules.hpp>

#include <charconv>
#include <stdexcept>

namespace lmcas_cli {
namespace {
using namespace lmcas;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

bool set(std::string_view &field, std::string_view value) {
    if (!field.empty() || value.empty()) return false;
    field = value;
    return true;
}

Expression parsed(std::string_view value, const char *name, Context &context) {
    if (value.empty()) throw Failure{ErrorCode::InvalidArgument, name};
    return take(parse(value, context));
}

std::size_t count(std::string_view text, const char *name) {
    if (text.empty()) throw Failure{ErrorCode::InvalidArgument, name};
    std::size_t value;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size() || !value)
        throw Failure{ErrorCode::InvalidArgument, name};
    return value;
}

optimization::Method method(std::string_view mode) {
    using optimization::Method;
    if (mode == "newton_system") return Method::Newton;
    if (mode == "broyden") return Method::Broyden;
    if (mode == "lbfgs") return Method::LBFGS;
    if (mode == "levenberg_marquardt") return Method::LevenbergMarquardt;
    if (mode == "gradient_descent") return Method::GradientDescent;
    throw Failure{ErrorCode::InvalidArgument, "unknown optimization command"};
}

std::vector<Rule> substitutions(const std::vector<Expression> &variables,
    const std::vector<Expression> &state, Context &context) {
    std::vector<Rule> rules;
    rules.reserve(variables.size());
    for (std::size_t i = 0; i < variables.size(); ++i)
        rules.push_back(take(rule(variables[i], state[i], context)));
    return rules;
}

optimization::VectorCallback vector_callback(std::vector<Expression> expressions,
                                            const std::vector<Expression> &variables) {
    return [expressions = std::move(expressions), variables](const std::vector<Expression> &state,
        Context &context) -> Outcome<std::vector<Expression>> {
        try {
            const auto rules = substitutions(variables, state, context);
            std::vector<Expression> values;
            values.reserve(expressions.size());
            for (const auto &expression : expressions)
                values.push_back(take(substitute(expression, rules, context)));
            return values;
        } catch (const Failure &error) {
            return error;
        }
    };
}

const char *stop_name(optimization::Stop value) noexcept {
    switch (value) {
    case optimization::Stop::Converged: return "converged";
    case optimization::Stop::IterationLimit: return "iteration_limit";
    case optimization::Stop::LineSearchFailed: return "line_search_failed";
    case optimization::Stop::SingularJacobian: return "singular_jacobian";
    case optimization::Stop::RoundoffLimit: return "roundoff_limit";
    case optimization::Stop::Stagnation: return "stagnation";
    case optimization::Stop::NumericalFailure: return "numerical_failure";
    }
    return "?";
}

std::string render(const optimization::Solution &solution, bool lm, Context &context) {
    std::string output = "optimization(";
    output += stop_name(solution.stop);
    output += ",vector(";
    for (std::size_t i = 0; i < solution.state.size(); ++i) {
        if (i) output += ',';
        output += display_value(solution.state[i], context);
    }
    output += ')';
    for (const auto *value : {&solution.residual, &solution.gradient_norm, &solution.objective}) {
        output += ',';
        output += *value ? display_value(**value, context) : "none";
    }
    output += ',' + std::to_string(solution.iterations) +
        ',' + std::to_string(solution.function_evaluations) +
        ',' + std::to_string(solution.jacobian_evaluations) +
        ',' + std::to_string(solution.objective_evaluations) +
        ',' + std::to_string(solution.gradient_evaluations);
    if (lm)
        output += ",residual_count(" + std::to_string(solution.residual_count) +
            "),step_rank(" + std::to_string(solution.step_rank) +
            "),rejected_trials(" + std::to_string(solution.rejected_trials) + ')';
    return output + ')';
}
} // namespace

bool optimization_option(OptimizationOptions &options, std::string_view mode,
                         std::string_view option, std::string_view value) {
    const bool root = mode == "newton_system" || mode == "broyden";
    const bool lm = mode == "levenberg_marquardt";
    const bool minimize = mode == "lbfgs" || mode == "gradient_descent";
    if (!root && !lm && !minimize) return false;
    if (option == "--initial") return set(options.initial, value);
    if (option == "--absolute-tolerance") return set(options.absolute_tolerance, value);
    if (option == "--relative-tolerance") return set(options.relative_tolerance, value);
    if (option == "--max-iterations") return set(options.maximum_iterations, value);
    if ((lm || minimize) && option == "--max-trials") return set(options.maximum_trials, value);
    if ((mode == "newton_system" || lm) && option == "--jacobian") return set(options.jacobian, value);
    if (minimize && option == "--gradient") return set(options.gradient, value);
    if (mode == "lbfgs" && option == "--history") return set(options.lbfgs_memory, value);
    if (lm && option == "--damping") return set(options.initial_damping, value);
    if (lm && option == "--lower") return set(options.lower, value);
    if (lm && option == "--upper") return set(options.upper, value);
    return false;
}

Outcome<std::string> optimization_command(std::string_view mode, Expression input,
    const std::vector<Expression> &variables, const OptimizationOptions &options,
    std::int64_t precision, Context &context) try {
    if (precision <= 0)
        return Failure{ErrorCode::InvalidArgument, "optimization requires positive --precision"};
    const auto selected = method(mode);
    const bool minimize = selected == optimization::Method::LBFGS || selected == optimization::Method::GradientDescent;
    const bool lm = selected == optimization::Method::LevenbergMarquardt;
    auto initial = vector_entries(parsed(options.initial, "optimization requires --initial VECTOR", context));
    const auto dimension = initial.size();
    if (!dimension || variables.size() != dimension)
        return Failure{ErrorCode::InvalidArgument, "optimization state and variable dimensions must match"};
    for (std::size_t i = 0; i < variables.size(); ++i) {
        if (variables[i].kind() != ExpressionKind::Symbol)
            return Failure{ErrorCode::InvalidArgument, "optimization variables must be symbols"};
        for (std::size_t j = 0; j < i; ++j)
            if (same_structure(variables[i], variables[j]))
                return Failure{ErrorCode::InvalidArgument, "optimization variables must be distinct"};
    }
    optimization::Controls controls{
        parsed(options.absolute_tolerance, "optimization requires --absolute-tolerance", context),
        parsed(options.relative_tolerance, "optimization requires --relative-tolerance", context),
        count(options.maximum_iterations, "optimization requires positive --max-iterations"),
        0, 0, std::nullopt};
    if (minimize || lm)
        controls.maximum_trials = count(options.maximum_trials, "optimization requires positive --max-trials");
    if (selected == optimization::Method::LBFGS)
        controls.lbfgs_memory = count(options.lbfgs_memory, "LBFGS requires positive --history");
    if (lm) {
        controls.initial_damping = parsed(options.initial_damping, "LM requires --damping", context);
        const auto bounds = [&](std::string_view text) {
            auto values = vector_entries(take(parse(text, context)));
            if (values.size() != dimension)
                throw Failure{ErrorCode::InvalidArgument, "LM bounds must match the initial state"};
            return values;
        };
        if (!options.lower.empty()) controls.lower_bounds = bounds(options.lower);
        if (!options.upper.empty()) controls.upper_bounds = bounds(options.upper);
    }
    optimization::Problem request{std::move(initial), selected, std::move(controls), {}, {}, {}, {}};
    if (minimize) {
        if (input.shape() && input.shape()->kind != ShapeKind::Scalar)
            return Failure{ErrorCode::InvalidArgument, "optimization objective must be scalar"};
        auto gradient = vector_entries(parsed(options.gradient, "minimization requires --gradient VECTOR", context));
        if (gradient.size() != dimension)
            return Failure{ErrorCode::InvalidArgument, "optimization gradient dimension mismatch"};
        request.gradient = vector_callback(std::move(gradient), variables);
        request.objective = [input = std::move(input), variables](const std::vector<Expression> &state,
            Context &owner) -> Outcome<Expression> {
            try {
                return substitute(input, substitutions(variables, state, owner), owner);
            } catch (const Failure &error) {
                return error;
            }
        };
    } else {
        auto function = vector_entries(input);
        const auto residual_count = function.size();
        if (!residual_count || (!lm && residual_count != dimension))
            return Failure{ErrorCode::InvalidArgument, "optimization residual dimension mismatch"};
        request.function = vector_callback(std::move(function), variables);
        if (!options.jacobian.empty() && (lm || selected == optimization::Method::Newton)) {
            auto matrix = take(parse(options.jacobian, context));
            const auto shape = matrix.shape();
            if (matrix.kind() != ExpressionKind::Matrix || !shape ||
                shape->rows != residual_count || shape->cols != dimension)
                return Failure{ErrorCode::InvalidArgument, "optimization Jacobian must have one row per residual and one column per variable"};
            std::vector<Expression> entries;
            entries.reserve(matrix.child_count());
            for (std::size_t i = 0; i < matrix.child_count(); ++i)
                entries.push_back(take(matrix.child(i)));
            request.jacobian = vector_callback(std::move(entries), variables);
        }
    }
    return render(take(optimization::solve(request, precision, context)), lm, context);
} catch (const Failure &error) {
    return error;
} catch (const std::bad_alloc &) {
    return Failure{ErrorCode::AllocationFailure, "optimization command allocation failed"};
} catch (const std::length_error &) {
    return Failure{ErrorCode::ResourceLimit, "optimization command storage limit exceeded"};
}

} // namespace lmcas_cli
