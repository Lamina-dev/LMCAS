#include "cli_analysis.hpp"
#include "cli_common.hpp"

#include <lmcas/series.hpp>
#include <lmcas/summation.hpp>
#include <lmcas/text.hpp>
#include <lmcas/expansions.hpp>
#include <lmcas/complex_analysis.hpp>

namespace lmcas_cli {
namespace {
using lmcas::Context;
using lmcas::Expression;
using lmcas::Failure;
using lmcas::Outcome;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
const char *method_name(lmcas::analysis::ConvergenceMethod method) {
    using lmcas::analysis::ConvergenceMethod;
    switch (method) {
    case ConvergenceMethod::Geometric: return "geometric";
    case ConvergenceMethod::Power: return "power";
    case ConvergenceMethod::Ratio: return "ratio";
    case ConvergenceMethod::Term: return "term";
    case ConvergenceMethod::Leibniz: return "leibniz";
    }
    throw Failure{lmcas::ErrorCode::InternalInvariant, "unknown convergence method"};
}
} // namespace

std::string render_transform(const lmcas::analysis::Transform &result, lmcas::Context &context) {
    std::string output = "transform(" + take(lmcas::display(result.value, context)) + ",region(";
    for (std::size_t i = 0; i < result.region.size(); ++i) {
        if (i) output += ',';
        condition(output, result.region[i], context);
    }
    output += "))";
    return conditional(std::move(output), result.conditions, context);
}

Outcome<std::string> analysis_command(std::string_view mode, const Expression &input,
    const std::vector<Expression> &variables, const std::optional<Expression> &right,
    std::optional<std::size_t> order, std::optional<std::size_t> negative_order, Context &context) try {
    using namespace lmcas::analysis;
    if (mode == "sum" || mode == "product") {
        const auto result = take(mode == "sum" ? sum(input, context) : product(input, context));
        return display_result(result, context);
    }
    if (mode == "add_series" || mode == "multiply_series" || mode == "compose_series") {
        const auto left = vector_entries(input), rhs = vector_entries(*right);
        if (mode != "add_series" && !order) {
            auto coefficients = take(mode == "compose_series" ? compose_series(left, rhs, context) :
                multiply_series(left, rhs, context));
            const auto tail = std::to_string(coefficients.size());
            const auto prefix = take(lmcas::vector(std::move(coefficients), context));
            return "series(" + take(lmcas::display(prefix, context)) + ",O(x^" + tail + "))";
        }
        auto coefficients = take(mode == "add_series" ? add_series(left, rhs, context) :
            mode == "multiply_series" ? multiply_series(left, rhs, *order, context) :
            compose_series(left, rhs, *order, context));
        return take(lmcas::display(take(lmcas::vector(std::move(coefficients), context)), context));
    }
    if (mode == "convergence_radius") {
        const auto result = take(input.kind() == lmcas::ExpressionKind::Vector ?
            convergence_radius(vector_entries(input), variables.front(), context) :
            convergence_radius(input, variables.front(), context));
        if (result) return conditional("radius(" + take(lmcas::display(result->value, context)) + ')',
            result->conditions, context);
    } else if (mode == "convergence_test") {
        const auto result = take(convergence_test(input, variables.front(), context));
        if (result) {
            std::string output = result->verdict == ConvergenceVerdict::Convergent ? "convergent(" : "divergent(";
            output += method_name(result->method);
            output += ')';
            return conditional(std::move(output), result->conditions, context);
        }
    } else if (mode == "lim_sup" || mode == "lim_inf") {
        const auto result = take(mode == "lim_sup" ? lim_sup(input, variables.front(), context) :
            lim_inf(input, variables.front(), context));
        if (result) return conditional(take(lmcas::display(result->value, context)), result->conditions, context);
    } else if (mode == "laurent_series") {
        const auto result = take(laurent_series(input, variables.front(), *right, *negative_order, *order, context));
        if (result) {
            const char *kind;
            switch (result->singularity) {
            case LaurentSingularity::Regular: kind = "regular"; break;
            case LaurentSingularity::Removable: kind = "removable"; break;
            case LaurentSingularity::Pole: kind = "pole"; break;
            case LaurentSingularity::Essential: kind = "essential"; break;
            default: throw Failure{lmcas::ErrorCode::InternalInvariant, "unknown Laurent singularity"};
            }
            return conditional("laurent(" + take(lmcas::display(result->value, context)) + ',' + kind +
                ",pole_order(" + std::to_string(result->pole_order) + "),residue(" +
                take(lmcas::display(result->residue, context)) + "))", result->conditions, context);
        }
    } else if (mode == "series" || mode == "asymptotic_series") {
        const auto result = take(mode == "series" ? series(input, variables.front(), *order, context) :
            series_at_infinity(input, variables.front(), *order, context));
        if (result) return conditional("series(" + take(lmcas::display(result->value, context)) +
            ",O(" + take(lmcas::display(result->remainder, context)) + "))", result->conditions, context);
    } else if (mode == "series_coefficient") {
        const auto result = take(series_coefficient(input, variables.front(),
            take(lmcas::integer(0, context)), *right, context));
        if (result) return display_result(*result, context);
    } else if (mode == "fourier_series") {
        const auto result = take(fourier_series(input, variables.front(), *right, *order, context));
        if (result) return conditional(take(lmcas::display(result->expression(), context)), result->conditions(), context);
    } else {
        const auto result = take(mode == "laplace" ? laplace(input, variables[0], variables[1], context) :
            mode == "inverse_laplace" ? inverse_laplace(input, variables[0], variables[1], context) :
            mode == "fourier" ? fourier(input, variables[0], variables[1], context) :
            mode == "inverse_fourier" ? inverse_fourier(input, variables[0], variables[1], context) :
            mode == "z_transform" ? z_transform(input, variables[0], variables[1], context) :
            convolve(input, *right, variables.front(), context));
        if (result) return render_transform(*result, context);
    }
    std::string output = "unevaluated(";
    output += mode;
    output += '(' + take(lmcas::display(input, context));
    if (right) output += ',' + take(lmcas::display(*right, context));
    for (const auto &variable : variables) output += ',' + take(lmcas::display(variable, context));
    if (negative_order) output += ',' + std::to_string(*negative_order);
    if (order) output += ',' + std::to_string(*order);
    output += "))";
    return output;
} catch (const Failure &failure) { return failure; }

Outcome<std::string> complex_command(std::string_view mode, const Expression &input,
    const std::vector<Expression> &variables, const std::optional<Expression> &right,
    const std::optional<Expression> &third, std::optional<std::size_t> order,
    std::int64_t precision, Context &context) try {
    using namespace lmcas::analysis;
    if (mode == "nth_roots" || mode == "quadratic_roots") {
        auto roots = take(mode == "nth_roots" ? nth_roots(input, *order, context) :
            quadratic_roots(input, *right, *third, context));
        return conditional("roots(" + display_value(take(lmcas::vector(std::move(roots.values), context)),
            context, precision) + ')', roots.conditions, context);
    }
    if (mode == "is_analytic") {
        const auto proof = take(is_analytic(input, variables.front(), context));
        using lmcas::semantics::Verdict;
        return conditional(proof.verdict() == Verdict::Proven ? "proven" :
            proof.verdict() == Verdict::Disproven ? "disproven" : "undetermined", proof.conditions(), context);
    }
    std::optional<lmcas::semantics::Result> result;
    if (mode == "residue") result = take(residue(input, variables.front(), *right, context));
    else if (mode == "cauchy_integral") result = take(cauchy_integral(input, variables.front(), *right, *order, context));
    else if (mode == "real_part") result = take(real_part(input, context));
    else if (mode == "imag_part") result = take(imag_part(input, context));
    else if (mode == "conjugate") result = take(conjugate(input, context));
    else if (mode == "complex_add") result = take(complex_add(input, *right, context));
    else if (mode == "complex_subtract") result = take(complex_subtract(input, *right, context));
    else if (mode == "complex_multiply") result = take(complex_multiply(input, *right, context));
    else if (mode == "complex_divide") result = take(complex_divide(input, *right, context));
    else if (mode == "modulus") result = take(modulus(input, context));
    else if (mode == "argument") result = take(argument(input, context));
    else if (mode == "polar_form") result = take(polar_form(input, *right, context));
    else if (mode == "circle_locus") result = take(circle_locus(input, *right, variables.front(), context));
    else if (mode == "perpendicular_bisector_locus")
        result = take(perpendicular_bisector_locus(input, *right, variables.front(), context));
    else return Failure{lmcas::ErrorCode::InvalidArgument, "unknown complex command"};
    if (result) return display_result(*result, context, precision);
    std::string output(mode);
    output += '(' + display_value(input, context);
    for (const auto &variable : variables) output += ',' + display_value(variable, context);
    if (right) output += ',' + display_value(*right, context);
    if (third) output += ',' + display_value(*third, context);
    if (order) output += ',' + std::to_string(*order);
    output += ')';
    if (precision) output = "round_result(" + output + ',' + std::to_string(precision) + ')';
    return "unevaluated(" + output + ')';
} catch (const Failure &failure) { return failure; }

} // namespace lmcas_cli
