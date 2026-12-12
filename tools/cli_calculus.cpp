#include "cli_calculus.hpp"
#include "cli_common.hpp"
#include <lmcas/calculus.hpp>
#include <lmcas/extrema.hpp>
#include <lmcas/polynomial_system.hpp>
#include <lmcas/vector_integrals.hpp>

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

std::string render(const std::vector<Expression> &values, Context &context,
                   std::string_view name = "vector") {
    std::string output(name);
    output += '(';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) output += ',';
        output += display_value(values[i], context);
    }
    output += ')';
    return output;
}

std::string render(const std::vector<std::vector<Expression>> &values,
                   std::string_view name, Context &context) {
    std::string output(name);
    output += '(';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) output += ',';
        output += render(values[i], context);
    }
    output += ')';
    return output;
}

const char *classification_name(lmcas::calculus::ExtremumClassification classification) noexcept {
    using lmcas::calculus::ExtremumClassification;
    switch (classification) {
    case ExtremumClassification::LocalMinimum: return "local_minimum";
    case ExtremumClassification::LocalMaximum: return "local_maximum";
    case ExtremumClassification::Saddle: return "saddle";
    case ExtremumClassification::Degenerate: return "degenerate";
    case ExtremumClassification::Inconclusive: return "inconclusive";
    }
    return "?";
}
} // namespace

Outcome<std::string> calculus_command(std::string_view mode, const Expression &input,
    const std::vector<Expression> &variables, const std::optional<Expression> &right,
    const std::vector<lmcas::IntegrationDomain> &domains,
    std::optional<lmcas::calculus::RevolutionAxis> axis, std::optional<lmcas::solve::RootDomain> root_domain,
    std::int64_t precision, Context &context) try {
    using namespace lmcas::calculus;
    std::optional<lmcas::semantics::Result> result;
    if (mode == "antiderivative") result = take(input.kind() == lmcas::ExpressionKind::Primitive ?
        antiderivative(input, context) : antiderivative(input, variables.front(), context));
    else if (mode == "curvature") result = take(curvature(input, variables.front(), context));
    else if (mode == "curvature_parametric")
        result = take(curvature_parametric(input, *right, variables.front(), context));
    else if (mode == "arc_length") result = take(arc_length(input, domains.front(), context));
    else if (mode == "volume_of_revolution") result = take(volume_of_revolution(input, domains.front(), context));
    else if (mode == "surface_area_of_revolution")
        result = take(surface_area_of_revolution(input, domains.front(), *axis, context));
    else if (mode == "integrate_multiple") result = take(integrate_multiple(input, domains, context));
    else if (mode == "curve_integral_scalar")
        result = take(curve_integral_scalar(input, variables, *right, domains.front(), context));
    else if (mode == "curve_integral_vector")
        result = take(curve_integral_vector(input, variables, *right, domains.front(), context));
    else if (mode == "surface_integral_scalar")
        result = take(surface_integral_scalar(input, variables, *right, domains[0], domains[1], context));
    else if (mode == "surface_integral_vector")
        result = take(surface_integral_vector(input, variables, *right, domains[0], domains[1], context));
    else if (mode == "greens_theorem")
        result = take(greens_theorem(input, variables, domains[0], domains[1], context));
    else if (mode == "greens_theorem_area")
        result = take(greens_theorem_area(input, domains.front(), context));
    else if (mode == "divergence_theorem") result = take(divergence_theorem(input, variables, domains, context));
    else if (mode == "stokes_theorem")
        result = take(stokes_theorem(input, variables, *right, domains[0], domains[1], context));
    else if (mode == "inflection_candidates" || mode == "inflection_points") {
        const auto solve = mode == "inflection_points" ? inflection_points : inflection_candidates;
        const auto value = take(solve(input, variables.front(), context));
        if (value) return conditional(render(value->values, context, mode), value->conditions, context);
    } else if (mode == "polynomial_system") {
        const auto value = take(lmcas::solve::polynomial_system(vector_entries(input), variables, *root_domain, context));
        if (value && !value->components.empty()) {
            std::string output = "solution_components(";
            if (!value->values.empty()) output += render(value->values, "finite_solutions", context);
            bool first = value->values.empty();
            for (const auto &component : value->components) {
                for (const auto &row : component.values) {
                    if (!first) output += ',';
                    output += conditional(render(row, context), component.conditions, context);
                    first = false;
                }
            }
            return conditional(output + ')', value->conditions, context);
        }
        if (value) return conditional(value->values.empty() ? "no_solutions" :
            render(value->values, "finite_solutions", context), value->conditions, context);
    } else if (mode == "find_extrema") {
        const auto value = take(find_extrema(input, variables, context));
        if (value) {
            std::string output = "extrema_candidates(";
            for (std::size_t i = 0; i < value->points.size(); ++i) {
                const auto &point = value->points[i];
                if (i) output += ',';
                output += "critical_point(" + render(point.coordinates, context) + ',' +
                    render(point.parameters, context, "real_parameters") + ',' +
                    classification_name(point.classification) + ')';
            }
            output += ')';
            return conditional(std::move(output), value->conditions, context);
        }
    } else if (mode == "lagrange_candidates") {
        const auto value = take(lagrange_candidates(input, vector_entries(*right), variables, context));
        if (value) return conditional(render(value->values, "lagrange_candidates", context), value->conditions, context);
    } else return Failure{lmcas::ErrorCode::InvalidArgument, "unknown calculus command"};
    if (result) return display_result(*result, context, precision);
    std::string output(mode);
    output += '(' + display_value(input, context);
    if (right) output += ',' + display_value(*right, context);
    for (const auto &variable : variables) output += ',' + display_value(variable, context);
    for (const auto &domain : domains)
        output += ",vector(" + display_value(domain.variable, context) + ',' +
            display_value(domain.lower, context) + ',' + display_value(domain.upper, context) + ')';
    if (axis) output += *axis == RevolutionAxis::Independent ? ",independent" : ",dependent";
    if (root_domain) output += *root_domain == lmcas::solve::RootDomain::Real ? ",real" : ",complex";
    output += ')';
    if (precision) output = "round_result(" + output + ',' + std::to_string(precision) + ')';
    return "unevaluated(" + output + ')';
} catch (const Failure &failure) { return failure; }

} // namespace lmcas_cli
