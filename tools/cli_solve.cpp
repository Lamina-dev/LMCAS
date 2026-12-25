#include "cli_solve.hpp"
#include "cli_common.hpp"
#include <lmcas/transcendental_factor.hpp>
#include <algorithm>

namespace lmcas_cli {
namespace {
template<class T> T take(lmcas::Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

void branch(std::string &output, const lmcas::Expression &value, const std::vector<lmcas::Expression> &parameters,
            const lmcas::solve::Conditions &guards, std::int64_t precision, lmcas::Context &context) {
    if (!output.empty()) output += " U ";
    output += '{';
    output += display_value(value, context, precision);
    const char *separator = " | ";
    for (const auto &parameter : parameters) {
        output += separator;
        output += display_value(parameter, context) + " in Z";
        separator = ", ";
    }
    for (const auto &guard : guards) {
        output += separator;
        condition(output, guard, context);
        separator = ", ";
    }
    output += '}';
}

std::string points(const std::vector<lmcas::solve::SolutionPoint> &roots, std::int64_t precision,
                   lmcas::Context &context) {
    std::string output;
    if (std::any_of(roots.begin(), roots.end(), [](const auto &root) { return !root.conditions.empty(); })) {
        for (const auto &root : roots) branch(output, root.value, {}, root.conditions, precision, context);
        return output;
    }
    output = "{";
    for (std::size_t i = 0; i < roots.size(); ++i) {
        if (i) output += ", ";
        output += display_value(roots[i].value, context, precision);
    }
    return output + '}';
}

std::string region(const lmcas::solve::EquationRegion &result, std::int64_t precision, lmcas::Context &context) {
    std::string output;
    if (!result.families.empty()) {
        for (const auto &family : result.families)
            branch(output, family.value, family.integer_parameters, family.conditions, precision, context);
        return output;
    }
    const auto &set = result.region.domain;
    if (set.number_domain() == lmcas::NumberDomain::Reals) output = "R";
    else if (set.number_domain() == lmcas::NumberDomain::Complexes) output = "C";
    else if (set.kind() == lmcas::ExpressionKind::IntervalUnion) {
        if (!set.child_count()) return "{}";
        for (std::size_t i = 0; i < set.child_count(); ++i) {
            const auto interval = take(set.child(i));
            const auto closure = *interval.interval_closure();
            if (i) output += " U ";
            output += closure.lower_closed ? '[' : '(';
            output += display_value(take(interval.child(0)), context, precision);
            output += ", ";
            output += display_value(take(interval.child(1)), context, precision);
            output += closure.upper_closed ? ']' : ')';
        }
    } else output = display_value(set, context);
    if (!result.region.predicate) return output;
    const auto &predicate = *result.region.predicate;
    output = "{" + display_value(result.variable, context) + " in " + output + " | ";
    if (predicate.relation_op() == lmcas::RelationOp::Equal)
        output += display_value(take(predicate.child(0)), context) + " = " +
            display_value(take(predicate.child(1)), context);
    else output += display_value(predicate, context);
    for (const auto &guard : result.region.restrictions) {
        output += ", ";
        condition(output, guard, context);
    }
    return output + '}';
}
} // namespace

lmcas::Outcome<std::string> solve_command(std::string_view mode, const lmcas::Expression &input,
    const lmcas::Expression &variable, lmcas::solve::RootDomain domain, std::int64_t precision,
    lmcas::Context &context) try {
    using namespace lmcas;
    if (mode == "factor_transcendental") {
        auto result = take(algebra::factor_transcendental(input, variable, context));
        if (!result) return std::string("unsupported");
        std::string output = "factors(";
        for (std::size_t i = 0; i < result->factors.size(); ++i) {
            if (i) output += ',';
            output += display_value(result->factors[i], context);
        }
        return conditional(output + ')', result->conditions, context);
    }
    if (mode == "substitution_polynomial") {
        auto result = take(algebra::substitution_polynomial(input, variable, context));
        if (!result) return std::string("unsupported");
        return conditional("substitution(" + display_value(result->variable, context) + ',' +
            display_value(result->atom, context) + ',' + display_value(result->polynomial, context) + ')',
            result->conditions, context);
    }
    const auto result = take(solve::equation(input, variable, domain, {}, context));
    const auto *finite = std::get_if<std::vector<solve::SolutionPoint>>(&result.solutions);
    auto output = finite ? points(*finite, precision, context) :
        region(std::get<solve::EquationRegion>(result.solutions), precision, context);
    return conditional(std::move(output), result.conditions, context);
} catch (const lmcas::Failure &failure) { return failure; }
} // namespace lmcas_cli
