#include <lmcas/expansions.hpp>
#include <lmcas/series.hpp>

#include <lmcas/rules.hpp>

#include "polynomial_internal.hpp"
#include "semantics_internal.hpp"

namespace lmcas::analysis {
Outcome<std::optional<SeriesExpansion>> series_at_infinity(
    Expression value, Expression variable, std::size_t order, Context &context) {
    using algebra::polynomial_detail::take;
    return algebra::polynomial_detail::recognized<SeriesExpansion>([&] {
        detail::Execution execution(context);
        take(detail::measure(value, execution));
        take(detail::measure(variable, execution));
        if (variable.kind() != ExpressionKind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "series variable must be a symbol"};
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series input must be a scalar"};
        algebra::polynomial_detail::PolynomialWork work(variable, algebra::CoefficientDomain::Rational, context);
        if (take(detail::occurs_free(value, variable, execution))) work.exact_tree(value);
        const auto local = take(detail::fresh_variable("asym_t", {&value, &variable}, execution));
        const auto one = take(integer(1, context));
        const auto reciprocal = take(divide(one, local, context));
        // No simplification before recognition: reciprocal substitution must
        // preserve the original graph's holes and its operational semantics.
        auto transformed = take(substitute(value, take(rule(variable, reciprocal, context)), context));
        auto expansion = take(series(std::move(transformed), local, order, context));
        if (!expansion) throw algebra::polynomial_detail::Unsupported{};
        const auto back = take(rule(local, take(divide(one, variable, context)), context));
        auto result = take(substitute(expansion->value, back, context));
        auto remainder = take(substitute(expansion->remainder, back, context));
        std::vector<semantics::Condition> conditions;
        for (const auto &condition : expansion->conditions) {
            work.storage(work.sum(conditions.size(), 1));
            conditions.push_back(take(semantics::substitute(condition, back, context)));
        }
        auto simplified = take(semantics::formal_simplify(result, context));
        for (const auto &condition : simplified.conditions()) {
            work.storage(work.sum(conditions.size(), 1));
            conditions.push_back(condition);
        }
        result = simplified.expression();
        work.measure_output(result);
        work.measure_output(remainder);
        for (const auto &condition : conditions) work.measure_output(condition);
        return SeriesExpansion{std::move(result), std::move(remainder), std::move(conditions)};
    });
}

Outcome<std::optional<semantics::Result>> asymptotic_series(
    Expression value, Expression variable, std::size_t order, Context &context) {
    using algebra::polynomial_detail::take;
    return algebra::polynomial_detail::recognized<semantics::Result>([&] {
        auto result = take(series_at_infinity(std::move(value), std::move(variable), order, context));
        if (!result) throw algebra::polynomial_detail::Unsupported{};
        const auto kind = result->conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(result->value), std::move(result->conditions));
    });
}
} // namespace lmcas::analysis
