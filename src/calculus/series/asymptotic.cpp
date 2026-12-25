#include <lmcas/expansions.hpp>
#include <lmcas/series.hpp>

#include <lmcas/rules.hpp>

#include "internal.hpp"

namespace lmcas::analysis {
namespace series_detail {
SpecialSeries::SpecialSeries(Function function, Context &context)
    : function_(function), context_(context), weight_(take(integer(1, context))), factor_(weight_) {
    if (function == Function::Erf || function == Function::Erfc ||
        function == Function::EllipticK || function == Function::EllipticE) {
        auto pi = take(apply(Function::Acos, take(integer(-1, context)), context));
        if (function == Function::Erf || function == Function::Erfc)
            factor_ = take(divide(take(integer(function == Function::Erf ? 2 : -2, context)),
                take(apply(Function::Sqrt, pi, context)), context));
        else factor_ = take(divide(pi, take(integer(2, context)), context));
    }
}

Expression SpecialSeries::next() {
    if (degree_ == std::numeric_limits<std::size_t>::max())
        throw Failure{ErrorCode::ResourceLimit, "series degree overflow"};
    const auto k = degree_++;
    auto &context = context_;
    const auto zero = take(integer(0, context));
    if (!k) {
        switch (function_) {
        case Function::EllipticE: case Function::EllipticK: return factor_;
        case Function::Erfc: return weight_;
        case Function::Ei: case Function::Ci: case Function::E1: {
            auto psi = take(apply(Function::Digamma, weight_, context));
            return function_ == Function::E1 ? psi : take(negate(psi, context));
        }
        default: return zero;
        }
    }
    const auto n = take(numbers::from_unsigned(k, context));
    if (function_ == Function::EllipticE || function_ == Function::EllipticK) {
        // The argument is the parameter m, not the modulus sqrt(m).
        const auto twice = take(add(n, n, context));
        const auto odd = take(subtract(twice, take(integer(1, context)), context));
        const auto ratio = take(divide(odd, twice, context));
        weight_ = take(multiply(weight_, take(multiply(ratio, ratio, context)), context));
        auto c = function_ == Function::EllipticK ? weight_ :
            take(divide(weight_, take(negate(odd, context)), context));
        return take(multiply(c, factor_, context));
    }
    if (function_ == Function::Erf || function_ == Function::Erfc) {
        if (!(k % 2)) return zero;
        if (k > 1) weight_ = take(divide(take(negate(weight_, context)),
            take(numbers::from_unsigned(k / 2, context)), context));
        return take(multiply(take(divide(weight_, n, context)), factor_, context));
    }
    weight_ = take(divide(weight_, n, context));
    if (function_ == Function::LambertW) {
        auto tree = take(power(take(negate(n, context)), take(numbers::from_unsigned(k - 1, context)), context));
        return take(multiply(tree, weight_, context));
    }
    if ((function_ == Function::Si && !(k % 2)) || (function_ == Function::Ci && k % 2)) return zero;
    const bool negative = function_ == Function::E1 ? !(k % 2) :
        (function_ == Function::Si || function_ == Function::Ci) && (k / 2) % 2;
    return take(divide(negative ? take(negate(weight_, context)) : weight_, n, context));
}
} // namespace series_detail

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
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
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
