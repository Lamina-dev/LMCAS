#include <lmcas/algebra.hpp>
#include <lmcas/multivariate_factor.hpp>
#include <lmcas/algebraization.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/transcendental_factor.hpp>

#include "algebra_tasks_internal.hpp"
#include "polynomial_internal.hpp"
#include "semantics_internal.hpp"

namespace lmcas::algebra {
namespace {
using polynomial_detail::take;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;

std::vector<Expression> variables(Expression left, Expression right, Context &context) {
    auto result = take(free_variables(left, context));
    detail::Execution execution(context);
    for (auto &variable : take(free_variables(right, context))) {
        bool found = false;
        for (const auto &old : result) {
            take(execution.step());
            if (take(detail::structural_equal(old, variable, execution))) { found = true; break; }
        }
        if (!found) result.push_back(std::move(variable));
    }
    return result;
}

Result result(Expression value, std::vector<Condition> conditions = {}) {
    const auto kind = conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
    return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions));
}

void domain(Expression value, std::vector<Condition> &conditions, Context &context) {
    const auto defined = take(semantics::query(value, Property::Defined, context)).verdict();
    if (defined == Verdict::Disproven) throw Failure{ErrorCode::Domain, "undefined algebra operand"};
    if (defined == Verdict::Undetermined) conditions.push_back({std::move(value), Property::Defined});
}

Expression quadratic_factor(Expression value, std::vector<Condition> &conditions, Context &context) {
    auto names = take(free_variables(value, context));
    if (names.size() != 1) return value;
    auto coefficients = take(algebra::coefficients(value, names[0], CoefficientDomain::Symbolic, context));
    if (!coefficients || coefficients->coefficients.size() != 3) return value;
    auto roots = take(solve::polynomial(value, names[0], solve::RootDomain::Complex, context));
    if (!roots) {
        const auto &c = coefficients->coefficients;
        const auto leading = take(semantics::query(c[2], Property::Nonzero, context)).verdict();
        if (leading == Verdict::Disproven) return value;
        conditions.insert(conditions.end(), coefficients->conditions.begin(), coefficients->conditions.end());
        if (leading == Verdict::Undetermined) conditions.push_back({c[2], Property::Nonzero});
        const auto two = take(integer(2, context)), four = take(integer(4, context));
        auto discriminant = take(subtract(take(multiply(c[1], c[1], context)),
            take(multiply(four, take(multiply(c[2], c[0], context)), context)), context));
        auto radical = take(apply(Function::Sqrt, discriminant, context));
        auto denominator = take(multiply(two, c[2], context));
        auto negative = take(negate(c[1], context));
        auto first = take(divide(take(subtract(negative, radical, context)), denominator, context));
        auto second = take(divide(take(add(negative, radical, context)), denominator, context));
        return take(multiply(c[2], take(multiply(take(subtract(names[0], first, context)),
            take(subtract(names[0], second, context)), context)), context));
    }
    const auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*roots);
    if (!finite) return value;
    conditions.insert(conditions.end(), finite->conditions.begin(), finite->conditions.end());
    auto output = coefficients->coefficients.back();
    for (const auto &root : finite->roots) {
        auto term = take(subtract(names[0], root.value, context));
        if (root.multiplicity > 1)
            term = take(power(term, take(numbers::from_unsigned(root.multiplicity, context)), context));
        output = take(multiply(output, term, context));
    }
    return output;
}
}

Outcome<Result> factor(Expression value, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> { try {
        detail::Execution execution(context);
        take(detail::measure(value, execution));
        std::vector<Condition> conditions;
        domain(value, conditions, context);
        auto names = take(free_variables(value, context));
        auto factors = take(factor_multivariate(value, names, MonomialOrder::Lex, context));
        if (!factors) {
            if (names.size() == 1) {
                auto output = quadratic_factor(value, conditions, context);
                if (!take(detail::structural_equal(output, value, execution))) {
                    return result(std::move(output), std::move(conditions));
                }
            }
            if (!names.empty()) {
                auto transformed = take(factor_transcendental(value, names.front(), context));
                if (transformed) {
                    auto output = take(integer(1, context));
                    for (const auto &item : transformed->factors)
                        output = take(multiply(output, item, context));
                    conditions.insert(conditions.end(), transformed->conditions.begin(), transformed->conditions.end());
                    return result(std::move(output), std::move(conditions));
                }
            }
            return semantics::detail::SemanticAccess::result(ResultKind::Unevaluated, value, {});
        }
        auto output = factors->coefficient;
        for (const auto &item : factors->factors) {
            take(execution.step());
            auto base = names.size() == 1 ? quadratic_factor(item.expression, conditions, context) : item.expression;
            output = take(multiply(output, take(power(base, item.multiplicity, context)), context));
        }
        output = take(multiply(output, factors->remaining_cofactor, context));
        return result(std::move(output), std::move(conditions));
    } catch (const Failure &failure) { return failure; } });
}

Outcome<Result> polynomial_gcd(Expression left, Expression right, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> { try {
        std::vector<Condition> conditions;
        domain(left, conditions, context);
        domain(right, conditions, context);
        auto names = variables(left, right, context);
        auto value = take(multivariate_gcd(left, right, names, MonomialOrder::Lex, context));
        if (!value) return Failure{ErrorCode::InvalidArgument, "gcd requires exact rational polynomials"};
        auto terms = take(multivariate_terms(*value, names, MonomialOrder::Lex, context));
        if (!terms) return Failure{ErrorCode::InternalInvariant, "polynomial gcd left its coefficient ring"};
        if (!terms->empty()) {
            std::size_t leading = 0;
            for (std::size_t i = 1; i < terms->size(); ++i) {
                auto order = take(monomial_compare((*terms)[i].monomial, (*terms)[leading].monomial,
                    names, MonomialOrder::Lex, context));
                if (!order) return Failure{ErrorCode::InternalInvariant, "invalid gcd monomial"};
                if (*order > 0) leading = i;
            }
            value = take(divide_exact(*value, (*terms)[leading].coefficient, names, MonomialOrder::Lex, context));
            if (!value) return Failure{ErrorCode::InternalInvariant, "gcd monic normalization failed"};
        }
        return result(std::move(*value), std::move(conditions));
    } catch (const Failure &failure) { return failure; } });
}

Outcome<Result> cancel(Expression value, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> { try {
        std::vector<Condition> conditions;
        domain(value, conditions, context);
        auto projected = take(semantics::detail::rational_form(value, context));
        if (!projected) return semantics::detail::SemanticAccess::result(ResultKind::Unevaluated, value, {});
        conditions.insert(conditions.end(), projected->conditions.begin(), projected->conditions.end());
        if (!projected->denominator) return result(std::move(projected->numerator), std::move(conditions));
        auto names = variables(projected->numerator, *projected->denominator, context);
        auto ring = take(algebraize({projected->numerator, *projected->denominator}, names,
            AlgebraizationPolicy::PolynomialAtoms, context));
        if (!ring) return take(semantics::formal_simplify(value, context));
        conditions.insert(conditions.end(), ring->conditions.begin(), ring->conditions.end());
        auto divisor = take(multivariate_gcd(ring->expressions[0], ring->expressions[1],
            ring->variables, MonomialOrder::Lex, context));
        if (!divisor) return take(semantics::formal_simplify(value, context));
        auto numerator = take(divide_exact(ring->expressions[0], *divisor, ring->variables, MonomialOrder::Lex, context));
        auto denominator = take(divide_exact(ring->expressions[1], *divisor, ring->variables, MonomialOrder::Lex, context));
        if (!numerator || !denominator)
            return Failure{ErrorCode::InternalInvariant, "polynomial gcd did not divide its operands"};
        auto output = take(divide(std::move(*numerator), std::move(*denominator), context));
        output = take(substitute(std::move(output), ring->restoration, context));
        return result(std::move(output), std::move(conditions));
    } catch (const Failure &failure) { return failure; } });
}

Outcome<Result> simplify_trigonometric(Expression value, Context &context) {
    return task_detail::trigonometric(std::move(value), context);
}

} // namespace lmcas::algebra
