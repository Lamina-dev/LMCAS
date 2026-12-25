#pragma once

#include <lmcas/calculus.hpp>

namespace lmcas::calculus {

enum class ExtremumClassification { LocalMinimum, LocalMaximum, Saddle, Degenerate, Inconclusive };
struct CriticalPoint {
    std::vector<Expression> coordinates;
    std::vector<Expression> parameters;
    ExtremumClassification classification;
};
struct ExtremaCandidates {
    std::vector<CriticalPoint> points;
    std::vector<semantics::Condition> conditions;
};
/* Exact real stationary points, in variable order. Affine critical families
 * retain fresh real parameters; singular semidefinite Hessians are Degenerate.
 * An unproved Hessian leaves a certified point Inconclusive. Empty optional
 * means incomplete enumeration; an engaged empty list is a certified empty set.
 * Conditions retain source domains and any parameter premises. */
LMCAS_KERNEL_API Outcome<std::optional<ExtremaCandidates>> find_extrema(
    Expression value, const std::vector<Expression> &variables, Context &context);

struct LagrangeCandidates {
    std::vector<std::vector<Expression>> values;
    std::vector<semantics::Condition> conditions;
};
/* Constraints denote expressions equal to zero. Full stationarity systems and
 * original domains are certified before projecting away fresh multipliers.
 * Unsupported or positive-dimensional systems return an empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<LagrangeCandidates>> lagrange_candidates(
    Expression objective, const std::vector<Expression> &constraints,
    const std::vector<Expression> &variables, Context &context);

struct GlobalBound {
    Expression value;
    std::vector<std::vector<Expression>> points;
};
struct GlobalExtrema {
    GlobalBound infimum;
    GlobalBound supremum;
    std::vector<semantics::Condition> conditions;
};
/* Exact extended-real bounds and all attaining points, in variable order.
 * An empty point list means the bound is not attained. An empty domain fails
 * with Domain; unsupported inputs, infinite attaining sets and undecided
 * comparisons return an empty optional.
 *
 * The domain is a real Interval or IntervalUnion. Rational functions and
 * products with exp(polynomial) exclude original holes before taking limits.
 * Inherited coordinate conditions restrict the domain; parameter premises
 * qualify both bounds. */
LMCAS_KERNEL_API Outcome<std::optional<GlobalExtrema>> global_extrema(
    Expression objective, Expression variable, Expression domain, Context &context,
    std::vector<semantics::Condition> inherited = {});
/* Constraint is an equality or a zero-level expression. An affine line with
 * inequalities reduces to the interval problem. A definite quadratic level
 * requires a polynomial objective and no further coordinate restrictions. */
LMCAS_KERNEL_API Outcome<std::optional<GlobalExtrema>> global_extrema(
    Expression objective, Expression constraint, const std::vector<Expression> &variables,
    const std::vector<solve::Inequality> &restrictions, Context &context,
    std::vector<semantics::Condition> inherited = {});

} // namespace lmcas::calculus
