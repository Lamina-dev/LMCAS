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

} // namespace lmcas::calculus
