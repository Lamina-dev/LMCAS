#pragma once

#include <lmcas/calculus.hpp>

namespace lmcas::detail {

Outcome<bool> limit_has_rounding(const Expression &expression, Execution &execution);

/* Eventual selection on a punctured side. nullopt means an earlier predicate
 * remains undecided; no match is Domain. Both sides must select the same child
 * for a two-sided request. The caller supplies the variable's binding scope. */
Outcome<std::optional<std::size_t>> select_piecewise_near(
    const Expression &body, const LimitPoint &point, Context &context);

/* Punctured truth only: callers using this over an interval must first certify
 * all relevant predicate zeros and domain boundaries in that interval. */
Outcome<semantics::Verdict> predicate_near(
    const Expression &predicate, const LimitPoint &point, Context &context);

/* The caller supplies a fresh local variable and its active AssumptionScope.
 * The point and parameters retain the caller's outer scope. */
Outcome<std::optional<calculus::LimitResult>> finite_limit(
    const Expression &body, const LimitPoint &point, Context &context);

/* A certified power/log germ is bounded by some inverse power of distance.
 * power_divergence records divergence faster than every logarithm. */
struct PowerLogGrowth {
    std::optional<InfinitySign> power_divergence;
    // A certified leading power greater than -1 gives absolute integrability.
    bool integrable = false;
};
Outcome<std::optional<PowerLogGrowth>> power_log_growth(
    const Expression &body, const LimitPoint &point, Context &context);

Outcome<std::optional<calculus::LimitResult>> escape_limit(
    const Expression &body, const LimitPoint &point, Context &context);

/* Scalar consumers project proved nonexistence to an undefined expression. */
Outcome<semantics::Result> limit_value(Expression input, Context &context);

} // namespace lmcas::detail
