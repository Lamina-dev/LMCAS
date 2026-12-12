#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::analysis {

/* Ascending coefficients. Multiplication and composition retain exactly order
 * coefficients, including trailing zeros; order must be positive. Empty lists
 * denote zero. Composition requires a proved g(0) = 0. */
LMCAS_KERNEL_API Outcome<std::vector<Expression>> add_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Expression>> multiply_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b,
    std::size_t order, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Expression>> compose_series(
    const std::vector<Expression> &f, const std::vector<Expression> &g,
    std::size_t order, Context &context);

/* Without an explicit order the lists are known prefixes: a list of length
 * n has an unknown O(x^n) tail. The result length is the propagated order. */
LMCAS_KERNEL_API Outcome<std::vector<Expression>> multiply_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Expression>> compose_series(
    const std::vector<Expression> &f, const std::vector<Expression> &g, Context &context);

/* value + O(remainder) on the positive real path, through the indicated
 * power of x at zero, or of 1/x at infinity. */
struct SeriesExpansion {
    Expression value;
    Expression remainder;
    std::vector<semantics::Condition> conditions;
};
LMCAS_KERNEL_API Outcome<std::optional<SeriesExpansion>> series(
    Expression value, Expression variable, std::size_t order, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<SeriesExpansion>> series_at_infinity(
    Expression value, Expression variable, std::size_t order, Context &context);
/* Coefficient of (variable-center)^index. Concrete indices may be signed;
 * symbolic indices range over nonnegative integers. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> series_coefficient(
    Expression value, Expression variable, Expression center, Expression index, Context &context);

struct SeriesRadius {
    Expression value;
    std::vector<semantics::Condition> conditions;
};
enum class ConvergenceVerdict { Convergent, Divergent };
enum class ConvergenceMethod { Geometric, Power, Ratio, Term, Leibniz };
struct SeriesConvergence {
    ConvergenceVerdict verdict;
    ConvergenceMethod method;
    std::vector<semantics::Condition> conditions;
};
struct SequenceLimit {
    Expression value;
    std::vector<semantics::Condition> conditions;
};

/* The index ranges over the positive integer tail; finitely many initial
 * singularities do not affect these results. Empty optional means undecided,
 * not divergent. Leibniz proves ordinary, not necessarily absolute, convergence.
 * Conditions qualify the recognized mathematical statement. */
LMCAS_KERNEL_API Outcome<std::optional<SeriesRadius>> convergence_radius(
    Expression coefficient, Expression index, Context &context);
/* This nonempty list denotes the complete finite polynomial, never an
 * unspecified infinite tail. Coefficients must be independent of variable. */
LMCAS_KERNEL_API Outcome<std::optional<SeriesRadius>> convergence_radius(
    const std::vector<Expression> &coefficients, Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<SeriesConvergence>> convergence_test(
    Expression term, Expression index, Context &context);
/* Upper/lower limits require a real sequence on an integer tail. Values may
 * be signed infinity; a failed continuous real limit alone proves nothing
 * about its integer subsequence. */
LMCAS_KERNEL_API Outcome<std::optional<SequenceLimit>> lim_sup(
    Expression term, Expression index, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<SequenceLimit>> lim_inf(
    Expression term, Expression index, Context &context);

} // namespace lmcas::analysis
