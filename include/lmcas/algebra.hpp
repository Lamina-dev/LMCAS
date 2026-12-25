#pragma once

#include <lmcas/polynomial.hpp>

namespace lmcas::algebra {

/* Expand exact scalar products and nonnegative integer powers, preserving
 * the original domain and explicit rounding boundaries. */
LMCAS_KERNEL_API Outcome<semantics::Result> expand(Expression value, Context &context);

/* Task forms infer all free polynomial variables. Unsupported factor/cancel
 * syntax retains the input; polynomial_gcd requires exact rational polynomials
 * and returns their monic GCD (zero for two zeros). Conditional results retain
 * the original expression's domain restrictions. */
LMCAS_KERNEL_API Outcome<semantics::Result> factor(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> cancel(Expression value, Context &context);

/* Exact Q(x) input. Denominator powers have monic real linear or irreducible
 * quadratic bases; conditions retain all original holes, even after cancellation. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialValue>> real_partial_fractions(
    Expression value, Expression variable, Context &context);

struct OrderedRealRoots {
    std::vector<Expression> values;
    std::vector<semantics::Condition> conditions;
};

/* Distinct exact algebraic solutions of an equality or zero set, in increasing
 * order. Inherited conditions restrict roots or qualify the whole result as in
 * solve::equation. Empty optional means a finite, ordered answer was not established. */
LMCAS_KERNEL_API Outcome<std::optional<OrderedRealRoots>> ordered_real_roots(
    Expression equation, Expression variable, std::vector<semantics::Condition> inherited, Context &context);

struct RealAlgebraicIsolation {
    Expression minimal_polynomial;
    Expression interval;
};

/* A closed exact real algebraic value, with its monic irreducible polynomial
 * over Q and a rational open interval containing just the selected root. */
LMCAS_KERNEL_API Outcome<std::optional<RealAlgebraicIsolation>> isolate_algebraic(
    Expression value, Expression variable, Context &context);

/* Apply exact trigonometric identities and collect the resulting polynomial
 * terms, retaining source-domain conditions and explicit rounding boundaries. */
LMCAS_KERNEL_API Outcome<semantics::Result> simplify_trigonometric(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> polynomial_gcd(
    Expression left, Expression right, Context &context);

} // namespace lmcas::algebra
