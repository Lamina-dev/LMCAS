#pragma once

#include <lmcas/semantics.hpp>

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
/* Apply exact trigonometric identities and collect the resulting polynomial
 * terms, retaining source-domain conditions and explicit rounding boundaries. */
LMCAS_KERNEL_API Outcome<semantics::Result> simplify_trigonometric(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> polynomial_gcd(
    Expression left, Expression right, Context &context);

} // namespace lmcas::algebra
