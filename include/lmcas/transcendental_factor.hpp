#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::algebra {

struct TranscendentalFactorization {
    std::vector<Expression> factors;
    std::vector<semantics::Condition> conditions;
};

/* The product reconstructs the input on the stated conditions. An unchanged
 * single factor is an unrefined decomposition, not functional irreducibility.
 * Approximate/nonfinite graphs and unsupported strategies return empty. */
LMCAS_KERNEL_API Outcome<std::optional<TranscendentalFactorization>> factor_transcendental(
    Expression expression, Expression variable, Context &context);

struct SubstitutionPolynomial {
    Expression atom;
    Expression variable;
    Expression polynomial;
    std::vector<semantics::Condition> conditions;
};

/* variable is a fresh Symbol; replacing it by atom reconstructs the input.
 * Coefficients are exact finite scalars independent of the original variable.
 * Integer exponential phases share an atom without changing principal branches.
 * Generic multi-atom detection belongs to algebraize(DependentCalls). */
LMCAS_KERNEL_API Outcome<std::optional<SubstitutionPolynomial>> substitution_polynomial(
    Expression expression, Expression variable, Context &context);

} // namespace lmcas::algebra
