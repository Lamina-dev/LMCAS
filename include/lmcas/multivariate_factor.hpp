#pragma once

#include <lmcas/factorization.hpp>
#include <lmcas/multivariate.hpp>

namespace lmcas::algebra {

struct MultivariateFactor { Expression expression; Expression multiplicity; };
struct MultivariateFactorization {
    Expression coefficient;
    std::vector<MultivariateFactor> factors;
    Expression remaining_cofactor;
    FactorizationCompleteness completeness;
};

/* Exact Q[variables], with distinct Symbol variables and an explicit order.
 * input = coefficient * product(factor^multiplicity) * remaining_cofactor.
 * Factors are positive-leading numeric-primitive; multiplicities are exact
 * positive integers, including sparse exponents beyond machine integer range.
 * Complete certifies irreducibility and cofactor one. Zero/constants have no
 * factors and retain their scalar coefficient. Unsupported rings return empty;
 * execution failure is never mathematical Incomplete. Ordering is deterministic
 * for a fixed variable list and monomial order, not a presentation sort. */
LMCAS_KERNEL_API Outcome<std::optional<MultivariateFactorization>> factor_multivariate(
    Expression expression, const std::vector<Expression> &variables, MonomialOrder order, Context &context);

struct DifferenceOfSquares { Expression left, right; };
struct BinomialDifference { Expression left, right, exponent; };
struct CommonMonomial { Expression factor, remainder; };

/* Two monomials with rational square coefficients and even exponents:
 * input = left^2 - right^2. Absent patterns and unsupported rings are empty. */
LMCAS_KERNEL_API Outcome<std::optional<DifferenceOfSquares>> difference_of_squares(
    Expression expression, const std::vector<Expression> &variables, MonomialOrder order, Context &context);
/* Pure powers of distinct variables with coefficients +1,-1 and equal
 * integer exponent >1: input = left^exponent - right^exponent. */
LMCAS_KERNEL_API Outcome<std::optional<BinomialDifference>> binomial_difference(
    Expression expression, const std::vector<Expression> &variables, MonomialOrder order, Context &context);
/* input = factor * remainder; factor is the coefficient-one monomial GCD.
 * Zero, constants and trivial GCDs retain the historical factor-one witness.
 * Only unsupported rings return empty. */
LMCAS_KERNEL_API Outcome<std::optional<CommonMonomial>> common_monomial(
    Expression expression, const std::vector<Expression> &variables, MonomialOrder order, Context &context);

} // namespace lmcas::algebra
