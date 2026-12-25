#pragma once

#include <lmcas/polynomial.hpp>

namespace lmcas::algebra {

struct FiniteFactorization {
    std::uint64_t prime;
    Expression unit;
    std::vector<Expression> factors;
    /* Basis polynomials have degree below degree(input) and satisfy
     * b^p = b modulo the input. */
    std::vector<Expression> nullspace_basis;
};

struct HenselPair { Expression g, h, s, t, modulus; };
struct LiftedFactorization {
    std::uint64_t prime;
    Expression modulus;
    std::vector<Expression> factors;
};
enum class FactorizationCompleteness { Complete, Incomplete };
struct RecombinedFactorization {
    PolynomialFactorization factorization;
    Expression remaining_cofactor;
    FactorizationCompleteness completeness;
};
struct SquareFreeSplit {
    Expression square_free;
    Expression repeated_factor;
    bool had_repeated_factors;
};

/* Q[x] input; an explicit prime must preserve degree, denominators and square
 * freeness. Zero/constants have no factors or basis and a valid selected prime.
 * For nonconstant input the monic irreducible factors, times unit, reconstruct
 * the reduction. Basis dimension equals the number of factors. */
LMCAS_KERNEL_API Outcome<std::optional<FiniteFactorization>> berlekamp_factor(
    Expression polynomial, Expression variable, std::optional<std::uint64_t> prime, Context &context);

/* Factor the reduction in F_p[x], including degree drops and inseparable
 * factors. Rational denominators must be units modulo p. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialFactorization>> factor_mod(
    Expression expression, Expression variable, std::uint64_t prime, Context &context);
/* F_p[a]/(m)[x], with m irreducible after reduction modulo p. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialFactorization>> factor_mod_extension(
    Expression expression, Expression variable, std::uint64_t prime, Expression generator,
    Expression minimal_polynomial, Context &context);
/* Q[a]/(m)[x], with a a separate symbol and m irreducible over Q.
 * The unit and monic factors use representatives of degree below deg(m) in a. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialFactorization>> factor_extension(
    Expression expression, Expression variable, Expression generator, Expression minimal_polynomial,
    Context &context);
/* Z[x] input. Requires m>1, unit leading coefficients, deg(f)=deg(g)+deg(h),
 * deg(s)<deg(h), deg(t)<deg(g), f=g*h and s*g+t*h=1 modulo m.
 * Returns both identities modulo m^2, with symmetric integer coefficients. */
LMCAS_KERNEL_API Outcome<std::optional<HenselPair>> two_factor_lift(
    Expression polynomial, Expression variable, const HenselPair &pair, Context &context);
/* Seeds must multiply to the integer input modulo p, including its unit;
 * Berlekamp's unit can be multiplied into one seed. Nonzero constant unit
 * seeds are allowed. Absence of exponent chooses p^k above a rigorous bound.
 * Explicit k must be positive. Output coefficients lie in [-m/2,m/2). */
LMCAS_KERNEL_API Outcome<std::optional<LiftedFactorization>> hensel_lift(
    Expression polynomial, const std::vector<Expression> &factors, Expression variable,
    std::uint64_t prime, std::optional<std::size_t> exponent, Context &context);
/* The lifted product must equal D*f modulo p^k, where D is the least common
 * denominator of the Q[x] input. The exact identity is always
 * f = coefficient * product(factor^multiplicity) * remaining_cofactor.
 * Complete certifies irreducibility of every factor and has cofactor one.
 * Insufficient reconstruction height or composite seeds cannot certify an
 * unsplit cofactor; Incomplete still returns any exact divisors found.
 * Resource exhaustion is an execution failure, not mathematical Incomplete. */
LMCAS_KERNEL_API Outcome<std::optional<RecombinedFactorization>> zassenhaus_combine(
    Expression polynomial, const LiftedFactorization &lifted, Expression variable, Context &context);
/* Retains the original unit: f = square_free * repeated_factor. */
LMCAS_KERNEL_API Outcome<std::optional<SquareFreeSplit>> square_free_split(
    Expression polynomial, Expression variable, Context &context);

/* Complete Q[x] factorization with monic factors and the original leading
 * coefficient (or the input itself for zero/constants). Multiplicities are
 * retained; coefficient * product(factor^multiplicity) * remaining_cofactor
 * reconstructs the input. Complete certifies every factor irreducible and
 * cofactor one; a low-level Incomplete remains explicit. Empty optional uses
 * the polynomial owner's unsupported-syntax/coefficient-ring convention. */
LMCAS_KERNEL_API Outcome<std::optional<RecombinedFactorization>> factor_polynomial(
    Expression expression, Expression variable, Context &context);

} // namespace lmcas::algebra
