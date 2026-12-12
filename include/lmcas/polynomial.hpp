#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::algebra {

enum class CoefficientDomain { Integer, Rational, Symbolic };

struct PolynomialValue {
    Expression expression;
    std::vector<semantics::Condition> conditions;
};
/* Ascending order; empty means zero. An undecided leading coefficient gives
 * a degree bound, which can decrease after parameter specialization. */
struct PolynomialCoefficients {
    std::vector<Expression> coefficients;
    std::vector<semantics::Condition> conditions;
};
struct PolynomialDivision {
    Expression quotient;
    Expression remainder;
    std::vector<semantics::Condition> conditions;
};
struct PolynomialPseudoDivision {
    Expression quotient;
    Expression remainder;
    Expression multiplier;
    std::vector<semantics::Condition> conditions;
};
struct PolynomialFactor {
    Expression expression;
    std::size_t multiplicity;
};
struct PolynomialFactorization {
    Expression coefficient;
    std::vector<PolynomialFactor> factors;
    std::vector<semantics::Condition> conditions;
};
struct RationalRoot {
    Expression expression;
    std::size_t multiplicity;
};
enum class RationalRootSet { Finite, AllRationals };
struct RationalRoots {
    RationalRootSet kind;
    std::vector<RationalRoot> roots;
    std::vector<semantics::Condition> conditions;
};

/* The variable must be a Symbol. Coefficients must be exact finite scalars
 * independent of it. Empty optional denotes unsupported syntax or coefficient
 * ring, never a zero polynomial. Integer division/monic return empty when
 * their coefficients would leave Z; pseudo-division remains in the input ring.
 * Symbolic field answers carry every required generic-case premise. */
LMCAS_KERNEL_API Outcome<PolynomialValue> polynomial(std::vector<Expression> coefficients, Expression variable,
                                                    CoefficientDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<PolynomialCoefficients>> coefficients(Expression expression, Expression variable,
                                                                           CoefficientDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<PolynomialDivision>> div_mod(Expression dividend, Expression divisor,
    Expression variable, CoefficientDomain domain, Context &context);
/* multiplier * dividend = quotient * divisor + remainder. The multiplier
 * records the scaling actually performed, including degree skips. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialPseudoDivision>> pseudo_divide(Expression dividend, Expression divisor,
    Expression variable, CoefficientDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<PolynomialValue>> content(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<PolynomialValue>> primitive_part(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<PolynomialValue>> monic(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context);
/* Integer gcd has positive leading coefficient and retains the gcd of contents;
 * field gcd is monic, including gcd(f, 0). gcd(0, 0) is zero. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialValue>> gcd(Expression left, Expression right, Expression variable,
    CoefficientDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<PolynomialValue>> square_free_part(Expression expression, Expression variable,
    CoefficientDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<PolynomialValue>> resultant(Expression left, Expression right, Expression variable,
    CoefficientDomain domain, Context &context);
/* Rational square-free factors are monic; coefficient retains the original
 * leading coefficient. Zero has coefficient zero and no factors. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialFactorization>> square_free_factor(Expression expression,
    Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<RationalRoots>> rational_roots(Expression expression, Expression variable,
    Context &context);

} // namespace lmcas::algebra
