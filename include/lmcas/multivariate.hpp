#pragma once

#include <lmcas/ideals.hpp>
#include <lmcas/rules.hpp>

namespace lmcas::algebra {

struct MultivariateTerm { Expression coefficient; Expression monomial; };
struct MultivariateProperties {
    Expression total_degree;
    std::vector<Expression> degrees;
    bool zero, constant, univariate, homogeneous;
    std::size_t terms;
};
struct MultivariateEvaluation { Expression expression; std::vector<Expression> variables; };
struct UnivariateProjection {
    std::optional<Expression> variable;
    std::vector<Expression> coefficients;
};

/* Exact Q[variables], with distinct Symbol variables and an explicit monomial
 * order. Empty optional means unsupported syntax or coefficients. Arithmetic
 * uses the expression constructors followed by multivariate_polynomial;
 * neither undeclared symbols nor approximate zero/one enter this ring. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multivariate_polynomial(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<std::vector<MultivariateTerm>>> multivariate_terms(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);
/* Zero has degree -1 in every declared variable. Zero and constants are both
 * homogeneous and univariate. Degrees follow the unchanged declared list. */
LMCAS_KERNEL_API Outcome<std::optional<MultivariateProperties>> multivariate_properties(Expression expression,
    const std::vector<Expression> &variables, Context &context);
/* An absent variable leaves the whole polynomial as its coefficient. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multivariate_leading_coefficient(Expression expression,
    Expression variable, const std::vector<Expression> &variables, Context &context);
/* Zero divisor and nondivisibility are Domain errors, not unsupported rings. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> divide_exact(Expression dividend, Expression divisor,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);
/* Positive rational content; content(0)=0. Nonzero primitive parts have
 * positive leading coefficient in the requested monomial order. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multivariate_content(Expression expression,
    const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multivariate_primitive_part(Expression expression,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);
/* gcd(0,0)=0. A single zero input returns the other's positive-leading
 * numeric primitive part. Two nonzero inputs retain their rational content
 * GCD: the polynomial factor is monic when both are univariate in the same
 * active variable, and positive-leading numeric-primitive otherwise. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multivariate_gcd(Expression a, Expression b,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);
/* Content in a main variable is a coefficient-polynomial GCD, not numeric
 * content. It is positive-leading in Lex order unless the main variable is
 * absent or inactive, when the original value, including sign, is returned.
 * These overloads preserve expression = content * part in every order. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multivariate_content(Expression expression,
    Expression main_variable, const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multivariate_primitive_part(Expression expression,
    Expression main_variable, const std::vector<Expression> &variables, MonomialOrder order, Context &context);
struct MultivariateSquareFreeDecomposition {
    Expression coefficient;
    std::vector<Expression> components;
};
/* expression = coefficient * product(components[i]^(i+1)). Components are
 * positive-leading numeric-primitive, with intervening ones retained.
 * The coefficient includes all main-variable-independent factors and units.
 * Zero and polynomials independent of the main variable have no components. */
LMCAS_KERNEL_API Outcome<std::optional<MultivariateSquareFreeDecomposition>>
multivariate_square_free_decompose(Expression expression, Expression main_variable,
    const std::vector<Expression> &variables, Context &context);
/* Simultaneous exact rational scalar rules keyed by Symbols. Supplied declared
 * variables are removed, absent names ignored; conflicts follow substitute. */
LMCAS_KERNEL_API Outcome<std::optional<MultivariateEvaluation>> multivariate_evaluate(Expression expression,
    const std::vector<Rule> &replacements, const std::vector<Expression> &variables,
    MonomialOrder order, Context &context);
/* Ascending dense coefficients; zero is empty and constants have no active
 * variable. More than one active variable is Domain. Reconstruct with
 * polynomial(coefficients, variable, CoefficientDomain::Rational, context);
 * display uses the ordinary expression display task. */
LMCAS_KERNEL_API Outcome<std::optional<UnivariateProjection>> to_univariate(Expression expression,
    const std::vector<Expression> &variables, Context &context);

} // namespace lmcas::algebra
