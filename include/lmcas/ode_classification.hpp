#pragma once

#include <lmcas/semantics.hpp>

#include <optional>
#include <variant>

namespace lmcas::ode {

enum class FirstOrderKind { Separable, Linear, Homogeneous, Bernoulli };
struct SeparatedFactors { Expression x_factor; Expression y_factor; };
/* rhs = q - p*y. */
struct LinearCoefficients { Expression p; Expression q; };
struct Homogeneous {};
/* rhs = q*y^exponent - p*y; real recognition admits exact rational exponents,
 * complex recognition admits integers. Zero and one use the linear form. */
struct BernoulliCoefficients { Expression p; Expression q; Expression exponent; };
using FirstOrderForm = std::variant<SeparatedFactors, LinearCoefficients, Homogeneous, BernoulliCoefficients>;
struct FirstOrderClassification {
    FirstOrderForm form;
    std::vector<semantics::Condition> conditions;
};

/* Recognition is independent of primitive/solver availability. Variables must
 * be distinct Symbols in the selected Real/Complex domain (Real by default).
 * Complex includes real points; other BindingDomain values are InvalidArgument.
 * Finite complex coefficients are preserved. Homogeneous means degree zero
 * along rays in that region, proved by Euler's identity.
 * Empty optional means unrecognized, not a proof that no such form exists.
 * Stored approximate Number leaves are read at their exact stored value before
 * symbolic arithmetic; extracted coefficients are exact. Explicit Approximate
 * and RoundResult operations remain unsupported. Bernoulli exponents
 * are classified by their complete stored value. */
LMCAS_KERNEL_API Outcome<std::optional<FirstOrderClassification>> recognize_first_order(
    FirstOrderKind kind, Expression rhs, Expression x, Expression y, Context &context,
    BindingDomain domain = BindingDomain::Real);
/* Priority: separable, linear, homogeneous, Bernoulli. */
LMCAS_KERNEL_API Outcome<std::optional<FirstOrderClassification>> classify_first_order(
    Expression rhs, Expression x, Expression y, Context &context, BindingDomain domain = BindingDomain::Real);

struct ExactClassification { std::vector<semantics::Condition> conditions; };
/* Proves M_y = N_x without constructing a potential. */
LMCAS_KERNEL_API Outcome<std::optional<ExactClassification>> recognize_exact(
    Expression m, Expression n, Expression x, Expression y, Context &context,
    BindingDomain domain = BindingDomain::Real);

enum class HigherOrderKind { ConstantCoefficient, Euler };
struct HigherOrderClassification {
    HigherOrderKind kind;
    std::vector<Expression> coefficients;
    std::vector<semantics::Condition> conditions;
};
/* Descending derivative order: [a_n, ..., a_0]. Constant-coefficient recognition
 * describes the coefficient pattern, retaining leading zeros and order zero.
 * Euler inputs [a_n*x^n, ..., a_1*x, a_0] return [a_n, ..., a_0], with a nonzero
 * leading coefficient and a punctured region when derivatives are present.
 * Constant coefficients may be finite complex values; Euler coefficients retain
 * their real premises. Stored numeric leaves use the same exact snapshot
 * contract as first-order recognition. */
LMCAS_KERNEL_API Outcome<std::optional<HigherOrderClassification>> recognize_higher_order(
    HigherOrderKind kind, const std::vector<Expression> &coefficients, Expression x, Context &context);
/* Constant coefficients precede Euler coefficients. */
LMCAS_KERNEL_API Outcome<std::optional<HigherOrderClassification>> classify_higher_order(
    const std::vector<Expression> &coefficients, Expression x, Context &context);

} // namespace lmcas::ode
