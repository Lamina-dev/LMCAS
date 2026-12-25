#pragma once

#include <lmcas/semantics.hpp>
#include <variant>

namespace lmcas::ode {

struct ExplicitSolution {
    Expression value;
    std::vector<Expression> parameters;
    std::vector<semantics::Condition> conditions;
};

/* On each connected region satisfying conditions, solutions are particular
 * plus an arbitrary constant linear combination of the independent basis.
 * Extensions across singularities carry their own domains. */
struct LinearFamily {
    std::vector<Expression> basis;
    Expression particular;
    std::vector<semantics::Condition> conditions;
    std::vector<ExplicitSolution> extensions{};
};

struct InconsistentInitialData {
    std::vector<semantics::Condition> conditions;
};
using LinearFit = std::variant<LinearFamily, InconsistentInitialData>;

/* data[k] specifies the kth derivative at point, starting with the value.
 * On the regular component containing point, an empty fitted basis means a
 * unique solution; otherwise its columns span the remaining freedom.
 * Reapplying the fit imposes additional point data. Dependent rows retain
 * the required compatibility equalities on symbolic data as conditions. */
LMCAS_KERNEL_API Outcome<std::optional<LinearFit>> fit_initial_conditions(
    const LinearFamily &family, Expression variable, Expression point,
    const std::vector<Expression> &data, Context &context, BindingDomain domain = BindingDomain::Real);

/* Coefficients descend from the highest derivative to the value itself.
 * Forcing is a finite sum of polynomial-times-exponential real sine/cosine
 * terms, with finite real parameters and affine phases. Exact shifted
 * characteristic operators determine resonance and polynomial amplitudes.
 * Rational characteristic polynomials support arbitrary order; symbolic
 * real coefficients support orders one and two on their nonzero-leading
 * charts. Piecewise expressions retain parameter discriminant/resonance
 * strata. Unsupported domains return no family; execution failures propagate. */
LMCAS_KERNEL_API Outcome<std::optional<LinearFamily>> constant_coefficients(
    const std::vector<Expression> &coefficients, Expression forcing,
    Expression variable, Context &context);
/* coefficient[k] multiplies x^(n-k) times the (n-k)th derivative.
 * Forcing admits products of real powers, polynomials in ln|x| and
 * sine/cosine terms with phases affine in ln|x|.
 * Real branches retain the conditions needed by their powers and logarithms. */
LMCAS_KERNEL_API Outcome<std::optional<LinearFamily>> euler_equation(
    const std::vector<Expression> &coefficients, Expression forcing,
    Expression variable, Context &context);
/* Literal descending derivative coefficients, including all factors of x.
 * Recognizes constant coefficients, Euler equations, first-order integrating
 * factors and second-order reductions by u = exp(∫p/2 dx)y, where p is the
 * normalized first-derivative coefficient. A supplied singular point requires
 * certification in the undivided equation; extendible basis elements retain
 * their free constants until the initial jet determines them. Without a
 * point, first-order equations also check an isolated real zero of the
 * leading coefficient for a regular continuation. */
LMCAS_KERNEL_API Outcome<std::optional<LinearFamily>> linear_equation(
    const std::vector<Expression> &coefficients, Expression forcing,
    Expression variable, Context &context, std::optional<Expression> point = std::nullopt);

} // namespace lmcas::ode
