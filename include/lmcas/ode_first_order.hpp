#pragma once

#include <lmcas/ode.hpp>
#include <utility>

namespace lmcas::ode {

/* Numeric leaves define the exact stored-value equation. Approximate payloads
 * retain every stored digit when producing exact coefficients and local proofs.
 * The selected Real/Complex domain applies to every symbolic coordinate and
 * its derivative/primitive operations. Complex includes real points; other
 * BindingDomain values are InvalidArgument. Real is the historical default. */

/* value = C describes a LOCAL family on each connected region satisfying
 * conditions. Real families retain explicit real-domain premises; Complex
 * families retain finite-domain premises without requiring nonreal values.
 * Equilibria and constant-ratio graphs excluded by division are separate
 * solutions, each subject only to its own conditions. This does not assert
 * uniqueness at a singularity. */
struct FirstIntegral {
    Expression value;
    std::vector<semantics::Condition> conditions;
    std::vector<ExplicitSolution> equilibria;
};

/* Local level curves and explicit branches through (point, initial).
 * A missing result does not establish nonexistence. */
struct InitialCurve {
    Expression equation;
    std::vector<Expression> parameters;
    std::vector<semantics::Condition> conditions;
    bool vertical_tangent = false;
};
LMCAS_KERNEL_API Outcome<std::optional<std::vector<InitialCurve>>> fit_initial_conditions(
    const FirstIntegral &family, Expression x, Expression y, Expression point,
    Expression initial, Context &context, BindingDomain domain = BindingDomain::Real);

/* Local integral curves of m dx + n dy = 0, not necessarily graphs over x.
 * Initial data are the coordinates (x0,y0). A vertical_tangent certifies
 * n(x0,y0)=0 and m(x0,y0) != 0; a false flag makes no tangent assertion.
 * Free constants in unfitted curves are listed in parameters. For real
 * autonomous quadratic graphs with a certified discriminant sign the fitted
 * graph conditions restrict x to the maximal component through x0. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<InitialCurve>>> integral_curves(
    Expression m, Expression n, Expression x, Expression y, Context &context,
    std::optional<std::pair<Expression, Expression>> initial = std::nullopt,
    BindingDomain domain = BindingDomain::Real);

struct IntegratingFactor {
    Expression value;
    std::vector<semantics::Condition> conditions;
};

/* y' + p(x)y = q(x). Unsupported real primitives return no family.
 * Complex strategies retain unresolved primitive/derivative obligations. */
LMCAS_KERNEL_API Outcome<std::optional<LinearFamily>> linear_first_order(
    Expression p, Expression q, Expression x, Context &context, BindingDomain domain = BindingDomain::Real);
/* Unit-leading second-order equation determined by the supplied independent
 * real or complex basis in the selected coordinate domain. Conditions include its
 * nonzero Wronskian. A zero Wronskian or unsupported real primitive returns
 * no family; complex strategies retain unresolved obligations. */
LMCAS_KERNEL_API Outcome<std::optional<LinearFamily>> variation_of_parameters(
    Expression y1, Expression y2, Expression forcing, Expression x, Context &context,
    BindingDomain domain = BindingDomain::Real);
/* y' = rhs(x,y). Independent and dependent variables must be distinct Symbols. */
LMCAS_KERNEL_API Outcome<std::optional<FirstIntegral>> separable(
    Expression rhs, Expression x, Expression y, Context &context, BindingDomain domain = BindingDomain::Real);
LMCAS_KERNEL_API Outcome<std::optional<FirstIntegral>> homogeneous(
    Expression rhs, Expression x, Expression y, Context &context, BindingDomain domain = BindingDomain::Real);
/* y' + p(x)y = q(x)y^exponent, using v=y^(1-exponent). Exponents 0 and 1
 * belong to the linear task and are InvalidArgument here. */
LMCAS_KERNEL_API Outcome<std::optional<FirstIntegral>> bernoulli(
    Expression p, Expression q, std::int64_t exponent,
    Expression x, Expression y, Context &context, BindingDomain domain = BindingDomain::Real);

/* The principal complex branch of the Bernoulli family, parameterized by the
 * supplied fresh finite constant. Exponents zero and one belong to the linear
 * task. Domain selects the coordinate and coefficient strategy, not a different
 * root convention: the result still uses the principal complex power.
 * Conditions retain domain, branch and differential-residual obligations. */
LMCAS_KERNEL_API Outcome<std::optional<ExplicitSolution>> bernoulli_solution(
    Expression p, Expression q, std::int64_t exponent,
    Expression x, Expression constant, Context &context, BindingDomain domain = BindingDomain::Real);
/* m dx + n dy = 0. Exact potentials, or potentials after a proved integrating
 * factor depending on x alone or y alone. Exactness is a symbolic identity. */
LMCAS_KERNEL_API Outcome<std::optional<FirstIntegral>> exact_equation(
    Expression m, Expression n, Expression x, Expression y, Context &context,
    BindingDomain domain = BindingDomain::Real);
/* Weighted exactness certifies a nonzero local factor, including products of
 * a one-variable factor with the multiplier of a power substitution.
 * An empty optional means that factor recognition was undecided. */
LMCAS_KERNEL_API Outcome<std::optional<IntegratingFactor>> integrating_factor(
    Expression m, Expression n, Expression x, Expression y, Context &context,
    BindingDomain domain = BindingDomain::Real);

} // namespace lmcas::ode
