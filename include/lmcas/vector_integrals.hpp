#pragma once

#include <lmcas/calculus.hpp>

namespace lmcas::calculus {

/* Steps apply innermost first. Each variable binds only its integrand; bounds
 * retain their outer lexical scope, including repeated binder names. An empty
 * list evaluates the original value on its domain. Unresolved work retains the
 * complete nested Integral, not a partially integrated expression. */
LMCAS_KERNEL_API Outcome<semantics::Result> integrate_multiple(
    Expression value, const std::vector<IntegrationDomain> &steps, Context &context);

/* Coordinates are ordered distinct Symbols. Curves have two or three scalar
 * components, surfaces three. Parameters and Euclidean coordinates are real.
 * Substitution is simultaneous and capture-avoiding. Scalar measures use the
 * speed/normal norm; vector measures use the oriented tangent/normal.
 * Bounds remain oriented, also for scalar integrals. Degenerate tangents and
 * normals are allowed. No implicit numerical quadrature is performed.
 * Unknown derivatives and whole-domain premises retain a complete Integral
 * task. Unrecognized scalar shapes return an empty optional; incompatible
 * dimensions and declarations fail with InvalidArgument, false domains with
 * Domain. All operations share the caller's execution budget. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> curve_integral_scalar(
    Expression field, const std::vector<Expression> &coordinates,
    Expression parametrization, IntegrationDomain parameter, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> curve_integral_vector(
    Expression field, const std::vector<Expression> &coordinates,
    Expression parametrization, IntegrationDomain parameter, Context &context);

/* The normal is r_outer cross r_inner. Integration applies inner, then outer;
 * inner bounds may depend on the outer parameter. Parameters are distinct. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> surface_integral_scalar(
    Expression field, const std::vector<Expression> &coordinates,
    Expression parametrization, IntegrationDomain outer, IntegrationDomain inner,
    Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> surface_integral_vector(
    Expression field, const std::vector<Expression> &coordinates,
    Expression parametrization, IntegrationDomain outer, IntegrationDomain inner,
    Context &context);

/* These compute the integral formulas under caller-supplied topological hypotheses.
 * The caller supplies the required piecewise smooth boundary/parametrization,
 * orientation and C1 field on a neighborhood of the region. A boundary must be
 * closed to interpret Green's signed area as enclosed area, and the divergence
 * theorem requires a closed boundary. Known singularities are not discarded
 * merely because their derivatives cancel. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> greens_theorem(
    Expression field, const std::vector<Expression> &coordinates,
    IntegrationDomain outer, IntegrationDomain inner, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> greens_theorem_area(
    Expression parametrization, IntegrationDomain parameter, Context &context);
/* Domains are outermost first and match the three coordinate declarations. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> divergence_theorem(
    Expression field, const std::vector<Expression> &coordinates,
    const std::vector<IntegrationDomain> &domains, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> stokes_theorem(
    Expression field, const std::vector<Expression> &coordinates,
    Expression parametrization, IntegrationDomain outer, IntegrationDomain inner,
    Context &context);

} // namespace lmcas::calculus
