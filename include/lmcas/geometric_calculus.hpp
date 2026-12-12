#pragma once

#include <lmcas/calculus.hpp>

namespace lmcas::calculus {

/* Curves and their independent coordinates are real. Undefined profiles and
 * zero parametric speed fail with Domain; unrecognized derivatives return an
 * empty optional. Pointwise domain premises remain in conditional results. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> curvature(
    Expression value, Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> curvature_parametric(
    Expression x, Expression y, Expression parameter, Context &context);

struct InflectionCandidates {
    std::vector<Expression> values;
    std::vector<semantics::Condition> conditions;
};

/* Complete finite real zeros of the second derivative at which the original
 * curve and both derivatives are defined. These are candidates, not proofs of
 * concavity changes (x^4 retains zero). An empty values vector is a proved
 * empty set; an empty optional means enumeration is unknown or nonfinite. */
LMCAS_KERNEL_API Outcome<std::optional<InflectionCandidates>> inflection_candidates(
    Expression value, Expression variable, Context &context);

/* Real abscissas where the second derivative changes sign through zero.
 * Requires a polynomial sign chart, possibly after removing a factor of
 * known strict sign. An empty optional means the chart is unresolved. */
LMCAS_KERNEL_API Outcome<std::optional<InflectionCandidates>> inflection_points(
    Expression value, Expression variable, Context &context);

/* These are oriented real definite integrals: reversing bounds negates the
 * result. No numerical fallback is used. Unproved domain-wide regularity or
 * an unresolved definite integral returns an empty optional; pointwise
 * premises involving the integration variable never escape as global facts. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> arc_length(
    Expression value, IntegrationDomain domain, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> volume_of_revolution(
    Expression value, IntegrationDomain domain, Context &context);

enum class RevolutionAxis { Independent, Dependent };

/* The radius is abs(value) about the independent axis, abs(domain.variable)
 * about the dependent axis. Pi is the exact expression acos(-1). */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> surface_area_of_revolution(
    Expression value, IntegrationDomain domain, RevolutionAxis axis, Context &context);

} // namespace lmcas::calculus
