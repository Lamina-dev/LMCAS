#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::analysis {

/* Projections and arithmetic use the ordinary complex scalar Expression.
 * Unknown domain prerequisites are retained, not silently assumed. */
LMCAS_KERNEL_API Outcome<semantics::Result> real_part(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> imag_part(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> conjugate(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> complex_add(Expression a, Expression b, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> complex_subtract(Expression a, Expression b, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> complex_multiply(Expression a, Expression b, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> complex_divide(Expression a, Expression b, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> modulus(Expression value, Context &context);
/* Principal argument, including the stored signed-zero side of a branch cut.
 * Zero has no argument. */
LMCAS_KERNEL_API Outcome<semantics::Result> argument(Expression value, Context &context);
/* r*(cos(theta)+i*sin(theta)); r and theta are finite real scalars.
 * Signed radii are allowed, as in r*exp(i*theta). */
LMCAS_KERNEL_API Outcome<semantics::Result> polar_form(Expression radius, Expression angle, Context &context);

struct ComplexRoots {
    std::vector<Expression> values;
    std::vector<semantics::Condition> conditions;
};
/* Exactly degree entries, including degree copies of zero for a zero radicand.
 * Entry k is the principal root times exp(2*pi*i*k/degree). */
LMCAS_KERNEL_API Outcome<ComplexRoots> nth_roots(Expression value, std::size_t degree, Context &context);
/* Two roots in (+sqrt(discriminant), -sqrt(discriminant)) formula order,
 * retaining multiplicity. Complex coefficients are allowed; a must be nonzero. */
LMCAS_KERNEL_API Outcome<ComplexRoots> quadratic_roots(
    Expression a, Expression b, Expression c, Context &context);

/* Loci are equations in a complex symbol, not its restriction to the real axis.
 * Coincident bisector endpoints describe the whole plane. */
LMCAS_KERNEL_API Outcome<semantics::Result> circle_locus(
    Expression center, Expression radius, Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> perpendicular_bisector_locus(
    Expression a, Expression b, Expression variable, Context &context);
/** Locus |z-a| = ratio*|z-b| for a nonnegative real ratio. Returns the
 * circle in center-radius form when ratio differs from one, retaining the
 * distance equation if the bisector case cannot be excluded. */
LMCAS_KERNEL_API Outcome<semantics::Result> distance_ratio_locus(
    Expression a, Expression b, Expression ratio, Expression variable, Context &context);

/* Uses full-germ Laurent metadata, independent of a guessed pole order.
 * Empty optional denotes an unrecognized germ, not a zero residue. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> residue(
    Expression value, Expression variable, Expression center, Context &context);
/* Integral of f(z)/(z-center)^order around a positively oriented simple loop
 * enclosing center once. The caller supplies a contour on whose interior f is
 * holomorphic; this operation checks the local germ at center. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> cauchy_integral(
    Expression value, Expression variable, Expression center, std::size_t order, Context &context);
/** Integral of a rational function around |variable-center| = radius once
 * counterclockwise. Radius must be positive. An undefined point on the
 * circle fails with Domain; uncertified pole locations return no result. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> circle_integral(
    Expression value, Expression variable, Expression center, Expression radius, Context &context);
/* Local holomorphy in the complex variable, on the returned conditions.
 * Unsupported differentiability is Undetermined; it is not disproved. */
LMCAS_KERNEL_API Outcome<semantics::Proof> is_analytic(
    Expression value, Expression variable, Context &context);
} // namespace lmcas::analysis
