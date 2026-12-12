#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::geometry {

/* Vector-shaped inputs are evaluated to components. Products are bilinear.
 * Dot accepts equal dimensions, including empty vectors; cross and mixed require dimension 3.
 * Exact inputs stay exact. Approximate inputs denote their stored values: all
 * intermediates are exact and final components round once at the maximum input
 * precision. Unresolved component or approximate evaluation returns an empty optional.
 * Conditional results retain the input-domain and nonzero-denominator premises.
 * Proven invalid domains fail; incompatible shapes are InvalidArgument. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> dot(Expression a, Expression b, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> cross(Expression a, Expression b, Context &context);
/* project(a,b) = (a.b / b.b) b; scalar_project(a,b) = a.b / sqrt(b.b),
 * using the principal complex square root. As in the historical vector API,
 * a proved zero b.b gives the zero vector for project, including complex
 * isotropic directions, but is a Domain error for scalar_project. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> project(Expression a, Expression b, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> scalar_project(Expression a, Expression b, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> mixed(
    Expression a, Expression b, Expression c, Context &context);

} // namespace lmcas::geometry
