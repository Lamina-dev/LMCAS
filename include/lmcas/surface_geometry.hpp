#pragma once

#include <lmcas/affine_geometry.hpp>

namespace lmcas::geometry {

struct Surface {
    Expression value;
    std::vector<Expression> coordinates;
};

/* At point p, the gradient defines the tangent to the level F = F(p).
 * surface_normal returns its Euclidean unit normal; tangent_plane preserves the
 * unnormalized gradient and uses normal.dot(p) as the plane constant.
 * Point coordinates denote exact stored values. Derivative evaluation and
 * geometric arithmetic precede one final rounding at their participating
 * precision. Defining functions retain ordinary derivative semantics.
 * Domain conditions accompany the result; a zero gradient is Domain.
 * An empty optional preserves unresolved derivatives or component values. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> surface_normal(
    const Surface &surface, Expression point, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Plane>> tangent_plane(
    const Surface &surface, Expression point, Context &context);

} // namespace lmcas::geometry
