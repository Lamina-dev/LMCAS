#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::geometry {

/* Repeated unnormalized scalar field action L_X f = sum_i X_i partial_i f.
 * Order zero returns f on the supplied operands' domain; the zero field is valid. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> lie_derivative(
    Expression value, const std::vector<Expression> &field,
    const std::vector<Expression> &coordinates, std::size_t order, Context &context);
/* Coefficients use lexicographic increasing coordinate subsets. The result is a
 * Vector of degree+1 coefficients, with all component premises retained together.
 * A scalar form has one coefficient; a top-degree form returns an empty Vector. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> exterior_derivative(
    const std::vector<Expression> &coefficients, std::size_t degree,
    const std::vector<Expression> &coordinates, Context &context);

} // namespace lmcas::geometry
