#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::algebra {

/* A distinct root of an exact Q polynomial. The dummy variable is bound during
 * recognition; square-free monic coefficients and the zero-based index define
 * identity independently of scale, repetition and the dummy's spelling.
 * Real roots come first in increasing order; nonreal roots follow in exact
 * lexicographic real/imaginary order. Nonconstant input and a valid distinct-root
 * index are required. Unsupported coefficient rings return empty optional.
 * The result uses the ordinary immutable graph, codecs, proof queries and
 * explicit-precision approximate task. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> algebraic_root(
    Expression polynomial, Expression variable, std::size_t index, Context &context);

} // namespace lmcas::algebra
