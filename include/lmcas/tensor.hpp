#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::tensor {

/** Axes are zero-based. Tensors have positive rank, nonnegative extents and
 * row-major logical entries. Slices are half-open and may be empty. Reshape
 * requires contiguous storage. A matrix can be used as a rank-two input. */
LMCAS_KERNEL_API Outcome<Expression> from_flat(std::vector<Expression> entries,
    std::vector<std::size_t> dimensions, Context &context);
LMCAS_KERNEL_API Outcome<Expression> from_flat(Expression entries,
    std::vector<std::size_t> dimensions, Context &context);
LMCAS_KERNEL_API Outcome<Expression> elements(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> element_at(Expression value,
    const std::vector<std::size_t> &indices, Context &context);
LMCAS_KERNEL_API Outcome<Expression> reshape(Expression value,
    std::vector<std::size_t> dimensions, Context &context);
LMCAS_KERNEL_API Outcome<Expression> permute(Expression value,
    const std::vector<std::size_t> &axes, Context &context);
LMCAS_KERNEL_API Outcome<Expression> slice(Expression value,
    const std::vector<std::size_t> &begin, const std::vector<std::size_t> &end, Context &context);

/* Arithmetic uses exact stored finite real values and rounds once at the highest
 * participating precision. Empty optional results mean unproved realness/order.
 * Full contraction retains the historical one-element tensor shape {1}. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> contract(Expression left, Expression right,
    const std::vector<std::size_t> &left_axes, const std::vector<std::size_t> &right_axes, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> mode_product(Expression value,
    Expression matrix, std::size_t axis, Context &context);
enum class Elementwise { Add, Subtract, Multiply, Divide, Power };
/** Align trailing axes; absent axes and extents of one broadcast without
 * replicating storage. A scalar can be broadcast on either side. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> elementwise(Expression left, Expression right,
    Elementwise operation, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> scale(Expression value, Expression factor, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> norm(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> sum(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> minimum(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> maximum(Expression value, Context &context);
enum class Reduction { Sum, Minimum, Maximum, Norm };
/** Reduce distinct axes of the original shape, independent of their order.
 * An empty list leaves the input unchanged. With keepdims, reduced extents
 * become one; otherwise a full reduction is scalar and rank two is a matrix.
 * Sum and norm of an empty fiber are zero; its extrema are undefined. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> reduce(Expression value, Reduction operation,
    const std::vector<std::size_t> &axes, bool keepdims, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> sum_axis(Expression value, std::size_t axis, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> sum_axis(Expression value,
    const std::vector<std::size_t> &axes, bool keepdims, Context &context);

} // namespace lmcas::tensor
