#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::tensor {

/* Positive dimensions, row-major logical entries. Views retain immutable storage;
 * reshape requires contiguous storage. Slices are nonempty half-open ranges. */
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
LMCAS_KERNEL_API Outcome<std::optional<Expression>> elementwise(Expression left, Expression right,
    Elementwise operation, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> scale(Expression value, Expression factor, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> norm(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> sum(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> minimum(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> maximum(Expression value, Context &context);
/* Sum-axis removes the axis; rank-three inputs produce a Matrix, and rank-one inputs shape {1}. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> sum_axis(Expression value, std::size_t axis, Context &context);

} // namespace lmcas::tensor
