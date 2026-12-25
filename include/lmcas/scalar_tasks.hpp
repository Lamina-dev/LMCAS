#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::scalar {

enum class ConstantSource { Exact, Measured, Reference };
struct ConstantMetadata {
    std::string_view name;
    std::string_view decimal;
    std::string_view unit;
    ConstantSource source;
    std::int64_t precision;
};

/* Catalogue order and metadata have static storage. Physical constants return
 * scalar coefficients; units are metadata, not implicit quantity annotations.
 * Measured/reference payloads are retained verbatim at their declared precision.
 * constant() also accepts the exact mathematical names pi, e, phi and i. */
LMCAS_KERNEL_API std::size_t constant_count() noexcept;
LMCAS_KERNEL_API const ConstantMetadata *constant_metadata(std::size_t index) noexcept;
LMCAS_KERNEL_API const ConstantMetadata *find_constant(std::string_view name) noexcept;
LMCAS_KERNEL_API Outcome<Expression> constant(std::string_view name, Context &context);
LMCAS_KERNEL_API Outcome<Expression> pi(Context &context);
LMCAS_KERNEL_API Outcome<Expression> euler_number(Context &context);
LMCAS_KERNEL_API Outcome<Expression> golden_ratio(Context &context);
LMCAS_KERNEL_API Outcome<Expression> imaginary_unit(Context &context);

enum class Classification { Finite, Infinite };
/* Undefined expressions fail; an empty classification is an unresolved proof.
 * Kernel numbers admit finite values and signed infinities, not NaN payloads. */
LMCAS_KERNEL_API Outcome<std::optional<Classification>> classify(Expression value, Context &context);

/* Empty results mean a required real/domain/order premise remains unproved.
 * Clamp requires finite real operands and lower <= upper; it retains unresolved
 * selection as min(max(value,lower),upper), with participating precision. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> clamp(
    Expression value, Expression lower, Expression upper, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> polar(
    Expression radius, Expression angle, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> hypot(
    Expression left, Expression right, Context &context);

/** Principal change of base. A finite positive base uses the registered Log
 * operation; other bases retain the quotient of principal logarithms. */
LMCAS_KERNEL_API Outcome<Expression> log(Expression value, Expression base, Context &context);
LMCAS_KERNEL_API Outcome<Expression> log2(Expression value, Context &context);
/** Round each arithmetic step, including the two logarithms and division
 * in a change of base, at the given decimal precision. */
LMCAS_KERNEL_API Outcome<Expression> approximate_step(Expression value, std::int64_t precision, Context &context);

/* Absolute tolerance on extended-real operands. Epsilon must be finite and
 * nonnegative. Equal signed infinities compare equal; opposite infinities do not.
 * Empty means the operands' domain or the comparison is unresolved. */
LMCAS_KERNEL_API Outcome<std::optional<bool>> approximately_equal(
    Expression left, Expression right, Expression epsilon, Context &context);

} // namespace lmcas::scalar
