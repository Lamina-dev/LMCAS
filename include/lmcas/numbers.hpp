#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::numbers {

struct IntegerDivision { Expression quotient; Expression remainder; };
struct RationalParts { Expression numerator; Expression denominator; };

LMCAS_KERNEL_API Outcome<Expression> from_unsigned(std::uint64_t value, Context &context);
/* Concrete scalar syntax excludes free symbols and uninterpreted calls, even under assumptions. */
LMCAS_KERNEL_API Outcome<bool> is_concrete_scalar(Expression value, Context &context);
/* Stored approximate integers are accepted without rounding; unresolved values return empty. */
LMCAS_KERNEL_API Outcome<std::optional<std::int64_t>> to_int64(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<std::uint64_t>> to_uint64(Expression value, Context &context);
/* Reduced exact ratio of a closed finite real value, including its stored approximate payload. */
LMCAS_KERNEL_API Outcome<RationalParts> rational_parts(Expression value, Context &context);
/* Closed integer inputs use their actual stored values; integer results are exact. */
LMCAS_KERNEL_API Outcome<IntegerDivision> divmod(Expression dividend, Expression divisor, Context &context);
LMCAS_KERNEL_API Outcome<Expression> integer_sqrt(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> gcd(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> lcm(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> power_mod(Expression base, Expression exponent, Expression modulus, Context &context);
LMCAS_KERNEL_API Outcome<Expression> shift_left(Expression value, Expression count, Context &context);
LMCAS_KERNEL_API Outcome<Expression> shift_right(Expression value, Expression count, Context &context);
LMCAS_KERNEL_API Outcome<std::size_t> bit_length(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::size_t> trailing_zeros(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<bool> is_perfect_square(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Proof> is_prime(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> factorial(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> permutations(Expression total, Expression selected, Context &context);
LMCAS_KERNEL_API Outcome<Expression> combinations(Expression total, Expression selected, Context &context);
LMCAS_KERNEL_API Outcome<Expression> multinomial(Expression total, const std::vector<Expression> &groups, Context &context);

} // namespace lmcas::numbers
