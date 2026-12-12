#pragma once

#include <string>
#include <string_view>
#include <lmcas/numbers.hpp>

namespace lmcas::numbers {

/* Strict finite decimal literals, with optional repeating digits and exponent:
 * .5, 5., 0.(3), 1.2(34), -0.0(9), 0.(3)e1. No whitespace or fractions. */
LMCAS_KERNEL_API Outcome<Expression> parse_rational(std::string_view text, Context &context);
/* Exact actual-value expansion; the shortest period is enclosed in parentheses. */
LMCAS_KERNEL_API Outcome<std::string> decimal_expansion(Expression value, Context &context);
/* Truncate toward zero at a decimal place, not at a significant-digit precision.
 * Positive places retain fractional digits; negative places discard integer digits.
 * Rendering omits trailing fractional zeros and never emits negative zero. */
LMCAS_KERNEL_API Outcome<std::string> decimal_expansion(Expression value, std::int64_t places, Context &context);
LMCAS_KERNEL_API Outcome<Expression> truncate_decimal(Expression value, std::int64_t places, Context &context);

} // namespace lmcas::numbers
