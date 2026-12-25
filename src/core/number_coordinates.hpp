#pragma once

#include "number.hpp"
#include <algorithm>
#include <lmmc/decimal_inspect.h>

namespace lmcas::detail {

inline constexpr std::int64_t coordinate_guard = 8;

// Keep p significant digits in the spacing, not just in each coordinate.
inline std::int64_t coordinate_precision(const Number &a, const Number &b,
                                         std::int64_t precision, Execution &execution) {
    const auto scale = [&](const Number &value) {
        const auto parts = NumberNumericAccess::lower(value, precision, execution);
        const auto *n = parts.numerator.get();
        const auto digits = parts.denominator ? lmmc_decimal_digits(parts.denominator.get()) : 1;
        return lmmc_decimal_exponent(n) + static_cast<std::int64_t>(lmmc_decimal_digits(n)) -
            static_cast<std::int64_t>(digits);
    };
    std::int64_t extra = coordinate_guard;
    if (!a.is_zero() && !b.is_zero() && a.is_negative() == b.is_negative()) {
        const auto left = scale(a), right = scale(b);
        // A rational's digit-count estimate can be one decade high. Avoid
        // expanding a compact decimal against a far smaller rational.
        if (std::max(left, right) - std::min(left, right) <= 2) {
            Execution work(execution.context(), execution.policy());
            auto width = Number::subtract(b, a, work);
            if (!width) throw width.error();
            if (!width.value().is_zero())
                extra += std::max<std::int64_t>(0, std::max(left, right) - scale(width.value()));
        }
    }
    if (precision > LMMC_DECIMAL_MAX_PRECISION - extra)
        throw Failure{ErrorCode::ResourceLimit, "coordinate precision exceeds decimal limit"};
    return precision + extra;
}

} // namespace lmcas::detail
