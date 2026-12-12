#pragma once

#include "expression_internal.hpp"

namespace lmcas::detail {
Outcome<std::optional<Expression>> round_closed_real(
    const Expression &value, std::int64_t precision, Execution &execution);
Outcome<std::optional<int>> enclose_closed_real_sign(const Expression &value, Execution &execution);

Outcome<double> export_closed_real(const Expression &value, Execution &execution);

/* A nonempty enclosure certifies finite-real continuity on the entire closed
 * interval. Unsupported syntax and unresolved domain boundaries return empty;
 * execution and numerical-range failures remain failures. Bounds are exact
 * values, including the fixed payload of stored approximate leaves. */
Outcome<std::optional<std::array<Expression, 2>>> enclose_real_interval(
    const Expression &value, const Expression &variable,
    const Expression &lower, const Expression &upper,
    std::int64_t precision, Execution &execution);
} // namespace lmcas::detail
