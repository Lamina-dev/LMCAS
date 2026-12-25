#pragma once

#include "core/expression_internal.hpp"

namespace lmcas::detail {
// A null base denotes Log10. Only exact, positive rational operands are reduced.
Outcome<std::optional<Expression>> exact_log_image(
    const Expression &argument, const Expression *base, Execution &execution);

Outcome<std::optional<Expression>> round_closed_real(
    const Expression &value, std::int64_t precision, Execution &execution, bool rational_only = false);
Outcome<std::optional<Expression>> adaptive_approximation(
    const Expression &value, std::int64_t precision, Execution &execution);
Outcome<std::optional<Expression>> round_closed_complex(
    const Expression &value, std::int64_t precision, Execution &execution, bool before_reduction = false);
/* A single pass can separate closed values without assuming they are distinct. */
Outcome<std::optional<int>> enclose_closed_real_sign(
    const Expression &value, Execution &execution, bool refine = true);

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
