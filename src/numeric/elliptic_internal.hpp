#pragma once

#include "core/number.hpp"

namespace lmcas::detail {
// The third-kind characteristic is zero for F and E. An empty enclosure
// leaves paths not certified real and pole-free unevaluated.
Outcome<std::optional<std::array<Number, 2>>> enclose_elliptic(Function function,
    const Number &phi_lo, const Number &phi_hi, const Number &m_lo, const Number &m_hi,
    const Number &n_lo, const Number &n_hi, std::int64_t precision, Execution &down, Execution &up);
} // namespace lmcas::detail
