#pragma once

#include <lmcas/summation.hpp>

namespace lmcas::calculus {
// The caller handles empty ranges and requires integer bounds. A formal
// telescoper alone is insufficient: both the edges and recurrence must close.
std::optional<Expression> zeilberger_sum(const Expression &body, const IntegerRange &range, Context &context);
} // namespace lmcas::calculus
