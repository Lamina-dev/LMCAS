#pragma once

#include <lmcas/quantity.hpp>
#include "core/execution.hpp"

namespace lmcas::detail {

Outcome<void> validate_quantity_info(const units::QuantityInfo &value, Execution &execution);
Outcome<Expression> quantity_binary(ExpressionKind kind, const Expression &left,
    const Expression &right, Context &context, std::int64_t participating_precision = 0);
Outcome<Expression> quantity_negate(const Expression &value, Context &context);
/* Point comparisons scale actual stored real/complex values without rounding. */
Outcome<Expression> quantity_comparison_value(const Expression &value, Context &context);

} // namespace lmcas::detail
