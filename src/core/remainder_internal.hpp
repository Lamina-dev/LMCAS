#pragma once

#include "expression_internal.hpp"

namespace lmcas::detail {
Outcome<Expression> remainder(Expression dividend, Expression divisor,
    Execution &execution, bool expand_closed);
} // namespace lmcas::detail
