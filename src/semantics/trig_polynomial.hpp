#pragma once

#include "core/expression_internal.hpp"

namespace lmcas::semantics::detail {

std::optional<Expression> trig_polynomial(const Expression &value, lmcas::detail::Execution &execution);
bool trig_identity(const Expression &left, const Expression &right, lmcas::detail::Execution &execution);
// Zero denotes a constant. Otherwise the returned angle has the same period as the polynomial.
std::optional<Expression> fundamental_angle(const Expression &value, const Expression &variable, bool up_to_sign,
    lmcas::detail::Execution &execution);

} // namespace lmcas::semantics::detail
