#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::detail {

/* The same derivative rules, with undecided domain prerequisites retained as
 * conditions. Unsupported differentiability retains the complete derivative. */
Outcome<semantics::Result> differentiate_with_conditions(
    Expression derivative, Context &context);
Outcome<semantics::Result> differentiate_with_conditions(
    Expression value, Expression variable, Context &context);

/* Real-valued local domains, rather than principal-complex values along a real
 * coordinate. The complete binder retains its point and binding scope. */
Outcome<semantics::Result> differentiate_real_with_conditions(
    Expression derivative, Context &context);

} // namespace lmcas::detail
