#pragma once

#include <functional>
#include <lmcas/expression.hpp>

namespace lmcas::numeric {

/* Frames own immutable finite-real values and may outlive an invocation.
 * Their stored payload can contain guarded node digits; precision records the
 * requested working precision. Callbacks share the caller's Context and return
 * finite real numeric values. Execution failures propagate unchanged. */
using Callback = std::function<Outcome<Expression>(const Expression &, Context &)>;

/* Bind the Symbol by capture-safe substitution, then evaluate at the frame's
 * working precision. The returned callback owns the expression and variable;
 * each invocation uses its supplied Context rather than retaining this one. */
LMCAS_KERNEL_API Outcome<Callback> scalar_function(
    Expression expression, Expression variable, Context &context);

} // namespace lmcas::numeric
