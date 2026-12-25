#pragma once

#include <lmcas/semantics.hpp>
#include "core/execution.hpp"

namespace lmcas::detail {

/* nullopt retains the whole expression at the first undecided predicate.
 * A selected index names a value child, never a predicate. */
Outcome<std::optional<std::size_t>> select_piecewise(const Expression &value, Execution &execution);
Outcome<semantics::Verdict> piecewise_condition(const Expression &condition, Execution &execution);

} // namespace lmcas::detail
