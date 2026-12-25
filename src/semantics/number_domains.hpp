#pragma once

#include <array>
#include <lmcas/sets.hpp>
#include "core/execution.hpp"

namespace lmcas::detail {
inline constexpr std::array<std::string_view, 6> number_domain_names{"Z", "Q", "R", "C", "Expr", "Num"};

Outcome<semantics::Proof> number_domain_contains(NumberDomain domain,
    const Expression &value, Execution &execution);
} // namespace lmcas::detail
