#pragma once

#include "expression.hpp"

#include <lmcas/semantics.hpp>

namespace lmcas::test {

inline bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto proof = take(semantics::equivalent(left, right, context));
    return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
}

} // namespace lmcas::test
