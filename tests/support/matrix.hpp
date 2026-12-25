#pragma once

#include "outcome.hpp"

#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

namespace lmcas::test::matrix {

inline Expression expression(const char *text, Context &context) {
    return value(parse(text, context));
}

inline bool equal(const Expression &a, const Expression &b, Context &context) {
    if (!(a.shape() == b.shape())) return false;
    if (a.shape() == Shape{})
        return value(semantics::equivalent(a, b, context)).verdict() == semantics::Verdict::Proven;
    for (std::size_t i = 0; i < a.child_count(); ++i)
        if (!equal(value(a.child(i)), value(b.child(i)), context)) return false;
    return true;
}

} // namespace lmcas::test::matrix
