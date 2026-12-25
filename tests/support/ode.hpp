#pragma once

#include "equivalence.hpp"

#include <lmcas/rules.hpp>

namespace lmcas::test::ode {

inline bool equal(const Expression &left, const Expression &right, Context &context) {
    if (test::equal(left, right, context)) return true;
    std::fprintf(stderr, "unproved equality: %s == %s\n",
        take(display(left, context)).c_str(), take(display(right, context)).c_str());
    return false;
}

inline Expression at(const Expression &value, const Expression &variable,
                     const Expression &point, Context &context) {
    return take(semantics::simplify(take(substitute(value,
        take(rule(variable, point, context)), context)), context)).expression();
}

} // namespace lmcas::test::ode
