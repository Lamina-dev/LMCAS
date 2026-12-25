#pragma once

#include "outcome.hpp"

#include <lmcas/text.hpp>

namespace lmcas::test {

inline Expression expr(const char *source, Context &context) {
    return take(parse(source, context));
}

inline Expression number(std::int64_t n, Context &context) {
    return take(integer(n, context));
}

} // namespace lmcas::test
