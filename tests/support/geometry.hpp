#pragma once

#include "outcome.hpp"

#include <lmcas/expression.hpp>

#include <initializer_list>
#include <vector>

namespace {
using namespace lmcas;

template<class T>
T checked(Outcome<T> result, const char *call, int line) {
    if (!result) {
        std::fprintf(stderr, "line %d: %s: %s\n", line, call, result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}
#define value(call) checked((call), #call, __LINE__)
template<class T>
T decided_impl(Outcome<std::optional<T>> result, const char *call, int line) {
    auto answer = checked(std::move(result), call, line);
    if (!answer) {
        std::fprintf(stderr, "line %d: %s: unexpected undecided result\n", line, call);
        std::exit(1);
    }
    return std::move(*answer);
}
#define decided(call) decided_impl((call), #call, __LINE__)

Expression number(std::int64_t n, Context &context) { return value(integer(n, context)); }
Expression vec(std::initializer_list<std::int64_t> values, Context &context) {
    std::vector<Expression> entries;
    entries.reserve(values.size());
    for (const auto n : values) entries.push_back(number(n, context));
    return value(vector(std::move(entries), context));
}

} // namespace
