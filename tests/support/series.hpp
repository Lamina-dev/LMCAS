#pragma once

#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

namespace {
using namespace lmcas;

static const char *last_input = "";
template<class T> static T checked(Outcome<T> result, const char *call, int line) {
    if (!result) {
        std::fprintf(stderr, "line %d: %s; last parsed input: %s\n", line, call, last_input);
        throw result.error();
    }
    return std::move(result).value();
}
#define take(call) checked((call), #call, __LINE__)
static Expression expr(const char *source, Context &context) {
    last_input = source;
    return take(parse(source, context));
}
static Expression normal(Expression value, Context &context) {
    auto result = take(semantics::simplify(value, context));
    if (!result.conditions().empty()) throw Failure{ErrorCode::InternalInvariant, "conditional test value"};
    return result.expression();
}
static bool equal(Expression a, Expression b, Context &context) {
    return take(numeric_equal(normal(a, context), normal(b, context), context));
}
static Expression at(Expression value, Expression variable, Expression point, Context &context) {
    return normal(take(substitute(value, take(rule(variable, point, context)), context)), context);
}

} // namespace
