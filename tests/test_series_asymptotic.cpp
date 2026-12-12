#include <lmcas/expansions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <limits>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::analysis;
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
static Expression at(Expression value, Expression variable, Expression point, Context &context) {
    return normal(take(substitute(value, take(rule(variable, point, context)), context)), context);
}
static bool equal(Expression a, Expression b, Context &context) {
    return take(numeric_equal(normal(a, context), normal(b, context), context));
}
static int samples(const semantics::Result &result, Expression expected, Expression variable, Context &context) {
    for (const auto *point : {"1", "2", "5", "100"}) {
        const auto where = expr(point, context);
        for (const auto &condition : result.conditions()) {
            const auto subject = at(condition.subject, variable, where, context);
            const auto proof = take(semantics::query(subject, condition.property, context)).verdict();
            CHECK(proof != semantics::Verdict::Undetermined);
            CHECK((proof == semantics::Verdict::Proven) == condition.truth);
        }
        CHECK(equal(at(result.expression(), variable, where, context), at(expected, variable, where, context), context));
    }
    return 0;
}

static int rational_and_regular() {
    Context context;
    const auto x = expr("x", context);
    struct Case { const char *source; const char *expected; std::size_t order; };
    for (const auto &test : {Case{"1/(x+1)", "0", 0},
        Case{"1/(x+1)", "1/x-1/x^2+1/x^3-1/x^4", 4},
        Case{"x^2/(x+1)", "x-1+1/x-1/x^2+1/x^3", 3},
        Case{"x^3+2*x+7+1/x", "x^3+2*x+7", 0},
        Case{"sin(1/x)", "1/x-1/(6*x^3)+1/(120*x^5)", 5},
        Case{"cos(1/x)", "1-1/(2*x^2)+1/(24*x^4)", 4},
        Case{"exp(1/x)", "1+1/x+1/(2*x^2)+1/(6*x^3)", 3},
        Case{"exp(1/(x+1))", "1+1/x-1/(2*x^2)+1/(6*x^3)", 3}}) {
        auto result = take(asymptotic_series(expr(test.source, context), x, test.order, context));
        CHECK(result && result->kind() != semantics::ResultKind::Unevaluated);
        CHECK(samples(*result, expr(test.expected, context), x, context) == 0);
    }
    const auto f = expr("1/(1-1/x-1/x^2)", context);
    auto recurrence = take(asymptotic_series(f, x, 5, context));
    CHECK(recurrence);
    CHECK(samples(*recurrence, expr("1+1/x+2/x^2+3/x^3+5/x^4+8/x^5", context), x, context) == 0);
    // Multiplying by the exact denominator leaves only the omitted tail:
    // D*S_5 - 1 = -13/x^6 - 8/x^7.
    const auto residual = take(subtract(take(multiply(expr("1-1/x-1/x^2", context), recurrence->expression(), context)),
        expr("1", context), context));
    for (const auto *point : {"2", "3", "10", "100"})
        CHECK(equal(at(residual, x, expr(point, context), context),
            at(expr("-13/x^6-8/x^7", context), x, expr(point, context), context), context));
    auto hole = take(asymptotic_series(expr("(x-1)/(x-1)", context), x, 3, context));
    CHECK(hole && samples(*hole, expr("1", context), x, context) == 0);
    return 0;
}

static int real_scales() {
    Context context;
    const auto x = expr("x", context);
    const auto pi = take(rule(expr("acos(-1)", context), expr("6", context), context));
    const auto angle = take(series_at_infinity(expr("atan(x)", context), x, 5, context));
    CHECK(angle);
    const auto polynomial = take(substitute(angle->value, pi, context));
    for (const auto *point : {"1", "2", "3", "4", "5", "6"}) {
        const auto where = expr(point, context);
        CHECK(equal(at(polynomial, x, where, context),
            at(expr("3-1/x+1/(3*x^3)-1/(5*x^5)", context), x, where, context), context));
        CHECK(equal(at(angle->remainder, x, where, context), at(expr("1/x^7", context), x, where, context), context));
    }
    const auto opposite = take(series_at_infinity(expr("atan(-2*x)", context), x, 1, context));
    CHECK(opposite);
    CHECK(equal(at(take(substitute(opposite->value, pi, context)), x, expr("2", context), context),
        expr("-11/4", context), context));

    const auto root = take(series(expr("sqrt(sin(x))", context), x, 10, context));
    CHECK(root);
    for (const auto *point : {"1", "4", "9", "16", "25"}) {
        const auto where = expr(point, context);
        const auto expected = expr("sqrt(x)*(1-x^2/12+x^4/1440-x^6/24192-67*x^8/29030400)", context);
        CHECK(equal(at(root->value, x, where, context), at(expected, x, where, context), context));
        CHECK(equal(at(root->remainder, x, where, context), at(expr("sqrt(x)*x^10", context), x, where, context), context));
    }
    const auto cube = take(series(expr("(x^2+x^3)^(1/3)", context), x, 2, context));
    CHECK(cube);
    CHECK(equal(at(cube->value, x, expr("1", context), context), expr("4/3", context), context));
    const auto logarithmic = take(series(expr("x^x", context), x, 4, context));
    CHECK(logarithmic);
    const auto log = take(rule(expr("ln(x)", context), expr("-2", context), context));
    const auto prefix = take(substitute(logarithmic->value, log, context));
    const auto tail = take(substitute(logarithmic->remainder, log, context));
    for (const auto *point : {"1", "2", "3", "4", "5"}) {
        const auto where = expr(point, context);
        CHECK(equal(at(prefix, x, where, context), at(expr("1-2*x+2*x^2-4*x^3/3+2*x^4/3", context), x, where, context), context));
        CHECK(equal(at(tail, x, where, context), at(expr("32*x^5", context), x, where, context), context));
    }
    CHECK(!take(series(expr("x^(1/x)", context), x, 4, context)));
    return 0;
}

static int capture_and_original_germ() {
    Context context;
    const auto x = expr("x", context);
    // Both the old implementation's fixed suffix and the fresh-name stem
    // already occur freely. Neither is the reciprocal expansion variable.
    for (const auto *name : {"x__asym_t", "asym_t", "asym_t_local", "asym_t_local_"}) {
        const auto parameter = take(symbol(name, context));
        const auto f = take(add(parameter, expr("1/x", context), context));
        auto result = take(asymptotic_series(f, x, 2, context));
        CHECK(result);
        const auto specialized = take(substitute(result->expression(), take(rule(parameter, expr("7", context), context)), context));
        for (const auto *point : {"1", "2", "5"})
            CHECK(equal(at(specialized, x, expr(point, context), context),
                at(expr("7+1/x", context), x, expr(point, context), context), context));
    }
    const auto local_name = expr("asym_t", context);
    auto same_stem = take(asymptotic_series(expr("1/(asym_t+1)", context), local_name, 2, context));
    CHECK(same_stem && samples(*same_stem, expr("1/asym_t-1/asym_t^2", context), local_name, context) == 0);
    // Analyze the unevaluated body of a lazy range with an identically zero divisor.
    const auto invalid_germ = take(expr("sum(k,1,0,1/(x-x))", context).child(0));
    auto no_germ = asymptotic_series(invalid_germ, x, 2, context);
    CHECK(!no_germ && no_germ.error().code == ErrorCode::Domain);
    // A real-path rule for abs must not be used as a complex holomorphy proof.
    for (const auto *source : {"abs(1/x)", "ln(x)", "exp(x)", "sin(x)", "exp(-x)"}) {
        auto result = asymptotic_series(expr(source, context), x, 0, context);
        CHECK(result && !result.value());
    }
    return 0;
}

static int operational_and_resources() {
    Context setup;
    const auto x = expr("x", setup), one = expr("1", setup);
    const auto imported = take(import_binary64(0.1, setup));
    auto constant = take(asymptotic_series(imported, x, 3, setup));
    CHECK(constant && constant->expression().precision() == imported.precision());
    CHECK(equal(constant->expression(), imported, setup));
    const auto rounded = take(divide(take(multiply(imported, x, setup)), take(add(x, one, setup)), setup));
    for (const auto &input : {rounded, take(approximate(expr("1+1/x", setup), 3, setup)),
        take(round_result(expr("1+1/x", setup), 3, setup))}) {
        Context context;
        auto result = asymptotic_series(input, x, 3, context);
        CHECK(result && !result.value());
    }
    Context context;
    auto invalid = asymptotic_series(one, one, 0, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    auto aggregate = asymptotic_series(take(vector({one}, setup)), x, 0, context);
    CHECK(!aggregate && aggregate.error().code == ErrorCode::InvalidArgument);
    auto moved = one;
    const auto retained = std::move(moved);
    (void)retained;
    auto empty = asymptotic_series(moved, x, 0, context);
    CHECK(!empty && empty.error().code == ErrorCode::InvalidArgument);
    Budget budget;
    budget.max_steps = 1;
    Context small(budget);
    auto exhausted = asymptotic_series(expr("1/(x+1)", setup), x, 3, small);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_expansion_terms = 4;
    Context terms(budget);
    auto too_many = asymptotic_series(expr("exp(1/x)", setup), x, 5, terms);
    CHECK(!too_many && too_many.error().code == ErrorCode::ResourceLimit);
    Context overflow_context;
    auto overflow = asymptotic_series(expr("1/(x+1)", setup), x, std::numeric_limits<std::size_t>::max(), overflow_context);
    CHECK(!overflow && overflow.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto stopped = asymptotic_series(one, x, 0, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return 0;
}

int main() {
    try {
        CHECK(rational_and_regular() == 0);
        CHECK(real_scales() == 0);
        CHECK(capture_and_original_germ() == 0);
        CHECK(operational_and_resources() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
