#include <lmcas/multivariate.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using namespace lmcas::algebra;

static constexpr MonomialOrder orders[] = {
    MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex
};
using test::expr;
using test::take;

static Expression required(Outcome<std::optional<Expression>> result) {
    auto value = take(std::move(result));
    if (!value) throw Failure{ErrorCode::InternalInvariant, "expected a polynomial"};
    return std::move(*value);
}
static bool equal(Expression a, Expression b, const std::vector<Expression> &variables, Context &context) {
    auto difference = take(subtract(std::move(a), std::move(b), context));
    auto value = required(multivariate_polynomial(difference, variables, MonomialOrder::Lex, context));
    return value.number_properties() && value.number_properties()->zero;
}
static bool number_is(const Expression &value, const char *expected, Context &context) {
    return take(numeric_equal(value, expr(expected, context), context));
}

static int gcd_units() {
    struct Fixture { const char *a, *b, *expected; };
    const Fixture fixtures[] = {
        {"0", "0", "0"}, {"0", "-7/3", "1"}, {"-7/3", "0", "1"},
        {"0", "-6*x-3", "2*x+1"}, {"-6*x*y-3*y", "0", "2*x*y+y"},
        {"-12/5", "18/7", "6/35"}, {"12", "8", "4"},
        {"6*x+3", "10*x+5", "x+1/2"},
        {"-6*x-3", "-6*x-3", "3*x+3/2"},
        {"6*x+3", "9/2", "3/2"}, {"6*x+3", "10*y+5", "1"},
        {"-(2*x+1)*y/2", "(2*x+1)*(y+1)/3", "(2*x+1)/6"},
        {"(2*x+1)*y", "2*x+1", "2*x+1"},
        {"x*y^2", "y^2", "y^2"}, {"x^2*y+x*y^2", "x*y", "x*y"},
        {"x^2-y^2", "x+y", "x+y"}, {"x+1", "x-1", "1"}
    };
    for (const auto order : orders) for (const auto &fixture : fixtures) {
        Context context;
        const std::vector<Expression> variables{take(symbol("x", context)), take(symbol("y", context))};
        auto a = expr(fixture.a, context), b = expr(fixture.b, context);
        auto expected = expr(fixture.expected, context);
        auto result = required(multivariate_gcd(a, b, variables, order, context));
        CHECK(equal(result, expected, variables, context));
        CHECK(equal(required(multivariate_gcd(b, a, variables, order, context)), expected, variables, context));
        if (!result.number_properties() || !result.number_properties()->zero) {
            auto qa = required(divide_exact(a, result, variables, order, context));
            auto qb = required(divide_exact(b, result, variables, order, context));
            CHECK(equal(take(multiply(qa, result, context)), a, variables, context));
            CHECK(equal(take(multiply(qb, result, context)), b, variables, context));
        }
    }
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const auto value = expr("-2*x+2*y^2", context);
    for (const auto order : orders) {
        const auto expected = expr(order == MonomialOrder::Lex ? "2*x-2*y^2" : "-2*x+2*y^2", context);
        CHECK(equal(required(multivariate_gcd(value, value, {x, y}, order, context)), expected, {x, y}, context));
    }
    CHECK(number_is(required(multivariate_gcd(expr("-12/5", context), expr("18/7", context), {},
        MonomialOrder::Lex, context)), "6/35", context));
    return 0;
}

static int maximal_gcd() {
    // Consecutive cofactors differ by one, so their GCD is independently known.
    const char *fixtures[][2] = {
        {"(y+1)*x+y", "(y+1)*x+y^2"},
        {"y*(y-1)*(y+1)*(y-2)*(y+2)*x+1", "x+y"},
        {"(x+y+z)*(y*z+1)", "x*y+z"},
        {"(2*x*y+3*z)*(x+z)^2", "y*z+x"},
        {"(x+y)*(x-y)", "x*y"},
        {"y^2*(x+1)^3", "x+y+z"}
    };
    for (const auto order : orders) for (const auto &fixture : fixtures) {
        Context context;
        const std::vector<Expression> variables{take(symbol("x", context)), take(symbol("y", context)), take(symbol("z", context))};
        auto common = expr(fixture[0], context), u = expr(fixture[1], context);
        auto v = take(add(u, expr("1", context), context));
        auto a = take(multiply(common, u, context)), b = take(multiply(common, v, context));
        auto result = required(multivariate_gcd(a, b, variables, order, context));
        CHECK(equal(result, common, variables, context));
        CHECK(equal(required(divide_exact(a, result, variables, order, context)), u, variables, context));
        CHECK(equal(required(divide_exact(b, result, variables, order, context)), v, variables, context));
        CHECK(number_is(required(multivariate_gcd(u, v, variables, order, context)), "1", context));
    }
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const auto a = expr("x^9223372036854775809*y^2", context);
    const auto b = expr("x^9223372036854775808*y^3", context);
    const auto expected = expr("x^9223372036854775808*y^2", context);
    for (const auto order : orders)
        CHECK(equal(required(multivariate_gcd(a, b, {x, y}, order, context)), expected, {x, y}, context));
    return 0;
}

static int partial_gcd() {
    Context context;
    const auto t = expr("t", context), x = expr("x", context);
    const auto p = expr("(t+x)^2*(x+1)", context);
    const auto dt = take(calculus::differentiate(p, t, context));
    const auto dx = take(calculus::differentiate(p, x, context));
    const auto repeated = expr("t+x", context), content = expr("x+1", context);
    const auto expected = expr("(t+x)*(x+1)", context);
    for (const auto &variables : {std::vector<Expression>{t, x}, std::vector<Expression>{x, t}}) {
        for (const auto order : orders) {
            CHECK(equal(required(multivariate_gcd(p, dt.expression(), variables, order, context)), expected, variables, context));
            CHECK(equal(required(multivariate_gcd(p, dx.expression(), variables, order, context)), repeated, variables, context));
        }
        // Only the t derivative leaves x+1 in the content.
        const auto in_t = take(multivariate_square_free_decompose(p, t, variables, context));
        const auto in_x = take(multivariate_square_free_decompose(p, x, variables, context));
        CHECK(in_t && in_x && in_t->components.size() == 2 && in_x->components.size() == 2);
        CHECK(equal(in_t->coefficient, content, variables, context));
        CHECK(number_is(in_t->components[0], "1", context));
        CHECK(number_is(in_x->coefficient, "1", context));
        CHECK(equal(in_x->components[0], content, variables, context));
        CHECK(equal(in_t->components[1], repeated, variables, context));
        CHECK(equal(in_x->components[1], repeated, variables, context));
    }
    return 0;
}

static int variable_content() {
    struct Fixture { const char *source, *variable, *content, *primitive; };
    const Fixture fixtures[] = {
        {"0", "x", "0", "0"}, {"-7/3", "x", "-7/3", "1"},
        {"-y^2-y", "x", "-y^2-y", "1"}, {"-x-y", "absent", "-x-y", "1"},
        {"x^2+x+1", "x", "1", "x^2+x+1"},
        {"x^2*y+x*y", "x", "y", "x^2+x"},
        {"6*x^2+4*x", "x", "2", "3*x^2+2*x"},
        {"2*x^2*y+4*x*y^2", "x", "2*y", "x^2+2*x*y"},
        {"x^2*y*z+x*y*z^2", "x", "y*z", "x^2+x*z"},
        {"-3*x^3*(2*y+1)/5", "x", "3*(2*y+1)/5", "-x^3"},
        {"x^2*(2*y+1)+x*(2*y+1)", "x", "y+1/2", "2*x^2+2*x"},
        {"-2*x*(y-z^2)", "x", "2*y-2*z^2", "-x"},
        {"-y^2*(x+1)^2/3", "x", "y^2/3", "-(x+1)^2"},
        {"x^2*y+x^2*z", "x", "y+z", "x^2"},
        {"x^3*y+x^2*y*z+x*y*z^2", "x", "y", "x^3+x^2*z+x*z^2"},
        {"(x+z)^2*(y+1)^2", "y", "(x+z)^2", "(y+1)^2"}
    };
    for (const auto &fixture : fixtures) for (const auto order : orders) {
        Context context;
        const std::vector<Expression> variables{take(symbol("x", context)), take(symbol("y", context)), take(symbol("z", context))};
        const auto variable = take(symbol(fixture.variable, context)), value = expr(fixture.source, context);
        auto content = required(multivariate_content(value, variable, variables, context));
        auto primitive = required(multivariate_primitive_part(value, variable, variables, order, context));
        CHECK(equal(content, expr(fixture.content, context), variables, context));
        CHECK(equal(primitive, expr(fixture.primitive, context), variables, context));
        CHECK(equal(take(multiply(content, primitive, context)), value, variables, context));
        auto independent = take(calculus::differentiate(content, variable, context));
        CHECK(equal(independent.expression(), expr("0", context), variables, context));
    }
    Context context;
    const auto x = take(symbol("x", context));
    CHECK(number_is(required(multivariate_content(expr("-7/3", context), x, {}, context)), "-7/3", context));
    CHECK(number_is(required(multivariate_primitive_part(expr("-7/3", context), x, {}, MonomialOrder::Lex, context)), "1", context));
    // The original numeric primitive API still removes the sign.
    CHECK(equal(required(multivariate_primitive_part(expr("-6*x+9", context), {x}, MonomialOrder::Lex, context)),
        expr("2*x-3", context), {x}, context));
    return 0;
}

static int square_free() {
    struct Fixture { const char *source, *coefficient; std::vector<const char *> components; };
    const Fixture fixtures[] = {
        {"0", "0", {}}, {"-7/3", "-7/3", {}}, {"-y^2", "-y^2", {}},
        {"x^2-y^2", "1", {"x^2-y^2"}},
        {"y^2*(x+1)^2", "y^2", {"1", "x+1"}},
        {"-(y+1)^3*(2*x+1)^2/12", "-(y+1)^3/12", {"1", "2*x+1"}},
        {"-3*(y+1)*(x/2+1/3)^2*(2*x-y)^3/5", "-(y+1)/60", {"1", "3*x+2", "2*x-y"}},
        {"(x+y)^2*(x-y)", "1", {"x-y", "x+y"}},
        {"(x+1)^3", "1", {"1", "1", "x+1"}},
        {"(x+1)^2*(x-1)^4", "1", {"1", "x+1", "1", "x-1"}},
        {"(y*z+1)*(y*x+z)^2*(x+z)^3", "y*z+1", {"1", "y*x+z", "x+z"}},
        {"-x*y^2/7", "-y^2/7", {"x"}},
        {"(2*x+1)^2", "1", {"1", "2*x+1"}}
    };
    for (const auto &fixture : fixtures) {
        Context context;
        const auto x = take(symbol("x", context)), y = take(symbol("y", context)), z = take(symbol("z", context));
        const std::vector<Expression> variables{x, y, z};
        const auto source = expr(fixture.source, context);
        auto result = take(multivariate_square_free_decompose(source, x, variables, context));
        CHECK(result && result->components.size() == fixture.components.size());
        CHECK(equal(result->coefficient, expr(fixture.coefficient, context), variables, context));
        auto independent = take(calculus::differentiate(result->coefficient, x, context));
        CHECK(equal(independent.expression(), expr("0", context), variables, context));
        auto product = result->coefficient;
        for (std::size_t i = 0; i < result->components.size(); ++i) {
            const auto &component = result->components[i];
            CHECK(equal(component, expr(fixture.components[i], context), variables, context));
            CHECK(number_is(required(multivariate_content(component, variables, context)), "1", context));
            auto terms = take(multivariate_terms(component, variables, MonomialOrder::Lex, context));
            CHECK(terms && !terms->empty() && !terms->front().coefficient.number_properties()->signbit);
            auto derivative = take(calculus::differentiate(component, x, context));
            CHECK(number_is(required(multivariate_gcd(component, derivative.expression(), variables, MonomialOrder::Lex, context)), "1", context));
            for (std::size_t j = 0; j < i; ++j)
                CHECK(number_is(required(multivariate_gcd(component, result->components[j], variables, MonomialOrder::Lex, context)), "1", context));
            auto exponent = take(numbers::from_unsigned(i + 1, context));
            product = take(multiply(product, take(power(component, exponent, context)), context));
        }
        CHECK(equal(product, source, variables, context));
    }
    Context context;
    const auto x = take(symbol("x", context)), absent = take(symbol("absent", context));
    const auto value = expr("-3*(x+1)^2", context);
    auto result = take(multivariate_square_free_decompose(value, absent, {x}, context));
    CHECK(result && result->components.empty() && equal(result->coefficient, value, {x}, context));
    auto constant = take(multivariate_square_free_decompose(expr("-5/7", context), x, {}, context));
    CHECK(constant && constant->components.empty() && number_is(constant->coefficient, "-5/7", context));
    return 0;
}

template<class T> static bool failed(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}
static int failures() {
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const auto one = expr("1", context), zero = expr("0", context);
    const auto order = MonomialOrder::Lex;
    for (const auto source : {"x+a", "sin(x)", "x^0", "x^-1", "x^(1/2)", "sqrt(2)+x",
                              "approximate(0,15)", "approximate(1,15)*x", "x^approximate(2,15)", "complex(1,1)", "vector(1)"}) {
        const auto value = expr(source, context);
        CHECK(!take(multivariate_gcd(value, one, {x}, order, context)));
        CHECK(!take(multivariate_gcd(one, value, {x}, order, context)));
        CHECK(!take(multivariate_content(value, x, {x}, context)));
        CHECK(!take(multivariate_primitive_part(value, x, {x}, order, context)));
        CHECK(!take(multivariate_square_free_decompose(value, x, {x}, context)));
    }
    CHECK(failed(multivariate_gcd(one, one, {x, x}, order, context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_gcd(one, one, {one}, order, context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_gcd(one, one, {x}, static_cast<MonomialOrder>(77), context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_content(one, one, {x}, context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_primitive_part(one, one, {x}, order, context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_square_free_decompose(one, one, {x}, context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_primitive_part(zero, x, {x}, static_cast<MonomialOrder>(77), context), ErrorCode::InvalidArgument));
    auto moved = take(symbol("moved", context));
    auto retained = std::move(moved);
    CHECK(failed(multivariate_gcd(moved, one, {x}, order, context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_content(one, moved, {x}, context), ErrorCode::InvalidArgument));
    CHECK(failed(multivariate_square_free_decompose(moved, x, {x}, context), ErrorCode::InvalidArgument));
    CHECK(retained);
    for (int kind = 0; kind < 5; ++kind) {
        Budget budget;
        if (kind == 0) budget.max_steps = 0;
        if (kind == 1) budget.max_depth = 2;
        if (kind == 2) budget.max_output_nodes = 2;
        if (kind == 3) budget.max_integer_bits = 8;
        if (kind == 4) budget.max_expansion_terms = 4;
        const auto value = expr("(100*x+y)^4", context);
        Context gcd_context(budget), content_context(budget), primitive_context(budget), square_free_context(budget);
        CHECK(failed(multivariate_gcd(value, value, {x, y}, order, gcd_context), ErrorCode::ResourceLimit));
        CHECK(failed(multivariate_content(value, x, {x, y}, content_context), ErrorCode::ResourceLimit));
        CHECK(failed(multivariate_primitive_part(value, x, {x, y}, order, primitive_context), ErrorCode::ResourceLimit));
        CHECK(failed(multivariate_square_free_decompose(value, x, {x, y}, square_free_context), ErrorCode::ResourceLimit));
    }
    Budget budget;
    budget.max_expansion_terms = 16;
    Context dense(budget);
    CHECK(failed(multivariate_square_free_decompose(expr("x^9223372036854775808", context), x, {x}, dense), ErrorCode::ResourceLimit));
    budget = {}; budget.max_output_nodes = 16;
    Context output(budget);
    CHECK(failed(multivariate_square_free_decompose(expr("x^16", context), x, {x}, output), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(failed(multivariate_gcd(one, one, {}, order, cancelled), ErrorCode::Cancelled));
    CHECK(failed(multivariate_content(one, x, {}, cancelled), ErrorCode::Cancelled));
    CHECK(failed(multivariate_primitive_part(one, x, {}, order, cancelled), ErrorCode::Cancelled));
    CHECK(failed(multivariate_square_free_decompose(one, x, {}, cancelled), ErrorCode::Cancelled));
    Context owned;
    bool wrong_thread = false, shared_value = false;
    std::thread worker([&] {
        wrong_thread = failed(multivariate_gcd(x, x, {x}, order, owned), ErrorCode::WrongThread) &&
            failed(multivariate_content(x, x, {x}, owned), ErrorCode::WrongThread) &&
            failed(multivariate_primitive_part(x, x, {x}, order, owned), ErrorCode::WrongThread) &&
            failed(multivariate_square_free_decompose(x, x, {x}, owned), ErrorCode::WrongThread);
        Context local;
        shared_value = take(multivariate_gcd(x, x, {x}, order, local)).has_value();
    });
    worker.join();
    CHECK(wrong_thread && shared_value);
    return 0;
}

int unit_test_multivariate_gcd(int, char **) {
    try {
        if (gcd_units() || maximal_gcd() || partial_gcd() || variable_content() || square_free() || failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
