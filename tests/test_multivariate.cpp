#include <lmcas/multivariate.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::algebra;

static constexpr MonomialOrder orders[] = {
    MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex
};
template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression parsed(const char *text, Context &context) { return take(parse(text, context)); }
static bool equal(Expression a, Expression b, Context &context) {
    auto difference = take(subtract(std::move(a), std::move(b), context));
    auto expanded = take(expand(difference, context));
    auto simplified = take(semantics::formal_simplify(expanded.expression(), context));
    return take(semantics::query(simplified.expression(), semantics::Property::Nonzero, context)).verdict() ==
        semantics::Verdict::Disproven;
}
static bool number_is(const Expression &value, const char *expected, Context &context) {
    return take(numeric_equal(value, parsed(expected, context), context));
}
static Expression canonical(Expression value, const std::vector<Expression> &variables,
                            MonomialOrder order, Context &context) {
    auto result = take(multivariate_polynomial(std::move(value), variables, order, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "expected a polynomial"};
    return std::move(*result);
}

static int construction() {
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context)), z = take(symbol("z", context));
    const std::vector<Expression> variables{x, y, z};
    for (const auto order : orders) {
        for (const auto source : {"0", "5", "3*x*y+2*x*y+x^2", "3*x-3*x+2*y", "7*x",
                                  "z+2*x*y*z+3*x^2+4*y^2", "2*x^2*y+3*x*y^2", "-x+1"}) {
            const auto value = parsed(source, context);
            auto normalized = canonical(value, variables, order, context);
            CHECK(equal(normalized, value, context));
            CHECK(same_structure(normalized, canonical(normalized, variables, order, context)));
            auto terms = take(multivariate_terms(value, variables, order, context));
            CHECK(terms);
            auto reconstructed = take(integer(0, context));
            for (std::size_t i = 0; i < terms->size(); ++i) {
                CHECK(!(*terms)[i].coefficient.number_properties()->zero);
                reconstructed = take(add(reconstructed, take(multiply((*terms)[i].coefficient, (*terms)[i].monomial, context)), context));
                if (i) {
                    auto comparison = take(monomial_compare((*terms)[i - 1].monomial, (*terms)[i].monomial, variables, order, context));
                    CHECK(comparison && *comparison > 0);
                }
            }
            CHECK(equal(reconstructed, value, context));
            CHECK(!take(display(normalized, context)).empty());
        }
        auto merged = take(multivariate_terms(parsed("3*x*y+2*x*y+x^2", context), variables, order, context));
        CHECK(merged && merged->size() == 2);
        CHECK(equal((*merged)[0].monomial, parsed("x^2", context), context));
        CHECK(number_is((*merged)[1].coefficient, "5", context));
    }
    auto zero = take(multivariate_terms(parsed("0", context), {}, MonomialOrder::Lex, context));
    CHECK(zero && zero->empty());
    auto constant = take(multivariate_terms(parsed("5", context), {}, MonomialOrder::Lex, context));
    CHECK(constant && constant->size() == 1 && number_is(constant->front().monomial, "1", context));
    const auto distinguish = parsed("x^2*z+y^3+y^4", context);
    const char *leading[] = {"x^2*z", "y^4", "y^4"};
    for (std::size_t i = 0; i < 3; ++i) {
        auto terms = take(multivariate_terms(distinguish, variables, orders[i], context));
        CHECK(terms && equal(terms->front().monomial, parsed(leading[i], context), context));
        if (i == 1) CHECK(equal((*terms)[1].monomial, parsed("x^2*z", context), context));
        if (i == 2) CHECK(equal((*terms)[1].monomial, parsed("y^3", context), context));
    }
    return 0;
}

static int observations() {
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context)), z = take(symbol("z", context));
    const std::vector<Expression> variables{x, y, z};
    struct Fixture { const char *source, *total, *dx, *dy, *dz; bool constant, univariate, homogeneous; std::size_t terms; };
    const Fixture fixtures[] = {
        {"0", "-1", "-1", "-1", "-1", true, true, true, 0},
        {"42", "0", "0", "0", "0", true, true, true, 1},
        {"5*x^4+3*x^2+1", "4", "4", "0", "0", false, true, false, 3},
        {"2*x^3*y^2+x*y^5+3*x^2", "6", "3", "5", "0", false, false, false, 3},
        {"x^2*y*z^3+x*y^4*z+z^7", "7", "2", "4", "7", false, false, false, 3},
        {"7*x^10*y^8*z^6", "24", "10", "8", "6", false, false, true, 1},
        {"x^3+x^2*y+x*y^2+y^3", "3", "3", "3", "0", false, false, true, 4},
        {"x^3+1", "3", "3", "0", "0", false, true, false, 2}
    };
    for (const auto &fixture : fixtures) {
        auto result = take(multivariate_properties(parsed(fixture.source, context), variables, context));
        CHECK(result && result->degrees.size() == 3);
        CHECK(number_is(result->total_degree, fixture.total, context));
        CHECK(number_is(result->degrees[0], fixture.dx, context));
        CHECK(number_is(result->degrees[1], fixture.dy, context));
        CHECK(number_is(result->degrees[2], fixture.dz, context));
        CHECK(result->zero == (fixture.terms == 0) && result->constant == fixture.constant);
        CHECK(result->univariate == fixture.univariate && result->homogeneous == fixture.homogeneous);
        CHECK(result->terms == fixture.terms);
    }
    struct Leading { const char *source, *variable, *expected; };
    const Leading leading[] = {
        {"3*x^2*y+2*x^2+x*y+5", "x", "3*y+2"},
        {"x^2*y^3+2*x*y^3+y^2", "y", "x^2+2*x"},
        {"2*x^2*y*z+x^2*z^2+3*x*y", "x", "2*y*z+z^2"},
        {"7", "x", "7"}, {"0", "x", "0"}, {"3*x+2", "absent", "3*x+2"},
        {"x^2+y", "x", "1"}, {"y*x^2+(y^2+1)*x+y", "x", "y"}
    };
    for (const auto &fixture : leading) {
        auto result = take(multivariate_leading_coefficient(parsed(fixture.source, context),
            take(symbol(fixture.variable, context)), variables, context));
        CHECK(result && equal(*result, parsed(fixture.expected, context), context));
    }
    for (const auto source : {"0", "7"}) {
        auto result = take(multivariate_properties(parsed(source, context), {}, context));
        CHECK(result && result->degrees.empty() && result->constant && result->univariate && result->homogeneous);
    }
    return 0;
}

static int arithmetic() {
    struct Fixture { const char *a, *b, *c; };
    const Fixture fixtures[] = {
        {"3*x+2*y", "-x+5", "x+y"}, {"x^2*y+7", "0", "1"},
        {"x^3-2*x^2*y+3*x*y^2-4*y^3", "1+2*x+3*y+4*x*y", "x-y"},
        {"x/3+2*y/7", "5*x/6-1/2", "x/2+3/4"},
        {"2*x*y*z+x^2", "3*z^2-x*y", "z+2"},
        {"5*x^2+3*x*y", "-5*x^2+y^2", "7*x+3*y+1"},
        {"42", "-17", "7"}, {"x^5+y^5", "2*x^3*y^2-2*x^2*y^3", "x+y"},
        {"-7*x-3*y-1", "7*x+3*y+1", "x*y"},
        {"x^2-x*y+2", "y^2+3*x", "-x^2+4*y"}
    };
    for (const auto &fixture : fixtures) for (const auto order : orders) {
        Context context;
        const std::vector<Expression> variables{take(symbol("x", context)), take(symbol("y", context)), take(symbol("z", context))};
        auto a = parsed(fixture.a, context), b = parsed(fixture.b, context), c = parsed(fixture.c, context);
        auto ab = canonical(take(add(a, b, context)), variables, order, context);
        CHECK(equal(ab, take(add(b, a, context)), context));
        CHECK(equal(canonical(take(subtract(a, b, context)), variables, order, context), take(add(a, take(negate(b, context)), context)), context));
        auto left = canonical(take(multiply(take(multiply(a, b, context)), c, context)), variables, order, context);
        CHECK(equal(left, take(multiply(a, take(multiply(b, c, context)), context)), context));
        left = canonical(take(multiply(a, take(add(b, c, context)), context)), variables, order, context);
        CHECK(equal(left, take(add(take(multiply(a, b, context)), take(multiply(a, c, context)), context)), context));
        auto negative = canonical(take(negate(a, context)), variables, order, context);
        CHECK(equal(negative, take(multiply(parsed("-1", context), a, context)), context));
        CHECK(equal(canonical(take(multiply(a, parsed("2/3", context), context)), variables, order, context),
                    take(divide(take(multiply(a, parsed("2", context), context)), parsed("3", context), context)), context));
    }
    return 0;
}

static int division_and_content() {
    const char *factors[][2] = {
        {"x", "y"}, {"x+1", "x-1"}, {"x+y", "x-y"}, {"2*x+1", "3*x+2"},
        {"x^2+x+1", "x-1"}, {"x+y+z", "x-y"}, {"x*y", "x^2+y"},
        {"x/2+1/3", "3*x-1"}, {"x+y^2", "x-y^2"}, {"2", "3*x^2+2*x*y"}
    };
    for (const auto order : orders) {
        Context context;
        const std::vector<Expression> variables{take(symbol("x", context)), take(symbol("y", context)), take(symbol("z", context))};
        for (const auto &fixture : factors) {
            auto a = parsed(fixture[0], context), b = parsed(fixture[1], context);
            auto product = canonical(take(multiply(a, b, context)), variables, order, context);
            auto first = take(divide_exact(product, a, variables, order, context));
            auto second = take(divide_exact(product, b, variables, order, context));
            CHECK(first && second && equal(*first, b, context) && equal(*second, a, context));
        }
        CHECK(number_is(*take(divide_exact(parsed("0", context), variables[0], variables, order, context)), "0", context));
        const char *contents[][3] = {
            {"0", "0", "0"}, {"6*x^2+4*x+2", "2", "3*x^2+2*x+1"},
            {"x/2+1/3", "1/6", "3*x+2"}, {"x^2+x+1", "1", "x^2+x+1"},
            {"-6*x+9", "3", "2*x-3"}, {"-x+1", "1", "x-1"},
            {"-6*x*y/5+9*z/10", "3/10", "4*x*y-3*z"}, {"-7/3", "7/3", "1"}
        };
        for (const auto &fixture : contents) {
            auto value = parsed(fixture[0], context);
            auto content = take(multivariate_content(value, variables, context));
            auto primitive = take(multivariate_primitive_part(value, variables, order, context));
            CHECK(content && primitive && number_is(*content, fixture[1], context));
            CHECK(equal(*primitive, parsed(fixture[2], context), context));
            auto terms = take(multivariate_terms(value, variables, order, context));
            auto recovered = take(multiply(*content, *primitive, context));
            if (!terms->empty() && terms->front().coefficient.number_properties()->signbit) recovered = take(negate(recovered, context));
            CHECK(equal(recovered, value, context));
        }
        auto empty_ring = take(divide_exact(parsed("7/3", context), parsed("2/5", context), {}, order, context));
        CHECK(empty_ring && number_is(*empty_ring, "35/6", context));
    }
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    for (const auto order : orders) {
        auto primitive = take(multivariate_primitive_part(parsed("-2*x+2*y^2", context), {x, y}, order, context));
        CHECK(primitive && equal(*primitive, parsed(order == MonomialOrder::Lex ? "x-y^2" : "-x+y^2", context), context));
        for (const auto source : {"0", "-7/3"}) {
            auto value = parsed(source, context);
            auto content = take(multivariate_content(value, {}, context));
            auto part = take(multivariate_primitive_part(value, {}, order, context));
            CHECK(content && part);
            CHECK(number_is(*content, value.number_properties()->zero ? "0" : "7/3", context));
            CHECK(number_is(*part, value.number_properties()->zero ? "0" : "1", context));
        }
    }
    return 0;
}

static int evaluation() {
    struct Fixture { const char *source, *variable, *value, *expected; };
    const Fixture fixtures[] = {
        {"3*x^2*y+2*x*y+y", "x", "2", "17*y"}, {"x^2+3*x+5", "x", "0", "5"},
        {"2*x^3+x^2-x+4", "x", "1", "6"}, {"x+y", "absent", "5", "x+y"},
        {"x^2-4", "x", "2", "0"}, {"4*x^2+2*x+1", "x", "1/2", "3"},
        {"x*y*z+x*z+y", "y", "3", "4*x*z+3"}, {"0", "x", "5", "0"}
    };
    for (const auto order : orders) {
        Context context;
        const auto x = take(symbol("x", context)), y = take(symbol("y", context)), z = take(symbol("z", context));
        const std::vector<Expression> variables{x, y, z};
        for (const auto &fixture : fixtures) {
            auto replacement = take(rule(take(symbol(fixture.variable, context)), parsed(fixture.value, context), context));
            auto result = take(multivariate_evaluate(parsed(fixture.source, context), {replacement}, variables, order, context));
            CHECK(result && equal(result->expression, parsed(fixture.expected, context), context));
            const bool absent = replacement.left().symbol_name() == "absent";
            CHECK(result->variables.size() == (absent ? 3 : 2));
            for (const auto &variable : result->variables) CHECK(!same_structure(variable, replacement.left()));
        }
        const auto rx = take(rule(x, parsed("1", context), context));
        const auto ry = take(rule(y, parsed("2", context), context));
        const auto rz = take(rule(z, parsed("3", context), context));
        auto full = take(multivariate_evaluate(parsed("x^2+y^2+z^2", context), {rx, ry, rz}, variables, order, context));
        CHECK(full && full->variables.empty() && number_is(full->expression, "14", context));
        auto partial = take(multivariate_evaluate(parsed("2*x*y+3*y*z+x", context),
            {rx, take(rule(z, parsed("2", context), context))}, variables, order, context));
        CHECK(partial && partial->variables.size() == 1 && same_structure(partial->variables[0], y));
        CHECK(equal(partial->expression, parsed("8*y+1", context), context));
        auto repeated = take(multivariate_evaluate(parsed("x+y", context), {rx, rx}, variables, order, context));
        CHECK(repeated && equal(repeated->expression, parsed("y+1", context), context));
        auto unused = take(multivariate_evaluate(x, {rz}, variables, order, context));
        CHECK(unused && unused->variables.size() == 2 && same_structure(unused->expression, x));
        auto constant = take(multivariate_evaluate(parsed("7/3", context), {rx}, {}, order, context));
        CHECK(constant && constant->variables.empty() && number_is(constant->expression, "7/3", context));
        for (const auto value : {"0", "-2", "1/2", "2/3"}) {
            const auto replacement = take(rule(x, parsed(value, context), context));
            auto f = parsed("x^2*y+x*z+3", context), g = parsed("2*x*y-y^2+z", context);
            auto ef = take(multivariate_evaluate(f, {replacement}, variables, order, context));
            auto eg = take(multivariate_evaluate(g, {replacement}, variables, order, context));
            auto sum = take(multivariate_evaluate(take(add(f, g, context)), {replacement}, variables, order, context));
            auto product = take(multivariate_evaluate(take(multiply(f, g, context)), {replacement}, variables, order, context));
            CHECK(ef && eg && sum && product);
            CHECK(equal(sum->expression, take(add(ef->expression, eg->expression, context)), context));
            CHECK(equal(product->expression, take(multiply(ef->expression, eg->expression, context)), context));
            auto simultaneous = take(multivariate_evaluate(f, {replacement, ry}, variables, order, context));
            auto sequential = take(multivariate_evaluate(ef->expression, {ry}, ef->variables, order, context));
            auto reversed = take(multivariate_evaluate(f, {ry, replacement}, variables, order, context));
            CHECK(simultaneous && sequential && reversed);
            CHECK(equal(simultaneous->expression, sequential->expression, context));
            CHECK(same_structure(simultaneous->expression, reversed->expression));
            CHECK(simultaneous->variables.size() == 1 && same_structure(simultaneous->variables[0], z));
        }
    }
    return 0;
}

static int univariate() {
    const char *fixtures[] = {"0", "7", "3*x^2+2*x+1", "5*y^3+y", "2*x^3+x+4",
        "3*x^4-2*x^2+7", "2*x^3+5*x", "42", "3*x+7", "2*x^2-5*x+1",
        "x^7+3*x^4-2*x+9", "x^3/2+2*x/3-5/7", "4*x^5", "t^2+t+1", "5*x^3-x^2+2", "13"};
    for (const auto source : fixtures) {
        Context context;
        const auto x = take(symbol("x", context)), y = take(symbol("y", context)), t = take(symbol("t", context));
        const std::vector<Expression> variables{x, y, t};
        const auto value = parsed(source, context);
        auto projection = take(to_univariate(value, variables, context));
        CHECK(projection);
        auto reconstructed = take(polynomial(projection->coefficients, projection->variable.value_or(x), CoefficientDomain::Rational, context));
        CHECK(reconstructed.conditions.empty() && equal(reconstructed.expression, value, context));
        auto reverse = take(to_univariate(canonical(reconstructed.expression, variables, MonomialOrder::GradedReverseLex, context), variables, context));
        CHECK(reverse && reverse->coefficients.size() == projection->coefficients.size());
        for (std::size_t i = 0; i < projection->coefficients.size(); ++i)
            CHECK(take(numeric_equal(projection->coefficients[i], reverse->coefficients[i], context)));
        auto props = take(multivariate_properties(value, variables, context));
        CHECK(props && props->constant == !projection->variable);
    }
    Context context;
    auto empty = take(to_univariate(parsed("0", context), {}, context));
    auto constant = take(to_univariate(parsed("-5/7", context), {}, context));
    CHECK(empty && !empty->variable && empty->coefficients.empty());
    CHECK(constant && !constant->variable && constant->coefficients.size() == 1);
    CHECK(number_is(constant->coefficients[0], "-5/7", context));
    return 0;
}

static int large_sparse() {
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const std::vector<Expression> variables{x, y};
    const auto huge = parsed("18446744073709551617", context);
    const auto monomial = take(power(x, huge, context));
    const auto coefficient = parsed("12345678901234567890123456789012345678901234567890/7", context);
    const auto value = take(multiply(coefficient, take(multiply(monomial, y, context)), context));
    for (const auto order : orders) {
        auto result = canonical(value, variables, order, context);
        auto terms = take(multivariate_terms(result, variables, order, context));
        CHECK(terms && terms->size() == 1 && take(numeric_equal(terms->front().coefficient, coefficient, context)));
        auto properties = take(multivariate_properties(result, variables, context));
        CHECK(properties && take(numeric_equal(properties->degrees[0], huge, context)));
        CHECK(number_is(properties->total_degree, "18446744073709551618", context));
        auto quotient = take(divide_exact(result, monomial, variables, order, context));
        CHECK(quotient && equal(*quotient, take(multiply(coefficient, y, context)), context));
        auto evaluated = take(multivariate_evaluate(result, {take(rule(x, parsed("-1", context), context))}, variables, order, context));
        CHECK(evaluated && equal(evaluated->expression, take(negate(take(multiply(coefficient, y, context)), context)), context));
        auto zero = take(multivariate_evaluate(result, {take(rule(x, parsed("0", context), context))}, variables, order, context));
        CHECK(zero && number_is(zero->expression, "0", context));
        auto leading = take(multivariate_leading_coefficient(result, x, variables, context));
        CHECK(leading && equal(*leading, take(multiply(coefficient, y, context)), context));
        CHECK(take(numeric_equal(*take(multivariate_content(result, variables, context)), coefficient, context)));
    }
    auto dense = to_univariate(monomial, variables, context);
    CHECK(!dense && dense.error().code == ErrorCode::ResourceLimit);
    return 0;
}

static int failures() {
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const auto one = parsed("1", context), zero = parsed("0", context);
    const auto order = MonomialOrder::Lex;
    auto duplicate = multivariate_polynomial(one, {x, x}, order, context);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);
    auto invalid = multivariate_properties(one, {one}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    auto bad_order = multivariate_terms(one, {x}, static_cast<MonomialOrder>(77), context);
    CHECK(!bad_order && bad_order.error().code == ErrorCode::InvalidArgument);
    for (const auto source : {"x+a", "sin(x)", "x^0", "x^-1", "x^(1/2)", "sqrt(2)+x",
                              "approximate(0,15)", "approximate(1,15)*x", "x^approximate(2,15)", "complex(1,1)", "vector(1)"}) {
        const auto value = parsed(source, context);
        CHECK(!take(multivariate_polynomial(value, {x}, order, context)));
        CHECK(!take(multivariate_terms(value, {x}, order, context)));
        CHECK(!take(multivariate_properties(value, {x}, context)));
        CHECK(!take(multivariate_content(value, {x}, context)));
        CHECK(!take(multivariate_primitive_part(value, {x}, order, context)));
        CHECK(!take(to_univariate(value, {x}, context)));
        CHECK(!take(multivariate_evaluate(value, {}, {x}, order, context)));
        CHECK(!take(divide_exact(value, one, {x}, order, context)));
    }
    CHECK(!take(multivariate_polynomial(x, {}, order, context)));
    CHECK(!take(divide_exact(x, y, {x}, order, context)));
    auto not_exact = divide_exact(parsed("x^2+1", context), parsed("x+y", context), {x, y}, order, context);
    CHECK(!not_exact && not_exact.error().code == ErrorCode::Domain);
    for (const auto &dividend : {x, zero}) {
        auto division = divide_exact(dividend, zero, {x}, order, context);
        CHECK(!division && division.error().code == ErrorCode::Domain);
    }
    auto not_univariate = to_univariate(take(add(x, y, context)), {x, y}, context);
    CHECK(!not_univariate && not_univariate.error().code == ErrorCode::Domain);
    auto bad_variable = multivariate_leading_coefficient(x, one, {x}, context);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    const auto rx = take(rule(x, one, context));
    auto conflict = multivariate_evaluate(one, {rx, take(rule(x, zero, context))}, {}, order, context);
    CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
    auto non_symbol = multivariate_evaluate(one, {take(rule(one, zero, context))}, {x}, order, context);
    CHECK(!non_symbol && non_symbol.error().code == ErrorCode::InvalidArgument);
    for (const auto source : {"approximate(0,15)", "approximate(1,15)", "y", "sqrt(2)", "complex(1,1)"})
        CHECK(!take(multivariate_evaluate(x, {take(rule(x, parsed(source, context), context))}, {x}, order, context)));
    auto moved = take(symbol("moved", context));
    auto retained = std::move(moved);
    auto moved_input = multivariate_polynomial(moved, {x}, order, context);
    CHECK(!moved_input && moved_input.error().code == ErrorCode::InvalidArgument);
    auto moved_variable = multivariate_properties(one, {moved}, context);
    CHECK(!moved_variable && moved_variable.error().code == ErrorCode::InvalidArgument);
    auto moved_rule = take(rule(x, one, context));
    auto retained_rule = std::move(moved_rule);
    auto invalid_rule = multivariate_evaluate(x, {moved_rule}, {x}, order, context);
    CHECK(!invalid_rule && invalid_rule.error().code == ErrorCode::InvalidArgument);
    CHECK(retained && same_structure(retained_rule.left(), x));
    auto arithmetic_domain = parse("(x-x)^0", context);
    CHECK(!arithmetic_domain && arithmetic_domain.error().code == ErrorCode::Domain);
    Budget budget;
    budget.max_steps = 0;
    Context no_steps(budget);
    auto limited = multivariate_polynomial(one, {}, order, no_steps);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_expansion_terms = 4;
    Context no_terms(budget);
    limited = multivariate_polynomial(parsed("(x+1)^10", context), {x}, order, no_terms);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_integer_bits = 8;
    Context no_bits(budget);
    limited = multivariate_polynomial(parsed("(100*x+1)^4", context), {x}, order, no_bits);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_depth = 2;
    Context shallow(budget);
    limited = multivariate_polynomial(parsed("(x+1)^10", context), {x}, order, shallow);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_output_nodes = 2;
    Context no_output(budget);
    auto projection_limit = multivariate_terms(parsed("x+1", context), {x}, order, no_output);
    CHECK(!projection_limit && projection_limit.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_expansion_terms = 8;
    Context no_dense(budget);
    auto dense_limit = to_univariate(parsed("x^100", context), {x}, no_dense);
    CHECK(!dense_limit && dense_limit.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto cancellation = multivariate_content(one, {}, cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    Context owned;
    bool wrong_thread = false, shared_value = false;
    std::thread worker([&] {
        auto result = multivariate_polynomial(x, {x}, order, owned);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
        Context local;
        shared_value = take(multivariate_polynomial(x, {x}, order, local)).has_value();
    });
    worker.join();
    CHECK(wrong_thread && shared_value);
    return 0;
}

int main() {
    try {
        if (construction() || observations() || arithmetic() || division_and_content() || evaluation() ||
            univariate() || large_sparse() || failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
