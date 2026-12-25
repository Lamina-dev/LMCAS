#include <lmcas/polynomial.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/outcome.hpp"

using namespace lmcas;
using namespace lmcas::algebra;
using semantics::Property;
using semantics::Verdict;
using test::take;

static bool equal(const Expression &left, const Expression &right, Context &context) {
    auto difference = take(subtract(left, right, context));
    auto expanded = take(expand(difference, context));
    auto simplified = take(semantics::formal_simplify(expanded.expression(), context));
    return take(semantics::query(simplified.expression(), Property::Nonzero, context)).verdict() == Verdict::Disproven;
}

static bool same_polynomial(const Expression &left, const Expression &right, const Expression &x,
                            CoefficientDomain domain, Context &context) {
    auto a = take(coefficients(left, x, domain, context));
    auto b = take(coefficients(right, x, domain, context));
    if (!a || !b || a->coefficients.size() != b->coefficients.size()) return false;
    for (std::size_t i = 0; i < a->coefficients.size(); ++i)
        if (!equal(a->coefficients[i], b->coefficients[i], context)) return false;
    return true;
}

static Expression specialize(const Expression &expression, const Expression &variable,
                             const Expression &value, Context &context) {
    const auto replacement = take(rule(variable, value, context));
    auto substituted = take(substitute(expression, replacement, context));
    return take(semantics::simplify(substituted, context)).expression();
}

static int recognition() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto a = take(symbol("a", context));
    const auto zero = take(integer(0, context));
    const auto one = take(integer(1, context));
    const auto expression = take(parse("(x+1)^4-2*x", context));
    auto recognized = take(coefficients(expression, x, CoefficientDomain::Integer, context));
    CHECK(recognized && recognized->coefficients.size() == 5);
    const int expected[] = {1, 2, 6, 4, 1};
    for (std::size_t i = 0; i < 5; ++i)
        CHECK(take(numeric_equal(recognized->coefficients[i], take(integer(expected[i], context)), context)));
    auto rebuilt = take(polynomial(recognized->coefficients, x, CoefficientDomain::Integer, context));
    CHECK(same_polynomial(expression, rebuilt.expression, x, CoefficientDomain::Integer, context));
    CHECK(take(coefficients(zero, x, CoefficientDomain::Rational, context))->coefficients.empty());
    CHECK(take(polynomial({}, x, CoefficientDomain::Integer, context)).expression.number_properties()->zero);
    auto fractional = take(parse("x^2+1/3", context));
    CHECK(!take(coefficients(fractional, x, CoefficientDomain::Integer, context)));
    CHECK(take(coefficients(fractional, x, CoefficientDomain::Rational, context)));
    for (const auto source : {"sin(x)", "x^-1", "x^(1/2)", "x+a", "sqrt(2)+x"})
        CHECK(!take(coefficients(take(parse(source, context)), x, CoefficientDomain::Rational, context)));
    for (const auto domain : {CoefficientDomain::Integer, CoefficientDomain::Rational, CoefficientDomain::Symbolic}) {
        for (const auto source : {"approximate(0,15)", "approximate(1,15)*x", "x^approximate(2,15)", "x+approximate(1/2,15)"})
            CHECK(!take(coefficients(take(parse(source, context)), x, domain, context)));
        CHECK(!take(coefficients(take(infinity(InfinitySign::Positive, context)), x, domain, context)));
    }
    auto invalid = polynomial({x}, x, CoefficientDomain::Symbolic, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    invalid = polynomial({take(parse("1/2", context))}, x, CoefficientDomain::Integer, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    auto invalid_variable = coefficients(one, one, CoefficientDomain::Rational, context);
    CHECK(!invalid_variable && invalid_variable.error().code == ErrorCode::InvalidArgument);
    auto symbolic = take(polynomial({a, one, zero}, x, CoefficientDomain::Symbolic, context));
    CHECK(equal(specialize(symbolic.expression, x, take(integer(3, context)), context),
                take(add(a, take(integer(3, context)), context)), context));
    auto high_degree = take(coefficients(take(parse("x^1001", context)), x, CoefficientDomain::Integer, context));
    CHECK(high_degree && high_degree->coefficients.size() == 1002);
    CHECK(take(numeric_equal(high_degree->coefficients.back(), one, context)));
    auto degree_bound = take(coefficients(take(parse("a*x^2+x", context)), x, CoefficientDomain::Symbolic, context));
    CHECK(degree_bound && degree_bound->coefficients.size() == 3 && degree_bound->conditions.empty());
    auto finite_coefficient = take(coefficients(take(parse("x+1/a", context)), x, CoefficientDomain::Symbolic, context));
    CHECK(finite_coefficient && !finite_coefficient->conditions.empty());
    auto large = take(parse("123456789012345678901234567890123456789*x^2+1/100000000000000000003", context));
    auto large_values = take(coefficients(large, x, CoefficientDomain::Rational, context));
    CHECK(large_values && large_values->coefficients.size() == 3);
    CHECK(take(numeric_equal(large_values->coefficients[2],
        take(exact("123456789012345678901234567890123456789", context)), context)));
    return 0;
}

static int nary_recognition() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto a = take(symbol("a", context));
    const auto zero = take(integer(0, context));
    const auto one = take(integer(1, context));
    const auto square = take(power(x, take(integer(2, context)), context));
    const auto sum = take(add({one, x, square}, context));
    const auto product = take(multiply({take(parse("x+1", context)),
        take(parse("x-1", context)), take(parse("x+2", context))}, context));
    for (const auto domain : {CoefficientDomain::Integer, CoefficientDomain::Rational, CoefficientDomain::Symbolic}) {
        CHECK(same_polynomial(sum, take(parse("1+x+x^2", context)), x, domain, context));
        CHECK(same_polynomial(product, take(parse("x^3+2*x^2-x-2", context)), x, domain, context));
        const auto nested = take(multiply({sum, product, x}, context));
        CHECK(same_polynomial(nested, take(parse("(1+x+x^2)*(x^3+2*x^2-x-2)*x", context)), x, domain, context));
        const auto approximate = take(add({x, one, take(import_binary64(1, 3, context))}, context));
        CHECK(!take(coefficients(approximate, x, domain, context)));
    }
    const auto symbolic = take(add({one, square, take(multiply({a, x, x}, context))}, context));
    CHECK(same_polynomial(symbolic, take(parse("1+(a+1)*x^2", context)), x, CoefficientDomain::Symbolic, context));
    CHECK(!take(coefficients(symbolic, x, CoefficientDomain::Rational, context)));
    const auto quotient = take(divide(sum, take(integer(2, context)), context));
    CHECK(same_polynomial(quotient, take(parse("1/2+x/2+x^2/2", context)), x, CoefficientDomain::Rational, context));
    CHECK(!take(coefficients(quotient, x, CoefficientDomain::Integer, context)));
    const auto nonpolynomial = take(add({one, x, take(parse("sin(x)", context))}, context));
    CHECK(!take(coefficients(nonpolynomial, x, CoefficientDomain::Rational, context)));
    const auto cancelled_sum = take(add({x, take(negate(x, context)), zero}, context));
    const auto cancelled = take(coefficients(cancelled_sum, x, CoefficientDomain::Rational, context));
    CHECK(cancelled && cancelled->coefficients.empty());
    Context stopped;
    stopped.cancel();
    const auto interrupted = coefficients(sum, x, CoefficientDomain::Rational, stopped);
    CHECK(!interrupted && interrupted.error().code == ErrorCode::Cancelled);
    return 0;
}

static int shared_input() {
    Context context;
    const auto x = take(symbol("x", context));
    auto graph = take(parse("x^3-x+1", context));
    for (int i = 0; i < 18; ++i) graph = take(add(graph, graph, context));
    const auto decoded = take(decode(take(encode(graph, context)), context));
    Budget budget;
    budget.max_steps = 10000;
    for (auto domain : {CoefficientDomain::Integer, CoefficientDomain::Rational}) {
        Context limited(budget);
        const auto values = take(coefficients(decoded, x, domain, limited));
        CHECK(values && values->conditions.empty() && values->coefficients.size() == 4);
        const int expected[] = {262144, -262144, 0, 262144};
        for (std::size_t i = 0; i < 4; ++i)
            CHECK(take(numeric_equal(values->coefficients[i], take(integer(expected[i], context)), context)));
    }
    budget.max_output_nodes = 10000;
    Context small(budget);
    const auto exhausted = coefficients(graph, x, CoefficientDomain::Integer, small);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context stopped;
    stopped.cancel();
    const auto failed = coefficients(graph, x, CoefficientDomain::Rational, stopped);
    CHECK(!failed && failed.error().code == ErrorCode::Cancelled);

    const auto term = take(parse("x^37", context));
    const auto sparse = take(subtract(take(add({x, term, term}, context)), term, context));
    auto values = take(coefficients(sparse, x, CoefficientDomain::Integer, context));
    CHECK(values && values->coefficients.size() == 38);
    for (std::size_t i = 0; i < values->coefficients.size(); ++i)
        CHECK(take(numeric_equal(values->coefficients[i], take(integer(i == 1 || i == 37, context)), context)));
    const auto truncated = take(subtract(sparse, term, context));
    values = take(coefficients(truncated, x, CoefficientDomain::Integer, context));
    CHECK(values && values->coefficients.size() == 2 && values->coefficients.front().number_properties()->zero);
    const auto conditional = take(parse("x/a", context));
    const auto repeated = take(add(conditional, conditional, context));
    values = take(coefficients(repeated, x, CoefficientDomain::Symbolic, context));
    CHECK(values && !values->conditions.empty() && values->coefficients.size() == 2);
    CHECK(!take(coefficients(repeated, x, CoefficientDomain::Integer, context)));
    return 0;
}

static int division() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto a = take(parse("x^5+2*x^3-7*x+4", context));
    const auto b = take(parse("2*x^2+3", context));
    auto divided = take(div_mod(a, b, x, CoefficientDomain::Rational, context));
    CHECK(divided && divided->conditions.empty());
    auto reconstruction = take(add(take(multiply(divided->quotient, b, context)), divided->remainder, context));
    CHECK(same_polynomial(reconstruction, a, x, CoefficientDomain::Rational, context));
    CHECK(take(coefficients(divided->remainder, x, CoefficientDomain::Rational, context))->coefficients.size() < 3);
    CHECK(!take(div_mod(a, b, x, CoefficientDomain::Integer, context)));
    auto pseudo = take(pseudo_divide(a, b, x, CoefficientDomain::Integer, context));
    CHECK(pseudo);
    reconstruction = take(add(take(multiply(pseudo->quotient, b, context)), pseudo->remainder, context));
    CHECK(same_polynomial(reconstruction, take(multiply(pseudo->multiplier, a, context)),
                          x, CoefficientDomain::Integer, context));
    CHECK(take(coefficients(pseudo->remainder, x, CoefficientDomain::Integer, context))->coefficients.size() < 3);
    auto skipped = take(pseudo_divide(take(parse("x^4", context)), take(parse("2*x^2", context)),
                                      x, CoefficientDomain::Integer, context));
    CHECK(skipped && skipped->remainder.number_properties()->zero);
    CHECK(take(numeric_equal(skipped->multiplier, take(integer(2, context)), context)));
    CHECK(same_polynomial(skipped->quotient, take(parse("x^2", context)), x, CoefficientDomain::Integer, context));
    auto zero = take(integer(0, context));
    auto empty = take(div_mod(zero, b, x, CoefficientDomain::Integer, context));
    CHECK(empty && empty->quotient.number_properties()->zero && empty->remainder.number_properties()->zero);
    auto failed = div_mod(a, zero, x, CoefficientDomain::Rational, context);
    CHECK(!failed && failed.error().code == ErrorCode::Domain);
    auto failed_pseudo = pseudo_divide(a, zero, x, CoefficientDomain::Integer, context);
    CHECK(!failed_pseudo && failed_pseudo.error().code == ErrorCode::Domain);
    auto lower = take(pseudo_divide(x, b, x, CoefficientDomain::Integer, context));
    CHECK(lower && lower->quotient.number_properties()->zero && equal(lower->remainder, x, context));
    CHECK(take(numeric_equal(lower->multiplier, take(integer(1, context)), context)));
    return 0;
}

static int normalization() {
    Context context;
    const auto x = take(symbol("x", context));
    auto value = take(parse("-6*x^2+12*x-6", context));
    auto c = take(content(value, x, CoefficientDomain::Integer, context));
    CHECK(c && take(numeric_equal(c->expression, take(integer(6, context)), context)));
    auto primitive = take(primitive_part(value, x, CoefficientDomain::Integer, context));
    CHECK(primitive && same_polynomial(primitive->expression, take(parse("(x-1)^2", context)),
                                       x, CoefficientDomain::Integer, context));
    auto normalized = take(monic(value, x, CoefficientDomain::Integer, context));
    CHECK(normalized && same_polynomial(normalized->expression, primitive->expression, x, CoefficientDomain::Integer, context));
    CHECK(!take(monic(take(parse("2*x+1", context)), x, CoefficientDomain::Integer, context)));
    auto rational_content = take(content(value, x, CoefficientDomain::Rational, context));
    CHECK(rational_content && take(numeric_equal(rational_content->expression, take(integer(1, context)), context)));
    const auto zero = take(integer(0, context));
    CHECK(take(content(zero, x, CoefficientDomain::Rational, context))->expression.number_properties()->zero);
    CHECK(take(primitive_part(zero, x, CoefficientDomain::Integer, context))->expression.number_properties()->zero);
    CHECK(take(monic(zero, x, CoefficientDomain::Rational, context))->expression.number_properties()->zero);
    for (const auto domain : {CoefficientDomain::Integer, CoefficientDomain::Rational}) {
        auto left = take(parse("6*(x-1)^2*(x+2)", context));
        auto right = take(parse("4*(x-1)^2*(x+3)", context));
        auto common = take(algebra::gcd(left, right, x, domain, context));
        CHECK(common);
        auto expected = take(parse(domain == CoefficientDomain::Integer ? "2*(x-1)^2" : "(x-1)^2", context));
        CHECK(same_polynomial(common->expression, expected, x, domain, context));
        CHECK(take(div_mod(left, common->expression, x, domain, context))->remainder.number_properties()->zero);
        CHECK(take(div_mod(right, common->expression, x, domain, context))->remainder.number_properties()->zero);
        auto with_zero = take(algebra::gcd(zero, left, x, domain, context));
        CHECK(with_zero && same_polynomial(with_zero->expression,
            domain == CoefficientDomain::Integer ? left : take(parse("(x-1)^2*(x+2)", context)), x, domain, context));
        CHECK(take(algebra::gcd(zero, zero, x, domain, context))->expression.number_properties()->zero);
        auto square_free = take(square_free_part(left, x, domain, context));
        CHECK(square_free && same_polynomial(square_free->expression, take(parse("(x-1)*(x+2)", context)), x, domain, context));
        auto constant = take(square_free_part(take(integer(7, context)), x, domain, context));
        CHECK(constant && take(numeric_equal(constant->expression, take(integer(7, context)), context)));
    }
    return 0;
}

static int symbolic() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto a = take(symbol("a", context));
    const auto left = take(parse("(x+a)*(x+1)", context));
    const auto right = take(parse("(x+a)*(a+1)", context));
    auto common = take(algebra::gcd(left, right, x, CoefficientDomain::Symbolic, context));
    CHECK(common && !common->conditions.empty());
    bool nonzero = false;
    for (const auto &condition : common->conditions) nonzero |= condition.property == Property::Nonzero && condition.truth;
    CHECK(nonzero);
    bool excludes_degenerate = false;
    for (const auto &condition : common->conditions) {
        auto subject = specialize(condition.subject, a, take(integer(-1, context)), context);
        auto verdict = take(semantics::query(subject, condition.property, context)).verdict();
        excludes_degenerate |= verdict == Verdict::Disproven && condition.truth;
    }
    CHECK(excludes_degenerate);
    for (const auto parameter : {0, 2, 7}) {
        const auto number = take(integer(parameter, context));
        const auto specialized = specialize(common->expression, a, number, context);
        CHECK(same_polynomial(specialized, take(add(x, number, context)), x, CoefficientDomain::Rational, context));
    }
    auto quadratic = take(algebra::gcd(take(parse("(x^2+a*x+a^2)*(x+2)", context)),
        take(parse("(x^2+a*x+a^2)*(a+3)", context)), x, CoefficientDomain::Symbolic, context));
    CHECK(quadratic && !quadratic->conditions.empty());
    CHECK(same_polynomial(specialize(quadratic->expression, a, take(integer(2, context)), context),
        take(parse("x^2+2*x+4", context)), x, CoefficientDomain::Rational, context));
    auto rational_coefficients = take(algebra::gcd(take(parse("(x+1/a)*(x+2)", context)),
        take(parse("(x+1/a)*(x+3)", context)), x, CoefficientDomain::Symbolic, context));
    CHECK(rational_coefficients && !rational_coefficients->conditions.empty());
    CHECK(same_polynomial(specialize(rational_coefficients->expression, a, take(integer(2, context)), context),
        take(parse("x+1/2", context)), x, CoefficientDomain::Rational, context));
    Context positive_context({}, {}, take(Assumptions::create({{a, Property::Positive}}, context)));
    const auto repeated_source = take(parse("(x+1)^3*((x+1)^4+a*x^2)", context));
    const auto repeated_derivative = take(parse(
        "3*(x+1)^2*((x+1)^4+a*x^2)+(x+1)^3*(4*(x+1)^3+2*a*x)", context));
    const auto repeated = take(algebra::gcd(repeated_source, repeated_derivative, x,
        CoefficientDomain::Symbolic, positive_context));
    CHECK(repeated);
    Context repeated_context({}, {}, take(Assumptions::create(repeated->conditions, positive_context)));
    const auto quotient = take(div_mod(repeated_source, repeated->expression, x,
        CoefficientDomain::Symbolic, repeated_context));
    CHECK(quotient && quotient->remainder.number_properties() && quotient->remainder.number_properties()->zero);
    Context quotient_context({}, {}, take(Assumptions::create(quotient->conditions, repeated_context)));
    const auto remaining_common = take(algebra::gcd(quotient->quotient, repeated->expression, x,
        CoefficientDomain::Symbolic, quotient_context));
    CHECK(remaining_common);
    for (const auto parameter : {2, 5}) {
        const auto specialized = specialize(remaining_common->expression, a, take(integer(parameter, context)), context);
        CHECK(same_polynomial(specialized, take(parse("x+1", context)), x, CoefficientDomain::Rational, context));
    }
    auto divided = take(div_mod(take(parse("x^2+1", context)), take(parse("a*x+1", context)),
                                x, CoefficientDomain::Symbolic, context));
    CHECK(divided && !divided->conditions.empty());
    auto multiplier = take(pseudo_divide(take(parse("x^3+1", context)), take(parse("a*x+1", context)),
                                         x, CoefficientDomain::Symbolic, context));
    CHECK(multiplier && !multiplier->conditions.empty());
    const auto at_two = take(integer(2, context));
    auto q = specialize(divided->quotient, a, at_two, context);
    auto r = specialize(divided->remainder, a, at_two, context);
    CHECK(same_polynomial(take(add(take(multiply(q, take(parse("2*x+1", context)), context)), r, context)),
        take(parse("x^2+1", context)), x, CoefficientDomain::Rational, context));
    auto assumptions = take(Assumptions::create({{a, Property::Nonzero, false}}, context));
    Context specialized_context({}, {}, assumptions);
    auto specialized_degree = take(coefficients(take(parse("a*x^2+x", context)), x,
        CoefficientDomain::Symbolic, specialized_context));
    CHECK(specialized_degree && specialized_degree->coefficients.size() == 2);
    auto zero_divisor = div_mod(x, take(multiply(a, x, context)), x, CoefficientDomain::Symbolic, specialized_context);
    CHECK(!zero_divisor && zero_divisor.error().code == ErrorCode::Domain);
    return 0;
}

static int resultants() {
    Context context;
    const auto x = take(symbol("x", context));
    struct Example { const char *left; const char *right; const char *result; };
    for (const auto &example : {
             Example{"x^2-1", "x+1", "0"}, {"x^2-1", "x-2", "3"},
             {"x^2-1", "x^2-4", "9"}, {"x^2-1", "x^2+x-2", "0"},
             {"x^3-1", "x^2+1", "2"}, {"2*x+3", "5*x+7", "-1"},
             {"2", "x^3+1", "8"}, {"x^3+1", "2", "8"}, {"2", "3", "1"},
             {"0", "x+1", "0"}, {"x+1", "0", "0"}}) {
        auto result = take(resultant(take(parse(example.left, context)), take(parse(example.right, context)),
                                      x, CoefficientDomain::Integer, context));
        CHECK(result && take(numeric_equal(result->expression, take(parse(example.result, context)), context)));
    }
    auto symbolic = take(resultant(take(parse("a*x+b", context)), take(parse("c*x+d", context)),
                                    x, CoefficientDomain::Symbolic, context));
    CHECK(symbolic && equal(symbolic->expression, take(parse("a*d-b*c", context)), context));
    return 0;
}

static int factors_and_roots() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto expression = take(parse("-7/3*(x-1)^3*(x+2)^2*(x^2+1)", context));
    auto factors = take(square_free_factor(expression, x, context));
    CHECK(factors && factors->factors.size() == 3);
    CHECK(take(numeric_equal(factors->coefficient, take(parse("-7/3", context)), context)));
    auto reconstruction = factors->coefficient;
    for (const auto &factor : factors->factors) {
        CHECK(factor.multiplicity > 0);
        reconstruction = take(multiply(reconstruction, take(power(factor.expression,
            take(numbers::from_unsigned(factor.multiplicity, context)), context)), context));
    }
    CHECK(same_polynomial(reconstruction, expression, x, CoefficientDomain::Rational, context));
    CHECK(factors->factors[0].multiplicity == 1 && factors->factors[1].multiplicity == 2 && factors->factors[2].multiplicity == 3);
    CHECK(same_polynomial(factors->factors[0].expression, take(parse("x^2+1", context)), x, CoefficientDomain::Rational, context));
    auto roots = take(rational_roots(expression, x, context));
    CHECK(roots && roots->kind == RationalRootSet::Finite && roots->roots.size() == 2);
    std::size_t ones = 0, negatives = 0;
    for (const auto &root : roots->roots) {
        if (take(numeric_equal(root.expression, take(integer(1, context)), context))) ones = root.multiplicity;
        if (take(numeric_equal(root.expression, take(integer(-2, context)), context))) negatives = root.multiplicity;
    }
    CHECK(ones == 3 && negatives == 2);
    auto fractional = take(rational_roots(take(parse("-1000000000000000000000000000000/7*(x+1/2)^2*(x-2/3)", context)), x, context));
    CHECK(fractional && fractional->roots.size() == 2);
    std::size_t halves = 0, thirds = 0;
    for (const auto &root : fractional->roots) {
        if (take(numeric_equal(root.expression, take(parse("-1/2", context)), context))) halves = root.multiplicity;
        if (take(numeric_equal(root.expression, take(parse("2/3", context)), context))) thirds = root.multiplicity;
    }
    CHECK(halves == 2 && thirds == 1);
    auto large_linear = take(rational_roots(take(parse("x^2*(x-1000000000000000000000000000001/1000000000000000000000000000003)", context)), x, context));
    CHECK(large_linear && large_linear->roots.size() == 2);
    std::size_t zeros = 0, large = 0;
    for (const auto &root : large_linear->roots) {
        if (root.expression.number_properties()->zero) zeros = root.multiplicity;
        if (take(numeric_equal(root.expression,
            take(parse("1000000000000000000000000000001/1000000000000000000000000000003", context)), context)))
            large = root.multiplicity;
    }
    CHECK(zeros == 2 && large == 1);
    auto beyond_scan = take(rational_roots(take(parse("(x-1009)*(x-1013)", context)), x, context));
    CHECK(beyond_scan && beyond_scan->roots.size() == 2);
    Context bounded(test::step_budget(50'000));
    const auto separated = take(rational_roots(take(parse("(x-1000000007)*(x-1000000009)", context)), x, bounded));
    CHECK(separated && separated->roots.size() == 2);
    CHECK(!take(numeric_equal(separated->roots.front().expression, separated->roots.back().expression, context)));
    for (const auto &root : separated->roots) {
        CHECK(root.multiplicity == 1);
        CHECK(take(numeric_equal(root.expression, take(integer(1000000007, context)), context)) ||
            take(numeric_equal(root.expression, take(integer(1000000009, context)), context)));
    }
    const auto mixed = take(rational_roots(take(parse("(x-3/7)^2*(x^2-2)", context)), x, context));
    CHECK(mixed && mixed->roots.size() == 1 && mixed->roots.front().multiplicity == 2);
    CHECK(take(numeric_equal(mixed->roots.front().expression, take(parse("3/7", context)), context)));
    const auto cubic = take(rational_roots(take(parse("(3*x-1)*(x^2-2)", context)), x, context));
    CHECK(cubic && cubic->kind == RationalRootSet::Finite && cubic->roots.size() == 1);
    CHECK(cubic->roots.front().multiplicity == 1 && cubic->roots.front().expression.precision() == 0);
    CHECK(take(numeric_equal(cubic->roots.front().expression, take(parse("1/3", context)), context)));
    const auto irrational = take(rational_roots(take(parse("x^3-2", context)), x, context));
    CHECK(irrational && irrational->kind == RationalRootSet::Finite && irrational->roots.empty());
    auto no_roots = take(rational_roots(take(parse("x^2+1", context)), x, context));
    CHECK(no_roots && no_roots->kind == RationalRootSet::Finite && no_roots->roots.empty());
    auto constant = take(rational_roots(take(integer(7, context)), x, context));
    CHECK(constant && constant->kind == RationalRootSet::Finite && constant->roots.empty());
    auto all = take(rational_roots(take(integer(0, context)), x, context));
    CHECK(all && all->kind == RationalRootSet::AllRationals && all->roots.empty());
    for (const auto n : {0, 7}) {
        auto factor = take(square_free_factor(take(integer(n, context)), x, context));
        CHECK(factor && factor->factors.empty());
        CHECK(take(numeric_equal(factor->coefficient, take(integer(n, context)), context)));
    }
    CHECK(!take(square_free_factor(take(parse("x+approximate(0,15)", context)), x, context)));
    CHECK(!take(rational_roots(take(parse("x+a", context)), x, context)));
    CHECK(!take(rational_roots(take(parse("x+approximate(0,15)", context)), x, context)));
    return 0;
}

static int resources() {
    Context setup;
    const auto x = take(symbol("x", setup));
    const auto expression = take(parse("(x+1)^10", setup));
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    auto exhausted = coefficients(expression, x, CoefficientDomain::Integer, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context no_steps(budget);
    const auto no_search = rational_roots(expression, x, no_steps);
    CHECK(!no_search && no_search.error().code == ErrorCode::ResourceLimit);
    for (int limit = 0; limit < 4; ++limit) {
        Budget restricted;
        if (limit == 0) restricted.max_output_nodes = 1;
        if (limit == 1) restricted.max_expansion_terms = 1;
        if (limit == 2) restricted.max_depth = 1;
        if (limit == 3) restricted.max_integer_bits = 1;
        Context restriction(restricted);
        const auto failed = rational_roots(expression, x, restriction);
        CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
    }
    budget = {};
    budget.max_expansion_terms = 4;
    Context terms(budget);
    exhausted = coefficients(expression, x, CoefficientDomain::Integer, terms);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_output_nodes = 4;
    Context nodes(budget);
    exhausted = coefficients(expression, x, CoefficientDomain::Integer, nodes);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    auto enormous = take(parse("x^18446744073709551616", setup));
    Context degree;
    exhausted = coefficients(enormous, x, CoefficientDomain::Integer, degree);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_depth = 2;
    Context shallow(budget);
    exhausted = coefficients(expression, x, CoefficientDomain::Integer, shallow);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_integer_bits = 8;
    Context small_integers(budget);
    exhausted = coefficients(take(parse("(100*x+1)^4", setup)), x, CoefficientDomain::Integer, small_integers);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto cancellation = rational_roots(expression, x, cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    Context owned;
    bool wrong_thread = false;
    std::thread worker([&] {
        auto result = square_free_factor(expression, x, owned);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    auto moved = take(integer(1, setup));
    const auto retained = std::move(moved);
    auto invalid = coefficients(moved, x, CoefficientDomain::Rational, setup);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(retained.number_properties()->integer);
    budget = {};
    budget.max_steps = 50'000;
    Context bounded_search(budget);
    auto search = rational_roots(take(parse("x^2+100000000000000000000000000000000000000003", setup)), x, bounded_search);
    CHECK(search && search.value() && search.value()->kind == RationalRootSet::Finite &&
        search.value()->roots.empty());
    return 0;
}

int unit_test_polynomial(int, char **) {
    try {
        if (recognition() || nary_recognition() || shared_input() || division() || normalization() ||
            symbolic() || resultants() || factors_and_roots() || resources()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
