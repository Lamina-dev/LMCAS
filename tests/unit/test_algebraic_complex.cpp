#include <lmcas/algebraic.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>
#include <utility>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using namespace lmcas::algebra;
using test::expr;
using test::number;
using test::take;

static Expression root(const Expression &polynomial, const Expression &variable, std::size_t index, Context &context) {
    auto result = take(algebraic_root(polynomial, variable, index, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "rational polynomial was not recognized"};
    return std::move(*result);
}
static bool near_zero(const Expression &value, const Expression &tolerance, Context &context) {
    return take(numeric_compare(value, take(negate(tolerance, context)), context)) > 0 &&
        take(numeric_compare(value, tolerance, context)) < 0;
}
static int residual(const Expression &polynomial, const Expression &variable,
                    const Expression &value, Context &context) {
    const auto evaluated = take(substitute(polynomial, take(rule(variable, value, context)), context));
    CHECK(take(semantics::equivalent(evaluated, number(0, context), context)).verdict() == semantics::Verdict::Proven);
    const auto simplified = take(semantics::simplify(evaluated, context));
    CHECK(take(numeric_equal(simplified.expression(), number(0, context), context)));
    return 0;
}

static int rational_coordinates() {
    struct Fixture { const char *polynomial; const char *real; const char *imaginary; std::size_t index; };
    const Fixture fixtures[] = {
        {"x^4+3*x^2-6*x+10", "-1", "-2", 0},
        {"x^4+3*x^2-6*x+10", "-1", "2", 1},
        {"x^4+3*x^2-6*x+10", "1", "-1", 2},
        {"x^4+3*x^2-6*x+10", "1", "1", 3},
        {"(x^2+1/1048576)*(x^2+4/1048576)", "0", "-1/512", 0},
        {"(x^2+1/1048576)*(x^2+4/1048576)", "0", "-1/1024", 1},
        {"(x^2+1/1048576)*(x^2+4/1048576)", "0", "1/1024", 2},
        {"(x^2+1/1048576)*(x^2+4/1048576)", "0", "1/512", 3},
        {"(x^2+1)*(x-2)*(x+3)", "-3", "0", 0},
        {"(x^2+1)*(x-2)*(x+3)", "2", "0", 1},
        {"(x^2+1)*(x-2)*(x+3)", "0", "-1", 2},
        {"(x^2+1)*(x-2)*(x+3)", "0", "1", 3}
    };
    for (const auto &fixture : fixtures) {
        Context context;
        const auto x = take(symbol("x", context));
        const auto polynomial = expr(fixture.polynomial, context);
        const auto selected = root(polynomial, x, fixture.index, context);
        const auto real = expr(fixture.real, context), imaginary = expr(fixture.imaginary, context);
        const auto expected = take(complex(real, imaginary, context));
        CHECK(take(numeric_equal(selected, expected, context)));
        CHECK(residual(polynomial, x, selected, context) == 0);
        for (const std::int64_t precision : {15, 100}) {
            const auto value = take(approximate(selected, precision, context));
            CHECK(take(numeric_equal(value, expected, context)));
        }
    }
    return 0;
}

static int cubic_precision() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto polynomial = expr("x^3-1", context);
    const auto real = root(polynomial, x, 0, context);
    CHECK(take(numeric_equal(real, number(1, context), context)));
    const auto negative = root(polynomial, x, 1, context);
    const auto positive = root(polynomial, x, 2, context);
    CHECK(take(semantics::query(real, semantics::Property::Real, context)).verdict() == semantics::Verdict::Proven);
    for (const auto &selected : {negative, positive}) {
        CHECK(take(semantics::query(selected, semantics::Property::Real, context)).verdict() == semantics::Verdict::Disproven);
        CHECK(take(semantics::query(selected, semantics::Property::Finite, context)).verdict() == semantics::Verdict::Proven);
        const auto exported = export_binary64(selected, context);
        CHECK(!exported && exported.error().code == ErrorCode::InvalidArgument);
        const auto ordered = numeric_compare(selected, real, context);
        CHECK(!ordered && ordered.error().code == ErrorCode::InvalidArgument);
        CHECK(residual(polynomial, x, selected, context) == 0);
    }
    for (const std::int64_t precision : {15, 100}) {
        const auto low = take(approximate(negative, precision, context));
        const auto high = take(approximate(positive, precision, context));
        CHECK(low.kind() == ExpressionKind::Complex && high.kind() == ExpressionKind::Complex);
        const auto a = take(high.child(0)), b = take(high.child(1));
        CHECK(a.precision() == precision && b.precision() == precision);
        CHECK(take(numeric_equal(a, expr("-1/2", context), context)));
        CHECK(take(numeric_equal(a, take(low.child(0)), context)));
        CHECK(take(numeric_equal(b, take(negate(take(low.child(1)), context)), context)));
        CHECK(take(numeric_compare(b, number(0, context), context)) > 0);
        const auto error = take(subtract(take(multiply(b, b, context)), expr("3/4", context), context));
        CHECK(near_zero(error, expr(precision == 15 ? "1e-13" : "1e-98", context), context));
        for (const auto rounding : {Rounding::Floor, Rounding::Ceiling}) {
            NumericalPolicy policy;
            policy.rounding = rounding;
            Context directed({}, policy);
            const auto value = take(approximate(positive, precision, directed));
            const auto imag = take(value.child(1));
            // The rational square comparison is independent of the root isolator.
            const auto squared = take(multiply(imag, imag, directed));
            const auto order = take(numeric_compare(squared, expr("3/4", directed), directed));
            CHECK(rounding == Rounding::Floor ? order <= 0 : order >= 0);
            CHECK(near_zero(take(subtract(squared, expr("3/4", directed), directed)),
                expr(precision == 15 ? "1e-13" : "1e-98", directed), directed));
        }
    }
    return 0;
}

static int cubic_distinction() {
    Context context;
    const auto t = take(symbol("t", context)), x = take(symbol("x", context));
    const auto polynomial = expr("t^3-2", context);
    const auto zero = number(0, context);
    const Expression roots[]{root(polynomial, t, 0, context), root(polynomial, t, 1, context),
                             root(polynomial, t, 2, context)};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const auto difference = take(subtract(roots[i], roots[j], context));
            const auto nonzero = take(semantics::query(difference, semantics::Property::Nonzero, context));
            CHECK(nonzero.verdict() == (i == j ? semantics::Verdict::Disproven : semantics::Verdict::Proven));
            CHECK(nonzero.conditions().empty());
            const auto equality = take(semantics::equivalent(difference, zero, context));
            CHECK(equality.verdict() == (i == j ? semantics::Verdict::Proven : semantics::Verdict::Disproven));
            CHECK(equality.conditions().empty());
        }
        const auto symbolic = take(subtract(roots[i], x, context));
        CHECK(take(semantics::query(symbolic, semantics::Property::Nonzero, context)).verdict() ==
              semantics::Verdict::Undetermined);
    }
    // Different defining polynomials can certify the same point.
    const auto same_root = root(expr("(t^3-2)*(t-7)", context), t, 0, context);
    CHECK(take(semantics::query(take(subtract(roots[0], same_root, context)),
        semantics::Property::Nonzero, context)).verdict() == semantics::Verdict::Disproven);
    return 0;
}

static int arithmetic_closure() {
    Context setup;
    const auto x = take(symbol("x", setup));
    const auto polynomial = expr("x^2+x+1", setup);
    const auto lower = root(polynomial, x, 0, setup);
    const auto upper = root(polynomial, x, 1, setup);
    struct Fixture {
        Outcome<Expression> (*operation)(Expression, Expression, Context &);
        const char *expected;
    };
    // The conjugate cube roots of unity have sum -1 and product 1.
    const Fixture fixtures[] = {
        {add, "-1"},
        {subtract, "algebraic_root(t,0,t^2+3)"},
        {multiply, "1"},
        {divide, "algebraic_root(t,1,t^2+t+1)"}
    };
    for (const auto &fixture : fixtures) {
        Context context;
        const auto input = take(fixture.operation(lower, upper, context));
        const auto result = take(semantics::simplify(input, context));
        CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
        CHECK(result.expression().precision() == 0);
        CHECK(take(numeric_equal(result.expression(), expr(fixture.expected, context), context)));
    }
    return 0;
}

static int common_source() {
    Context setup;
    const auto t = take(symbol("t", setup));
    const auto alpha = root(expr("t^15+122*t^10-122*t^5-1", setup), t, 0, setup);
    const auto simplify = [](Expression value, Context &context) {
        return take(semantics::formal_simplify(value, context)).expression();
    };
    const auto left = take(multiply(expr("-4414/5", setup), take(power(alpha, number(6, setup), setup)), setup));
    const auto right = take(multiply(expr("48787/55", setup), alpha, setup));
    const auto a = simplify(left, setup), b = simplify(right, setup);
    // On the first real sheet t^2+3t+1=0, so the sum is (7040563/55)t+48554.
    const auto expected = root(expr("3025*t^2+867941195*t+296100554039", setup), t, 0, setup);
    Budget budget;
    budget.max_steps = 12'000'000;
    Context context(budget);
    const auto combined = simplify(take(add(a, b, context)), context);
    CHECK(take(numeric_equal(combined, expected, context)));
    return 0;
}

static int roots_of_unity() {
    Context context;
    const auto one = number(1, context);
    const auto w = expr("algebraic_root(t,1,t^3-1)", context);
    const auto square = take(power(w, number(2, context), context));
    const auto sum = take(add({one, w, square}, context));
    const auto zero = take(semantics::simplify(sum, context));
    CHECK(zero.kind() == semantics::ResultKind::Value && zero.conditions().empty());
    CHECK(same_structure(zero.expression(), number(0, context)));
    const auto conjugate = take(apply(Function::Conjugate, w, context));
    const auto other = take(semantics::simplify(conjugate, context));
    CHECK(other.conditions().empty());
    CHECK(same_structure(other.expression(), expr("algebraic_root(t,2,t^3-1)", context)));
    for (const auto &product : {take(multiply({w, w, w}, context)), take(multiply(conjugate, w, context))}) {
        const auto unit = take(semantics::simplify(product, context));
        CHECK(unit.kind() == semantics::ResultKind::Value && unit.conditions().empty());
        CHECK(same_structure(unit.expression(), one));
    }
    const auto reflected = take(semantics::simplify(
        expr("conjugate(algebraic_root(t,0,(t^2+1)*(t^2+4)))", context), context));
    CHECK(same_structure(reflected.expression(), expr("algebraic_root(t,3,(t^2+1)*(t^2+4))", context)));
    return 0;
}

static int parametric_remainders() {
    Context context;
    const auto a = expr("a", context), zero = number(0, context), one = number(1, context), two = number(2, context);
    std::vector<Expression> roots;
    for (int i = 0; i < 5; ++i) {
        const auto r = take(apply(Function::RootOf, {number(i, context), number(-2, context), a, zero, zero, zero}, context));
        roots.push_back(r);
        const auto fifth = take(power(r, number(5, context), context));
        const auto top = take(add(fifth, take(multiply(a, r, context)), context));
        const auto residual = take(subtract(top, two, context));
        const auto sixth = take(power(r, number(6, context), context));
        const auto linear = take(multiply(number(-2, context), r, context));
        const auto quadratic = take(multiply({a, r, r}, context));
        const auto nary = take(add({sixth, quadratic, linear}, context));
        CHECK(quadratic.kind() == ExpressionKind::NaryMultiply && nary.kind() == ExpressionKind::NaryAdd);
        const auto second = take(multiply(a, take(power(r, two, context)), context));
        const auto binary = take(subtract(take(add(sixth, second, context)), take(multiply(two, r, context)), context));
        for (const auto &value : {residual, nary, binary}) {
            const auto result = take(semantics::simplify(value, context));
            CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
            CHECK(same_structure(result.expression(), zero));
            CHECK(take(semantics::query(value, semantics::Property::Nonzero, context)).verdict() ==
                  semantics::Verdict::Disproven);
        }
        const auto unit = take(semantics::simplify(take(divide(top, two, context)), context));
        CHECK(unit.kind() == semantics::ResultKind::Value && unit.conditions().empty());
        CHECK(same_structure(unit.expression(), one));
        const auto pole = divide(one, residual, context);
        if (pole) CHECK(test::fails(semantics::simplify(pole.value(), context), ErrorCode::Domain));
        else CHECK(pole.error().code == ErrorCode::Domain);
    }
    const auto sum = take(semantics::simplify(take(add(roots, context)), context));
    const auto product = take(semantics::simplify(take(multiply(roots, context)), context));
    CHECK(sum.conditions().empty() && same_structure(sum.expression(), zero));
    CHECK(product.conditions().empty() && same_structure(product.expression(), two));
    std::vector<Expression> terms;
    for (std::size_t i = 0; i < roots.size(); ++i) {
        auto factors = roots;
        factors.erase(factors.begin() + i);
        terms.push_back(take(multiply(std::move(factors), context)));
    }
    const auto fourth = take(semantics::simplify(take(add(terms, context)), context));
    CHECK(fourth.conditions().empty() && same_structure(fourth.expression(), a));
    roots.back() = roots.front();
    const auto duplicate = take(semantics::simplify(take(add(roots, context)), context));
    CHECK(!same_structure(duplicate.expression(), zero));
    return 0;
}

static int specialization_premises() {
    Context context;
    const auto a = expr("a", context), one = number(1, context);
    for (const char *text : {"a*root_of(0,-1/a,0)^2", "(root_of(1,-a,0)^2)/a"}) {
        const auto input = expr(text, context);
        const auto ordinary = take(semantics::simplify(input, context));
        CHECK(!same_structure(ordinary.expression(), one));
        const auto formal = take(semantics::formal_simplify(input, context));
        CHECK(formal.kind() == semantics::ResultKind::Conditional && same_structure(formal.expression(), one));
        CHECK(formal.conditions().size() == 1);
        const auto &guard = formal.conditions().front();
        CHECK(guard.property == semantics::Property::Nonzero && guard.truth && same_structure(guard.subject, a));
        const auto singular = take(semantics::substitute(guard, take(rule(a, number(0, context), context)), context));
        CHECK(take(semantics::query(singular, context)).verdict() == semantics::Verdict::Disproven);
    }
    // At a = 0 both sheets coincide. A nonconstant remainder is not a nonzero certificate.
    const auto residue = expr("root_of(0,-a,0)^3-root_of(0,-a,0)", context);
    CHECK(take(semantics::query(residue, semantics::Property::Nonzero, context)).verdict() ==
          semantics::Verdict::Undetermined);
    const auto at_one = take(substitute(residue, take(rule(a, one, context)), context));
    CHECK(same_structure(take(semantics::simplify(at_one, context)).expression(), number(0, context)));
    const auto difference = expr("root_of(0,-a,0)-root_of(1,-a,0)", context);
    CHECK(take(semantics::query(difference, semantics::Property::Nonzero, context)).verdict() ==
          semantics::Verdict::Undetermined);
    const auto at_zero = take(substitute(difference, take(rule(a, number(0, context), context)), context));
    CHECK(same_structure(take(semantics::simplify(at_zero, context)).expression(), number(0, context)));
    return 0;
}

static int generic_quintics() {
    // The second polynomial is Eisenstein at 2, and 5*x^4+2 is positive on R.
    for (const char *source : {"x^5+x+1", "x^5+2*x+2"}) {
        Context setup;
        const auto x = take(symbol("x", setup));
        const auto polynomial = expr(source, setup);
        std::vector<Expression> roots;
        for (std::size_t index = 0; index < 5; ++index) {
            Context context;
            roots.push_back(root(polynomial, x, index, context));
            CHECK(residual(polynomial, x, roots.back(), context) == 0);
            CHECK(take(semantics::query(roots.back(), semantics::Property::Real, context)).verdict() ==
                (index == 0 ? semantics::Verdict::Proven : semantics::Verdict::Disproven));
        }
        CHECK(take(numeric_compare(roots.front(), number(-1, setup), setup)) > 0);
        CHECK(take(numeric_compare(roots.front(), number(0, setup), setup)) < 0);
        Budget budget;
        // Five certified roots, both coordinates and residuals share this budget.
        budget.max_steps = 125'000'000;
        for (const std::int64_t precision : {15, 100}) {
            Context context(budget);
            std::vector<Expression> values;
            for (const auto &selected : roots) values.push_back(take(approximate(selected, precision, context)));
            for (const std::size_t first : {std::size_t{1}, std::size_t{3}}) {
                CHECK(values[first].kind() == ExpressionKind::Complex);
                CHECK(values[first + 1].kind() == ExpressionKind::Complex);
                const auto a = take(values[first].child(0)), b = take(values[first].child(1));
                CHECK(a.precision() == precision && b.precision() == precision);
                CHECK(take(numeric_equal(a, take(values[first + 1].child(0)), context)));
                CHECK(take(numeric_equal(b, take(negate(take(values[first + 1].child(1)), context)), context)));
                CHECK(take(numeric_compare(b, number(0, context), context)) < 0);
            }
            CHECK(take(numeric_compare(take(values[1].child(0)), take(values[3].child(0)), context)) < 0);
            const auto tolerance = expr(precision == 15 ? "1e-11" : "1e-95", context);
            for (const auto &value : values) {
                const auto evaluated = take(substitute(polynomial, take(rule(x, value, context)), context));
                const auto error = take(approximate(evaluated, precision, context));
                if (error.kind() == ExpressionKind::Complex) {
                    CHECK(near_zero(take(error.child(0)), tolerance, context));
                    CHECK(near_zero(take(error.child(1)), tolerance, context));
                } else CHECK(near_zero(error, tolerance, context));
            }
        }
    }
    return 0;
}

static int identity_and_codecs() {
    Context context;
    const auto x = take(symbol("x", context)), t = take(symbol("t", context));
    const auto selected = root(expr("x^3-1", context), x, 1, context);
    const auto scaled = root(expr("-7/3*(x^3-1)", context), x, 1, context);
    const auto repeated = root(expr("(t^3-1)^3", context), t, 1, context);
    CHECK(same_structure(selected, scaled) && same_structure(selected, repeated));
    CHECK(structural_hash(selected) == structural_hash(repeated));
    CHECK(take(free_variables(selected, context)).empty());
    const auto replacement = take(rule(x, number(17, context), context));
    CHECK(same_structure(selected, take(substitute(selected, replacement, context))));
    const auto encoded = take(encode(selected, context));
    const auto decoded = take(decode(encoded, context));
    CHECK(same_structure(selected, decoded));
    CHECK(take(encode(decoded, context)) == encoded);
    CHECK(take(numeric_equal(take(approximate(selected, 100, context)),
        take(approximate(decoded, 100, context)), context)));
    auto invalid = algebraic_root(expr("x^2+1", context), x, 2, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    return 0;
}

static int execution_and_lifetime() {
    Context setup;
    const auto x = take(symbol("x", setup));
    const auto polynomial = expr("x^5+2*x+2", setup);
    Budget budget;
    budget.max_steps = 8;
    Context limited(budget);
    auto result = algebraic_root(polynomial, x, 1, limited);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_expansion_terms = 2;
    Context storage(budget);
    result = algebraic_root(polynomial, x, 1, storage);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    result = algebraic_root(polynomial, x, 1, cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        auto value = algebraic_root(polynomial, x, 1, setup);
        wrong_thread = !value && value.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    const auto surviving = [] {
        Context owner;
        return root(expr("x^3-1", owner), take(symbol("x", owner)), 2, owner);
    }();
    CHECK(take(approximate(surviving, 100, setup)).kind() == ExpressionKind::Complex);
    const auto stopped = approximate(surviving, 100, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Context small(budget);
    const auto exhausted = approximate(surviving, 100, small);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return 0;
}

int unit_test_algebraic_complex(int, char **) {
    try {
        if (rational_coordinates() || cubic_precision() || cubic_distinction() || arithmetic_closure() ||
            common_source() || roots_of_unity() || parametric_remainders() || specialization_premises() ||
            generic_quintics() || identity_and_codecs() || execution_and_lifetime()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "complex algebraic root failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
