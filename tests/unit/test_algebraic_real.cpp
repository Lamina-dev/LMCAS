#include <lmcas/algebra.hpp>
#include <lmcas/algebraic.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <array>
#include <cstdio>
#include <limits>
#include <thread>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using lmcas::algebra::algebraic_root;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::fails;
using test::take;

static Expression root(const char *text, const char *variable, std::size_t index, Context &context) {
    auto result = take(algebraic_root(expr(text, context), take(symbol(variable, context)), index, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "expected rational polynomial root"};
    return std::move(*result);
}

static int real_order() {
    Context context;
    const auto negative = root("x^2-2", "x", 0, context);
    const auto positive = root("x^2-2", "x", 1, context);
    const auto zero = expr("0", context);
    CHECK(take(numeric_compare(negative, positive, context)) < 0);
    CHECK(take(numeric_compare(negative, expr("-2", context), context)) > 0);
    CHECK(take(numeric_compare(negative, expr("-1", context), context)) < 0);
    CHECK(take(numeric_compare(positive, expr("1", context), context)) > 0);
    CHECK(take(numeric_compare(positive, expr("2", context), context)) < 0);
    CHECK(!take(numeric_equal(negative, positive, context)));
    CHECK(take(numeric_compare(negative, zero, context)) < 0);
    CHECK(take(numeric_compare(zero, positive, context)) < 0);
    for (const auto &value : {negative, positive}) {
        CHECK(value.precision() == 0);
        CHECK(take(semantics::query(value, Property::Defined, context)).verdict() == Verdict::Proven);
        CHECK(take(semantics::query(value, Property::Real, context)).verdict() == Verdict::Proven);
        CHECK(take(semantics::query(value, Property::Finite, context)).verdict() == Verdict::Proven);
        CHECK(take(semantics::query(value, Property::Nonzero, context)).verdict() == Verdict::Proven);
        auto residual = take(subtract(take(power(value, expr("2", context), context)), expr("2", context), context));
        auto simplified = take(semantics::simplify(residual, context));
        CHECK(simplified.conditions().empty());
        CHECK(take(numeric_equal(simplified.expression(), zero, context)));
    }
    CHECK(take(semantics::query(negative, Property::Positive, context)).verdict() == Verdict::Disproven);
    CHECK(take(semantics::query(positive, Property::Positive, context)).verdict() == Verdict::Proven);
    return 0;
}

static int rational_roots_and_endpoints() {
    Context context;
    const auto third = root("3*x-1", "x", 0, context);
    CHECK(take(numeric_equal(third, expr("1/3", context), context)));
    const auto rational = take(semantics::simplify(third, context));
    CHECK(rational.kind() == semantics::ResultKind::Value && rational.conditions().empty());
    CHECK(same_structure(rational.expression(), expr("1/3", context)));
    const auto zero = root("x^5", "x", 0, context);
    CHECK(take(numeric_equal(zero, expr("0", context), context)));
    CHECK(take(semantics::query(zero, Property::Integer, context)).verdict() == Verdict::Proven);
    const char *expected[] = {"-2", "-1", "0", "1", "2"};
    for (std::size_t i = 0; i < 5; ++i) {
        const auto value = root("x*(x^2-1)*(x^2-4)", "x", i, context);
        CHECK(take(numeric_equal(value, expr(expected[i], context), context)));
        CHECK(take(numeric_compare(value, expr(expected[i], context), context)) == 0);
        CHECK(take(numeric_equal(take(approximate(value, 15, context)), expr(expected[i], context), context)));
    }
    // Splitting x^3-x at zero makes zero the endpoint of the other two roots.
    for (std::size_t i = 0; i < 3; ++i) {
        const auto value = root("x^3-x", "x", i, context);
        const auto exact_value = take(integer(static_cast<std::int64_t>(i) - 1, context));
        const auto reduced = take(semantics::simplify(value, context));
        CHECK(reduced.kind() == semantics::ResultKind::Value && reduced.conditions().empty());
        CHECK(reduced.expression().kind() == ExpressionKind::Number);
        CHECK(same_structure(reduced.expression(), exact_value));
        CHECK(take(numeric_equal(value, exact_value, context)));
        CHECK(take(numeric_equal(take(approximate(value, 100, context)), exact_value, context)));
    }
    return 0;
}

static int canonical_identity() {
    Context context;
    const auto x = take(symbol("x", context));
    for (std::size_t i = 0; i < 2; ++i) {
        const auto original = root("x^2-2", "x", i, context);
        for (const auto &other : {
                 root("-7*(x^2-2)", "x", i, context),
                 root("(x^2-2)^3", "x", i, context),
                 root("(t^2-2)/3", "t", i, context)}) {
            CHECK(same_structure(original, other));
            CHECK(structural_hash(original) == structural_hash(other));
            CHECK(take(encode(original, context)) == take(encode(other, context)));
            const auto proof = take(semantics::equivalent(original, other, context));
            CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        }
        CHECK(take(free_variables(original, context)).empty());
        const auto changed = take(substitute(original, take(rule(x, expr("99", context), context)), context));
        CHECK(same_structure(original, changed));
        const auto decoded = take(decode(take(encode(original, context)), context));
        CHECK(same_structure(original, decoded));
        CHECK(structural_hash(original) == structural_hash(decoded));
        CHECK(take(numeric_compare(original, decoded, context)) == 0);
        const auto replacement = take(rule(original, expr("7", context), context));
        CHECK(take(numeric_equal(take(substitute(decoded, replacement, context)), expr("7", context), context)));
    }
    return 0;
}

static int exact_presentation() {
    Context context;
    for (const auto &sample : {
             std::array<const char *, 3>{"x^2-6*x+7", "(3-sqrt(2))", "(3+sqrt(2))"},
             std::array<const char *, 3>{"-7*(x^2-x-1)", "((1-sqrt(5))/2)", "((1+sqrt(5))/2)"},
             std::array<const char *, 3>{"x^2-12", "(-(2*sqrt(3)))", "(2*sqrt(3))"},
             std::array<const char *, 3>{"4*x^2-25", "-5/2", "5/2"}}) {
        for (std::size_t i = 0; i < 2; ++i) {
            const auto value = root(sample[0], "x", i, context);
            const auto encoded = take(encode(value, context));
            const auto restored = take(decode(encoded, context));
            CHECK(restored.kind() == ExpressionKind::AlgebraicRoot && same_structure(value, restored));
            Context printing(test::step_budget(64));
            const auto shown = take(display(restored, printing, DisplayStyle::WithPrecision));
            CHECK(shown == sample[i + 1]);
            CHECK(take(display(value, context)) == shown);
            CHECK(take(encode(restored, context)) == encoded);
        }
    }
    const auto negative = root("x^2-2", "x", 0, context);
    const auto squared = take(power(negative, expr("2", context), context));
    CHECK(take(display(squared, context)) == "((-sqrt(2))^2)");
    return 0;
}

static int overlapping_and_clustered() {
    Context context;
    const auto square_root = root("x^2-2", "x", 1, context);
    const auto same = root("(x^2-2)*(x-3)", "x", 1, context);
    CHECK(take(numeric_compare(square_root, same, context)) == 0);
    CHECK(take(numeric_equal(square_root, same, context)));
    const auto proof = take(semantics::equivalent(square_root, same, context));
    CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    const auto higher = root("x^2-(2+1/1099511627776)", "x", 1, context);
    CHECK(take(numeric_compare(square_root, higher, context)) < 0);
    CHECK(take(numeric_compare(higher, square_root, context)) > 0);
    CHECK(!take(numeric_equal(square_root, higher, context)));
    const char *expected[] = {"0", "1", "1048577/1048576", "1048578/1048576"};
    for (std::size_t i = 0; i < 4; ++i) {
        Context clustered;
        const auto value = root("x*(x-1)*(1048576*x-1048577)*(1048576*x-1048578)", "x", i, clustered);
        CHECK(take(numeric_compare(value, expr(expected[i], clustered), clustered)) == 0);
        if (i) CHECK(take(numeric_compare(value, expr(expected[i - 1], clustered), clustered)) > 0);
        if (i + 1 < 4) CHECK(take(numeric_compare(value, expr(expected[i + 1], clustered), clustered)) < 0);
    }
    return 0;
}

static int arithmetic_closure() {
    Context setup;
    const auto a = root("x^2-2", "x", 1, setup);
    const auto b = root("x^2-3", "x", 1, setup);
    struct Fixture {
        Outcome<Expression> (*operation)(Expression, Expression, Context &);
        const char *polynomial;
        std::size_t index;
    };
    // (sqrt(3) +/- sqrt(2))^2 = 5 +/- 2*sqrt(6).
    const Fixture fixtures[] = {
        {add, "x^4-10*x^2+1", 3},
        {subtract, "x^4-10*x^2+1", 2},
        {multiply, "x^2-6", 1},
        {divide, "2*x^2-3", 1}
    };
    for (const auto &fixture : fixtures) {
        Context context;
        const auto input = take(fixture.operation(b, a, context));
        const auto result = take(semantics::simplify(input, context));
        CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
        CHECK(result.expression().precision() == 0);
        const auto expected = root(fixture.polynomial, "x", fixture.index, context);
        CHECK(take(numeric_equal(result.expression(), expected, context)));
    }
    return 0;
}

static int root_specific_denominators() {
    for (const std::size_t index : {std::size_t{2}, std::size_t{3}}) {
        Context context;
        const auto a = root("(x^2-2)*(x^2-3)", "x", index, context);
        const auto squared = take(power(a, expr("2", context), context));
        const auto difference = take(subtract(squared, expr("2", context), context));
        const auto reduced = take(semantics::simplify(difference, context));
        CHECK(reduced.kind() == semantics::ResultKind::Value && reduced.conditions().empty());
        CHECK(same_structure(reduced.expression(), expr(index == 2 ? "0" : "1", context)));
        const auto ratio = divide(difference, difference, context);
        if (index == 2) {
            if (ratio) CHECK(fails(semantics::simplify(ratio.value(), context), ErrorCode::Domain));
            else CHECK(ratio.error().code == ErrorCode::Domain);
        } else {
            const auto unit = take(semantics::simplify(take(ratio), context));
            CHECK(unit.kind() == semantics::ResultKind::Value && unit.conditions().empty());
            CHECK(same_structure(unit.expression(), expr("1", context)));
        }
        const auto defined = take(semantics::query(difference, Property::Defined, context));
        CHECK(defined.verdict() == Verdict::Proven && defined.conditions().empty());
        const auto nonzero = take(semantics::query(difference, Property::Nonzero, context));
        CHECK(nonzero.verdict() == (index == 2 ? Verdict::Disproven : Verdict::Proven));
        CHECK(nonzero.conditions().empty());
    }
    Context context;
    const auto a = root("(x^2-2)*(x^2-3)", "x", 2, context);
    const auto denominator = take(subtract(take(power(a, expr("2", context), context)),
        expr("3", context), context));
    // The denominator vanishes at +/-sqrt(3), but equals -1 at the selected root.
    const auto quotient = take(divide(a, denominator, context));
    const auto result = take(semantics::simplify(quotient, context));
    CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
    CHECK(take(numeric_equal(result.expression(), root("x^2-2", "x", 0, context), context)));
    const auto defined = take(semantics::query(quotient, Property::Defined, context));
    CHECK(defined.verdict() == Verdict::Proven && defined.conditions().empty());
    return 0;
}

static int real_first_classification() {
    Context context;
    const auto real = root("(x-2)*(x^2+1)", "x", 0, context);
    const auto lower = root("(x-2)*(x^2+1)", "x", 1, context);
    const auto upper = root("(x-2)*(x^2+1)", "x", 2, context);
    CHECK(take(numeric_equal(real, expr("2", context), context)));
    CHECK(take(numeric_equal(lower, expr("complex(0,-1)", context), context)));
    CHECK(take(numeric_equal(upper, expr("complex(0,1)", context), context)));
    CHECK(take(semantics::query(real, Property::Real, context)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(lower, Property::Real, context)).verdict() == Verdict::Disproven);
    CHECK(take(semantics::query(upper, Property::Real, context)).verdict() == Verdict::Disproven);
    CHECK(fails(numeric_compare(lower, real, context), ErrorCode::InvalidArgument));
    return 0;
}

static int certified_rounding() {
    Context source;
    const auto positive = root("x^2-2", "x", 1, source);
    const auto negative = root("x^2-2", "x", 0, source);
    // Exact squaring certifies these decimal bounds independently of isolation.
    const auto lower = take(exact("1.4142135623730950488016887242096980785696718753769480731766797379907324784621070388503875343276415727350138462309", source));
    const auto upper = take(exact("1.4142135623730950488016887242096980785696718753769480731766797379907324784621070388503875343276415727350138462310", source));
    const auto two = expr("2", source);
    CHECK(take(numeric_compare(take(multiply(lower, lower, source)), two, source)) < 0);
    CHECK(take(numeric_compare(take(multiply(upper, upper, source)), two, source)) > 0);
    CHECK(take(numeric_compare(positive, lower, source)) > 0);
    CHECK(take(numeric_compare(positive, upper, source)) < 0);
    for (const auto rounding : {Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context context({}, policy);
        for (const std::int64_t precision : {15, 100}) {
            const auto lower_rounded = take(approximate(lower, precision, context));
            const auto upper_rounded = take(approximate(upper, precision, context));
            CHECK(take(numeric_equal(lower_rounded, upper_rounded, context)));
            const auto actual = take(approximate(positive, precision, context));
            CHECK(actual.precision() == precision);
            CHECK(take(numeric_equal(actual, lower_rounded, context)));
            const auto negative_lower = take(approximate(take(negate(upper, context)), precision, context));
            const auto negative_upper = take(approximate(take(negate(lower, context)), precision, context));
            CHECK(take(numeric_equal(negative_lower, negative_upper, context)));
            const auto actual_negative = take(approximate(negative, precision, context));
            CHECK(actual_negative.precision() == precision);
            CHECK(take(numeric_equal(actual_negative, negative_lower, context)));
            if (rounding == Rounding::Floor) {
                CHECK(take(numeric_compare(actual, positive, context)) < 0);
                CHECK(take(numeric_compare(actual_negative, negative, context)) < 0);
            } else if (rounding == Rounding::Ceiling) {
                CHECK(take(numeric_compare(actual, positive, context)) > 0);
                CHECK(take(numeric_compare(actual_negative, negative, context)) > 0);
            }
        }
    }
    return 0;
}

static int ordered_solutions() {
    Context context;
    const auto x = expr("x", context);
    auto values = take(algebra::ordered_real_roots(expr("(x+2)^3*(x-1)", context), x, {}, context));
    CHECK(values && values->values.size() == 2 && values->conditions.empty());
    CHECK(take(numeric_equal(values->values[0], expr("-2", context), context)));
    CHECK(take(numeric_equal(values->values[1], expr("1", context), context)));
    values = take(algebra::ordered_real_roots(expr("x+1/x-4", context), x, {}, context));
    CHECK(values && values->values.size() == 2 && values->conditions.empty());
    const auto r = values->values.back();
    CHECK(take(numeric_compare(r, expr("1", context), context)) > 0);
    const auto sum = take(add(take(power(r, expr("3", context), context)),
        take(power(r, expr("-3", context), context)), context));
    CHECK(same_structure(take(semantics::simplify(sum, context)).expression(), expr("52", context)));
    values = take(algebra::ordered_real_roots(expr("(x^2-1)/(x-1)", context), x, {}, context));
    CHECK(values && values->values.size() == 1);
    CHECK(take(numeric_equal(values->values.front(), expr("-1", context), context)));
    values = take(algebra::ordered_real_roots(expr("x^2+1", context), x, {}, context));
    CHECK(values && values->values.empty());
    CHECK(!take(algebra::ordered_real_roots(expr("0", context), x, {}, context)));
    return 0;
}

static int minimal_polynomial_and_interval() {
    Context context;
    const auto x = expr("x", context);
    const auto value = expr("sqrt(3)-sqrt(2)", context);
    auto isolated = take(algebra::isolate_algebraic(value, x, context));
    CHECK(isolated);
    const auto polynomial = expr("x^4-10*x^2+1", context);
    CHECK(take(semantics::equivalent(isolated->minimal_polynomial, polynomial, context)).verdict() == Verdict::Proven);
    const auto closure = isolated->interval.interval_closure();
    CHECK(closure && !closure->lower_closed && !closure->upper_closed);
    const auto lower = take(isolated->interval.child(0)), upper = take(isolated->interval.child(1));
    CHECK(lower.number_properties() && upper.number_properties() && !lower.precision() && !upper.precision());
    for (std::size_t i = 0; i < 4; ++i) {
        const auto point = take(algebraic_root(polynomial, x, i, context));
        CHECK(point);
        const bool inside = take(numeric_compare(*point, lower, context)) > 0 &&
            take(numeric_compare(*point, upper, context)) < 0;
        CHECK(inside == (i == 2));
    }
    isolated = take(algebra::isolate_algebraic(root("(t^2-2)*(t^2-3)", "t", 2, context), x, context));
    CHECK(isolated && take(semantics::equivalent(isolated->minimal_polynomial,
        expr("x^2-2", context), context)).verdict() == Verdict::Proven);
    isolated = take(algebra::isolate_algebraic(expr("1/3", context), x, context));
    CHECK(isolated && take(numeric_compare(take(isolated->interval.child(0)), expr("1/3", context), context)) < 0);
    CHECK(take(numeric_compare(take(isolated->interval.child(1)), expr("1/3", context), context)) > 0);
    CHECK(!take(algebra::isolate_algebraic(expr("approximate(2,10)", context), x, context)));
    CHECK(!take(algebra::isolate_algebraic(expr("pi", context), x, context)));
    CHECK(fails(algebra::isolate_algebraic(root("t^2+1", "t", 1, context), x, context), ErrorCode::Domain));
    return 0;
}

static int real_partial_fractions() {
    Context context;
    const auto x = expr("x", context);
    const auto input = expr("(x-3)*(x^5+1)/((x-3)*(x+2)^2*(x^2+4))", context);
    auto result = take(algebra::real_partial_fractions(input, x, context));
    CHECK(result && !result->conditions.empty());
    for (const auto pole : {"-2", "3"}) {
        const auto replace = take(rule(x, expr(pole, context), context));
        CHECK(fails(semantics::specialize_conditions(result->conditions, replace, context), ErrorCode::Domain));
    }
    for (const auto sample : {"-4", "-3", "-1", "0", "1", "2", "4"}) {
        const auto replace = take(rule(x, expr(sample, context), context));
        const auto expected = take(semantics::simplify(take(substitute(input, replace, context)), context));
        const auto actual = take(semantics::simplify(take(substitute(result->expression, replace, context)), context));
        CHECK(take(numeric_equal(actual.expression(), expected.expression(), context)));
    }
    result = take(algebra::real_partial_fractions(expr("1/(x^2-3)", context), x, context));
    CHECK(result && (result->expression.kind() == ExpressionKind::Add ||
        result->expression.kind() == ExpressionKind::NaryAdd));
    const auto at_zero = take(substitute(result->expression, take(rule(x, expr("0", context), context)), context));
    CHECK(take(numeric_equal(take(semantics::simplify(at_zero, context)).expression(), expr("-1/3", context), context)));
    CHECK(!take(algebra::real_partial_fractions(expr("sin(x)/x", context), x, context)));
    return 0;
}

static int hypotheses_and_invalid_inputs() {
    Context source;
    const auto x = take(symbol("x", source));
    const auto polynomial = expr("x^2-2", source);
    const auto expected = root("x^2-2", "x", 0, source);
    const auto assumptions = take(Assumptions::create({{x, Property::Nonzero, false}}, source));
    Context masked({}, {}, assumptions);
    const auto actual = take(algebraic_root(polynomial, x, 0, masked));
    CHECK(actual && same_structure(*actual, expected));
    CHECK(fails(algebraic_root(polynomial, x, 2, source), ErrorCode::InvalidArgument));
    CHECK(fails(algebraic_root(polynomial, x, std::numeric_limits<std::size_t>::max(), source), ErrorCode::InvalidArgument));
    CHECK(fails(algebraic_root(expr("0", source), x, 0, source), ErrorCode::InvalidArgument));
    CHECK(fails(algebraic_root(expr("1", source), x, 0, source), ErrorCode::InvalidArgument));
    CHECK(fails(algebraic_root(polynomial, expr("1", source), 0, source), ErrorCode::InvalidArgument));
    CHECK(fails(algebraic_root(expr("(x-1)^4", source), x, 1, source), ErrorCode::InvalidArgument));
    for (const auto text : {"x+a", "x^2+sqrt(2)", "x+complex(0,1)", "sin(x)", "x+approximate(1,15)", "x^approximate(2,15)"})
        CHECK(!take(algebraic_root(expr(text, source), x, 0, source)));
    auto moved = polynomial;
    const auto retained = std::move(moved);
    CHECK(fails(algebraic_root(moved, x, 0, source), ErrorCode::InvalidArgument));
    auto moved_variable = x;
    const auto retained_variable = std::move(moved_variable);
    CHECK(fails(algebraic_root(retained, moved_variable, 0, source), ErrorCode::InvalidArgument));
    CHECK(take(algebraic_root(retained, retained_variable, 0, source)));
    return 0;
}

static int execution_and_lifetime() {
    Context source;
    const auto x = take(symbol("x", source));
    const auto polynomial = expr("x^2-2", source);
    const auto value = root("x^2-2", "x", 1, source);
    for (int limit = 0; limit < 5; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_depth = 1;
        if (limit == 3) budget.max_expansion_terms = 0;
        if (limit == 4) budget.max_integer_bits = 1;
        Context limited(budget);
        CHECK(fails(algebraic_root(polynomial, x, 0, limited), ErrorCode::ResourceLimit));
    }
    Context exhausted(test::step_budget(0));
    CHECK(fails(approximate(value, 100, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(numeric_compare(value, value, exhausted), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(algebraic_root(polynomial, x, 0, cancelled), ErrorCode::Cancelled));
    CHECK(fails(approximate(value, 100, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numeric_equal(value, value, cancelled), ErrorCode::Cancelled));
    bool rejected = false;
    std::thread wrong_thread([&] {
        rejected = fails(algebraic_root(polynomial, x, 0, source), ErrorCode::WrongThread) &&
            fails(approximate(value, 15, source), ErrorCode::WrongThread) &&
            fails(numeric_compare(value, value, source), ErrorCode::WrongThread);
    });
    wrong_thread.join();
    CHECK(rejected);
    const auto surviving = [] {
        Context temporary;
        return root("x^2-2", "x", 1, temporary);
    }();
    Context later;
    CHECK(take(numeric_compare(surviving, value, later)) == 0);
    CHECK(take(numeric_equal(take(approximate(surviving, 15, later)), expr("1.41421356237310", later), later)));
    const auto restored = take(decode(take(encode(surviving, later)), later));
    CHECK(same_structure(surviving, restored));
    bool independent_thread = false;
    std::thread worker([&] {
        Context local;
        const auto rounded = approximate(surviving, 100, local);
        independent_thread = rounded && rounded.value().precision() == 100;
    });
    worker.join();
    CHECK(independent_thread);
    return 0;
}

int unit_test_algebraic_real(int, char **) {
    try {
        return real_order() || rational_roots_and_endpoints() || canonical_identity() || exact_presentation() ||
            overlapping_and_clustered() || arithmetic_closure() || root_specific_denominators() ||
            real_first_classification() || certified_rounding() || ordered_solutions() ||
            minimal_polynomial_and_interval() || real_partial_fractions() ||
            hypotheses_and_invalid_inputs() || execution_and_lifetime();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
