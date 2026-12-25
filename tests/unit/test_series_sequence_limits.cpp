#include <lmcas/series.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#include "support/check_status.hpp"
#include "support/equivalence.hpp"

using namespace lmcas;
using namespace lmcas::analysis;
using test::equal;
using test::expr;
using test::take;

static bool infinite(const Expression &value, bool negative) {
    const auto properties = value.number_properties();
    return properties && !properties->finite && properties->signbit == negative;
}

static int ordinary_limits() {
    struct Sample { const char *term; const char *expected; };
    const Sample samples[]{
        {"1/n", "0"}, {"n/(n+1)", "1"}, {"(3*n^2+7)/(2*n^2-1)", "3/2"},
        {"-1/(n-2)", "0"}, {"n^(-1/3)", "0"}, {"exp(-n)", "0"},
        {"tanh(n)", "1"}, {"7", "7"}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto n = expr("n", context), term = expr(sample.term, context);
        const auto upper = take(lim_sup(term, n, context)), lower = take(lim_inf(term, n, context));
        CHECK(upper && lower && upper->conditions.empty() && lower->conditions.empty());
        const auto expected = expr(sample.expected, context);
        CHECK(equal(upper->value, expected, context));
        CHECK(equal(lower->value, expected, context));
    }
    for (const char *source : {"n^2", "n^100000000000000000000", "ln(n)", "exp(n)"}) {
        Context context;
        const auto n = expr("n", context), term = expr(source, context);
        const auto upper = take(lim_sup(term, n, context)), lower = take(lim_inf(term, n, context));
        CHECK(upper && lower && infinite(upper->value, false) && infinite(lower->value, false));
    }
    Context context;
    const auto n = expr("n", context);
    const auto negative = take(lim_inf(expr("-3*n^2", context), n, context));
    CHECK(negative && infinite(negative->value, true));
    return 0;
}

static int integer_parity() {
    struct Sample { const char *term; const char *upper; const char *lower; };
    const Sample samples[]{
        {"(-1)^n", "1", "-1"},
        {"(-1)^n/n", "0", "0"},
        {"(-1)^(3*n+1)", "1", "-1"},
        {"(-1)^(n^2+n-1)", "-1", "-1"},
        {"(-1)^(n+1)*(-1)^n", "-1", "-1"},
        {"(-1)^n*n/(n+1)", "1", "-1"},
        {"(-1)^n*(-9007199254740993/10)", "9007199254740993/10", "-9007199254740993/10"},
        {"(-1)^n*(-1)^n", "1", "1"},
        {"3*((-1)^n*(-1)^n)", "3", "3"},
        {"(-9999999999999/10000000000000)^n", "0", "0"}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto n = expr("n", context), term = expr(sample.term, context);
        const auto upper = take(lim_sup(term, n, context)), lower = take(lim_inf(term, n, context));
        CHECK(upper && lower && upper->conditions.empty() && lower->conditions.empty());
        CHECK(equal(upper->value, expr(sample.upper, context), context));
        CHECK(equal(lower->value, expr(sample.lower, context), context));
    }
    for (const char *source : {"(-1)^n*n", "-((-1)^n*n^2)", "(-2)^n"}) {
        Context context;
        const auto n = expr("n", context), term = expr(source, context);
        const auto upper = take(lim_sup(term, n, context)), lower = take(lim_inf(term, n, context));
        CHECK(upper && lower && infinite(upper->value, false) && infinite(lower->value, true));
    }
    return 0;
}

static int coefficients_and_conditions() {
    Context context;
    const auto n = expr("n", context), sign = expr("(-1)^n", context);
    const auto imported = take(import_binary64(0.1, context));
    const auto term = take(multiply(imported, sign, context));
    const auto upper = take(lim_sup(term, n, context)), lower = take(lim_inf(term, n, context));
    CHECK(upper && lower);
    CHECK(same_structure(upper->value, take(multiply(imported, expr("1", context), context))));
    CHECK(same_structure(lower->value, take(multiply(imported, expr("-1", context), context))));
    const auto constant = take(lim_sup(imported, n, context));
    CHECK(constant && same_structure(constant->value, imported));
    const auto rounded_ratio = take(divide(take(multiply(imported, n, context)),
        take(add(n, expr("1", context), context)), context));
    // Implicit rounding prevents replacing this sequence by its formal
    // leading-coefficient ratio, even though all stored operands are finite.
    CHECK(!take(lim_sup(rounded_ratio, n, context)));
    CHECK(!take(lim_inf(rounded_ratio, n, context)));
    const auto explicit_rounding = take(approximate(expr("n/(n+1)", context), 3, context));
    CHECK(!take(lim_sup(explicit_rounding, n, context)));
    CHECK(!take(lim_inf(explicit_rounding, n, context)));
    const auto exponent = take(import_binary64(-0.5, context));
    const auto decaying = take(lim_sup(take(power(n, exponent, context)), n, context));
    CHECK(decaying && equal(decaying->value, expr("0", context), context));
    const auto parameter = take(lim_sup(expr("a*(-1)^n", context), n, context));
    CHECK(parameter && !parameter->conditions.empty());
    for (const auto &condition : parameter->conditions) CHECK(!same_structure(condition.subject, n));
    const auto assumptions = take(Assumptions::create(parameter->conditions, context));
    Context real({}, {}, assumptions);
    CHECK(equal(parameter->value, expr("abs(a)", real), real));
    CHECK(take(semantics::query(expr("a", context), semantics::Property::Real, context)).verdict() == semantics::Verdict::Undetermined);
    return 0;
}

static int undecided_and_resources() {
    Context setup;
    const auto n = expr("n", setup), one = expr("1", setup), term = expr("(-1)^n", setup);
    Context context;
    for (const char *source : {"sin(n)", "cos(8*atan(1)*n)", "sin(n^2)", "(-1)^(n/2)"}) {
        const auto value = expr(source, setup);
        CHECK(!take(lim_sup(value, n, context)));
        CHECK(!take(lim_inf(value, n, context)));
    }
    const auto complex = lim_sup(expr("complex(0,1)", setup), n, context);
    CHECK(!complex && complex.error().code == ErrorCode::Domain);
    const auto bad_index = lim_sup(term, one, context);
    CHECK(!bad_index && bad_index.error().code == ErrorCode::InvalidArgument);
    auto moved = one;
    const auto retained = std::move(moved);
    (void)retained;
    const auto invalid = lim_inf(moved, n, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = lim_sup(term, n, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto lower_stopped = lim_inf(term, n, cancelled);
    CHECK(!lower_stopped && lower_stopped.error().code == ErrorCode::Cancelled);
    Budget budget;
    budget.max_output_nodes = 2;
    Context limited(budget);
    const auto exhausted = lim_inf(term, n, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    const auto assumptions = take(Assumptions::create({{n, semantics::Property::Positive, false}}, setup));
    Context shadowed({}, {}, assumptions);
    const auto result = take(lim_sup(term, n, shadowed));
    CHECK(result && result->conditions.empty() && equal(result->value, one, shadowed));
    CHECK(take(semantics::query(n, semantics::Property::Positive, shadowed)).verdict() == semantics::Verdict::Disproven);
    return 0;
}

static int recurrences() {
    Context context;
    const auto n = expr("n", context), zero = expr("0", context), two = expr("2", context);
    auto solution = take(linear_recurrence({expr("-1/2", context)}, expr("3", context),
        {zero}, expr("-1", context), n, context));
    CHECK(solution && solution->limit && equal(*solution->limit, two, context));
    CHECK(equal(take(substitute(solution->value, take(rule(n, zero, context)), context)), expr("3", context), context));
    solution = take(linear_recurrence({expr("6", context), expr("-9", context)}, zero,
        {two, expr("9", context)}, zero, n, context));
    CHECK(solution && !solution->limit && !solution->conditions.empty());
    CHECK(equal(take(substitute(solution->value, take(rule(n, expr("3", context), context)), context)),
        expr("135", context), context));
    const auto one = expr("1", context);
    solution = take(linear_recurrence({expr("6", context), expr("-12", context), expr("8", context)},
        zero, {zero, zero, one}, one, n, context));
    CHECK(solution && !solution->limit);
    CHECK(equal(take(substitute(solution->value, take(rule(n, expr("5", context), context)), context)),
        expr("24", context), context));
    solution = take(linear_recurrence({expr("3/2", context), expr("-1/2", context)},
        zero, {zero, one}, zero, n, context));
    CHECK(solution && solution->limit && equal(*solution->limit, two, context));
    solution = take(linear_recurrence({one}, two, {one}, zero, n, context));
    CHECK(solution && !solution->limit);
    CHECK(equal(take(substitute(solution->value, take(rule(n, two, context)), context)), expr("5", context), context));

    // The two initial values determine both coefficients of n*u[n].
    solution = take(linear_recurrence({expr("2*(n-1)/n", context), expr("-(n-2)/n", context)}, zero,
        {two, expr("3/2", context)}, one, n, context));
    CHECK(solution && solution->limit && equal(*solution->limit, one, context));
    CHECK(equal(take(substitute(solution->value, take(rule(n, expr("7", context), context)), context)),
        expr("8/7", context), context));
    solution = take(linear_recurrence({one}, expr("-1/(n*(n-1))", context), {one}, one, n, context));
    CHECK(solution && solution->limit && equal(*solution->limit, zero, context));
    CHECK(equal(take(substitute(solution->value, take(rule(n, expr("6", context), context)), context)),
        expr("1/6", context), context));
    // A pole at a recurrence step is fatal even if the previous value is zero.
    CHECK(!take(linear_recurrence({expr("(n-1)/(n-2)", context)}, zero, {zero}, one, n, context)));
    // The coefficient is first evaluated at n=1. Its zero annihilates the tail.
    solution = take(linear_recurrence({expr("(n-1)/n", context)}, zero, {one}, zero, n, context));
    CHECK(solution && solution->limit && equal(*solution->limit, zero, context));
    for (const auto &point : {zero, one, two}) {
        auto term = take(substitute(solution->value, take(rule(n, point, context)), context));
        CHECK(equal(take(semantics::simplify(term, context)).expression(),
            point.number_properties()->zero ? one : zero, context));
    }
    return 0;
}

static int hypergeometric_recurrences() {
    Context context;
    const auto n = expr("n", context), zero = expr("0", context), one = expr("1", context);
    const auto two = expr("2", context), three = expr("3", context);
    const auto at = [&](const auto &solution, const char *point, const char *expected) {
        if (!solution) return false;
        auto value = take(substitute(solution->value, take(rule(n, expr(point, context), context)), context));
        return equal(take(semantics::simplify(value, context)).expression(), expr(expected, context), context);
    };
    // A particular polynomial is not enough: the initial datum adds 3*2^n.
    auto solution = take(linear_recurrence({two}, n, {one}, zero, n, context));
    CHECK(at(solution, "5", "89"));
    solution = take(linear_recurrence({two}, expr("2^n", context), {zero}, zero, n, context));
    CHECK(at(solution, "5", "160"));
    // Neither factorial is separately summable.
    solution = take(linear_recurrence({one}, expr("factorial(n+1)-factorial(n)", context),
        {one}, zero, n, context));
    CHECK(at(solution, "4", "120"));

    solution = take(linear_recurrence({n}, expr("2*n-n^2", context), {one}, zero, n, context));
    CHECK(at(solution, "5", "125"));
    solution = take(linear_recurrence({expr("n^2", context)}, zero, {one}, zero, n, context));
    CHECK(at(solution, "4", "576"));
    solution = take(linear_recurrence({expr("(n-2)*(n+1)", context)}, zero, {two}, zero, n, context));
    CHECK(at(solution, "0", "2") && at(solution, "1", "-4"));
    CHECK(at(solution, "2", "0") && at(solution, "5", "0"));
    CHECK(solution->limit && equal(*solution->limit, zero, context));
    solution = take(linear_recurrence({expr("1/n", context)}, zero, {two}, one, n, context));
    CHECK(at(solution, "4", "1/12"));
    CHECK(solution->limit && equal(*solution->limit, zero, context));

    // Distinct characteristic roots and a two-dimensional polynomial kernel.
    solution = take(linear_recurrence({expr("3*n", context), expr("-2*n*(n-1)", context)},
        zero, {two, three}, zero, n, context));
    CHECK(at(solution, "4", "408"));
    solution = take(linear_recurrence({expr("2*n", context), expr("-n*(n-1)", context)},
        zero, {one, three}, zero, n, context));
    CHECK(at(solution, "4", "216"));
    solution = take(linear_recurrence({expr("3*n^2", context), expr("-2*n^2*(n-1)^2", context)},
        zero, {two, three}, zero, n, context));
    CHECK(at(solution, "3", "324"));
    solution = take(linear_recurrence({one}, expr("1/(n^2+1)-1/((n-1)^2+1)", context),
        {one}, zero, n, context));
    CHECK(at(solution, "4", "1/17"));
    CHECK(solution->limit && equal(*solution->limit, zero, context));
    solution = take(linear_recurrence({n, zero}, zero, {three, two}, zero, n, context));
    CHECK(at(solution, "0", "3"));
    CHECK(at(solution, "4", "48"));
    solution = take(linear_recurrence({expr("2*(n-1)/n", context)}, expr("1/n", context),
        {zero}, one, n, context));
    CHECK(at(solution, "5", "3"));
    CHECK(!take(linear_recurrence({one}, expr("1/n", context), {zero}, zero, n, context)));
    CHECK(!take(linear_recurrence({one}, expr("2^n*(n-3)/(n-3)", context), {zero}, zero, n, context)));
    return 0;
}

int unit_test_series_sequence_limits(int, char **) {
    try {
        CHECK(ordinary_limits() == 0);
        CHECK(recurrences() == 0);
        CHECK(hypergeometric_recurrences() == 0);
        CHECK(integer_parity() == 0);
        CHECK(coefficients_and_conditions() == 0);
        CHECK(undecided_and_resources() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
