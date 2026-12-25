#include <lmcas/expansions.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using analysis::fourier_series;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using test::expr;
using test::take;

static Expression normal(Expression value, Context &context) {
    const auto result = take(semantics::simplify(value, context));
    if (!result.conditions().empty())
        throw Failure{ErrorCode::InternalInvariant, "Fourier witness needs unconditional simplification"};
    return result.expression();
}
static bool equal(Expression left, Expression right, Context &context) {
    const auto proof = take(semantics::equivalent(normal(left, context), normal(right, context), context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
static Expression at(Expression value, const Expression &x, Expression point, Context &context) {
    return normal(take(substitute(value, take(rule(x, point, context)), context)), context);
}
static double real_value(Expression value, Context &context) {
    return take(export_binary64(take(approximate(value, 15, context)), context));
}
static bool near(double left, double right, double tolerance = 1e-10) {
    return std::isfinite(left) && std::abs(left - right) <= tolerance * (1 + std::abs(right));
}
static bool contains(const Expression &value, const Expression &needle) {
    if (same_structure(value, needle)) return true;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (contains(take(value.child(i)), needle)) return true;
    return false;
}
static bool premise(const semantics::Result &result, const Expression &subject, Property property) {
    for (const auto &condition : result.conditions())
        if (condition.truth && condition.property == property && same_structure(condition.subject, subject)) return true;
    return false;
}

static int exact_coefficients() {
    Context context;
    const auto x = expr("x", context), period = expr("2*acos(-1)", context);
    const auto one = expr("1", context), zero = expr("0", context);
    const auto constant = take(fourier_series(one, x, period, 0, context));
    CHECK(constant && constant->kind() == ResultKind::Value);
    CHECK(take(numeric_equal(constant->expression(), one, context)));
    const auto odd = take(fourier_series(x, x, period, 2, context));
    CHECK(odd && odd->kind() == ResultKind::Value);
    CHECK(equal(odd->expression(), expr("2*sin(x)-sin(2*x)", context), context));
    CHECK(equal(at(odd->expression(), x, zero, context), zero, context));
    CHECK(equal(at(odd->expression(), x, expr("acos(-1)/2", context), context), expr("2", context), context));
    CHECK(odd->expression().precision() == 0);

    const auto n = expr("n", context);
    const auto formula = take(analysis::fourier_coefficients(expr("3+2*x", context), x, period, n, context));
    CHECK(formula && !formula->conditions.empty());
    CHECK(equal(formula->constant, expr("3", context), context));
    CHECK(equal(formula->endpoint_sum, expr("3", context), context));
    CHECK(equal(at(formula->sine, n, expr("2", context), context), expr("-2", context), context));

    const auto square = take(fourier_series(expr("x^2", context), x, period, 2, context));
    CHECK(square && square->kind() == ResultKind::Value);
    CHECK(equal(square->expression(), expr("acos(-1)^2/3-4*cos(x)+cos(2*x)", context), context));
    const auto harmonics = expr("3+2*cos(x)-4*sin(2*x)", context);
    const auto reconstructed = take(fourier_series(harmonics, x, period, 2, context));
    CHECK(reconstructed && reconstructed->kind() == ResultKind::Value);
    CHECK(equal(reconstructed->expression(), harmonics, context));
    const auto truncated = take(fourier_series(harmonics, x, period, 1, context));
    CHECK(truncated && truncated->kind() == ResultKind::Value);
    CHECK(equal(truncated->expression(), expr("3+2*cos(x)", context), context));

    // Midpoint quadrature is independent of symbolic primitives and parity.
    // Recover the original x and x^2 coefficients, then compare reconstructions.
    const double pi = std::acos(-1.0);
    constexpr std::size_t samples = 32768;
    std::array<std::array<double, 5>, 2> coefficients{};
    for (std::size_t i = 0; i < samples; ++i) {
        const double point = -pi + (2 * pi / samples) * (static_cast<double>(i) + 0.5);
        const std::array<double, 2> values{point, point * point};
        for (std::size_t j = 0; j < values.size(); ++j) {
            coefficients[j][0] += values[j] / samples;
            for (std::size_t k = 1; k <= 2; ++k) {
                coefficients[j][2 * k - 1] += 2 * values[j] * std::cos(k * point) / samples;
                coefficients[j][2 * k] += 2 * values[j] * std::sin(k * point) / samples;
            }
        }
    }
    const std::array<std::array<double, 5>, 2> expected{{
        {0, 0, 2, 0, -1}, {pi * pi / 3, -4, 0, 1, 0}}};
    for (std::size_t j = 0; j < expected.size(); ++j)
        for (std::size_t k = 0; k < expected[j].size(); ++k)
            CHECK(near(coefficients[j][k], expected[j][k], 1e-7));
    const Expression results[]{odd->expression(), square->expression()};
    for (const char *point : {"-2.3", "-0.7", "0.4", "1.9"}) {
        const auto sample = expr(point, context);
        const double t = real_value(sample, context);
        for (std::size_t j = 0; j < coefficients.size(); ++j) {
            double expected_value = coefficients[j][0];
            for (std::size_t k = 1; k <= 2; ++k)
                expected_value += coefficients[j][2 * k - 1] * std::cos(k * t) +
                    coefficients[j][2 * k] * std::sin(k * t);
            CHECK(near(real_value(at(results[j], x, sample, context), context), expected_value, 1e-7));
        }
        CHECK(near(real_value(at(reconstructed->expression(), x, sample, context), context),
            3 + 2 * std::cos(t) - 4 * std::sin(2 * t)));
    }
    return 0;
}

static int conditions_and_scope() {
    Context context;
    const auto x = expr("x", context), period = expr("T", context);
    const auto one = expr("1", context), two = expr("2", context), zero = expr("0", context);
    const auto conditional = take(fourier_series(one, x, period, 0, context));
    CHECK(conditional && conditional->kind() == ResultKind::Conditional);
    CHECK(premise(*conditional, period, Property::Positive));
    CHECK(equal(conditional->expression(), one, context));
    CHECK(take(semantics::query(period, Property::Positive, context)).verdict() == Verdict::Undetermined);
    const auto positive = take(Assumptions::create({{period, Property::Positive}}, context));
    Context assumed({}, {}, positive);
    const auto proved = take(fourier_series(one, x, period, 3, assumed));
    CHECK(proved && proved->kind() == ResultKind::Value);
    CHECK(equal(proved->expression(), one, assumed));

    const auto a = expr("a", context);
    const auto ax = take(multiply(a, x, context));
    const auto symbolic_period = take(fourier_series(expr("x^2", context), x, period, 0, context));
    CHECK(symbolic_period && symbolic_period->kind() == ResultKind::Conditional);
    CHECK(premise(*symbolic_period, period, Property::Positive));
    CHECK(equal(symbolic_period->expression(), expr("T^2/12", assumed), assumed));
    const auto symbolic = take(fourier_series(ax, x, two, 0, context));
    CHECK(symbolic && symbolic->kind() == ResultKind::Conditional);
    CHECK(premise(*symbolic, a, Property::Real));
    CHECK(equal(symbolic->expression(), zero, context));
    for (const auto &condition : symbolic->conditions()) CHECK(!same_structure(condition.subject, x));

    const auto declaration = take(symbolic_function("g", 1, context));
    const auto g = take(apply(declaration, {x}, context));
    const auto generic = take(fourier_series(g, x, two, 1, context));
    CHECK(generic && generic->kind() == ResultKind::Conditional);
    CHECK(generic->conditions().size() == 3);
    const auto lower = expr("-1", context);
    const auto constant_integral = take(integral(g, {x, lower, one}, context));
    CHECK(contains(generic->expression(), constant_integral));
    CHECK(premise(*generic, constant_integral, Property::Finite));
    const auto integral_facts = take(Assumptions::create(
        {{constant_integral, Property::Finite}, {g, Property::Real}}, context));
    Context scoped_integral({}, {}, integral_facts);
    CHECK(take(semantics::query(constant_integral, Property::Finite, scoped_integral)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(g, Property::Real, scoped_integral)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(g, Property::Real, context)).verdict() == Verdict::Undetermined);
    for (const auto function : {Function::Cos, Function::Sin}) {
        const auto basis = take(apply(function, normal(expr("acos(-1)*x", context), context), context));
        const auto body = take(multiply(g, basis, context));
        const auto call = take(integral(body, {x, lower, one}, context));
        CHECK(premise(*generic, call, Property::Finite));
        CHECK(contains(generic->expression(), call));
    }

    const auto nested = take(integral(x, {x, zero, one}, context));
    const auto scoped = take(fourier_series(nested, x, two, 2, context));
    CHECK(scoped && scoped->kind() == ResultKind::Value);
    CHECK(equal(scoped->expression(), expr("1/2", context), context));
    const auto nested_period = take(integral(two, {x, zero, one}, context));
    const auto bound_period = take(fourier_series(one, x, nested_period, 0, context));
    CHECK(bound_period && equal(bound_period->expression(), one, context));
    const auto renamed = take(symbol("pi", context));
    const auto renamed_result = take(fourier_series(renamed, renamed, expr("2*pi", context), 2, context));
    CHECK(renamed_result && renamed_result->kind() == ResultKind::Value);
    CHECK(equal(renamed_result->expression(), expr(R"(2*sin(symbol("pi"))-sin(2*symbol("pi")))", context), context));
    return 0;
}

static int domains_and_precision() {
    Context context;
    const auto x = expr("x", context), one = expr("1", context), two = expr("2", context);
    for (const char *source : {"0", "-2", "complex(1,1)"}) {
        const auto result = fourier_series(one, x, expr(source, context), 0, context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    const auto infinite = take(infinity(InfinitySign::Positive, context));
    const auto bad_period = fourier_series(one, x, infinite, 0, context);
    CHECK(!bad_period && bad_period.error().code == ErrorCode::Domain);
    const auto variable_period = fourier_series(one, x, x, 0, context);
    CHECK(!variable_period && variable_period.error().code == ErrorCode::InvalidArgument);
    for (const char *source : {"1/x", "1/x^2"}) {
        const auto divergent = fourier_series(expr(source, context), x, two, 2, context);
        CHECK(!divergent && divergent.error().code == ErrorCode::Domain);
    }
    const auto positive_x = take(Assumptions::create({{x, Property::Positive}}, context));
    Context outside({}, {}, positive_x);
    const auto scoped_pole = fourier_series(expr("1/x", context), x, two, 1, outside);
    CHECK(!scoped_pole && scoped_pole.error().code == ErrorCode::Domain);

    const auto stored = take(import_binary64(0.1, context));
    const auto constant = take(fourier_series(stored, x, two, 2, context));
    CHECK(constant && constant->kind() == ResultKind::Value);
    CHECK(same_structure(constant->expression(), stored));
    const auto rounded = take(multiply(stored, x, context));
    const auto unsupported = fourier_series(rounded, x, two, 1, context);
    CHECK(unsupported && !unsupported.value());
    const auto explicit_rounding = fourier_series(take(approximate(x, 3, context)), x, two, 1, context);
    CHECK(explicit_rounding && !explicit_rounding.value());
    const auto result_rounding = fourier_series(take(round_result(x, 3, context)), x, two, 1, context);
    CHECK(result_rounding && !result_rounding.value());
    const auto stored_period = take(approximate(two, 3, context));
    const auto stored_endpoint = take(fourier_series(expr("x^2", context), x, stored_period, 0, context));
    CHECK(stored_endpoint && stored_endpoint->kind() == ResultKind::Value);
    CHECK(equal(stored_endpoint->expression(), expr("0.333", context), context));
    CHECK(stored_endpoint->expression().precision() == 3);
    CHECK(!take(fourier_series(x, x, stored_period, 1, context)));
    const auto pi = expr("acos(-1)", context);
    const auto frequency = take(divide(take(multiply(two, pi, context)), stored_period, context));
    const auto quarter = take(divide(stored_period, expr("4", context), context));
    const auto rounded_basis = take(approximate(take(apply(Function::Cos,
        take(multiply(frequency, quarter, context)), context)), 3, context));
    CHECK(take(numeric_equal(rounded_basis, expr("0.000796", context), context)));
    CHECK(equal(take(apply(Function::Cos, expr("acos(-1)/2", context), context)), expr("0", context), context));

    // The rounded line's sampled values differ from its exact-coefficient polynomial.
    const auto decimal = take(approximate(expr("1.2345", context), 3, context));
    const auto operational = take(multiply(decimal, x, context));
    const auto sample = at(operational, x, expr("101/100", context), context);
    CHECK(take(numeric_equal(sample, expr("1.24", context), context)));
    CHECK(!take(numeric_equal(sample, expr("1.2423", context), context)));
    const auto refused = fourier_series(operational, x, two, 1, context);
    CHECK(refused && !refused.value());
    return 0;
}

static int budgets() {
    Context setup;
    const auto x = expr("x", setup), period = expr("2*acos(-1)", setup), one = expr("1", setup);
    Context reference;
    const auto expected = take(fourier_series(x, x, period, 2, reference));
    CHECK(expected);
    Context unlimited;
    const auto constant = take(fourier_series(one, x, period, 50000, unlimited));
    CHECK(constant && constant->kind() == ResultKind::Value);
    CHECK(constant->conditions().empty());
    CHECK(take(numeric_equal(constant->expression(), one, unlimited)));
    Budget budget;
    budget.max_steps = reference.steps_used() + reference.steps_used() / 2;
    Context shared(budget);
    CHECK(take(fourier_series(x, x, period, 2, shared)));
    const auto exhausted = fourier_series(x, x, period, 2, shared);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_output_nodes = 8;
    Context output(budget);
    const auto large_output = fourier_series(x, x, period, 2, output);
    CHECK(!large_output && large_output.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_expansion_terms = 4;
    Context terms(budget);
    const auto too_many = fourier_series(one, x, period, 2, terms);
    CHECK(!too_many && too_many.error().code == ErrorCode::ResourceLimit);
    Context overflow;
    const auto huge = fourier_series(one, x, period, std::numeric_limits<std::size_t>::max(), overflow);
    CHECK(!huge && huge.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = fourier_series(x, x, period, 2, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Context invalid;
    const auto aggregate = fourier_series(take(vector({one}, setup)), x, period, 0, invalid);
    CHECK(!aggregate && aggregate.error().code == ErrorCode::InvalidArgument);
    const auto nonvariable = fourier_series(one, one, period, 0, invalid);
    CHECK(!nonvariable && nonvariable.error().code == ErrorCode::InvalidArgument);
    return 0;
}

int unit_test_series_fourier(int, char **) {
    try {
        CHECK(exact_coefficients() == 0);
        CHECK(conditions_and_scope() == 0);
        CHECK(domains_and_precision() == 0);
        CHECK(budgets() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
