#include <lmcas/ode_first_order.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Budget budget() {
    Budget result;
    result.max_steps = 200'000'000;
    return result;
}
static bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto proof = take(semantics::equivalent(left, right, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
static Expression derivative(const Expression &value, const Expression &variable, Context &context) {
    auto result = take(calculus::differentiate(value, variable, context));
    if (result.kind() != semantics::ResultKind::Value || !result.conditions().empty())
        throw Failure{ErrorCode::InternalInvariant, "expected a derivative on the factor region"};
    return result.expression();
}
static int verify(const ode::IntegratingFactor &factor, const Expression &m, const Expression &n,
                  const Expression &x, const Expression &y, const char *expected) {
    Context setup;
    const auto assumptions = take(Assumptions::create(factor.conditions, setup));
    Context context(budget(), {}, assumptions);
    const auto weighted_m = take(multiply(factor.value, m, context));
    const auto weighted_n = take(multiply(factor.value, n, context));
    CHECK(equal(derivative(weighted_m, y, context), derivative(weighted_n, x, context), context));
    CHECK(equal(factor.value, expr(expected, context), context));
    for (const auto property : {Property::Defined, Property::Real, Property::Nonzero}) {
        const auto proof = take(semantics::query(factor.value, property, context));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    return 0;
}

static int factors_and_exactness() {
    struct Sample { const char *m; const char *n; const char *factor; };
    const Sample samples[] = {
        {"2*y", "x", "x"}, {"y", "1", "exp(x)"},
        {"1", "x+y", "exp(y)"}, {"y", "0", "1/y"}, {"0", "x", "1/x"},
        {"2*x+y", "x+2*y", "1"}, {"y", "x", "1"}, {"0", "0", "1"},
        {"1/x", "0", "1"}, {"y^3", "2*(x^2-x*y^2)", "1/(x^2*y)"}
    };
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), y = expr("y", context);
        const auto m = expr(sample.m, context), n = expr(sample.n, context);
        const auto factor = take(ode::integrating_factor(m, n, x, y, context));
        CHECK(factor);
        CHECK(verify(*factor, m, n, x, y, sample.factor) == 0);
        CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);
        CHECK(take(semantics::query(y, Property::Real, context)).verdict() == Verdict::Undetermined);
    }
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context), one = expr("1", context);
    const auto imported = take(import_binary64(0.1, context));
    const auto m = take(multiply(imported, y, context));
    const auto factor = take(ode::integrating_factor(m, one, x, y, context));
    CHECK(factor && imported.precision() == 15);
    const auto stored_m = expr("(3602879701896397/36028797018963968)*y", context);
    CHECK(verify(*factor, stored_m, one, x, y,
        "exp((3602879701896397/36028797018963968)*x)") == 0);
    return 0;
}

static int independent_of_potential() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context);
    const auto exact_m = expr("sin(x^2)", context);
    const auto exact = take(ode::integrating_factor(exact_m, zero, x, y, context));
    CHECK(exact);
    CHECK(verify(*exact, exact_m, zero, x, y, "1") == 0);
    CHECK(!take(ode::exact_equation(exact_m, zero, x, y, context)));

    const auto m = expr("2*y+sin(x^2)/x", context);
    const auto factor = take(ode::integrating_factor(m, x, x, y, context));
    CHECK(factor);
    CHECK(verify(*factor, m, x, x, y, "x") == 0);
    CHECK(!take(ode::exact_equation(m, x, x, y, context)));

    // A factor candidate is not a reason to stop the solver before its potential succeeds.
    const auto n = expr("2*x", context);
    const auto family = take(ode::exact_equation(y, n, x, y, context));
    CHECK(family);
    const auto assumptions = take(Assumptions::create(family->conditions, context));
    Context region(budget(), {}, assumptions);
    CHECK(equal(family->value, expr("x*y^2", region), region));
    CHECK(equal(derivative(family->value, x, region), expr("y^2", region), region));
    CHECK(equal(derivative(family->value, y, region), expr("2*x*y", region), region));
    return 0;
}

static int regions_and_trials() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context), one = expr("1", context);
    const auto n = expr("x+y", context);
    const auto factor = take(ode::integrating_factor(one, n, x, y, context));
    CHECK(factor);
    const auto assumptions = take(Assumptions::create(factor->conditions, context));
    Context region(budget(), {}, assumptions);
    // The rejected x trial divided by x+y; the successful y trial did not.
    CHECK(take(semantics::query(n, Property::Nonzero, region)).verdict() == Verdict::Undetermined);

    struct Sample { const char *m; const char *n; const char *axis; const char *expected; };
    const Sample samples[] = {{"2*y", "x", "x", "-2"}, {"y", "0", "y", "-1/2"}};
    for (const auto &sample : samples) {
        const auto axis = expr(sample.axis, context);
        const auto value = take(ode::integrating_factor(expr(sample.m, context), expr(sample.n, context), x, y, context));
        CHECK(value);
        auto conditions = value->conditions;
        conditions.push_back({axis, Property::Positive, false});
        const auto negative_facts = take(Assumptions::create(std::move(conditions), context));
        Context negative(budget(), {}, negative_facts);
        CHECK(take(semantics::query(axis, Property::Nonzero, negative)).verdict() == Verdict::Proven);
        const auto at_minus_two = take(substitute(value->value,
            take(rule(axis, expr("-2", negative), negative)), negative));
        CHECK(equal(at_minus_two, expr(sample.expected, negative), negative));
    }

    const auto hole = take(ode::integrating_factor(expr("1/x", context), expr("0", context), x, y, context));
    CHECK(hole);
    const auto hole_facts = take(Assumptions::create(hole->conditions, context));
    Context punctured(budget(), {}, hole_facts);
    CHECK(take(semantics::query(x, Property::Nonzero, punctured)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(x, Property::Nonzero, context)).verdict() == Verdict::Undetermined);

    const auto logarithmic = take(ode::integrating_factor(expr("y*(1+1/ln(x))", context), x, x, y, context));
    CHECK(logarithmic);
    CHECK(verify(*logarithmic, expr("y*(1+1/ln(x))", context), x, x, y, "ln(x)") == 0);
    Context log_region(budget(), {}, take(Assumptions::create(logarithmic->conditions, context)));
    CHECK(take(semantics::query(x, Property::Positive, log_region)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(expr("ln(x)", context), Property::Nonzero, log_region)).verdict() == Verdict::Proven);
    return 0;
}

static int failures_and_recovery() {
    Context setup(budget());
    const auto x = expr("x", setup), y = expr("y", setup), one = expr("1", setup), zero = expr("0", setup);
    CHECK(!take(ode::integrating_factor(expr("x+y^2", setup), expr("x^2+y", setup), x, y, setup)));
    auto duplicate = ode::integrating_factor(y, x, x, x, setup);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);
    auto nonsymbol = ode::integrating_factor(y, x, one, y, setup);
    CHECK(!nonsymbol && nonsymbol.error().code == ErrorCode::InvalidArgument);
    const auto zero_point = take(Assumptions::create({{x, Property::Nonzero, false}}, setup));
    Context at_pole(budget(), {}, zero_point);
    auto undefined = ode::integrating_factor(expr("1/x", setup), zero, x, y, at_pole);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    CHECK(take(ode::integrating_factor(y, x, x, y, at_pole)));

    Context cancelled;
    cancelled.cancel();
    auto stopped = ode::integrating_factor(y, x, x, y, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Budget limited;
    limited.max_steps = 1;
    Context exhausted(limited);
    auto failed = ode::integrating_factor(y, x, x, y, exhausted);
    CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);

    Budget shallow = budget();
    shallow.max_depth = 6;
    Context depth(shallow);
    auto deep = x;
    for (int i = 0; i < 20; ++i) deep = take(apply(Function::Sin, deep, setup));
    auto depth_failure = ode::integrating_factor(deep, zero, x, y, depth);
    CHECK(!depth_failure && depth_failure.error().code == ErrorCode::ResourceLimit);
    CHECK(take(semantics::query(x, Property::Real, depth)).verdict() == Verdict::Undetermined);
    CHECK(take(numeric_equal(take(add(one, one, depth)), expr("2", setup), depth)));

    Budget small_output = budget();
    small_output.max_output_nodes = 1;
    Context output(small_output);
    auto output_failure = ode::integrating_factor(y, x, x, y, output);
    CHECK(!output_failure && output_failure.error().code == ErrorCode::ResourceLimit);
    CHECK(take(semantics::query(x, Property::Real, output)).verdict() == Verdict::Undetermined);
    CHECK(take(numeric_equal(one, one, output)));
    CHECK(take(ode::integrating_factor(y, x, x, y, setup)));
    return 0;
}

static int complex_coordinates() {
    Context setup(budget());
    const auto x = expr("x", setup), y = expr("y", setup), zero = expr("0", setup), one = expr("1", setup);
    const auto facts = take(Assumptions::create(
        {{x, Property::Real, false}, {y, Property::Real, false}}, setup));
    Context context(budget(), {}, facts);
    const auto rejected = ode::integrating_factor(zero, one, x, y, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    const auto factor = take(ode::integrating_factor(zero, one, x, y, context, BindingDomain::Complex));
    CHECK(factor && equal(factor->value, one, context));
    const auto exponential = take(ode::integrating_factor(y, one, x, y, context, BindingDomain::Complex));
    CHECK(exponential && equal(exponential->value, expr("exp(x)", context), context));
    const auto full = take(ode::integrating_factor(zero, one, x, y, setup, BindingDomain::Complex));
    CHECK(full);
    Context region(budget(), {}, take(Assumptions::create(full->conditions, setup)));
    CHECK(take(semantics::query(x, Property::Real, region)).verdict() == Verdict::Undetermined);
    CHECK(take(semantics::query(y, Property::Real, region)).verdict() == Verdict::Undetermined);
    for (const auto domain : {BindingDomain::Integer, BindingDomain::Value}) {
        const auto invalid = ode::integrating_factor(zero, one, x, y, setup, domain);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    }
    return 0;
}

int main() {
    try {
        CHECK(factors_and_exactness() == 0);
        CHECK(independent_of_potential() == 0);
        CHECK(regions_and_trials() == 0);
        CHECK(failures_and_recovery() == 0);
        CHECK(complex_coordinates() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "failure %d: %s\n", static_cast<int>(failure.code), failure.message);
        return 1;
    }
    return 0;
}
