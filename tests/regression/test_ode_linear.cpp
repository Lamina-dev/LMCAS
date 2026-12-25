#include <lmcas/ode.hpp>
#include <lmcas/ode_solution.hpp>
#include <lmcas/ode_system.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/ode.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;
using test::aggregate_budget;
using test::expr;
using test::ode::at;
using test::ode::equal;
using test::take;

static std::vector<Expression> coefficients(std::initializer_list<const char *> values, Context &context) {
    std::vector<Expression> result;
    for (const auto *value : values) result.push_back(expr(value, context));
    return result;
}
static ode::LinearFamily solve_family(const std::vector<Expression> &values, const Expression &forcing,
                              const Expression &x, bool euler, Context &context) {
    auto result = take(euler ? ode::euler_equation(values, forcing, x, context) :
                              ode::constant_coefficients(values, forcing, x, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "expected a linear ODE family"};
    return std::move(*result);
}
static Expression differentiated(const Expression &value, const Expression &x, Context &context) {
    const auto result = take(calculus::differentiate(value, x, context));
    if (result.kind() != semantics::ResultKind::Value || !result.conditions().empty())
        throw Failure{ErrorCode::InternalInvariant, "expected an unconditional derivative on the solution region"};
    return result.expression();
}
static int residual(const Expression &value, const std::vector<Expression> &values,
                    const Expression &forcing, const Expression &x, bool euler, Context &context) {
    auto derivative = value;
    auto result = take(negate(forcing, context));
    for (std::size_t order = 0; order < values.size(); ++order) {
        auto term = take(multiply(values[values.size() - 1 - order], derivative, context));
        if (euler && order) term = take(multiply(term,
            take(power(x, take(integer(static_cast<std::int64_t>(order), context)), context)), context));
        result = take(add(result, term, context));
        if (order + 1 < values.size()) derivative = differentiated(derivative, x, context);
    }
    CHECK(equal(result, expr("0", context), context));
    return 0;
}
static int verify(const ode::LinearFamily &family, const std::vector<Expression> &values,
                  const Expression &forcing, const Expression &x, bool euler,
                  std::size_t dimension, const char *point = "0") {
    Context setup;
    auto conditions = family.conditions;
    if (euler) conditions.push_back({x, Property::Positive, point[0] != '-'});
    const auto facts = take(Assumptions::create(std::move(conditions), setup));
    Context context(aggregate_budget(), {}, facts);
    CHECK(family.basis.size() == dimension);
    CHECK(residual(family.particular, values, forcing, x, euler, context) == 0);
    const auto zero = expr("0", context);
    for (const auto &basis : family.basis) {
        CHECK(take(semantics::query(basis, Property::Real, context)).verdict() == Verdict::Proven);
        CHECK(residual(basis, values, zero, x, euler, context) == 0);
    }
    std::vector<Expression> entries;
    auto derivatives = family.basis;
    for (std::size_t order = 0; order < dimension; ++order) {
        for (const auto &value : derivatives) entries.push_back(at(value, x, expr(point, context), context));
        if (order + 1 < dimension)
            for (auto &value : derivatives) value = differentiated(value, x, context);
    }
    const auto determinant = take(linear_algebra::determinant(take(matrix(dimension, dimension, std::move(entries), context)), context));
    CHECK(determinant);
    CHECK(take(semantics::query(*determinant, Property::Nonzero, context)).verdict() == Verdict::Proven);
    return 0;
}

static int elementary_families() {
    struct Sample { std::initializer_list<const char *> values; const char *forcing; std::size_t order; };
    const Sample samples[] = {
        {{"1", "0", "1"}, "1", 2},
        {{"1", "-3", "2"}, "0", 2},
        {{"1", "-2", "1"}, "0", 2},
        {{"1", "-5", "10", "-10", "5", "-1"}, "0", 5},
        {{"1", "0", "2", "0", "1"}, "0", 4},
        {{"1", "0", "0"}, "6", 2},
        {{"0", "1", "0"}, "3", 1},
        {{"0", "1", "1"}, "0", 1},
        {{"0", "0", "2"}, "3", 0},
        {{"1", "0", "0", "0", "0", "0", "0", "0", "0"}, "0", 8}
    };
    for (const auto &sample : samples) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), forcing = expr(sample.forcing, context);
        const auto values = coefficients(sample.values, context);
        const auto family = solve_family(values, forcing, x, false, context);
        CHECK(verify(family, values, forcing, x, false, sample.order) == 0);
    }
    return 0;
}

static int sinusoidal_families() {
    struct Sample {
        std::initializer_list<const char *> values;
        const char *forcing, *particular;
        std::size_t order;
    };
    const Sample samples[] = {
        {{"1", "2", "1"}, "cos(x)", "sin(x)/2", 2},
        {{"1", "2", "5"}, "sin(2*x)", "(-4*cos(2*x)+sin(2*x))/17", 2},
        {{"1", "0", "1"}, "sin(x)+cos(x)", "x*(sin(x)-cos(x))/2", 2},
        {{"1", "0", "1"}, "cos(x)", "x*sin(x)/2", 2},
        {{"1", "0", "1"}, "sin(x)", "-x*cos(x)/2", 2},
        {{"1", "0", "2", "0", "1"}, "cos(x)", "-x^2*cos(x)/8", 4},
        {{"1", "0", "1"}, "cos(-x+1)", "-x*sin(-x+1)/2", 2},
        {{"1", "0", "4"}, "3*cos(2*x+1)/2-sin(3*x)/5+2",
            "3*x*sin(2*x+1)/8+sin(3*x)/25+1/2", 2},
        {{"1", "0", "1"}, "cos(0*x)", "1", 2},
        {{"2"}, "cos(x)", "cos(x)/2", 0},
        {{"0", "1", "2", "1"}, "cos(x)", "sin(x)/2", 2}
    };
    for (const auto &sample : samples) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), forcing = expr(sample.forcing, context);
        const auto values = coefficients(sample.values, context);
        const auto family = solve_family(values, forcing, x, false, context);
        CHECK(verify(family, values, forcing, x, false, sample.order) == 0);
        Context proof({}, {}, take(Assumptions::create(family.conditions, context)));
        CHECK(equal(family.particular, expr(sample.particular, proof), proof));
    }

    Context context(aggregate_budget());
    const auto x = expr("x", context);
    const auto values = coefficients({"1", "2", "1"}, context);
    const auto family = solve_family(values, expr("cos(x)", context), x, false, context);
    Context proof({}, {}, take(Assumptions::create(family.conditions, context)));
    const auto zero = expr("0", proof);
    const auto initial = take(ode::fit_initial_conditions(family, x, zero, {zero, expr("3/2", context)}, context));
    CHECK(initial && std::holds_alternative<ode::LinearFamily>(*initial));
    const auto &unique = std::get<ode::LinearFamily>(*initial);
    CHECK(unique.basis.empty());
    const auto &fitted = unique.particular;
    CHECK(equal(fitted, expr("x*exp(-x)+sin(x)/2", proof), proof));
    CHECK(residual(fitted, values, expr("cos(x)", proof), x, false, proof) == 0);
    CHECK(equal(at(fitted, x, zero, proof), zero, proof));
    CHECK(equal(at(differentiated(fitted, x, proof), x, zero, proof), expr("3/2", proof), proof));

    const auto stored = take(approximate(expr("3/2", context), 30, context));
    const auto frequency = take(import_binary64(2.0, context));
    const auto forcing = take(multiply(stored, take(apply(Function::Cos,
        take(multiply(frequency, x, context)), context)), context));
    const auto approximate_family = solve_family(
        {take(import_binary64(1.0, context)), zero, take(import_binary64(4.0, context))},
        forcing, x, false, context);
    CHECK(verify(approximate_family, coefficients({"1", "0", "4"}, context),
        expr("3*cos(2*x)/2", context), x, false, 2) == 0);

    const auto phase_family = solve_family(coefficients({"1", "0", "1"}, context),
        expr("cos(x+b)", context), x, false, context);
    CHECK(verify(phase_family, coefficients({"1", "0", "1"}, context),
        expr("cos(x+b)", context), x, false, 2) == 0);
    Context phase_context({}, {}, take(Assumptions::create(phase_family.conditions, context)));
    CHECK(take(semantics::query(expr("b", phase_context), Property::Real, phase_context)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(expr("b", phase_context), Property::Finite, phase_context)).verdict() == Verdict::Proven);
    const auto constant_phase = solve_family({expr("2", context)}, expr("cos(0*x+b)", context), x, false, context);
    CHECK(verify(constant_phase, {expr("2", context)}, expr("cos(b)", context), x, false, 0) == 0);
    for (const auto *source : {"sin(x^2)", "exp(x^2)", "cos(x+complex(0,1))"}) {
        const auto result = take(ode::constant_coefficients(values, expr(source, context), x, context));
        if (result) std::fprintf(stderr, "unexpected forced ODE family: %s\n", source);
        CHECK(!result);
    }
    CHECK(!take(ode::euler_equation(values, expr("cos(x)", context), x, context)));
    Context cancelled;
    cancelled.cancel();
    const auto stopped = ode::constant_coefficients(values, expr("cos(x)", context), x, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Context limited(test::step_budget(1));
    const auto exhausted = ode::constant_coefficients(values, expr("cos(x)", context), x, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return 0;
}

static int initial_data() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto point = expr("3", context), height = expr("8", context), second = expr("24", context);
    const auto values = coefficients({"1", "0", "0"}, context);
    const auto forcing = expr("8*x", context);
    const auto family = solve_family(values, forcing, x, false, context);
    const auto partial = take(ode::fit_initial_conditions(family, x, point, {height}, context));
    CHECK(partial && std::holds_alternative<ode::LinearFamily>(*partial));
    const auto &line = std::get<ode::LinearFamily>(*partial);
    CHECK(line.basis.size() == 1);
    Context proof(aggregate_budget(), {}, take(Assumptions::create(line.conditions, context)));
    CHECK(equal(at(line.particular, x, point, proof), height, proof));
    CHECK(equal(at(line.basis[0], x, point, proof), zero, proof));
    CHECK(take(semantics::query(differentiated(line.basis[0], x, proof), Property::Nonzero, proof)).verdict()
        == Verdict::Proven);
    CHECK(residual(line.particular, values, forcing, x, false, proof) == 0);
    CHECK(residual(line.basis[0], values, zero, x, false, proof) == 0);

    const auto redundant = take(ode::fit_initial_conditions(family, x, point, {height, one, second}, context));
    CHECK(redundant && std::holds_alternative<ode::LinearFamily>(*redundant));
    const auto &curve = std::get<ode::LinearFamily>(*redundant);
    CHECK(curve.basis.empty());
    CHECK(equal(curve.particular, expr("4*x^3/3-35*x+77", proof), proof));
    CHECK(equal(at(differentiated(curve.particular, x, proof), x, point, proof), one, proof));
    const auto conflict = take(ode::fit_initial_conditions(family, x, point, {height, one, zero}, context));
    CHECK(conflict && std::holds_alternative<ode::InconsistentInitialData>(*conflict));

    const auto oscillator = solve_family(coefficients({"1", "0", "4"}, context),
        expr("7", context), x, false, context);
    const auto fit = take(ode::fit_initial_conditions(oscillator, x, zero, {one, expr("2", context)}, context));
    CHECK(fit && std::holds_alternative<ode::LinearFamily>(*fit));
    CHECK(equal(std::get<ode::LinearFamily>(*fit).particular, expr("(7-3*cos(2*x)+4*sin(2*x))/4", proof), proof));

    const auto euler = solve_family(coefficients({"1", "-1", "1"}, context), zero, x, true, context);
    const auto singular = ode::fit_initial_conditions(euler, x, zero, {zero}, context);
    CHECK(!singular && singular.error().code == ErrorCode::Domain);

    // A supplied family needs only its jet, even when its particular
    // solution has no available primitive.
    const ode::LinearFamily oscillating{{one, x}, expr("sin(x^2)", context), {}};
    const auto jet = take(ode::fit_initial_conditions(oscillating, x, zero, {one, one, expr("2", context)}, context));
    CHECK(jet && std::holds_alternative<ode::LinearFamily>(*jet));
    const auto &fitted = std::get<ode::LinearFamily>(*jet);
    CHECK(fitted.basis.empty());
    Context region(aggregate_budget(), {}, take(Assumptions::create(fitted.conditions, context)));
    CHECK(equal(fitted.particular, expr("1+x+sin(x^2)", region), region));
    Context punctured(aggregate_budget(), {}, take(Assumptions::create({{x, Property::Nonzero}}, context)));
    const auto excluded = ode::fit_initial_conditions(oscillating, x, zero, {one, one}, punctured);
    CHECK(!excluded && excluded.error().code == ErrorCode::Domain);
    const auto dependent = ode::fit_initial_conditions(family, x, zero, {x}, context);
    CHECK(!dependent && dependent.error().code == ErrorCode::InvalidArgument);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = ode::fit_initial_conditions(family, x, zero, {zero}, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Budget limited;
    limited.max_expansion_terms = 3;
    Context constrained(limited);
    const auto exhausted = ode::fit_initial_conditions(family, x, point, {height, one}, constrained);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return 0;
}

static int polynomial_exponential_forcing() {
    struct Sample {
        std::initializer_list<const char *> values;
        const char *forcing;
        std::size_t order;
    };
    const Sample samples[] = {
        {{"1", "0", "1"}, "x^4-3*x^2+2", 2},
        {{"1", "-2", "1"}, "(x^2+2*x+3)*exp(x)", 2},
        {{"2", "-4", "2"}, "(3*x^3-x+2)*exp(x)", 2},
        {{"1", "0", "4"}, "x^2*sin(2*x)+(x+1)*cos(2*x)", 2},
        {{"1", "0", "3", "0", "3", "0", "1"}, "(x+1)*cos(x)", 6},
        {{"1", "-2", "5"}, "exp(x)*((x^2+1)*cos(2*x+1)+(3*x-2)*sin(2*x-1))", 2},
        {{"1", "1", "-2", "0"}, "x*(exp(x)+4)", 3},
        {{"1"}, "(x^2+1)*exp(-2*x)*sin(3*x+1)", 0}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto x = expr("x", context), forcing = expr(sample.forcing, context);
        const auto values = coefficients(sample.values, context);
        const auto family = solve_family(values, forcing, x, false, context);
        CHECK(verify(family, values, forcing, x, false, sample.order) == 0);
    }
    return 0;
}

static ode::LinearFamily specialize_family(const ode::LinearFamily &family,
    const std::vector<Rule> &replacements, Context &context) {
    ode::LinearFamily result{{}, take(substitute(family.particular, replacements, context)), {}};
    for (const auto &basis : family.basis)
        result.basis.push_back(take(substitute(basis, replacements, context)));
    for (const auto &condition : family.conditions)
        result.conditions.push_back(take(semantics::substitute(condition, replacements, context)));
    Context assumed(aggregate_budget(), {}, take(Assumptions::create(result.conditions, context)));
    const auto simplify = [&](Expression value) {
        auto simplified = take(semantics::simplify(std::move(value), assumed));
        for (const auto &condition : simplified.conditions()) {
            const auto proof = take(semantics::query(condition, assumed));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty())
                throw Failure{ErrorCode::InternalInvariant, "specialized ODE family has an unproved domain"};
        }
        return simplified.expression();
    };
    result.particular = simplify(std::move(result.particular));
    for (auto &basis : result.basis) basis = simplify(std::move(basis));
    return result;
}

static int symbolic_linear_strata() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context), b = expr("b", context), c = expr("c", context);
    const auto zero = expr("0", context);
    const auto symbolic_values = coefficients({"a", "b", "c"}, context);
    const auto family = solve_family(symbolic_values, zero, x, false, context);
    const std::initializer_list<const char *> samples[] = {
        {"2", "0", "2"}, {"2", "4", "2"}, {"2", "0", "-2"},
        {"-2", "0", "-2"}, {"-2", "4", "-2"}, {"-2", "0", "2"}
    };
    for (const auto &sample : samples) {
        const auto values = coefficients(sample, context);
        const auto specialized = specialize_family(family,
            {take(rule(a, values[0], context)), take(rule(b, values[1], context)),
             take(rule(c, values[2], context))}, context);
        CHECK(verify(specialized, values, zero, x, false, 2) == 0);
    }
    const auto proportional_values = coefficients({"a", "0", "2*a", "0", "a"}, context);
    const auto proportional_forcing = expr("a*x*cos(x)", context);
    const auto proportional = solve_family(proportional_values, proportional_forcing, x, false, context);
    for (const auto *scale : {"-2", "2", "3"}) {
        const auto replacement = take(rule(a, expr(scale, context), context));
        auto values = proportional_values;
        for (auto &value : values) value = take(substitute(value, replacement, context));
        const auto specialized = specialize_family(proportional, {replacement}, context);
        CHECK(verify(specialized, values, take(substitute(proportional_forcing, replacement, context)),
            x, false, 4) == 0);
    }
    const auto values = coefficients({"1", "-2", "5"}, context);
    const auto forcing = expr("(x+1)*exp(a*x)*cos(b*x+1)", context);
    const auto resonant = solve_family(values, forcing, x, false, context);
    for (const auto *rate : {"0", "1", "2"}) for (const auto *frequency : {"-2", "0", "2"}) {
        const std::vector<Rule> replacements{
            take(rule(a, expr(rate, context), context)), take(rule(b, expr(frequency, context), context))};
        const auto specialized = specialize_family(resonant, replacements, context);
        CHECK(verify(specialized, values, take(substitute(forcing, replacements, context)),
            x, false, 2) == 0);
    }
    return 0;
}

static int stored_coefficients() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    for (const double root : {1.0 + 1.0e-11, 1.0 + std::ldexp(1.0, -40), 1.0e20}) {
        const auto stored = take(import_binary64(root, context));
        const auto coefficient = take(import_binary64(-root, context));
        const auto family = solve_family({one, coefficient}, zero, x, false, context);
        CHECK(family.basis.size() == 1);
        const auto derivative = take(calculus::differentiate(take(lmcas::derivative(family.basis[0],
            {x, zero, BindingDomain::Real}, context)), context));
        CHECK(derivative.kind() == semantics::ResultKind::Value);
        CHECK(take(numeric_equal(derivative.expression(), stored, context)));
        CHECK(derivative.expression().precision() == 0);
    }
    const auto decimal_root = expr("1.0000000000000000000000000000000000000001", context);
    const auto stored = take(approximate(decimal_root, 60, context));
    const auto decimal_family = solve_family({one, take(negate(stored, context))}, zero, x, false, context);
    CHECK(verify(decimal_family, {one, take(negate(decimal_root, context))}, zero, x, false, 1) == 0);
    CHECK(!take(numeric_equal(decimal_root, one, context)));

    const auto close = take(import_binary64(1.0 - std::ldexp(1.0, -48), context));
    const auto family = solve_family({one, expr("-2", context), close}, zero, x, false, context);
    CHECK(family.basis.size() == 2);
    for (std::size_t i = 0; i < 2; ++i) {
        const auto first = take(calculus::differentiate(take(lmcas::derivative(family.basis[i],
            {x, zero, BindingDomain::Real}, context)), context));
        CHECK(equal(first.expression(), expr(i ? "1+1/16777216" : "1-1/16777216", context), context));
    }
    CHECK(verify(family, coefficients({"1", "-2", "1-1/281474976710656"}, context), zero, x, false, 2) == 0);
    return 0;
}

static int complex_families() {
    struct Sample { std::initializer_list<const char *> values; std::size_t order; };
    const Sample exact_samples[] = {
        {{"1", "0", "1e-400"}, 2},
        {{"1", "0", "2"}, 2},
        {{"1", "-2", "1+1e-40"}, 2},
        {{"1", "1", "1e-20", "1e-20"}, 3},
        {{"1", "0", "3", "-6", "10"}, 4}
    };
    for (const auto &sample : exact_samples) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), zero = expr("0", context);
        const auto values = coefficients(sample.values, context);
        const auto family = solve_family(values, zero, x, false, context);
        CHECK(verify(family, values, zero, x, false, sample.order) == 0);
    }
    // These binary64 payloads do not describe rounded decimal polynomials.
    // Checking the real dimension is separate from a differential certificate.
    const std::initializer_list<double> samples[] = {
        {1.0, 1.0, 1.0e-20, 1.0e-20},
        {1.0, -1.0, -0.9999999999, 1.0000000001}
    };
    for (const auto &sample : samples) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), zero = expr("0", context);
        std::vector<Expression> values;
        for (const auto value : sample) values.push_back(take(import_binary64(value, context)));
        const auto family = solve_family(values, zero, x, false, context);
        CHECK(family.basis.size() == 3);
        const auto facts = take(Assumptions::create(family.conditions, context));
        Context regular(aggregate_budget(), {}, facts);
        bool sine = false;
        for (const auto &basis : family.basis) {
            CHECK(take(semantics::query(basis, Property::Real, regular)).verdict() == Verdict::Proven);
            if (take(semantics::query(at(basis, x, zero, regular), Property::Nonzero, regular)).verdict() == Verdict::Disproven) {
                const auto first = at(differentiated(basis, x, regular), x, zero, regular);
                CHECK(take(semantics::query(first, Property::Nonzero, regular)).verdict() == Verdict::Proven);
                sine = true;
            }
        }
        CHECK(sine);
    }
    return 0;
}

static int scaling() {
    for (const char *scale : {"1e-300", "1e200", "1e1000"}) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), zero = expr("0", context), factor = expr(scale, context);
        auto values = coefficients({"1", "-6", "11", "-6"}, context);
        for (auto &value : values) value = take(multiply(value, factor, context));
        const auto family = solve_family(values, zero, x, false, context);
        CHECK(verify(family, values, zero, x, false, 3) == 0);
    }
    Context context(aggregate_budget());
    const auto x = expr("x", context), zero = expr("0", context);
    for (const auto &sample : {coefficients({"1", "1e20", "1"}, context),
                              coefficients({"1", "-6e100", "1.1e201", "-6e300"}, context)}) {
        const auto family = solve_family(sample, zero, x, false, context);
        CHECK(family.basis.size() == sample.size() - 1);
        for (const auto &basis : family.basis) {
            const auto first = take(calculus::differentiate(take(lmcas::derivative(basis,
                {x, zero, BindingDomain::Real}, context)), context));
            CHECK(take(semantics::query(first.expression(), Property::Nonzero, context)).verdict() == Verdict::Proven);
        }
    }
    const auto tiny = take(import_binary64(1e-300, context));
    const auto family = solve_family({tiny, tiny}, zero, x, false, context);
    CHECK(verify(family, coefficients({"1", "1"}, context), zero, x, false, 1) == 0);
    std::vector<Expression> large;
    for (const double value : {1.0, -6e100, 1.1e201, -6e300})
        large.push_back(take(import_binary64(value, context)));
    const auto large_family = solve_family(large, zero, x, false, context);
    CHECK(large_family.basis.size() == 3);
    for (std::size_t i = 0; i < large_family.basis.size(); ++i) {
        const auto first = take(calculus::differentiate(take(lmcas::derivative(large_family.basis[i],
            {x, zero, BindingDomain::Real}, context)), context));
        // This checks the historical scale, not an exact differential residual.
        const auto rounded = take(approximate(first.expression(), 30, context));
        const double scaled = take(export_binary64(rounded, context)) / 1e100;
        CHECK(std::abs(scaled - static_cast<double>(i + 1)) < 1e-8);
    }
    return 0;
}

static int euler_families() {
    struct Sample { std::initializer_list<const char *> values; const char *forcing; std::size_t order; };
    const Sample samples[] = {
        {{"1", "1", "-1"}, "1", 2},
        {{"1", "-1", "1"}, "0", 2},
        {{"1", "1", "1"}, "0", 2},
        {{"1", "0", "0", "0"}, "0", 3},
        {{"1", "1", "0"}, "2", 2},
        {{"0", "2", "-1"}, "0", 1},
        {{"1", "0", "-3/4"}, "0", 2}
    };
    for (const auto &sample : samples) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), forcing = expr(sample.forcing, context);
        const auto values = coefficients(sample.values, context);
        const auto family = solve_family(values, forcing, x, true, context);
        bool nonzero = false;
        for (const auto &condition : family.conditions)
            nonzero |= same_structure(condition.subject, x) && condition.property == Property::Nonzero && condition.truth;
        CHECK(nonzero);
        CHECK(verify(family, values, forcing, x, true, sample.order, "1") == 0);
        CHECK(verify(family, values, forcing, x, true, sample.order, "-1") == 0);
    }
    return 0;
}

static int constant_systems() {
    Context context;
    const auto t = expr("t", context), zero = expr("0", context);
    const auto oscillator = expr("matrix(2,2,0,1,-1,0)", context);
    const auto family = take(ode::constant_system(oscillator, t, {}, {}, context));
    CHECK(family && family->basis.size() == 2);
    Context proof({}, {}, take(Assumptions::create(family->conditions, context)));
    const auto &a = family->basis[0], &b = family->basis[1];
    CHECK(equal(take(a.child(0)), expr("cos(t)", proof), proof));
    CHECK(equal(take(a.child(1)), expr("-sin(t)", proof), proof));
    CHECK(equal(take(b.child(0)), expr("sin(t)", proof), proof));
    CHECK(equal(take(b.child(1)), expr("cos(t)", proof), proof));

    const auto symmetric = expr("matrix(2,2,1,1,1,-1)", context);
    const auto ivp = take(ode::constant_system(symmetric, t, zero, expr("vector(3,sqrt(2)-3)", context), context));
    CHECK(ivp && ivp->basis.empty());
    Context real({}, {}, take(Assumptions::create(ivp->conditions, context)));
    const auto y = take(ivp->particular.child(0)), z = take(ivp->particular.child(1));
    CHECK(equal(y, expr("2*exp(sqrt(2)*t)+exp(-sqrt(2)*t)", real), real));
    CHECK(equal(at(z, t, zero, real), expr("sqrt(2)-3", real), real));
    CHECK(equal(differentiated(y, t, real), take(add(y, z, real)), real));
    CHECK(equal(differentiated(z, t, real), take(subtract(y, z, real)), real));

    Context positive({}, {}, take(Assumptions::create({{t, Property::Positive}}, context)));
    const auto chain = expr("matrix(3,3,0,1,0,0,0,1,0,0,0)", context);
    const auto shifted = take(ode::constant_system(chain, t, expr("2", context), expr("vector(1,0,4)", context), positive));
    CHECK(shifted && shifted->basis.empty());
    CHECK(equal(take(shifted->particular.child(0)), expr("1+2*(t-2)^2", proof), proof));
    CHECK(equal(take(shifted->particular.child(1)), expr("4*(t-2)", proof), proof));
    CHECK(equal(take(shifted->particular.child(2)), expr("4", proof), proof));
    const auto mismatch = ode::constant_system(chain, t, zero, expr("vector(1,2)", context), context);
    CHECK(!mismatch && mismatch.error().code == ErrorCode::InvalidArgument);
    const auto dependent = ode::constant_system(expr("matrix(1,1,t)", context), t, {}, {}, context);
    CHECK(!dependent && dependent.error().code == ErrorCode::InvalidArgument);
    return 0;
}

static int laplace_ivps() {
    Context context;
    const auto t = expr("t", context), s = expr("s", context), zero = expr("0", context);
    const auto values = coefficients({"1", "2"}, context);
    const auto forcing = expr("exp(-t)", context);
    const auto ivp = take(ode::laplace_initial_value(values, forcing, t, s, zero, expr("vector(3)", context), context));
    CHECK(ivp && ivp->solution.basis.empty());
    const auto &transform = ivp->transform;
    CHECK(equal(at(transform.value, s, zero, context), expr("2", context), context));
    CHECK(equal(at(transform.value, s, expr("1", context), context), expr("7/6", context), context));
    CHECK(transform.region.size() == 1 && transform.region.front().property == Property::Positive);
    CHECK(equal(transform.region.front().subject, expr("real_part(s)+1", context), context));
    Context proof({}, {}, take(Assumptions::create(ivp->solution.conditions, context)));
    CHECK(equal(ivp->solution.particular, expr("exp(-t)+2*exp(-2*t)", proof), proof));
    CHECK(residual(ivp->solution.particular, values, forcing, t, false, proof) == 0);

    const auto repeated = take(ode::laplace_initial_value(coefficients({"2", "4", "2"}, context),
        expr("2*exp(-t)", context), t, s, zero, expr("vector(1,2)", context), context));
    CHECK(repeated && repeated->solution.basis.empty());
    CHECK(equal(at(repeated->transform.value, s, zero, context), expr("5", context), context));
    CHECK(equal(repeated->solution.particular, expr("(1+3*t+t^2/2)*exp(-t)", proof), proof));
    const auto cancelled = take(ode::laplace_initial_value(coefficients({"1", "0", "-1"}, context),
        zero, t, s, zero, expr("vector(1,-1)", context), context));
    CHECK(cancelled && cancelled->transform.region.size() == 1);
    CHECK(equal(cancelled->transform.region.front().subject, expr("real_part(s)+1", context), context));
    CHECK(equal(at(cancelled->transform.value, s, expr("1", context), context), expr("1/2", context), context));
    const auto wrong_time = ode::laplace_initial_value(values, forcing, t, s,
        expr("1", context), expr("vector(3)", context), context);
    CHECK(!wrong_time && wrong_time.error().code == ErrorCode::InvalidArgument);
    return 0;
}

static int failures() {
    Context setup;
    const auto x = expr("x", setup), zero = expr("0", setup);
    const auto values = coefficients({"1", "0", "1"}, setup);
    CHECK(!take(ode::constant_coefficients({x, values[0]}, zero, x, setup)));
    CHECK(!take(ode::constant_coefficients({zero, zero}, zero, x, setup)));
    CHECK(!take(ode::constant_coefficients({take(infinity(InfinitySign::Positive, setup)), values[0]}, zero, x, setup)));
    const auto empty = ode::constant_coefficients({}, zero, x, setup);
    CHECK(!empty && empty.error().code == ErrorCode::InvalidArgument);
    const auto invalid_variable = ode::constant_coefficients(values, zero, zero, setup);
    CHECK(!invalid_variable && invalid_variable.error().code == ErrorCode::InvalidArgument);
    Context stopped;
    stopped.cancel();
    const auto substitution = take(rule(x, zero, setup));
    const ode::SymbolicSolution conflict = ode::InconsistentInitialData{};
    const auto specialized = ode::specialize(conflict, substitution, stopped);
    CHECK(!specialized && specialized.error().code == ErrorCode::Cancelled);
    const auto simultaneous = ode::specialize(conflict, std::vector<Rule>{substitution}, stopped);
    CHECK(!simultaneous && simultaneous.error().code == ErrorCode::Cancelled);
    const auto guards = semantics::specialize_conditions({}, substitution, stopped);
    CHECK(!guards && guards.error().code == ErrorCode::Cancelled);
    CHECK(std::holds_alternative<ode::InconsistentInitialData>(take(ode::specialize(conflict, substitution, setup))));
    for (const bool euler : {false, true}) {
        Context cancelled;
        cancelled.cancel();
        const auto stopped = euler ? ode::euler_equation(values, zero, x, cancelled) :
                                     ode::constant_coefficients(values, zero, x, cancelled);
        CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
        for (unsigned limit = 0; limit != 3; ++limit) {
            Budget budget;
            if (limit == 0) budget.max_steps = 1;
            if (limit == 1) budget.max_output_nodes = 1;
            if (limit == 2) budget.max_expansion_terms = 1;
            Context limited(budget);
            const auto exhausted = euler ? ode::euler_equation(values, zero, x, limited) :
                                          ode::constant_coefficients(values, zero, x, limited);
            CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
        }
        Context recovered;
        CHECK(solve_family(values, zero, x, euler, recovered).basis.size() == 2);
    }
    return 0;
}

int regression_test_ode_linear(int, char **) {
    try {
        CHECK(elementary_families() == 0);
        CHECK(sinusoidal_families() == 0);
        CHECK(initial_data() == 0);
        CHECK(polynomial_exponential_forcing() == 0);
        CHECK(symbolic_linear_strata() == 0);
        CHECK(stored_coefficients() == 0);
        CHECK(complex_families() == 0);
        CHECK(scaling() == 0);
        CHECK(euler_families() == 0);
        CHECK(constant_systems() == 0);
        CHECK(laplace_ivps() == 0);
        CHECK(failures() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
