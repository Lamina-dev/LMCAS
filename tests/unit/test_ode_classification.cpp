#include <lmcas/ode_classification.hpp>
#include <lmcas/ode_first_order.hpp>
#include <lmcas/ode_reduction.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>
#include <lmcas/numbers.hpp>

#include <cstdio>

#include "support/check_status.hpp"
#include "support/ode.hpp"

using namespace lmcas;
using ode::FirstOrderKind;
using ode::HigherOrderKind;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::ode::equal;
using test::take;

static Budget budget() {
    Budget result;
    result.max_steps = 200'000'000;
    return result;
}
static Expression derivative(const Expression &value, const Expression &variable, Context &context) {
    const auto result = take(calculus::differentiate(value, variable, context));
    if (result.kind() != semantics::ResultKind::Value || !result.conditions().empty())
        throw Failure{ErrorCode::InternalInvariant, "expected a derivative on the recognition region"};
    return result.expression();
}
static int verify(const ode::FirstOrderClassification &classification, const Expression &rhs,
                  const Expression &x, const Expression &y) {
    Context setup;
    const auto assumptions = take(Assumptions::create(classification.conditions, setup));
    Context context(budget(), {}, assumptions);
    if (const auto *form = std::get_if<ode::SeparatedFactors>(&classification.form)) {
        CHECK(equal(rhs, take(multiply(form->x_factor, form->y_factor, context)), context));
        CHECK(equal(derivative(form->x_factor, y, context), expr("0", context), context));
        CHECK(equal(derivative(form->y_factor, x, context), expr("0", context), context));
    } else if (const auto *form = std::get_if<ode::LinearCoefficients>(&classification.form)) {
        CHECK(equal(rhs, take(subtract(form->q, take(multiply(form->p, y, context)), context)), context));
        CHECK(equal(derivative(form->p, y, context), expr("0", context), context));
        CHECK(equal(derivative(form->q, y, context), expr("0", context), context));
    } else if (const auto *form = std::get_if<ode::BernoulliCoefficients>(&classification.form)) {
        const auto nonlinear = take(multiply(form->q, take(power(y, form->exponent, context)), context));
        CHECK(equal(rhs, take(subtract(nonlinear, take(multiply(form->p, y, context)), context)), context));
        CHECK(form->exponent.number_properties() && form->exponent.number_properties()->finite);
        CHECK(form->exponent.precision() == 0);
        CHECK(equal(derivative(form->p, y, context), expr("0", context), context));
        CHECK(equal(derivative(form->q, y, context), expr("0", context), context));
    } else {
        const auto dx = take(multiply(x, derivative(rhs, x, context), context));
        const auto dy = take(multiply(y, derivative(rhs, y, context), context));
        CHECK(equal(take(add(dx, dy, context)), expr("0", context), context));
    }
    return 0;
}

static int first_order_forms() {
    struct Sample { FirstOrderKind kind; const char *rhs; };
    const Sample samples[] = {
        {FirstOrderKind::Separable, "y/x"}, {FirstOrderKind::Separable, "x/y"},
        {FirstOrderKind::Separable, "0"}, {FirstOrderKind::Separable, "3"},
        {FirstOrderKind::Separable, "x*sin(y)"},
        {FirstOrderKind::Separable, "complex(0,1)*x*y"},
        {FirstOrderKind::Separable, "sin(x^2)*exp(y^2)"},
        {FirstOrderKind::Linear, "y/x"}, {FirstOrderKind::Linear, "x-y"},
        {FirstOrderKind::Linear, "(x+y)/x"}, {FirstOrderKind::Linear, "sin(x^2)"},
        {FirstOrderKind::Linear, "exp(x^2)-sin(x^2)*y"},
        {FirstOrderKind::Linear, "exp(y)*exp(-y)+x*y"},
        {FirstOrderKind::Linear, "complex(0,1)*y+x"},
        {FirstOrderKind::Homogeneous, "y/x"}, {FirstOrderKind::Homogeneous, "(x+y)/x"},
        {FirstOrderKind::Homogeneous, "(x^2+y^2)/(x*y)"},
        {FirstOrderKind::Homogeneous, "sin(y/x)"}, {FirstOrderKind::Homogeneous, "7"},
        {FirstOrderKind::Homogeneous, "complex(0,1)*y/x"},
        {FirstOrderKind::Bernoulli, "-2*y+x*y^4"},
        {FirstOrderKind::Bernoulli, "complex(0,1)*y+x*y^4"},
        {FirstOrderKind::Bernoulli, "-y-y+x*y^4+2*x*y^4"},
        {FirstOrderKind::Bernoulli, "-2*y+x/y"},
        {FirstOrderKind::Bernoulli, "-2*y+x*y*y*y*y"},
        {FirstOrderKind::Bernoulli, "-2*y+x*y^4+y^2-y^2"},
        {FirstOrderKind::Bernoulli, "y^(-257)-2*y"},
        {FirstOrderKind::Bernoulli, "x*y^2"}
    };
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), y = expr("y", context), rhs = expr(sample.rhs, context);
        const auto result = take(ode::recognize_first_order(sample.kind, rhs, x, y, context));
        if (!result) std::fprintf(stderr, "unrecognized first-order RHS: %s\n", sample.rhs);
        CHECK(result);
        CHECK(verify(*result, rhs, x, y) == 0);
    }
    return 0;
}

static int coefficients_and_priority() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto linear = take(ode::recognize_first_order(FirstOrderKind::Linear,
        expr("sin(x^2)-2*y/x", context), x, y, context));
    CHECK(linear && std::holds_alternative<ode::LinearCoefficients>(linear->form));
    const auto &l = std::get<ode::LinearCoefficients>(linear->form);
    const auto linear_facts = take(Assumptions::create(linear->conditions, context));
    Context proof(budget(), {}, linear_facts);
    CHECK(equal(l.p, expr("2/x", proof), proof));
    CHECK(equal(l.q, expr("sin(x^2)", proof), proof));

    for (const char *exponent : {"4", "-1", "9007199254740993", "9223372036854775808"}) {
        const auto n = expr(exponent, context);
        const auto rhs = take(subtract(take(multiply(x, take(power(y, n, context)), context)),
            take(multiply(expr("2", context), y, context)), context));
        const auto result = take(ode::recognize_first_order(FirstOrderKind::Bernoulli, rhs, x, y, context));
        CHECK(result && std::holds_alternative<ode::BernoulliCoefficients>(result->form));
        const auto &b = std::get<ode::BernoulliCoefficients>(result->form);
        CHECK(take(numeric_equal(b.exponent, n, context)));
        CHECK(take(numeric_equal(b.p, expr("2", context), context)));
        CHECK(same_structure(b.q, x));
        CHECK(verify(*result, rhs, x, y) == 0);
    }
    const auto combined = take(ode::recognize_first_order(FirstOrderKind::Bernoulli,
        expr("-y-y+x*y^4+2*x*y^4", context), x, y, context));
    CHECK(combined);
    const auto &b = std::get<ode::BernoulliCoefficients>(combined->form);
    const auto facts = take(Assumptions::create(combined->conditions, context));
    Context region(budget(), {}, facts);
    CHECK(equal(b.p, expr("2", region), region));
    CHECK(equal(b.q, expr("3*x", region), region));
    CHECK(equal(b.exponent, expr("4", region), region));
    const auto approximate_n = take(approximate(expr("4", context), 12, context));
    const auto approximate_form = take(ode::recognize_first_order(FirstOrderKind::Bernoulli,
        take(add(y, take(multiply(x, take(power(y, approximate_n, context)), context)), context)), x, y, context));
    CHECK(approximate_form);
    CHECK(take(numeric_equal(std::get<ode::BernoulliCoefficients>(approximate_form->form).exponent,
        expr("4", context), context)));

    struct Priority { const char *rhs; std::size_t alternative; };
    const Priority priorities[] = {{"y/x", 0}, {"x-y", 1}, {"(x+y)/x", 1},
                                   {"(x^2+y^2)/(x*y)", 2}, {"x*y^4-2*y", 3}};
    for (const auto &sample : priorities) {
        const auto rhs = expr(sample.rhs, context);
        const auto result = take(ode::classify_first_order(rhs, x, y, context));
        CHECK(result && result->form.index() == sample.alternative);
        CHECK(verify(*result, rhs, x, y) == 0);
    }
    // Recognition must not inherit division by y from the separable solver.
    const auto zero = take(ode::classify_first_order(expr("0", context), x, y, context));
    CHECK(zero);
    const auto zero_facts = take(Assumptions::create(zero->conditions, context));
    Context zero_region(budget(), {}, zero_facts);
    CHECK(take(semantics::query(y, Property::Nonzero, zero_region)).verdict() == Verdict::Undetermined);
    return 0;
}

static int independent_of_primitives() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto rhs = expr("sin(x^2)*exp(y^2)", context);
    CHECK(take(ode::recognize_first_order(FirstOrderKind::Separable, rhs, x, y, context)));
    CHECK(!take(ode::separable(rhs, x, y, context)));
    const auto p = expr("sin(x^2)", context), q = expr("exp(x^2)", context);
    CHECK(take(ode::recognize_first_order(FirstOrderKind::Linear,
        take(subtract(q, take(multiply(p, y, context)), context)), x, y, context)));
    CHECK(!take(ode::linear_first_order(p, q, x, context)));
    const auto m = expr("sin(x^2)", context), n = expr("cos(y^2)", context);
    const auto exact = take(ode::recognize_exact(m, n, x, y, context));
    CHECK(exact);
    CHECK(!take(ode::exact_equation(m, n, x, y, context)));
    const auto facts = take(Assumptions::create(exact->conditions, context));
    Context proof(budget(), {}, facts);
    CHECK(equal(derivative(m, y, proof), derivative(n, x, proof), proof));
    CHECK(take(ode::recognize_exact(expr("2*x*y+cos(x)", context), expr("x^2+2*y", context),
        x, y, context)));
    CHECK(!take(ode::recognize_exact(expr("y*(x-1)*(x-2)*(2*x-1)", context),
        expr("0", context), x, y, context)));
    return 0;
}

static int rejected_patterns() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    CHECK(!take(ode::recognize_first_order(FirstOrderKind::Separable, expr("sin(x*y)", context), x, y, context)));
    CHECK(!take(ode::recognize_first_order(FirstOrderKind::Linear, expr("x+y^2", context), x, y, context)));
    for (const auto *rhs : {"x+y", "(2*x-1)*(x-1)*(x-2)*(x-4)", "sin(ln(x))",
                            "sin(2*pi*ln(x)/ln(2))"})
        CHECK(!take(ode::recognize_first_order(FirstOrderKind::Homogeneous, expr(rhs, context), x, y, context)));
    for (const auto *rhs : {"y+x", "y+x*y^2+x*y^3", "x+y^2", "y+x*y^y"})
        CHECK(!take(ode::recognize_first_order(FirstOrderKind::Bernoulli, expr(rhs, context), x, y, context)));
    CHECK(!take(ode::classify_first_order(expr("x+y^2", context), x, y, context)));
    return 0;
}

static int real_rational_forms() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    for (const auto *source : {"y+x*y^(1/2)", "y+x*sqrt(y)", "-y+x*y^(-2/3)"}) {
        const auto rhs = expr(source, context);
        const auto result = take(ode::recognize_first_order(FirstOrderKind::Bernoulli, rhs, x, y, context));
        CHECK(result && std::holds_alternative<ode::BernoulliCoefficients>(result->form));
        CHECK(verify(*result, rhs, x, y) == 0);
        CHECK(!take(ode::recognize_first_order(FirstOrderKind::Bernoulli, rhs, x, y, context,
            BindingDomain::Complex)));
    }
    const auto exponent = take(import_binary64(4.000000000000001, context));
    const auto rhs = take(add(y, take(multiply(x, take(power(y, exponent, context)), context)), context));
    const auto result = take(ode::recognize_first_order(FirstOrderKind::Bernoulli, rhs, x, y, context));
    CHECK(result && take(numeric_equal(std::get<ode::BernoulliCoefficients>(result->form).exponent,
        exponent, context)));
    CHECK(!take(ode::recognize_first_order(FirstOrderKind::Bernoulli, rhs, x, y, context,
        BindingDomain::Complex)));
    return 0;
}

static int higher_order_forms() {
    struct Sample { HigherOrderKind kind; std::vector<const char *> input; std::vector<const char *> output; };
    const Sample samples[] = {
        {HigherOrderKind::ConstantCoefficient, {"1/3", "9007199254740993", "-1/7"},
                                              {"1/3", "9007199254740993", "-1/7"}},
        {HigherOrderKind::ConstantCoefficient, {"a", "0", "1"}, {"a", "0", "1"}},
        {HigherOrderKind::ConstantCoefficient, {"complex(0,1)", "1"}, {"complex(0,1)", "1"}},
        {HigherOrderKind::Euler, {"x^2", "3*x", "2"}, {"1", "3", "2"}},
        {HigherOrderKind::Euler, {"a*x^2", "x/3", "9007199254740993"}, {"a", "1/3", "9007199254740993"}},
        {HigherOrderKind::Euler, {"x^3", "-3*x^2", "2*x", "0"}, {"1", "-3", "2", "0"}},
        {HigherOrderKind::Euler, {"x", "1"}, {"1", "1"}}
    };
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context);
        std::vector<Expression> coefficients;
        for (const auto *value : sample.input) coefficients.push_back(expr(value, context));
        const auto result = take(ode::recognize_higher_order(sample.kind, coefficients, x, context));
        CHECK(result && result->kind == sample.kind && result->coefficients.size() == coefficients.size());
        const auto classified = take(ode::classify_higher_order(coefficients, x, context));
        CHECK(classified && classified->kind == sample.kind);
        const auto facts = take(Assumptions::create(result->conditions, context));
        Context proof(budget(), {}, facts);
        for (std::size_t i = 0; i < coefficients.size(); ++i) {
            CHECK(equal(result->coefficients[i], expr(sample.output[i], proof), proof));
            auto reconstructed = result->coefficients[i];
            if (sample.kind == HigherOrderKind::Euler) reconstructed = take(multiply(reconstructed,
                take(power(x, take(integer(static_cast<std::int64_t>(coefficients.size() - i - 1), proof)), proof)), proof));
            CHECK(equal(reconstructed, coefficients[i], proof));
            CHECK(equal(derivative(result->coefficients[i], x, proof), expr("0", proof), proof));
        }
        if (sample.kind == HigherOrderKind::Euler) {
            CHECK(take(semantics::query(coefficients.front(), Property::Nonzero, proof)).verdict() == Verdict::Proven);
            CHECK(take(semantics::query(x, Property::Nonzero, proof)).verdict() == Verdict::Proven);
        }
    }
    Context context(budget());
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    CHECK(!take(ode::classify_higher_order({}, x, context)));
    for (const auto &coefficients : {std::vector<Expression>{one}, {zero, one}, {zero, zero}}) {
        const auto pattern = take(ode::classify_higher_order(coefficients, x, context));
        CHECK(pattern && pattern->kind == HigherOrderKind::ConstantCoefficient);
        for (std::size_t i = 0; i < coefficients.size(); ++i)
            CHECK(take(numeric_equal(pattern->coefficients[i], coefficients[i], context)));
    }
    CHECK(!take(ode::recognize_higher_order(HigherOrderKind::Euler,
        {expr("x*((x-1)*(x-2)+1)", context), one}, x, context)));
    CHECK(!take(ode::recognize_higher_order(HigherOrderKind::ConstantCoefficient, {x, one}, x, context)));
    CHECK(!take(ode::classify_higher_order({expr("x^2+1", context), x, one}, x, context)));
    return 0;
}

static int stored_coefficients() {
    NumericalPolicy numerical;
    numerical.precision = 3;
    Context context(budget(), numerical);
    const auto x = expr("x", context), y = expr("y", context), one = expr("1", context);
    const auto stored = take(import_binary64(1.0000000000000002, context));
    CHECK(stored.precision() != 0 && !take(numeric_equal(stored, one, context)));
    const auto parts = take(numbers::rational_parts(stored, context));
    const auto coefficient = take(rational(parts.numerator, parts.denominator, context));
    const auto rhs = take(subtract(one, take(multiply(stored, y, context)), context));
    const auto linear = take(ode::recognize_first_order(FirstOrderKind::Linear, rhs, x, y, context));
    CHECK(linear && std::holds_alternative<ode::LinearCoefficients>(linear->form));
    const auto &l = std::get<ode::LinearCoefficients>(linear->form);
    CHECK(l.p.precision() == 0 && take(numeric_equal(l.p, stored, context)));
    CHECK(take(numeric_equal(l.q, one, context)));
    CHECK(verify(*linear, take(subtract(one, take(multiply(coefficient, y, context)), context)), x, y) == 0);

    const auto power = take(lmcas::power(y, expr("4", context), context));
    const auto bernoulli_rhs = take(subtract(take(multiply(stored, power, context)),
        take(multiply(x, y, context)), context));
    const auto bernoulli = take(ode::recognize_first_order(FirstOrderKind::Bernoulli,
        bernoulli_rhs, x, y, context));
    CHECK(bernoulli);
    const auto &b = std::get<ode::BernoulliCoefficients>(bernoulli->form);
    CHECK(b.q.precision() == 0 && take(numeric_equal(b.q, stored, context)));
    CHECK(verify(*bernoulli, take(subtract(take(multiply(coefficient, power, context)),
        take(multiply(x, y, context)), context)), x, y) == 0);

    const auto constant = take(ode::classify_higher_order({stored, one, one}, x, context));
    CHECK(constant && constant->kind == HigherOrderKind::ConstantCoefficient);
    CHECK(constant->coefficients.front().precision() == 0);
    CHECK(take(numeric_equal(constant->coefficients.front(), stored, context)));
    const auto euler = take(ode::recognize_higher_order(HigherOrderKind::Euler,
        {take(multiply(stored, take(lmcas::power(x, expr("2", context), context)), context)), x, one}, x, context));
    CHECK(euler && euler->coefficients.front().precision() == 0);
    CHECK(take(numeric_equal(euler->coefficients.front(), stored, context)));
    CHECK(take(ode::recognize_exact(take(multiply(stored, y, context)),
        take(multiply(stored, x, context)), x, y, context)));

    const auto family = take(ode::linear_first_order(expr("0", context), stored, x, context));
    CHECK(family);
    const auto assumptions = take(Assumptions::create(family->conditions, context));
    Context proof(budget(), {}, assumptions);
    const auto slope = derivative(family->particular, x, proof);
    CHECK(slope.precision() == 0 && take(numeric_equal(slope, stored, proof)));
    const auto approximate_rhs = take(approximate(x, 3, context));
    const auto rounded_rhs = take(round_result(x, 3, context));
    CHECK(!take(ode::classify_first_order(approximate_rhs, x, y, context)));
    CHECK(!take(ode::classify_first_order(rounded_rhs, x, y, context)));
    return 0;
}

static int conditions_and_failures() {
    Context setup(budget());
    const auto x = expr("x", setup), y = expr("y", setup), one = expr("1", setup);
    const auto rhs = expr("y/x", setup);
    const auto duplicate = ode::classify_first_order(rhs, x, x, setup);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);
    const auto nonsymbol = ode::recognize_first_order(FirstOrderKind::Linear, rhs, one, y, setup);
    CHECK(!nonsymbol && nonsymbol.error().code == ErrorCode::InvalidArgument);
    const auto bad_exact = ode::recognize_exact(one, one, x, x, setup);
    CHECK(!bad_exact && bad_exact.error().code == ErrorCode::InvalidArgument);
    const auto bad_higher = ode::classify_higher_order({one, one}, one, setup);
    CHECK(!bad_higher && bad_higher.error().code == ErrorCode::InvalidArgument);
    auto invalid = one;
    const auto owner = std::move(invalid);
    const auto moved = ode::classify_first_order(invalid, x, y, setup);
    CHECK(!moved && moved.error().code == ErrorCode::InvalidArgument);
    CHECK(owner);

    const auto at_zero = take(Assumptions::create({{x, Property::Nonzero, false}}, setup));
    Context pole(budget(), {}, at_zero);
    const auto undefined = ode::classify_first_order(rhs, x, y, pole);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    CHECK(pole.assumptions() == at_zero.get());
    const auto recognized = take(ode::recognize_first_order(FirstOrderKind::Homogeneous, rhs, x, y, setup));
    CHECK(recognized);
    auto conditions = recognized->conditions;
    conditions.push_back({x, Property::Positive, false});
    const auto negative_facts = take(Assumptions::create(std::move(conditions), setup));
    Context negative(budget(), {}, negative_facts);
    CHECK(take(ode::recognize_first_order(FirstOrderKind::Homogeneous, rhs, x, y, negative)));
    CHECK(negative.assumptions() == negative_facts.get());
    CHECK(take(semantics::query(x, Property::Real, setup)).verdict() == Verdict::Undetermined);
    CHECK(take(semantics::query(y, Property::Nonzero, setup)).verdict() == Verdict::Undetermined);

    Context cancelled;
    cancelled.cancel();
    const auto a = ode::classify_first_order(rhs, x, y, cancelled);
    const auto b = ode::recognize_first_order(FirstOrderKind::Linear, rhs, x, y, cancelled);
    const auto c = ode::recognize_exact(y, x, x, y, cancelled);
    const auto d = ode::classify_higher_order({one, one}, x, cancelled);
    const auto e = ode::recognize_higher_order(HigherOrderKind::Euler, {x, one}, x, cancelled);
    CHECK(!a && a.error().code == ErrorCode::Cancelled);
    CHECK(!b && b.error().code == ErrorCode::Cancelled);
    CHECK(!c && c.error().code == ErrorCode::Cancelled);
    CHECK(!d && d.error().code == ErrorCode::Cancelled);
    CHECK(!e && e.error().code == ErrorCode::Cancelled);
    Budget limited = budget();
    limited.max_steps = 1;
    Context exhausted(limited);
    const auto steps = ode::classify_first_order(rhs, x, y, exhausted);
    CHECK(!steps && steps.error().code == ErrorCode::ResourceLimit);
    limited = budget();
    limited.max_output_nodes = 1;
    Context small_output(limited);
    const auto output = ode::classify_first_order(one, x, y, small_output);
    CHECK(!output && output.error().code == ErrorCode::ResourceLimit);
    limited = budget();
    limited.max_depth = 6;
    Context shallow(limited);
    auto deep = x;
    for (int i = 0; i < 20; ++i) deep = take(apply(Function::Sin, deep, setup));
    const auto depth = ode::classify_first_order(deep, x, y, shallow);
    CHECK(!depth && depth.error().code == ErrorCode::ResourceLimit);
    CHECK(take(semantics::query(x, Property::Real, shallow)).verdict() == Verdict::Undetermined);
    CHECK(take(numeric_equal(take(add(one, one, shallow)), expr("2", setup), shallow)));
    limited = budget();
    limited.max_output_nodes = 16;
    Context repeated(limited);
    for (int i = 0; i < 20; ++i) CHECK(take(ode::classify_first_order(one, x, y, repeated)));
    CHECK(take(semantics::query(y, Property::Real, repeated)).verdict() == Verdict::Undetermined);
    return 0;
}

static int complex_coordinates() {
    Context setup(budget());
    const auto x = expr("x", setup), y = expr("y", setup), zero = expr("0", setup), one = expr("1", setup);
    const auto facts = take(Assumptions::create(
        {{x, Property::Real, false}, {y, Property::Real, false}}, setup));
    Context context(budget(), {}, facts);
    const auto rejected = ode::classify_first_order(y, x, y, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    CHECK(take(ode::recognize_first_order(FirstOrderKind::Linear, y, x, y, context, BindingDomain::Complex)));
    CHECK(take(ode::classify_first_order(y, x, y, context, BindingDomain::Complex)));
    CHECK(take(ode::recognize_exact(zero, one, x, y, context, BindingDomain::Complex)));
    const auto full = take(ode::classify_first_order(y, x, y, setup, BindingDomain::Complex));
    CHECK(full);
    Context region(budget(), {}, take(Assumptions::create(full->conditions, setup)));
    CHECK(take(semantics::query(x, Property::Real, region)).verdict() == Verdict::Undetermined);
    CHECK(take(semantics::query(y, Property::Real, region)).verdict() == Verdict::Undetermined);
    for (const auto domain : {BindingDomain::Integer, BindingDomain::Value}) {
        const auto a = ode::recognize_first_order(FirstOrderKind::Linear, y, x, y, setup, domain);
        const auto b = ode::classify_first_order(y, x, y, setup, domain);
        const auto c = ode::recognize_exact(zero, one, x, y, setup, domain);
        CHECK(!a && a.error().code == ErrorCode::InvalidArgument);
        CHECK(!b && b.error().code == ErrorCode::InvalidArgument);
        CHECK(!c && c.error().code == ErrorCode::InvalidArgument);
    }
    return 0;
}

static int autonomous_families() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context), v = expr("v", context);
    const auto circular = take(ode::reduce_autonomous(expr("-4-v^2", context), x, y, v, context));
    CHECK(circular && circular->size() == 1);
    const auto &wave = circular->front();
    CHECK(wave.parameters.size() == 2);
    Context chart(budget(), {}, take(Assumptions::create(wave.conditions, context)));
    const auto phase = take(add(expr("2*x", chart), wave.parameters[1], chart));
    const auto cosine = take(apply(Function::Cos, phase, chart));
    CHECK(take(semantics::query(cosine, Property::Nonzero, chart)).verdict() == Verdict::Proven);
    const auto log = take(apply(Function::Ln, take(apply(Function::Abs, cosine, chart)), chart));
    CHECK(equal(wave.value, take(add(wave.parameters[0], log, chart)), chart));

    const auto turning = take(ode::reduce_autonomous(expr("(v^2+4)/(y+1)", context), x, y, v, context));
    CHECK(turning && turning->size() == 2);
    bool positive = false, negative = false;
    for (const auto &branch : *turning) {
        CHECK(branch.parameters.size() == 2);
        Context proof(budget(), {}, take(Assumptions::create(branch.conditions, context)));
        const auto &k = branch.parameters[0], &center = branch.parameters[1];
        CHECK(take(semantics::query(k, Property::Positive, proof)).verdict() == Verdict::Proven);
        const auto at = take(substitute(branch.value, take(rule(x, center, proof)), proof));
        const auto height = take(multiply(k, take(add(at, expr("1", proof), proof)), proof));
        positive |= take(semantics::equivalent(height, expr("2", proof), proof)).verdict() == Verdict::Proven;
        negative |= take(semantics::equivalent(height, expr("-2", proof), proof)).verdict() == Verdict::Proven;
    }
    CHECK(positive && negative);
    return 0;
}

static int autonomous_initial_data() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context), v = expr("v", context);
    const auto solve = [&](const char *rhs, const char *point, const char *position, const char *slope) {
        return take(ode::reduce_autonomous(expr(rhs, context), x, y, v, context, expr(point, context),
            {expr(position, context), expr(slope, context)}));
    };
    const auto stratified = solve("a*v^2", "0", "0", "-1");
    CHECK(stratified && stratified->size() == 2);
    bool linear = false, logarithmic = false;
    for (const auto &branch : *stratified) {
        CHECK(branch.parameters.empty());
        Context proof(budget(), {}, take(Assumptions::create(branch.conditions, context)));
        const auto a = expr("a", proof);
        if (take(semantics::query(a, Property::Zero, proof)).verdict() == Verdict::Proven) {
            CHECK(equal(branch.value, expr("-x", proof), proof));
            linear = true;
        } else {
            CHECK(take(semantics::query(a, Property::Nonzero, proof)).verdict() == Verdict::Proven);
            CHECK(take(semantics::query(expr("1+a*x", proof), Property::Positive, proof)).verdict() == Verdict::Proven);
            CHECK(equal(branch.value, expr("-ln(1+a*x)/a", proof), proof));
            logarithmic = true;
        }
    }
    CHECK(linear && logarithmic);
    const auto orbit = solve("sin(2*y)/2", "1", "acos(-1)/2", "-1");
    CHECK(orbit && orbit->size() == 1);
    Context strip(budget(), {}, take(Assumptions::create(orbit->front().conditions, context)));
    CHECK(equal(orbit->front().value, expr("2*atan(exp(-(x-1)))", strip), strip));
    const auto &angle = orbit->front().value;
    const auto velocity = derivative(angle, x, strip);
    const auto initial = take(rule(x, expr("1", strip), strip));
    CHECK(equal(take(substitute(angle, initial, strip)), expr("acos(-1)/2", strip), strip));
    CHECK(equal(take(substitute(velocity, initial, strip)), expr("-1", strip), strip));
    const auto acceleration = take(substitute(expr("sin(2*y)/2", strip), take(rule(y, angle, strip)), strip));
    const auto residual = take(semantics::equivalent(derivative(velocity, x, strip), acceleration, strip));
    CHECK(residual.verdict() == Verdict::Proven && residual.conditions().empty());
    const auto cubic = solve("y^3", "0", "5", "25/sqrt(2)");
    CHECK(cubic && cubic->size() == 1);
    Context interval(budget(), {}, take(Assumptions::create(cubic->front().conditions, context)));
    const auto &orbit_value = cubic->front().value;
    CHECK(equal(orbit_value, expr("5*(1-5/2*(sqrt(2)*x))^(-1)", interval), interval));
    const auto origin = take(rule(x, expr("0", interval), interval));
    CHECK(equal(take(substitute(orbit_value, origin, interval)), expr("5", interval), interval));
    CHECK(equal(take(substitute(derivative(orbit_value, x, interval), origin, interval)),
                expr("25/sqrt(2)", interval), interval));
    const auto stationary = solve("y^3", "2", "0", "0");
    CHECK(stationary && stationary->size() == 1 && equal(stationary->front().value, expr("0", context), context));
    CHECK(!solve("y^3", "0", "5", "1"));
    CHECK(!solve("sin(2*y)/2", "0", "acos(-1)/2", "2"));
    CHECK(!solve("x*v^2", "0", "0", "-1"));
    const auto missing = ode::reduce_autonomous(y, x, y, v, context, expr("0", context), {expr("1", context)});
    CHECK(!missing && missing.error().code == ErrorCode::InvalidArgument);
    return 0;
}

int unit_test_ode_classification(int, char **) {
    try {
        CHECK(first_order_forms() == 0);
        CHECK(coefficients_and_priority() == 0);
        CHECK(independent_of_primitives() == 0);
        CHECK(rejected_patterns() == 0);
        CHECK(real_rational_forms() == 0);
        CHECK(higher_order_forms() == 0);
        CHECK(stored_coefficients() == 0);
        CHECK(conditions_and_failures() == 0);
        CHECK(complex_coordinates() == 0);
        CHECK(autonomous_families() == 0);
        CHECK(autonomous_initial_data() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
