#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <optional>
#include <string_view>
#include <thread>
#include <utility>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using test::expr;
using test::take;

static Expression request(const Expression &body, const Expression &point, Context &context,
                          LimitDirection direction = LimitDirection::Both,
                          BindingDomain domain = BindingDomain::Real) {
    return take(lmcas::limit(body, {expr("x", context), point, domain, direction}, context));
}
static calculus::LimitResult evaluate(const char *body, const char *point, Context &context,
                                     LimitDirection direction = LimitDirection::Both,
                                     BindingDomain domain = BindingDomain::Real) {
    return take(calculus::limit(request(expr(body, context), expr(point, context), context, direction, domain), context));
}
static int equal_value(const calculus::LimitResult &result, const Expression &expected, Context &context) {
    const auto *value = std::get_if<semantics::Result>(&result);
    CHECK(value && value->kind() == ResultKind::Value && value->conditions().empty());
    const auto equality = take(semantics::equivalent(value->expression(), expected, context));
    CHECK(equality.verdict() == Verdict::Proven && equality.conditions().empty());
    CHECK(take(free_variables(value->expression(), context)).empty());
    return 0;
}
static int unresolved(const Expression &node, Context &context) {
    const auto result = take(calculus::limit(node, context));
    const auto *value = std::get_if<semantics::Result>(&result);
    CHECK(value && value->kind() == ResultKind::Unevaluated);
    CHECK(same_structure(value->expression(), node));
    CHECK(value->conditions().empty());
    return 0;
}

static int exact_examples() {
    struct Example { const char *body; const char *point; const char *expected; };
    const Example examples[] = {
        {"x+1", "2", "3"},
        {"x^2", "2", "4"},
        {"(x^2-1)/(x-1)", "1", "2"},
        {"(x^2-4)/(x-2)", "2", "4"},
        {"(x^3-8)/(x-2)", "2", "12"},
        {"(x^2-2*x+1)/(x-1)^2", "1", "1"},
        {"sin(x)/x", "0", "1"},
        {"(sin(x)-x)/x^3", "0", "-1/6"},
        {"(exp(x)-1)/x", "0", "1"},
        {"1/x-1/sin(x)", "0", "0"},
        {"(cos(x)-1)/x^2", "0", "-1/2"},
        {"(ln(1+x)-x)/x^2", "0", "-1/2"},
        {"(sin(x)-x+x^3/6-x^5/120+x^7/5040)/x^9", "0", "1/362880"},
        {"(sqrt(1+x)-1)/x", "0", "1/2"},
        {"(sqrt(4+x)-2)/x", "0", "1/4"},
        {"x^x", "1", "1"},
        {"(1+x)^(1/x)", "0", "exp(1)"},
        {"sin(x)+cos(x)+exp(x)", "0", "2"},
        {"ln(x)", "2", "ln(2)"},
        {"log10(x)", "10", "1"},
        {"sqrt(x)", "4", "2"},
        {"abs(x)", "-3", "3"},
        {"x/(x+1)", "1", "1/2"},
        {"(x-100000000000000000000000000000000000000000000000000)/(x-100000000000000000000000000000000000000000000000000)",
         "100000000000000000000000000000000000000000000000000", "1"}
    };
    for (const auto &example : examples) {
        Context context;
        CHECK(equal_value(evaluate(example.body, example.point, context), expr(example.expected, context), context) == 0);
    }
    return 0;
}

static int one_sided_examples() {
    struct Example { const char *body; const char *expected; };
    const Example above[] = {
        {"x*ln(x)", "0"},
        {"x^x", "1"},
        {"sqrt(x)", "0"},
        {"sqrt(x)/sqrt(x)", "1"},
        {"x^(1/3)", "0"},
        {"x*ln(x)^7", "0"},
        {"x*exp(-ln(x))", "1"},
        {"x^2*exp(-2*ln(x))", "1"},
        {"exp(ln(x)/2)/sqrt(x)", "1"},
        {"1/x-sqrt(1/x^2+1/x)", "-1/2"},
        {"sqrt(4/x^2+3/x)-2/x", "3/4"},
        {"sqrt(1/x^2+3/x)-sqrt(1/x^2+1/x)", "1"},
        {"0^x", "0"}
    };
    for (const auto &example : above) {
        Context context;
        CHECK(equal_value(evaluate(example.body, "0", context, LimitDirection::FromAbove),
                          expr(example.expected, context), context) == 0);
    }
    Context context;
    CHECK(equal_value(evaluate("sqrt(-x)", "0", context, LimitDirection::FromBelow), expr("0", context), context) == 0);
    CHECK(equal_value(evaluate("sqrt(x^2)/x", "0", context, LimitDirection::FromAbove), expr("1", context), context) == 0);
    CHECK(equal_value(evaluate("sqrt(x^2)/x", "0", context, LimitDirection::FromBelow), expr("-1", context), context) == 0);
    CHECK(equal_value(evaluate("abs(x)/x", "0", context, LimitDirection::FromAbove), expr("1", context), context) == 0);
    CHECK(equal_value(evaluate("abs(x)/x", "0", context, LimitDirection::FromBelow), expr("-1", context), context) == 0);
    CHECK(equal_value(evaluate("abs(x)", "0", context), expr("0", context), context) == 0);
    CHECK(equal_value(evaluate("1/x", "0", context, LimitDirection::FromAbove),
                      take(infinity(InfinitySign::Positive, context)), context) == 0);
    CHECK(equal_value(evaluate("1/x", "0", context, LimitDirection::FromBelow),
                      take(infinity(InfinitySign::Negative, context)), context) == 0);
    CHECK(equal_value(evaluate("1/x^2", "0", context), take(infinity(InfinitySign::Positive, context)), context) == 0);
    CHECK(equal_value(evaluate("ln(x)", "0", context, LimitDirection::FromAbove),
                      take(infinity(InfinitySign::Negative, context)), context) == 0);
    for (const auto *body : {"1/x", "abs(x)/x", "sqrt(x^2)/x",
                             "sqrt(1/x^2+3/x)-sqrt(1/x^2+1/x)"})
        CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(evaluate(body, "0", context)));
    return 0;
}

static int joint_limits() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context);
    const auto at_origin = [&](const char *source) {
        return take(calculus::joint_limit(expr(source, context), {x, y}, {zero, zero}, context));
    };
    const auto vanishing = at_origin("x*y^4/(2*x^4+3*y^4)");
    CHECK(vanishing && equal_value(*vanishing, zero, context) == 0);
    const auto translated = take(calculus::joint_limit(
        expr("(2*(x-1)^2+2*y^2+y^3)/((x-1)^2+y^2)", context),
        {x, y}, {expr("1", context), zero}, context));
    CHECK(translated && equal_value(*translated, expr("2", context), context) == 0);
    const auto paths = at_origin("sin(x)*sin(y)/(x^2+y^2)");
    CHECK(paths && std::holds_alternative<calculus::LimitDoesNotExist>(*paths));
    // Every line gives zero, but the parabola y = x^2 does not.
    const auto tangent = at_origin("x^2*y/(x^4+y^2)");
    CHECK(!tangent || std::holds_alternative<calculus::LimitDoesNotExist>(*tangent));
    return 0;
}

static int original_domains() {
    Context context;
    const auto zero = expr("0", context), x = expr("x", context);
    const auto hole = expr("x/x", context);
    const auto at_hole = substitute(hole, take(rule(x, zero, context)), context);
    CHECK(!at_hole && at_hole.error().code == ErrorCode::Domain);
    CHECK(equal_value(take(calculus::limit(request(hole, zero, context), context)), expr("1", context), context) == 0);
    for (const auto *body : {"sqrt(-x)", "ln(-x)", "x^x", "0*ln(-x)", "ln(-1)", "(-1)^(1/2)"}) {
        const auto direction = std::string_view(body) == "x^x" ? LimitDirection::FromBelow : LimitDirection::FromAbove;
        const auto result = calculus::limit(request(expr(body, context), zero, context, direction), context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    const auto zero_over_zero = parse("0/(x-x)", context);
    if (zero_over_zero) {
        const auto invalid = calculus::limit(request(zero_over_zero.value(), zero, context), context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    } else CHECK(zero_over_zero.error().code == ErrorCode::Domain);
    const auto declaration = take(symbolic_function("f", 1, context));
    const auto call = take(apply(declaration, {x}, context));
    CHECK(unresolved(request(call, zero, context), context) == 0);
    for (const auto *body : {"approximate(x,15)", "x+approximate(1,15)"})
        CHECK(unresolved(request(expr(body, context), zero, context), context) == 0);
    const auto constant = expr("approximate(1.25,15)", context);
    const auto constant_result = take(calculus::limit(request(constant, zero, context), context));
    const auto *constant_value = std::get_if<semantics::Result>(&constant_result);
    CHECK(constant_value && constant_value->kind() == ResultKind::Value);
    CHECK(take(numeric_equal(constant_value->expression(), constant, context)));
    CHECK(constant_value->expression().precision() == constant.precision());
    return 0;
}

static int complex_neighborhoods() {
    Context context;
    const auto domain = BindingDomain::Complex;
    CHECK(equal_value(evaluate("(x^2+1)/(x-complex(0,1))", "complex(0,1)", context, LimitDirection::Both, domain),
                      expr("complex(0,2)", context), context) == 0);
    CHECK(equal_value(evaluate("sin(x)/x", "0", context, LimitDirection::Both, domain), expr("1", context), context) == 0);
    CHECK(equal_value(evaluate("(exp(x)-1)/x", "0", context, LimitDirection::Both, domain), expr("1", context), context) == 0);
    CHECK(equal_value(evaluate("sqrt(x)", "0", context, LimitDirection::Both, domain), expr("0", context), context) == 0);
    CHECK(equal_value(evaluate("abs(x)", "complex(3,4)", context, LimitDirection::Both, domain), expr("5", context), context) == 0);
    CHECK(equal_value(evaluate("ln(x)", "1", context, LimitDirection::Both, domain), expr("0", context), context) == 0);
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(evaluate("1/x", "0", context, LimitDirection::Both, domain)));
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(evaluate("gamma(x)", "-2", context, LimitDirection::Both, domain)));
    for (const auto *body : {"abs(x)/x", "sqrt(x^2)/x"})
        CHECK(unresolved(request(expr(body, context), expr("0", context), context, LimitDirection::Both, domain), context) == 0);
    CHECK(unresolved(request(expr("ln(x)", context), expr("-1", context), context, LimitDirection::Both, domain), context) == 0);
    CHECK(unresolved(request(expr("sqrt(x)", context), expr("-1", context), context, LimitDirection::Both, domain), context) == 0);
    return 0;
}

static int parameters_and_scope() {
    Context setup;
    const auto a = expr("a", setup), x = expr("x", setup), zero = expr("0", setup);
    const auto input = expr("a*abs(x)/x", setup);
    const auto real = take(Assumptions::create({{a, Property::Real}}, setup));
    const auto nonzero = take(Assumptions::create({{a, Property::Real}, {a, Property::Nonzero}}, setup));
    const auto vanishes = take(Assumptions::create({{a, Property::Real}, {a, Property::Nonzero, false}}, setup));
    Context unknown({}, {}, real), distinct({}, {}, nonzero), equal({}, {}, vanishes);
    const auto node = request(input, zero, setup);
    CHECK(unresolved(node, unknown) == 0);
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(take(calculus::limit(node, distinct))));
    CHECK(equal_value(take(calculus::limit(node, equal)), zero, equal) == 0);

    const auto at_parameter = request(expr("x^2", setup), a, setup);
    const auto result = take(calculus::limit(at_parameter, unknown));
    const auto *value = std::get_if<semantics::Result>(&result);
    CHECK(value && value->kind() == ResultKind::Value);
    CHECK(take(semantics::equivalent(value->expression(), expr("a^2", unknown), unknown)).verdict() == Verdict::Proven);
    const auto variables = take(free_variables(value->expression(), unknown));
    CHECK(variables.size() == 1 && same_structure(variables[0], a));

    const auto point_is_outer_x = request(expr("x+1", setup), x, setup);
    const auto real_x = take(Assumptions::create({{x, Property::Real}}, setup));
    Context outer({}, {}, real_x);
    const auto captured = take(calculus::limit(point_is_outer_x, outer));
    const auto *captured_value = std::get_if<semantics::Result>(&captured);
    CHECK(captured_value && captured_value->kind() == ResultKind::Value);
    CHECK(take(semantics::equivalent(captured_value->expression(), expr("x+1", outer), outer)).verdict() == Verdict::Proven);

    const auto shadowed = take(Assumptions::create({{x, Property::Real}, {x, Property::Nonzero, false}}, setup));
    Context scoped({}, {}, shadowed);
    const auto local_sine = request(expr("sin(x)/x", setup), zero, setup);
    CHECK(equal_value(take(calculus::limit(local_sine, scoped)), expr("1", scoped), scoped) == 0);

    const auto b = expr("b", setup), c = expr("c", setup);
    const auto positive_parameters = take(Assumptions::create(
        {{a, Property::Positive}, {b, Property::Positive}, {c, Property::Positive}}, setup));
    Context positive({}, {}, positive_parameters);
    struct ParameterLimit { const char *body; const char *point; const char *expected; };
    for (const auto &sample : {
        ParameterLimit{"((a^x+b^x+c^x)/3)^(1/x)", "0", "exp((ln(a)+ln(b)+ln(c))/3)"},
        ParameterLimit{"((a^(2*x)+b^(3*x))/2)^(1/x)", "0", "exp(ln(a)+3*ln(b)/2)"},
        ParameterLimit{"(ln(x)-ln(a))/(x-a)", "a", "1/a"}}) {
        const auto answer = evaluate(sample.body, sample.point, positive);
        const auto *value = std::get_if<semantics::Result>(&answer);
        CHECK(value && value->kind() == ResultKind::Value && value->conditions().empty());
        CHECK(take(semantics::equivalent(value->expression(), expr(sample.expected, positive), positive)).verdict()
            == Verdict::Proven);
    }
    CHECK(equal_value(evaluate("(atan(2+x)-atan(2))/x", "0", setup), expr("1/5", setup), setup) == 0);
    CHECK(equal_value(evaluate("(atan(x)-x+x^3/3)/x^5", "0", setup), expr("1/5", setup), setup) == 0);
    return 0;
}

static int parameter_cancellation() {
    Context setup;
    const auto n = expr("n", setup), zero = expr("0", setup), two = expr("2", setup);
    const auto body = expr("(n*tan(x)-tan(n*x))/(sin(n*x)-n*sin(x))", setup);
    const auto node = request(body, zero, setup);
    const auto greater = take(relations::relation(RelationOp::Greater, n, two, setup));
    Context large({}, {}, take(Assumptions::create({{greater, Property::Truth}}, setup)));
    CHECK(equal_value(take(calculus::limit(node, large)), two, large) == 0);
    Context positive({}, {}, take(Assumptions::create({{expr("t", setup), Property::Positive}}, setup)));
    const auto shifted = take(substitute(node, take(rule(n, expr("2+t", setup), setup)), setup));
    CHECK(equal_value(take(calculus::limit(shifted, positive)), two, positive) == 0);
    CHECK(equal_value(evaluate("(atan(t*x)-t*x)/(sinh(t*x)-t*x)", "0", positive),
                      expr("-2", setup), positive) == 0);
    CHECK(equal_value(evaluate("(sin(t*x)-t*x+(t*x)^3/6)/(sinh(t*x)-t*x-(t*x)^3/6)", "0", positive),
                      expr("1", setup), positive) == 0);

    Context real({}, {}, take(Assumptions::create({{n, Property::Real}}, setup)));
    const auto answer = take(calculus::limit(node, real));
    const auto *value = std::get_if<semantics::Result>(&answer);
    CHECK(value && value->kind() == ResultKind::Conditional && !value->conditions().empty());
    CHECK(take(numeric_equal(value->expression(), two, setup)));
    for (const auto k : {-3, -1, 0, 1, 3}) {
        const auto number = take(integer(k, setup));
        const auto replacement = take(rule(n, number, setup));
        bool allowed = true;
        for (const auto &condition : value->conditions()) {
            const auto proof = take(semantics::query(take(semantics::substitute(condition, replacement, setup)), setup));
            CHECK(proof.conditions().empty() && proof.verdict() != Verdict::Undetermined);
            allowed &= proof.verdict() == Verdict::Proven;
        }
        CHECK(allowed == (k < -1 || k > 1));
        if (allowed) {
            CHECK(equal_value(take(calculus::limit(take(substitute(node, replacement, setup)), setup)),
                              two, setup) == 0);
        } else {
            const auto equality = take(relations::relation(RelationOp::Equal, n, number, setup));
            Context fixed({}, {}, take(Assumptions::create({{equality, Property::Truth}}, setup)));
            const auto invalid = calculus::limit(node, fixed);
            CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
            CHECK(equal_value(evaluate("((n^3-n)*x+3*x^3)/((n^3-n)*x+2*x^3)", "0", fixed),
                              expr("3/2", setup), fixed) == 0);
        }
    }
    const auto *pole = "(n*tan(x)-tan(n*x))/(x*(sin(n*x)-n*sin(x)))";
    CHECK(equal_value(evaluate(pole, "0", large, LimitDirection::FromAbove),
                      take(infinity(InfinitySign::Positive, setup)), large) == 0);
    CHECK(equal_value(evaluate(pole, "0", large, LimitDirection::FromBelow),
                      take(infinity(InfinitySign::Negative, setup)), large) == 0);
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(evaluate(pole, "0", large)));
    return 0;
}

static int execution_contracts() {
    Context setup;
    const auto node = request(expr("(sin(x)-x)/x^3", setup), expr("0", setup), setup);
    for (int policy = 0; policy < 5; ++policy) {
        Budget budget;
        if (policy == 0) budget.max_steps = 0;
        if (policy == 1) budget.max_output_nodes = 1;
        if (policy == 2) budget.max_depth = 1;
        if (policy == 3) budget.max_integer_bits = 1;
        if (policy == 4) budget.max_expansion_terms = 1;
        Context limited(budget);
        const auto result = calculus::limit(node, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = calculus::limit(node, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = calculus::limit(node, setup);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    Context reusable;
    CHECK(equal_value(take(calculus::limit(node, reusable)), expr("-1/6", reusable), reusable) == 0);
    const auto used = reusable.steps_used();
    CHECK(used != 0);
    CHECK(equal_value(take(calculus::limit(node, reusable)), expr("-1/6", reusable), reusable) == 0);
    CHECK(reusable.steps_used() > used);
    return 0;
}

static int lifetime() {
    std::optional<Expression> saved;
    std::optional<calculus::LimitResult> result;
    {
        Context context;
        saved = request(expr("(sin(x)-x)/x^3", context), expr("0", context), context);
        result = take(calculus::limit(*saved, context));
    }
    Context context;
    CHECK(equal_value(*result, expr("-1/6", context), context) == 0);
    CHECK(equal_value(take(calculus::limit(*saved, context)), expr("-1/6", context), context) == 0);
    return 0;
}

int unit_test_limit_finite(int, char **) {
    try {
        if (exact_examples() || one_sided_examples() || joint_limits() || original_domains() || complex_neighborhoods() ||
            parameters_and_scope() || parameter_cancellation() || execution_contracts() || lifetime()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "finite limit failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
