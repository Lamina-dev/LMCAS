#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using test::fails;

Expression expr(const char *source, Context &context) { return test::value(parse(source, context)); }
bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto result = test::value(semantics::equivalent(left, right, context));
    return result.verdict() == Verdict::Proven && result.conditions().empty();
}
bool contains(const std::vector<Expression> &values, const Expression &target) {
    for (const auto &value : values) if (same_structure(value, target)) return true;
    return false;
}

bool construction() {
    Context context;
    const auto t = expr("t", context), x = expr("x", context), one = expr("1", context);
    const auto body = expr("t^2+1", context);
    const auto value = test::value(primitive(body, {t, x, BindingDomain::Real}, context));
    CHECK(value.kind() == ExpressionKind::Primitive && value.child_count() == 2);
    CHECK(value.shape() && value.shape()->kind == ShapeKind::Scalar);
    CHECK(value.binding_scope() && value.binding_scope()->domain == BindingDomain::Real);
    CHECK(value.binding_scope()->body_child == 0);
    CHECK(same_structure(test::value(value.child(0)), body));
    CHECK(same_structure(test::value(value.child(1)), x));
    const auto complex_value = test::value(primitive(body, {t, x, BindingDomain::Complex}, context));
    CHECK(!same_structure(value, complex_value));
    CHECK(fails(primitive(body, {one, x, BindingDomain::Real}, context), ErrorCode::InvalidArgument));
    CHECK(fails(primitive(body, {t, x, BindingDomain::Integer}, context), ErrorCode::InvalidArgument));
    const auto vector_value = test::value(vector({one}, context));
    CHECK(fails(primitive(vector_value, {t, x, BindingDomain::Real}, context), ErrorCode::InvalidArgument));
    CHECK(fails(primitive(body, {t, vector_value, BindingDomain::Real}, context), ErrorCode::InvalidArgument));
    const auto imaginary = expr("complex(0,1)", context);
    CHECK(primitive(imaginary, {t, x, BindingDomain::Real}, context));
    auto moved = t;
    const auto retained = std::move(moved);
    CHECK(fails(primitive(body, {moved, x, BindingDomain::Real}, context), ErrorCode::InvalidArgument));
    CHECK(fails(primitive(moved, {retained, x, BindingDomain::Real}, context), ErrorCode::InvalidArgument));
    CHECK(fails(primitive(body, {retained, moved, BindingDomain::Real}, context), ErrorCode::InvalidArgument));
    return true;
}

bool roundtrips() {
    Context context;
    const auto t = expr("t", context), x = expr("x", context);
    const auto imported = test::value(import_binary64(0.1, context));
    const auto negative_zero = test::value(import_binary64(-0.0, context));
    const auto coefficient = test::value(complex(imported, negative_zero, context));
    const auto approximate_body = test::value(multiply(coefficient, t, context));
    for (const auto domain : {BindingDomain::Real, BindingDomain::Complex}) {
        for (const auto &body : {expr("t/3", context), approximate_body,
             test::value(approximate(expr("1.23456789", context), 3, context))}) {
            const auto original = test::value(primitive(body, {t, x, domain}, context));
            const auto decoded = test::value(decode(test::value(encode(original, context)), context));
            CHECK(same_structure(decoded, original));
            CHECK(structural_hash(decoded) == structural_hash(original));
            if (body.precision() == 0) {
                const auto parsed = test::value(parse(test::value(display(original, context)), context));
                CHECK(same_structure(parsed, original));
                CHECK(same_structure(test::value(parsed.child(0)), body));
            }
        }
    }
    const auto raw = expr("primitive(\"real\",t,(1+2),approximate((1000000+1),3))", context);
    CHECK(test::value(raw.child(1)).kind() == ExpressionKind::Add);
    const auto body = test::value(raw.child(0));
    CHECK(body.kind() == ExpressionKind::Approximate);
    CHECK(test::value(body.child(0)).kind() == ExpressionKind::Add);
    CHECK(same_structure(raw, test::value(parse(test::value(display(raw, context)), context))));
    CHECK(same_structure(raw, test::value(decode(test::value(encode(raw, context)), context))));
    const auto nested = test::value(primitive(raw, {x, t, BindingDomain::Complex}, context));
    CHECK(same_structure(nested, test::value(parse(test::value(display(nested, context)), context))));
    CHECK(same_structure(nested, test::value(decode(test::value(encode(nested, context)), context))));
    CHECK(!parse("primitive(\"integer\",t,x,t)", context));
    CHECK(!parse("primitive(\"real\",1,x,t)", context));
    return true;
}

bool substitution() {
    Context context;
    const auto t = expr("t", context), x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto pair = test::value(symbolic_function("pair", 2, context));
    const auto body = test::value(apply(pair, {t, y}, context));
    const auto original = test::value(primitive(body, {t, t, BindingDomain::Real}, context));
    const auto free = test::value(free_variables(original, context));
    CHECK(free.size() == 2 && contains(free, y) && contains(free, t));
    const auto point_only = test::value(substitute(original, test::value(rule(t, one, context)), context));
    CHECK(same_structure(test::value(point_only.child(0)), body));
    CHECK(same_structure(test::value(point_only.child(1)), one));
    const auto captured = test::value(substitute(original, test::value(rule(y, t, context)), context));
    const auto local = test::value(symbol(captured.binding_scope()->variable, context));
    CHECK(!same_structure(local, t));
    CHECK(same_structure(test::value(test::value(captured.child(0)).child(0)), local));
    CHECK(same_structure(test::value(test::value(captured.child(0)).child(1)), t));
    CHECK(same_structure(test::value(captured.child(1)), t));
    const auto captured_free = test::value(free_variables(captured, context));
    CHECK(captured_free.size() == 1 && same_structure(captured_free[0], t));

    const auto occupied_body = test::value(apply(pair, {body, local}, context));
    const auto occupied = test::value(primitive(occupied_body, {t, t, BindingDomain::Real}, context));
    const auto changed = test::value(substitute(occupied, test::value(rule(y, t, context)), context));
    const auto changed_local = test::value(symbol(changed.binding_scope()->variable, context));
    CHECK(!same_structure(changed_local, t) && !same_structure(changed_local, local));
    const auto changed_free = test::value(free_variables(changed, context));
    CHECK(changed_free.size() == 2 && contains(changed_free, t) && contains(changed_free, local));

    const auto inner = test::value(primitive(body, {t, t, BindingDomain::Real}, context));
    const auto nested = test::value(primitive(test::value(apply(pair, {t, inner}, context)), {t, x, BindingDomain::Real}, context));
    const auto nested_changed = test::value(substitute(nested, test::value(rule(y, t, context)), context));
    const auto outer_local = test::value(symbol(nested_changed.binding_scope()->variable, context));
    const auto inner_changed = test::value(test::value(nested_changed.child(0)).child(1));
    const auto inner_local = test::value(symbol(inner_changed.binding_scope()->variable, context));
    CHECK(!same_structure(outer_local, t) && !same_structure(inner_local, t));
    CHECK(!same_structure(outer_local, inner_local));
    CHECK(same_structure(test::value(inner_changed.child(1)), outer_local));
    const auto nested_free = test::value(free_variables(nested_changed, context));
    CHECK(nested_free.size() == 2 && contains(nested_free, t) && contains(nested_free, x));
    const auto closed = test::value(primitive(t, {t, zero, BindingDomain::Real}, context));
    CHECK(test::value(free_variables(closed, context)).empty());
    CHECK(same_structure(test::value(substitute(closed, test::value(rule(t, x, context)), context)), closed));
    return true;
}

bool derivatives() {
    Context setup;
    const auto x = expr("x", setup), t = expr("t", setup), a = expr("a", setup);
    Context context({}, {}, test::value(Assumptions::create({{x, Property::Real}}, setup)));
    const auto input = test::value(primitive(expr("t^2+1", context), {t, x, BindingDomain::Real}, context));
    const auto identity = test::value(calculus::differentiate(input, x, context));
    CHECK(identity.kind() == ResultKind::Value && identity.conditions().empty());
    CHECK(equal(identity.expression(), expr("x^2+1", context), context));
    const auto chain = test::value(primitive(expr("t^2+1", context),
        {t, expr("x^2+1", context), BindingDomain::Real}, context));
    const auto chain_result = test::value(calculus::differentiate(chain, x, context));
    CHECK(chain_result.kind() == ResultKind::Value);
    CHECK(equal(chain_result.expression(), expr("2*x*((x^2+1)^2+1)", context), context));
    const auto at_two = test::value(calculus::differentiate(test::value(derivative(input,
        {x, expr("2", context), BindingDomain::Real}, context)), context));
    CHECK(at_two.kind() == ResultKind::Value && equal(at_two.expression(), expr("5", context), context));
    const auto shared_name = test::value(primitive(expr("x^2+1", context), {x, x, BindingDomain::Real}, context));
    CHECK(equal(test::value(calculus::differentiate(shared_name, x, context)).expression(),
        expr("x^2+1", context), context));
    const auto imaginary = expr("complex(0,1)", context);
    const auto complex_constant = test::value(primitive(imaginary, {t, x, BindingDomain::Real}, context));
    const auto constant_result = test::value(calculus::differentiate(complex_constant, x, context));
    CHECK(constant_result.kind() == ResultKind::Value && equal(constant_result.expression(), imaginary, context));
    const auto absolute = test::value(primitive(expr("abs(t)", context), {t, x, BindingDomain::Real}, context));
    const auto at_zero = test::value(calculus::differentiate(test::value(derivative(absolute,
        {x, expr("0", context), BindingDomain::Real}, context)), context));
    CHECK(at_zero.kind() == ResultKind::Value && equal(at_zero.expression(), expr("0", context), context));
    const auto parameter = test::value(primitive(test::value(multiply(a, t, context)), {t, x, BindingDomain::Real}, context));
    const auto parameter_result = test::value(calculus::differentiate(parameter, x, context));
    CHECK(parameter_result.kind() == ResultKind::Value);
    CHECK(equal(parameter_result.expression(), test::value(multiply(a, x, context)), context));
    const auto family = test::value(calculus::differentiate(parameter, a, context));
    CHECK(family.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(test::value(family.expression().child(0)), parameter));
    const auto coupled = test::value(primitive(expr("t*x", context), {t, x, BindingDomain::Real}, context));
    CHECK(test::value(calculus::differentiate(coupled, x, context)).kind() == ResultKind::Unevaluated);
    return true;
}

bool local_domains() {
    Context context;
    const auto x = expr("x", context), t = expr("t", context), zero = expr("0", context);
    const auto one = expr("1", context);
    const auto analytic = test::value(primitive(expr("exp(t)+t^2", context), {t, x, BindingDomain::Complex}, context));
    const auto analytic_result = test::value(calculus::differentiate(analytic, x, context));
    CHECK(analytic_result.kind() == ResultKind::Value);
    CHECK(equal(analytic_result.expression(), expr("exp(x)+x^2", context), context));
    for (const auto *body : {"abs(t)", "conjugate(t)"}) {
        const auto original = test::value(primitive(expr(body, context), {t, x, BindingDomain::Complex}, context));
        const auto result = test::value(calculus::differentiate(test::value(derivative(original,
            {x, one, BindingDomain::Complex}, context)), context));
        CHECK(result.kind() == ResultKind::Unevaluated);
        CHECK(same_structure(test::value(result.expression().child(0)), original));
    }
    for (const auto *body : {"sign(t)", "floor(t)", "abs(t)/t"}) {
        const auto original = test::value(primitive(expr(body, context), {t, x, BindingDomain::Real}, context));
        const auto result = test::value(calculus::differentiate(test::value(derivative(original,
            {x, zero, BindingDomain::Real}, context)), context));
        CHECK(result.kind() == ResultKind::Unevaluated);
    }
    const auto logarithm = test::value(primitive(expr("ln(t)", context), {t, x, BindingDomain::Complex}, context));
    const auto interior = test::value(calculus::differentiate(test::value(derivative(logarithm,
        {x, one, BindingDomain::Complex}, context)), context));
    CHECK(interior.kind() == ResultKind::Value && equal(interior.expression(), zero, context));
    const auto cut = test::value(calculus::differentiate(test::value(derivative(logarithm,
        {x, expr("-1", context), BindingDomain::Complex}, context)), context));
    CHECK(cut.kind() == ResultKind::Unevaluated);
    const auto invalid_point = test::value(primitive(t, {t, expr("complex(0,1)", context), BindingDomain::Real}, context));
    CHECK(test::value(semantics::query(invalid_point, Property::Defined, context)).verdict() == Verdict::Disproven);
    const auto unknown = test::value(primitive(test::value(apply(test::value(symbolic_function("f", 1, context)), {t}, context)),
        {t, one, BindingDomain::Real}, context));
    CHECK(test::value(semantics::query(unknown, Property::Defined, context)).verdict() == Verdict::Undetermined);
    const auto unknown_argument = test::value(substitute(unknown, test::value(rule(one, x, context)), context));
    const auto unknown_result = test::value(calculus::differentiate(test::value(derivative(unknown_argument,
        {x, one, BindingDomain::Real}, context)), context));
    CHECK(unknown_result.kind() == ResultKind::Unevaluated);
    return true;
}

bool nested_derivatives() {
    Context setup;
    const auto x = expr("x", setup), t = expr("t", setup), a = expr("a", setup);
    Context context({}, {}, test::value(Assumptions::create({{x, Property::Real}}, setup)));
    const auto zero = expr("0", context), one = expr("1", context);
    for (const auto domain : {BindingDomain::Real, BindingDomain::Complex}) {
        const auto inner = test::value(primitive(expr("x^2", context), {x, x, domain}, context));
        const auto outer = test::value(primitive(inner, {x, x, domain}, context));
        const auto result = test::value(calculus::differentiate(test::value(derivative(outer,
            {x, x, domain}, context)), context));
        CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
        CHECK(same_structure(result.expression(), inner));
        const auto deeper = test::value(primitive(outer, {x, x, domain}, context));
        const auto deeper_result = test::value(calculus::differentiate(test::value(derivative(deeper,
            {x, x, domain}, context)), context));
        CHECK(deeper_result.kind() == ResultKind::Value);
        CHECK(same_structure(deeper_result.expression(), outer));

        const auto pole = test::value(primitive(expr("1/t", context), {t, x, domain}, context));
        const auto nested_pole = test::value(primitive(pole, {x, x, domain}, context));
        const auto regular = test::value(calculus::differentiate(test::value(derivative(nested_pole,
            {x, one, domain}, context)), context));
        CHECK(regular.kind() == ResultKind::Value);
        CHECK(same_structure(regular.expression(),
            test::value(primitive(expr("1/t", context), {t, one, domain}, context))));
        const auto singular = test::value(calculus::differentiate(test::value(derivative(nested_pole,
            {x, zero, domain}, context)), context));
        CHECK(singular.kind() == ResultKind::Unevaluated);
        CHECK(same_structure(test::value(singular.expression().child(0)), nested_pole));

        for (const auto *source : {"t*x", "t*sign(x)"}) {
            const auto family = test::value(primitive(expr(source, context), {t, x, domain}, context));
            const auto nested_family = test::value(primitive(family, {x, x, domain}, context));
            const auto unresolved = test::value(calculus::differentiate(test::value(derivative(nested_family,
                {x, one, domain}, context)), context));
            CHECK(unresolved.kind() == ResultKind::Unevaluated);
            CHECK(same_structure(test::value(unresolved.expression().child(0)), nested_family));
        }
        const auto parameter = test::value(primitive(expr("a*t", context), {t, x, domain}, context));
        const auto nested_parameter = test::value(primitive(parameter, {x, x, domain}, context));
        const auto parameter_result = test::value(calculus::differentiate(test::value(derivative(nested_parameter,
            {x, x, domain}, context)), context));
        CHECK(parameter_result.kind() == ResultKind::Value);
        CHECK(same_structure(parameter_result.expression(), parameter));
        CHECK(test::value(calculus::differentiate(nested_parameter, a, context)).kind() == ResultKind::Unevaluated);
    }
    for (const auto *source : {"sign(t)", "floor(t)", "abs(t)/t"}) {
        const auto inner = test::value(primitive(expr(source, context), {t, x, BindingDomain::Real}, context));
        const auto outer = test::value(primitive(inner, {x, x, BindingDomain::Real}, context));
        CHECK(test::value(calculus::differentiate(test::value(derivative(outer,
            {x, zero, BindingDomain::Real}, context)), context)).kind() == ResultKind::Unevaluated);
    }
    const auto absolute = test::value(primitive(expr("abs(t)", context), {t, x, BindingDomain::Real}, context));
    const auto nested_absolute = test::value(primitive(absolute, {x, x, BindingDomain::Real}, context));
    const auto at_zero = test::value(calculus::differentiate(test::value(derivative(nested_absolute,
        {x, zero, BindingDomain::Real}, context)), context));
    CHECK(at_zero.kind() == ResultKind::Value);
    CHECK(same_structure(at_zero.expression(),
        test::value(primitive(expr("abs(t)", context), {t, zero, BindingDomain::Real}, context))));
    for (const auto *source : {"abs(t)", "conjugate(t)"}) {
        const auto inner = test::value(primitive(expr(source, context), {t, x, BindingDomain::Complex}, context));
        const auto outer = test::value(primitive(inner, {x, x, BindingDomain::Complex}, context));
        CHECK(test::value(calculus::differentiate(test::value(derivative(outer,
            {x, one, BindingDomain::Complex}, context)), context)).kind() == ResultKind::Unevaluated);
    }
    const auto real_inner = test::value(primitive(t, {t, x, BindingDomain::Real}, context));
    const auto complex_outer = test::value(primitive(real_inner, {x, x, BindingDomain::Complex}, context));
    CHECK(test::value(calculus::differentiate(test::value(derivative(complex_outer,
        {x, one, BindingDomain::Complex}, context)), context)).kind() == ResultKind::Unevaluated);
    const auto logarithm = test::value(primitive(expr("ln(t)", context), {t, x, BindingDomain::Complex}, context));
    const auto nested_logarithm = test::value(primitive(logarithm, {x, x, BindingDomain::Complex}, context));
    CHECK(test::value(calculus::differentiate(test::value(derivative(nested_logarithm,
        {x, one, BindingDomain::Complex}, context)), context)).kind() == ResultKind::Value);
    CHECK(test::value(calculus::differentiate(test::value(derivative(nested_logarithm,
        {x, expr("-1", context), BindingDomain::Complex}, context)), context)).kind() == ResultKind::Unevaluated);
    const auto approximate = test::value(primitive(test::value(multiply(test::value(import_binary64(0.1, context)), t, context)),
        {t, x, BindingDomain::Real}, context));
    const auto nested_approximate = test::value(primitive(approximate, {x, x, BindingDomain::Real}, context));
    const auto held = test::value(calculus::differentiate(nested_approximate, x, context));
    CHECK(held.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(test::value(held.expression().child(0)), nested_approximate));
    Budget budget;
    budget.max_depth = 1;
    Context shallow(budget);
    CHECK(fails(calculus::differentiate(nested_absolute, x, shallow), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(calculus::differentiate(nested_absolute, x, cancelled), ErrorCode::Cancelled));
    return true;
}

bool smooth_absolute_products() {
    Context setup;
    const auto x = expr("x", setup);
    Context context({}, {}, test::value(Assumptions::create({{x, Property::Real}}, setup)));
    const char *inputs[] = {"(x+1/2)*abs(2*x+1)/2", "x^2*abs(x)",
        "(3*x-2)*abs(6*x-4)", "(1-2*x)*abs(6*x-3)", "x^3*abs(x)"};
    const char *outputs[] = {"abs(2*x+1)", "3*x*abs(x)",
        "6*abs(6*x-4)", "-4*abs(6*x-3)", "4*x^2*abs(x)"};
    for (std::size_t i = 0; i < sizeof(inputs) / sizeof(*inputs); ++i) {
        const auto input = expr(inputs[i], context), output = expr(outputs[i], context);
        const auto result = test::value(calculus::differentiate(input, x, context));
        if (result.kind() != ResultKind::Value || !result.conditions().empty())
            std::fprintf(stderr, "unresolved smooth product: %s\n", inputs[i]);
        CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
        CHECK(equal(result.expression(), output, context));
        for (const auto *source : {"-2", "-1/2", "0", "1/2", "2/3", "2"}) {
            const auto point = expr(source, context);
            const auto local = test::value(calculus::differentiate(test::value(derivative(input,
                {x, point, BindingDomain::Real}, context)), context));
            CHECK(local.kind() == ResultKind::Value && local.conditions().empty());
            CHECK(equal(local.expression(),
                test::value(substitute(output, test::value(rule(x, point, context)), context)), context));
        }
    }
    const auto complex_path = test::value(derivative(expr("abs(sqrt(x-complex(0,1)))", context),
        {x, expr("1", context), BindingDomain::Real}, context));
    const auto complex_result = test::value(calculus::differentiate(complex_path, context));
    CHECK(complex_result.kind() == ResultKind::Value);
    const auto actual = test::value(approximate(complex_result.expression(), 30, context));
    const auto expected = test::value(approximate(expr("1/(2*2^(3/4))", context), 30, context));
    const auto error = test::value(apply(Function::Abs, test::value(subtract(actual, expected, context)), context));
    CHECK(test::value(numeric_compare(error, expr("1e-25", context), context)) < 0);
    const char *logarithms[] = {"ln(abs(x-1))", "ln(abs(x+complex(0,1)))"};
    const char *logarithmic_slopes[] = {"1", "2/5"};
    for (std::size_t i = 0; i < 2; ++i) {
        const auto task = test::value(derivative(expr(logarithms[i], context),
            {x, expr("2", context), BindingDomain::Real}, context));
        const auto answer = test::value(calculus::differentiate(task, context));
        CHECK(answer.kind() == ResultKind::Value && answer.conditions().empty());
        CHECK(equal(answer.expression(), expr(logarithmic_slopes[i], context), context));
    }
    CHECK(fails(calculus::differentiate(test::value(derivative(expr(logarithms[0], context),
        {x, expr("1", context), BindingDomain::Real}, context)), context), ErrorCode::Domain));
    const auto shifted = expr("(x+1)*abs(2*x+1)", context);
    CHECK(test::value(calculus::differentiate(shifted, x, context)).kind() == ResultKind::Unevaluated);
    CHECK(fails(calculus::differentiate(test::value(derivative(shifted,
        {x, expr("-1/2", context), BindingDomain::Real}, context)), context), ErrorCode::Domain));
    const auto nonsmooth = expr("x*floor(x)*abs(x)", context);
    CHECK(test::value(calculus::differentiate(nonsmooth, x, context)).kind() == ResultKind::Unevaluated);
    CHECK(test::value(calculus::differentiate(test::value(derivative(nonsmooth,
        {x, expr("1", context), BindingDomain::Real}, context)), context)).kind() == ResultKind::Unevaluated);
    const auto absolute = expr("abs(x)", context);
    CHECK(test::value(calculus::differentiate(absolute, x, context)).kind() == ResultKind::Unevaluated);
    CHECK(fails(calculus::differentiate(test::value(derivative(absolute,
        {x, expr("0", context), BindingDomain::Real}, context)), context), ErrorCode::Domain));
    return true;
}

bool assumptions_and_approximation() {
    Context setup;
    const auto t = expr("t", setup), x = expr("x", setup), two = expr("2", setup);
    const auto assumptions = test::value(Assumptions::create({{t, Property::Nonzero, false}}, setup));
    Context context({}, {}, assumptions);
    const auto graph = expr("primitive(\"real\",t,x,t/t)", context);
    const auto result = test::value(calculus::differentiate(test::value(derivative(graph,
        {x, two, BindingDomain::Real}, context)), context));
    CHECK(result.kind() == ResultKind::Value && equal(result.expression(), expr("1", context), context));
    CHECK(context.assumptions() == assumptions.get());
    CHECK(same_structure(test::value(semantics::simplify(graph, context)).expression(), graph));
    CHECK(test::value(semantics::query(graph, Property::Defined, context)).verdict() == Verdict::Undetermined);
    const auto imported = test::value(import_binary64(0.1, context));
    const auto body = test::value(multiply(imported, t, context));
    const auto unresolved = test::value(primitive(body, {t, x, BindingDomain::Real}, context));
    const auto rounded = test::value(approximate(unresolved, 3, context));
    CHECK(rounded.kind() == ExpressionKind::Approximate && rounded.precision() == 3);
    CHECK(same_structure(test::value(rounded.child(0)), unresolved));
    CHECK(same_structure(test::value(test::value(rounded.child(0)).child(0)), body));
    CHECK(same_structure(test::value(test::value(rounded.child(0)).child(1)), x));
    const auto differentiated = test::value(calculus::differentiate(test::value(derivative(unresolved,
        {x, two, BindingDomain::Real}, context)), context));
    CHECK(differentiated.kind() == ResultKind::Unevaluated);
    return true;
}

bool resources() {
    Context setup;
    const auto t = expr("t", setup), x = expr("x", setup);
    const auto original = test::value(primitive(t, {t, x, BindingDomain::Real}, setup));
    Budget budget;
    budget.max_output_nodes = 3;
    Context small(budget);
    CHECK(fails(primitive(t, {t, x, BindingDomain::Real}, small), ErrorCode::ResourceLimit));
    CHECK(fails(decode(test::value(encode(original, setup)), small), ErrorCode::ResourceLimit));
    CHECK(fails(substitute(original, test::value(rule(x, t, setup)), small), ErrorCode::ResourceLimit));
    CHECK(integer(1, small));
    budget.max_output_nodes = 4;
    Context wrapping(budget);
    CHECK(fails(approximate(original, 3, wrapping), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_depth = 1;
    Context shallow(budget);
    CHECK(fails(primitive(t, {t, x, BindingDomain::Real}, shallow), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(primitive(t, {t, x, BindingDomain::Real}, cancelled), ErrorCode::Cancelled));
    return true;
}
bool explicit_legacy_primitive_contract() {
    Context base;
    const auto x = expr("x", base), y = expr("y", base), one = expr("1", base);
    const auto body = expr("x+y", base);
    const auto facts = test::value(Assumptions::create({{x, Property::Real}, {y, Property::Real}}, base));
    Context context({}, {}, facts);
    // Legacy indefinite inputs supply body and coordinate; migration must
    // separately select the domain and retain the outer result coordinate.
    for (const auto domain : {BindingDomain::Real, BindingDomain::Complex}) {
        const auto migrated = test::value(primitive(body, {x, x, domain}, context));
        const auto free = test::value(free_variables(migrated, context));
        CHECK(free.size() == 2 && contains(free, x) && contains(free, y));
        CHECK(same_structure(test::value(migrated.child(0)), body));
        CHECK(same_structure(test::value(migrated.child(1)), x));
        const auto restored = test::value(decode(test::value(encode(migrated, context)), context));
        CHECK(same_structure(restored, migrated));
        CHECK(restored.kind() == ExpressionKind::Primitive && restored.binding_scope()->domain == domain);
        CHECK(same_structure(test::value(parse(test::value(display(restored, context)), context)), migrated));
        const auto derivative = test::value(calculus::differentiate(
            test::value(lmcas::derivative(restored, {x, x, domain}, context)), context));
        CHECK(derivative.kind() == ResultKind::Value && equal(derivative.expression(), body, context));

        const auto evaluated = test::value(substitute(restored, test::value(rule(x, one, context)), context));
        CHECK(same_structure(test::value(evaluated.child(0)), body));
        CHECK(same_structure(test::value(evaluated.child(1)), one));
        const auto evaluated_free = test::value(free_variables(evaluated, context));
        CHECK(evaluated_free.size() == 1 && same_structure(evaluated_free[0], y));
        const auto captured = test::value(substitute(restored, test::value(rule(y, x, context)), context));
        CHECK(captured.binding_scope()->variable != x.symbol_name());
        CHECK(same_structure(test::value(captured.child(1)), x));
        const auto captured_free = test::value(free_variables(captured, context));
        CHECK(captured_free.size() == 1 && same_structure(captured_free[0], x));
        const auto captured_request = test::value(lmcas::derivative(captured, {x, x, domain}, context));
        const auto captured_derivative = test::value(calculus::differentiate(captured_request, context));
        CHECK(captured_derivative.kind() == ResultKind::Unevaluated);
        CHECK(captured_derivative.conditions().empty());
        CHECK(same_structure(captured_derivative.expression(), captured_request));
        CHECK(same_structure(test::value(captured_derivative.expression().child(0)), captured));
        CHECK(same_structure(test::value(captured_derivative.expression().child(1)), x));
        CHECK(same_structure(test::value(decode(test::value(encode(captured, context)), context)), captured));

        const auto nested = test::value(primitive(restored, {x, y, domain}, context));
        const auto nested_free = test::value(free_variables(nested, context));
        CHECK(nested_free.size() == 1 && same_structure(nested_free[0], y));
        const auto nested_changed = test::value(substitute(nested, test::value(rule(y, x, context)), context));
        const auto nested_local = test::value(symbol(nested_changed.binding_scope()->variable, context));
        const auto inner = test::value(nested_changed.child(0));
        CHECK(same_structure(test::value(inner.child(1)), nested_local));
        CHECK(inner.binding_scope()->variable != x.symbol_name());
        const auto nested_changed_free = test::value(free_variables(nested_changed, context));
        CHECK(nested_changed_free.size() == 1 && same_structure(nested_changed_free[0], x));
    }
    const auto real = test::value(primitive(body, {x, x, BindingDomain::Real}, context));
    const auto complex = test::value(primitive(body, {x, x, BindingDomain::Complex}, context));
    CHECK(!same_structure(real, complex));
    CHECK(test::value(encode(real, context)) != test::value(encode(complex, context)));
    return true;
}

bool piecewise_primitive_contacts() {
    Context setup;
    const auto x = expr("x", setup);
    Context context({}, {}, test::value(Assumptions::create({{x, Property::Real}}, setup)));
    const auto one = expr("1", context);
    for (const char *text : {
            "piecewise(0,relation(\"lt\",x,1),x-1)",
            "piecewise(0,relation(\"gt\",x,1),1-x)",
            "piecewise(0,relation(\"lt\",2*x,2),3*(x-1))",
            "piecewise(1-x,relation(\"lt\",x,1),x-1)"}) {
        const auto source = expr(text, context);
        const auto request = test::value(primitive(source, {x, x, BindingDomain::Real}, context));
        const auto answer = test::value(calculus::antiderivative(request, context));
        CHECK(answer.kind() != ResultKind::Unevaluated);
        const auto derivative = test::value(calculus::differentiate(
            test::value(lmcas::derivative(answer.expression(), {x, one, BindingDomain::Real}, context)), context));
        CHECK(derivative.kind() != ResultKind::Unevaluated);
        CHECK(equal(derivative.expression(), expr("0", context), context));
        for (const auto &condition : answer.conditions()) {
            const auto proof = test::value(semantics::query(test::value(semantics::substitute(
                condition, test::value(rule(x, one, context)), context)), context));
            CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        }
    }
    const auto hole = expr("piecewise((x-1)/(x-1),relation(\"lt\",x,1),2*(x-1)/(x-1))", context);
    const auto request = test::value(primitive(hole, {x, x, BindingDomain::Real}, context));
    const auto answer = test::value(calculus::antiderivative(request, context));
    CHECK(answer.kind() != ResultKind::Unevaluated);
    for (const char *point : {"0", "2"}) {
        const auto replacement = test::value(rule(x, expr(point, context), context));
        const auto derivative = test::value(calculus::differentiate(test::value(lmcas::derivative(
            answer.expression(), {x, expr(point, context), BindingDomain::Real}, context)), context));
        CHECK(derivative.kind() != ResultKind::Unevaluated);
        CHECK(equal(derivative.expression(), expr(point[0] == '0' ? "1" : "2", context), context));
        for (const auto &condition : answer.conditions()) {
            const auto proof = test::value(semantics::query(
                test::value(semantics::substitute(condition, replacement, context)), context));
            CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        }
    }
    bool excluded = false;
    for (const auto &condition : answer.conditions()) {
        const auto proof = test::value(semantics::query(test::value(semantics::substitute(
            condition, test::value(rule(x, one, context)), context)), context));
        excluded |= proof.verdict() == Verdict::Disproven;
    }
    CHECK(excluded);
    CHECK(fails(calculus::antiderivative(test::value(primitive(
        hole, {x, one, BindingDomain::Real}, context)), context), ErrorCode::Domain));
    const auto pole = expr("piecewise(1/(x-1),relation(\"lt\",x,1),1/(x-1))", context);
    CHECK(fails(calculus::antiderivative(test::value(primitive(
        pole, {x, one, BindingDomain::Real}, context)), context), ErrorCode::Domain));
    return true;
}

bool piecewise_primitive_prefix() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context);
    const auto source = expr(
        "piecewise(1,relation(\"gt\",a,0),0,relation(\"gt\",a,0),1)", context);
    const auto answer = test::value(calculus::antiderivative(source, x, context));
    CHECK(answer.kind() == ResultKind::Conditional);
    CHECK(answer.conditions().size() == 1);
    const auto &condition = answer.conditions().front();
    CHECK(condition.property == Property::Real && condition.truth && !condition.scope);
    CHECK(same_structure(condition.subject, x));
    for (const char *point : {"-1", "0", "1"}) {
        const auto specialized = test::value(semantics::simplify(test::value(substitute(
            answer.expression(), test::value(rule(a, expr(point, context), context)), context)), context));
        CHECK(equal(specialized.expression(), x, context));
    }
    const auto unknown = expr(
        "piecewise(1,relation(\"gt\",a,0),sin(x^3),relation(\"lt\",a,0),1)", context);
    const auto partial = test::value(calculus::antiderivative(unknown, x, context));
    CHECK(partial.kind() == ResultKind::Unevaluated);
    const auto selected = test::value(semantics::simplify(test::value(substitute(
        partial.expression(), test::value(rule(a, expr("-1", context), context)), context)), context));
    const auto retained = test::value(calculus::evaluate_real(selected.expression(), context));
    CHECK(retained.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(retained.expression(), test::value(primitive(
        expr("sin(x^3)", context), {x, x, BindingDomain::Real}, context))));
    const auto uncovered = expr("piecewise(1,relation(\"gt\",a,0))", context);
    const auto local = test::value(calculus::antiderivative(uncovered, x, context));
    CHECK(local.kind() == ResultKind::Conditional);
    CHECK(fails(substitute(local.expression(),
        test::value(rule(a, expr("-1", context), context)), context), ErrorCode::Domain));
    return true;
}

} // namespace

int regression_test_primitive_graph(int, char **) {
    return construction() && roundtrips() && substitution() && derivatives() && local_domains() &&
        nested_derivatives() && smooth_absolute_products() && assumptions_and_approximation() &&
        resources() && explicit_legacy_primitive_contract() && piecewise_primitive_contacts() &&
        piecewise_primitive_prefix() ? 0 : 1;
}
