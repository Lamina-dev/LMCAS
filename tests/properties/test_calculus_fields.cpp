#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <initializer_list>
#include <limits>
#include <thread>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/equivalence.hpp"

using namespace lmcas;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using test::equal;
using test::expr;
using test::take;

static Expression field(std::initializer_list<const char *> components, Context &context) {
    std::vector<Expression> values;
    for (const auto *component : components) values.push_back(expr(component, context));
    return take(vector(std::move(values), context));
}


static std::size_t occurrences(const Expression &value) {
    std::size_t count = 1;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        count += occurrences(take(value.child(i)));
    return count;
}

static Expression at(Expression value, const std::vector<Rule> &point, Context &context) {
    return take(semantics::simplify(take(substitute(std::move(value), point, context)), context)).expression();
}

static bool holds(const Condition &condition, const std::vector<Rule> &point, Context &context) {
    const auto proof = take(semantics::query(at(condition.subject, point, context), condition.property, context));
    return proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven);
}

static int matrices() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const auto functions = field({"x+y", "x*y", "x^2"}, context);
    const auto jacobian = take(calculus::jacobian(functions, {x, y}, context));
    CHECK(jacobian.kind() == ResultKind::Value && jacobian.conditions().empty());
    CHECK((jacobian.expression().shape() == Shape{ShapeKind::Matrix, 3, 2}));
    const char *expected[] = {"1", "1", "y", "x", "2*x", "0"};
    const std::vector<Rule> point{take(rule(x, expr("3", context), context)),
        take(rule(y, expr("5", context), context)), take(rule(z, expr("7", context), context))};
    const char *values[] = {"1", "1", "5", "3", "6", "0"};
    for (std::size_t i = 0; i < 6; ++i) {
        const auto entry = take(jacobian.expression().child(i));
        CHECK(equal(entry, expr(expected[i], context), context));
        CHECK(take(numeric_equal(at(entry, point, context), expr(values[i], context), context)));
    }
    const auto wide = take(calculus::jacobian(field({"x+2*y+3*z"}, context), {z, x, y, x}, context));
    CHECK((wide.expression().shape() == Shape{ShapeKind::Matrix, 1, 4}));
    const char *wide_expected[] = {"3", "1", "2", "1"};
    for (std::size_t i = 0; i < 4; ++i)
        CHECK(equal(take(wide.expression().child(i)), expr(wide_expected[i], context), context));

    const auto quadratic = take(calculus::hessian(expr("x^2+2*x*y+3*y^2", context), {x, y}, context));
    CHECK((quadratic.expression().shape() == Shape{ShapeKind::Matrix, 2, 2}));
    const char *quadratic_expected[] = {"2", "2", "2", "6"};
    for (std::size_t i = 0; i < 4; ++i)
        CHECK(equal(take(quadratic.expression().child(i)), expr(quadratic_expected[i], context), context));
    const auto mixed = take(calculus::hessian(expr("x*y*z", context), {x, y, z}, context));
    CHECK(mixed.kind() == ResultKind::Value && mixed.conditions().empty());
    CHECK((mixed.expression().shape() == Shape{ShapeKind::Matrix, 3, 3}));
    const char *mixed_expected[] = {"0", "z", "y", "z", "0", "x", "y", "x", "0"};
    const char *mixed_values[] = {"0", "7", "5", "7", "0", "3", "5", "3", "0"};
    for (std::size_t i = 0; i < 9; ++i) {
        const auto entry = take(mixed.expression().child(i));
        CHECK(equal(entry, expr(mixed_expected[i], context), context));
        CHECK(take(numeric_equal(at(entry, point, context), expr(mixed_values[i], context), context)));
    }
    const auto repeated = take(calculus::hessian(expr("x^2*y", context), {y, x, x}, context));
    const char *repeated_expected[] = {"0", "2*x", "2*x", "2*x", "2*y", "2*y", "2*x", "2*y", "2*y"};
    for (std::size_t i = 0; i < 9; ++i)
        CHECK(equal(take(repeated.expression().child(i)), expr(repeated_expected[i], context), context));
    return 0;
}

static int repeated_partials() {
    Context setup;
    const auto x = expr("x", setup), y = expr("y", setup);
    const auto facts = take(Assumptions::create({{x, Property::Real}}, setup));
    Context context({}, {}, facts);
    const auto primitive = expr("primitive(\"real\",t,x^2,1/t)", context);
    const auto values = take(vector({primitive, primitive, y}, context));
    const auto jacobian = take(calculus::jacobian(values, {x, expr("x", setup)}, context));
    CHECK(jacobian.kind() == ResultKind::Conditional);
    for (const auto *point : {"-2", "2"}) {
        const std::vector<Rule> rules{take(rule(x, expr(point, context), context))};
        for (const auto &condition : jacobian.conditions()) CHECK(holds(condition, rules, context));
        for (std::size_t i = 0; i < 6; ++i) {
            const auto expected = i < 4 ? (point[0] == '-' ? "-1" : "1") : "0";
            CHECK(equal(at(take(jacobian.expression().child(i)), rules, context), expr(expected, context), context));
        }
    }
    const std::vector<Rule> origin{take(rule(x, expr("0", context), context))};
    bool excluded = false;
    for (const auto &condition : jacobian.conditions())
        excluded |= !holds(condition, origin, context);
    CHECK(excluded);
    return 0;
}

static int vector_identities() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const std::vector<Expression> variables{x, y, z};
    const auto zero = expr("0", context);
    const auto div = take(calculus::divergence(field({"x^2", "y^2", "z^2"}, context), variables, context));
    CHECK(div.kind() == ResultKind::Value && div.expression().shape() == Shape{});
    CHECK(equal(div.expression(), expr("2*x+2*y+2*z", context), context));
    CHECK(equal(take(calculus::divergence(field({"1", "2", "3"}, context), variables, context)).expression(), zero, context));
    CHECK(!take(calculus::scalar_potential(field({"y", "-x"}, context), {x, y}, context)));
    const auto curl2 = take(calculus::curl(field({"y", "-x"}, context), {x, y}, context));
    CHECK((curl2.expression().shape() == Shape{ShapeKind::Vector, 1, 1}));
    CHECK(equal(take(curl2.expression().child(0)), expr("-2", context), context));
    const auto curl3 = take(calculus::curl(field({"y", "-x", "0"}, context), variables, context));
    CHECK((curl3.expression().shape() == Shape{ShapeKind::Vector, 3, 1}));
    CHECK(equal(take(curl3.expression().child(0)), zero, context));
    CHECK(equal(take(curl3.expression().child(1)), zero, context));
    CHECK(equal(take(curl3.expression().child(2)), expr("-2", context), context));
    const auto all_axes = take(calculus::curl(field({"z", "x", "y"}, context), variables, context));
    for (std::size_t i = 0; i < 3; ++i)
        CHECK(equal(take(all_axes.expression().child(i)), expr("1", context), context));
    const auto grad = take(calculus::total_differential(expr("x*y*z", context), variables, context));
    const auto curl_grad = take(calculus::curl(grad.expression(), variables, context));
    for (std::size_t i = 0; i < 3; ++i)
        CHECK(equal(take(curl_grad.expression().child(i)), zero, context));
    const auto rotational = take(calculus::curl(field({"x*y", "y*z", "z*x"}, context), variables, context));
    CHECK(equal(take(calculus::divergence(rotational.expression(), variables, context)).expression(), zero, context));
    CHECK(equal(take(calculus::laplacian(expr("x^2+y^2+z^2", context), variables, context)).expression(), expr("6", context), context));
    CHECK(equal(take(calculus::laplacian(expr("x^2-y^2", context), {x, y}, context)).expression(), zero, context));
    const auto cubic = expr("x^3+y^3", context);
    const auto lap = take(calculus::laplacian(cubic, {x, y}, context));
    const auto cubic_grad = take(calculus::total_differential(cubic, {x, y}, context));
    const auto div_grad = take(calculus::divergence(cubic_grad.expression(), {x, y}, context));
    CHECK(equal(lap.expression(), expr("6*x+6*y", context), context));
    CHECK(equal(lap.expression(), div_grad.expression(), context));
    return 0;
}

static int directions() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const auto axis = field({"1", "0"}, context), diagonal = field({"3", "4"}, context);
    const auto linear = take(calculus::directional_derivative(expr("x+y", context), {x, y}, diagonal, 1, context));
    CHECK(linear.kind() == ResultKind::Value && linear.conditions().empty());
    CHECK(equal(linear.expression(), expr("7/5", context), context));
    const auto quadratic = expr("x^2+y^2", context);
    CHECK(equal(take(calculus::directional_derivative(quadratic, {x, y}, axis, 1, context)).expression(), expr("2*x", context), context));
    CHECK(equal(take(calculus::directional_derivative(quadratic, {x, y}, diagonal, 2, context)).expression(), expr("2", context), context));
    const auto third = take(calculus::directional_derivative(expr("x^3", context), {x}, field({"-2"}, context), 3, context));
    CHECK(equal(third.expression(), expr("-6", context), context));
    CHECK(equal(take(calculus::directional_derivative(expr("x^3", context), {x}, field({"1"}, context), 4, context)).expression(), expr("0", context), context));
    const auto irrational = take(calculus::directional_derivative(expr("x+y", context), {x, y}, field({"1", "1"}, context), 1, context));
    CHECK(irrational.expression().precision() == 0);
    CHECK(equal(irrational.expression(), expr("2/sqrt(2)", context), context));
    const auto a = expr("a", context), b = expr("b", context);
    const auto symbolic = take(calculus::directional_derivative(expr("x+y", context), {x, y}, take(vector({a, b}, context)), 1, context));
    CHECK(symbolic.kind() == ResultKind::Conditional && !symbolic.conditions().empty());
    const std::vector<Rule> point{take(rule(a, expr("3", context), context)), take(rule(b, expr("4", context), context))};
    for (const auto &condition : symbolic.conditions()) CHECK(holds(condition, point, context));
    CHECK(take(numeric_equal(at(symbolic.expression(), point, context), expr("7/5", context), context)));
    const auto symbolic_second = take(calculus::directional_derivative(quadratic, {x, y},
        take(vector({a, b}, context)), 2, context));
    CHECK(symbolic_second.kind() == ResultKind::Conditional);
    for (const auto &condition : symbolic_second.conditions()) CHECK(holds(condition, point, context));
    CHECK(take(numeric_equal(at(symbolic_second.expression(), point, context), expr("2", context), context)));
    const auto approximate_direction = take(calculus::directional_derivative(expr("x+y", context), {x, y},
        field({"approximate(3,15)", "4"}, context), 1, context));
    CHECK(approximate_direction.expression().precision() == 15);
    CHECK(take(numeric_equal(approximate_direction.expression(), expr("approximate(1.4,15)", context), context)));
    const std::vector<Rule> origin{take(rule(a, expr("0", context), context)), take(rule(b, expr("0", context), context))};
    bool excludes_zero = false;
    for (const auto &condition : symbolic.conditions())
        excludes_zero |= !holds(condition, origin, context);
    CHECK(excludes_zero);
    CHECK(take(semantics::query(a, Property::Real, context)).verdict() == Verdict::Undetermined);
    const auto real_facts = take(Assumptions::create({{a, Property::Real}, {b, Property::Real}}, context));
    Context real({}, {}, real_facts);
    const auto real_direction = take(calculus::directional_derivative(expr("x+y", context), {x, y}, take(vector({a, b}, context)), 1, real));
    CHECK(real_direction.kind() == ResultKind::Conditional);
    for (const auto &condition : real_direction.conditions()) CHECK(holds(condition, point, context));
    for (const auto &bad_direction : {field({"0", "0"}, context), field({"complex(0,1)", "1"}, context),
            take(vector({take(infinity(InfinitySign::Positive, context)), expr("1", context)}, context))}) {
        const auto invalid = calculus::directional_derivative(quadratic, {x, y}, bad_direction, 1, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    return 0;
}

static int unresolved_derivatives() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context);
    const auto function = take(symbolic_function("f", 2, context));
    const auto value = take(apply(function, {x, y}, context));
    const auto dx = take(derivative(value, {x, x, BindingDomain::Complex}, context));
    const auto dy = take(derivative(value, {y, y, BindingDomain::Complex}, context));
    const auto dxy = take(derivative(dx, {y, y, BindingDomain::Complex}, context));
    const auto dyx = take(derivative(dy, {x, x, BindingDomain::Complex}, context));
    const auto hessian = take(calculus::hessian(value, {x, y}, context));
    CHECK(hessian.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(take(hessian.expression().child(1)), dxy));
    CHECK(same_structure(take(hessian.expression().child(2)), dyx));
    CHECK(!same_structure(dxy, dyx));
    const auto jacobian = take(calculus::jacobian(take(vector({value}, context)), {y, x}, context));
    CHECK(jacobian.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(take(jacobian.expression().child(0)), dy));
    CHECK(same_structure(take(jacobian.expression().child(1)), dx));
    const auto div = take(calculus::divergence(take(vector({value}, context)), {x}, context));
    CHECK(div.kind() == ResultKind::Unevaluated && same_structure(div.expression(), dx));
    const auto curl = take(calculus::curl(take(vector({zero, value}, context)), {x, y}, context));
    CHECK(curl.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(take(curl.expression().child(0)), take(subtract(dx, zero, context))));
    const auto lap = take(calculus::laplacian(value, {x}, context));
    CHECK(lap.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(lap.expression(), take(derivative(dx, {x, x, BindingDomain::Complex}, context))));
    const auto direction = take(calculus::directional_derivative(value, {x}, field({"a"}, context), 1, context));
    CHECK(direction.kind() == ResultKind::Unevaluated && !direction.conditions().empty());
    const auto real_facts = take(Assumptions::create({{x, Property::Real}}, context));
    Context real({}, {}, real_facts);
    const auto absolute = expr("abs(x)", context);
    const auto real_jacobian = take(calculus::jacobian(take(vector({absolute}, context)), {x}, real));
    CHECK(real_jacobian.kind() == ResultKind::Conditional);
    for (const char *point : {"-2", "2"}) {
        const std::vector<Rule> values{take(rule(x, expr(point, context), context))};
        for (const auto &condition : real_jacobian.conditions()) CHECK(holds(condition, values, real));
        CHECK(equal(at(take(real_jacobian.expression().child(0)), values, real),
                    expr(point[0] == '-' ? "-1" : "1", context), real));
    }
    bool absolute_origin_excluded = false;
    for (const auto &condition : real_jacobian.conditions())
        absolute_origin_excluded |= !holds(condition, {take(rule(x, zero, context))}, real);
    CHECK(absolute_origin_excluded);
    const auto nonholomorphic = calculus::jacobian(take(vector({absolute}, context)), {x}, context);
    CHECK(!nonholomorphic && nonholomorphic.error().code == ErrorCode::Domain);
    const auto approximate = expr("x+approximate(1,15)", context);
    const auto rounded = take(calculus::jacobian(take(vector({approximate}, context)), {x}, context));
    CHECK(rounded.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(take(rounded.expression().child(0)), take(derivative(approximate, {x, x, BindingDomain::Complex}, context))));
    const auto hole = expr("x/x", context);
    const auto hole_hessian = take(calculus::hessian(hole, {x}, context));
    CHECK(hole_hessian.kind() == ResultKind::Conditional);
    CHECK(equal(take(hole_hessian.expression().child(0)), zero, context));
    bool hole_excluded = false;
    for (const auto &condition : hole_hessian.conditions()) {
        CHECK(holds(condition, {take(rule(x, expr("1", context), context))}, context));
        hole_excluded |= !holds(condition, {take(rule(x, zero, context))}, context);
    }
    CHECK(hole_excluded);
    const auto zero_facts = take(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context at_zero({}, {}, zero_facts);
    const auto singular = calculus::laplacian(expr("ln(x)", context), {x}, at_zero);
    CHECK(!singular && singular.error().code == ErrorCode::Domain);
    return 0;
}

static int boundaries() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), one = expr("1", context);
    const auto value = expr("x^2+y^2", context), values = field({"x^2", "y^2"}, context);
    const auto direction = field({"3", "4"}, context);
    const auto run = [&](int task, Context &ctx) -> Outcome<Result> {
        switch (task) {
        case 0: return calculus::jacobian(values, {x, y}, ctx);
        case 1: return calculus::hessian(value, {x, y}, ctx);
        case 2: return calculus::divergence(values, {x, y}, ctx);
        case 3: return calculus::curl(values, {x, y}, ctx);
        case 4: return calculus::laplacian(value, {x, y}, ctx);
        default: return calculus::directional_derivative(value, {x, y}, direction, 2, ctx);
        }
    };
    for (int task = 0; task < 6; ++task) {
        for (int limit = 0; limit < 4; ++limit) {
            Budget budget;
            if (limit == 0) budget.max_steps = 1;
            if (limit == 1) budget.max_output_nodes = 1;
            if (limit == 2) budget.max_depth = 1;
            if (limit == 3) budget.max_expansion_terms = 0;
            Context small(budget);
            const auto result = run(task, small);
            CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
        }
        Context cancelled;
        cancelled.cancel();
        const auto result = run(task, cancelled);
        CHECK(!result && result.error().code == ErrorCode::Cancelled);
        Context probe;
        CHECK(run(task, probe));
        Budget remaining_budget;
        remaining_budget.max_steps = probe.steps_used() + 1;
        Context remaining(remaining_budget);
        CHECK(run(task, remaining));
        const auto exhausted = run(task, remaining);
        CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    }
    bool thread_ok = true;
    std::thread worker([&] {
        for (int task = 0; task < 6; ++task) {
            const auto result = run(task, context);
            thread_ok &= !result && result.error().code == ErrorCode::WrongThread;
            Context independent;
            thread_ok &= static_cast<bool>(run(task, independent));
        }
    });
    worker.join();
    CHECK(thread_ok);
    const auto invalid = [&](Outcome<Result> result) {
        return !result && result.error().code == ErrorCode::InvalidArgument;
    };
    const auto empty = take(vector({}, context));
    CHECK(invalid(calculus::jacobian(empty, {x}, context)));
    CHECK(invalid(calculus::jacobian(values, {}, context)));
    CHECK(invalid(calculus::jacobian(value, {x}, context)));
    CHECK(invalid(calculus::hessian(value, {}, context)));
    CHECK(invalid(calculus::hessian(values, {x}, context)));
    CHECK(invalid(calculus::divergence(values, {x}, context)));
    CHECK(invalid(calculus::divergence(empty, {}, context)));
    CHECK(invalid(calculus::curl(take(vector({x}, context)), {x}, context)));
    CHECK(invalid(calculus::curl(values, {x}, context)));
    CHECK(invalid(calculus::laplacian(value, {}, context)));
    CHECK(invalid(calculus::laplacian(values, {x}, context)));
    CHECK(invalid(calculus::directional_derivative(value, {x, y}, direction, 0, context)));
    CHECK(invalid(calculus::directional_derivative(value, {x}, direction, 1, context)));
    CHECK(invalid(calculus::directional_derivative(value, {x}, one, 1, context)));
    CHECK(invalid(calculus::jacobian(values, {one}, context)));
    CHECK(invalid(calculus::hessian(value, {one}, context)));
    CHECK(invalid(calculus::divergence(values, {x, one}, context)));
    CHECK(invalid(calculus::curl(values, {x, one}, context)));
    CHECK(invalid(calculus::laplacian(value, {one}, context)));
    CHECK(invalid(calculus::directional_derivative(value, {x, one}, direction, 1, context)));
    auto moved = value;
    const auto saved = std::move(moved);
    CHECK(invalid(calculus::hessian(moved, {x}, context)));
    CHECK(invalid(calculus::laplacian(moved, {x}, context)));
    CHECK(invalid(calculus::directional_derivative(moved, {x, y}, direction, 1, context)));
    CHECK(saved);
    Budget combined_budget;
    combined_budget.max_output_nodes = 4;
    Context combined(combined_budget);
    const auto combined_result = calculus::jacobian(take(vector({x}, context)), {x, x, x, x}, combined);
    CHECK(!combined_result && combined_result.error().code == ErrorCode::ResourceLimit);
    Context limited_order(test::step_budget(2000));
    const auto huge_order = calculus::directional_derivative(one, {x}, field({"1"}, context),
        std::numeric_limits<std::size_t>::max(), limited_order);
    CHECK(!huge_order && huge_order.error().code == ErrorCode::ResourceLimit);
    const auto survivor = [] {
        Context temporary;
        return take(calculus::directional_derivative(expr("x", temporary), {expr("x", temporary)}, field({"a"}, temporary), 1, temporary));
    }();
    CHECK(survivor.kind() == ResultKind::Conditional && !survivor.conditions().empty());
    const std::vector<Rule> point{take(rule(expr("a", context), expr("3", context), context))};
    for (const auto &condition : survivor.conditions()) CHECK(holds(condition, point, context));
    CHECK(equal(at(survivor.expression(), point, context), one, context));
    std::size_t result_nodes = occurrences(survivor.expression());
    for (const auto &condition : survivor.conditions()) result_nodes += occurrences(condition.subject);
    Budget condition_budget;
    condition_budget.max_output_nodes = result_nodes - 1;
    Context limited_conditions(condition_budget);
    const auto too_many_conditions = calculus::directional_derivative(x, {x}, field({"a"}, context), 1, limited_conditions);
    CHECK(!too_many_conditions && too_many_conditions.error().code == ErrorCode::ResourceLimit);
    const auto matrix_survivor = [] {
        Context temporary;
        return take(calculus::hessian(expr("x*y", temporary), {expr("x", temporary), expr("y", temporary)}, temporary));
    }();
    CHECK(equal(take(matrix_survivor.expression().child(1)), one, context));
    return 0;
}

int properties_test_calculus_fields(int, char **) {
    try {
        CHECK(matrices() == 0);
        CHECK(repeated_partials() == 0);
        CHECK(vector_identities() == 0);
        CHECK(directions() == 0);
        CHECK(unresolved_derivatives() == 0);
        CHECK(boundaries() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
