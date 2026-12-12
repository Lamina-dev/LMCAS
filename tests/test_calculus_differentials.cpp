#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Condition;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;

template<class T>
static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }

static Expression specialize(Expression value, const std::vector<Rule> &rules, Context &context) {
    return take(semantics::simplify(take(substitute(std::move(value), rules, context)), context)).expression();
}

static bool holds(const Condition &condition, const std::vector<Rule> &rules, Context &context) {
    const auto subject = specialize(condition.subject, rules, context);
    const auto proof = take(semantics::query(subject, condition.property, context));
    return proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven);
}

static bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto proof = take(semantics::equivalent(left, right, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}

static int implicit_examples() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), r = expr("r", context);
    const auto a = expr("a", context), b = expr("b", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto assumptions = take(Assumptions::create({{a, Property::Nonzero}, {b, Property::Nonzero}}, context));
    Context regular({}, {}, assumptions);
    struct Example { const char *equation; const char *expected; };
    const Example examples[] = {
        {"x^2+y^2-r^2", "-x/y"},
        {"x^2/a^2+y^2/b^2-1", "-(b^2*x)/(a^2*y)"},
        {"x^3+y^3-3*x*y", "-(x^2-y)/(y^2-x)"},
        {"sin(x)+y^2", "-cos(x)/(2*y)"}
    };
    for (const auto &example : examples) {
        const auto equation = expr(example.equation, context);
        const auto result = take(calculus::implicit_differentiate(equation, x, y, regular));
        CHECK(result && result->kind() == ResultKind::Conditional);
        bool equation_premise = false;
        for (const auto &condition : result->conditions())
            equation_premise |= same_structure(condition.subject, equation) &&
                condition.property == Property::Nonzero && !condition.truth;
        CHECK(equation_premise);
        auto premises = result->conditions();
        premises.push_back({a, Property::Nonzero});
        premises.push_back({b, Property::Nonzero});
        const auto facts = take(Assumptions::create(std::move(premises), regular));
        Context on_curve({}, {}, facts);
        CHECK(equal(result->expression(), expr(example.expected, context), on_curve));
        const auto dx = take(calculus::differentiate(equation, x, regular));
        const auto dy = take(calculus::differentiate(equation, y, regular));
        CHECK(dx.kind() == ResultKind::Value && dy.kind() == ResultKind::Value);
        const auto residual = take(add(dx.expression(),
            take(multiply(dy.expression(), result->expression(), context)), context));
        CHECK(equal(residual, zero, on_curve));
        CHECK(take(semantics::query(equation, Property::Nonzero, regular)).verdict() == Verdict::Undetermined);
    }

    const auto circle = expr("x^2+y^2-r^2", context);
    const auto result = take(calculus::implicit_differentiate(circle, x, y, context));
    CHECK(result && result->conditions().size() == 2);
    const auto good = std::vector<Rule>{take(rule(x, expr("3", context), context)),
        take(rule(y, expr("4", context), context)), take(rule(r, expr("5", context), context))};
    CHECK(take(numeric_equal(specialize(result->expression(), good, context), expr("-3/4", context), context)));
    for (const auto &condition : result->conditions()) CHECK(holds(condition, good, context));
    const auto off_curve = std::vector<Rule>{take(rule(x, zero, context)), take(rule(y, one, context)),
        take(rule(r, expr("2", context), context))};
    const auto singular = std::vector<Rule>{take(rule(x, one, context)), take(rule(y, zero, context)),
        take(rule(r, one, context))};
    for (const auto &condition : result->conditions()) {
        CHECK(holds(condition, off_curve, context) == condition.truth);
        CHECK(holds(condition, singular, context) == !condition.truth);
    }
    const auto wrong_equation = take(Assumptions::create({{circle, Property::Nonzero}}, context));
    Context off({}, {}, wrong_equation);
    auto failed = calculus::implicit_differentiate(circle, x, y, off);
    CHECK(!failed && failed.error().code == ErrorCode::Domain);
    const auto dy = take(calculus::differentiate(circle, y, context)).expression();
    const auto zero_denominator = take(Assumptions::create({{dy, Property::Nonzero, false}}, context));
    Context tangent({}, {}, zero_denominator);
    failed = calculus::implicit_differentiate(circle, x, y, tangent);
    CHECK(!failed && failed.error().code == ErrorCode::Domain);
    failed = calculus::implicit_differentiate(one, x, y, context);
    CHECK(!failed && failed.error().code == ErrorCode::Domain);
    failed = calculus::implicit_differentiate(x, x, y, context);
    CHECK(!failed && failed.error().code == ErrorCode::Domain);

    const auto line = expr("y-x", context);
    const auto line_facts = take(Assumptions::create({{line, Property::Nonzero, false}}, context));
    Context on_line({}, {}, line_facts);
    const auto slope = take(calculus::implicit_differentiate(line, x, y, on_line));
    CHECK(slope && slope->kind() == ResultKind::Value && slope->conditions().empty());
    CHECK(equal(slope->expression(), one, on_line));
    CHECK(take(semantics::query(line, Property::Nonzero, context)).verdict() == Verdict::Undetermined);

    const auto ellipse = expr("x^2/a^2+y^2/b^2-1", context);
    const auto conditional_ellipse = take(calculus::implicit_differentiate(ellipse, x, y, context));
    CHECK(conditional_ellipse && conditional_ellipse->kind() == ResultKind::Conditional);
    const std::vector<Rule> ellipse_point{take(rule(x, zero, context)), take(rule(y, expr("3", context), context)),
        take(rule(a, expr("2", context), context)), take(rule(b, expr("3", context), context))};
    for (const auto &condition : conditional_ellipse->conditions()) CHECK(holds(condition, ellipse_point, context));
    CHECK(take(numeric_equal(specialize(conditional_ellipse->expression(), ellipse_point, context), zero, context)));
    const auto hole = expr("x/x+y-1", context);
    const auto conditional_hole = take(calculus::implicit_differentiate(hole, x, y, context));
    CHECK(conditional_hole && conditional_hole->kind() == ResultKind::Conditional);
    const std::vector<Rule> hole_point{take(rule(x, one, context)), take(rule(y, zero, context))};
    for (const auto &condition : conditional_hole->conditions()) CHECK(holds(condition, hole_point, context));
    CHECK(take(numeric_equal(specialize(conditional_hole->expression(), hole_point, context), zero, context)));
    const auto nonzero_x = take(Assumptions::create({{x, Property::Nonzero}}, context));
    Context punctured({}, {}, nonzero_x);
    const auto punctured_slope = take(calculus::implicit_differentiate(hole, x, y, punctured));
    CHECK(punctured_slope);
    CHECK(equal(punctured_slope->expression(), zero, punctured));
    // Substitution checks the original hole before the zero slope is used.
    const auto at_hole = substitute(hole, take(rule(x, zero, context)), context);
    CHECK(!at_hole && at_hole.error().code == ErrorCode::Domain);
    const auto log_hole = substitute(expr("ln(x)+y", context), take(rule(x, zero, context)), context);
    CHECK(!log_hole && log_hole.error().code == ErrorCode::Domain);
    const auto zero_facts = take(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context zero_point({}, {}, zero_facts);
    failed = calculus::implicit_differentiate(expr("ln(x)+y", context), x, y, zero_point);
    CHECK(!failed && failed.error().code == ErrorCode::Domain);
    return 0;
}

static int implicit_systems() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto equations = expr("vector(x^2+y-z,x+y*z-1)", context);
    const auto slopes = take(calculus::implicit_differentiate(equations, x, {y, z}, context));
    CHECK(slopes && slopes->kind() == ResultKind::Conditional);
    CHECK(slopes->expression().kind() == ExpressionKind::Vector && slopes->expression().child_count() == 2);
    const auto dy = take(slopes->expression().child(0)), dz = take(slopes->expression().child(1));
    Context on_curve({}, {}, take(Assumptions::create(slopes->conditions(), context)));
    CHECK(equal(dy, expr("(-2*x*y-1)/(y+z)", context), on_curve));
    CHECK(equal(dz, take(add(expr("2*x", context), dy, context)), on_curve));
    const std::vector<Rule> regular{take(rule(x, one, context)), take(rule(y, zero, context)),
        take(rule(z, one, context))};
    for (const auto &condition : slopes->conditions()) CHECK(holds(condition, regular, context));
    CHECK(equal(specialize(dy, regular, context), expr("-1", context), context));
    CHECK(equal(specialize(dz, regular, context), one, context));
    const auto branch = expr("vector(y^2-x,z-y)", context);
    const auto local = take(calculus::implicit_differentiate(branch, x, {z, y}, context));
    CHECK(local);
    const std::vector<Rule> singular{take(rule(x, zero, context)), take(rule(y, zero, context)),
        take(rule(z, zero, context))};
    bool excluded = false;
    for (const auto &condition : local->conditions()) excluded |= !holds(condition, singular, context);
    CHECK(excluded);
    auto failure = calculus::implicit_differentiate(expr("vector(y+z-x,2*y+2*z-2*x)", context), x, {y, z}, context);
    CHECK(!failure && failure.error().code == ErrorCode::Domain);
    for (const auto &variables : {std::vector<Expression>{y}, std::vector<Expression>{z, z},
                                  std::vector<Expression>{y, x}}) {
        failure = calculus::implicit_differentiate(equations, x, variables, context);
        CHECK(!failure && failure.error().code == ErrorCode::InvalidArgument);
    }
    return 0;
}

static int total_examples() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto quadratic = expr("x^2+y^2", context);
    const auto result = take(calculus::total_differential(quadratic, {x, y}, context));
    CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
    CHECK((result.expression().shape() == Shape{ShapeKind::Vector, 2, 1}));
    CHECK(equal(take(result.expression().child(0)), expr("2*x", context), context));
    CHECK(equal(take(result.expression().child(1)), expr("2*y", context), context));
    const auto point = std::vector<Rule>{take(rule(x, expr("3", context), context)),
        take(rule(y, expr("4", context), context))};
    CHECK(take(numeric_equal(specialize(take(result.expression().child(0)), point, context), expr("6", context), context)));
    CHECK(take(numeric_equal(specialize(take(result.expression().child(1)), point, context), expr("8", context), context)));
    const auto product = take(calculus::total_differential(expr("x*y*z", context), {z, x, y, x}, context));
    CHECK(product.kind() == ResultKind::Value && product.expression().child_count() == 4);
    const char *expected[] = {"x*y", "y*z", "x*z", "y*z"};
    for (std::size_t i = 0; i < 4; ++i)
        CHECK(equal(take(product.expression().child(i)), expr(expected[i], context), context));
    const auto empty = take(calculus::total_differential(quadratic, {}, context));
    CHECK(empty.kind() == ResultKind::Value && empty.expression().kind() == ExpressionKind::Vector);
    CHECK(empty.expression().child_count() == 0 && empty.conditions().empty());

    const auto abs_x = expr("abs(x)", context);
    auto invalid = calculus::total_differential(abs_x, {x}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    auto implicit_abs = calculus::implicit_differentiate(take(subtract(y, abs_x, context)), x, y, context);
    CHECK(!implicit_abs && implicit_abs.error().code == ErrorCode::Domain);
    const auto real_facts = take(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, real_facts);
    const auto real_abs = take(calculus::total_differential(abs_x, {x}, real_context));
    CHECK(real_abs.kind() == ResultKind::Conditional);
    const auto regular_abs = take(calculus::implicit_differentiate(take(subtract(y, abs_x, context)), x, y, real_context));
    CHECK(regular_abs && regular_abs->kind() == ResultKind::Conditional);
    for (const char *point : {"-2", "2"}) {
        const std::vector<Rule> values{take(rule(x, expr(point, context), context)), take(rule(y, expr("2", context), context))};
        for (const auto &condition : real_abs.conditions()) CHECK(holds(condition, values, real_context));
        CHECK(take(numeric_equal(specialize(take(real_abs.expression().child(0)), values, real_context),
            expr(point[0] == '-' ? "-1" : "1", context), context)));
        for (const auto &condition : regular_abs->conditions()) CHECK(holds(condition, values, real_context));
        CHECK(take(numeric_equal(specialize(regular_abs->expression(), values, real_context),
            expr(point[0] == '-' ? "-1" : "1", context), context)));
    }
    bool absolute_origin_excluded = false;
    for (const auto &condition : real_abs.conditions())
        absolute_origin_excluded |= !holds(condition, {take(rule(x, expr("0", context), context))}, real_context);
    CHECK(absolute_origin_excluded);
    const auto positive_facts = take(Assumptions::create({{x, Property::Positive}}, context));
    Context positive({}, {}, positive_facts);
    const auto positive_abs = take(calculus::total_differential(abs_x, {x, y}, positive));
    CHECK(positive_abs.kind() == ResultKind::Value);
    CHECK(equal(take(positive_abs.expression().child(0)), one, positive));
    CHECK(equal(take(positive_abs.expression().child(1)), zero, positive));
    CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);

    const auto function = take(symbolic_function("f", 1, context));
    const auto unknown = take(apply(function, {x}, context));
    const auto full = take(derivative(unknown, {x, x, BindingDomain::Complex}, context));
    const auto retained = take(calculus::total_differential(unknown, {x, x}, context));
    CHECK(retained.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(take(retained.expression().child(0)), full));
    CHECK(same_structure(take(retained.expression().child(1)), full));
    CHECK(!take(calculus::implicit_differentiate(take(add(unknown, y, context)), x, y, context)));
    const auto hole = expr("x/x", context);
    const auto hole_result = take(calculus::total_differential(hole, {x}, context));
    CHECK(hole_result.kind() == ResultKind::Conditional);
    CHECK(equal(specialize(take(hole_result.expression().child(0)),
        {take(rule(x, one, context))}, context), zero, context));
    bool hole_excluded = false;
    for (const auto &condition : hole_result.conditions()) {
        CHECK(holds(condition, {take(rule(x, one, context))}, context));
        hole_excluded |= !holds(condition, {take(rule(x, zero, context))}, context);
    }
    CHECK(hole_excluded);
    const auto at_zero = substitute(hole, take(rule(x, zero, context)), context);
    CHECK(!at_zero && at_zero.error().code == ErrorCode::Domain);
    const auto zero_facts = take(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context zero_point({}, {}, zero_facts);
    invalid = calculus::total_differential(expr("ln(x)", context), {x}, zero_point);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    const auto rounded = expr("x+approximate(1,15)", context);
    const auto rounded_result = take(calculus::total_differential(rounded, {x}, context));
    CHECK(rounded_result.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(take(rounded_result.expression().child(0)),
        take(derivative(rounded, {x, x, BindingDomain::Complex}, context))));
    return 0;
}

static int historical_derivatives() {
    Context context;
    const auto x = expr("x", context);
    struct Example { const char *body; const char *point; const char *expected; };
    const Example examples[] = {
        {"x^2", "3", "6"}, {"x^x", "1", "1"}, {"x*(x+1)", "2", "5"},
        {"x^3", "2", "12"}, {"sin(x)", "0", "1"}
    };
    const auto positive_facts = take(Assumptions::create({{x, Property::Positive}}, context));
    Context positive({}, {}, positive_facts);
    for (const auto &example : examples) {
        const auto body = expr(example.body, context), point = expr(example.point, context);
        const auto at = take(derivative(body, {x, point, BindingDomain::Real}, context));
        const auto value = take(calculus::differentiate(at, context));
        CHECK(value.kind() == ResultKind::Value);
        CHECK(equal(value.expression(), expr(example.expected, context), context));
        const auto symbolic = take(calculus::differentiate(body, x, positive));
        CHECK(symbolic.kind() == ResultKind::Value);
        const auto evaluated = specialize(symbolic.expression(), {take(rule(x, point, context))}, context);
        CHECK(equal(evaluated, expr(example.expected, context), context));
    }
    const auto sine = take(calculus::differentiate(expr("sin(x)", context), x, context));
    CHECK(equal(sine.expression(), expr("cos(x)", context), context));
    return 0;
}

static int execution_boundaries() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const auto value = expr("x^2+y^2-1", context), one = expr("1", context);
    for (const auto &invalid_variable : {one, take(add(x, y, context))}) {
        auto implicit = calculus::implicit_differentiate(value, invalid_variable, y, context);
        CHECK(!implicit && implicit.error().code == ErrorCode::InvalidArgument);
        implicit = calculus::implicit_differentiate(value, x, invalid_variable, context);
        CHECK(!implicit && implicit.error().code == ErrorCode::InvalidArgument);
        const auto total = calculus::total_differential(value, {x, invalid_variable}, context);
        CHECK(!total && total.error().code == ErrorCode::InvalidArgument);
    }
    auto implicit = calculus::implicit_differentiate(value, x, x, context);
    CHECK(!implicit && implicit.error().code == ErrorCode::InvalidArgument);
    implicit = calculus::implicit_differentiate(take(vector({value}, context)), x, y, context);
    CHECK(!implicit && implicit.error().code == ErrorCode::InvalidArgument);
    implicit = calculus::implicit_differentiate(take(infinity(InfinitySign::Positive, context)), x, y, context);
    CHECK(!implicit && implicit.error().code == ErrorCode::Domain);
    auto moved = value;
    const auto saved = std::move(moved);
    implicit = calculus::implicit_differentiate(moved, x, y, context);
    CHECK(!implicit && implicit.error().code == ErrorCode::InvalidArgument);
    auto total = calculus::total_differential(moved, {}, context);
    CHECK(!total && total.error().code == ErrorCode::InvalidArgument);
    auto moved_variable = x;
    const auto saved_variable = std::move(moved_variable);
    implicit = calculus::implicit_differentiate(saved, moved_variable, y, context);
    CHECK(!implicit && implicit.error().code == ErrorCode::InvalidArgument);
    total = calculus::total_differential(saved, {moved_variable}, context);
    CHECK(!total && total.error().code == ErrorCode::InvalidArgument);
    CHECK(take(calculus::implicit_differentiate(saved, saved_variable, y, context)));

    for (int limit = 0; limit < 4; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 1;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_depth = 1;
        if (limit == 3) budget.max_expansion_terms = 0;
        Context small_implicit(budget), small_total(budget);
        implicit = calculus::implicit_differentiate(value, x, y, small_implicit);
        CHECK(!implicit && implicit.error().code == ErrorCode::ResourceLimit);
        total = calculus::total_differential(value, {x, y}, small_total);
        CHECK(!total && total.error().code == ErrorCode::ResourceLimit);
    }
    // The combined output budget counts all four coefficient occurrences and the vector root.
    Budget output_budget;
    output_budget.max_output_nodes = 4;
    Context small_output(output_budget);
    total = calculus::total_differential(x, {x, x, x, x}, small_output);
    CHECK(!total && total.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    implicit = calculus::implicit_differentiate(value, x, y, cancelled);
    CHECK(!implicit && implicit.error().code == ErrorCode::Cancelled);
    total = calculus::total_differential(value, {}, cancelled);
    CHECK(!total && total.error().code == ErrorCode::Cancelled);
    bool implicit_thread = false, total_thread = false;
    std::thread worker([&] {
        const auto i = calculus::implicit_differentiate(value, x, y, context);
        const auto t = calculus::total_differential(value, {x}, context);
        implicit_thread = !i && i.error().code == ErrorCode::WrongThread;
        total_thread = !t && t.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(implicit_thread && total_thread);

    const auto survivor = [] {
        Context temporary;
        const auto local_x = expr("x", temporary), local_y = expr("y", temporary);
        return *take(calculus::implicit_differentiate(expr("x^2+y^2-1", temporary),
            local_x, local_y, temporary));
    }();
    CHECK(survivor.kind() == ResultKind::Conditional);
    const auto snapshot = take(Assumptions::create(survivor.conditions(), context));
    Context resumed({}, {}, snapshot);
    CHECK(equal(survivor.expression(), expr("-x/y", context), resumed));
    const auto coefficients = [] {
        Context temporary;
        return take(calculus::total_differential(expr("x*y", temporary),
            {expr("x", temporary), expr("y", temporary)}, temporary));
    }();
    CHECK(equal(take(coefficients.expression().child(0)), y, context));
    CHECK(equal(take(coefficients.expression().child(1)), x, context));
    return 0;
}

int main() {
    try {
        CHECK(implicit_examples() == 0);
        CHECK(implicit_systems() == 0);
        CHECK(total_examples() == 0);
        CHECK(historical_derivatives() == 0);
        CHECK(execution_boundaries() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
