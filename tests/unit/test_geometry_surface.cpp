#include <lmcas/surface_geometry.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <limits>
#include <thread>

#include "support/check.hpp"
#include "support/geometry.hpp"

namespace {
using namespace lmcas;
namespace geo = lmcas::geometry;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using test::fails;

Expression expr(const char *source, Context &context) { return value(parse(source, context)); }
geo::Surface surface(const char *source, Context &context) {
    return {expr(source, context), {expr("x", context), expr("y", context), expr("z", context)}};
}
bool equal(Expression left, Expression right, Context &context) {
    left = value(semantics::simplify(left, context)).expression();
    right = value(semantics::simplify(right, context)).expression();
    const auto proof = value(semantics::equivalent(left, right, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
bool components(const Expression &actual, const Expression &expected, Context &context) {
    if (actual.kind() != ExpressionKind::Vector || actual.child_count() != expected.child_count()) return false;
    for (std::size_t i = 0; i < actual.child_count(); ++i)
        if (!equal(value(actual.child(i)), value(expected.child(i)), context)) return false;
    return true;
}
bool holds(const std::vector<semantics::Condition> &conditions,
           const std::vector<Rule> &replacements, Context &context) {
    for (const auto &condition : conditions) {
        auto subject = substitute(condition.subject, replacements, context);
        if (!subject) return false;
        auto proof = semantics::query(value(std::move(subject)), condition.property, context);
        if (!proof || value(std::move(proof)).verdict() != (condition.truth ? Verdict::Proven : Verdict::Disproven)) return false;
    }
    return true;
}

bool sphere_and_level_sets() {
    Context context;
    const auto sphere = surface("x^2+y^2+z^2-1", context);
    const auto one = number(1, context), zero = number(0, context);
    const auto point = vec({1, 0, 0}, context);
    const auto normal = decided(geo::surface_normal(sphere, point, context));
    const auto plane = decided(geo::tangent_plane(sphere, point, context));
    CHECK(normal.kind() == ResultKind::Value && normal.expression().precision() == 0);
    CHECK(components(normal.expression(), point, context));
    CHECK(plane.conditions.empty() && components(plane.normal, vec({2, 0, 0}, context), context));
    CHECK(equal(plane.constant, number(2, context), context));
    CHECK(equal(decided(geo::dot(normal.expression(), normal.expression(), context)).expression(), one, context));
    for (const auto &tangent : {vec({0, 1, 0}, context), vec({0, 0, 1}, context)})
        CHECK(equal(decided(geo::dot(normal.expression(), tangent, context)).expression(), zero, context));
    CHECK(equal(decided(geo::dot(plane.normal, point, context)).expression(), plane.constant, context));

    // No incidence restriction: this is the tangent of F = F(3,4,0), not F = 0.
    const auto off_level = vec({3, 4, 0}, context);
    const auto off_normal = decided(geo::surface_normal(sphere, off_level, context));
    const auto off_plane = decided(geo::tangent_plane(sphere, off_level, context));
    CHECK(components(off_normal.expression(), value(vector({expr("3/5", context), expr("4/5", context), zero}, context)), context));
    CHECK(components(off_plane.normal, vec({6, 8, 0}, context), context));
    CHECK(equal(off_plane.constant, number(50, context), context));
    CHECK(equal(decided(geo::dot(off_normal.expression(), off_normal.expression(), context)).expression(), one, context));
    CHECK(equal(decided(geo::dot(off_normal.expression(), vec({4, -3, 0}, context), context)).expression(), zero, context));
    CHECK(equal(decided(geo::dot(off_plane.normal, off_level, context)).expression(), off_plane.constant, context));
    const auto reversed = geo::Surface{value(negate(sphere.value, context)), sphere.coordinates};
    CHECK(components(decided(geo::surface_normal(reversed, point, context)).expression(), vec({-1, 0, 0}, context), context));
    return true;
}

bool indicator_measures() {
    Context context;
    const auto measure = [&](const char *source) {
        return value(calculus::evaluate_real(expr(source, context), context));
    };
    const auto triangle = measure("integral(x,-2,2,integral(y,2,0,piecewise(1,relation(\"gt\",2*y,x),0)))");
    CHECK(triangle.kind() == ResultKind::Value && equal(triangle.expression(), number(-7, context), context));

    const auto lens = measure("integral(x,-2,2,integral(y,-2,2,piecewise(1,logical_and("
        "relation(\"lt\",(x-6/5)^2+(y-8/5)^2,4),relation(\"le\",x^2+y^2,4)),0)))");
    CHECK(lens.kind() == ResultKind::Value);
    CHECK(equal(lens.expression(), expr("8*acos(1/2)-sqrt(48)/2", context), context));
    const auto tangent = measure("integral(x,-2,2,integral(y,-2,2,piecewise(1,logical_and("
        "relation(\"le\",x^2+y^2,4),relation(\"le\",(x+3)^2+y^2,1)),0)))");
    CHECK(tangent.kind() == ResultKind::Value && equal(tangent.expression(), number(0, context), context));

    const auto t = expr("t", context);
    auto facts = value(Assumptions::create({{t, Property::Real}}, context));
    Context::AssumptionOverride scope(context, facts);
    const auto slice = measure("integral(x,0,3,piecewise(0,relation(\"lt\",t,(x-1)^2),2))");
    CHECK(slice.kind() == ResultKind::Value);
    const auto at = [&](const char *level, int expected) {
        const auto replacement = value(rule(t, expr(level, context), context));
        return equal(value(substitute(slice.expression(), replacement, context)), number(expected, context), context);
    };
    CHECK(at("-1", 0) && at("0", 0) && at("1/4", 2) && at("1", 4));
    CHECK(at("9/4", 5) && at("4", 6) && at("5", 6));
    return true;
}

bool huge_gradients() {
    Context context;
    const auto huge = value(exact("1e200", context));
    const auto zero = number(0, context), one = number(1, context);
    const auto base = surface("x+y", context);
    const geo::Surface large{value(multiply(huge, base.value, context)), base.coordinates};
    const auto origin = vec({0, 0, 0}, context);
    const auto normal = decided(geo::surface_normal(large, origin, context));
    const auto plane = decided(geo::tangent_plane(large, origin, context));
    CHECK(normal.kind() == ResultKind::Value && normal.expression().precision() == 0);
    CHECK(equal(value(normal.expression().child(0)), value(normal.expression().child(1)), context));
    CHECK(value(semantics::query(value(normal.expression().child(0)), Property::Positive, context)).verdict() == Verdict::Proven);
    CHECK(equal(decided(geo::dot(normal.expression(), normal.expression(), context)).expression(), one, context));
    CHECK(equal(decided(geo::dot(normal.expression(), vec({1, -1, 0}, context), context)).expression(), zero, context));
    CHECK(components(plane.normal, value(vector({huge, huge, zero}, context)), context));
    CHECK(equal(plane.constant, zero, context));
    const auto maximum = value(import_binary64(std::numeric_limits<double>::max(), context));
    const auto opposite = value(import_binary64(-std::numeric_limits<double>::max(), context));
    const auto cancelling = decided(geo::tangent_plane(surface("2*x+2*y", context),
        value(vector({maximum, opposite, zero}, context)), context));
    CHECK(cancelling.constant.precision() == 15);
    CHECK(value(numeric_equal(cancelling.constant, zero, context)));
    CHECK(value(numeric_equal(value(cancelling.normal.child(0)), number(2, context), context)));
    return true;
}

bool final_rounding() {
    for (const auto precision : {15, 100}) {
        // Each precision owns its work budget, including exact cancellation certificates.
        Budget budget;
        budget.max_steps = 100'000'000;
        Context context(budget);
        const auto zero = number(0, context), one = number(1, context);
        const auto scale = value(exact(precision == 15 ? "1e8" : "1e60", context));
        const auto a = value(add(scale, one, context));
        const auto stored_a = value(approximate(a, precision, context));
        const auto square = value(multiply(a, a, context));
        const auto cube = value(multiply(square, a, context));
        const auto point = value(vector({stored_a, value(subtract(one, cube, context)), zero}, context));
        const auto plane = decided(geo::tangent_plane(surface("x^3/3+y", context), point, context));
        const auto expected_gradient = value(round_result(square, precision, context));
        CHECK(plane.conditions.empty());
        CHECK(value(plane.normal.child(0)).precision() == precision);
        CHECK(value(numeric_equal(value(plane.normal.child(0)), expected_gradient, context)));
        // Rounding the gradient before its dot product would lose this unit residual.
        CHECK(plane.constant.precision() == precision && value(numeric_equal(plane.constant, one, context)));

        const auto normal = decided(geo::surface_normal(surface("x^2+y^2+z^2", context),
            value(vector({value(approximate(one, precision, context)), one, zero}, context)), context));
        const auto reference = value(exact(
            "0.7071067811865475244008443621048490392848359376884740365883398689953662392310535194251937671638207863675069231154561485124624180279", context));
        const auto rounded = value(round_result(reference, precision, context));
        CHECK(value(normal.expression().child(0)).precision() == precision);
        CHECK(value(numeric_equal(value(normal.expression().child(0)), rounded, context)));
        CHECK(value(numeric_equal(value(normal.expression().child(1)), rounded, context)));
        CHECK(value(numeric_equal(value(normal.expression().child(2)), zero, context)));
        // Rounded normals are numerical outputs, not exact unit-length certificates.
        const auto rational_normal = decided(geo::surface_normal(surface("x^2+y^2", context),
            value(vector({value(approximate(number(3, context), precision, context)), number(4, context), zero}, context)), context));
        CHECK(value(numeric_equal(value(rational_normal.expression().child(0)), expr("3/5", context), context)));
        CHECK(value(numeric_equal(value(rational_normal.expression().child(1)), expr("4/5", context), context)));
    }
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto mixed = decided(geo::tangent_plane(surface("x+y", context),
        value(vector({value(approximate(one, 15, context)), value(approximate(one, 100, context)), zero}, context)), context));
    CHECK(mixed.constant.precision() == 100 && value(mixed.normal.child(0)).precision() == 100);
    CHECK(value(numeric_equal(mixed.constant, number(2, context), context)));
    return true;
}

bool binary_payload() {
    Context context;
    const auto zero = number(0, context);
    const auto binary = value(import_binary64(0.1, context));
    const auto stored = expr("3602879701896397/36028797018963968", context);
    const auto residual = expr("1/90071992547409920", context);
    const auto plane = decided(geo::tangent_plane(surface("x^2-x/5+y", context),
        value(vector({binary, zero, zero}, context)), context));
    CHECK(plane.conditions.empty());
    const auto expected_gradient = value(round_result(residual, 15, context));
    const auto expected_constant = value(round_result(value(multiply(residual, stored, context)), 15, context));
    CHECK(value(plane.normal.child(0)).precision() == 15 && plane.constant.precision() == 15);
    CHECK(value(numeric_equal(value(plane.normal.child(0)), expected_gradient, context)));
    CHECK(value(numeric_equal(plane.constant, expected_constant, context)));
    CHECK(value(numeric_compare(plane.constant, zero, context)) > 0);
    return true;
}

bool symbolic_points_and_conditions() {
    Context context;
    const auto sphere = surface("x^2+y^2+z^2", context);
    const auto a = expr("a", context), zero = number(0, context), two = number(2, context);
    const auto point = value(vector({a, zero, zero}, context));
    const auto normal = decided(geo::surface_normal(sphere, point, context));
    const auto plane = decided(geo::tangent_plane(sphere, point, context));
    CHECK(normal.kind() == ResultKind::Conditional && !plane.conditions.empty());
    const std::vector<Rule> positive{value(rule(a, two, context))};
    const std::vector<Rule> singular{value(rule(a, zero, context))};
    CHECK(holds(normal.conditions(), positive, context) && holds(plane.conditions, positive, context));
    CHECK(!holds(normal.conditions(), singular, context) && !holds(plane.conditions, singular, context));
    CHECK(components(value(substitute(normal.expression(), positive, context)), vec({1, 0, 0}, context), context));
    CHECK(equal(value(substitute(plane.constant, positive, context)), number(8, context), context));
    for (const auto &condition : normal.conditions()) {
        for (const auto &variable : value(free_variables(condition.subject, context)))
            CHECK(same_structure(variable, a));
    }
    auto assumptions = value(Assumptions::create({{a, Property::Real}, {a, Property::Nonzero}}, context));
    Context regular({}, {}, assumptions);
    CHECK(decided(geo::surface_normal(sphere, point, regular)).kind() == ResultKind::Value);
    auto at_zero = value(Assumptions::create({{a, Property::Nonzero, false}}, context));
    Context singular_context({}, {}, at_zero);
    CHECK(fails(geo::tangent_plane(sphere, point, singular_context), ErrorCode::Domain));

    const auto absolute = surface("abs(x)+y", context);
    const auto negative = vec({-2, 0, 0}, context);
    const auto absolute_plane = decided(geo::tangent_plane(absolute, negative, context));
    CHECK(absolute_plane.conditions.empty());
    CHECK(components(absolute_plane.normal, vec({-1, 1, 0}, context), context));
    CHECK(equal(absolute_plane.constant, two, context));
    CHECK(fails(geo::tangent_plane(absolute, vec({0, 0, 0}, context), context), ErrorCode::Domain));
    const auto conditional_abs = decided(geo::tangent_plane(absolute, point, context));
    CHECK(holds(conditional_abs.conditions, positive, context));
    CHECK(!holds(conditional_abs.conditions, singular, context));
    for (const auto &condition : conditional_abs.conditions)
        for (const auto &variable : value(free_variables(condition.subject, context))) CHECK(same_structure(variable, a));
    auto coordinate_assumptions = value(Assumptions::create({{absolute.coordinates[0], Property::Positive}}, context));
    Context coordinate_context({}, {}, coordinate_assumptions);
    CHECK(components(decided(geo::tangent_plane(absolute, negative, coordinate_context)).normal, vec({-1, 1, 0}, context), context));
    return true;
}

bool simultaneous_and_binders() {
    Context context;
    const auto base = surface("x*y+z", context);
    const auto x = base.coordinates[0], y = base.coordinates[1];
    const auto zero = number(0, context), one = number(1, context), two = number(2, context);
    const auto point = value(vector({y, two, zero}, context));
    const auto plane = decided(geo::tangent_plane(base, point, context));
    const std::vector<Rule> specialize{value(rule(y, number(3, context), context))};
    CHECK(holds(plane.conditions, specialize, context));
    CHECK(components(value(substitute(plane.normal, specialize, context)), vec({2, 3, 1}, context), context));
    CHECK(equal(value(substitute(plane.constant, specialize, context)), number(12, context), context));

    // A coordinate inside its own binder is local. The replacement y -> x
    // must remain free inside the integral, rather than becoming its dummy x.
    const auto integral_y = value(integral(y, {x, zero, one}, context));
    const geo::Surface bound{value(multiply(base.coordinates[2], integral_y, context)), base.coordinates};
    const auto bound_point = value(vector({zero, x, two}, context));
    const auto bound_plane = decided(geo::tangent_plane(bound, bound_point, context));
    const std::vector<Rule> at_three{value(rule(x, number(3, context), context))};
    CHECK(holds(bound_plane.conditions, at_three, context));
    CHECK(components(value(substitute(bound_plane.normal, at_three, context)), vec({0, 2, 3}, context), context));
    CHECK(equal(value(substitute(bound_plane.constant, at_three, context)), number(12, context), context));
    const auto substituted = value(substitute(integral_y,
        std::vector<Rule>{value(rule(x, zero, context)), value(rule(y, x, context))}, context));
    const auto free = value(free_variables(substituted, context));
    CHECK(free.size() == 1 && same_structure(free[0], x));
    CHECK(equal(value(substitute(substituted, at_three, context)), number(3, context), context));

    // Binder-valued point coordinates are evaluated before simultaneous replacement.
    const auto point_derivative = value(derivative(value(multiply(x, y, context)), {x, one, BindingDomain::Real}, context));
    const auto derivative_point = value(vector({point_derivative, two, zero}, context));
    const auto derivative_plane = decided(geo::tangent_plane(base, derivative_point, context));
    CHECK(components(value(substitute(derivative_plane.normal, specialize, context)), vec({2, 3, 1}, context), context));
    CHECK(equal(value(substitute(derivative_plane.constant, specialize, context)), number(12, context), context));
    return true;
}

bool unresolved_and_domains() {
    Context context;
    const auto base = surface("x", context);
    const auto x = base.coordinates[0], zero = number(0, context), one = number(1, context);
    const auto origin = vec({0, 0, 0}, context);
    const auto f = value(symbolic_function("f", 1, context));
    const geo::Surface unknown{value(apply(f, {x}, context)), base.coordinates};
    CHECK(!value(geo::surface_normal(unknown, origin, context)));
    CHECK(!value(geo::tangent_plane(unknown, origin, context)));
    for (const auto &rounded : {
            value(approximate(base.value, 15, context)),
            value(add(base.value, value(approximate(one, 100, context)), context)),
            value(multiply(value(import_binary64(1e200, context)), base.value, context))}) {
        const geo::Surface input{rounded, base.coordinates};
        CHECK(!value(geo::surface_normal(input, vec({1, 0, 0}, context), context)));
        CHECK(!value(geo::tangent_plane(input, vec({1, 0, 0}, context), context)));
    }
    const auto rounded_point = value(vector({value(add(x, value(approximate(one, 15, context)), context)), zero, zero}, context));
    CHECK(!value(geo::tangent_plane(base, rounded_point, context)));
    for (const auto &input : {surface("x^2+y^2+z^2", context), surface("1", context)}) {
        CHECK(fails(geo::surface_normal(input, origin, context), ErrorCode::Domain));
        CHECK(fails(geo::tangent_plane(input, origin, context), ErrorCode::Domain));
    }
    CHECK(fails(geo::surface_normal(surface("ln(x)+y", context), origin, context), ErrorCode::Domain));
    const auto imaginary = value(complex(zero, one, context));
    const auto complex_point = value(vector({imaginary, zero, zero}, context));
    CHECK(fails(geo::surface_normal(base, complex_point, context), ErrorCode::Domain));
    CHECK(fails(geo::tangent_plane(base, complex_point, context), ErrorCode::Domain));
    const geo::Surface complex_gradient{value(multiply(imaginary, x, context)), base.coordinates};
    CHECK(fails(geo::surface_normal(complex_gradient, origin, context), ErrorCode::Domain));
    CHECK(fails(geo::tangent_plane(complex_gradient, origin, context), ErrorCode::Domain));
    const auto infinite = value(infinity(InfinitySign::Positive, context));
    const auto infinite_point = value(vector({infinite, zero, zero}, context));
    CHECK(fails(geo::tangent_plane(base, infinite_point, context), ErrorCode::Domain));
    const geo::Surface infinite_gradient{value(multiply(infinite, x, context)), base.coordinates};
    CHECK(fails(geo::surface_normal(infinite_gradient, vec({1, 0, 0}, context), context), ErrorCode::Domain));
    return true;
}

bool failures_and_budgets() {
    Context context;
    const auto base = surface("x^2+y^2+z^2", context);
    const auto origin = vec({0, 0, 0}, context), point = vec({1, 0, 0}, context);
    const auto one = number(1, context);
    const auto &coordinates = base.coordinates;
    for (const auto &invalid : {
            geo::Surface{base.value, {coordinates[0], coordinates[1]}},
            geo::Surface{base.value, {coordinates[0], coordinates[0], coordinates[2]}},
            geo::Surface{base.value, {one, coordinates[1], coordinates[2]}},
            geo::Surface{origin, coordinates},
            geo::Surface{expr("relation(\"eq\",x,0)", context), coordinates}}) {
        CHECK(fails(geo::surface_normal(invalid, point, context), ErrorCode::InvalidArgument));
        CHECK(fails(geo::tangent_plane(invalid, point, context), ErrorCode::InvalidArgument));
    }
    for (const auto &invalid : {one, vec({1, 0}, context), value(matrix(1, 3, {one, one, one}, context))}) {
        CHECK(fails(geo::surface_normal(base, invalid, context), ErrorCode::InvalidArgument));
        CHECK(fails(geo::tangent_plane(base, invalid, context), ErrorCode::InvalidArgument));
    }
    auto moved = one;
    const auto retained = std::move(moved);
    CHECK(fails(geo::surface_normal(geo::Surface{moved, coordinates}, point, context), ErrorCode::InvalidArgument));
    CHECK(retained);
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(geo::surface_normal(base, origin, cancelled), ErrorCode::Cancelled));
    CHECK(fails(geo::tangent_plane(base, origin, cancelled), ErrorCode::Cancelled));
    for (int bound = 0; bound < 5; ++bound) {
        Budget budget;
        if (bound == 0) budget.max_steps = 1;
        if (bound == 1) budget.max_output_nodes = 1;
        if (bound == 2) budget.max_depth = 1;
        if (bound == 3) budget.max_expansion_terms = 2;
        if (bound == 4) budget.max_integer_bits = 1;
        Context normal_context(budget), plane_context(budget);
        CHECK(fails(geo::surface_normal(base, point, normal_context), ErrorCode::ResourceLimit));
        CHECK(fails(geo::tangent_plane(base, point, plane_context), ErrorCode::ResourceLimit));
    }
    const auto linear = surface("x", context);
    Budget output_budget;
    output_budget.max_output_nodes = 4;
    Context normal_output(output_budget), plane_output(output_budget);
    CHECK(decided(geo::surface_normal(linear, point, normal_output)).kind() == ResultKind::Value);
    CHECK(fails(geo::tangent_plane(linear, point, plane_output), ErrorCode::ResourceLimit));
    bool wrong_thread = false;
    std::thread worker([&] {
        wrong_thread = fails(geo::surface_normal(base, point, context), ErrorCode::WrongThread) &&
            fails(geo::tangent_plane(base, point, context), ErrorCode::WrongThread);
    });
    worker.join();
    CHECK(wrong_thread);
    return true;
}
} // namespace

int unit_test_geometry_surface(int, char **) {
    return sphere_and_level_sets() && indicator_measures() && huge_gradients() && final_rounding() && binary_payload() &&
        symbolic_points_and_conditions() && simultaneous_and_binders() && unresolved_and_domains() &&
        failures_and_budgets() ? 0 : 1;
}
