#include <lmcas/affine_geometry.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>
#include <lmcas/quantity.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>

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

bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto a = value(semantics::simplify(left, context));
    const auto b = value(semantics::simplify(right, context));
    return value(semantics::equivalent(a.expression(), b.expression(), context)).verdict() == Verdict::Proven;
}
bool components(const Expression &actual, const Expression &expected, Context &context) {
    if (actual.kind() != ExpressionKind::Vector || actual.child_count() != expected.child_count()) return false;
    for (std::size_t i = 0; i < actual.child_count(); ++i)
        if (!equal(value(actual.child(i)), value(expected.child(i)), context)) return false;
    return true;
}

bool exact_geometry() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto origin = vec({0, 0, 0}, context);
    const auto line = decided(geo::line_from_points(origin, vec({1, 2, 3}, context), context));
    CHECK(line.conditions.empty());
    CHECK(components(line.point, origin, context));
    CHECK(components(line.direction, vec({1, 2, 3}, context), context));
    const auto p = vec({1, 0, 2}, context), q = vec({0, 1, 2}, context), r = vec({0, 0, 2}, context);
    const auto plane = decided(geo::plane_from_points(p, q, r, context));
    CHECK(plane.conditions.empty());
    CHECK(components(plane.normal, vec({0, 0, 1}, context), context));
    CHECK(equal(plane.constant, number(2, context), context));
    for (const auto &point : {p, q, r})
        CHECK(equal(decided(geo::dot(plane.normal, point, context)).expression(), plane.constant, context));
    const geo::Line diagonal{origin, vec({1, 1, 1}, context), {}};
    const geo::Plane sum{vec({1, 1, 1}, context), number(3, context), {}};
    const auto intersection = decided(geo::line_plane_intersection(diagonal, sum, context));
    CHECK(intersection.kind() == ResultKind::Value && intersection.expression().precision() == 0);
    CHECK(components(intersection.expression(), vec({1, 1, 1}, context), context));
    CHECK(equal(decided(geo::dot(sum.normal, intersection.expression(), context)).expression(), sum.constant, context));
    const auto distance = decided(geo::point_plane_distance(vec({1, 2, 3}, context),
        geo::Plane{sum.normal, zero, {}}, context));
    const auto expected = value(divide(number(6, context), value(apply(Function::Sqrt, number(3, context), context)), context));
    CHECK(distance.expression().precision() == 0 && equal(distance.expression(), expected, context));
    CHECK(distance.expression().kind() == ExpressionKind::Divide);
    const auto nested = value(semantics::simplify(value(parse("sqrt(3+2*sqrt(2))", context)), context));
    CHECK(same_structure(nested.expression(), value(parse("1+sqrt(2)", context))));
    const geo::Line x_axis{origin, vec({1, 0, 0}, context), {}};
    const geo::Line z_line{vec({0, 1, 0}, context), vec({0, 0, 1}, context), {}};
    CHECK(equal(decided(geo::skew_lines_distance(x_axis, z_line, context)).expression(), one, context));
    CHECK(equal(decided(geo::skew_lines_distance(z_line, x_axis, context)).expression(), one, context));
    CHECK(equal(decided(geo::skew_lines_distance(x_axis,
        geo::Line{origin, z_line.direction, {}}, context)).expression(), zero, context));
    const geo::Plane scaled{vec({-2, -2, -2}, context), zero, {}};
    CHECK(equal(decided(geo::point_plane_distance(vec({1, 2, 3}, context), scaled, context)).expression(), expected, context));
    const auto half_pi = value(apply(Function::Acos, zero, context));
    CHECK(equal(decided(geo::angle(vec({1, 0}, context), vec({0, 2}, context), context)).expression(), half_pi, context));
    CHECK(equal(decided(geo::angle(vec({1, 2}, context), vec({2, 4}, context), context)).expression(), zero, context));
    CHECK(equal(decided(geo::angle(vec({1}, context), vec({-1}, context), context)).expression(),
        value(apply(Function::Acos, number(-1, context), context)), context));
    CHECK(equal(decided(geo::dihedral_angle(sum, scaled, context)).expression(), zero, context));
    CHECK(equal(decided(geo::dihedral_angle(geo::Plane{x_axis.direction, zero, {}},
        geo::Plane{z_line.direction, one, {}}, context)).expression(), half_pi, context));
    return true;
}

bool circle_and_line() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto circle = value(parse("-2*((x-1)^2+(y+1)^2-3)", context));
    const auto secant = decided(geo::circle_line_intersection(circle, value(parse("2*x-4", context)), x, y, context));
    CHECK(secant.conditions.empty() && secant.points.size() == 2 && secant.multiplicity() == 1);
    const auto low = value(parse("-1-sqrt(2)", context)), high = value(parse("-1+sqrt(2)", context));
    const auto a = value(secant.points[0].child(1)), b = value(secant.points[1].child(1));
    CHECK((equal(a, low, context) && equal(b, high, context)) || (equal(a, high, context) && equal(b, low, context)));
    for (const auto &point : secant.points) CHECK(equal(value(point.child(0)), number(2, context), context));

    const auto unit = value(parse("x^2+y^2-1", context));
    const auto tangent = decided(geo::circle_line_intersection(unit, value(parse("3*x+4*y+5", context)), x, y, context));
    CHECK(tangent.points.size() == 1 && tangent.multiplicity() == 2);
    CHECK(equal(value(tangent.points[0].child(0)), value(parse("-3/5", context)), context));
    CHECK(equal(value(tangent.points[0].child(1)), value(parse("-4/5", context)), context));
    CHECK(fails(geo::circle_line_intersection(unit, number(0, context), x, y, context), ErrorCode::Domain));
    CHECK(fails(geo::circle_line_intersection(value(parse("x^2+y^2", context)), x, x, y, context), ErrorCode::Domain));
    CHECK(fails(geo::circle_line_intersection(value(parse("x^2+2*y^2-1", context)), y, x, y, context), ErrorCode::Domain));
    return true;
}

bool segments_and_parabolas() {
    Context context;
    const auto a = vec({1, 1}, context), b = vec({4, 4}, context);
    const auto p = vec({1, 3}, context);
    const auto interior = decided(geo::closest_on_segment(p, a, b, context));
    CHECK(interior.conditions.empty() && components(interior.point, vec({2, 2}, context), context));
    CHECK(equal(interior.distance, value(parse("sqrt(2)", context)), context));
    const auto exterior = decided(geo::closest_on_segment(vec({6, 5}, context), a, b, context));
    CHECK(components(exterior.point, b, context) && equal(exterior.distance, value(parse("sqrt(5)", context)), context));
    const auto singleton = decided(geo::closest_on_segment(p, a, a, context));
    CHECK(components(singleton.point, a, context) && equal(singleton.distance, number(2, context), context));
    CHECK(fails(geo::closest_on_segment(p, a, vec({0}, context), context), ErrorCode::InvalidArgument));

    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto equation = value(relations::relation(RelationOp::Equal, value(parse("(x-2)^2", context)),
        value(parse("-4*(y+3)", context)), context));
    const auto vertical = decided(geo::parabola(equation, x, y, context));
    CHECK(vertical.conditions.empty() && components(vertical.focus, vec({2, -4}, context), context));
    CHECK(vertical.directrix.relation_op() == RelationOp::Equal);
    CHECK(equal(value(vertical.directrix.child(0)), y, context));
    CHECK(equal(value(vertical.directrix.child(1)), number(-2, context), context));
    const auto rotated = decided(geo::parabola(value(parse("(x-y)^2-8*(x+y)", context)), x, y, context));
    CHECK(components(rotated.focus, vec({1, 1}, context), context));
    CHECK(equal(value(rotated.directrix.child(0)), value(parse("x+y", context)), context));
    CHECK(equal(value(rotated.directrix.child(1)), number(-2, context), context));
    for (const char *source : {"x^2-y^2-1", "x^2+y^2-1", "(x+y)^2-1"})
        CHECK(fails(geo::parabola(value(parse(source, context)), x, y, context), ErrorCode::Domain));
    return true;
}

bool stored_values() {
    Budget aggregate_budget;
    // One context charges both precision runs and their large-integer certificates.
    aggregate_budget.max_steps = 100'000'000;
    Context context(aggregate_budget);
    const auto zero = number(0, context), one = number(1, context);
    const auto origin = vec({0, 0, 0}, context);
    const auto pi = value(exact("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647", context));
    for (const auto precision : {15, 100}) {
        const auto huge = value(approximate(value(exact("1e1000", context)), precision, context));
        const auto tiny = value(approximate(value(exact("1e-1000", context)), precision, context));
        const auto negative = value(negate(huge, context));
        const auto along_x = value(vector({huge, zero, zero}, context));
        const auto tiny_x = value(vector({tiny, zero, zero}, context));
        const auto tiny_intersection = decided(geo::line_plane_intersection(
            geo::Line{origin, tiny_x, {}}, geo::Plane{tiny_x, tiny, {}}, context)).expression();
        CHECK(value(tiny_intersection.child(0)).precision() == precision);
        CHECK(value(numeric_equal(value(tiny_intersection.child(0)), one, context)));
        const auto point = value(vector({huge, negative, zero}, context));
        const geo::Plane cancelling{vec({2, 2, 0}, context), zero, {}};
        const auto intersection = decided(geo::line_plane_intersection(
            geo::Line{point, vec({1, 0, 0}, context), {}}, cancelling, context)).expression();
        CHECK(value(numeric_equal(value(intersection.child(0)), huge, context)));
        CHECK(value(numeric_equal(value(intersection.child(1)), negative, context)));
        const auto cancelled = decided(geo::point_plane_distance(point, cancelling, context)).expression();
        CHECK(cancelled.precision() == precision && value(numeric_equal(cancelled, zero, context)));
        const auto update = decided(geo::line_plane_intersection(
            geo::Line{value(vector({negative, zero, zero}, context)), vec({2, 0, 0}, context), {}},
            geo::Plane{vec({1, 0, 0}, context), huge, {}}, context)).expression();
        CHECK(value(numeric_equal(value(update.child(0)), huge, context)));
        const auto distance = decided(geo::point_plane_distance(vec({1, 0, 0}, context),
            geo::Plane{along_x, zero, {}}, context)).expression();
        CHECK(distance.precision() == precision && value(numeric_equal(distance, one, context)));
        const auto skew = decided(geo::skew_lines_distance(geo::Line{origin, along_x, {}},
            geo::Line{vec({0, 1, 0}, context), value(vector({zero, zero, huge}, context)), {}}, context)).expression();
        CHECK(skew.precision() == precision && value(numeric_equal(skew, one, context)));
        const auto near_y = value(vector({zero, one, tiny}, context));
        const auto small_cross = decided(geo::skew_lines_distance(
            geo::Line{origin, vec({1, 0, 0}, context), {}},
            geo::Line{vec({0, 1, 0}, context), near_y, {}}, context)).expression();
        CHECK(small_cross.precision() == precision && value(numeric_equal(small_cross, tiny, context)));
        const auto extreme = decided(geo::skew_lines_distance(
            geo::Line{value(vector({zero, negative, zero}, context)), vec({1, 0, 0}, context), {}},
            geo::Line{value(vector({zero, huge, zero}, context)), near_y, {}}, context)).expression();
        CHECK(extreme.precision() == precision && value(numeric_equal(extreme, number(2, context), context)));
        const auto angle = decided(geo::angle(along_x, value(vector({zero, huge, zero}, context)), context)).expression();
        const auto expected_angle = value(round_result(value(divide(pi, number(2, context), context)), precision, context));
        CHECK(angle.precision() == precision && value(numeric_equal(angle, expected_angle, context)));
        const auto constructed = decided(geo::line_from_points(value(vector({negative, zero, zero}, context)),
            value(vector({huge, zero, zero}, context)), context));
        CHECK(value(constructed.direction.child(0)).precision() == precision);
        CHECK(value(numeric_equal(value(constructed.direction.child(0)), value(multiply(number(2, context), huge, context)), context)));
        const auto plane = decided(geo::plane_from_points(origin, along_x,
            value(vector({zero, huge, zero}, context)), context));
        CHECK(value(plane.normal.child(2)).precision() == precision);
        CHECK(value(numeric_equal(value(plane.normal.child(2)), value(approximate(value(exact("1e2000", context)), precision, context)), context)));
        // The determinant is one, despite cancellation beyond the input precision.
        const auto scale = value(exact(precision == 15 ? "1e8" : "1e60", context));
        const auto next = value(approximate(value(add(scale, one, context)), precision, context));
        const auto after = value(add(value(add(scale, one, context)), one, context));
        const auto a = value(vector({next, scale, zero}, context));
        const auto b = value(vector({after, next, zero}, context));
        const auto narrow = decided(geo::plane_from_points(origin, a, b, context));
        CHECK(value(numeric_equal(value(narrow.normal.child(2)), one, context)));
        const auto height = decided(geo::skew_lines_distance(geo::Line{origin, a, {}},
            geo::Line{vec({0, 0, 1}, context), b, {}}, context)).expression();
        CHECK(height.precision() == precision && value(numeric_equal(height, one, context)));
        const auto shifted = decided(geo::plane_from_points(vec({1, 2, 1}, context),
            value(vector({value(approximate(after, precision, context)), after, one}, context)),
            value(vector({one, value(add(after, one, context)), value(add(scale, one, context))}, context)), context));
        CHECK(shifted.constant.precision() == precision && value(numeric_equal(shifted.constant, one, context)));
    }
    const auto binary = value(import_binary64(0.1, context));
    const auto decimal = value(exact("0.1", context));
    const auto residual = decided(geo::point_plane_distance(value(vector({binary, zero, zero}, context)),
        geo::Plane{vec({1, 0, 0}, context), decimal, {}}, context)).expression();
    const auto expected = value(round_result(value(rational(one, value(exact("180143985094819840", context)), context)), binary.precision(), context));
    CHECK(value(numeric_equal(residual, expected, context)));
    const auto high_constant = value(approximate(one, 100, context));
    const auto mixed = decided(geo::dihedral_angle(geo::Plane{vec({1, 0, 0}, context), binary, {}},
        geo::Plane{vec({0, 1, 0}, context), high_constant, {}}, context)).expression();
    CHECK(mixed.precision() == 100);
    return true;
}

bool quantity_coefficients() {
    Context context;
    const auto one = number(1, context);
    const auto huge = value(approximate(value(exact("1e30", context)), 15, context));
    const auto positive = value(units::quantity(huge, "m", context));
    const auto negative = value(units::quantity(value(negate(huge, context)), "m", context));
    const auto unit = value(units::quantity(one, "m", context));
    const auto zero = value(units::quantity(number(0, context), "m", context));
    const auto point = value(vector({positive, unit, negative}, context));
    const auto result = decided(geo::point_plane_distance(point,
        geo::Plane{vec({1, 1, 1}, context), zero, {}}, context));
    CHECK(result.expression().kind() == ExpressionKind::Quantity);
    const auto dimension = value(units::dimension_of(result.expression(), context));
    const auto expected_dimension = value(units::dimension_of(unit, context));
    CHECK(dimension && expected_dimension && units::same_structure(*dimension, *expected_dimension));
    const auto coefficient = value(units::strip_display(result.expression(), context));
    const auto expected = value(round_result(value(divide(one,
        value(apply(Function::Sqrt, number(3, context), context)), context)), 15, context));
    CHECK(coefficient.precision() == 15 && value(numeric_equal(coefficient, expected, context)));
    return true;
}

bool conditions_and_complex_offsets() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto x = value(symbol("x", context)), t = value(symbol("t", context));
    const auto origin = vec({0, 0, 0}, context);
    const auto direction = value(vector({x, zero, zero}, context));
    const auto line = decided(geo::line_from_points(origin, direction, context));
    CHECK(!line.conditions.empty());
    const auto conditional = decided(geo::line_plane_intersection(line,
        geo::Plane{vec({1, 0, 0}, context), t, {}}, context));
    CHECK(conditional.kind() == ResultKind::Conditional);
    CHECK(components(value(substitute(conditional.expression(), value(rule(t, one, context)), context)),
        vec({1, 0, 0}, context), context));
    auto assumptions = value(Assumptions::create({{x, Property::Real}, {x, Property::Nonzero}}, context));
    Context regular({}, {}, std::move(assumptions));
    const auto valid = decided(geo::line_plane_intersection(line, geo::Plane{vec({1, 0, 0}, context), one, {}}, regular));
    CHECK(valid.kind() == ResultKind::Value && components(valid.expression(), vec({1, 0, 0}, context), regular));
    auto singular_assumptions = value(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context singular({}, {}, std::move(singular_assumptions));
    CHECK(fails(geo::line_plane_intersection(line, geo::Plane{vec({1, 0, 0}, context), one, {}}, singular), ErrorCode::Domain));
    const auto inverse = value(divide(one, x, context));
    const auto retained = decided(geo::point_plane_distance(value(vector({inverse, zero, zero}, context)),
        geo::Plane{vec({0, 1, 0}, context), zero, {}}, context));
    CHECK(retained.kind() == ResultKind::Conditional && equal(retained.expression(), zero, context));
    const geo::Plane declared{vec({1, 0, 0}, context), zero, {{t, Property::Positive}}};
    const auto retained_declaration = decided(geo::point_plane_distance(origin, declared, context));
    CHECK(retained_declaration.kind() == ResultKind::Conditional && !retained_declaration.conditions().empty());
    const auto imaginary = value(complex(zero, one, context));
    const auto complex_point = value(vector({imaginary, zero, zero}, context));
    CHECK(equal(decided(geo::point_plane_distance(complex_point,
        geo::Plane{vec({1, 0, 0}, context), zero, {}}, context)).expression(), one, context));
    CHECK(components(decided(geo::line_plane_intersection(geo::Line{origin, vec({1, 0, 0}, context), {}},
        geo::Plane{vec({1, 0, 0}, context), imaginary, {}}, context)).expression(), complex_point, context));
    const auto shifted = value(vector({value(add(imaginary, one, context)), zero, zero}, context));
    CHECK(components(decided(geo::line_from_points(complex_point, shifted, context)).direction, vec({1, 0, 0}, context), context));
    CHECK(fails(geo::angle(complex_point, vec({1, 0, 0}, context), context), ErrorCode::Domain));
    const auto unresolved = value(add(value(approximate(one, 15, context)), x, context));
    CHECK(!value(geo::line_from_points(origin, value(vector({unresolved, zero, zero}, context)), context)));
    // No integration parameter is introduced or captured by the affine formula.
    const auto bound = value(substitute(conditional.expression(),
        std::vector<Rule>{value(rule(x, number(2, context), context)), value(rule(t, number(7, context), context))}, context));
    CHECK(components(bound, vec({7, 0, 0}, context), context));
    return true;
}

bool scoped_conditions() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto x = value(symbol("x", context));
    const auto function = value(symbolic_function("f", 1, context));
    const auto fx = value(apply(function, {x}, context));
    const auto first = value(sets::interval(zero, one, true, true, context));
    const auto second = value(sets::interval(number(2, context), number(3, context), true, true, context));
    const semantics::Condition continuous{fx, Property::Continuous, true,
        semantics::FunctionalScope{x, first}};
    const semantics::Condition discontinuous{fx, Property::Continuous, false,
        semantics::FunctionalScope{x, second}};
    const auto origin = vec({0, 0, 0}, context), direction = vec({1, 0, 0}, context);
    const geo::Plane plane{direction, zero, {continuous, discontinuous, continuous}};
    const auto distance = decided(geo::point_plane_distance(origin, plane, context));
    CHECK(distance.kind() == ResultKind::Conditional);
    CHECK(distance.conditions().size() == 2);
    CHECK(semantics::same_structure(distance.conditions()[0], continuous));
    CHECK(semantics::same_structure(distance.conditions()[1], discontinuous));
    const geo::Line line{origin, direction, {discontinuous}};
    const auto intersection = decided(geo::line_plane_intersection(line,
        geo::Plane{direction, one, {continuous}}, context));
    CHECK(intersection.kind() == ResultKind::Conditional);
    CHECK(intersection.conditions().size() == 2);
    CHECK(semantics::same_structure(intersection.conditions()[0], discontinuous));
    CHECK(semantics::same_structure(intersection.conditions()[1], continuous));

    const auto facts = value(Assumptions::create({continuous, discontinuous}, context));
    Context declared({}, {}, facts);
    CHECK(decided(geo::point_plane_distance(origin, plane, declared)).kind() == ResultKind::Value);
    auto opposite = continuous;
    opposite.truth = false;
    CHECK(fails(geo::point_plane_distance(origin,
        geo::Plane{direction, zero, {continuous, opposite}}, context), ErrorCode::Domain));
    CHECK(fails(geo::point_plane_distance(origin,
        geo::Plane{direction, zero, {opposite}}, declared), ErrorCode::Domain));

    Budget budget;
    budget.max_output_nodes = 10;
    Context limited(budget);
    CHECK(fails(geo::point_plane_distance(origin, plane, limited), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(geo::point_plane_distance(origin, plane, cancelled), ErrorCode::Cancelled));
    return true;
}

bool failures_and_budgets() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto origin = vec({0, 0, 0}, context), x = vec({1, 0, 0}, context), y = vec({0, 1, 0}, context);
    const geo::Line line{origin, x, {}};
    const geo::Plane plane{x, one, {}};
    CHECK(fails(geo::line_from_points(origin, origin, context), ErrorCode::Domain));
    CHECK(fails(geo::plane_from_points(origin, x, vec({2, 0, 0}, context), context), ErrorCode::Domain));
    CHECK(fails(geo::line_plane_intersection(geo::Line{origin, origin, {}}, plane, context), ErrorCode::Domain));
    CHECK(fails(geo::line_plane_intersection(line, geo::Plane{y, one, {}}, context), ErrorCode::Domain));
    CHECK(fails(geo::line_plane_intersection(line, geo::Plane{y, zero, {}}, context), ErrorCode::Domain));
    CHECK(fails(geo::point_plane_distance(origin, geo::Plane{origin, one, {}}, context), ErrorCode::Domain));
    CHECK(fails(geo::skew_lines_distance(line, geo::Line{y, x, {}}, context), ErrorCode::Domain));
    CHECK(fails(geo::dihedral_angle(plane, geo::Plane{origin, zero, {}}, context), ErrorCode::Domain));
    CHECK(fails(geo::angle(origin, x, context), ErrorCode::Domain));
    CHECK(fails(geo::angle(vec({}, context), vec({}, context), context), ErrorCode::Domain));
    CHECK(fails(geo::angle(x, vec({1, 0}, context), context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::line_from_points(vec({1, 0}, context), origin, context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::plane_from_points(origin, x, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::point_plane_distance(origin, geo::Plane{x, x, {}}, context), ErrorCode::InvalidArgument));
    auto moved = x;
    const auto retained = std::move(moved);
    CHECK(fails(geo::angle(moved, retained, context), ErrorCode::InvalidArgument));
    const auto infinite = value(infinity(InfinitySign::Positive, context));
    CHECK(fails(geo::point_plane_distance(value(vector({infinite, zero, zero}, context)), plane, context), ErrorCode::Domain));
    const auto imaginary = value(complex(zero, one, context));
    CHECK(fails(geo::point_plane_distance(origin, geo::Plane{value(vector({imaginary, zero, zero}, context)), one, {}}, context), ErrorCode::Domain));
    CHECK(fails(geo::point_plane_distance(origin, geo::Plane{x, one, {{zero, Property::Nonzero}}}, context), ErrorCode::Domain));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(geo::line_from_points(origin, x, cancelled), ErrorCode::Cancelled));
    CHECK(fails(geo::plane_from_points(origin, x, y, cancelled), ErrorCode::Cancelled));
    CHECK(fails(geo::dihedral_angle(plane, plane, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_steps = 3;
    Context steps(budget);
    CHECK(fails(geo::line_plane_intersection(line, plane, steps), ErrorCode::ResourceLimit));
    budget = Budget{};
    budget.max_output_nodes = 7;
    Context output(budget);
    CHECK(fails(geo::line_from_points(origin, x, output), ErrorCode::ResourceLimit));
    budget = Budget{};
    budget.max_expansion_terms = 2;
    Context terms(budget);
    CHECK(fails(geo::point_plane_distance(origin, plane, terms), ErrorCode::ResourceLimit));
    const auto large = value(exact("1180591620717411303424", context));
    const geo::Plane large_plane{value(vector({large, zero, zero}, context)), one, {}};
    budget = Budget{};
    budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(fails(geo::point_plane_distance(origin, large_plane, bits), ErrorCode::ResourceLimit));
    bool wrong_thread = false;
    std::thread other([&] { wrong_thread = fails(geo::angle(x, y, context), ErrorCode::WrongThread); });
    other.join();
    CHECK(wrong_thread);
    return true;
}
} // namespace

int unit_test_geometry_affine(int, char **) {
    return exact_geometry() && circle_and_line() && segments_and_parabolas() && stored_values() && quantity_coefficients() &&
        conditions_and_complex_offsets() && scoped_conditions() && failures_and_budgets() ? 0 : 1;
}
