#include <lmcas/vector_integrals.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/text.hpp>

#include <array>
#include <cstdio>
#include <thread>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using OptionalResult = Outcome<std::optional<semantics::Result>>;

template<class T>
static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

static bool equal(const Expression &a, const Expression &b, Context &context) {
    const auto proof = take(semantics::equivalent(a, b, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}

static bool value(const OptionalResult &result, const Expression &expected, Context &context) {
    const bool matches = result && result.value() && result.value()->kind() == ResultKind::Value &&
        result.value()->conditions().empty() && equal(result.value()->expression(), expected, context);
    if (!matches) {
        if (!result) std::fprintf(stderr, "integral failed: %s\n", result.error().message);
        else if (!result.value()) std::fprintf(stderr, "integral unsupported\n");
        else std::fprintf(stderr, "integral kind %d, conditions %zu: %s; expected %s\n",
            static_cast<int>(result.value()->kind()), result.value()->conditions().size(),
            take(display(result.value()->expression(), context)).c_str(), take(display(expected, context)).c_str());
    }
    return matches;
}

static bool value(const Outcome<semantics::Result> &result, const Expression &expected, Context &context) {
    return result && result.value().kind() == ResultKind::Value && result.value().conditions().empty() &&
        equal(result.value().expression(), expected, context);
}

static bool contains(const Expression &value, ExpressionKind kind) {
    if (value.kind() == kind) return true;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (contains(take(value.child(i)), kind)) return true;
    return false;
}

static bool unresolved(const OptionalResult &result) {
    return result && result.value() && result.value()->kind() == ResultKind::Unevaluated &&
        result.value()->conditions().empty() && result.value()->expression().kind() == ExpressionKind::Integral;
}

static Expression elementary(unsigned index, Expression x, Context &context) {
    if (index < 3) return take(power(x, take(integer(index + 1, context)), context));
    return take(apply(index == 3 ? Function::Sin : index == 4 ? Function::Cos : Function::Exp, x, context));
}

// Independently specified primitives, not calls to the integration owner.
static Expression primitive(unsigned index, Expression x, Context &context) {
    if (index < 3) {
        auto exponent = take(integer(index + 2, context));
        return take(divide(take(power(x, exponent, context)), exponent, context));
    }
    if (index == 3) return take(negate(take(apply(Function::Cos, x, context)), context));
    return take(apply(index == 4 ? Function::Sin : Function::Exp, x, context));
}

static int separability() {
    const std::array<std::array<int, 2>, 3> bounds{{{0, 1}, {1, 2}, {-1, 1}}};
    std::size_t verified = 0;
    for (unsigned f = 0; f < 6; ++f) {
        for (unsigned g = 0; g < 6; ++g) {
            for (const auto &bx : bounds) {
                for (const auto &by : bounds) {
                    Context context({}, NumericalPolicy{100});
                    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
                    const auto xl = take(integer(bx[0], context)), xu = take(integer(bx[1], context));
                    const auto yl = take(integer(by[0], context)), yu = take(integer(by[1], context));
                    const auto body = take(multiply(elementary(f, x, context), elementary(g, y, context), context));
                    const auto result = calculus::integrate_multiple(body, {{x, xl, xu}, {y, yl, yu}}, context);
                    if (!result || result.value().kind() != ResultKind::Value)
                        std::fprintf(stderr, "separable f=%u g=%u x=[%d,%d] y=[%d,%d]: %s\n",
                            f, g, bx[0], bx[1], by[0], by[1], result ? "unresolved" : result.error().message);
                    CHECK(result && result.value().kind() == ResultKind::Value);
                    CHECK(result.value().conditions().empty());
                    const auto ix = take(subtract(primitive(f, xu, context), primitive(f, xl, context), context));
                    const auto iy = take(subtract(primitive(g, yu, context), primitive(g, yl, context), context));
                    const auto expected = take(multiply(ix, iy, context));
                    const auto actual_number = take(round_result(result.value().expression(), 100, context));
                    const auto expected_number = take(round_result(expected, 100, context));
                    const auto error = take(apply(Function::Abs, take(subtract(actual_number, expected_number, context)), context));
                    CHECK(take(numeric_compare(error, take(exact("1e-90", context)), context)) <= 0);
                    ++verified;
                }
            }
        }
    }
    CHECK(verified == 324);
    return 0;
}

int main() {
    try {
        Context context;
        const auto zero = take(integer(0, context)), one = take(integer(1, context));
        const auto two = take(integer(2, context)), three = take(integer(3, context));
        const auto six = take(integer(6, context));
        const auto minus_one = take(integer(-1, context)), minus_two = take(integer(-2, context));
        const auto half = take(rational(one, two, context));
        const auto x = take(symbol("x", context)), y = take(symbol("y", context)), z = take(symbol("z", context));
        const auto t = take(symbol("t", context)), u = take(symbol("u", context)), v = take(symbol("v", context));
        const auto a = take(symbol("a", context)), b = take(symbol("b", context)), c = take(symbol("c", context));
        const std::vector<Expression> xy{x, y}, xyz{x, y, z};
        const IntegrationDomain unit_t{t, zero, one}, unit_u{u, zero, one}, unit_v{v, zero, one};
        const IntegrationDomain unit_x{x, zero, one}, unit_y{y, zero, one}, unit_z{z, zero, one};
        const auto vec = [&](std::initializer_list<Expression> entries) { return take(vector(entries, context)); };
        const auto mul = [&](Expression l, Expression r) { return take(multiply(l, r, context)); };
        const auto sq = [&](Expression q) { return take(power(q, two, context)); };
        const auto neg = [&](Expression q) { return take(negate(q, context)); };
        const auto pi = take(apply(Function::Acos, minus_one, context));
        const auto two_pi = mul(two, pi);
        const auto cos_t = take(apply(Function::Cos, t, context));
        const auto sin_t = take(apply(Function::Sin, t, context));
        const auto line = vec({t, mul(two, t)}), diagonal = vec({t, t});
        const auto circle = vec({cos_t, sin_t});
        const auto plane = vec({u, v, zero});
        const auto normal = vec({zero, zero, one});
        const auto gradient = vec({mul(two, x), mul(two, y)});
        const auto rotation = vec({y, neg(x), zero});

        // Historical scalar and vector line integrals, with exact certificates.
        const auto root_five = take(apply(Function::Sqrt, take(integer(5, context)), context));
        CHECK(value(calculus::curve_integral_scalar(one, xy, line, unit_t, context), root_five, context));
        CHECK(value(calculus::curve_integral_scalar(one, xy, circle, {t, zero, two_pi}, context), two_pi, context));
        CHECK(value(calculus::curve_integral_vector(gradient, xy, diagonal, unit_t, context), two, context));
        CHECK(value(calculus::curve_integral_vector(vec({y, neg(x)}), xy, vec({t, zero}), unit_t, context), zero, context));
        CHECK(value(calculus::curve_integral_vector(vec({one, zero, zero}), xyz, vec({t, zero, zero}),
                                                   {t, zero, three}, context), three, context));
        CHECK(value(calculus::curve_integral_vector(gradient, xy, diagonal, {t, one, zero}, context), minus_two, context));
        CHECK(value(calculus::curve_integral_scalar(one, xy, line, {t, one, zero}, context), neg(root_five), context));
        CHECK(value(calculus::curve_integral_scalar(one, xy, vec({one, zero}), unit_t, context), zero, context));
        CHECK(value(calculus::curve_integral_scalar(x, xy, vec({t, zero}), unit_t, context), half, context));

        // Coordinate substitutions must not feed one replacement into another.
        CHECK(value(calculus::curve_integral_vector(vec({y, x}), xy, vec({x, sq(x)}),
                                                   {x, zero, one}, context), one, context));
        const auto nested_field = take(integral(y, {t, zero, one}, context));
        CHECK(value(calculus::curve_integral_scalar(nested_field, xy, vec({zero, t}), unit_t, context), half, context));

        // Surface normals, scalar Jacobians, degenerate maps and orientation.
        CHECK(value(calculus::surface_integral_scalar(one, xyz, plane, unit_u, unit_v, context), one, context));
        CHECK(value(calculus::surface_integral_vector(normal, xyz, plane, unit_u, unit_v, context), one, context));
        CHECK(value(calculus::surface_integral_vector(vec({one, zero, zero}), xyz, plane, unit_u, unit_v, context), zero, context));
        CHECK(value(calculus::surface_integral_vector(normal, xyz, plane, unit_v, unit_u, context), minus_one, context));
        CHECK(value(calculus::surface_integral_scalar(one, xyz, plane, unit_v, unit_u, context), one, context));
        CHECK(value(calculus::surface_integral_scalar(one, xyz, plane, {u, one, zero}, unit_v, context), minus_one, context));
        CHECK(value(calculus::surface_integral_scalar(one, xyz, vec({zero, zero, zero}), unit_u, unit_v, context), zero, context));
        CHECK(value(calculus::surface_integral_scalar(one, xyz, plane, unit_u, {v, zero, u}, context), half, context));
        CHECK(value(calculus::surface_integral_vector(vec({zero, zero, x}), xyz, plane,
                                                     unit_u, {v, zero, u}, context), take(rational(one, three, context)), context));
        const auto slanted = vec({u, v, take(add(u, v, context))});
        CHECK(value(calculus::surface_integral_scalar(one, xyz, slanted, unit_u, unit_v, context),
                    take(apply(Function::Sqrt, three, context)), context));

        CHECK(value(calculus::greens_theorem(vec({zero, x}), xy, unit_x, unit_y, context), one, context));
        CHECK(value(calculus::greens_theorem(vec({y, x}), xy, {x, zero, two}, {y, zero, three}, context), zero, context));
        CHECK(value(calculus::greens_theorem(vec({neg(sq(y)), sq(x)}), xy, unit_x, unit_y, context), two, context));
        CHECK(value(calculus::greens_theorem(vec({zero, x}), xy, unit_x, {y, zero, x}, context), half, context));
        CHECK(value(calculus::greens_theorem_area(circle, {t, zero, two_pi}, context), pi, context));
        CHECK(value(calculus::greens_theorem_area(vec({mul(two, cos_t), mul(three, sin_t)}),
                                                 {t, zero, two_pi}, context), mul(six, pi), context));
        CHECK(value(calculus::greens_theorem_area(circle, {t, two_pi, zero}, context), neg(pi), context));
        CHECK(value(calculus::greens_theorem_area(vec({cos_t, neg(sin_t)}), {t, zero, two_pi}, context), neg(pi), context));
        // The API computes the signed formula, not a closedness certificate.
        CHECK(value(calculus::greens_theorem_area(vec({t, sq(t)}), unit_t, context), take(rational(one, six, context)), context));

        const std::vector<IntegrationDomain> cube{unit_x, unit_y, unit_z};
        CHECK(value(calculus::divergence_theorem(vec({one, zero, zero}), xyz, cube, context), zero, context));
        CHECK(value(calculus::divergence_theorem(vec({x, y, z}), xyz, cube, context), three, context));
        CHECK(value(calculus::divergence_theorem(vec({sq(x), sq(y), sq(z)}), xyz, cube, context), three, context));
        CHECK(value(calculus::divergence_theorem(vec({x, y, z}), xyz,
                    {{x, zero, one}, {y, zero, x}, {z, zero, y}}, context), half, context));
        CHECK(value(calculus::stokes_theorem(rotation, xyz, plane, unit_u, unit_v, context), minus_two, context));
        CHECK(value(calculus::stokes_theorem(rotation, xyz, plane, unit_v, unit_u, context), two, context));
        CHECK(value(calculus::stokes_theorem(vec({mul(two, x), mul(two, y), mul(two, z)}), xyz,
                                           plane, unit_u, unit_v, context), zero, context));
        CHECK(value(calculus::stokes_theorem(vec({zero, zero, x}), xyz, plane, unit_u, unit_v, context), zero, context));
        CHECK(value(calculus::stokes_theorem(vec({zero, zero, mul(a, b)}), {a, b, c},
                                           vec({zero, u, v}), unit_u, unit_v, context), zero, context));
        CHECK(value(calculus::stokes_theorem(vec({zero, zero, a}), {a, b, c},
                                           vec({u, zero, v}), unit_u, unit_v, context), one, context));

        // Independent boundary circulation certificate for Stokes/Green.
        const auto edge = [&](Expression path) {
            return take(calculus::curve_integral_vector(vec({y, neg(x)}), xy, path, unit_t, context)).value().expression();
        };
        auto circulation = take(add(edge(vec({t, zero})), edge(vec({one, t})), context));
        circulation = take(add(circulation, edge(vec({take(subtract(one, t, context)), one})), context));
        circulation = take(add(circulation, edge(vec({zero, take(subtract(one, t, context))})), context));
        CHECK(equal(circulation, minus_two, context));

        // Nested binders retain application order and lexical bounds.
        CHECK(value(calculus::integrate_multiple(one, {{x, zero, two}, {y, zero, three}}, context), six, context));
        CHECK(value(calculus::integrate_multiple(one, {{t, zero, one}, unit_z, unit_y, unit_x}, context), one, context));
        CHECK(value(calculus::integrate_multiple(y, {{y, zero, x}, unit_x}, context), take(rational(one, six, context)), context));
        CHECK(value(calculus::integrate_multiple(x, {{x, zero, x}, unit_x}, context), take(rational(one, six, context)), context));
        CHECK(value(calculus::integrate_multiple(take(add(one, one, context)), {}, context), two, context));
        CHECK(value(calculus::integrate_multiple(zero, {unit_x, unit_y}, context), zero, context));
        const auto outer_free = calculus::integrate_multiple(x, {{x, zero, x}}, context);
        CHECK(outer_free && outer_free.value().kind() == ResultKind::Conditional);
        bool real_endpoint = false;
        for (const auto &condition : outer_free.value().conditions())
            real_endpoint |= same_structure(condition.subject, x) && condition.property == Property::Real;
        CHECK(real_endpoint);
        CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);
        CHECK(take(semantics::query(t, Property::Real, context)).verdict() == Verdict::Undetermined);
        const auto uncertain_singleton = calculus::integrate_multiple(
            take(apply(Function::Sqrt, a, context)), {{x, b, b}}, context);
        CHECK(uncertain_singleton && uncertain_singleton.value().kind() != ResultKind::Value);

        const auto parameter_field = calculus::curve_integral_scalar(a, xy, vec({t, zero}), unit_t, context);
        CHECK(parameter_field && parameter_field.value() && parameter_field.value()->kind() == ResultKind::Conditional);
        CHECK(!parameter_field.value()->conditions().empty());
        for (const auto &condition : parameter_field.value()->conditions()) {
            const auto free = take(free_variables(condition.subject, context));
            for (const auto &variable : free) CHECK(!same_structure(variable, t));
        }
        const auto real_a = take(Assumptions::create({{a, Property::Real}}, context));
        Context assumed({}, {}, real_a);
        CHECK(value(calculus::curve_integral_scalar(a, xy, vec({t, zero}), unit_t, assumed), a, assumed));

        // Whole-domain checks precede derivative cancellation.
        const auto reciprocal_x = take(divide(one, x, context));
        const auto reciprocal_y = take(divide(one, y, context));
        const auto undefined_singleton = calculus::integrate_multiple(reciprocal_x, {{x, zero, zero}}, context);
        CHECK(!undefined_singleton && undefined_singleton.error().code == ErrorCode::Domain);
        CHECK(value(calculus::curve_integral_scalar(reciprocal_x, xy, vec({t, zero}), {t, one, two}, context),
                    take(apply(Function::Ln, two, context)), context));
        CHECK(value(calculus::stokes_theorem(vec({zero, reciprocal_x, zero}), xyz, plane,
                                           {u, one, two}, unit_v, context), neg(half), context));
        const auto pole_curve = calculus::curve_integral_scalar(reciprocal_x, xy, vec({t, zero}), {t, minus_one, one}, context);
        CHECK(!pole_curve && pole_curve.error().code == ErrorCode::Domain);
        const auto pole_stokes = calculus::stokes_theorem(vec({reciprocal_x, zero, zero}), xyz, plane,
                                                         {u, minus_one, one}, unit_v, context);
        CHECK(!pole_stokes && pole_stokes.error().code == ErrorCode::Domain);
        const auto pole_divergence = calculus::divergence_theorem(vec({reciprocal_y, zero, zero}), xyz,
                                                                {unit_x, {y, minus_one, one}, unit_z}, context);
        CHECK(!pole_divergence && pole_divergence.error().code == ErrorCode::Domain);
        const auto uncertain_pole = take(divide(one, take(subtract(x, a, context)), context));
        const auto uncertain = calculus::curve_integral_scalar(uncertain_pole, xy, vec({t, zero}), unit_t, context);
        CHECK(unresolved(uncertain));
        CHECK(contains(uncertain.value()->expression(), ExpressionKind::Divide));
        const auto unresolved_multiple = take(calculus::integrate_multiple(take(apply(Function::Sin, sq(x), context)),
                                                                           {unit_x, unit_y}, context));
        CHECK(unresolved_multiple.kind() == ResultKind::Unevaluated);
        CHECK(unresolved_multiple.conditions().empty());
        CHECK(unresolved_multiple.expression().kind() == ExpressionKind::Integral);
        CHECK(take(unresolved_multiple.expression().child(0)).kind() == ExpressionKind::Integral);

        // Checked historical Fresnel calls did not silently invoke quadrature.
        const auto fresnel = take(apply(Function::Sin, sq(x), context));
        CHECK(unresolved(calculus::curve_integral_scalar(fresnel, xy, vec({t, zero}), unit_t, context)));
        CHECK(unresolved(calculus::curve_integral_scalar(take(apply(Function::Sin,
              take(add(sq(x), a, context)), context)), xy, vec({t, zero}), unit_t, context)));

        for (const std::int64_t precision : {15, 100}) {
            Context precise({}, NumericalPolicy{precision});
            const auto path = take(vector({take(approximate(t, precision, precise)), zero}, precise));
            const auto rounded = calculus::curve_integral_scalar(one, xy, path, unit_t, precise);
            CHECK(unresolved(rounded));
            CHECK(contains(rounded.value()->expression(), ExpressionKind::Approximate));
            const auto stored_upper = take(approximate(two, precision, precise));
            CHECK(value(calculus::curve_integral_vector(vec({one, zero}), xy, vec({t, zero}),
                                                        {t, zero, stored_upper}, precise), two, precise));
            const auto exact_length = take(calculus::curve_integral_scalar(one, xy, line, unit_t, precise));
            CHECK(exact_length && exact_length->kind() == ResultKind::Value);
            CHECK(exact_length->expression().precision() == 0);
            CHECK(equal(sq(exact_length->expression()), take(integer(5, precise)), precise));
        }
        const auto tiny = take(exact("1e-100", context));
        CHECK(value(calculus::curve_integral_scalar(one, xy, vec({mul(tiny, t), zero}), unit_t, context), tiny, context));

        const auto invalid_dimension = calculus::curve_integral_scalar(one, {x}, vec({t}), unit_t, context);
        CHECK(!invalid_dimension && invalid_dimension.error().code == ErrorCode::InvalidArgument);
        const auto mismatch = calculus::curve_integral_vector(gradient, xy, vec({t, t, t}), unit_t, context);
        CHECK(!mismatch && mismatch.error().code == ErrorCode::InvalidArgument);
        const auto repeated = calculus::curve_integral_scalar(one, {x, x}, diagonal, unit_t, context);
        CHECK(!repeated && repeated.error().code == ErrorCode::InvalidArgument);
        const auto nonsymbol = calculus::curve_integral_scalar(one, xy, diagonal, {one, zero, one}, context);
        CHECK(!nonsymbol && nonsymbol.error().code == ErrorCode::InvalidArgument);
        const auto bad_surface = calculus::surface_integral_scalar(one, xyz, vec({u, v}), unit_u, unit_v, context);
        CHECK(!bad_surface && bad_surface.error().code == ErrorCode::InvalidArgument);
        const auto same_parameters = calculus::surface_integral_vector(normal, xyz, plane, unit_u, unit_u, context);
        CHECK(!same_parameters && same_parameters.error().code == ErrorCode::InvalidArgument);
        const auto bad_area = calculus::greens_theorem_area(vec({t, t, t}), unit_t, context);
        CHECK(!bad_area && bad_area.error().code == ErrorCode::InvalidArgument);
        const auto bad_green = calculus::greens_theorem(vec({zero, x}), {x, x}, unit_x, unit_y, context);
        CHECK(!bad_green && bad_green.error().code == ErrorCode::InvalidArgument);
        const auto bad_gauss = calculus::divergence_theorem(vec({x, y}), xyz, cube, context);
        CHECK(!bad_gauss && bad_gauss.error().code == ErrorCode::InvalidArgument);
        const auto bad_stokes = calculus::stokes_theorem(vec({x, y}), xyz, plane, unit_u, unit_v, context);
        CHECK(!bad_stokes && bad_stokes.error().code == ErrorCode::InvalidArgument);
        const auto bad_order = calculus::divergence_theorem(vec({x, y, z}), xyz, {unit_y, unit_x, unit_z}, context);
        CHECK(!bad_order && bad_order.error().code == ErrorCode::InvalidArgument);
        const auto proposition = take(relations::relation(RelationOp::Equal, t, zero, context));
        const auto predicate_bound = calculus::curve_integral_scalar(one, xy, line, {t, zero, proposition}, context);
        CHECK(!predicate_bound && predicate_bound.error().code == ErrorCode::InvalidArgument);
        const auto unsupported_path = calculus::curve_integral_scalar(one, xy, vec({proposition, t}), unit_t, context);
        CHECK(unsupported_path && !unsupported_path.value());
        const auto unsupported_surface = calculus::surface_integral_vector(normal, xyz,
            vec({take(relations::relation(RelationOp::Equal, u, zero, context)), v, zero}), unit_u, unit_v, context);
        CHECK(unsupported_surface && !unsupported_surface.value());
        const auto unsupported_green = calculus::greens_theorem(vec({zero, take(relations::relation(RelationOp::Equal, x, zero, context))}),
                                                               xy, unit_x, unit_y, context);
        CHECK(unsupported_green && !unsupported_green.value());
        auto moved = one;
        const auto retained = std::move(moved);
        const auto bad_field = calculus::curve_integral_scalar(moved, xy, line, unit_t, context);
        CHECK(!bad_field && bad_field.error().code == ErrorCode::InvalidArgument);
        const auto bad_bound = calculus::surface_integral_scalar(retained, xyz, plane, {u, zero, moved}, unit_v, context);
        CHECK(!bad_bound && bad_bound.error().code == ErrorCode::InvalidArgument);
        const auto imaginary = take(complex(zero, one, context));
        const auto nonreal = calculus::curve_integral_scalar(imaginary, xy, line, unit_t, context);
        CHECK(!nonreal && nonreal.error().code == ErrorCode::Domain);

        // Isolated contexts keep cancellation, limits and ownership deterministic.
        Context cancelled;
        cancelled.cancel();
        const auto stopped = calculus::curve_integral_scalar(one, xy, line, unit_t, cancelled);
        CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
        const auto stopped_multiple = calculus::integrate_multiple(one, {}, cancelled);
        CHECK(!stopped_multiple && stopped_multiple.error().code == ErrorCode::Cancelled);
        Budget no_steps;
        no_steps.max_steps = 0;
        Context exhausted(no_steps);
        const auto limited = calculus::stokes_theorem(rotation, xyz, plane, unit_u, unit_v, exhausted);
        CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
        Budget no_nodes;
        no_nodes.max_output_nodes = 1;
        Context small_nodes(no_nodes);
        const auto too_large = calculus::surface_integral_scalar(one, xyz, plane, unit_u, unit_v, small_nodes);
        CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
        Budget no_terms;
        no_terms.max_expansion_terms = 0;
        Context small_terms(no_terms);
        const auto too_many = calculus::integrate_multiple(one, {unit_x, unit_y}, small_terms);
        CHECK(!too_many && too_many.error().code == ErrorCode::ResourceLimit);
        Context ownership;
        const auto green_field = vec({zero, x});
        bool wrong_thread = false;
        std::thread worker([&] {
            const auto result = calculus::greens_theorem(green_field, xy, unit_x, unit_y, ownership);
            wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
        });
        worker.join();
        CHECK(wrong_thread);
        CHECK(separability() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
