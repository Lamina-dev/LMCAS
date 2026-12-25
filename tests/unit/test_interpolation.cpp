#include <lmcas/interpolation.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <initializer_list>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using interpolation::Method;
using interpolation::Boundary;
using interpolation::GridMethod;
using test::take;

Expression n(const char *text, Context &context) { return take(exact(text, context)); }
Expression v(std::initializer_list<const char *> texts, Context &context) {
    std::vector<Expression> values;
    for (const auto *text : texts) values.push_back(n(text, context));
    return take(vector(std::move(values), context));
}
Expression entry(const Expression &value, std::size_t i) { return take(value.child(i)); }
bool equal(const Expression &a, const Expression &b, Context &context) { return take(numeric_equal(a, b, context)); }
bool near(const Expression &a, const Expression &b, const char *bound, Context &context) {
    auto difference = take(apply(Function::Abs, take(subtract(a, b, context)), context));
    return take(numeric_compare(difference, n(bound, context), context)) <= 0;
}
interpolation::Controls controls(Context &context) {
    return {Boundary::Natural, std::nullopt, std::nullopt, std::nullopt, n("0", context)};
}

bool one_dimensional_methods() {
    for (const auto precision : {15, 100}) {
        Context context;
        auto request = interpolation::Problem{Method::Linear, controls(context),
            v({"-2", "-1", "1", "3", "5"}, context), v({"-3", "-1", "3", "7", "11"}, context),
            v({"-2", "-0.5", "0", "2.5", "5"}, context)};
        const auto expected = v({"-3", "0", "1", "6", "11"}, context);
        const auto original = take(encode(request.y, context));
        for (const auto method : {Method::Linear, Method::Lagrange, Method::CubicSpline, Method::PCHIP, Method::Akima}) {
            request.method = method;
            const auto result = take(interpolation::evaluate(request, precision, context));
            CHECK(result.kind() == ExpressionKind::Vector && result.child_count() == 5);
            for (std::size_t i = 0; i < 5; ++i) {
                CHECK(entry(result, i).precision() == precision);
                CHECK(near(entry(result, i), entry(expected, i), precision == 15 ? "1e-13" : "1e-95", context));
            }
            CHECK(take(encode(request.y, context)) == original);
        }
        request.method = Method::Lagrange;
        request.x = v({"2", "-1", "0", "4"}, context);
        request.y = v({"8", "-1", "0", "64"}, context);
        const auto polynomial = take(interpolation::evaluate(request, precision, context));
        const auto cubes = v({"-8", "-0.125", "0", "15.625", "125"}, context);
        for (std::size_t i = 0; i < 5; ++i)
            CHECK(near(entry(polynomial, i), entry(cubes, i), precision == 15 ? "1e-12" : "1e-94", context));
        request.x = v({"7"}, context); request.y = v({"19"}, context);
        const auto constant = take(interpolation::evaluate(request, precision, context));
        for (std::size_t i = 0; i < 5; ++i) CHECK(equal(entry(constant, i), n("19", context), context));
    }
    return true;
}

bool boundary_controls() {
    Context context;
    auto request = interpolation::Problem{Method::CubicSpline, controls(context),
        v({"0", "1", "2"}, context), v({"0", "1", "0"}, context), v({"0.25", "0.5", "0.75"}, context)};
    const auto natural = take(interpolation::evaluate(request, 100, context));
    const auto natural_values = v({"0.3671875", "0.6875", "0.9140625"}, context);
    for (std::size_t i = 0; i < 3; ++i) CHECK(near(entry(natural, i), entry(natural_values, i), "1e-95", context));
    request.controls.boundary = Boundary::Periodic;
    auto missing = interpolation::evaluate(request, 100, context);
    CHECK(!missing && missing.error().code == ErrorCode::InvalidArgument);
    request.controls.periodic_tolerance = n("0", context);
    const auto periodic = take(interpolation::evaluate(request, 100, context));
    const auto periodic_values = v({"0.15625", "0.5", "0.84375"}, context);
    for (std::size_t i = 0; i < 3; ++i) CHECK(near(entry(periodic, i), entry(periodic_values, i), "1e-95", context));
    request.y = v({"0", "1", "1e-30"}, context);
    auto mismatch = interpolation::evaluate(request, 100, context);
    CHECK(!mismatch && mismatch.error().code == ErrorCode::InvalidArgument);
    request.controls.periodic_tolerance = n("1e-29", context);
    CHECK(interpolation::evaluate(request, 100, context));
    request.controls.periodic_tolerance = n("-1", context);
    mismatch = interpolation::evaluate(request, 100, context);
    CHECK(!mismatch && mismatch.error().code == ErrorCode::InvalidArgument);
    request.x = v({"-1", "0.25", "2", "5"}, context);
    request.y = v({"-1", "0.015625", "8", "125"}, context);
    request.queries = v({"-0.5", "0.5", "3.5", "5"}, context);
    request.controls.derivative_left = n("3", context);
    request.controls.derivative_right = n("75", context);
    const auto cubes = v({"-0.125", "0.125", "42.875", "125"}, context);
    for (const auto boundary : {Boundary::Clamped, Boundary::NotAKnot}) {
        request.controls.boundary = boundary;
        const auto result = take(interpolation::evaluate(request, 100, context));
        for (std::size_t i = 0; i < 4; ++i) CHECK(near(entry(result, i), entry(cubes, i), "1e-94", context));
    }
    request.x = v({"-1", "0.25", "2"}, context); request.y = v({"1", "0.0625", "4"}, context);
    request.queries = v({"-0.5", "0.5", "1.5"}, context);
    const auto quadratic = take(interpolation::evaluate(request, 100, context));
    const auto squares = v({"0.25", "0.25", "2.25"}, context);
    for (std::size_t i = 0; i < 3; ++i) CHECK(near(entry(quadratic, i), entry(squares, i), "1e-95", context));
    return true;
}

bool monotonicity_and_akima() {
    Context context;
    std::vector<Expression> queries;
    for (std::int64_t i = 0; i <= 80; ++i)
        queries.push_back(take(divide(take(integer(i, context)), n("20", context), context)));
    auto request = interpolation::Problem{Method::PCHIP, controls(context), v({"0", "1", "2", "3", "4"}, context),
        v({"0", "0.1", "0.1", "3", "3.01"}, context), take(vector(std::move(queries), context))};
    const auto increasing = take(interpolation::evaluate(request, 100, context));
    for (std::size_t i = 1; i < increasing.child_count(); ++i)
        CHECK(take(numeric_compare(entry(increasing, i - 1), entry(increasing, i), context)) <= 0);
    for (std::size_t i = 20; i <= 40; ++i) CHECK(equal(entry(increasing, i), n("0.1", context), context));
    request.y = v({"0", "-0.1", "-0.1", "-3", "-3.01"}, context);
    const auto decreasing = take(interpolation::evaluate(request, 100, context));
    for (std::size_t i = 1; i < decreasing.child_count(); ++i)
        CHECK(take(numeric_compare(entry(decreasing, i - 1), entry(decreasing, i), context)) >= 0);
    request.method = Method::Akima;
    request.y = v({"0", "1", "4", "9", "16"}, context);
    request.queries = v({"0.5", "1.5", "3.5"}, context);
    const auto quadratic = take(interpolation::evaluate(request, 100, context));
    const auto squares = v({"0.25", "2.25", "12.25"}, context);
    for (std::size_t i = 0; i < 3; ++i) CHECK(near(entry(quadratic, i), entry(squares, i), "1e-95", context));
    request.controls.akima_tolerance.reset();
    const auto missing = interpolation::evaluate(request, 100, context);
    CHECK(!missing && missing.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool grid_methods() {
    for (const auto precision : {15, 100}) for (const auto method : {GridMethod::Bilinear, GridMethod::Bicubic}) {
        Context context;
        const auto x = v({"-2", "-1", "1", "3", "6"}, context);
        const auto y = v({"-3", "0", "2", "5", "7"}, context);
        const auto qx = v({"-2", "-1.5", "0.5", "5.5", "6"}, context);
        const auto qy = v({"-3", "-2.5", "0.5", "6.5", "7"}, context);
        const auto polynomial = [&](Expression a, Expression b) {
            if (method == GridMethod::Bicubic)
                return take(add(take(multiply(take(power(a, n("3", context), context)),
                    take(power(b, n("3", context), context)), context)), n("1", context), context));
            return take(add(take(multiply(a, b, context)), take(add(a, b, context)), context));
        };
        std::vector<Expression> values;
        for (std::size_t i = 0; i < 5; ++i) for (std::size_t j = 0; j < 5; ++j)
            values.push_back(polynomial(entry(x, i), entry(y, j)));
        interpolation::GridProblem request{method, x, y, take(matrix(5, 5, std::move(values), context)), qx, qy};
        const auto result = take(interpolation::evaluate_grid(request, precision, context));
        for (std::size_t i = 0; i < 5; ++i) {
            CHECK(entry(result, i).precision() == precision);
            CHECK(near(entry(result, i), polynomial(entry(qx, i), entry(qy, i)), precision == 15 ? "1e-9" : "1e-90", context));
        }
        const auto outside = take(add(n("7", context), n("1e-140", context), context));
        request.query_y = take(vector({outside}, context));
        request.query_x = v({"0"}, context);
        const auto domain = interpolation::evaluate_grid(request, precision, context);
        CHECK(!domain && domain.error().code == ErrorCode::Domain);
        request.query_x = qx;
        request.query_y = v({"0"}, context);
        auto invalid = interpolation::evaluate_grid(request, precision, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
        request.query_y = qy; request.values = v({"1", "2"}, context);
        invalid = interpolation::evaluate_grid(request, precision, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    }
    return true;
}

bool precision_payload_and_ownership() {
    Context context;
    auto request = interpolation::Problem{Method::Linear, controls(context), v({"0", "3"}, context),
        v({"0", "1"}, context), v({"1"}, context)};
    const auto low = take(interpolation::evaluate(request, 15, context));
    const auto high = take(interpolation::evaluate(request, 100, context));
    CHECK(equal(entry(low, 0), n("0.333333333333333", context), context));
    CHECK(near(entry(high, 0), take(divide(n("1", context), n("3", context), context)), "1e-100", context));
    CHECK(!equal(entry(low, 0), entry(high, 0), context));
    request.x = v({"0", "1"}, context);
    request.queries = v({"0", "0.5", "1"}, context);
    // Imported payload has more stored bits than its precision metadata.
    const auto payload = take(import_binary64(0.1, context));
    request.y = take(vector({payload, payload}, context));
    const auto stored = take(interpolation::evaluate(request, 100, context));
    for (std::size_t i = 0; i < 3; ++i)
        CHECK(equal(entry(stored, i), n("0.1000000000000000055511151231257827021181583404541015625", context), context));
    request.x = take(vector({take(approximate(n("10000000000000000000000000", context), 100, context)),
        take(approximate(n("10000000000000000000000001", context), 100, context))}, context));
    request.y = v({"0", "1"}, context); request.queries = v({"10000000000000000000000000.5"}, context);
    const auto close_nodes = take(interpolation::evaluate(request, 15, context));
    CHECK(equal(entry(close_nodes, 0), n("0.5", context), context));
    request.x = v({"-1e1000", "1e1000"}, context); request.y = request.x; request.queries = v({"0"}, context);
    const auto wide = take(interpolation::evaluate(request, 100, context));
    CHECK(equal(entry(wide, 0), n("0", context), context));
    request.y = v({"9", "9"}, context);
    CHECK(equal(entry(wide, 0), n("0", context), context));
    const auto large_ratio = take(divide(n("1e1000", context), n("3", context), context));
    const auto cancelling_samples = take(vector({large_ratio, take(negate(large_ratio, context))}, context));
    NumericalPolicy narrow;
    narrow.emax = 3;
    narrow.emin = -3;
    narrow.rounding = Rounding::Floor;
    Context narrow_output({}, narrow);
    const interpolation::Problem cancellation{Method::Linear, controls(context), v({"0", "1"}, context),
        cancelling_samples, v({"0.5"}, context)};
    const auto cancelled_value = take(interpolation::evaluate(cancellation, 15, narrow_output));
    CHECK(equal(entry(cancelled_value, 0), n("0", context), context));
    const auto grid_values = take(matrix(2, 2,
        {n("0", context), large_ratio, take(negate(large_ratio, context)), n("0", context)}, context));
    const auto vertex = v({"0"}, context);
    const interpolation::GridProblem vertex_grid{GridMethod::Bilinear, cancellation.x, cancellation.x,
        grid_values, vertex, vertex};
    const auto vertex_value = take(interpolation::evaluate_grid(vertex_grid, 15, narrow_output));
    CHECK(equal(entry(vertex_value, 0), n("0", context), context));
    std::optional<Expression> retained;
    {
        Context owner;
        const auto local = interpolation::Problem{Method::Linear, controls(owner), v({"0", "1"}, owner),
            v({"1", "3"}, owner), v({"0.5"}, owner)};
        retained = take(interpolation::evaluate(local, 100, owner));
    }
    CHECK(equal(entry(*retained, 0), n("2", context), context));
    return true;
}

bool exact_coordinates() {
    Context context;
    const auto one = n("1", context), scale = n("1e40", context);
    const auto delta = take(divide(one, scale, context));
    const auto inside = take(subtract(one, delta, context)), outside = take(add(one, delta, context));
    auto request = interpolation::Problem{Method::Linear, controls(context), v({"0", "1"}, context),
        v({"1e40", "0"}, context), take(vector({inside, one}, context))};
    const auto values = take(interpolation::evaluate(request, 15, context));
    CHECK(equal(entry(values, 0), one, context) && equal(entry(values, 1), n("0", context), context));
    request.x = v({"-3", "-2", "-1", "0", "1"}, context);
    request.y = v({"4e40", "3e40", "2e40", "1e40", "0"}, context);
    for (const auto method : {Method::CubicSpline, Method::PCHIP, Method::Akima}) {
        request.method = method;
        const auto result = take(interpolation::evaluate(request, 15, context));
        CHECK(equal(entry(result, 0), one, context) && equal(entry(result, 1), n("0", context), context));
    }
    request.x = v({"-1", "-0.5", "0", "0.5", "1"}, context);
    request.y = request.x;
    for (const auto method : {Method::Linear, Method::CubicSpline, Method::PCHIP, Method::Akima}) {
        request.method = method;
        for (const auto &q : {outside, take(negate(outside, context))}) {
            request.queries = take(vector({one, q}, context));
            const auto invalid = interpolation::evaluate(request, 15, context);
            CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
        }
    }
    const auto third = take(divide(one, n("3", context), context));
    const auto middle = take(add(third, delta, context));
    request.x = take(vector({third, take(add(middle, delta, context))}, context));
    request.y = v({"0", "2"}, context);
    request.queries = take(vector({middle}, context));
    for (const auto method : {Method::Linear, Method::Lagrange, Method::PCHIP}) {
        request.method = method;
        const auto result = take(interpolation::evaluate(request, 15, context));
        CHECK(equal(entry(result, 0), one, context));
    }
    const auto axis = v({"0", "1"}, context), half = v({"0.5"}, context);
    const auto zero = n("0", context);
    interpolation::GridProblem grid{GridMethod::Bilinear, axis, axis,
        take(matrix(2, 2, {scale, scale, zero, zero}, context)), take(vector({inside}, context)), half};
    const auto interpolated = take(interpolation::evaluate_grid(grid, 15, context));
    CHECK(equal(entry(interpolated, 0), one, context));
    for (const bool horizontal : {true, false}) {
        grid.query_x = horizontal ? take(vector({outside}, context)) : half;
        grid.query_y = horizontal ? half : take(vector({outside}, context));
        const auto invalid = interpolation::evaluate_grid(grid, 15, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    return true;
}

bool failures_and_recovery() {
    Context context;
    auto request = interpolation::Problem{Method::Linear, controls(context), v({"0", "1", "2", "3", "4"}, context),
        v({"0", "1", "4", "9", "16"}, context), v({"0.5", "5"}, context)};
    for (const auto method : {Method::Linear, Method::CubicSpline, Method::PCHIP, Method::Akima}) {
        request.method = method;
        auto invalid = interpolation::evaluate(request, 100, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    request.queries = v({"0.5"}, context); request.method = Method::Linear;
    for (const auto precision : {0, -1}) {
        auto invalid = interpolation::evaluate(request, precision, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    }
    const auto original = request.x;
    request.x = v({"0", "2", "1", "3", "4"}, context);
    auto invalid = interpolation::evaluate(request, 100, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    request.method = Method::Lagrange; request.x = v({"0", "1", "1", "3", "4"}, context);
    invalid = interpolation::evaluate(request, 100, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    request.x = original; request.method = Method::Linear;
    auto bad = take(infinity(InfinitySign::Positive, context));
    request.queries = take(vector({bad}, context));
    invalid = interpolation::evaluate(request, 100, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    request.queries = v({"0.5"}, context);
    Context cancelled; cancelled.cancel();
    invalid = interpolation::evaluate(request, 100, cancelled);
    CHECK(!invalid && invalid.error().code == ErrorCode::Cancelled);
    Budget limits; limits.max_steps = 1;
    Context exhausted(limits);
    invalid = interpolation::evaluate(request, 100, exhausted);
    CHECK(!invalid && invalid.error().code == ErrorCode::ResourceLimit);
    limits = Budget{}; limits.max_integer_bits = 16;
    Context small_coefficients(limits);
    invalid = interpolation::evaluate(request, 100, small_coefficients);
    CHECK(!invalid && invalid.error().code == ErrorCode::ResourceLimit);
    limits = Budget{}; limits.max_output_nodes = 1;
    Context small_output(limits);
    invalid = interpolation::evaluate(request, 100, small_output);
    CHECK(!invalid && invalid.error().code == ErrorCode::ResourceLimit);
    const auto recovered = take(interpolation::evaluate(request, 100, context));
    CHECK(equal(entry(recovered, 0), n("0.5", context), context));
    request.queries = v({}, context);
    const auto empty = take(interpolation::evaluate(request, 100, context));
    CHECK(empty.kind() == ExpressionKind::Vector && empty.child_count() == 0);
    return true;
}
} // namespace

int unit_test_interpolation(int, char **) {
    try {
        return one_dimensional_methods() && boundary_controls() && monotonicity_and_akima() && grid_methods() &&
            precision_payload_and_ownership() && exact_coordinates() && failures_and_recovery() ? 0 : 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
}
