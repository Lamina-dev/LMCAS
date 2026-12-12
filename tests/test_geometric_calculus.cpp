#include <lmcas/geometric_calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
namespace gc = lmcas::calculus;

template<class T>
static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Result decided_at(Outcome<std::optional<Result>> result, int line) {
    auto value = take(std::move(result));
    if (!value) {
        std::fprintf(stderr, "line %d: expected geometric calculus result\n", line);
        throw Failure{ErrorCode::InternalInvariant, "expected geometric calculus result"};
    }
    return std::move(*value);
}
#define decided(result) decided_at((result), __LINE__)
static bool equal(Expression left, Expression right, Context &context) {
    left = take(semantics::simplify(left, context)).expression();
    right = take(semantics::simplify(right, context)).expression();
    const auto proof = take(semantics::equivalent(left, right, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
static Expression at(Expression value, Expression variable, Expression point, Context &context) {
    return take(semantics::simplify(take(substitute(value,
        take(rule(variable, point, context)), context)), context)).expression();
}
static bool holds(const std::vector<semantics::Condition> &conditions,
                  Expression variable, Expression point, Context &context) {
    try {
        for (const auto &condition : conditions) {
            const auto proof = take(semantics::query(at(condition.subject, variable, point, context), condition.property, context));
            if (proof.verdict() != (condition.truth ? Verdict::Proven : Verdict::Disproven)) return false;
        }
        return true;
    } catch (const Failure &failure) {
        if (failure.code == ErrorCode::Domain) return false;
        throw;
    }
}
template<class T>
static bool fails(const Outcome<T> &result, ErrorCode code) { return !result && result.error().code == code; }

static int graph_curvature() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto parabola = decided(gc::curvature(expr("x^2", context), x, context));
    CHECK(holds(parabola.conditions(), x, zero, context));
    CHECK(equal(at(parabola.expression(), x, zero, context), expr("2", context), context));
    CHECK(equal(at(parabola.expression(), x, one, context), expr("2/(5^(3/2))", context), context));
    CHECK(equal(decided(gc::curvature(x, x, context)).expression(), zero, context));
    const auto flat = decided(gc::curvature(expr("x^3-3*x^2", context), x, context));
    CHECK(equal(at(flat.expression(), x, one, context), zero, context));
    const auto tiny = decided(gc::curvature(expr("x^2/1000000000000000000000000000000", context), x, context));
    CHECK(equal(at(tiny.expression(), x, zero, context), expr("2/1000000000000000000000000000000", context), context));
    const auto logarithm = decided(gc::curvature(expr("ln(x)", context), x, context));
    CHECK(holds(logarithm.conditions(), x, one, context));
    CHECK(!holds(logarithm.conditions(), x, zero, context));
    const auto rounded = take(approximate(expr("x^2", context), 15, context));
    CHECK(!take(gc::curvature(rounded, x, context)));
    CHECK(!take(gc::curvature(take(approximate(expr("x^2", context), 100, context)), x, context)));
    return 0;
}

static int circle_curvature() {
    for (int radius = 1; radius <= 10; ++radius) {
        Context context;
        const auto t = expr("t", context), r = take(integer(radius, context));
        const auto x = take(multiply(r, expr("cos(t)", context), context));
        const auto y = take(multiply(r, expr("sin(t)", context), context));
        const auto result = decided(gc::curvature_parametric(x, y, t, context));
        const auto expected = take(divide(expr("1", context), r, context));
        for (const auto *point : {"0", "1/2"}) {
            const auto p = expr(point, context);
            CHECK(holds(result.conditions(), t, p, context));
            const auto value = at(result.expression(), t, p, context);
            for (const auto precision : {15, 100}) {
                const auto residual = take(apply(Function::Abs,
                    take(subtract(take(round_result(value, precision, context)), expected, context)), context));
                const auto tolerance = expr(precision == 15 ? "1e-12" : "1e-97", context);
                CHECK(take(numeric_compare(residual, tolerance, context)) < 0);
            }
        }
    }
    Context context;
    const auto t = expr("t", context), zero = expr("0", context), one = expr("1", context);
    CHECK(fails(gc::curvature_parametric(one, expr("2", context), t, context), ErrorCode::Domain));
    const auto slow = decided(gc::curvature_parametric(expr("t/1000000000000000000000000000000", context), zero, t, context));
    CHECK(equal(slow.expression(), zero, context));
    const auto cusp = decided(gc::curvature_parametric(expr("t^2", context), expr("t^3", context), t, context));
    CHECK(!holds(cusp.conditions(), t, zero, context));
    CHECK(holds(cusp.conditions(), t, one, context));
    const auto hyperbola = decided(gc::curvature_parametric(t, expr("1/t", context), t, context));
    const auto two = expr("2", context);
    CHECK(holds(hyperbola.conditions(), t, two, context));
    CHECK(equal(at(hyperbola.expression(), t, two, context), expr("16/(17*sqrt(17))", context), context));
    CHECK(!holds(hyperbola.conditions(), t, zero, context));
    const auto rounded = take(approximate(t, 15, context));
    CHECK(!take(gc::curvature_parametric(rounded, t, t, context)));
    CHECK(!take(gc::curvature_parametric(t, rounded, t, context)));
    return 0;
}

static int polynomial_certificates() {
    // Independent coefficient formulas, not differentiation of the result.
    for (int a = -2; a <= 2; ++a) {
        for (int b = -2; b <= 2; ++b) {
            Context context;
            const auto x = expr("x", context), one = expr("1", context);
            auto polynomial = take(add(take(multiply(take(integer(a, context)), expr("x^3", context), context)),
                take(multiply(take(integer(b, context)), expr("x^2", context), context)), context));
            polynomial = take(add(polynomial, expr("2*x+1", context), context));
            const auto result = decided(gc::curvature(polynomial, x, context));
            const auto first = take(integer(3 * a + 2 * b + 2, context));
            const auto second = take(integer(6 * a + 2 * b, context));
            const auto numerator = take(apply(Function::Abs, second, context));
            const auto denominator = take(power(take(add(one,
                take(power(first, expr("2", context), context)), context)), expr("3/2", context), context));
            CHECK(holds(result.conditions(), x, one, context));
            CHECK(equal(at(result.expression(), x, one, context), take(divide(numerator, denominator, context)), context));
        }
    }
    return 0;
}

static int candidates() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context);
    for (const auto *value : {"x^2", "exp(x)", "x^4+x^2"}) {
        const auto result = take(gc::inflection_candidates(expr(value, context), x, context));
        CHECK(result && result->values.empty());
    }
    for (const auto *value : {"x^3", "x^4"}) {
        const auto result = take(gc::inflection_candidates(expr(value, context), x, context));
        CHECK(result && result->values.size() == 1);
        CHECK(equal(result->values.front(), zero, context));
        CHECK(result->conditions.empty());
    }
    const auto flat = take(gc::inflection_points(expr("x^4", context), x, context));
    CHECK(flat && flat->values.empty());
    const auto mixed = take(gc::inflection_points(expr("2*x^5-5*x^4", context), x, context));
    CHECK(mixed && mixed->values.size() == 1 && equal(mixed->values[0], expr("3/2", context), context));
    const auto cubic_zero = take(gc::inflection_points(expr("x^5", context), x, context));
    CHECK(cubic_zero && cubic_zero->values.size() == 1 && equal(cubic_zero->values[0], zero, context));
    const auto pair = take(gc::inflection_candidates(expr("x^4-6*x^2", context), x, context));
    CHECK(pair && pair->values.size() == 2);
    for (const auto &point : pair->values) {
        CHECK(equal(at(expr("12*x^2-12", context), x, point, context), zero, context));
        CHECK(holds(pair->conditions, x, point, context));
    }
    CHECK(!equal(pair->values[0], pair->values[1], context));
    CHECK(!take(gc::inflection_candidates(x, x, context)));
    CHECK(!take(gc::inflection_candidates(expr("sin(x)", context), x, context)));
    CHECK(!take(gc::inflection_candidates(take(approximate(expr("x^3", context), 100, context)), x, context)));

    // Differentiation cancellation must not admit the original hole at zero.
    const auto punctured = take(gc::inflection_candidates(expr("x^4+x/x", context), x, context));
    CHECK(punctured && punctured->values.empty());
    const auto hole = take(gc::inflection_points(expr("x^3+x/x", context), x, context));
    CHECK(hole && hole->values.empty());

    const auto m = expr("m", context), s = expr("s", context);
    Context density({}, {}, take(Assumptions::create({{m, Property::Real}, {s, Property::Positive}}, context)));
    const auto profile = expr("exp(-(x-m)^2/(2*s^2))/(s*sqrt(2*acos(-1)))", density);
    const auto gaussian = take(gc::inflection_candidates(profile, x, density));
    CHECK(gaussian && gaussian->values.size() == 2);
    CHECK(equal(gaussian->values[0], expr("m-s", density), density));
    CHECK(equal(gaussian->values[1], expr("m+s", density), density));
    const auto points = take(gc::inflection_points(profile, x, density));
    CHECK(points && points->values.size() == 2 && points->conditions.empty());
    CHECK(equal(points->values[0], expr("m-s", density), density));
    CHECK(equal(points->values[1], expr("m+s", density), density));
    const auto reflected = take(gc::inflection_points(expr("-exp(-2*(x-3)^2)", context), x, context));
    CHECK(reflected && reflected->values.size() == 2);
    CHECK(equal(reflected->values[0], expr("5/2", context), context));
    CHECK(equal(reflected->values[1], expr("7/2", context), context));
    const auto convex = take(gc::inflection_candidates(expr("exp(3*x^2+2*x)", context), x, context));
    CHECK(convex && convex->values.empty());
    return 0;
}

static int lengths_and_volumes() {
    for (const auto *name : {"x", "y", "coordinate"}) {
        Context context;
        const auto variable = take(symbol(name, context));
        const auto zero = expr("0", context), one = expr("1", context), three = expr("3", context);
        const auto linear = take(add(take(multiply(expr("2", context), variable, context)), one, context));
        const auto length = decided(gc::arc_length(linear, {variable, zero, three}, context));
        CHECK(equal(length.expression(), expr("3*sqrt(5)", context), context));
        const auto reverse = decided(gc::arc_length(linear, {variable, three, zero}, context));
        CHECK(equal(reverse.expression(), expr("-3*sqrt(5)", context), context));
        const auto h = expr("h", context);
        const auto cone = decided(gc::volume_of_revolution(variable, {variable, zero, h}, context));
        CHECK(holds(cone.conditions(), h, expr("2", context), context));
        CHECK(equal(at(cone.expression(), h, expr("2", context), context), expr("8*acos(-1)/3", context), context));
        const auto endpoint_slope = decided(gc::arc_length(variable, {variable, variable, take(add(variable, one, context))}, context));
        CHECK(equal(endpoint_slope.expression(), expr("sqrt(2)", context), context));
    }
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto r = expr("r", context);
    const auto facts = take(Assumptions::create({{r, Property::Real}}, context));
    Context real({}, {}, facts);
    const auto sphere = decided(gc::volume_of_revolution(expr("sqrt(r^2-x^2)", real),
        {x, expr("-r", real), r}, real));
    for (const auto *radius : {"2", "-2", "0"}) {
        const auto point = expr(radius, real);
        CHECK(holds(sphere.conditions(), r, point, real));
        CHECK(equal(at(sphere.expression(), r, point, real),
            at(expr("4*acos(-1)*r^3/3", real), r, point, real), real));
    }
    const auto pole = decided(gc::volume_of_revolution(expr("1/x", context), {x, expr("-1", context), one}, context));
    CHECK(equal(pole.expression(), take(infinity(InfinitySign::Positive, context)), context));
    const auto singleton = decided(gc::volume_of_revolution(x, {x, one, one}, context));
    CHECK(equal(singleton.expression(), zero, context));
    CHECK(!take(gc::arc_length(take(approximate(x, 15, context)), {x, zero, one}, context)));
    const auto parabola = decided(gc::arc_length(expr("x^2", context), {x, zero, one}, context));
    CHECK(equal(parabola.expression(), expr("sqrt(5)/2+ln(2+sqrt(5))/4", context), context));
    const auto profile = expr("x^(3/2)", context), four = expr("4", context);
    const auto length = decided(gc::arc_length(profile, {x, zero, four}, context));
    CHECK(length.conditions().empty());
    CHECK(equal(length.expression(), expr("(80*sqrt(10)-8)/27", context), context));
    const auto reverse = decided(gc::arc_length(profile, {x, four, zero}, context));
    CHECK(equal(reverse.expression(), take(negate(length.expression(), context)), context));
    CHECK(!take(gc::arc_length(profile, {x, expr("-1", context), one}, context)));
    return 0;
}

static int surfaces() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    for (const auto axis : {gc::RevolutionAxis::Independent, gc::RevolutionAxis::Dependent}) {
        const auto cone = decided(gc::surface_area_of_revolution(x, {x, zero, one}, axis, context));
        CHECK(equal(cone.expression(), expr("acos(-1)*sqrt(2)", context), context));
        const auto negative = decided(gc::surface_area_of_revolution(x, {x, expr("-1", context), zero}, axis, context));
        CHECK(equal(negative.expression(), cone.expression(), context));
        const auto across = decided(gc::surface_area_of_revolution(x, {x, expr("-1", context), one}, axis, context));
        CHECK(equal(across.expression(), expr("2*acos(-1)*sqrt(2)", context), context));
        const auto reversed = decided(gc::surface_area_of_revolution(x, {x, one, zero}, axis, context));
        CHECK(equal(reversed.expression(), take(negate(cone.expression(), context)), context));
    }
    const auto cylinder = decided(gc::surface_area_of_revolution(expr("-1", context), {x, zero, one},
        gc::RevolutionAxis::Independent, context));
    CHECK(equal(cylinder.expression(), expr("2*acos(-1)", context), context));
    CHECK(!take(gc::surface_area_of_revolution(expr("exp(x^2)", context), {x, zero, one},
        gc::RevolutionAxis::Independent, context)));
    CHECK(!take(gc::surface_area_of_revolution(expr("exp(x^2)", context), {x, zero, expr("1e400", context)},
        gc::RevolutionAxis::Independent, context)));
    return 0;
}

static bool execution_failure(int operation, Expression x, Expression square, Expression zero,
                              Expression one, Context &context, ErrorCode code) {
    switch (operation) {
    case 0: return fails(gc::curvature(square, x, context), code);
    case 1: return fails(gc::curvature_parametric(x, square, x, context), code);
    case 2: return fails(gc::inflection_candidates(square, x, context), code);
    case 3: return fails(gc::arc_length(x, {x, zero, one}, context), code);
    case 4: return fails(gc::volume_of_revolution(x, {x, zero, one}, context), code);
    default: return fails(gc::surface_area_of_revolution(x, {x, zero, one}, gc::RevolutionAxis::Independent, context), code);
    }
}

static int contracts() {
    Context inputs;
    const auto x = expr("x", inputs), square = expr("x^2", inputs);
    const auto zero = expr("0", inputs), one = expr("1", inputs);
    for (int operation = 0; operation < 6; ++operation) {
        Context cancelled;
        cancelled.cancel();
        CHECK(execution_failure(operation, x, square, zero, one, cancelled, ErrorCode::Cancelled));
        Budget budget;
        budget.max_steps = 0;
        Context limited(budget);
        CHECK(execution_failure(operation, x, square, zero, one, limited, ErrorCode::ResourceLimit));
        budget = {};
        budget.max_output_nodes = 1;
        Context nodes(budget);
        CHECK(execution_failure(operation, x, square, zero, one, nodes, ErrorCode::ResourceLimit));
        Context owned;
        bool wrong_thread = false;
        std::thread worker([&] {
            wrong_thread = execution_failure(operation, x, square, zero, one, owned, ErrorCode::WrongThread);
        });
        worker.join();
        CHECK(wrong_thread);
    }
    Context measured;
    CHECK(take(gc::curvature(square, x, measured)));
    Budget cumulative_budget;
    cumulative_budget.max_steps = measured.steps_used();
    Context cumulative(cumulative_budget);
    CHECK(take(gc::curvature(square, x, cumulative)));
    CHECK(fails(gc::curvature(square, x, cumulative), ErrorCode::ResourceLimit));
    Context context;
    const auto vector = take(lmcas::vector({x, one}, context));
    CHECK(fails(gc::curvature(vector, x, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::curvature(square, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::inflection_candidates(square, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::arc_length(x, {x, vector, one}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::volume_of_revolution(expr("sqrt(-1)", context), {x, zero, one}, context), ErrorCode::Domain));
    CHECK(fails(gc::surface_area_of_revolution(x, {x, zero, one}, static_cast<gc::RevolutionAxis>(99), context), ErrorCode::InvalidArgument));
    auto missing = x;
    const auto retained = std::move(missing);
    CHECK(fails(gc::curvature(missing, x, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::volume_of_revolution(x, {x, missing, one}, context), ErrorCode::InvalidArgument));
    CHECK(equal(retained, x, context));
    return 0;
}

int main() {
    try {
        if (graph_curvature() || circle_curvature() || polynomial_certificates() || candidates() ||
            lengths_and_volumes() || surfaces() || contracts()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "geometric calculus: %s\n", failure.message);
        return 1;
    }
    return 0;
}
