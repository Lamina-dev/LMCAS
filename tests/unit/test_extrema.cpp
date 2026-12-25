#include <lmcas/extrema.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#include "support/check_status.hpp"
#include "support/outcome.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;
using calculus::ExtremumClassification;
namespace gc = lmcas::calculus;

template<class T>
static T take_at(Outcome<T> result, int line) {
    if (!result) {
        std::fprintf(stderr, "line %d: %s\n", line, result.error().message);
        throw result.error();
    }
    return std::move(result).value();
}
#define take(...) take_at((__VA_ARGS__), __LINE__)
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static bool equal(Expression left, Expression right, Context &context) {
    left = take(semantics::simplify(left, context)).expression();
    right = take(semantics::simplify(right, context)).expression();
    const auto proof = take(semantics::equivalent(left, right, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
static Expression at(Expression value, const std::vector<Expression> &variables,
                     const std::vector<Expression> &coordinates, Context &context) {
    std::vector<Rule> rules;
    for (std::size_t i = 0; i < variables.size(); ++i)
        rules.push_back(take(rule(variables[i], coordinates[i], context)));
    return take(substitute(value, rules, context));
}
static bool zero_at(Expression value, const std::vector<Expression> &variables,
                    const std::vector<Expression> &coordinates, Context &context) {
    return equal(at(value, variables, coordinates, context), expr("0", context), context);
}
using test::fails;

static int quadratic_classification() {
    struct Case {
        const char *objective;
        const char *dx;
        const char *dy;
        const char *xx;
        const char *yy;
        ExtremumClassification classification;
        linear_algebra::QuadraticClassification inertia;
    };
    using Q = linear_algebra::QuadraticClassification;
    const Case cases[] = {
        {"x^2+y^2", "2*x", "2*y", "2", "2", ExtremumClassification::LocalMinimum, Q::PositiveDefinite},
        {"-x^2-y^2", "-2*x", "-2*y", "-2", "-2", ExtremumClassification::LocalMaximum, Q::NegativeDefinite},
        {"x^2-y^2", "2*x", "-2*y", "2", "-2", ExtremumClassification::Saddle, Q::Indefinite},
        {"1e-40*x^2+y^2", "2e-40*x", "2*y", "2e-40", "2", ExtremumClassification::LocalMinimum, Q::PositiveDefinite}
    };
    for (const auto &test : cases) {
        Context context;
        const std::vector<Expression> variables{expr("x", context), expr("y", context)};
        const auto result = take(gc::find_extrema(expr(test.objective, context), variables, context));
        CHECK(result && result->points.size() == 1 && result->conditions.empty());
        const auto &point = result->points.front();
        CHECK(point.parameters.empty() && point.coordinates.size() == 2);
        CHECK(point.classification == test.classification);
        CHECK(zero_at(expr(test.dx, context), variables, point.coordinates, context));
        CHECK(zero_at(expr(test.dy, context), variables, point.coordinates, context));
        CHECK(equal(point.coordinates[0], expr("0", context), context));
        CHECK(equal(point.coordinates[1], expr("0", context), context));
        const auto certificate = take(matrix(2, 2,
            {expr(test.xx, context), expr("0", context), expr("0", context), expr(test.yy, context)}, context));
        const auto inertia = take(linear_algebra::classify_quadratic_form(certificate, context));
        CHECK(inertia && *inertia == test.inertia);
    }
    Context context;
    const auto x = expr("x", context);
    const auto shifted = take(gc::find_extrema(expr("(x-1)^2", context), {x}, context));
    CHECK(shifted && shifted->points.size() == 1);
    CHECK(equal(shifted->points[0].coordinates[0], expr("1", context), context));
    CHECK(shifted->points[0].classification == ExtremumClassification::LocalMinimum);
    const auto flat = take(gc::find_extrema(expr("x^4", context), {x}, context));
    CHECK(flat && flat->points.size() == 1);
    CHECK(flat->points[0].classification == ExtremumClassification::Degenerate);
    return 0;
}

static int large_centers() {
    Context context;
    const std::vector<Expression> variables{expr("z", context), expr("x", context), expr("y", context)};
    const std::vector<Expression> expected{expr("3000000001", context), expr("3000000000", context), expr("-3000000000", context)};
    const auto bowl = expr("(x-3000000000)^2+(y+3000000000)^2+(z-3000000001)^2", context);
    for (int sign : {1, -1}) {
        const auto objective = take(multiply(take(integer(sign, context)), bowl, context));
        const auto result = take(gc::find_extrema(objective, variables, context));
        CHECK(result && result->points.size() == 1);
        const auto &point = result->points.front();
        CHECK(point.classification == (sign == 1 ? ExtremumClassification::LocalMinimum : ExtremumClassification::LocalMaximum));
        for (std::size_t i = 0; i < expected.size(); ++i) CHECK(equal(point.coordinates[i], expected[i], context));
        CHECK(zero_at(expr("2*(x-3000000000)", context), variables, point.coordinates, context));
        CHECK(zero_at(expr("2*(y+3000000000)", context), variables, point.coordinates, context));
        CHECK(zero_at(expr("2*(z-3000000001)", context), variables, point.coordinates, context));
    }
    return 0;
}

static int affine_families() {
    Context context;
    const auto x = expr("x", context), y = expr("critical_0_local", context);
    const auto result = take(gc::find_extrema(expr("x^2", context), {x, y}, context));
    CHECK(result && result->points.size() == 1);
    const auto &point = result->points[0];
    CHECK(point.classification == ExtremumClassification::Degenerate);
    CHECK(point.parameters.size() == 1 && point.coordinates.size() == 2);
    CHECK(point.parameters[0].kind() == ExpressionKind::Symbol);
    CHECK(!same_structure(point.parameters[0], x) && !same_structure(point.parameters[0], y));
    CHECK(equal(point.coordinates[0], expr("0", context), context));
    CHECK(equal(point.coordinates[1], point.parameters[0], context));
    for (const char *sample : {"-13", "0", "7/3"}) {
        const auto value = at(point.coordinates[1], point.parameters, {expr(sample, context)}, context);
        CHECK(equal(value, expr(sample, context), context));
        CHECK(zero_at(expr("2*x", context), {x, y}, point.coordinates, context));
    }
    auto assumptions = take(Assumptions::create(result->conditions, context));
    Context real({}, {}, assumptions);
    CHECK(take(semantics::query(point.parameters[0], Property::Real, real)).verdict() == Verdict::Proven);
    const auto oblique = take(gc::find_extrema(expr("(x-y-1)^2", context), {x, expr("y", context)}, context));
    CHECK(oblique && oblique->points.size() == 1 && oblique->points[0].parameters.size() == 1);
    CHECK(zero_at(expr("x-y-1", context), {x, expr("y", context)}, oblique->points[0].coordinates, context));
    CHECK(oblique->points[0].classification == ExtremumClassification::Degenerate);
    const auto punctured = take(gc::find_extrema(expr("x^2+y/y", context), {x, expr("y", context)}, context));
    CHECK(punctured && punctured->points.size() == 1);
    const auto &family = punctured->points[0];
    CHECK(family.parameters.size() == 1 && family.classification == ExtremumClassification::Degenerate);
    bool excludes_zero = false;
    for (const auto &condition : punctured->conditions) {
        const auto at_one = at(condition.subject, family.parameters, {expr("1", context)}, context);
        const auto one_proof = take(semantics::query(at_one, condition.property, context));
        CHECK(one_proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
        const auto at_zero = substitute(condition.subject,
            {take(rule(family.parameters[0], expr("0", context), context))}, context);
        if (!at_zero) {
            CHECK(at_zero.error().code == ErrorCode::Domain);
            excludes_zero = true;
            continue;
        }
        const auto zero_proof = semantics::query(at_zero.value(), condition.property, context);
        if (!zero_proof) {
            CHECK(zero_proof.error().code == ErrorCode::Domain);
            excludes_zero = true;
        } else {
            excludes_zero |= zero_proof.value().verdict() == (condition.truth ? Verdict::Disproven : Verdict::Proven);
        }
    }
    CHECK(excludes_zero);
    const auto constant = take(gc::find_extrema(expr("3", context), {x}, context));
    CHECK(constant && constant->points.size() == 1 && constant->points[0].parameters.size() == 1);
    CHECK(constant->points[0].classification == ExtremumClassification::Degenerate);
    CHECK(!take(gc::find_extrema(expr("x^2*y^2", context), {x, expr("y", context)}, context)));
    return 0;
}

static int finite_nonlinear() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context);
    const auto result = take(gc::find_extrema(expr("x^4-2*x^2", context), {x}, context));
    CHECK(result && result->points.size() == 3);
    int minima = 0, maxima = 0;
    for (const auto &point : result->points) {
        CHECK(point.parameters.empty());
        CHECK(zero_at(expr("4*x^3-4*x", context), {x}, point.coordinates, context));
        if (equal(point.coordinates[0], zero, context)) {
            CHECK(point.classification == ExtremumClassification::LocalMaximum);
            ++maxima;
        } else {
            CHECK(equal(take(power(point.coordinates[0], expr("2", context), context)), expr("1", context), context));
            CHECK(point.classification == ExtremumClassification::LocalMinimum);
            ++minima;
        }
    }
    CHECK(minima == 2 && maxima == 1);
    const auto empty = take(gc::find_extrema(expr("x^3+x", context), {x}, context));
    CHECK(empty && empty->points.empty());
    const auto a = expr("a", context);
    auto facts = take(Assumptions::create({{a, Property::Real}, {a, Property::Nonzero}}, context));
    Context symbolic({}, {}, facts);
    const auto unknown = take(gc::find_extrema(expr("a*x^2", context), {x}, symbolic));
    CHECK(unknown && unknown->points.size() == 1);
    CHECK(equal(unknown->points[0].coordinates[0], zero, context));
    CHECK(unknown->points[0].classification == ExtremumClassification::Inconclusive);
    return 0;
}

static int lagrange() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const std::vector<Expression> variables{x, y};
    const auto circle = expr("x^2+y^2-1", context);
    const auto result = take(gc::lagrange_candidates(expr("x+y", context), {circle}, variables, context));
    CHECK(result && result->values.size() == 2 && result->conditions.empty());
    bool positive = false, negative = false;
    for (const auto &point : result->values) {
        CHECK(point.size() == 2);
        CHECK(zero_at(circle, variables, point, context));
        CHECK(equal(point[0], point[1], context));
        CHECK(equal(take(power(point[0], expr("2", context), context)), expr("1/2", context), context));
        const auto multiplier = take(divide(expr("1", context), take(multiply(expr("2", context), point[0], context)), context));
        for (const auto &coordinate : point)
            CHECK(equal(take(multiply(multiplier, take(multiply(expr("2", context), coordinate, context)), context)), expr("1", context), context));
        const auto sign = take(semantics::query(point[0], Property::Positive, context)).verdict();
        positive |= sign == Verdict::Proven;
        negative |= sign == Verdict::Disproven;
    }
    CHECK(positive && negative);
    const auto linear = take(gc::lagrange_candidates(expr("x^2+y^2", context), {expr("x+y-1", context)}, variables, context));
    CHECK(linear && linear->values.size() == 1);
    for (const auto &coordinate : linear->values[0]) CHECK(equal(coordinate, expr("1/2", context), context));
    CHECK(zero_at(expr("x+y-1", context), variables, linear->values[0], context));
    CHECK(zero_at(expr("2*x-2*y", context), variables, linear->values[0], context));
    const auto fresh = take(gc::lagrange_candidates(expr("lambda_1_local^2+y^2", context),
        {expr("lambda_1_local+y-1", context)}, {expr("lambda_1_local", context), y}, context));
    CHECK(fresh && fresh->values.size() == 1);
    for (const auto &coordinate : fresh->values[0]) CHECK(equal(coordinate, expr("1/2", context), context));
    const auto multiple = take(gc::lagrange_candidates(expr("x^2+y^2+z^2", context),
        {expr("x+y-1", context), expr("z-2", context)}, {x, y, expr("z", context)}, context));
    CHECK(multiple && multiple->values.size() == 1);
    CHECK(equal(multiple->values[0][0], expr("1/2", context), context));
    CHECK(equal(multiple->values[0][1], expr("1/2", context), context));
    CHECK(equal(multiple->values[0][2], expr("2", context), context));
    const auto inconsistent = take(gc::lagrange_candidates(expr("x^2", context), {expr("1", context)}, {x}, context));
    CHECK(inconsistent && inconsistent->values.empty());
    CHECK(!take(gc::lagrange_candidates(expr("x^2", context), {expr("0", context)}, {x}, context)));
    return 0;
}

static int intervals() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context);
    const auto closed = take(sets::interval(expr("-4", context), expr("4", context), true, true, context));
    const auto cubic = take(gc::global_extrema(expr("x^3-12*x", context), x, closed, context));
    CHECK(cubic && cubic->conditions.empty());
    CHECK(cubic->infimum.points.size() == 2 && cubic->supremum.points.size() == 2);
    CHECK(equal(cubic->infimum.value, expr("-16", context), context));
    CHECK(equal(cubic->supremum.value, expr("16", context), context));
    for (const auto *bound : {&cubic->infimum, &cubic->supremum}) {
        CHECK(!equal(bound->points[0][0], bound->points[1][0], context));
        for (const auto &row : bound->points)
            CHECK(equal(at(expr("x^3-12*x", context), {x}, row, context), bound->value, context));
    }
    const auto span = take(sets::interval(zero, expr("2", context), true, true, context));
    const auto clipped = take(gc::global_extrema(expr("x^3-6*x", context), x, span, context));
    CHECK(clipped && clipped->infimum.points.size() == 1 && clipped->supremum.points.size() == 1);
    CHECK(zero_at(expr("x^2-2", context), {x}, clipped->infimum.points.front(), context));
    CHECK(take(semantics::query(clipped->infimum.points.front()[0], Property::Positive, context)).verdict() == Verdict::Proven);
    CHECK(zero_at(expr("x^2-32", context), {x}, {clipped->infimum.value}, context));
    CHECK(equal(clipped->supremum.value, zero, context));
    const auto punctured = take(gc::global_extrema(expr("x^3/x", context), x, closed, context));
    CHECK(punctured && punctured->infimum.points.empty() && equal(punctured->infimum.value, zero, context));
    CHECK(punctured->supremum.points.size() == 2 && equal(punctured->supremum.value, expr("16", context), context));
    const auto tail = take(infinity(InfinitySign::Positive, context));
    const auto positive = take(sets::interval(zero, tail, false, false, context));
    const auto rational = take(gc::global_extrema(expr("x/(2+x)^2", context), x, positive, context));
    CHECK(rational && rational->infimum.points.empty() && equal(rational->infimum.value, zero, context));
    CHECK(rational->supremum.points.size() == 1 && equal(rational->supremum.value, expr("1/8", context), context));
    CHECK(equal(rational->supremum.points[0][0], expr("2", context), context));
    const auto critical = take(gc::find_extrema(expr("x/(2+x)^2", context), {x}, context));
    CHECK(critical && critical->points.size() == 1);
    CHECK(equal(critical->points[0].coordinates.front(), expr("2", context), context));
    CHECK(critical->points[0].classification == ExtremumClassification::LocalMaximum);
    const auto weighted = expr("x*exp(-2*x)", context);
    const auto local = take(gc::find_extrema(weighted, {x}, context));
    CHECK(local && local->points.size() == 1 && local->conditions.empty());
    CHECK(local->points[0].classification == ExtremumClassification::LocalMaximum);
    const auto nonnegative = take(sets::interval(zero, tail, true, false, context));
    const auto global = take(gc::global_extrema(weighted, x, nonnegative, context));
    CHECK(global && global->infimum.points.size() == 1 && equal(global->infimum.points[0][0], zero, context));
    CHECK(global->supremum.points.size() == 1 && equal(global->supremum.points[0][0], expr("1/2", context), context));
    CHECK(equal(global->supremum.value, expr("(1/2)*exp(-1)", context), context));
    CHECK(!take(gc::global_extrema(expr("sin(x)", context), x, closed, context)));
    CHECK(!take(gc::global_extrema(zero, x, closed, context)));
    const auto empty = take(sets::interval(zero, zero, false, true, context));
    CHECK(fails(gc::global_extrema(x, x, empty, context), ErrorCode::Domain));
    return 0;
}

static int levels() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), product = expr("x*y", context);
    const auto positive = solve::InequalityRelation::Greater;
    const auto on_line = take(gc::global_extrema(product, expr("x+2*y-8", context), {x, y},
        {{x, positive}, {y, positive}}, context));
    CHECK(on_line && on_line->conditions.empty() && on_line->infimum.points.empty());
    CHECK(equal(on_line->infimum.value, expr("0", context), context));
    CHECK(on_line->supremum.points.size() == 1 && equal(on_line->supremum.value, expr("8", context), context));
    CHECK(equal(on_line->supremum.points[0][0], expr("4", context), context));
    CHECK(equal(on_line->supremum.points[0][1], expr("2", context), context));
    const auto line = expr("relation(\"eq\",x+y,4)", context);
    const auto a = expr("a", context);
    const auto guarded = take(gc::global_extrema(expr("x/(1+x)^2", context), line, {x, y},
        {{x, solve::InequalityRelation::GreaterEqual}, {y, positive}}, context,
        {{x, Property::Nonzero}, {a, Property::Positive}}));
    CHECK(guarded && guarded->conditions.size() == 1 && same_structure(guarded->conditions[0].subject, a));
    CHECK(guarded->infimum.points.empty() && equal(guarded->infimum.value, expr("0", context), context));
    CHECK(guarded->supremum.points.size() == 1 && equal(guarded->supremum.value, expr("1/4", context), context));
    CHECK(equal(guarded->supremum.points[0][0], expr("1", context), context));
    CHECK(equal(guarded->supremum.points[0][1], expr("3", context), context));
    const auto circle = expr("x^2+y^2-1", context);
    const auto bounds = take(gc::global_extrema(product, circle, {x, y}, {}, context));
    CHECK(bounds && bounds->conditions.empty());
    CHECK(equal(bounds->infimum.value, expr("-1/2", context), context));
    CHECK(equal(bounds->supremum.value, expr("1/2", context), context));
    for (const auto *bound : {&bounds->infimum, &bounds->supremum}) {
        CHECK(bound->points.size() == 2);
        CHECK(!equal(bound->points[0][0], bound->points[1][0], context));
        for (const auto &row : bound->points) {
            CHECK(zero_at(circle, {x, y}, row, context));
            CHECK(equal(at(product, {x, y}, row, context), bound->value, context));
        }
    }
    CHECK(!take(gc::global_extrema(product, expr("x^2-y^2-1", context), {x, y}, {}, context)));
    const auto singleton = take(gc::global_extrema(x, expr("x^2+y^2", context), {x, y}, {}, context));
    CHECK(singleton && singleton->supremum.points.size() == 1);
    CHECK(equal(singleton->supremum.value, expr("0", context), context));
    return 0;
}

static int domains() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const auto hole = take(gc::find_extrema(expr("x^2+x/x", context), {x}, context));
    CHECK(hole && hole->points.empty());
    const auto surviving = take(gc::find_extrema(expr("(x-1)^2+x/x", context), {x}, context));
    CHECK(surviving && surviving->points.size() == 1);
    CHECK(equal(surviving->points[0].coordinates[0], expr("1", context), context));
    const auto constrained_hole = take(gc::lagrange_candidates(expr("x^2+y^2+x/x", context), {x}, {x, y}, context));
    CHECK(constrained_hole && constrained_hole->values.empty());
    const auto constraint_hole = take(gc::lagrange_candidates(expr("x^2+y^2", context), {expr("x+y+x/x-1", context)}, {x, y}, context));
    CHECK(constraint_hole && constraint_hole->values.empty());
    for (const char *source : {"sin(x)", "approximate(x^2,15)", "x*approximate(x,15)"}) {
        CHECK(!take(gc::find_extrema(expr(source, context), {x}, context)));
        CHECK(!take(gc::lagrange_candidates(expr(source, context), {expr("x-1", context)}, {x}, context)));
    }
    CHECK(!take(gc::lagrange_candidates(expr("x^2", context), {expr("approximate(x,15)", context)}, {x}, context)));
    const auto shifted = expr("x^2+approximate(3,15)", context);
    CHECK(!take(gc::find_extrema(shifted, {x}, context)));
    CHECK(!take(gc::lagrange_candidates(shifted, {expr("x-1", context)}, {x}, context)));
    CHECK(!take(gc::lagrange_candidates(expr("x*sin(y)", context), {x, y}, {x, y}, context)));
    return 0;
}

static bool execution_failure(int operation, Expression x, Expression square, Expression constraint,
                              Context &context, ErrorCode code) {
    if (operation == 0) return fails(gc::find_extrema(square, {x}, context), code);
    return fails(gc::lagrange_candidates(square, {constraint}, {x}, context), code);
}
static int contracts() {
    Context inputs;
    const auto x = expr("x", inputs), square = expr("x^2", inputs), constraint = expr("x-1", inputs);
    for (int operation = 0; operation < 2; ++operation) {
        Context cancelled;
        cancelled.cancel();
        CHECK(execution_failure(operation, x, square, constraint, cancelled, ErrorCode::Cancelled));
        Budget budget;
        budget.max_steps = 0;
        Context limited(budget);
        CHECK(execution_failure(operation, x, square, constraint, limited, ErrorCode::ResourceLimit));
        budget = {};
        budget.max_output_nodes = 1;
        Context nodes(budget);
        CHECK(execution_failure(operation, x, square, constraint, nodes, ErrorCode::ResourceLimit));
        Context owned;
        bool wrong_thread = false;
        std::thread worker([&] { wrong_thread = execution_failure(operation, x, square, constraint, owned, ErrorCode::WrongThread); });
        worker.join();
        CHECK(wrong_thread);
        if (operation == 0) CHECK(take(gc::find_extrema(square, {x}, owned)));
        else CHECK(take(gc::lagrange_candidates(square, {constraint}, {x}, owned)));
    }
    Context context;
    const auto one = expr("1", context);
    CHECK(fails(gc::find_extrema(square, {}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::find_extrema(square, {x, x}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::find_extrema(square, {one}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::lagrange_candidates(square, {}, {x}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::lagrange_candidates(square, {constraint}, {}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::lagrange_candidates(square, {constraint}, {x, x}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::lagrange_candidates(square, {constraint}, {one}, context), ErrorCode::InvalidArgument));
    const auto proposition = expr("relation(\"eq\",x,0)", context);
    CHECK(!take(gc::find_extrema(proposition, {x}, context)));
    CHECK(!take(gc::lagrange_candidates(proposition, {constraint}, {x}, context)));
    CHECK(!take(gc::lagrange_candidates(square, {proposition}, {x}, context)));
    auto missing = x;
    const auto retained = std::move(missing);
    CHECK(fails(gc::find_extrema(missing, {x}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::lagrange_candidates(square, {missing}, {x}, context), ErrorCode::InvalidArgument));
    CHECK(fails(gc::lagrange_candidates(missing, {constraint}, {x}, context), ErrorCode::InvalidArgument));
    CHECK(equal(retained, x, context));
    CHECK(take(gc::find_extrema(square, {x}, context)));
    CHECK(take(gc::lagrange_candidates(square, {constraint}, {x}, context)));
    Context measured;
    CHECK(take(gc::find_extrema(square, {x}, measured)));
    Budget budget;
    budget.max_steps = measured.steps_used();
    Context cumulative(budget);
    CHECK(take(gc::find_extrema(square, {x}, cumulative)));
    CHECK(fails(gc::find_extrema(square, {x}, cumulative), ErrorCode::ResourceLimit));
    return 0;
}

int unit_test_extrema(int, char **) {
    try {
        if (quadratic_classification() || large_centers() || affine_families() || finite_nonlinear() ||
            lagrange() || intervals() || levels() || domains() || contracts()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "extrema: %s\n", failure.message);
        return 1;
    }
    return 0;
}
