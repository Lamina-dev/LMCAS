#include <lmcas/differential_geometry.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <initializer_list>
#include <limits>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
namespace dg = lmcas::geometry;

template<class T>
static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Result decided(Outcome<std::optional<Result>> result) {
    auto value = take(std::move(result));
    if (!value) throw Failure{ErrorCode::InternalInvariant, "expected recognized differential geometry result"};
    return std::move(*value);
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static std::vector<Expression> entries(std::initializer_list<const char *> values, Context &context) {
    std::vector<Expression> result;
    for (const auto *value : values) result.push_back(expr(value, context));
    return result;
}
static bool equal(Expression left, Expression right, Context &context) {
    left = take(semantics::simplify(left, context)).expression();
    right = take(semantics::simplify(right, context)).expression();
    const auto proof = take(semantics::equivalent(left, right, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
static Expression at(const Expression &value, const std::vector<Rule> &point, Context &context) {
    return take(semantics::simplify(take(substitute(value, point, context)), context)).expression();
}
static bool holds(const Result &result, const std::vector<Rule> &point, Context &context) {
    for (const auto &condition : result.conditions()) {
        const auto proof = take(semantics::query(at(condition.subject, point, context), condition.property, context));
        if (proof.verdict() != (condition.truth ? Verdict::Proven : Verdict::Disproven)) return false;
    }
    return true;
}
static bool components(const Result &result, std::initializer_list<const char *> expected, Context &context) {
    if (result.expression().kind() != ExpressionKind::Vector || result.expression().child_count() != expected.size()) return false;
    std::size_t i = 0;
    for (const auto *value : expected)
        if (!equal(take(result.expression().child(i++)), expr(value, context), context)) return false;
    return true;
}
static std::vector<Expression> children(const Expression &value) {
    std::vector<Expression> result;
    for (std::size_t i = 0; i < value.child_count(); ++i) result.push_back(take(value.child(i)));
    return result;
}
template<class T>
static bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}

static int lie_derivatives() {
    Context context;
    const auto coords = entries({"x", "y", "z"}, context);
    CHECK(equal(decided(dg::lie_derivative(expr("x^2", context), entries({"1", "0", "0"}, context), coords, 1, context)).expression(), expr("2*x", context), context));
    CHECK(equal(decided(dg::lie_derivative(expr("x*y", context), entries({"y", "x", "0"}, context), coords, 1, context)).expression(), expr("x^2+y^2", context), context));
    CHECK(equal(decided(dg::lie_derivative(expr("x*y", context), entries({"y", "x", "0"}, context), coords, 2, context)).expression(), expr("4*x*y", context), context));
    CHECK(equal(decided(dg::lie_derivative(expr("x^2", context), entries({"3", "0", "0"}, context), coords, 2, context)).expression(), expr("18", context), context));
    CHECK(equal(decided(dg::lie_derivative(expr("x", context), entries({"0", "0", "0"}, context), coords, 1, context)).expression(), expr("0", context), context));
    CHECK(equal(decided(dg::lie_derivative(expr("x*y", context), entries({"1", "1", "1"}, context), coords, 0, context)).expression(), expr("x*y", context), context));
    CHECK(equal(decided(dg::lie_derivative(expr("x", context), {expr("1", context)}, {coords[0]}, 65, context)).expression(), expr("0", context), context));

    const auto bound = take(integral(coords[0], {coords[0], expr("0", context), coords[1]}, context));
    const auto capture = decided(dg::lie_derivative(bound, {expr("1", context)}, {coords[0]}, 1, context));
    CHECK(equal(capture.expression(), expr("0", context), context));
    for (const auto precision : {15, 100}) {
        const auto rounded = take(approximate(expr("3", context), precision, context));
        const auto result = decided(dg::lie_derivative(coords[0], {rounded}, {coords[0]}, 1, context));
        CHECK(result.expression().precision() == precision);
        CHECK(take(numeric_equal(result.expression(), rounded, context)));
        const auto value = take(add(coords[0], rounded, context));
        const auto unresolved = decided(dg::lie_derivative(value, {expr("1", context)}, {coords[0]}, 1, context));
        CHECK(unresolved.kind() == ResultKind::Unevaluated);
    }
    const auto function = take(symbolic_function("f", 1, context));
    const auto value = take(apply(function, {coords[0]}, context));
    CHECK(decided(dg::lie_derivative(value, {expr("1", context)}, {coords[0]}, 1, context)).kind() == ResultKind::Unevaluated);
    const auto conditional = decided(dg::lie_derivative(coords[0], {expr("1/a", context)}, {coords[0]}, 1, context));
    CHECK(!conditional.conditions().empty());
    CHECK(holds(conditional, {take(rule(expr("a", context), expr("2", context), context))}, context));
    CHECK(equal(at(conditional.expression(), {take(rule(expr("a", context), expr("2", context), context))}, context), expr("1/2", context), context));
    return 0;
}

static int forms() {
    Context context;
    const auto coords = entries({"x", "y", "z"}, context);
    const auto gradient = decided(dg::exterior_derivative({expr("x^2+y^2+z^2", context)}, 0, coords, context));
    CHECK(components(gradient, {"2*x", "2*y", "2*z"}, context));
    const auto square = decided(dg::exterior_derivative(children(gradient.expression()), 1, coords, context));
    CHECK(components(square, {"0", "0", "0"}, context));
    CHECK(components(decided(dg::exterior_derivative(entries({"z", "0", "x"}, context), 2, coords, context)), {"2"}, context));
    const auto alpha = decided(dg::exterior_derivative(entries({"0", "x", "x*y"}, context), 1, coords, context));
    CHECK(components(alpha, {"1", "y", "x"}, context));
    CHECK(components(decided(dg::exterior_derivative(children(alpha.expression()), 2, coords, context)), {"0"}, context));
    CHECK(components(decided(dg::exterior_derivative({coords[0]}, 3, coords, context)), {}, context));
    const auto four = entries({"x", "y", "z", "w"}, context);
    CHECK(components(decided(dg::exterior_derivative(entries({"z", "0", "0", "x", "0", "x"}, context), 2, four, context)), {"2", "0", "1", "0"}, context));
    // The omitted-index signs for d on a 3-form in four dimensions are +,-,+,-.
    CHECK(components(decided(dg::exterior_derivative(entries({"w", "z", "y", "x"}, context), 3, four, context)), {"0"}, context));
    CHECK(components(decided(dg::exterior_derivative(entries({"w", "0", "0", "0"}, context), 3, four, context)), {"-1"}, context));

    // The (2,3) basis coefficient contributes to the lexicographic (1,2,3) slot.
    const auto five = entries({"a", "b", "c", "d", "e"}, context);
    std::vector<Expression> two_form(10, expr("0", context));
    two_form[7] = five[1]; // omega_23=b, so d omega has +1 in the (1,2,3) position.
    const auto result = decided(dg::exterior_derivative(two_form, 2, five, context));
    CHECK(components(result, {"0", "0", "0", "0", "0", "0", "1", "0", "0", "0"}, context));
    CHECK(components(decided(dg::exterior_derivative(children(result.expression()), 3, five, context)), {"0", "0", "0", "0", "0"}, context));
    const auto top = decided(dg::exterior_derivative({expr("1/a", context)}, 3, coords, context));
    CHECK(top.kind() == ResultKind::Conditional && top.expression().child_count() == 0);
    CHECK(holds(top, {take(rule(expr("a", context), expr("2", context), context))}, context));
    for (const auto precision : {15, 100}) {
        const auto rounded = take(add(coords[0], take(approximate(expr("1", context), precision, context)), context));
        const auto derivative = decided(dg::exterior_derivative({rounded}, 0, coords, context));
        CHECK(derivative.kind() == ResultKind::Unevaluated);
    }
    return 0;
}

static int boundaries() {
    Context context;
    const auto coords = entries({"x", "y"}, context);
    const auto nonscalar = take(vector(entries({"1", "0"}, context), context));
    const auto one = expr("1", context);
    CHECK(fails(dg::lie_derivative(one, {one}, coords, 1, context), ErrorCode::InvalidArgument));
    CHECK(fails(dg::lie_derivative(nonscalar, {one}, {coords[0]}, 1, context), ErrorCode::InvalidArgument));
    CHECK(fails(dg::exterior_derivative({one}, 0, {one}, context), ErrorCode::InvalidArgument));
    CHECK(fails(dg::exterior_derivative({one}, 3, coords, context), ErrorCode::InvalidArgument));
    CHECK(fails(dg::exterior_derivative({one}, 1, coords, context), ErrorCode::InvalidArgument));
    CHECK(fails(dg::exterior_derivative({}, 0, {}, context), ErrorCode::InvalidArgument));
    auto moved = one;
    const auto saved = std::move(moved);
    CHECK(fails(dg::lie_derivative(moved, {one}, {coords[0]}, 1, context), ErrorCode::InvalidArgument));
    CHECK(saved);
    const auto run = [&](int task, Context &ctx) -> Outcome<std::optional<Result>> {
        switch (task) {
        case 0: return dg::lie_derivative(coords[0], {one, one}, coords, 2, ctx);
        default: return dg::exterior_derivative({coords[0]}, 0, coords, ctx);
        }
    };
    for (int task = 0; task < 2; ++task) {
        Context cancelled;
        cancelled.cancel();
        CHECK(fails(run(task, cancelled), ErrorCode::Cancelled));
        for (int bound = 0; bound < 4; ++bound) {
            Budget budget;
            if (bound == 0) budget.max_steps = 1;
            if (bound == 1) budget.max_output_nodes = 1;
            if (bound == 2) budget.max_depth = 1;
            if (bound == 3) budget.max_expansion_terms = 0;
            Context limited(budget);
            CHECK(fails(run(task, limited), ErrorCode::ResourceLimit));
        }
    }
    bool thread_ok = true;
    std::thread worker([&] {
        for (int task = 0; task < 2; ++task) thread_ok &= fails(run(task, context), ErrorCode::WrongThread);
    });
    worker.join();
    CHECK(thread_ok);
    Budget order_budget;
    order_budget.max_steps = 2000;
    Context limited_order(order_budget);
    CHECK(fails(dg::lie_derivative(one, {one}, {coords[0]}, std::numeric_limits<std::size_t>::max(), limited_order), ErrorCode::ResourceLimit));
    Budget form_budget;
    form_budget.max_expansion_terms = 5;
    Context limited_forms(form_budget);
    CHECK(fails(dg::exterior_derivative(entries({"1", "1", "1", "1"}, context), 1,
        entries({"a", "b", "c", "d"}, context), limited_forms), ErrorCode::ResourceLimit));
    const auto survivor = [] {
        Context temporary;
        return decided(dg::lie_derivative(expr("x", temporary), entries({"1/a"}, temporary),
            entries({"x"}, temporary), 1, temporary));
    }();
    CHECK(survivor.kind() == ResultKind::Conditional);
    CHECK(holds(survivor, {take(rule(expr("a", context), expr("2", context), context))}, context));
    CHECK(equal(at(survivor.expression(),
        {take(rule(expr("a", context), expr("2", context), context))}, context), expr("1/2", context), context));
    return 0;
}

int main() {
    try {
        CHECK(lie_derivatives() == 0);
        CHECK(forms() == 0);
        CHECK(boundaries() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
