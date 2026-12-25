#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include "semantics/scope.hpp"

#include <cstdio>
#include <thread>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::solve;
using semantics::Property;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Budget aggregate_budget() {
    Budget budget;
    budget.max_steps = 200'000'000;
    return budget;
}
static PolynomialSolutions preimages(const Expression &value, const Expression &variable,
                                    const Expression &target, RootDomain domain, Context &context) {
    auto result = take(calculus::preimages(value, variable, target, domain, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "expected polynomial preimages"};
    return std::move(*result);
}
static FinitePolynomialSolutions finite(const Expression &value, const Expression &variable,
                                        const Expression &target, RootDomain domain, Context &context) {
    auto result = preimages(value, variable, target, domain, context);
    auto *roots = std::get_if<FinitePolynomialSolutions>(&result);
    if (!roots) throw Failure{ErrorCode::InternalInvariant, "expected finite preimages"};
    return std::move(*roots);
}
static int equal(const Expression &value, const Expression &expected, Context &context) {
    CHECK(take(semantics::equivalent(value, expected, context)).verdict() == Verdict::Proven);
    return 0;
}
static int residual(const Expression &value, const Expression &variable, const Expression &target,
                    const PolynomialRoot &root, Context &context) {
    return equal(take(substitute(value, take(rule(variable, root.value, context)), context)), target, context);
}

static int historical_examples() {
    Context context(aggregate_budget());
    const auto x = expr("x", context);
    const auto five = expr("5", context);
    const auto linear = expr("2*x+1", context);
    const auto first = finite(linear, x, five, RootDomain::Real, context);
    CHECK(first.roots.size() == 1 && first.roots[0].multiplicity == 1);
    CHECK(equal(first.roots[0].value, expr("2", context), context) == 0);
    CHECK(residual(linear, x, five, first.roots[0], context) == 0);
    const auto linear_derivative = take(calculus::inverse_derivative(linear, x, five, context));
    CHECK(linear_derivative && linear_derivative->kind() == semantics::ResultKind::Value);
    CHECK(linear_derivative->conditions().empty());
    CHECK(equal(linear_derivative->expression(), expr("1/2", context), context) == 0);

    const auto square = expr("x^2", context), four = expr("4", context);
    const auto quadratic = finite(square, x, four, RootDomain::Real, context);
    CHECK(quadratic.roots.size() == 2);
    CHECK(equal(quadratic.roots[0].value, expr("-2", context), context) == 0);
    CHECK(equal(quadratic.roots[1].value, expr("2", context), context) == 0);
    for (const auto &root : quadratic.roots) {
        CHECK(root.multiplicity == 1);
        CHECK(residual(square, x, four, root, context) == 0);
    }
    CHECK(!take(calculus::inverse_derivative(square, x, four, context)));

    const auto cube = expr("x^3", context), eight = expr("8", context);
    const auto cubic = finite(cube, x, eight, RootDomain::Real, context);
    CHECK(cubic.roots.size() == 1 && cubic.roots[0].multiplicity == 1);
    CHECK(equal(cubic.roots[0].value, expr("2", context), context) == 0);
    const auto cubic_derivative = take(calculus::inverse_derivative(cube, x, eight, context));
    CHECK(cubic_derivative);
    CHECK(equal(cubic_derivative->expression(), expr("1/12", context), context) == 0);
    const auto complex_cubic = finite(cube, x, eight, RootDomain::Complex, context);
    CHECK(complex_cubic.roots.size() == 3);
    for (const auto &root : complex_cubic.roots)
        CHECK(residual(cube, x, eight, root, context) == 0);
    return 0;
}

static int solution_variants() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), zero = expr("0", context);
    const auto one = expr("1", context), two = expr("2", context);
    for (const auto domain : {RootDomain::Real, RootDomain::Complex}) {
        const auto all = preimages(one, x, one, domain, context);
        CHECK(std::holds_alternative<AllPolynomialSolutions>(all));
        CHECK(std::get<AllPolynomialSolutions>(all).domain == domain);
        CHECK(std::holds_alternative<NoPolynomialSolutions>(preimages(one, x, two, domain, context)));
    }
    CHECK(!take(calculus::inverse_derivative(one, x, one, context)));
    const auto absent = calculus::inverse_derivative(one, x, two, context);
    CHECK(!absent && absent.error().code == ErrorCode::Domain);
    const auto square = expr("x^2", context), negative = expr("-1", context);
    CHECK(std::holds_alternative<NoPolynomialSolutions>(preimages(square, x, negative, RootDomain::Real, context)));
    const auto no_real = calculus::inverse_derivative(square, x, negative, context);
    CHECK(!no_real && no_real.error().code == ErrorCode::Domain);
    const auto complex_roots = finite(square, x, negative, RootDomain::Complex, context);
    CHECK(complex_roots.roots.size() == 2);
    CHECK(equal(complex_roots.roots[0].value, expr("complex(0,-1)", context), context) == 0);
    CHECK(equal(complex_roots.roots[1].value, expr("complex(0,1)", context), context) == 0);

    const auto cube = expr("x^3", context);
    const auto repeated = finite(cube, x, zero, RootDomain::Real, context);
    CHECK(repeated.roots.size() == 1 && repeated.roots[0].multiplicity == 3);
    CHECK(equal(repeated.roots[0].value, zero, context) == 0);
    const auto singular = calculus::inverse_derivative(cube, x, zero, context);
    CHECK(!singular && singular.error().code == ErrorCode::Domain);
    const auto multiple = finite(expr("(x-1)^3*(x+2)^2", context), x, zero, RootDomain::Complex, context);
    CHECK(multiple.roots.size() == 2);
    CHECK(multiple.roots[0].multiplicity == 2 && multiple.roots[1].multiplicity == 3);
    CHECK(equal(multiple.roots[0].value, expr("-2", context), context) == 0);
    CHECK(equal(multiple.roots[1].value, one, context) == 0);

    for (const char *source : {"sin(x)", "a*x", "1/x"}) {
        const auto value = expr(source, context);
        CHECK(!take(calculus::preimages(value, x, one, RootDomain::Real, context)));
        CHECK(!take(calculus::inverse_derivative(value, x, one, context)));
    }
    const auto unknown = take(apply(take(symbolic_function("f", 1, context)), {x}, context));
    CHECK(!take(calculus::preimages(unknown, x, one, RootDomain::Real, context)));
    CHECK(!take(calculus::inverse_derivative(unknown, x, one, context)));
    const auto approximate = take(multiply(take(import_binary64(2.0, context)), x, context));
    CHECK(!take(calculus::preimages(approximate, x, one, RootDomain::Real, context)));
    CHECK(!take(calculus::inverse_derivative(approximate, x, one, context)));
    return 0;
}

static int hygiene_and_assumptions() {
    Context setup;
    const auto x = expr("x", setup), zero = expr("0", setup), four = expr("4", setup);
    const auto assumptions = take(Assumptions::create({{x, Property::Positive}}, setup));
    Context context(aggregate_budget(), {}, assumptions);
    // The target's x is a parameter, not the inverse unknown.
    CHECK(!take(calculus::preimages(x, x, x, RootDomain::Real, context)));
    CHECK(!take(calculus::inverse_derivative(x, x, x, context)));
    CHECK(!take(calculus::preimages(expr("2*x+1", context), x, x, RootDomain::Complex, context)));
    const auto collision = expr("__inverse_0", context);
    const auto fresh_collision = expr("__inverse_local", context);
    CHECK(!take(calculus::preimages(x, x, fresh_collision, RootDomain::Real, context)));
    CHECK(!take(calculus::preimages(take(multiply(fresh_collision, x, context)), x, zero, RootDomain::Real, context)));
    CHECK(!take(calculus::preimages(x, x, collision, RootDomain::Real, context)));
    CHECK(!take(calculus::preimages(take(multiply(collision, x, context)), x, zero, RootDomain::Real, context)));
    const auto body = take(add(take(multiply(expr("2", context), collision, context)), expr("1", context), context));
    const auto renamed = finite(body, collision, expr("5", context), RootDomain::Real, context);
    CHECK(renamed.roots.size() == 1 && equal(renamed.roots[0].value, expr("2", context), context) == 0);
    const auto slope = take(calculus::inverse_derivative(body, collision, expr("5", context), context));
    CHECK(slope && equal(slope->expression(), expr("1/2", context), context) == 0);

    const auto square = expr("x^2", context);
    CHECK(finite(square, x, four, RootDomain::Real, context).roots.size() == 2);
    CHECK(!take(calculus::inverse_derivative(square, x, four, context)));
    const auto singular = calculus::inverse_derivative(expr("x^3", context), x, zero, context);
    CHECK(!singular && singular.error().code == ErrorCode::Domain);
    return 0;
}

static int fresh_scopes() {
    Context setup;
    const auto x = expr("x", setup), input = expr("2*x+1", setup), target = expr("5", setup);
    const std::vector<semantics::Condition> facts{{expr("__inverse_local", setup), Property::Zero},
        {expr("__inverse_local_", setup), Property::Zero}};
    const auto check = [&](Context &context) {
        const auto roots = finite(input, x, target, RootDomain::Real, context);
        CHECK(roots.roots.size() == 1 && equal(roots.roots[0].value, expr("2", setup), context) == 0);
        const auto slope = take(calculus::inverse_derivative(input, x, target, context));
        CHECK(slope && equal(slope->expression(), expr("1/2", setup), context) == 0);
        CHECK(slope->conditions().empty());
        return 0;
    };
    Context assumed({}, {}, take(Assumptions::create(facts, setup)));
    CHECK(check(assumed) == 0);
    Context local;
    detail::AssumptionScope scope(local, facts);
    CHECK(check(local) == 0);
    return 0;
}

static int algebraic_points() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), two = expr("2", context), one = expr("1", context);
    const auto cube = expr("x^3", context);
    const auto roots = finite(cube, x, two, RootDomain::Real, context);
    CHECK(roots.roots.size() == 1 && roots.roots[0].multiplicity == 1);
    const auto point = roots.roots[0].value;
    CHECK(point.kind() == ExpressionKind::AlgebraicRoot);
    CHECK(take(semantics::query(point, Property::Real, context)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(point, Property::Nonzero, context)).verdict() == Verdict::Proven);
    CHECK(residual(cube, x, two, roots.roots[0], context) == 0);
    const auto inverse = take(calculus::inverse_derivative(cube, x, two, context));
    CHECK(inverse && inverse->kind() == semantics::ResultKind::Value && inverse->conditions().empty());
    const auto slope = take(multiply(expr("3", context), take(power(point, two, context)), context));
    CHECK(equal(take(multiply(inverse->expression(), slope, context)), one, context) == 0);
    CHECK(equal(inverse->expression(), take(divide(point, expr("6", context), context)), context) == 0);

    const auto repeated = expr("(x^3-2)^2", context), zero = expr("0", context);
    const auto repeated_roots = finite(repeated, x, zero, RootDomain::Real, context);
    CHECK(repeated_roots.roots.size() == 1 && repeated_roots.roots[0].multiplicity == 2);
    const auto singular = calculus::inverse_derivative(repeated, x, zero, context);
    CHECK(!singular && singular.error().code == ErrorCode::Domain);
    CHECK(!take(calculus::inverse_derivative(expr("x^2", context), x, two, context)));
    return 0;
}

static int execution_contracts() {
    Context setup;
    const auto x = expr("x", setup), input = expr("(x-1)^2*(x^3-2)", setup), zero = expr("0", setup);
    for (int limit = 0; limit < 5; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_depth = 1;
        if (limit == 3) budget.max_integer_bits = 1;
        if (limit == 4) budget.max_expansion_terms = 1;
        Context limited(budget), inverse_limited(budget);
        const auto result = calculus::preimages(input, x, zero, RootDomain::Real, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
        const auto inverse = calculus::inverse_derivative(input, x, zero, inverse_limited);
        CHECK(!inverse && inverse.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = calculus::preimages(input, x, zero, RootDomain::Real, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto inverse_stopped = calculus::inverse_derivative(input, x, zero, cancelled);
    CHECK(!inverse_stopped && inverse_stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = calculus::preimages(input, x, zero, RootDomain::Real, setup);
        const auto inverse = calculus::inverse_derivative(input, x, zero, setup);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread &&
            !inverse && inverse.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);

    const auto vector = take(lmcas::vector({x}, setup));
    const auto bad_variable = calculus::preimages(input, zero, zero, RootDomain::Real, setup);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    const auto bad_inverse_variable = calculus::inverse_derivative(input, zero, zero, setup);
    CHECK(!bad_inverse_variable && bad_inverse_variable.error().code == ErrorCode::InvalidArgument);
    for (const auto &value : {vector, input}) {
        const auto target = value.shape().value().kind == ShapeKind::Vector ? zero : vector;
        const auto bad = calculus::preimages(value, x, target, RootDomain::Real, setup);
        CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
        const auto bad_inverse = calculus::inverse_derivative(value, x, target, setup);
        CHECK(!bad_inverse && bad_inverse.error().code == ErrorCode::InvalidArgument);
    }
    const auto bad_domain = calculus::preimages(input, x, zero, static_cast<RootDomain>(-1), setup);
    CHECK(!bad_domain && bad_domain.error().code == ErrorCode::InvalidArgument);
    auto moved = x;
    const auto saved = std::move(moved);
    const auto bad_value = calculus::preimages(moved, saved, zero, RootDomain::Real, setup);
    CHECK(!bad_value && bad_value.error().code == ErrorCode::InvalidArgument);
    return 0;
}

static int result_lifetime() {
    std::optional<PolynomialSolutions> roots;
    std::optional<semantics::Result> inverse;
    {
        Context context(aggregate_budget());
        const auto x = expr("x", context), cube = expr("x^3", context), two = expr("2", context);
        roots = take(calculus::preimages(cube, x, two, RootDomain::Real, context));
        inverse = take(calculus::inverse_derivative(cube, x, two, context));
    }
    CHECK(roots && inverse);
    const auto *finite_roots = std::get_if<FinitePolynomialSolutions>(&*roots);
    CHECK(finite_roots && finite_roots->roots.size() == 1);
    Context context(aggregate_budget());
    const auto point = finite_roots->roots[0].value;
    CHECK(equal(take(power(point, expr("3", context), context)), expr("2", context), context) == 0);
    CHECK(equal(inverse->expression(), take(divide(point, expr("6", context), context)), context) == 0);
    return 0;
}

int main() {
    try {
        if (historical_examples() || solution_variants() || hygiene_and_assumptions() ||
            fresh_scopes() || algebraic_points() || execution_contracts() || result_lifetime()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "inverse calculus failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
