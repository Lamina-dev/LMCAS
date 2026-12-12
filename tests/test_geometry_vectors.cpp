#include <lmcas/geometry.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/quantity.hpp>
#include <lmcas/text.hpp>
#include <lmcas/relations.hpp>

#include <cstdio>
#include <cstdlib>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
namespace geo = lmcas::geometry;
using semantics::ResultKind;
using semantics::Verdict;

template<class T>
T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}
semantics::Result decided(Outcome<std::optional<semantics::Result>> result) {
    auto answer = value(std::move(result));
    if (!answer) {
        std::fprintf(stderr, "unexpected undecided result\n");
        std::exit(1);
    }
    return std::move(*answer);
}
template<class T>
bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}
Expression number(std::int64_t n, Context &context) { return value(integer(n, context)); }
Expression vec(std::initializer_list<std::int64_t> values, Context &context) {
    std::vector<Expression> entries;
    for (const auto n : values) entries.push_back(number(n, context));
    return value(vector(std::move(entries), context));
}
bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto relation = value(relations::relation(RelationOp::Equal, left, right, context));
    return value(relations::truth(relation, context)).verdict() == Verdict::Proven;
}

bool exact_products() {
    Context context;
    const auto a = vec({1, 2, 3}, context), b = vec({4, 5, 6}, context), c = vec({2, -1, 4}, context);
    const auto dot = decided(geo::dot(a, b, context));
    CHECK(dot.kind() == ResultKind::Value && dot.expression().precision() == 0);
    CHECK(equal(dot.expression(), number(32, context), context));
    const auto cross = decided(geo::cross(a, b, context)).expression();
    CHECK(equal(cross, vec({-3, 6, -3}, context), context));
    CHECK(equal(decided(geo::dot(cross, a, context)).expression(), number(0, context), context));
    CHECK(equal(decided(geo::dot(cross, b, context)).expression(), number(0, context), context));
    CHECK(equal(decided(geo::cross(b, a, context)).expression(), value(negate(cross, context)), context));
    const auto triple = decided(geo::mixed(a, b, c, context)).expression();
    CHECK(equal(triple, number(-24, context), context));
    CHECK(equal(triple, decided(geo::mixed(b, c, a, context)).expression(), context));
    CHECK(equal(triple, decided(geo::dot(a, decided(geo::cross(b, c, context)).expression(), context)).expression(), context));
    CHECK(equal(decided(geo::mixed(a, b, a, context)).expression(), number(0, context), context));
    CHECK(equal(decided(geo::dot(vec({}, context), vec({}, context), context)).expression(), number(0, context), context));
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto symbolic = value(vector({x, y, number(1, context)}, context));
    CHECK(equal(decided(geo::dot(symbolic, vec({2, 3, 4}, context), context)).expression(),
        value(add(value(add(value(multiply(number(2, context), x, context)),
            value(multiply(number(3, context), y, context)), context)), number(4, context), context)), context));
    CHECK(equal(decided(geo::cross(symbolic, symbolic, context)).expression(), vec({0, 0, 0}, context), context));
    return true;
}

bool projections() {
    Context context;
    const auto a = vec({3, 4, 5}, context), b = vec({1, 2, 2}, context);
    const auto projected = decided(geo::project(a, b, context));
    CHECK(projected.kind() == ResultKind::Value);
    const auto coefficient = value(rational(number(7, context), number(3, context), context));
    CHECK(equal(projected.expression(), value(multiply(coefficient, b, context)), context));
    CHECK(equal(decided(geo::scalar_project(a, b, context)).expression(), number(7, context), context));
    const auto residual = value(subtract(a, projected.expression(), context));
    CHECK(equal(decided(geo::dot(residual, b, context)).expression(), number(0, context), context));
    CHECK(equal(decided(geo::project(projected.expression(), b, context)).expression(), projected.expression(), context));
    CHECK(equal(decided(geo::project(a, vec({0, 0, 0}, context), context)).expression(), vec({0, 0, 0}, context), context));
    CHECK(fails(geo::scalar_project(a, vec({0, 0, 0}, context), context), ErrorCode::Domain));
    CHECK(equal(decided(geo::project(vec({}, context), vec({}, context), context)).expression(), vec({}, context), context));
    CHECK(fails(geo::scalar_project(vec({}, context), vec({}, context), context), ErrorCode::Domain));
    const auto x = value(symbol("x", context));
    const auto direction = value(vector({x, number(1, context)}, context));
    const auto conditional = decided(geo::project(vec({2, 3}, context), direction, context));
    CHECK(conditional.kind() == ResultKind::Conditional && !conditional.conditions().empty());
    auto hypotheses = value(Assumptions::create(conditional.conditions(), context));
    Context known({}, {}, std::move(hypotheses));
    const auto symbolic_residual = value(subtract(vec({2, 3}, known), conditional.expression(), known));
    CHECK(equal(decided(geo::dot(symbolic_residual, direction, known)).expression(), number(0, known), known));
    const auto scalar = decided(geo::scalar_project(vec({2, 3}, context), direction, context));
    CHECK(scalar.kind() == ResultKind::Conditional && !scalar.conditions().empty());
    return true;
}

bool complex_bilinear() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto i = value(complex(zero, one, context));
    const auto isotropic = value(vector({one, i, zero}, context));
    CHECK(equal(decided(geo::dot(isotropic, isotropic, context)).expression(), zero, context));
    const auto a = value(vector({i, one, zero}, context)), b = vec({1, 0, 1}, context);
    const auto cross = decided(geo::cross(a, b, context)).expression();
    CHECK(equal(cross, value(vector({one, value(negate(i, context)), number(-1, context)}, context)), context));
    CHECK(equal(decided(geo::dot(cross, a, context)).expression(), zero, context));
    CHECK(equal(decided(geo::mixed(a, b, vec({0, 0, 1}, context), context)).expression(), number(-1, context), context));
    CHECK(equal(decided(geo::project(a, isotropic, context)).expression(), vec({0, 0, 0}, context), context));
    CHECK(fails(geo::scalar_project(a, isotropic, context), ErrorCode::Domain));
    const auto imaginary_axis = value(vector({i, zero}, context));
    CHECK(equal(decided(geo::project(vec({2, 3}, context), imaginary_axis, context)).expression(), vec({2, 0}, context), context));
    CHECK(equal(decided(geo::scalar_project(vec({2, 3}, context), imaginary_axis, context)).expression(), number(2, context), context));
    const auto approximate_i = value(complex(zero, value(approximate(one, 100, context)), context));
    const auto rounded = decided(geo::dot(value(vector({approximate_i}, context)), value(vector({i}, context)), context)).expression();
    CHECK(rounded.precision() == 100 && value(numeric_equal(rounded, number(-1, context), context)));
    return true;
}

bool final_rounding() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    for (const auto precision : {15, 100}) {
        const auto scale = value(exact(precision == 15 ? "1e8" : "1e60", context));
        const auto next = value(add(scale, one, context));
        const auto after = value(add(next, one, context));
        const auto approximate_next = value(approximate(next, precision, context));
        const auto a = value(vector({approximate_next, scale, zero}, context));
        const auto b = value(vector({after, approximate_next, zero}, context));
        const auto cross = decided(geo::cross(a, b, context)).expression();
        const auto last = value(cross.child(2));
        CHECK(last.precision() == precision && value(numeric_equal(last, one, context)));
        const auto dot = decided(geo::dot(value(vector({approximate_next, value(negate(scale, context))}, context)),
            value(vector({approximate_next, after}, context)), context)).expression();
        CHECK(dot.precision() == precision && value(numeric_equal(dot, one, context)));
        const auto mixed = decided(geo::mixed(vec({0, 0, 1}, context), a, b, context)).expression();
        CHECK(mixed.precision() == precision && value(numeric_equal(mixed, one, context)));
        const auto huge = value(approximate(value(exact("1e1000", context)), precision, context));
        const auto cancelling = value(vector({huge, one, value(negate(huge, context))}, context));
        const auto direction = vec({1, 1, 1}, context);
        const auto projected = decided(geo::project(cancelling, direction, context)).expression();
        const auto third = value(round_result(value(rational(one, number(3, context), context)), precision, context));
        for (std::size_t index = 0; index < 3; ++index) {
            const auto component = value(projected.child(index));
            CHECK(component.precision() == precision && value(numeric_equal(component, third, context)));
        }
        const auto scalar = decided(geo::scalar_project(cancelling, direction, context)).expression();
        const auto expected = value(round_result(value(divide(one, value(apply(Function::Sqrt, number(3, context), context)), context)), precision, context));
        CHECK(scalar.precision() == precision && value(numeric_equal(scalar, expected, context)));
    }
    const auto binary = value(import_binary64(0.1, context));
    const auto decimal = value(exact("-0.1", context));
    const auto stored = decided(geo::dot(value(vector({binary, decimal}, context)), vec({1, 1}, context), context)).expression();
    const auto difference = value(rational(one, value(exact("180143985094819840", context)), context));
    CHECK(value(numeric_equal(stored, value(round_result(difference, binary.precision(), context)), context)));
    const auto x = value(symbol("x", context));
    const auto rounded_one = value(approximate(one, 15, context));
    const auto symbolic = decided(geo::dot(value(vector({rounded_one, x}, context)), vec({1, 1}, context), context));
    CHECK(symbolic.expression().kind() == ExpressionKind::RoundResult);
    const auto bound = value(substitute(symbolic.expression(), value(rule(x, one, context)), context));
    CHECK(value(numeric_equal(value(semantics::simplify(bound, context)).expression(), number(2, context), context)));
    const auto unresolved = value(add(rounded_one, x, context));
    CHECK(!value(geo::dot(value(vector({unresolved}, context)), vec({1}, context), context)));
    const auto high = value(approximate(one, 100, context));
    const auto maximum = decided(geo::dot(value(vector({rounded_one, high}, context)), vec({1, 1}, context), context)).expression();
    CHECK(maximum.precision() == 100 && value(numeric_equal(maximum, number(2, context), context)));
    return true;
}

bool quantity_coefficients() {
    Context context;
    const auto large = value(approximate(value(exact("1e30", context)), 15, context));
    const auto positive = value(units::quantity(large, "m", context));
    const auto negative = value(units::quantity(value(negate(large, context)), "m", context));
    const auto unit = value(units::quantity(number(1, context), "m", context));
    const auto entries = value(vector({positive, unit, negative}, context));
    const auto result = decided(geo::dot(entries, vec({1, 1, 1}, context), context));
    CHECK(result.kind() == ResultKind::Value);
    CHECK(result.expression().kind() == ExpressionKind::Quantity);
    const auto result_dimension = value(units::dimension_of(result.expression(), context));
    const auto unit_dimension = value(units::dimension_of(unit, context));
    CHECK(result_dimension && unit_dimension && units::same_structure(*result_dimension, *unit_dimension));
    const auto coefficient = value(units::strip_display(result.expression(), context));
    CHECK(coefficient.precision() == 15 && value(numeric_equal(coefficient, number(1, context), context)));
    return true;
}

bool domains_and_failures() {
    Context context;
    const auto a = vec({1, 2, 3}, context), b = vec({1, 2}, context);
    CHECK(fails(geo::dot(a, b, context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::cross(b, b, context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::mixed(a, a, b, context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::project(a, b, context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::scalar_project(a, b, context), ErrorCode::InvalidArgument));
    CHECK(fails(geo::dot(number(1, context), a, context), ErrorCode::InvalidArgument));
    const auto x = value(symbol("x", context)), one = number(1, context);
    const auto inverse = value(divide(one, x, context));
    const auto conditional = decided(geo::dot(value(vector({inverse}, context)), vec({0}, context), context));
    CHECK(conditional.kind() == ResultKind::Conditional && !conditional.conditions().empty());
    CHECK(equal(conditional.expression(), number(0, context), context));
    const auto source = value(vector({inverse, number(0, context), number(0, context)}, context));
    const auto cross = decided(geo::cross(source, source, context));
    CHECK(cross.kind() == ResultKind::Conditional && !cross.conditions().empty());
    CHECK(equal(cross.expression(), vec({0, 0, 0}, context), context));
    auto hypotheses = value(Assumptions::create({{x, semantics::Property::Nonzero, false}}, context));
    Context singular({}, {}, std::move(hypotheses));
    CHECK(fails(geo::dot(value(vector({inverse}, context)), vec({0}, context), singular), ErrorCode::Domain));
    CHECK(fails(geo::cross(source, source, singular), ErrorCode::Domain));
    auto moved = a;
    const auto retained = std::move(moved);
    CHECK(fails(geo::dot(moved, retained, context), ErrorCode::InvalidArgument));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(geo::dot(a, a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(geo::cross(a, a, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_steps = 3;
    Context steps(budget);
    CHECK(fails(geo::cross(a, a, steps), ErrorCode::ResourceLimit));
    budget = Budget{};
    budget.max_output_nodes = 2;
    Context nodes(budget);
    CHECK(fails(geo::project(a, a, nodes), ErrorCode::ResourceLimit));
    const auto calls = value(parse("vector(call(\"f\",1,x),call(\"g\",1,x))", context));
    budget = Budget{};
    budget.max_output_nodes = 5;
    Context result_nodes(budget);
    CHECK(fails(geo::dot(calls, vec({1, 0}, context), result_nodes), ErrorCode::ResourceLimit));
    budget = Budget{};
    budget.max_expansion_terms = 2;
    Context terms(budget);
    CHECK(fails(geo::dot(a, a, terms), ErrorCode::ResourceLimit));
    const auto large = value(exact("1180591620717411303424", context));
    const auto large_vector = value(vector({large}, context));
    budget = Budget{};
    budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(fails(geo::dot(large_vector, large_vector, bits), ErrorCode::ResourceLimit));
    bool wrong_thread = false;
    std::thread other([&] { wrong_thread = fails(geo::mixed(a, a, a, context), ErrorCode::WrongThread); });
    other.join();
    CHECK(wrong_thread);
    const auto survivor = [] {
        Context temporary;
        return decided(geo::cross(vec({1, 0, 0}, temporary), vec({0, 1, 0}, temporary), temporary)).expression();
    }();
    CHECK(equal(survivor, vec({0, 0, 1}, context), context));
    CHECK(equal(decided(geo::dot(survivor, survivor, context)).expression(), one, context));
    return true;
}
} // namespace

int main() {
    return exact_products() && projections() && complex_bilinear() && final_rounding() &&
        quantity_coefficients() && domains_and_failures() ? 0 : 1;
}
