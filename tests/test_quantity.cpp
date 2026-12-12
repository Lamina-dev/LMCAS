#include <lmcas/quantity.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>
#include <lmcas/sets.hpp>

#include <cstdio>
#include <cstdlib>
#include <optional>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

template<class T>
T take(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}

Expression n(std::int64_t value, Context &context) { return take(integer(value, context)); }
Expression q(std::int64_t numerator, std::int64_t denominator, Context &context) {
    return take(rational(n(numerator, context), n(denominator, context), context));
}
Expression quantity(std::int64_t value, std::string_view unit, Context &context) {
    return take(units::quantity(n(value, context), unit, context));
}
bool equal(const Expression &left, const Expression &right, Context &context) {
    return take(numeric_equal(left, right, context));
}
bool displayed(const Expression &value, const Expression &expected, Context &context) {
    return equal(take(units::strip_display(value, context)), expected, context);
}

bool conversion_and_arithmetic() {
    Context context;
    const auto distance = quantity(2, "km", context);
    CHECK(distance.kind() == ExpressionKind::Quantity && distance.child_count() == 1);
    CHECK(distance.quantity() && distance.quantity()->display_unit == "km");
    CHECK(displayed(distance, n(2, context), context));
    CHECK(equal(take(units::strip_base(distance, context)), n(2000, context), context));
    const auto metres = take(units::convert(distance, "m", context));
    CHECK(displayed(metres, n(2000, context), context));
    CHECK(metres.quantity()->display_unit == "m");
    const auto extra = quantity(500, "m", context);
    const auto left = take(add(distance, extra, context));
    CHECK(left.quantity()->display_unit == "km" && displayed(left, q(5, 2, context), context));
    const auto right = take(add(extra, distance, context));
    CHECK(right.quantity()->display_unit == "m" && displayed(right, n(2500, context), context));
    CHECK(displayed(take(subtract(distance, extra, context)), q(3, 2, context), context));
    CHECK(displayed(take(negate(distance, context)), n(-2, context), context));
    const auto seconds = quantity(4, "s", context);
    const auto speed = take(divide(distance, seconds, context));
    CHECK(displayed(speed, q(1, 2, context), context));
    CHECK(equal(take(units::strip_base(speed, context)), n(500, context), context));
    const auto expected = take(units::divide(take(units::base_dimension("m", context)),
        take(units::base_dimension("s", context)), context));
    const auto speed_dimension = take(units::dimension_of(speed, context));
    CHECK(speed_dimension && units::same_structure(*speed_dimension, expected));
    const auto recovered = take(multiply(speed, seconds, context));
    CHECK(displayed(recovered, n(2, context), context));
    CHECK(equal(take(units::strip_base(recovered, context)), n(2000, context), context));
    const auto ratio = take(divide(distance, quantity(1, "m", context), context));
    CHECK(!ratio.quantity() && equal(ratio, n(2000, context), context));
    const auto doubled = take(multiply(n(2, context), distance, context));
    CHECK(doubled.quantity()->display_unit == "km" && displayed(doubled, n(4, context), context));
    CHECK(displayed(take(divide(distance, n(2, context), context)), n(1, context), context));
    const auto inverse = take(divide(n(2, context), distance, context));
    CHECK(equal(take(units::strip_base(inverse, context)), q(1, 1000, context), context));
    const auto inverse_dimension = take(units::dimension_of(inverse, context));
    CHECK(inverse_dimension && units::same_structure(*inverse_dimension,
        take(units::power(take(units::base_dimension("m", context)), n(-1, context), context))));
    const auto ordinary = n(7, context);
    CHECK(same_structure(take(units::strip_base(ordinary, context)), ordinary));
    CHECK(same_structure(take(units::strip_display(ordinary, context)), ordinary));
    CHECK(same_structure(take(units::quantity(ordinary, "1", context)), ordinary));
    const auto scaled_unitless = take(units::definition({}, n(100, context), context));
    CHECK(equal(take(units::quantity(ordinary, "percent-scale", scaled_unitless, context)), n(700, context), context));
    return true;
}

bool powers_and_failures() {
    Context context;
    const auto metre = quantity(1, "m", context);
    const auto second = quantity(1, "s", context);
    const auto mismatch = add(metre, second, context);
    CHECK(!mismatch && mismatch.error().code == ErrorCode::Domain);
    CHECK(!subtract(metre, n(1, context), context));
    CHECK(!units::convert(metre, "s", context));
    CHECK(!units::convert(n(1, context), "m", context));
    CHECK(!units::quantity(metre, "s", context));
    CHECK(!units::quantity(n(1, context), "unknown_unit", context));
    CHECK(!units::quantity(n(1, context), "", take(units::resolve("m", context)), context));
    CHECK(!units::convert(metre, "", take(units::resolve("m", context)), context));
    CHECK(!power(metre, take(approximate(n(2, context), 15, context)), context));
    CHECK(!power(metre, second, context));
    CHECK(!power(metre, take(symbol("x", context)), context));
    CHECK(!apply(Function::Sin, metre, context));
    const auto zero_divisor = divide(metre, quantity(0, "s", context), context);
    CHECK(!zero_divisor && zero_divisor.error().code == ErrorCode::Domain);
    const auto square = take(power(quantity(3, "cm", context), n(2, context), context));
    CHECK(equal(square.quantity()->unit.scale_to_base(), n(1, context), context));
    CHECK(displayed(square, q(9, 10000, context), context));
    const auto root = take(power(square, q(1, 2, context), context));
    CHECK(root.precision() == 0);
    CHECK(displayed(take(round_result(root, 100, context)), q(3, 100, context), context));
    const auto root_dimension = take(units::dimension_of(root, context));
    CHECK(root_dimension && units::same_structure(*root_dimension,
        take(units::base_dimension("m", context))));
    const auto function_root = take(apply(Function::Sqrt, square, context));
    CHECK(equal(take(round_result(take(units::strip_base(function_root, context)), 100, context)), q(3, 100, context), context));
    const auto absolute = take(semantics::simplify(
        take(apply(Function::Abs, quantity(-3, "cm", context), context)), context)).expression();
    CHECK(displayed(absolute, n(3, context), context));
    const auto third = take(power(metre, q(1, 3, context), context));
    CHECK(equal(third.quantity()->unit.dimension().powers()[0].exponent, q(1, 3, context), context));
    const auto huge = take(exact("123456789012345678901234567890123456789", context));
    const auto huge_power = take(power(metre, huge, context));
    CHECK(equal(huge_power.quantity()->unit.dimension().powers()[0].exponent, huge, context));
    CHECK(equal(take(power(metre, n(0, context), context)), n(1, context), context));
    const auto unitless = take(units::quantity(n(4, context), "1", context));
    CHECK(equal(take(round_result(take(power(unitless, q(1, 2, context), context)), 100, context)), n(2, context), context));
    CHECK(power(unitless, take(approximate(q(1, 2, context), 15, context)), context));
    return true;
}

bool stored_points() {
    Context context;
    const auto centimetre = quantity(1, "cm", context);
    const auto imported = take(units::quantity(take(import_binary64(0.01, context)), "m", context));
    auto less = take(relations::relation(RelationOp::Less, centimetre, imported, context));
    CHECK(take(relations::truth(less, context)).verdict() == semantics::Verdict::Proven);
    CHECK(take(semantics::equivalent(centimetre, imported, context)).verdict() == semantics::Verdict::Disproven);
    const auto source = take(units::quantity(take(import_binary64(2.5, context)), "cm", context));
    const auto target = take(units::quantity(q(1, 40, context), "m", context));
    const auto equality = take(relations::relation(RelationOp::Equal, source, target, context));
    CHECK(take(relations::truth(equality, context)).verdict() == semantics::Verdict::Proven);
    CHECK(take(semantics::equivalent(source, target, context)).verdict() == semantics::Verdict::Proven);
    const auto complex_source = take(units::quantity(take(complex(take(import_binary64(2.5, context)),
        take(import_binary64(-0.5, context)), context)), "cm", context));
    const auto complex_target = take(units::quantity(take(complex(q(1, 40, context), q(-1, 200, context), context)), "m", context));
    const auto complex_equality = take(relations::relation(RelationOp::Equal, complex_source, complex_target, context));
    CHECK(take(relations::truth(complex_equality, context)).verdict() == semantics::Verdict::Proven);
    const auto low_precision = take(units::quantity(take(approximate(q(12345, 10000, context), 3, context)), "cm", context));
    const auto scaled = take(units::strip_base(low_precision, context));
    CHECK(scaled.precision() == 3 && equal(scaled, q(123, 10000, context), context));
    const auto rounded = take(approximate(quantity(12345, "mm", context), 3, context));
    CHECK(rounded.quantity()->display_unit == "mm");
    CHECK(displayed(rounded, n(12300, context), context));
    CHECK(take(units::strip_display(rounded, context)).precision() == 3);
    const auto boundary = take(round_result(quantity(12345, "mm", context), 3, context));
    CHECK(boundary.quantity() && displayed(boundary, n(12300, context), context));
    for (const auto precision : {15, 100}) {
        const auto approximate_value = take(approximate(q(1, 3, context), precision, context));
        const auto annotated = take(units::quantity(approximate_value, "cm", context));
        CHECK(same_structure(take(units::strip_display(annotated, context)), approximate_value));
        CHECK(take(units::strip_base(annotated, context)).precision() == precision);
        CHECK(take(units::strip_display(take(units::convert(annotated, "m", context)), context)).precision() == precision);
    }
    const auto source_vector = take(units::quantity(take(vector({
        take(import_binary64(2.5, context)), take(import_binary64(-0.5, context))}, context)), "cm", context));
    const auto target_vector = take(units::quantity(take(vector({q(1, 40, context), q(-1, 200, context)}, context)),
        "m", context));
    const auto vector_equality = take(relations::relation(RelationOp::Equal, source_vector, target_vector, context));
    CHECK(take(relations::truth(vector_equality, context)).verdict() == semantics::Verdict::Proven);
    const auto range = take(sets::interval(quantity(1, "km", context), quantity(1001, "m", context),
        true, true, context));
    CHECK(take(sets::contains(range, quantity(1000, "m", context), context)).verdict() == semantics::Verdict::Proven);
    const auto wrong_dimension = sets::contains(range, n(1000, context), context);
    CHECK(!wrong_dimension && wrong_dimension.error().code == ErrorCode::Domain);
    return true;
}

bool metadata_and_graph() {
    Context context;
    const auto dimension = take(units::base_dimension("user::score", context));
    const auto hundred = take(units::definition(dimension, n(100, context), context));
    const auto base = take(units::definition(dimension, n(1, context), context));
    const std::string label("level\0private", 13);
    const auto value = take(units::quantity(n(3, context), label, hundred, context));
    CHECK(value.quantity()->display_unit == label);
    CHECK(displayed(take(units::convert(value, "score", base, context)), n(300, context), context));
    const auto bytes = take(encode(value, context));
    const auto restored = take(decode(bytes, context));
    CHECK(same_structure(value, restored));
    CHECK(structural_hash(value) == structural_hash(restored));
    CHECK(restored.quantity()->display_unit == label);
    CHECK(same_structure(value, take(parse(take(display(value, context)), context))));
    const auto unnamed = take(parse("quantity(1,\"\",1,\"user::score\",1)", context));
    CHECK(unnamed.quantity()->display_unit.empty());
    CHECK(same_structure(unnamed, take(decode(take(encode(unnamed, context)), context))));
    const auto relabelled = take(units::quantity(n(3, context), "level", hundred, context));
    CHECK(!same_structure(value, relabelled));
    CHECK(bytes != take(encode(relabelled, context)));
    const auto base_value = take(units::convert(value, "score", base, context));
    CHECK(!same_structure(value, base_value));
    CHECK(bytes != take(encode(base_value, context)));
    const auto huge = take(exact("1e100", context));
    const auto huge_unit = take(units::definition(dimension, huge, context));
    const auto large = take(units::quantity(n(2, context), "huge", huge_unit, context));
    CHECK(equal(take(units::strip_base(large, context)), take(exact("2e100", context)), context));
    const auto x = take(symbol("x", context));
    const auto y = take(symbol("y", context));
    const auto symbolic = take(units::quantity(take(add(x, n(1, context), context)), label, hundred, context));
    const auto variables = take(free_variables(symbolic, context));
    CHECK(variables.size() == 1 && same_structure(variables[0], x));
    const auto replaced = take(substitute(symbolic, take(rule(x, n(2, context), context)), context));
    CHECK(replaced.quantity()->display_unit == label);
    const auto simplified = take(semantics::simplify(replaced, context)).expression();
    CHECK(displayed(simplified, n(3, context), context));
    const auto bound = take(integral(take(add(x, y, context)),
        IntegrationDomain{x, n(0, context), n(1, context)}, context));
    const auto bound_quantity = take(units::quantity(bound, label, hundred, context));
    const auto bound_variables = take(free_variables(bound_quantity, context));
    CHECK(bound_variables.size() == 1 && same_structure(bound_variables[0], y));
    const auto capture_safe = take(substitute(bound_quantity, take(rule(y, x, context)), context));
    CHECK(capture_safe.quantity()->display_unit == label);
    const auto capture_variables = take(free_variables(capture_safe, context));
    CHECK(capture_variables.size() == 1 && same_structure(capture_variables[0], x));
    CHECK(same_structure(capture_safe, take(decode(take(encode(capture_safe, context)), context))));
    const auto incompatible = substitute(take(add(x, y, context)),
        std::vector<Rule>{take(rule(x, quantity(1, "m", context), context)),
            take(rule(y, quantity(1, "s", context), context))}, context);
    CHECK(!incompatible && incompatible.error().code == ErrorCode::Domain);
    const auto held_product = take(substitute(take(multiply(x, y, context)),
        std::vector<Rule>{take(rule(x, quantity(1, "m", context), context)),
            take(rule(y, quantity(1, "s", context), context))}, context));
    const auto product_dimension = take(units::dimension_of(held_product, context));
    CHECK(product_dimension && units::same_structure(*product_dimension,
        take(units::multiply(take(units::base_dimension("m", context)),
            take(units::base_dimension("s", context)), context))));
    const auto compatible_sum = take(substitute(take(add(x, y, context)),
        std::vector<Rule>{take(rule(x, quantity(1, "km", context), context)),
            take(rule(y, quantity(500, "m", context), context))}, context));
    const auto combined = take(add(quantity(1, "km", context), compatible_sum, context));
    const auto evaluated = take(semantics::simplify(combined, context)).expression();
    CHECK(displayed(evaluated, q(5, 2, context), context));
    const auto derivative = take(calculus::differentiate(
        take(units::quantity(take(power(x, n(2, context), context)), "m", context)), x, context));
    const auto derivative_at_two = take(substitute(derivative.expression(), take(rule(x, n(2, context), context)), context));
    CHECK(displayed(take(semantics::simplify(derivative_at_two, context)).expression(), n(4, context), context));
    const auto aggregate = take(vector({x, n(2, context)}, context));
    const auto annotated = take(units::quantity(aggregate, "m", context));
    CHECK(annotated.shape() == aggregate.shape());
    CHECK(same_structure(take(units::strip_display(annotated, context)), aggregate));
    const auto other = take(units::quantity(take(vector({n(1, context), n(3, context)}, context)), "cm", context));
    const auto vector_sum = take(semantics::simplify(take(add(annotated, other, context)), context)).expression();
    CHECK(vector_sum.quantity());
    const auto vector_coefficient = take(units::strip_display(vector_sum, context));
    CHECK(equal(take(vector_coefficient.child(1)), q(203, 100, context), context));
    const auto aggregate_dimension = take(units::dimension_of(aggregate, context));
    CHECK(aggregate_dimension && aggregate_dimension->is_dimensionless());
    const auto predicate = take(relations::relation(RelationOp::Equal, x, y, context));
    CHECK(take(units::quantity(predicate, "m", context)).shape() == predicate.shape());
    return true;
}

bool boundaries_and_lifetime() {
    Context context;
    const auto value = quantity(2, "km", context);
    const auto large_unit = take(units::definition(take(units::base_dimension("custom", context)),
        take(exact("1e100", context)), context));
    const auto large = take(units::quantity(n(1, context), "large", large_unit, context));
    Budget limited;
    limited.max_integer_bits = 32;
    Context bits(limited);
    const auto metadata = units::strip_display(large, bits);
    CHECK(!metadata && metadata.error().code == ErrorCode::ResourceLimit);
    limited = {};
    limited.max_input_bytes = 2;
    Context labels(limited);
    CHECK(!units::strip_display(large, labels));
    limited = {};
    limited.max_steps = 0;
    Context steps(limited);
    CHECK(!units::strip_display(value, steps));
    limited = {};
    limited.max_output_nodes = 1;
    Context nodes(limited);
    CHECK(!units::quantity(n(1, context), "m", nodes));
    limited.max_output_nodes = 2;
    Context query_nodes(limited);
    const auto measured = semantics::query(value, semantics::Property::Defined, query_nodes);
    CHECK(!measured && measured.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto failure = units::strip_base(value, cancelled);
    CHECK(!failure && failure.error().code == ErrorCode::Cancelled);
    CHECK(!units::dimension_of(value, cancelled));
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = units::strip_display(value, context);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    std::optional<Expression> retained;
    {
        Context temporary;
        CHECK(units::declare_base("widget", temporary));
        retained = quantity(7, "widget", temporary);
    }
    CHECK(retained && retained->quantity()->display_unit == "widget");
    bool transferred = false;
    std::thread receiver([&] {
        Context own;
        auto result = units::strip_display(*retained, own);
        transferred = result && equal(result.value(), n(7, own), own);
    });
    receiver.join();
    CHECK(transferred);
    auto moved = value;
    auto kept = std::move(moved);
    CHECK(!units::strip_base(moved, context));
    CHECK(!units::dimension_of(moved, context));
    CHECK(same_structure(kept, value));
    return true;
}
} // namespace

int main() {
    return conversion_and_arithmetic() && powers_and_failures() && stored_points() &&
        metadata_and_graph() && boundaries_and_lifetime() ? 0 : 1;
}
