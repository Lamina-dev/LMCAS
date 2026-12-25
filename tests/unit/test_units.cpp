#include <lmcas/units.hpp>

#include <optional>
#include <thread>
#include <type_traits>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using units::Dimension;
using units::UnitDefinition;

Expression n(std::int64_t value, Context &context) { return test::value(integer(value, context)); }
Expression q(std::int64_t numerator, std::int64_t denominator, Context &context) {
    return test::value(rational(n(numerator, context), n(denominator, context), context));
}

bool dimensions() {
    Context context;
    Dimension empty;
    CHECK(empty.is_dimensionless() && empty.powers().empty());
    auto length = test::value(units::base_dimension("m", context));
    auto time = test::value(units::base_dimension("s", context));
    auto qualified = test::value(units::base_dimension("user::score", context));
    CHECK(qualified.powers().front().name == "user::score");
    auto result = test::value(units::dimension({{"s", n(-2, context)}, {"m", q(1, 3, context)},
        {"unused", n(0, context)}, {"m", q(2, 3, context)}}, context));
    CHECK(result.powers().size() == 2);
    CHECK(result.powers()[0].name == "m" && result.powers()[1].name == "s");
    CHECK(test::value(numeric_equal(result.powers()[0].exponent, n(1, context), context)));
    CHECK(test::value(numeric_equal(result.powers()[1].exponent, n(-2, context), context)));
    const auto expected = test::value(units::divide(length, test::value(units::power(time, n(2, context), context)), context));
    CHECK(units::same_structure(result, expected));
    CHECK(test::value(units::compare(result, expected, context)) == 0);
    CHECK(test::value(units::divide(result, result, context)).is_dimensionless());
    CHECK(test::value(units::power(result, n(0, context), context)).is_dimensionless());
    CHECK(units::same_structure(test::value(units::multiply(result, empty, context)), result));
    CHECK(units::same_structure(test::value(units::multiply(empty, result, context)), result));
    const auto inverse = test::value(units::divide(empty, result, context));
    CHECK(test::value(units::multiply(result, inverse, context)).is_dimensionless());
    const auto root = test::value(units::power(result, q(1, 7, context), context));
    CHECK(units::same_structure(test::value(units::power(root, n(7, context), context)), result));
    CHECK(test::value(units::compare(length, time, context)) < 0);
    CHECK(test::value(units::compare(time, length, context)) > 0);
    CHECK(test::value(units::compare(length, test::value(units::power(length, n(10, context), context)), context)) < 0);
    CHECK(test::value(units::compare(empty, length, context)) < 0);

    const auto huge = test::value(exact("123456789012345678901234567890123456789012345678901", context));
    const auto denominator = test::value(exact("987654321098765432109876543210987654321098765432109", context));
    const auto exponent = test::value(rational(huge, denominator, context));
    const auto reciprocal = test::value(rational(denominator, huge, context));
    const auto powered = test::value(units::power(length, exponent, context));
    CHECK(test::value(numeric_equal(powered.powers()[0].exponent, exponent, context)));
    CHECK(units::same_structure(test::value(units::power(powered, reciprocal, context)), length));
    CHECK(test::value(units::dimension({{"m", exponent}, {"m", test::value(negate(exponent, context))}}, context)).is_dimensionless());
    CHECK(length.powers().size() == 1);
    CHECK(test::value(numeric_equal(length.powers()[0].exponent, n(1, context), context)));
    return true;
}

bool predefined_units() {
    Context context;
    struct Fixture { const char *name; const char *base; const char *scale; };
    const Fixture fixtures[] = {
        {"m", "m", "1"}, {"kg", "kg", "1"}, {"s", "s", "1"},
        {"A", "A", "1"}, {"K", "K", "1"}, {"mol", "mol", "1"}, {"cd", "cd", "1"},
        {"km", "m", "1000"}, {"cm", "m", "0.01"}, {"mm", "m", "0.001"},
        {"min", "s", "60"}, {"h", "s", "3600"}, {"g", "kg", "0.001"}
    };
    for (const auto &fixture : fixtures) {
        const auto value = test::value(units::resolve(fixture.name, context));
        CHECK(units::same_structure(value.dimension(), test::value(units::base_dimension(fixture.base, context))));
        CHECK(test::value(numeric_equal(value.scale_to_base(), test::value(exact(fixture.scale, context)), context)));
        CHECK(test::value(numeric_equal(test::value(units::conversion_factor(fixture.name, fixture.base, context)),
            test::value(exact(fixture.scale, context)), context)));
        const auto forward = test::value(units::conversion_factor(fixture.name, fixture.base, context));
        const auto backward = test::value(units::conversion_factor(fixture.base, fixture.name, context));
        CHECK(test::value(numeric_equal(test::value(multiply(forward, backward, context)), n(1, context), context)));
    }
    const auto one = test::value(units::resolve("1", context));
    CHECK(one.dimension().is_dimensionless());
    CHECK(test::value(numeric_equal(one.scale_to_base(), n(1, context), context)));
    struct Derived { const char *name; int length; int mass; int time; int current; };
    const Derived derived[] = {
        {"N", 1, 1, -2, 0}, {"Pa", -1, 1, -2, 0}, {"J", 2, 1, -2, 0},
        {"C", 0, 0, 1, 1}, {"F", -2, -1, 4, 2}, {"H", 2, 1, -2, -2}
    };
    for (const auto &fixture : derived) {
        const auto value = test::value(units::resolve(fixture.name, context));
        const auto expected = test::value(units::dimension({{"m", n(fixture.length, context)},
            {"kg", n(fixture.mass, context)}, {"s", n(fixture.time, context)}, {"A", n(fixture.current, context)}}, context));
        CHECK(units::same_structure(value.dimension(), expected));
        CHECK(test::value(numeric_equal(value.scale_to_base(), n(1, context), context)));
    }
    const auto speed = test::value(units::divide(test::value(units::resolve("m", context)), test::value(units::resolve("s", context)), context));
    const auto kmh = test::value(units::divide(test::value(units::resolve("km", context)), test::value(units::resolve("h", context)), context));
    CHECK(test::value(numeric_equal(test::value(units::conversion_factor(speed, kmh, context)), q(18, 5, context), context)));
    const auto area = test::value(units::power(test::value(units::resolve("cm", context)), n(2, context), context));
    CHECK(test::value(numeric_equal(area.scale_to_base(), q(1, 10000, context), context)));
    const auto inverse_area = test::value(units::power(area, n(-1, context), context));
    const auto cancelled = test::value(units::multiply(area, inverse_area, context));
    CHECK(cancelled.dimension().is_dimensionless());
    CHECK(test::value(numeric_equal(cancelled.scale_to_base(), n(1, context), context)));
    const auto zero_power = test::value(units::power(area, n(0, context), context));
    CHECK(zero_power.dimension().is_dimensionless());
    CHECK(test::value(numeric_equal(zero_power.scale_to_base(), n(1, context), context)));
    return true;
}

bool declarations() {
    Context context, independent;
    CHECK(units::declare_base("score", context));
    const auto score = test::value(units::resolve("score", context));
    const auto level = test::value(units::definition(score.dimension(), n(100, context), context));
    CHECK(units::declare_derived("level", level, context));
    CHECK(test::value(numeric_equal(test::value(units::conversion_factor("level", "score", context)), n(100, context), context)));
    CHECK(!units::declare_base("score", context));
    CHECK(!units::declare_derived("score", score, context));
    CHECK(!units::declare_derived("level", level, context));
    auto missing = units::resolve("score", independent);
    CHECK(!missing && missing.error().code == ErrorCode::UnknownName);
    CHECK(units::declare_base("score", independent));
    CHECK(units::declare_derived("level", test::value(units::definition(score.dimension(), n(7, independent), independent)), independent));
    CHECK(test::value(numeric_equal(test::value(units::conversion_factor("level", "score", independent)), n(7, independent), independent)));
    CHECK(test::value(numeric_equal(test::value(units::conversion_factor("level", "score", context)), n(100, context), context)));

    const auto km = test::value(units::resolve("km", context));
    const auto wrong_scale = test::value(units::definition(km.dimension(), n(999, context), context));
    const auto wrong_dimension = test::value(units::resolve("min", context));
    CHECK(!units::declare_derived("km", wrong_scale, context));
    CHECK(!units::declare_derived("km", wrong_dimension, context));
    CHECK(!units::declare_base("km", context));
    CHECK(units::declare_derived("km", km, context));
    CHECK(!units::declare_derived("km", km, context));
    CHECK(!units::declare_base("km", context));
    CHECK(test::value(numeric_equal(test::value(units::resolve("km", context)).scale_to_base(), n(1000, context), context)));
    CHECK(units::declare_derived("min", wrong_dimension, context));
    CHECK(!units::declare_derived("min", wrong_dimension, context));
    CHECK(units::declare_derived("km", km, independent));
    for (const char *name : {"1", "m", "kg", "s", "A", "K", "mol", "cd", "cm", "mm", "h", "g", "N", "Pa", "J", "C", "F", "H"}) {
        CHECK(!units::declare_base(name, context));
        CHECK(units::declare_derived(name, test::value(units::resolve(name, context)), context));
        CHECK(!units::declare_derived(name, test::value(units::resolve(name, context)), context));
    }

    const auto huge = test::value(exact("123456789012345678901234567890123456789012345678901", context));
    const auto divisor = test::value(exact("987654321098765432109876543210987654321098765432109", context));
    const auto scale = test::value(rational(huge, divisor, context));
    const auto fine = test::value(units::definition(score.dimension(), scale, context));
    CHECK(units::declare_derived("fine", fine, context));
    CHECK(test::value(numeric_equal(test::value(units::conversion_factor("fine", "score", context)), scale, context)));
    CHECK(test::value(numeric_equal(test::value(units::conversion_factor("score", "fine", context)),
        test::value(rational(divisor, huge, context)), context)));
    const auto squared = test::value(units::power(fine, n(2, context), context));
    CHECK(test::value(numeric_equal(squared.scale_to_base(), test::value(multiply(scale, scale, context)), context)));
    const auto huge_power = test::value(exact("9223372036854775808123456789", context));
    const auto enormous_dimension = test::value(units::power(score, huge_power, context));
    CHECK(test::value(numeric_equal(enormous_dimension.dimension().powers()[0].exponent, huge_power, context)));
    CHECK(test::value(numeric_equal(enormous_dimension.scale_to_base(), n(1, context), context)));
    const auto beyond_32 = test::value(units::power(test::value(units::resolve("km", context)), n(40, context), context));
    CHECK(test::value(numeric_equal(beyond_32.scale_to_base(), test::value(exact("1e120", context)), context)));
    return true;
}

bool failures() {
    Context context;
    const auto length = test::value(units::base_dimension("m", context));
    const auto metre = test::value(units::resolve("m", context));
    for (const auto &value : {n(0, context), n(-1, context), q(-1, 3, context),
        test::value(approximate(n(1, context), 15, context)), test::value(symbol("x", context)),
        test::value(infinity(InfinitySign::Positive, context)), test::value(complex(n(1, context), n(1, context), context))}) {
        auto invalid = units::definition(length, value, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    }
    for (const auto &value : {test::value(approximate(n(1, context), 15, context)), test::value(symbol("x", context)),
        test::value(infinity(InfinitySign::Positive, context)), test::value(vector({n(1, context)}, context))}) {
        const auto invalid = units::dimension({{"m", value}}, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
        CHECK(!units::power(length, value, context));
    }
    CHECK(!units::power(metre, q(1, 2, context), context));
    const auto unnamed = test::value(units::base_dimension("", context));
    const auto byte_named = test::value(units::base_dimension(std::string_view("a\0b", 3), context));
    CHECK(unnamed.powers().front().name.empty() && !unnamed.is_dimensionless());
    CHECK(byte_named.powers().front().name == std::string("a\0b", 3));
    CHECK(units::same_structure(unnamed, test::value(units::dimension({{"", n(1, context)}}, context))));
    for (const char *name : {"", "bad-name", "a b", "x/y", "user::unit"}) {
        const auto invalid = units::declare_base(name, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
        CHECK(!units::declare_derived(name, metre, context));
    }
    CHECK(units::declare_base("9_points", context));
    const auto unknown = units::resolve("unknown", context);
    CHECK(!unknown && unknown.error().code == ErrorCode::UnknownName);
    const auto mismatch = units::conversion_factor("m", "s", context);
    CHECK(!mismatch && mismatch.error().code == ErrorCode::Domain);
    const auto missing_source = units::conversion_factor("unknown", "m", context);
    CHECK(!missing_source && missing_source.error().code == ErrorCode::UnknownName);
    const auto missing_target = units::conversion_factor("m", "unknown", context);
    CHECK(!missing_target && missing_target.error().code == ErrorCode::UnknownName);
    auto moved = metre;
    auto live = std::move(moved);
    CHECK(!units::declare_derived("moved", moved, context));
    CHECK(!units::multiply(moved, live, context));
    CHECK(!units::divide(live, moved, context));
    CHECK(!units::power(moved, n(2, context), context));
    CHECK(!units::conversion_factor(moved, live, context));
    CHECK(units::declare_derived("moved", live, context));
    auto expression = n(1, context);
    auto saved = std::move(expression);
    CHECK(!units::power(length, expression, context));
    CHECK(!units::definition(length, expression, context));
    CHECK(saved);
    return true;
}

bool budgets_and_lifetime() {
    static_assert(std::is_nothrow_default_constructible_v<Context>);
    static_assert(std::is_nothrow_default_constructible_v<Dimension>);
    Context context;
    const auto metre = test::value(units::resolve("m", context));
    const auto huge = test::value(exact("1e100", context));
    const auto enormous = test::value(units::definition(metre.dimension(), huge, context));
    const auto large_dimension = test::value(units::power(metre.dimension(), huge, context));
    Budget small;
    small.max_integer_bits = 8;
    Context narrow(small);
    const auto rejected = units::declare_derived("custom", enormous, narrow);
    CHECK(!rejected && rejected.error().code == ErrorCode::ResourceLimit);
    const auto absent = units::resolve("custom", narrow);
    CHECK(!absent && absent.error().code == ErrorCode::UnknownName);
    CHECK(units::declare_derived("custom", metre, narrow));
    const auto exponent_budget = units::compare(large_dimension, large_dimension, narrow);
    CHECK(!exponent_budget && exponent_budget.error().code == ErrorCode::ResourceLimit);
    CHECK(!units::definition(large_dimension, n(1, context), narrow));
    CHECK(!units::power(Dimension{}, huge, narrow));
    const auto overflowing = units::power(test::value(units::resolve("cm", context)), n(100, context), narrow);
    CHECK(!overflowing && overflowing.error().code == ErrorCode::ResourceLimit);

    Budget limited;
    limited.max_input_bytes = 3;
    Context names(limited);
    CHECK(!units::declare_base("long", names));
    CHECK(units::declare_base("abc", names));
    const auto too_many_bytes = units::dimension({{"ab", n(1, context)}, {"cd", n(1, context)}}, names);
    CHECK(!too_many_bytes && too_many_bytes.error().code == ErrorCode::ResourceLimit);
    limited = {};
    limited.max_expansion_terms = 2;
    Context registry(limited);
    CHECK(units::resolve("m", registry));
    CHECK(units::resolve("s", registry));
    CHECK(units::declare_base("a", registry));
    CHECK(units::declare_base("b", registry));
    const auto full = units::declare_base("c", registry);
    CHECK(!full && full.error().code == ErrorCode::ResourceLimit);
    CHECK(units::resolve("a", registry) && units::resolve("b", registry));
    CHECK(units::resolve("1", registry));
    const auto unpublished = units::resolve("c", registry);
    CHECK(!unpublished && unpublished.error().code == ErrorCode::UnknownName);
    limited = {};
    limited.max_output_nodes = 1;
    Context nodes(limited);
    const auto output = units::base_dimension("m", nodes);
    CHECK(!output && output.error().code == ErrorCode::ResourceLimit);
    limited = {};
    limited.max_depth = 0;
    Context depth(limited);
    const auto depth_failure = units::definition(metre.dimension(), n(1, context), depth);
    CHECK(!depth_failure && depth_failure.error().code == ErrorCode::ResourceLimit);
    limited = {};
    limited.max_steps = 0;
    Context steps(limited);
    const auto exhausted = units::resolve("m", steps);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    CHECK(!units::dimension({}, steps));
    CHECK(!units::multiply(Dimension{}, Dimension{}, steps));
    NumericalPolicy invalid;
    invalid.precision = 0;
    Context policy({}, invalid);
    const auto invalid_policy = units::resolve("m", policy);
    CHECK(!invalid_policy && invalid_policy.error().code == ErrorCode::InvalidArgument);
    Context cancelled;
    cancelled.cancel();
    const auto cancellation = units::resolve("m", cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    CHECK(!units::declare_derived("cancelled", metre, cancelled));
    CHECK(!units::power(Dimension{}, n(0, context), cancelled));
    CHECK(!units::compare(Dimension{}, Dimension{}, cancelled));

    bool thread_checked = false;
    std::thread worker([&] {
        auto failed = units::resolve("m", context);
        auto declaration = units::declare_derived("other_thread", metre, context);
        auto arithmetic = units::multiply(metre, metre, context);
        thread_checked = !failed && failed.error().code == ErrorCode::WrongThread &&
            !declaration && declaration.error().code == ErrorCode::WrongThread &&
            !arithmetic && arithmetic.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(thread_checked);
    CHECK(!units::resolve("other_thread", context));
    CHECK(units::declare_derived("other_thread", metre, context));
    std::optional<UnitDefinition> retained;
    {
        Context temporary;
        CHECK(units::declare_base("widget", temporary));
        const auto widget = test::value(units::resolve("widget", temporary));
        CHECK(units::declare_derived("pack", test::value(units::definition(widget.dimension(), n(12, temporary), temporary)), temporary));
        retained = test::value(units::resolve("pack", temporary));
    }
    CHECK(retained && retained->dimension().powers()[0].name == "widget");
    CHECK(test::value(numeric_equal(retained->scale_to_base(), n(12, context), context)));
    bool transferred = false;
    std::thread receiver([&] {
        Context own;
        auto result = units::conversion_factor(*retained, *retained, own);
        transferred = result && result.value().number_properties()->integer &&
            test::value(numeric_equal(result.value(), n(1, own), own));
    });
    receiver.join();
    CHECK(transferred);
    CHECK(units::declare_derived("retained", *retained, context));
    CHECK(context.numeric_status() == 0);
    return true;
}
} // namespace

int unit_test_units(int, char **) {
    return dimensions() && predefined_units() && declarations() && failures() && budgets_and_lifetime() ? 0 : 1;
}
