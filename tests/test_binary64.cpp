#include <lmcas/text.hpp>
#include <lmmc/decimal_context.h>

#include <cstdint>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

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

std::uint64_t bits(double value) {
    std::uint64_t result;
    std::memcpy(&result, &value, sizeof(result));
    return result;
}

bool stored_exponent() {
    constexpr double adjacent = 0x1.0000000000001p0;
    for (const auto precision : {1, 3, 15, 100}) {
        Context context;
        const auto stored = take(import_binary64(adjacent, precision, context));
        CHECK(context.numeric_status() == 0);
        CHECK(stored.kind() == ExpressionKind::Number && stored.precision() == precision);
        CHECK(stored.number_properties() && !stored.number_properties()->integer);
        const auto expected = take(exact("1.0000000000000002220446049250313080847263336181640625", context));
        CHECK(take(numeric_equal(stored, expected, context)));
        CHECK(bits(take(export_binary64(stored, context))) == UINT64_C(0x3ff0000000000001));
        const auto encoded = take(encode(stored, context));
        const auto restored = take(decode(encoded, context));
        CHECK(restored.precision() == precision && same_structure(stored, restored));
        CHECK(structural_hash(stored) == structural_hash(restored));
        CHECK(take(encode(restored, context)) == encoded);
        const auto expression = take(power(take(symbol("x", context)), stored, context));
        CHECK(expression.kind() == ExpressionKind::Power);
        CHECK(same_structure(take(expression.child(1)), stored));

        const auto one = take(integer(1, context));
        const auto rounded = take(approximate(stored, precision, context));
        const auto sum = take(add(stored, take(integer(0, context)), context));
        CHECK(rounded.precision() == precision && sum.precision() == precision);
        const auto &arithmetic_value = precision < 100 ? one : expected;
        CHECK(take(numeric_equal(rounded, arithmetic_value, context)));
        CHECK(take(numeric_equal(sum, arithmetic_value, context)));
        if (precision < 100) {
            CHECK(!same_structure(stored, rounded) && !same_structure(stored, sum));
            CHECK(context.numeric_status() & LMMC_DECIMAL_INEXACT);
        }
    }
    Context context;
    const auto low = take(import_binary64(adjacent, 1, context));
    const auto high = take(import_binary64(adjacent, 100, context));
    CHECK(!same_structure(low, high));
    CHECK(take(numeric_equal(low, high, context)));
    return true;
}

bool stored_payloads() {
    for (const auto precision : {1, 3, 15, 100}) {
        for (const auto value : {0.0, -0.0, 0.1, 1.25,
                std::numeric_limits<double>::denorm_min(), -std::numeric_limits<double>::denorm_min(),
                std::numeric_limits<double>::min(), std::numeric_limits<double>::max()}) {
            Context context;
            const auto stored = take(import_binary64(value, precision, context));
            CHECK(stored.precision() == precision && context.numeric_status() == 0);
            CHECK(bits(take(export_binary64(stored, context))) == bits(value));
            const auto status = std::fpclassify(value) == FP_SUBNORMAL ? LMMC_DECIMAL_SUBNORMAL : 0u;
            CHECK(context.numeric_status() == status);
            const auto encoded = take(encode(stored, context));
            const auto restored = take(decode(encoded, context));
            CHECK(restored.precision() == precision && same_structure(stored, restored));
            CHECK(bits(take(export_binary64(restored, context))) == bits(value));
            CHECK(take(encode(restored, context)) == encoded);
        }
        Context context;
        const auto positive = take(import_binary64(0.0, precision, context));
        const auto negative = take(import_binary64(-0.0, precision, context));
        CHECK(positive.number_properties()->zero && !positive.number_properties()->signbit);
        CHECK(negative.number_properties()->zero && negative.number_properties()->signbit);
        CHECK(!same_structure(positive, negative));
        CHECK(take(numeric_equal(positive, negative, context)));
    }
    NumericalPolicy policy;
    policy.precision = 100;
    Context ffi({}, policy);
    const auto stored = take(import_binary64(0.1, ffi));
    CHECK(stored.precision() == 15);
    const auto expected = take(exact("0.1000000000000000055511151231257827021181583404541015625", ffi));
    CHECK(take(numeric_equal(stored, expected, ffi)));
    CHECK(same_structure(stored, take(import_binary64(0.1, 15, ffi))));
    CHECK(ffi.numeric_status() == 0);
    return true;
}

bool checked_import() {
    for (const auto precision : {INT64_C(0), INT64_C(-1), std::numeric_limits<std::int64_t>::max()}) {
        Context context;
        const auto result = import_binary64(1.25, precision, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
        CHECK(context.numeric_status() == 0);
    }
    for (const auto value : {std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        Context context;
        const auto result = import_binary64(value, 3, context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
        CHECK(result.error().numeric_status == LMMC_DECIMAL_INVALID_OPERATION);
        CHECK(context.numeric_status() == LMMC_DECIMAL_INVALID_OPERATION);
    }
    for (int limit = 0; limit != 3; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 1;
        if (limit == 1) budget.max_output_nodes = 0;
        if (limit == 2) budget.max_integer_bits = 64;
        Context context(budget);
        const auto result = import_binary64(0x1.0000000000001p0, 1, context);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
        CHECK(context.numeric_status() == 0);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = import_binary64(1.25, 3, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    CHECK(cancelled.numeric_status() == 0);

    Context small, large;
    const auto low = take(import_binary64(1.25, 1, small));
    const auto high = take(import_binary64(1.25, 300'000, large));
    CHECK(low.precision() == 1 && high.precision() == 300'000);
    CHECK(small.steps_used() == large.steps_used());
    CHECK(small.numeric_status() == 0 && large.numeric_status() == 0);
    CHECK(bits(take(export_binary64(high, large))) == UINT64_C(0x3ff4000000000000));
    return true;
}
bool exact_rational_export() {
    struct Fixture {
        const char *source;
        std::uint64_t expected;
        std::uint32_t status;
    };
    constexpr auto rounded = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
    constexpr auto subnormal = rounded | LMMC_DECIMAL_SUBNORMAL | LMMC_DECIMAL_UNDERFLOW;
    const Fixture fixtures[] = {
        {"1/(2^1074)", UINT64_C(1), LMMC_DECIMAL_SUBNORMAL},
        {"-1/(2^1074)", UINT64_C(0x8000000000000001), LMMC_DECIMAL_SUBNORMAL},
        {"3/(2^1075)", UINT64_C(2), subnormal},
        {"5/(2^1075)", UINT64_C(2), subnormal},
        {"(2^53-1)/(2^1075)", UINT64_C(0x0010000000000000), rounded},
        {"(2^54-3)/(2^1076)", UINT64_C(0x000fffffffffffff), subnormal},
        {"(2^53+1)/(2^53)", UINT64_C(0x3ff0000000000000), rounded},
        {"(2^53+3)/(2^53)", UINT64_C(0x3ff0000000000002), rounded},
        {"(2^100+2^47-1)/(2^100)", UINT64_C(0x3ff0000000000000), rounded},
        {"(2^100+2^47+1)/(2^100)", UINT64_C(0x3ff0000000000001), rounded},
        {"(2^1024-2^971)+1/3", UINT64_C(0x7fefffffffffffff), rounded},
        {"1/3", UINT64_C(0x3fd5555555555555), rounded}
    };
    for (const auto &fixture : fixtures) {
        Context construction;
        const auto value = take(parse(fixture.source, construction));
        Budget budget;
        budget.max_steps = 200'000;
        Context conversion(budget);
        CHECK(bits(take(export_binary64(value, conversion))) == fixture.expected);
        CHECK(conversion.numeric_status() == fixture.status);
    }
    const Fixture failures[] = {
        {"1/(2^1075)", 0, LMMC_DECIMAL_UNDERFLOW | rounded},
        {"1/(3*2^2000)", 0, LMMC_DECIMAL_UNDERFLOW | rounded},
        {"(2^2000)/3", 0, LMMC_DECIMAL_OVERFLOW | rounded}
    };
    for (const auto &fixture : failures) {
        Context construction, conversion;
        const auto value = take(parse(fixture.source, construction));
        const auto result = export_binary64(value, conversion);
        CHECK(!result && result.error().code == ErrorCode::NumericalRange);
        CHECK(result.error().numeric_status == fixture.status);
        CHECK(conversion.numeric_status() == fixture.status);
    }
    Context construction;
    const auto value = take(parse("1/(2^1074)", construction));
    Budget budget;
    budget.max_steps = 1;
    Context exhausted(budget);
    const auto failure = export_binary64(value, exhausted);
    CHECK(!failure && failure.error().code == ErrorCode::ResourceLimit);
    CHECK(exhausted.numeric_status() == 0);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = export_binary64(value, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    CHECK(cancelled.numeric_status() == 0);
    return true;
}
bool interop_categories() {
    Context context;
    const auto zero = take(integer(0, context));
    const auto one = take(integer(1, context));
    const auto x = take(symbol("x", context));
    for (const auto &value : {x, take(complex(x, zero, context)),
            take(approximate(x, 15, context)), take(vector({one}, context)),
            take(matrix(1, 1, {one}, context)), take(complex(one, one, context))}) {
        const auto result = export_binary64(value, context);
        if (!result && result.error().code != ErrorCode::InvalidArgument)
            std::fprintf(stderr, "export kind %d: code %d, %s\n",
                static_cast<int>(value.kind()), static_cast<int>(result.error().code), result.error().message);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    for (const auto sign : {InfinitySign::Positive, InfinitySign::Negative}) {
        const auto infinite = take(infinity(sign, context));
        const auto approximate_infinite = take(approximate(infinite, 15, context));
        for (const auto &value : {infinite, approximate_infinite,
                take(add({infinite, one}, context)), take(add({approximate_infinite, one}, context))}) {
            const auto result = take(export_binary64(value, context));
            CHECK(std::isinf(result));
            CHECK(std::signbit(result) == (sign == InfinitySign::Negative));
        }
    }
    CHECK(context.numeric_status() == 0);
    return true;
}
} // namespace

int main() {
    return stored_exponent() && stored_payloads() && checked_import() &&
        exact_rational_export() && interop_categories() ? 0 : 1;
}
