#include <lmcas/expression.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

template<class T>
T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}

std::string frame(std::string_view field) {
    return std::to_string(field.size()) + ":" + std::string(field);
}

Expression stored(std::string_view payload, std::int64_t precision, Context &context) {
    const auto number = "N1A" + frame(std::to_string(precision)) + frame(payload);
    const auto node = frame("N") + frame(number);
    return value(decode("LMCAS-GRAPH/1;" + frame("1") + frame(node) + frame("0"), context));
}

Expression fraction(std::int64_t numerator, std::int64_t denominator, Context &context) {
    return value(rational(value(integer(numerator, context)), value(integer(denominator, context)), context));
}

bool components(const Expression &number, const Expression &real, const Expression &imaginary,
                std::int64_t precision, Context &context) {
    CHECK(number.kind() == ExpressionKind::Complex);
    const auto a = value(number.child(0)), b = value(number.child(1));
    CHECK(a.kind() == ExpressionKind::Number && b.kind() == ExpressionKind::Number);
    CHECK(a.precision() == precision && b.precision() == precision);
    CHECK(value(numeric_compare(a, real, context)) == 0);
    CHECK(value(numeric_compare(b, imaginary, context)) == 0);
    return true;
}

bool fused_components() {
    Context context;
    const auto left = value(complex(stored("1.2345", 3, context), stored("1.2344", 3, context), context));
    const auto right = value(complex(stored("9.8765", 3, context), stored("9.8773", 3, context), context));
    // Exact products are 12.19253925 and 12.19253912, not their p3 roundings.
    CHECK(components(value(multiply(left, right, context)), value(exact("0.00000013", context)),
        value(exact("24.4", context)), 3, context));
    CHECK(components(value(divide(left, right, context)), value(exact("0.125", context)),
        value(exact("-0.0000101", context)), 3, context));

    for (std::size_t high = 0; high != 4; ++high) {
        Context local;
        const std::array<std::string_view, 4> text{"1.2345", "1.2344", "9.8765", "9.8773"};
        std::array<Expression, 4> parts{
            stored(text[0], high == 0 ? 15 : 3, local), stored(text[1], high == 1 ? 15 : 3, local),
            stored(text[2], high == 2 ? 15 : 3, local), stored(text[3], high == 3 ? 15 : 3, local)};
        const auto a = value(complex(parts[0], parts[1], local));
        const auto b = value(complex(parts[2], parts[3], local));
        CHECK(components(value(multiply(a, b, local)), value(exact("0.00000013", local)),
            value(exact("24.38507845", local)), 15, local));
        CHECK(components(value(add(a, b, local)), value(exact("11.111", local)),
            value(exact("11.1117", local)), 15, local));
        CHECK(components(value(subtract(a, b, local)), value(exact("-8.642", local)),
            value(exact("-8.6429", local)), 15, local));
        CHECK(components(value(divide(a, b, local)), value(exact("0.124983547059342", local)),
            value(exact("-0.0000101239679275620", local)), 15, local));
    }
    return true;
}

bool high_precision() {
    for (const std::int64_t precision : {15, 100, 200}) {
        Context context;
        const auto n = static_cast<std::size_t>(precision);
        const auto a = stored("1" + std::string(n - 1, '0') + "1", precision, context);
        const auto b = stored("1E+" + std::to_string(precision), precision, context);
        const auto z = value(complex(a, b, context));
        CHECK(components(value(multiply(z, z, context)), value(exact("2E+" + std::to_string(precision), context)),
            value(exact("2E+" + std::to_string(2 * precision), context)), precision, context));
        CHECK(components(value(divide(z, z, context)), value(integer(1, context)),
            value(integer(0, context)), precision, context));
        const auto ones = value(complex(stored("1", precision, context), value(integer(1, context)), context));
        const auto third = value(exact("0." + std::string(n, '3'), context));
        CHECK(components(value(divide(ones, value(integer(3, context)), context)), third, third, precision, context));
        const auto replay = value(decode(value(encode(z, context)), context));
        CHECK(same_structure(z, replay));
        CHECK(structural_hash(z) == structural_hash(replay));
    }
    return true;
}

bool rational_components() {
    Context context;
    const auto a = value(complex(fraction(1, 3, context), fraction(1, 7, context), context));
    const auto b = value(complex(fraction(2, 5, context), fraction(1, 11, context), context));
    CHECK(components(value(multiply(a, b, context)), fraction(139, 1155, context),
        fraction(101, 1155, context), 0, context));
    CHECK(components(value(divide(a, b, context)), fraction(9295, 10689, context),
        fraction(1705, 10689, context), 0, context));
    const auto exact_zero = value(subtract(a, a, context));
    CHECK(exact_zero.kind() == ExpressionKind::Number && exact_zero.precision() == 0);
    CHECK(exact_zero.number_properties()->zero);
    const auto mixed = value(complex(stored("0.333333333333333333333333333333", 3, context),
        fraction(1, 7, context), context));
    CHECK(components(value(multiply(mixed, b, context)), value(exact("0.120", context)),
        value(exact("0.0874", context)), 3, context));
    CHECK(components(value(negate(a, context)), fraction(-1, 3, context), fraction(-1, 7, context), 0, context));
    return true;
}

bool imports_and_zeros() {
    Context context;
    const auto tenth = value(import_binary64(0.1, context));
    const auto exact_tenth = value(exact("0.1", context));
    CHECK(value(numeric_compare(tenth, exact_tenth, context)) > 0);
    const auto negated = value(negate(tenth, context));
    CHECK(negated.precision() == 15);
    CHECK(value(numeric_compare(negated, value(exact("-0.1", context)), context)) == 0);
    const auto z = value(complex(tenth, value(import_binary64(-0.0, context)), context));
    CHECK(value(z.child(1)).number_properties()->signbit);
    const auto negative = value(negate(z, context));
    CHECK(components(negative, value(exact("-0.1", context)), value(integer(0, context)), 15, context));
    CHECK(!value(negative.child(1)).number_properties()->signbit);
    const auto shared = value(complex(tenth, stored("1.234567890123456789", 20, context), context));
    CHECK(components(value(negate(shared, context)), value(exact("-0.10000000000000000555", context)),
        value(exact("-1.234567890123456789", context)), 20, context));
    const auto zero = value(complex(value(import_binary64(0.0, context)), value(import_binary64(-0.0, context)), context));
    const auto quotient = value(divide(zero, value(integer(1, context)), context));
    CHECK(quotient.kind() == ExpressionKind::Complex);
    CHECK(!value(quotient.child(0)).number_properties()->signbit);
    CHECK(value(quotient.child(1)).number_properties()->signbit);
    const auto replay = value(decode(value(encode(quotient, context)), context));
    CHECK(same_structure(quotient, replay));
    return true;
}

bool rounding_modes() {
    struct Case { Rounding mode; const char *positive; const char *negative; };
    const Case cases[] = {
        {Rounding::Up, "1.3", "-1.3"}, {Rounding::Down, "1.2", "-1.2"},
        {Rounding::Ceiling, "1.3", "-1.2"}, {Rounding::Floor, "1.2", "-1.3"},
        {Rounding::HalfUp, "1.3", "-1.3"}, {Rounding::HalfDown, "1.2", "-1.2"},
        {Rounding::HalfEven, "1.2", "-1.2"}, {Rounding::ZeroFiveUp, "1.2", "-1.2"},
        {Rounding::Truncate, "1.2", "-1.2"}
    };
    for (const auto &test : cases) {
        NumericalPolicy policy;
        policy.precision = 200;
        policy.rounding = test.mode;
        Context context({}, policy);
        const auto positive = value(exact(test.positive, context)), negative = value(exact(test.negative, context));
        const auto z = value(complex(stored("1.25", 2, context), stored("-1.25", 2, context), context));
        CHECK(components(value(multiply(z, value(integer(1, context)), context)), positive, negative, 2, context));
        CHECK(components(value(negate(z, context)), negative, positive, 2, context));
        const auto numerator = value(complex(stored("5", 2, context), value(integer(-5, context)), context));
        CHECK(components(value(divide(numerator, value(integer(4, context)), context)), positive, negative, 2, context));
        const auto cancelled = value(subtract(z, z, context));
        CHECK(cancelled.kind() == ExpressionKind::Complex);
        for (std::size_t i = 0; i != 2; ++i) {
            const auto child = value(cancelled.child(i));
            CHECK(child.number_properties()->zero);
            CHECK(child.number_properties()->signbit == (test.mode == Rounding::Floor));
        }
    }
    return true;
}

bool nested_precision() {
    Context context;
    const auto one = value(integer(1, context));
    const auto nested_real = value(complex(stored("1.2345", 3, context), stored("0", 100, context), context));
    const auto z = value(complex(nested_real, stored("2.3456", 3, context), context));
    CHECK(components(value(multiply(z, one, context)), value(exact("1.2345", context)),
        value(exact("2.3456", context)), 100, context));
    CHECK(components(value(negate(z, context)), value(exact("-1.2345", context)),
        value(exact("-2.3456", context)), 100, context));
    CHECK(components(value(approximate(z, 3, context)), value(exact("1.23", context)),
        value(exact("2.35", context)), 3, context));
    return true;
}

bool principal_input_payload() {
    Context context;
    const auto negative = stored("-1.01003", 3, context);
    const auto root = value(apply(Function::Sqrt, negative, context));
    CHECK(root.kind() == ExpressionKind::Complex);
    CHECK(value(root.child(0)).number_properties()->zero);
    CHECK(value(root.child(1)).precision() == 3);
    CHECK(value(numeric_compare(value(root.child(1)), value(exact("1.01", context)), context)) == 0);
    const auto logarithm = value(apply(Function::Ln, stored("-1.23456", 3, context), context));
    CHECK(components(logarithm, value(exact("0.211", context)), value(exact("3.14", context)), 3, context));
    return true;
}

bool quotient_boundaries() {
    Context source;
    const auto one = value(integer(1, source)), zero = value(integer(0, source));
    const auto z = value(complex(stored("1.05", 2, source), stored("-1.05", 2, source), source));
    NumericalPolicy policy;
    policy.rounding = Rounding::ZeroFiveUp;
    Context zero_five({}, policy);
    CHECK(components(value(divide(z, one, zero_five)), value(exact("1.1", source)),
        value(exact("-1.1", source)), 2, zero_five));
    const auto halves = value(complex(stored("0.1", 2, source), stored("0.15", 2, source), source));
    const auto denominator = value(complex(one, one, source));
    Context even;
    CHECK(components(value(divide(halves, denominator, even)), value(exact("0.12", source)),
        value(exact("0.025", source)), 2, even));
    CHECK(even.numeric_status() != 0);
    const auto unit = value(complex(stored("1", 15, source), zero, source));
    const auto thirds = value(divide(unit, value(integer(3, source)), source));
    CHECK(components(thirds, value(exact("0.333333333333333", source)), zero, 15, source));
    return true;
}

bool compact_exponents_and_failures() {
    Context source;
    const auto huge = stored("1E+999999999999999999", 15, source);
    const auto tiny = stored("1E-999999999999999999", 15, source);
    const auto one = value(integer(1, source)), zero = value(integer(0, source));
    const auto large = value(complex(huge, one, source));
    const auto small = value(complex(tiny, tiny, source));
    Budget budget;
    budget.max_integer_bits = 512;
    Context bounded(budget);
    CHECK(components(value(divide(large, large, bounded)), one, zero, 15, bounded));
    CHECK(components(value(divide(small, small, bounded)), one, zero, 15, bounded));
    const auto large_diagonal = value(complex(huge, huge, source));
    const auto unit_diagonal = value(complex(one, one, source));
    CHECK(components(value(divide(unit_diagonal, large_diagonal, bounded)), tiny, zero, 15, bounded));
    const auto reciprocal = value(complex(tiny, zero, source));
    CHECK(components(value(multiply(large, reciprocal, bounded)), one, tiny, 15, bounded));
    const auto mixed = value(complex(huge, fraction(1, 3, source), source));
    CHECK(components(value(divide(mixed, mixed, bounded)), one, zero, 15, bounded));
    const auto exact_operation = value(divide(large, large, bounded));
    CHECK(exact_operation.kind() == ExpressionKind::Complex);
    CHECK(bounded.numeric_status() == 0);

    auto division_by_zero = divide(large, zero, source);
    CHECK(!division_by_zero && division_by_zero.error().code == ErrorCode::Domain);
    Context cancelled;
    cancelled.cancel();
    auto stopped = multiply(large, large, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    budget.max_steps = 1;
    Context short_work(budget);
    auto exhausted = divide(large, large, short_work);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget.max_steps = 10000000;
    budget.max_integer_bits = 16;
    Context short_coefficients(budget);
    const auto wide = value(complex(stored("12345678901234567890", 15, source), one, source));
    auto coefficient_limit = multiply(wide, wide, short_coefficients);
    CHECK(!coefficient_limit && coefficient_limit.error().code == ErrorCode::ResourceLimit);
    NumericalPolicy policy;
    policy.emax = 2;
    Context narrow({}, policy);
    const auto hundreds = value(complex(stored("100", 3, source), one, source));
    auto range = multiply(hundreds, hundreds, narrow);
    CHECK(!range && range.error().code == ErrorCode::NumericalRange);
    return true;
}

bool numeric_identity() {
    Context context;
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto half = fraction(1, 2, context), third = fraction(1, 3, context);
    const auto exact_complex = value(complex(half, third, context));
    const auto finite_complex = value(complex(half, stored("0.3", 15, context), context));
    Budget budget;
    budget.max_integer_bits = 1;
    Context short_coefficients(budget);
    const auto exhausted = numeric_equal(exact_complex, finite_complex, short_coefficients);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    for (const std::int64_t precision : {15, 100}) {
        const auto decimal_half = stored("0.5", precision, context);
        const auto mixed = value(complex(decimal_half, third, context));
        CHECK(!same_structure(exact_complex, mixed));
        CHECK(value(numeric_equal(exact_complex, mixed, context)));
        CHECK(value(numeric_equal(mixed, exact_complex, context)));
        const auto rounded = value(approximate(exact_complex, precision, context));
        CHECK(!value(numeric_equal(exact_complex, rounded, context)));
        const auto finite_third = value(exact("0." + std::string(static_cast<std::size_t>(precision), '3'), context));
        CHECK(value(numeric_equal(rounded, value(complex(half, finite_third, context)), context)));
        const auto imaginary_change = value(complex(decimal_half, one, context));
        CHECK(!value(numeric_equal(mixed, imaginary_change, context)));
        const auto real_change = value(complex(one, third, context));
        CHECK(!value(numeric_equal(mixed, real_change, context)));
        CHECK(!value(numeric_equal(mixed, half, context)));
        const auto real = value(complex(decimal_half, stored("-0", precision, context), context));
        CHECK(!same_structure(real, half));
        CHECK(value(numeric_equal(real, half, context)));
        CHECK(value(numeric_equal(half, real, context)));
    }
    const auto low = value(complex(stored("1.234567890123456789", 15, context), one, context));
    const auto high = value(complex(stored("1.234567890123456789", 100, context), one, context));
    CHECK(!same_structure(low, high));
    CHECK(value(numeric_equal(low, high, context)));
    CHECK(!value(numeric_equal(low, value(complex(stored("1.23456789012346", 15, context), one, context)), context)));
    const auto zeros = value(complex(stored("-0", 15, context), stored("0", 100, context), context));
    CHECK(value(numeric_equal(zeros, zero, context)));
    CHECK(value(numeric_equal(zero, zeros, context)));
    CHECK(!same_structure(stored("-0", 15, context), stored("0", 15, context)));
    const auto imported = value(complex(value(import_binary64(0.1, context)), zero, context));
    CHECK(!value(numeric_equal(imported, value(exact("0.1", context)), context)));
    const auto x = value(symbol("x", context));
    const auto symbolic = value(complex(x, zero, context));
    for (const auto &operand : {x, symbolic, value(vector({one}, context)), value(approximate(x, 15, context))}) {
        const auto result = numeric_equal(operand, operand, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
        const auto comparison = numeric_compare(operand, zero, context);
        CHECK(!comparison && comparison.error().code == ErrorCode::InvalidArgument);
        const auto exported = export_binary64(operand, context);
        CHECK(!exported && exported.error().code == ErrorCode::InvalidArgument);
    }
    return true;
}

bool real_complex_exports() {
    Context context;
    const auto zero = stored("-0", 15, context), one = value(integer(1, context));
    const auto half = fraction(1, 2, context);
    const auto inner = value(complex(half, zero, context));
    const auto imaginary = value(complex(zero, zero, context));
    const auto nested = value(complex(inner, imaginary, context));
    CHECK(value(numeric_equal(nested, half, context)));
    CHECK(value(numeric_compare(nested, half, context)) == 0);
    CHECK(value(numeric_compare(nested, one, context)) < 0);
    CHECK(value(numeric_compare(one, nested, context)) > 0);
    CHECK(value(export_binary64(nested, context)) == 0.5);
    CHECK(std::signbit(value(export_binary64(imaginary, context))));
    const auto tenth = value(complex(value(import_binary64(0.1, context)), zero, context));
    CHECK(value(export_binary64(tenth, context)) == 0.1);
    CHECK(value(numeric_compare(tenth, value(exact("0.1", context)), context)) > 0);
    // Exact binary midpoints round to the adjacent even significand.
    for (const auto numerator : {INT64_C(9007199254740993), INT64_C(9007199254740995)}) {
        const auto midpoint = value(complex(fraction(numerator, INT64_C(9007199254740992), context), zero, context));
        CHECK(value(export_binary64(midpoint, context)) == (numerator == INT64_C(9007199254740993) ? 1.0 : 0x1.0000000000002p0));
    }
    const auto nonreal = value(complex(half, stored("1E-1000", 100, context), context));
    const auto comparison = numeric_compare(nonreal, half, context);
    CHECK(!comparison && comparison.error().code == ErrorCode::InvalidArgument);
    const auto exported = export_binary64(nonreal, context);
    CHECK(!exported && exported.error().code == ErrorCode::InvalidArgument);
    const auto large = value(complex(value(exact("1E+1000", context)), zero, context));
    const auto range = export_binary64(large, context);
    CHECK(!range && range.error().code == ErrorCode::NumericalRange);
    return true;
}

bool identity_limits() {
    Context source;
    const auto one = value(integer(1, source)), zero = stored("-0", 15, source);
    const auto z = value(complex(one, zero, source));
    const auto nested = value(complex(z, value(complex(zero, zero, source)), source));
    for (int limit = 0; limit != 3; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_depth = 1;
        Context context(budget);
        const auto equal = numeric_equal(nested, one, context);
        CHECK(!equal && equal.error().code == ErrorCode::ResourceLimit);
        const auto comparison = numeric_compare(nested, one, context);
        CHECK(!comparison && comparison.error().code == ErrorCode::ResourceLimit);
        const auto exported = export_binary64(nested, context);
        CHECK(!exported && exported.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = numeric_equal(z, z, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto stopped_comparison = numeric_compare(z, z, cancelled);
    CHECK(!stopped_comparison && stopped_comparison.error().code == ErrorCode::Cancelled);
    const auto stopped_export = export_binary64(z, cancelled);
    CHECK(!stopped_export && stopped_export.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread other([&] {
        const auto equal = numeric_equal(z, z, source);
        const auto comparison = numeric_compare(z, z, source);
        const auto exported = export_binary64(z, source);
        wrong_thread = !equal && equal.error().code == ErrorCode::WrongThread &&
            !comparison && comparison.error().code == ErrorCode::WrongThread &&
            !exported && exported.error().code == ErrorCode::WrongThread;
    });
    other.join();
    CHECK(wrong_thread);
    auto moved = z;
    auto retained = std::move(moved);
    const auto invalid = numeric_equal(moved, retained, source);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool evaluated_complex_approximation() {
    Context context;
    const auto one = value(integer(1, context));
    const auto root = value(apply(Function::Sqrt, {value(integer(-1, context))}, context));
    const auto closed = value(add(root, one, context));
    for (const std::int64_t precision : {15, 100}) {
        const auto result = value(approximate(closed, precision, context));
        CHECK(components(result, one, one, precision, context));
        CHECK(components(value(multiply(result, result, context)), value(integer(0, context)),
            value(integer(2, context)), precision, context));
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = approximate(closed, 15, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return true;
}

bool integer_powers() {
    for (const auto rounding : {Rounding::Floor, Rounding::HalfEven, Rounding::Ceiling}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context context({}, policy);
        const auto a = value(exact("1.2345", context)), b = value(exact("1.2344", context));
        const auto three = value(integer(3, context)), two = value(integer(2, context));
        const auto a2 = value(power(a, two, context)), b2 = value(power(b, two, context));
        const auto real = value(multiply(a, value(subtract(a2, value(multiply(three, b2, context)), context)), context));
        const auto imaginary = value(multiply(b, value(subtract(value(multiply(three, a2, context)), b2, context)), context));
        const auto cube = value(complex(real, imaginary, context));
        const auto input = value(complex(stored("1.2345", 3, context), stored("1.2344", 3, context), context));
        for (const auto exponent : {3, -3}) {
            const auto reference = exponent > 0 ? cube :
                value(divide(value(integer(1, context)), cube, context));
            for (const std::int64_t precision : {3, 15, 100}) {
                const auto requested = stored(exponent > 0 ? "3" : "-3", precision, context);
                const auto actual = value(power(input, requested, context));
                const auto expected = value(approximate(reference, precision, context));
                CHECK(value(numeric_equal(actual, expected, context)));
                CHECK(actual.precision() == precision);
                CHECK(value(actual.child(0)).precision() == precision);
                CHECK(value(actual.child(1)).precision() == precision);
            }
        }
    }
    Context context;
    const auto i = value(complex(value(integer(0, context)), value(integer(1, context)), context));
    CHECK(value(numeric_equal(value(power(i, value(exact("18446744073709551617", context)), context)), i, context)));
    CHECK(value(numeric_equal(value(power(i, value(exact("-18446744073709551617", context)), context)),
        value(negate(i, context)), context)));
    const auto signed_input = value(complex(stored("1.2345", 3, context), stored("-0", 15, context), context));
    const auto identity = value(power(signed_input, stored("1", 100, context), context));
    CHECK(value(identity.child(1)).number_properties()->signbit);
    CHECK(identity.precision() == 100);
    const auto zero = value(complex(stored("0", 15, context), stored("0", 15, context), context));
    const auto undefined = power(zero, value(integer(0, context)), context);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    Budget budget;
    budget.max_steps = 8;
    Context limited(budget);
    const auto exhausted = power(signed_input, value(exact("1000000", context)), limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return true;
}
} // namespace

int main() {
    return fused_components() && high_precision() && rational_components() && imports_and_zeros() &&
        rounding_modes() && nested_precision() && principal_input_payload() &&
        quotient_boundaries() && compact_exponents_and_failures() && numeric_identity() &&
        real_complex_exports() && identity_limits() && evaluated_complex_approximation() && integer_powers() ? 0 : 1;
}
