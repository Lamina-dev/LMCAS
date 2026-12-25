#include <lmcas/expression.hpp>
#include <lmcas/text.hpp>

#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <utility>

#include "support/check.hpp"
#include "support/context.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using test::value;

std::uint64_t bits(double number) {
    std::uint64_t result;
    std::memcpy(&result, &number, sizeof(result));
    return result;
}

double binary(std::uint64_t representation) {
    double result;
    std::memcpy(&result, &representation, sizeof(result));
    return result;
}

bool exact_arithmetic() {
    Context context;
    const auto one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto cohort = value(exact("1.00", context));
    const auto quotient = value(divide(two, two, context));
    CHECK(same_structure(one, cohort));
    CHECK(same_structure(one, quotient));
    CHECK(structural_hash(one) == structural_hash(cohort));
    CHECK(structural_hash(one) == structural_hash(quotient));
    CHECK(value(display(cohort, context)) == "1.00");
    CHECK(value(encode(one, context)) != value(encode(cohort, context)));

    const auto huge = value(exact("123456789012345678901234567890123456789012345678901234567890", context));
    const auto huge_cohort = value(exact("123456789012345678901234567890123456789012345678901234567890.00", context));
    CHECK(same_structure(huge, huge_cohort));
    CHECK(structural_hash(huge) == structural_hash(huge_cohort));
    const auto three = value(integer(3, context));
    const auto six = value(integer(6, context));
    const auto half = value(divide(huge, two, context));
    const auto sum = value(add(value(divide(huge, three, context)), value(divide(huge, six, context)), context));
    CHECK(same_structure(sum, half));
    CHECK(structural_hash(sum) == structural_hash(half));
    CHECK(value(numeric_compare(value(subtract(huge, huge_cohort, context)), value(integer(0, context)), context)) == 0);

    const auto a = value(exact("1" + std::string(39, '0') + "1", context));
    const auto b = value(exact("1" + std::string(40, '0'), context));
    const auto ratio = value(divide(a, b, context));
    const auto reciprocal = value(divide(b, a, context));
    Context bounded(test::step_budget(128));
    CHECK(same_structure(value(multiply(ratio, reciprocal, bounded)), one));
    const auto larger = value(divide(value(add(a, two, context)), b, context));
    CHECK(value(numeric_compare(ratio, larger, context)) < 0);
    CHECK(value(numeric_compare(value(negate(ratio, context)), value(negate(larger, context)), context)) > 0);
    CHECK(value(numeric_compare(ratio, reciprocal, context)) > 0);
    const auto negative = value(negate(ratio, context));
    CHECK(same_structure(value(multiply(negative, reciprocal, context)), value(integer(-1, context))));
    CHECK(same_structure(value(divide(negative, negative, context)), one));
    CHECK(same_structure(value(subtract(larger, ratio, context)), value(divide(two, b, context))));
    CHECK(same_structure(value(add(negative, ratio, context)), value(integer(0, context))));
    const auto cube = value(multiply(value(multiply(reciprocal, reciprocal, context)), reciprocal, context));
    CHECK(same_structure(value(power(negative, value(integer(-3, context)), context)), value(negate(cube, context))));
    const auto squared = value(multiply(a, a, context));
    const auto expected = value(exact("1" + std::string(39, '0') + "2" + std::string(39, '0') + "1", context));
    CHECK(same_structure(squared, expected));

    const auto max = value(integer(std::numeric_limits<std::int64_t>::max(), context));
    CHECK(same_structure(value(add(max, one, context)), value(exact("9223372036854775808", context))));
    const auto min = value(integer(std::numeric_limits<std::int64_t>::min(), context));
    CHECK(same_structure(value(negate(min, context)), value(exact("9223372036854775808", context))));
    CHECK(same_structure(value(divide(min, value(integer(-1, context)), context)), value(exact("9223372036854775808", context))));
    CHECK(same_structure(value(divide(two, min, context)), value(parse("-1/4611686018427387904", context))));
    CHECK(same_structure(value(divide(one, min, context)), value(parse("-1/9223372036854775808", context))));
    return true;
}

bool rational_arithmetic() {
    Context context;
    const auto x = value(parse("7/30", context));
    const auto y = value(parse("11/42", context));
    CHECK(same_structure(value(add(x, y, context)), value(parse("52/105", context))));
    CHECK(same_structure(value(subtract(x, y, context)), value(parse("-1/35", context))));
    CHECK(same_structure(value(add(x, value(parse("23/30", context)), context)), value(integer(1, context))));
    CHECK(same_structure(value(multiply(x, value(parse("45/14", context)), context)), value(exact("0.75", context))));
    CHECK(same_structure(value(divide(x, value(parse("-14/45", context)), context)), value(exact("-0.75", context))));
    const auto zero = value(integer(0, context));
    CHECK(same_structure(value(multiply(zero, x, context)), zero));
    CHECK(same_structure(value(divide(zero, x, context)), zero));
    const auto invalid = divide(x, zero, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);

    Budget budget;
    budget.max_integer_bits = 11;
    Context reduced(budget);
    const auto sum = value(add(value(parse("1/210", context)), value(parse("1/330", context)), reduced));
    CHECK(same_structure(sum, value(parse("3/385", context))));
    budget.max_integer_bits = 8;
    Context limited(budget);
    const auto oversized = multiply(x, x, limited);
    CHECK(!oversized && oversized.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = divide(x, x, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return true;
}

bool precision_arithmetic() {
    for (const std::int64_t precision : {15, 100, 200}) {
        Context context;
        const auto one = value(integer(1, context));
        const auto three = value(integer(3, context));
        const auto third = value(approximate(value(divide(one, three, context)), precision, context));
        const std::string threes(static_cast<std::size_t>(precision), '3');
        CHECK(value(numeric_compare(third, value(exact("0." + threes, context)), context)) == 0);
        const auto product = value(multiply(third, three, context));
        CHECK(value(numeric_compare(product, value(exact("0." + std::string(static_cast<std::size_t>(precision), '9'), context)), context)) == 0);
        CHECK(value(numeric_compare(product, one, context)) < 0);
        const auto sixth = value(divide(third, value(integer(2, context)), context));
        CHECK(value(numeric_compare(sixth, value(exact("0.1" + std::string(static_cast<std::size_t>(precision - 1), '6'), context)), context)) == 0);
        const auto raised = value(approximate(third, precision + 17, context));
        CHECK(value(numeric_compare(raised, third, context)) == 0);
        CHECK(!same_structure(raised, third));
        const auto replay = value(decode(value(encode(third, context)), context));
        CHECK(same_structure(replay, third));
        CHECK(structural_hash(replay) == structural_hash(third));
        const auto large = value(approximate(value(exact("1" + std::string(static_cast<std::size_t>(precision - 2), '0') + "1", context)), precision, context));
        const auto leading = value(approximate(value(exact("1e" + std::to_string(precision - 1), context)), precision, context));
        CHECK(value(numeric_compare(value(subtract(large, leading, context)), one, context)) == 0);
    }

    Context context;
    const auto one = value(integer(1, context));
    const auto low = value(approximate(value(exact("1000000", context)), 3, context));
    const auto low_one = value(approximate(one, 3, context));
    const auto low_sum = value(add(low, low_one, context));
    CHECK(value(numeric_compare(low_sum, low, context)) == 0);
    const auto higher = value(add(low_sum, value(approximate(one, 15, context)), context));
    CHECK(value(numeric_compare(higher, value(exact("1000001", context)), context)) == 0);
    const auto rounded = value(approximate(value(exact("1.2345", context)), 3, context));
    CHECK(value(numeric_compare(value(multiply(rounded, value(integer(2, context)), context)), value(exact("2.46", context)), context)) == 0);
    auto stored_record = value(encode(value(approximate(value(exact("1.2345", context)), 6, context)), context));
    const auto precision_field = stored_record.find("N1A1:6");
    CHECK(precision_field != std::string::npos);
    stored_record[precision_field + 5] = '3';
    const auto stored = value(decode(stored_record, context));
    CHECK(value(numeric_compare(stored, value(exact("1.2345", context)), context)) == 0);
    CHECK(value(numeric_compare(value(multiply(stored, value(integer(2, context)), context)), value(exact("2.47", context)), context)) == 0);
    CHECK(value(numeric_compare(value(approximate(stored, 3, context)), rounded, context)) == 0);
    const auto difference = value(subtract(stored, value(parse("12343/10000", context)), context));
    CHECK(difference.precision() == 3);
    CHECK(value(numeric_compare(difference, value(exact("0.0002", context)), context)) == 0);
    const auto mixed = value(add(value(approximate(value(exact("0.2", context)), 3, context)), value(divide(one, value(integer(3, context)), context)), context));
    CHECK(value(numeric_compare(mixed, value(exact("0.533", context)), context)) == 0);
    CHECK(value(numeric_compare(value(approximate(value(exact("1.245", context)), 3, context)), value(exact("1.24", context)), context)) == 0);
    CHECK(value(numeric_compare(value(approximate(value(exact("1.255", context)), 3, context)), value(exact("1.26", context)), context)) == 0);
    return true;
}

bool binary_boundaries() {
    Context context;
    const auto imported = value(import_binary64(binary(UINT64_C(0x3fb999999999999a)), context));
    const auto tenth = value(exact("0.1", context));
    CHECK(value(numeric_compare(imported, tenth, context)) > 0);
    CHECK(value(display(imported, context)) == "0.1000000000000000055511151231257827021181583404541015625");
    const auto rounded = value(approximate(imported, 15, context));
    CHECK(value(numeric_compare(rounded, tenth, context)) == 0);
    CHECK(value(numeric_compare(imported, rounded, context)) > 0);
    const auto operated = value(add(imported, value(integer(0, context)), context));
    CHECK(value(numeric_compare(operated, tenth, context)) == 0);
    CHECK(bits(value(export_binary64(imported, context))) == UINT64_C(0x3fb999999999999a));
    CHECK(same_structure(imported, value(decode(value(encode(imported, context)), context))));

    const auto one = value(integer(1, context));
    const auto third = value(divide(one, value(integer(3, context)), context));
    CHECK(bits(value(export_binary64(third, context))) == UINT64_C(0x3fd5555555555555));
    CHECK(bits(value(export_binary64(value(negate(third, context)), context))) == UINT64_C(0xbfd5555555555555));
    const auto denominator = value(exact("27021597764222976", context));
    const auto midpoint = value(divide(value(exact("27021597764222979", context)), denominator, context));
    CHECK(bits(value(export_binary64(midpoint, context))) == UINT64_C(0x3ff0000000000000));
    const auto above = value(add(midpoint, value(divide(one, value(exact("1e100", context)), context)), context));
    CHECK(bits(value(export_binary64(above, context))) == UINT64_C(0x3ff0000000000001));

    for (auto representation : {UINT64_C(0), UINT64_C(0x8000000000000000), UINT64_C(1),
                               UINT64_C(0x0010000000000000), UINT64_C(0x7fefffffffffffff)}) {
        Context edge_context;
        const auto edge = value(import_binary64(binary(representation), edge_context));
        CHECK(bits(value(export_binary64(edge, edge_context))) == representation);
        CHECK(same_structure(edge, value(decode(value(encode(edge, edge_context)), edge_context))));
    }
    auto infinity = import_binary64(binary(UINT64_C(0x7ff0000000000000)), context);
    CHECK(!infinity && infinity.error().code == ErrorCode::Domain);
    auto overflow = export_binary64(value(exact("1e400", context)), context);
    CHECK(!overflow && overflow.error().code == ErrorCode::NumericalRange);
    auto underflow = export_binary64(value(exact("1e-400", context)), context);
    CHECK(!underflow && underflow.error().code == ErrorCode::NumericalRange);
    return true;
}

bool powers_and_zero() {
    Context context;
    const auto one = value(integer(1, context));
    const auto zero = value(integer(0, context));
    const auto two = value(integer(2, context));
    const auto three = value(integer(3, context));
    const auto ratio = value(divide(three, two, context));
    CHECK(same_structure(value(power(ratio, value(integer(-5, context)), context)),
                         value(divide(value(integer(32, context)), value(integer(243, context)), context))));
    CHECK(same_structure(value(power(value(integer(-2, context)), value(integer(-3, context)), context)),
                         value(divide(value(integer(-1, context)), value(integer(8, context)), context))));
    CHECK(same_structure(value(power(ratio, zero, context)), one));
    CHECK(same_structure(value(power(two, value(integer(200, context)), context)),
                         value(exact("1606938044258990275541962092341162602522202993782792835301376", context))));
    const auto minus_one = value(integer(-1, context));
    CHECK(same_structure(value(power(minus_one, value(integer(std::numeric_limits<std::int64_t>::min(), context)), context)), one));
    CHECK(same_structure(value(power(minus_one, value(integer(std::numeric_limits<std::int64_t>::max(), context)), context)), minus_one));
    CHECK(same_structure(value(power(value(integer(-2, context)), value(integer(63, context)), context)),
                         value(integer(std::numeric_limits<std::int64_t>::min(), context))));
    Context bounded(test::step_budget(128));
    CHECK(same_structure(value(power(two, value(integer(17, context)), bounded)),
                         value(integer(131072, context))));
    Context cancelled;
    cancelled.cancel();
    const auto stopped = power(two, three, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Budget coefficients;
    coefficients.max_integer_bits = 8;
    Context small(coefficients);
    const auto oversized = power(two, value(integer(17, context)), small);
    CHECK(!oversized && oversized.error().code == ErrorCode::ResourceLimit);
    coefficients.max_integer_bits = 4;
    Context small_exponent(coefficients);
    const auto wide_exponent = power(one, value(integer(17, context)), small_exponent);
    CHECK(!wide_exponent && wide_exponent.error().code == ErrorCode::ResourceLimit);
    const auto p200 = value(approximate(ratio, 200, context));
    CHECK(value(numeric_compare(value(power(p200, three, context)), value(exact("3.375", context)), context)) == 0);
    auto invalid = power(zero, zero, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    invalid = power(zero, value(integer(-1, context)), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    auto division = divide(one, zero, context);
    CHECK(!division && division.error().code == ErrorCode::Domain);

    const auto negative_zero = value(exact("-0.00", context));
    CHECK(same_structure(negative_zero, zero));
    CHECK(structural_hash(negative_zero) == structural_hash(zero));
    CHECK(value(display(negative_zero, context)) == "-0.00");
    const auto replay = value(decode(value(encode(negative_zero, context)), context));
    CHECK(value(display(replay, context)) == "-0.00");
    CHECK(bits(value(export_binary64(replay, context))) == UINT64_C(0x8000000000000000));
    const auto approximate_zero = value(import_binary64(binary(UINT64_C(0x8000000000000000)), context));
    CHECK(bits(value(export_binary64(value(multiply(approximate_zero, ratio, context)), context))) == UINT64_C(0x8000000000000000));
    CHECK(bits(value(export_binary64(value(divide(approximate_zero, value(negate(ratio, context)), context)), context))) == 0);
    CHECK(bits(value(export_binary64(value(power(approximate_zero, three, context)), context))) == UINT64_C(0x8000000000000000));
    CHECK(bits(value(export_binary64(value(power(approximate_zero, two, context)), context))) == 0);
    CHECK(!same_structure(approximate_zero, value(import_binary64(binary(0), context))));
    return true;
}

bool failures_and_encoding() {
    Context context;
    const auto cohort = value(exact("1.00", context));
    const auto encoding = value(encode(cohort, context));
    CHECK(value(display(value(decode(encoding, context)), context)) == "1.00");
    for (std::size_t count = 0; count < encoding.size(); ++count) {
        Context decoder;
        const auto truncated = decode(std::string_view(encoding).substr(0, count), decoder);
        CHECK(!truncated && truncated.error().code == ErrorCode::CorruptEncoding);
    }
    auto trailing = decode(encoding + "x", context);
    CHECK(!trailing && trailing.error().code == ErrorCode::CorruptEncoding);
    auto corrupt = encoding;
    const auto payload = corrupt.find("1.00");
    CHECK(payload != std::string::npos);
    corrupt.replace(payload, 4, "1.x0");
    auto malformed = decode(corrupt, context);
    CHECK(!malformed && malformed.error().code == ErrorCode::CorruptEncoding);
    corrupt = encoding;
    corrupt.replace(payload, 4, "01.0");
    auto noncanonical = decode(corrupt, context);
    CHECK(!noncanonical && noncanonical.error().code == ErrorCode::CorruptEncoding);

    Context cancelled;
    cancelled.cancel();
    auto cancellation = exact("12345", cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    Budget budget;
    budget.max_integer_bits = 64;
    Context bounded(budget);
    auto expansion = exact("1e999999999999999999", bounded);
    CHECK(!expansion && expansion.error().code == ErrorCode::ResourceLimit);
    auto denominator = exact("1e-999999999999999999", bounded);
    CHECK(!denominator && denominator.error().code == ErrorCode::ResourceLimit);
    const auto bounded_one = value(integer(1, bounded));
    auto precision = approximate(bounded_one, 1000000, bounded);
    CHECK(!precision && precision.error().code == ErrorCode::ResourceLimit);
    {
        const auto frame = [](std::string_view field) {
            return std::to_string(field.size()) + ":" + std::string(field);
        };
        const auto stored = [&](std::string_view payload) {
            const auto number = std::string("N1A") + frame("15") + frame(payload);
            const auto node = frame("N") + frame(number);
            return value(decode("LMCAS-GRAPH/1;" + frame("1") + frame(node) + frame("0"), bounded));
        };
        const auto enormous = stored("1E+999999999999999999");
        const auto tiny = stored("1E-999999999999999999");
        CHECK(value(numeric_compare(enormous, bounded_one, bounded)) > 0);
        CHECK(value(numeric_compare(tiny, bounded_one, bounded)) < 0);
        CHECK(value(numeric_compare(tiny, value(integer(0, bounded)), bounded)) > 0);
    }
    budget.max_steps = 1000;
    budget.max_integer_bits = 1000000;
    Context work(budget);
    auto exhausted = power(value(integer(3, work)), value(integer(10000, work)), work);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    CHECK(!approximate(cohort, 0, context));
    Budget byte_budget;
    byte_budget.max_input_bytes = 1;
    Context short_input(byte_budget);
    const auto imported = value(import_binary64(binary(UINT64_C(0x3fb999999999999a)), short_input));
    CHECK(value(display(imported, short_input)).size() > 1);
    CHECK(value(encode(imported, short_input)).size() > 1);
    Budget bits_budget;
    bits_budget.max_integer_bits = 8;
    Context eight_bits(bits_budget);
    CHECK(value(numeric_compare(value(exact("255", eight_bits)), value(integer(255, eight_bits)), eight_bits)) == 0);
    auto too_large = exact("256", eight_bits);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    return true;
}
} // namespace

int unit_test_number(int, char **) {
    return exact_arithmetic() && rational_arithmetic() && precision_arithmetic() && binary_boundaries() &&
           powers_and_zero() && failures_and_encoding() ? 0 : 1;
}
