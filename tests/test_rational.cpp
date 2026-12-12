#include <lmcas/rational.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdlib>
#include <limits>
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

template<class T>
bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}

bool equals(Outcome<Expression> result, const char *expected, Context &context) {
    const auto number = value(std::move(result));
    return number.precision() == 0 && value(numeric_equal(number, value(parse(expected, context)), context));
}

bool parts_equal(const Expression &input, const char *numerator, const char *denominator, Context &context) {
    const auto parts = value(numbers::rational_parts(input, context));
    return equals(parts.numerator, numerator, context) && equals(parts.denominator, denominator, context) &&
           value(numeric_compare(parts.denominator, value(integer(0, context)), context)) > 0 &&
           value(numeric_equal(input, value(rational(parts.numerator, parts.denominator, context)), context));
}

bool rational_parts() {
    Context context;
    CHECK(parts_equal(value(exact("1.25", context)), "5", "4", context));
    CHECK(parts_equal(value(exact("-1.25", context)), "-5", "4", context));
    CHECK(parts_equal(value(parse("6/-8", context)), "-3", "4", context));
    CHECK(parts_equal(value(parse("123456789012345678901234567890123456789/100000000000000000000000000000000000000", context)),
                      "123456789012345678901234567890123456789", "100000000000000000000000000000000000000", context));
    const auto imported = value(import_binary64(0.1, context));
    CHECK(parts_equal(imported, "3602879701896397", "36028797018963968", context));
    CHECK(parts_equal(value(approximate(imported, 15, context)), "1", "10", context));
    CHECK(parts_equal(value(approximate(value(exact("1.2345", context)), 3, context)), "123", "100", context));
    CHECK(parts_equal(value(import_binary64(-0.0, context)), "0", "1", context));
    CHECK(parts_equal(value(complex(imported, value(import_binary64(-0.0, context)), context)),
                      "3602879701896397", "36028797018963968", context));
    CHECK(parts_equal(value(import_binary64(std::numeric_limits<double>::denorm_min(), context)), "1",
                      "202402253307310618352495346718917307049556649764142118356901358027430339567995346891960383701437124495187077864316811911389808737385793476867013399940738509921517424276566361364466907742093216341239767678472745068562007483424692698618103355649159556340810056512358769552333414615230502532186327508646006263307707741093494784", context));
    return true;
}

bool parsing() {
    struct Case { const char *literal; const char *expected; };
    const Case cases[] = {
        {"0", "0"}, {"-0", "0"}, {"+12", "12"}, {"-3", "-3"},
        {"1.25", "5/4"}, {"1.25e-2", "1/80"}, {".5", "1/2"}, {"5.", "5"},
        {"0.(3)", "1/3"}, {"1.2(34)", "611/495"}, {"1e+2", "100"}, {"1e-0", "1"},
        {"0.(3)e1", "10/3"}, {"-0.0(9)", "-1/10"}, {"+.5E+2", "50"},
        {"0.(9)", "1"}, {"2.1(0)", "21/10"}, {"12.34(56)e-3", "61111/4950000"},
        {"000.00(003)e+0002", "1/333"}, {"-0.(0)e999999999999999999999999999999999", "0"},
        {"123456789012345678901234567890.123456789", "123456789012345678901234567890123456789/1000000000"}
    };
    Context context;
    for (const auto &test : cases) CHECK(equals(numbers::parse_rational(test.literal, context), test.expected, context));
    for (const char *literal : {
            "", "+", "-", ".", ".(3)", "1e", "1e-", "1a", "1..2", "0.()", "0.(3", "0.3)",
            "(3)", "1(2)", "1.(2)(3)", "1e--1", " 1", "1 ", "1\n", "1/3", "x", "nan", "inf",
            "1_000", "0.(+3)", "0.(3)e", "0.(3)e1.0", "1e2(3)", "0x10", "--1", "1+2"})
        CHECK(fails(numbers::parse_rational(literal, context), ErrorCode::InvalidArgument));
    CHECK(fails(numbers::parse_rational(std::string_view("1\0", 2), context), ErrorCode::InvalidArgument));
    return true;
}

bool expansions() {
    struct Case { const char *input; const char *expected; };
    const Case cases[] = {
        {"0", "0"}, {"123456789012345678901234567890", "123456789012345678901234567890"},
        {"-123", "-123"}, {"1/2", "0.5"}, {"-1/8", "-0.125"}, {"1/3", "0.(3)"},
        {"1/6", "0.1(6)"}, {"-22/7", "-3.(142857)"}, {"611/495", "1.2(34)"},
        {"1/90", "0.0(1)"}, {"1/99", "0.(01)"}, {"1/28", "0.03(571428)"},
        {"1/300", "0.00(3)"}, {"999/1000", "0.999"}
    };
    Context context;
    for (const auto &test : cases) {
        const auto input = value(parse(test.input, context));
        const auto text = value(numbers::decimal_expansion(input, context));
        CHECK(text == test.expected);
        CHECK(value(numeric_equal(input, value(numbers::parse_rational(text, context)), context)));
    }
    const auto imported = value(import_binary64(0.1, context));
    const auto text = value(numbers::decimal_expansion(imported, context));
    CHECK(text == "0.1000000000000000055511151231257827021181583404541015625");
    CHECK(value(numeric_equal(imported, value(numbers::parse_rational(text, context)), context)));
    CHECK(value(numbers::decimal_expansion(value(import_binary64(-0.0, context)), context)) == "0");
    for (std::int64_t denominator = 1; denominator <= 30; ++denominator) {
        for (const auto numerator : {-31, -1, 0, 1, 31}) {
            const auto input = value(rational(value(integer(numerator, context)), value(integer(denominator, context)), context));
            CHECK(value(numeric_equal(input, value(numbers::parse_rational(value(numbers::decimal_expansion(input, context)), context)), context)));
        }
    }
    return true;
}

bool truncation() {
    struct Case { const char *input; std::int64_t places; const char *expected; const char *text; };
    const Case cases[] = {
        {"3/2", -1, "0", "0"}, {"-3/2", -1, "0", "0"}, {"3/2", 0, "1", "1"}, {"-3/2", 0, "-1", "-1"},
        {"3/2", 1, "3/2", "1.5"}, {"-3/2", 1, "-3/2", "-1.5"},
        {"159/10", -1, "10", "10"}, {"-159/10", -1, "-10", "-10"}, {"-1/2", 0, "0", "0"},
        {"-7", 0, "-7", "-7"}, {"0", 0, "0", "0"}, {"1/3", 5, "33333/100000", "0.33333"},
        {"-1/3", 2, "-33/100", "-0.33"}, {"12345.6789", -2, "12300", "12300"},
        {"-0.001", 2, "0", "0"}, {"1.23000", 5, "123/100", "1.23"},
        {"12345678901234567890.123456789", 6, "12345678901234567890123456/1000000", "12345678901234567890.123456"}
    };
    Context context;
    for (const auto &test : cases) {
        const auto input = value(parse(test.input, context));
        CHECK(equals(numbers::truncate_decimal(input, test.places, context), test.expected, context));
        CHECK(value(numbers::decimal_expansion(input, test.places, context)) == test.text);
    }
    const auto imported = value(import_binary64(0.1, context));
    CHECK(value(numbers::decimal_expansion(imported, 20, context)) == "0.10000000000000000555");
    CHECK(equals(numbers::truncate_decimal(imported, 20, context), "10000000000000000555/100000000000000000000", context));
    CHECK(equals(numbers::truncate_decimal(value(approximate(imported, 15, context)), 20, context), "1/10", context));
    const auto extreme = std::numeric_limits<std::int64_t>::min();
    CHECK(equals(numbers::truncate_decimal(value(exact("-15.9", context)), extreme, context), "0", context));
    CHECK(value(numbers::decimal_expansion(value(exact("15.9", context)), extreme, context)) == "0");
    CHECK(equals(numbers::truncate_decimal(value(integer(42, context)), std::numeric_limits<std::int64_t>::max(), context), "42", context));
    const auto third = value(parse("1/3", context));
    const auto long_decimal = std::string("0.") + std::string(120, '3');
    CHECK(value(numbers::decimal_expansion(third, 120, context)) == long_decimal);
    CHECK(value(numeric_equal(value(numbers::truncate_decimal(third, 120, context)),
                              value(numbers::parse_rational(long_decimal, context)), context)));
    return true;
}

bool input_contracts() {
    Context context;
    const auto one = value(integer(1, context));
    for (const auto &input : {value(complex(one, one, context)), value(infinity(InfinitySign::Positive, context)),
                              value(infinity(InfinitySign::Negative, context))}) {
        CHECK(fails(numbers::rational_parts(input, context), ErrorCode::Domain));
        CHECK(fails(numbers::decimal_expansion(input, context), ErrorCode::Domain));
        CHECK(fails(numbers::decimal_expansion(input, 0, context), ErrorCode::Domain));
        CHECK(fails(numbers::truncate_decimal(input, 2, context), ErrorCode::Domain));
    }
    auto moved = one;
    const auto retained = std::move(moved);
    for (const auto &input : {value(symbol("x", context)), moved}) {
        CHECK(fails(numbers::rational_parts(input, context), ErrorCode::InvalidArgument));
        CHECK(fails(numbers::decimal_expansion(input, context), ErrorCode::InvalidArgument));
        CHECK(fails(numbers::decimal_expansion(input, -1, context), ErrorCode::InvalidArgument));
        CHECK(fails(numbers::truncate_decimal(input, 2, context), ErrorCode::InvalidArgument));
    }
    CHECK(parts_equal(retained, "1", "1", context));
    return true;
}

bool budgets() {
    Context source;
    const auto one = value(integer(1, source));
    const auto fraction = value(parse("1/7", source));
    const auto big = value(exact("123456789012345678901234567890", source));
    Budget budget;
    budget.max_input_bytes = 3;
    Context input(budget);
    CHECK(fails(numbers::parse_rational("0.(3)", input), ErrorCode::ResourceLimit));
    budget.max_input_bytes = 10;
    Context output(budget);
    CHECK(fails(numbers::decimal_expansion(value(parse("1/97", source)), output), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_integer_bits = 8;
    Context ratio(budget), scale(budget), truncated(budget);
    CHECK(fails(numbers::rational_parts(big, ratio), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::parse_rational("1e100", scale), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::truncate_decimal(fraction, 100, truncated), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_output_nodes = 1;
    Context nodes(budget);
    CHECK(fails(numbers::rational_parts(one, nodes), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_expansion_terms = 2;
    Context period(budget);
    CHECK(fails(numbers::decimal_expansion(fraction, period), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_steps = 0;
    Context no_work(budget);
    CHECK(fails(numbers::rational_parts(one, no_work), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::parse_rational("0", no_work), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::decimal_expansion(one, no_work), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::decimal_expansion(one, 0, no_work), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::truncate_decimal(one, 0, no_work), ErrorCode::ResourceLimit));
    budget.max_steps = 2000;
    Context accumulated(budget);
    bool exhausted = false;
    for (int i = 0; i < 2000; ++i) {
        auto result = numbers::parse_rational("1.2(3)", accumulated);
        if (!result) {
            CHECK(result.error().code == ErrorCode::ResourceLimit);
            exhausted = true;
            break;
        }
    }
    CHECK(exhausted && accumulated.steps_used() > 1);
    Context huge_exponent;
    CHECK(fails(numbers::parse_rational("1e18446744073709551616", huge_exponent), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_integer_bits = 64;
    Context huge_places(budget);
    CHECK(fails(numbers::truncate_decimal(fraction, std::numeric_limits<std::int64_t>::max(), huge_places), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(numbers::rational_parts(one, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::parse_rational("0", cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::decimal_expansion(one, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::decimal_expansion(one, 0, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::truncate_decimal(one, 0, cancelled), ErrorCode::Cancelled));
    Context owner;
    bool wrong_thread = false;
    std::thread other([&] {
        wrong_thread = fails(numbers::rational_parts(one, owner), ErrorCode::WrongThread) &&
                       fails(numbers::parse_rational("0", owner), ErrorCode::WrongThread) &&
                       fails(numbers::decimal_expansion(one, owner), ErrorCode::WrongThread) &&
                       fails(numbers::decimal_expansion(one, 0, owner), ErrorCode::WrongThread) &&
                       fails(numbers::truncate_decimal(one, 0, owner), ErrorCode::WrongThread);
    });
    other.join();
    CHECK(wrong_thread);
    return true;
}
} // namespace

int main() {
    return rational_parts() && parsing() && expansions() && truncation() && input_contracts() && budgets() ? 0 : 1;
}
