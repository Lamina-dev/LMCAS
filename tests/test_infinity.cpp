#include <lmcas/expression.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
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

std::string frame(std::string_view field) {
    return std::to_string(field.size()) + ":" + std::string(field);
}

std::string graph(std::string_view record) {
    const auto node = frame("N") + frame(record);
    return "LMCAS-GRAPH/1;" + frame("1") + frame(node) + frame("0");
}

bool values() {
    Context context;
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    const auto zero = value(integer(0, context));
    const auto huge = value(exact("1e1000", context));
    for (const auto &input : {positive, negative}) {
        CHECK(input.kind() == ExpressionKind::Number);
        CHECK(input.shape() == Shape{});
        CHECK(input.precision() == 0);
        const auto properties = input.number_properties();
        CHECK(properties && !properties->finite && !properties->integer && !properties->zero);
        CHECK(properties->signbit == same_structure(input, negative));
        using namespace semantics;
        for (const auto property : {Property::Defined, Property::ExtendedReal, Property::Nonzero})
            CHECK(value(query(input, property, context)).verdict() == Verdict::Proven);
        for (const auto property : {Property::Real, Property::Finite, Property::Integer})
            CHECK(value(query(input, property, context)).verdict() == Verdict::Disproven);
        const auto sign = properties->signbit ? Verdict::Disproven : Verdict::Proven;
        CHECK(value(query(input, Property::Positive, context)).verdict() == sign);
        CHECK(value(query(input, Property::Nonnegative, context)).verdict() == sign);
    }
    CHECK(zero.number_properties()->finite);
    CHECK(value(display(positive, context)) == "infinity(1)");
    CHECK(value(display(negative, context)) == "infinity(-1)");
    CHECK(!same_structure(positive, negative));
    CHECK(!same_structure(positive, zero));
    CHECK(same_structure(positive, value(infinity(InfinitySign::Positive, context))));
    CHECK(structural_hash(positive) == structural_hash(value(infinity(InfinitySign::Positive, context))));
    CHECK(value(numeric_compare(negative, value(negate(huge, context)), context)) < 0);
    CHECK(value(numeric_compare(positive, huge, context)) > 0);
    CHECK(value(numeric_compare(negative, positive, context)) < 0);
    CHECK(value(numeric_compare(huge, positive, context)) < 0);
    CHECK(value(numeric_compare(zero, negative, context)) > 0);
    CHECK(!value(numeric_equal(positive, negative, context)));
    CHECK(!value(numeric_equal(positive, huge, context)));
    for (const std::int64_t precision : {3, 15, 100, 200}) {
        const auto approximate_positive = value(approximate(positive, precision, context));
        const auto approximate_negative = value(approximate(negative, precision, context));
        CHECK(approximate_positive.precision() == precision);
        CHECK(approximate_negative.precision() == precision);
        CHECK(!approximate_positive.number_properties()->finite);
        CHECK(!same_structure(positive, approximate_positive));
        CHECK(value(numeric_equal(positive, approximate_positive, context)));
        CHECK(value(numeric_compare(negative, approximate_negative, context)) == 0);
        CHECK(same_structure(value(negate(approximate_positive, context)), approximate_negative));
        const auto raised = value(approximate(approximate_positive, precision + 1, context));
        CHECK(raised.precision() == precision + 1);
        CHECK(!same_structure(raised, approximate_positive));
        CHECK(same_structure(value(approximate(raised, precision, context)), approximate_positive));
    }
    CHECK(fails(infinity(static_cast<InfinitySign>(0), context), ErrorCode::InvalidArgument));
    CHECK(fails(infinity(static_cast<InfinitySign>(2), context), ErrorCode::InvalidArgument));
    return true;
}

bool arithmetic() {
    Context context;
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    const auto zero = value(integer(0, context));
    const auto two = value(integer(2, context));
    const auto minus_two = value(integer(-2, context));
    const auto half = value(rational(value(integer(1, context)), two, context));
    for (const auto &input : {positive, negative}) {
        CHECK(same_structure(value(add(input, input, context)), input));
        CHECK(same_structure(value(add(input, half, context)), input));
        CHECK(same_structure(value(add(half, input, context)), input));
        CHECK(same_structure(value(subtract(input, two, context)), input));
        CHECK(same_structure(value(subtract(two, input, context)), value(negate(input, context))));
        CHECK(same_structure(value(multiply(input, two, context)), input));
        CHECK(same_structure(value(multiply(two, input, context)), input));
        CHECK(same_structure(value(multiply(input, minus_two, context)), value(negate(input, context))));
        CHECK(same_structure(value(divide(input, half, context)), input));
        CHECK(same_structure(value(divide(input, minus_two, context)), value(negate(input, context))));
        CHECK(fails(subtract(input, input, context), ErrorCode::Domain));
        CHECK(fails(multiply(zero, input, context), ErrorCode::Domain));
        CHECK(fails(multiply(input, zero, context), ErrorCode::Domain));
        CHECK(fails(divide(input, zero, context), ErrorCode::Domain));
        for (const auto &other : {positive, negative})
            CHECK(fails(divide(input, other, context), ErrorCode::Domain));
        for (const auto &factor : {value(apply(Function::Sqrt, two, context)),
                                  value(apply(Function::Acos, value(integer(-1, context)), context))}) {
            for (const auto &expression : {value(multiply(factor, input, context)),
                                            value(divide(input, factor, context)),
                                            value(add(input, factor, context))}) {
                const auto reduced = value(semantics::simplify(expression, context));
                CHECK(reduced.kind() == semantics::ResultKind::Value && reduced.conditions().empty());
                CHECK(same_structure(reduced.expression(), input));
            }
        }
    }
    CHECK(fails(add(positive, negative, context), ErrorCode::Domain));
    CHECK(fails(add(negative, positive, context), ErrorCode::Domain));
    CHECK(same_structure(value(subtract(positive, negative, context)), positive));
    CHECK(same_structure(value(subtract(negative, positive, context)), negative));
    CHECK(same_structure(value(multiply(negative, negative, context)), positive));
    CHECK(same_structure(value(multiply(positive, negative, context)), negative));
    for (const auto &input : {positive, negative}) {
        for (const auto &finite : {two, minus_two, zero, value(exact("-0", context)), half}) {
            const auto result = value(divide(finite, input, context));
            const bool sign = finite.number_properties()->signbit != input.number_properties()->signbit;
            CHECK(result.number_properties()->finite && result.number_properties()->zero);
            CHECK(std::signbit(value(export_binary64(result, context))) == sign);
            CHECK(value(numeric_equal(result, zero, context)));
            const auto approximate_result = value(divide(value(approximate(finite, 17, context)), input, context));
            CHECK(approximate_result.precision() == 17);
            CHECK(std::signbit(value(export_binary64(approximate_result, context))) == sign);
        }
    }
    const auto p3 = value(approximate(positive, 3, context));
    const auto n15 = value(approximate(negative, 15, context));
    const auto product = value(multiply(p3, n15, context));
    CHECK(product.precision() == 15 && product.number_properties()->signbit);
    CHECK(value(add(p3, value(approximate(two, 30, context)), context)).precision() == 30);
    CHECK(value(divide(value(approximate(two, 3, context)), n15, context)).precision() == 15);
    return true;
}

bool complex_operands() {
    Context context;
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    const auto zero = value(integer(0, context));
    const auto two = value(integer(2, context));
    const auto real = value(complex(two, value(approximate(zero, 23, context)), context));
    CHECK(real.kind() == ExpressionKind::Complex);
    CHECK(fails(complex(positive, zero, context), ErrorCode::Domain));
    CHECK(fails(complex(zero, negative, context), ErrorCode::Domain));
    for (const auto &result : {value(add(positive, real, context)), value(add(real, positive, context)),
                              value(subtract(positive, real, context)), value(multiply(positive, real, context)),
                              value(multiply(real, positive, context)), value(divide(positive, real, context))}) {
        CHECK(result.kind() == ExpressionKind::Number);
        CHECK(result.precision() == 23);
        CHECK(value(numeric_equal(result, positive, context)));
    }
    CHECK(value(numeric_equal(value(subtract(real, positive, context)), negative, context)));
    const auto quotient = value(divide(real, negative, context));
    CHECK(quotient.kind() == ExpressionKind::Number && quotient.precision() == 23);
    CHECK(std::signbit(value(export_binary64(quotient, context))));
    CHECK(value(numeric_equal(quotient, zero, context)));
    const auto powered = value(power(real, positive, context));
    CHECK(powered.precision() == 23 && value(numeric_equal(powered, positive, context)));
    CHECK(value(power(positive, real, context)).precision() == 23);
    const auto nonreal = value(complex(two, two, context));
    using Binary = Outcome<Expression> (*)(Expression, Expression, Context &);
    for (const Binary operation : {add, subtract, multiply, divide, power}) {
        CHECK(fails(operation(positive, nonreal, context), ErrorCode::Domain));
        CHECK(fails(operation(nonreal, positive, context), ErrorCode::Domain));
    }
    const auto complex_zero = value(complex(zero, zero, context));
    CHECK(fails(multiply(positive, complex_zero, context), ErrorCode::Domain));
    CHECK(fails(divide(positive, complex_zero, context), ErrorCode::Domain));
    return true;
}

bool powers() {
    Context context;
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto three = value(integer(3, context));
    const auto half = value(rational(one, two, context));
    for (const auto &input : {positive, negative}) {
        CHECK(same_structure(value(power(input, zero, context)), one));
        CHECK(same_structure(value(power(one, input, context)), one));
    }
    for (const auto &exponent : {half, two, three, positive}) {
        CHECK(same_structure(value(power(positive, exponent, context)), positive));
        CHECK(value(numeric_equal(value(power(positive, value(negate(exponent, context)), context)), zero, context)));
    }
    CHECK(same_structure(value(power(negative, three, context)), negative));
    CHECK(same_structure(value(power(negative, two, context)), positive));
    CHECK(same_structure(value(power(negative, value(exact("9223372036854775809", context)), context)), negative));
    CHECK(same_structure(value(power(negative, value(exact("9223372036854775808", context)), context)), positive));
    CHECK(same_structure(value(power(negative, value(exact("1e100", context)), context)), positive));
    CHECK(std::signbit(value(export_binary64(value(power(negative, value(integer(-3, context)), context)), context))));
    CHECK(!std::signbit(value(export_binary64(value(power(negative, value(integer(-2, context)), context)), context))));
    CHECK(same_structure(value(power(two, positive, context)), positive));
    CHECK(same_structure(value(power(two, negative, context)), zero));
    CHECK(same_structure(value(power(half, positive, context)), zero));
    CHECK(same_structure(value(power(half, negative, context)), positive));
    CHECK(same_structure(value(power(zero, positive, context)), zero));
    CHECK(fails(power(zero, negative, context), ErrorCode::Domain));
    CHECK(fails(power(zero, value(integer(-1, context)), context), ErrorCode::Domain));
    CHECK(fails(power(zero, zero, context), ErrorCode::Domain));
    for (const auto &exponent : {half, positive, negative})
        CHECK(fails(power(negative, exponent, context), ErrorCode::Domain));
    for (const auto &base : {value(integer(-1, context)), value(integer(-2, context))}) {
        CHECK(fails(power(base, positive, context), ErrorCode::Domain));
        CHECK(fails(power(base, negative, context), ErrorCode::Domain));
    }
    const auto principal = value(approximate(value(power(value(integer(-1, context)), half, context)), 15, context));
    CHECK(principal.kind() == ExpressionKind::Complex);
    CHECK(value(numeric_equal(value(principal.child(0)), zero, context)));
    CHECK(value(numeric_equal(value(principal.child(1)), one, context)));
    const auto stored_above = value(decode(graph("N1A1:319:1.00000000000000001"), context));
    const auto stored_below = value(decode(graph("N1A1:319:0.99999999999999999"), context));
    CHECK(value(numeric_equal(value(power(stored_above, positive, context)), positive, context)));
    CHECK(value(numeric_equal(value(power(stored_below, positive, context)), zero, context)));
    const auto p7 = value(approximate(positive, 7, context));
    const auto n13 = value(approximate(negative, 13, context));
    CHECK(value(power(p7, value(approximate(zero, 19, context)), context)).precision() == 19);
    CHECK(value(power(one, n13, context)).precision() == 13);
    CHECK(value(power(p7, n13, context)).precision() == 13);
    const auto odd = value(power(n13, value(approximate(three, 21, context)), context));
    CHECK(odd.precision() == 21 && odd.number_properties()->signbit);
    return true;
}

bool functions() {
    Context context;
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    const auto zero = value(integer(0, context));
    for (const std::int64_t precision : {0, 3, 100}) {
        const auto p = precision ? value(approximate(positive, precision, context)) : positive;
        const auto n = precision ? value(approximate(negative, precision, context)) : negative;
        for (const auto function : {Function::Abs, Function::Exp, Function::Ln, Function::Log10, Function::Sqrt}) {
            const auto result = value(apply(function, p, context));
            CHECK(result.precision() == precision);
            CHECK(value(numeric_equal(result, positive, context)));
        }
        const auto absolute = value(apply(Function::Abs, n, context));
        CHECK(absolute.precision() == precision && value(numeric_equal(absolute, positive, context)));
        const auto exponential = value(apply(Function::Exp, n, context));
        CHECK(exponential.precision() == precision && value(numeric_equal(exponential, zero, context)));
        for (const auto function : {Function::Sin, Function::Cos}) {
            CHECK(fails(apply(function, p, context), ErrorCode::Domain));
            CHECK(fails(apply(function, n, context), ErrorCode::Domain));
        }
        for (const auto function : {Function::Ln, Function::Log10, Function::Sqrt})
            CHECK(fails(apply(function, n, context), ErrorCode::Domain));
    }
    for (const auto sign : {"-1", "1"}) {
        for (const std::int64_t stored_precision : {0, 100}) {
            const auto number_record = frame("N") +
                frame("N1S" + frame(sign) + frame(std::to_string(stored_precision)));
            const auto call_record = frame("F") + frame("exp") + frame("1") + frame("0");
            const auto raw = value(decode("LMCAS-GRAPH/1;" + frame("2") + frame(number_record) +
                frame(call_record) + frame("1"), context));
            for (const std::int64_t requested_precision : {3, 200}) {
                const auto result = value(approximate(raw, requested_precision, context));
                CHECK(result.precision() == requested_precision);
                CHECK(value(numeric_equal(result, sign[0] == '-' ? zero : positive, context)));
            }
        }
    }
    CHECK(fails(apply(Function::Ln, zero, context), ErrorCode::Domain));
    return true;
}

bool encoding() {
    Context context;
    for (const auto sign : {InfinitySign::Positive, InfinitySign::Negative}) {
        const auto exact_value = value(infinity(sign, context));
        for (const std::int64_t precision : {0, 3, 100, 200}) {
            const auto input = precision ? value(approximate(exact_value, precision, context)) : exact_value;
            const auto record = "N1S" + frame(sign == InfinitySign::Negative ? "-1" : "1") + frame(std::to_string(precision));
            const auto encoded = value(encode(input, context));
            CHECK(encoded == graph(record));
            const auto replay = value(decode(encoded, context));
            CHECK(same_structure(input, replay));
            CHECK(structural_hash(input) == structural_hash(replay));
            CHECK(value(encode(replay, context)) == encoded);
            for (std::size_t count = 0; count < encoded.size(); ++count)
                CHECK(fails(decode(std::string_view(encoded).substr(0, count), context), ErrorCode::CorruptEncoding));
            CHECK(fails(decode(encoded + "x", context), ErrorCode::CorruptEncoding));
        }
    }
    for (const auto record : {"N1S1:01:0", "N1S1:21:0", "N1S2:+11:0", "N1S2:011:0",
                             "N1S1:12:-1", "N1S1:12:00", "N1S1:12:+1", "N1S1:10:",
                             "N1S1:11:x", "N1S1:119:9223372036854775808", "N1S01:11:0",
                             "N1S1:11:0x", "N1A2:158:Infinity", "N1D8:Infinity"})
        CHECK(fails(decode(graph(record), context), ErrorCode::CorruptEncoding));
    CHECK(value(encode(value(integer(1, context)), context)) == graph("N1I1:1"));
    CHECK(value(encode(value(exact("1.00", context)), context)) == graph("N1D4:1.00"));
    return true;
}

bool boundaries() {
    Context context;
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    Context rejected_imports;
    for (const auto &input : {positive, negative, value(approximate(positive, 15, context))}) {
        const auto exported = value(export_binary64(input, context));
        CHECK(std::isinf(exported));
        CHECK(std::signbit(exported) == input.number_properties()->signbit);
        CHECK(fails(import_binary64(exported, rejected_imports), ErrorCode::Domain));
    }
    CHECK(context.numeric_status() == 0);
    CHECK(fails(rational(positive, value(integer(1, context)), context), ErrorCode::InvalidArgument));
    CHECK(fails(rational(value(integer(1, context)), negative, context), ErrorCode::InvalidArgument));
    CHECK(fails(exact("Infinity", context), ErrorCode::Domain));
    CHECK(fails(exact("-Infinity", context), ErrorCode::Domain));
    CHECK(fails(import_binary64(std::numeric_limits<double>::quiet_NaN(), context), ErrorCode::Domain));
    CHECK(fails(export_binary64(value(exact("1e400", context)), context), ErrorCode::NumericalRange));
    NumericalPolicy policy;
    policy.emax = 2;
    policy.emin = -2;
    Context narrow({}, policy);
    const auto large = value(approximate(value(exact("900", narrow)), 3, narrow));
    CHECK(fails(multiply(large, large, narrow), ErrorCode::NumericalRange));
    CHECK(value(numeric_equal(value(add(positive, large, narrow)), positive, narrow)));
    CHECK(fails(approximate(positive, 0, context), ErrorCode::InvalidArgument));
    CHECK(fails(approximate(positive, -1, context), ErrorCode::InvalidArgument));
    Budget budget;
    budget.max_integer_bits = 1;
    Context bounded(budget);
    CHECK(value(infinity(InfinitySign::Positive, bounded)).number_properties()->finite == false);
    CHECK(fails(approximate(positive, 100, bounded), ErrorCode::ResourceLimit));
    CHECK(fails(decode(graph("N1S1:13:100"), bounded), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_output_nodes = 0;
    Context no_nodes(budget);
    CHECK(fails(infinity(InfinitySign::Positive, no_nodes), ErrorCode::ResourceLimit));
    budget = {};
    budget.max_steps = 0;
    Context no_steps(budget);
    CHECK(fails(infinity(InfinitySign::Positive, no_steps), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(infinity(InfinitySign::Positive, cancelled), ErrorCode::Cancelled));
    CHECK(fails(approximate(positive, 15, cancelled), ErrorCode::Cancelled));
    CHECK(fails(add(positive, positive, cancelled), ErrorCode::Cancelled));
    CHECK(fails(power(positive, negative, cancelled), ErrorCode::Cancelled));
    CHECK(fails(export_binary64(positive, cancelled), ErrorCode::Cancelled));
    CHECK(fails(decode(graph("N1S1:11:0"), cancelled), ErrorCode::Cancelled));
    auto moved = positive;
    const auto live = std::move(moved);
    CHECK(same_structure(live, positive));
    CHECK(fails(add(moved, positive, context), ErrorCode::InvalidArgument));
    CHECK(fails(power(positive, moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(approximate(moved, 15, context), ErrorCode::InvalidArgument));
    CHECK(fails(export_binary64(moved, context), ErrorCode::InvalidArgument));
    return true;
}
} // namespace

int main() {
    return values() && arithmetic() && complex_operands() && powers() && functions() && encoding() && boundaries() ? 0 : 1;
}
