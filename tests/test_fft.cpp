#include <lmcas/fft.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <optional>
#include <string>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
Expression n(const char *text, Context &context) { return take(exact(text, context)); }
Expression entry(const Expression &value, std::size_t k) { return take(value.child(k)); }
Expression component(const Expression &value, std::size_t k, std::size_t c) {
    return entry(entry(value, k), c);
}
Budget budget() {
    Budget result;
    result.max_steps = 200'000'000;
    return result;
}
bool near(Expression a, Expression b, const char *tolerance, Context &context) {
    auto delta = take(apply(Function::Abs, take(subtract(std::move(a), std::move(b), context)), context));
    return take(numeric_compare(delta, n(tolerance, context), context)) < 0;
}
Expression stored(std::string_view payload, std::int64_t precision, Context &context) {
    const auto frame = [](std::string_view field) {
        return std::to_string(field.size()) + ":" + std::string(field);
    };
    const auto number = std::string("N1A") + frame(std::to_string(precision)) + frame(payload);
    const auto node = frame("N") + frame(number);
    return take(decode("LMCAS-GRAPH/1;" + frame("1") + frame(node) + frame("0"), context));
}

bool references_and_precision() {
    for (const auto precision : {15, 100}) {
        NumericalPolicy policy;
        policy.precision = 3;
        Context context(budget(), policy);
        const auto zero = n("0", context);
        const auto input = take(vector({n("1", context), n("2", context), n("3", context)}, context));
        const auto output = take(fft::transform(input, fft::Direction::Forward, precision, context));
        CHECK(output.kind() == ExpressionKind::Vector && output.child_count() == 3);
        const char *bound = precision == 15 ? "1e-13" : "1e-97";
        const auto phase = n("0.866025403784438646763723170752936183471402626905190314027903489725966508454400018540573093378624287837813", context);
        CHECK(near(component(output, 0, 0), n("6", context), bound, context));
        CHECK(near(component(output, 0, 1), zero, bound, context));
        CHECK(near(component(output, 1, 0), n("-1.5", context), bound, context));
        CHECK(near(component(output, 2, 0), n("-1.5", context), bound, context));
        CHECK(near(component(output, 1, 1), phase, bound, context));
        CHECK(near(component(output, 2, 1), take(negate(phase, context)), bound, context));
        const auto inverse = take(fft::transform(output, fft::Direction::Inverse, precision, context));
        for (std::size_t k = 0; k < 3; ++k) {
            CHECK(entry(output, k).kind() == ExpressionKind::Complex);
            CHECK(component(output, k, 0).precision() == precision);
            CHECK(component(output, k, 1).precision() == precision);
            CHECK(near(component(inverse, k, 0), entry(input, k), bound, context));
            CHECK(near(component(inverse, k, 1), zero, bound, context));
        }
        // This inverse reference does not depend on a preceding forward FFT.
        const auto direct_inverse = take(fft::transform(input, fft::Direction::Inverse, precision, context));
        CHECK(near(component(direct_inverse, 0, 0), n("2", context), bound, context));
        CHECK(near(component(direct_inverse, 1, 0), n("-0.5", context), bound, context));
        CHECK(near(component(direct_inverse, 1, 1),
            take(divide(take(negate(phase, context)), n("3", context), context)), bound, context));
        const auto third = take(divide(n("1", context), n("3", context), context));
        const auto fractions = take(vector({third, third, third}, context));
        const auto fraction_output = take(fft::transform(fractions, fft::Direction::Forward, precision, context));
        CHECK(near(component(fraction_output, 0, 0), n("1", context), bound, context));
        CHECK(near(component(fraction_output, 1, 0), zero, bound, context));
        CHECK(near(component(fraction_output, 1, 1), zero, bound, context));
    }
    return true;
}

bool phase_and_padding() {
    Context context(budget());
    const auto zero = n("0", context), one = n("1", context), minus = n("-1", context);
    const auto input = take(vector({one, take(complex(zero, one, context)), minus,
        take(complex(zero, minus, context))}, context));
    for (const auto algorithm : {fft::Algorithm::Auto, fft::Algorithm::Radix4}) {
        const auto forward = take(fft::transform(input, fft::Direction::Forward, 100, context, algorithm));
        const auto inverse = take(fft::transform(input, fft::Direction::Inverse, 100, context, algorithm));
        for (std::size_t k = 0; k < 4; ++k) {
            CHECK(take(numeric_equal(component(forward, k, 0), k == 1 ? n("4", context) : zero, context)));
            CHECK(take(numeric_equal(component(forward, k, 1), zero, context)));
            CHECK(take(numeric_equal(component(inverse, k, 0), k == 3 ? one : zero, context)));
            CHECK(take(numeric_equal(component(inverse, k, 1), zero, context)));
        }
    }
    const auto source = take(vector({one, n("2", context), n("3", context)}, context));
    const auto padded = take(fft::pad_radix4(source, 15, context));
    CHECK(padded.child_count() == 4 && source.child_count() == 3);
    CHECK(take(numeric_equal(component(padded, 3, 0), zero, context)));
    CHECK(take(numeric_equal(component(padded, 3, 1), zero, context)));
    const auto transformed = take(fft::transform(padded, fft::Direction::Forward, 15, context, fft::Algorithm::Radix4));
    CHECK(take(numeric_equal(component(transformed, 1, 0), n("-2", context), context)));
    CHECK(take(numeric_equal(component(transformed, 1, 1), n("-2", context), context)));
    CHECK(take(fft::next_radix4_size(1, context)) == 1);
    CHECK(take(fft::next_radix4_size(10, context)) == 16);
    CHECK(take(fft::next_radix4_size(16, context)) == 16);
    CHECK(take(fft::next_radix4_size(17, context)) == 64);
    return true;
}

bool stored_payloads() {
    std::optional<Expression> retained;
    {
        Context context(budget());
        const auto x = stored("10000000000000000000000000000000000000001", 3, context);
        const auto y = stored("-10000000000000000000000000000000000000000", 3, context);
        const auto input = take(vector({x, y}, context));
        const auto output = take(fft::transform(input, fft::Direction::Forward, 3, context));
        CHECK(take(numeric_equal(component(output, 0, 0), n("1", context), context)));
        CHECK(component(output, 0, 0).precision() == 3);
        const auto payload = stored("1.234500", 3, context);
        const auto minus_zero = stored("-0", 3, context);
        const auto source = take(vector({take(complex(payload, minus_zero, context))}, context));
        retained = take(fft::pad_radix4(source, 3, context));
        CHECK(take(numeric_equal(component(*retained, 0, 0), n("1.2345", context), context)));
        CHECK(component(*retained, 0, 1).number_properties()->signbit);
        const auto rounded = take(fft::transform(source, fft::Direction::Forward, 3, context));
        CHECK(take(numeric_equal(component(rounded, 0, 0), n("1.23", context), context)));
        CHECK(take(numeric_equal(component(source, 0, 0), n("1.2345", context), context)));
        // Decimal magnitudes outside binary64 remain finite through the transform.
        const auto huge = take(vector({n("1e1000", context), n("-1e1000", context)}, context));
        const auto large = take(fft::transform(huge, fft::Direction::Forward, 100, context));
        CHECK(take(numeric_equal(component(large, 0, 0), n("0", context), context)));
        CHECK(take(numeric_equal(component(large, 1, 0), n("2e1000", context), context)));
    }
    Context context;
    CHECK(retained && component(*retained, 0, 0).precision() == 3);
    CHECK(take(numeric_equal(component(*retained, 0, 0), n("1.2345", context), context)));
    return true;
}

bool failures_and_recovery() {
    Context context(budget());
    const auto one = n("1", context);
    const auto input = take(vector({one, one, one}, context));
    auto result = fft::transform(input, fft::Direction::Forward, 0, context);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    result = fft::transform(input, fft::Direction::Forward, -1, context);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    result = fft::transform(one, fft::Direction::Forward, 15, context);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    result = fft::transform(take(vector({}, context)), fft::Direction::Forward, 15, context);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    result = fft::transform(input, fft::Direction::Forward, 15, context, fft::Algorithm::Radix4);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    const auto symbolic = take(vector({take(symbol("x", context))}, context));
    result = fft::transform(symbolic, fft::Direction::Forward, 15, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    const auto infinite = take(vector({take(infinity(InfinitySign::Positive, context))}, context));
    result = fft::transform(infinite, fft::Direction::Forward, 15, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    const auto bad_size = fft::next_radix4_size(SIZE_MAX, context);
    CHECK(!bad_size && bad_size.error().code == ErrorCode::ResourceLimit);
    const auto empty_size = fft::next_radix4_size(0, context);
    CHECK(!empty_size && empty_size.error().code == ErrorCode::InvalidArgument);
    Context cancelled;
    cancelled.cancel();
    result = fft::transform(input, fft::Direction::Forward, 15, cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    Budget limited = budget();
    limited.max_steps = 50;
    Context work_limited(limited);
    result = fft::transform(input, fft::Direction::Forward, 100, work_limited);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    limited = budget();
    limited.max_integer_bits = 32;
    Context coefficient_limited(limited);
    result = fft::transform(input, fft::Direction::Forward, 100, coefficient_limited);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    limited = budget();
    limited.max_output_nodes = 10;
    Context node_limited(limited);
    result = fft::pad_radix4(input, 15, node_limited);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    NumericalPolicy policy;
    policy.emax = 2;
    Context range_context(budget(), policy);
    const auto large = take(vector({n("1e1000", context)}, context));
    result = fft::transform(large, fft::Direction::Forward, 15, range_context);
    CHECK(!result && result.error().code == ErrorCode::NumericalRange);
    result = fft::transform(input, fft::Direction::Forward, 15, context);
    CHECK(result && result.value().child_count() == 3);
    return true;
}
} // namespace

int main() {
    try {
        return references_and_precision() && phase_and_padding() && stored_payloads() && failures_and_recovery() ? 0 : 1;
    } catch (const lmcas::Failure &error) {
        std::fprintf(stderr, "%s\n", error.message);
        return 1;
    }
}
