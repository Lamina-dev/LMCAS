#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <cstdio>
#include <limits>
#include <random>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::analysis;
using Coefficients = std::vector<Expression>;
template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static bool equal(const Expression &a, const Expression &b, Context &context) {
    const auto result = take(semantics::equivalent(a, b, context));
    return result.verdict() == semantics::Verdict::Proven && result.conditions().empty();
}

static int cauchy_properties() {
    std::mt19937 random(0x53455249u);
    std::uniform_int_distribution<int> coefficient(-4, 4);
    for (std::size_t length = 0; length <= 7; ++length) {
        Context context;
        std::vector<int> left(length), right(8 - length);
        Coefficients a, b;
        for (auto &value : left) { value = coefficient(random); a.push_back(take(integer(value, context))); }
        for (auto &value : right) { value = coefficient(random); b.push_back(take(integer(value, context))); }
        const auto sum = take(add_series(a, b, context));
        CHECK(sum.size() == std::max(a.size(), b.size()));
        for (std::size_t k = 0; k < sum.size(); ++k) {
            const int expected = (k < left.size() ? left[k] : 0) + (k < right.size() ? right[k] : 0);
            CHECK(take(numeric_equal(sum[k], take(integer(expected, context)), context)));
        }
        for (std::size_t order = 1; order <= 10; ++order) {
            const auto product = take(multiply_series(a, b, order, context));
            CHECK(product.size() == order);
            for (std::size_t k = 0; k < order; ++k) {
                int expected = 0;
                for (std::size_t j = 0; j < left.size(); ++j)
                    if (k >= j && k - j < right.size()) expected += left[j] * right[k - j];
                CHECK(take(numeric_equal(product[k], take(integer(expected, context)), context)));
            }
        }
    }
    return 0;
}

static int composition_and_complex() {
    Context context;
    const auto zero = expr("0", context), one = expr("1", context), two = expr("2", context);
    const Coefficients f{one, one, expr("1/2", context), expr("1/6", context)};
    const auto composed = take(compose_series(f, {zero, two}, 5, context));
    const char *expected[]{"1", "2", "2", "4/3", "0"};
    for (std::size_t i = 0; i < composed.size(); ++i) CHECK(equal(composed[i], expr(expected[i], context), context));

    // (1 + (x+x^2))^3 = 1+3x+6x^2+7x^3+6x^4+3x^5+x^6.
    const auto cubic = take(compose_series({one, expr("3", context), expr("3", context), one},
        {zero, one, one}, 7, context));
    const int cubic_expected[]{1, 3, 6, 7, 6, 3, 1};
    for (std::size_t i = 0; i < cubic.size(); ++i)
        CHECK(take(numeric_equal(cubic[i], take(integer(cubic_expected[i], context)), context)));
    const auto imaginary = expr("complex(0,1)", context);
    const auto product = take(multiply_series({one, imaginary}, {one, imaginary}, 3, context));
    CHECK(equal(product[0], one, context));
    CHECK(equal(product[1], expr("complex(0,2)", context), context));
    CHECK(equal(product[2], expr("-1", context), context));
    const auto complex_composition = take(compose_series({one, one, one}, {zero, imaginary}, 3, context));
    CHECK(equal(complex_composition[1], imaginary, context));
    Coefficients outer(12, zero), inner(10, zero);
    outer[1] = one;
    outer[2] = two;
    inner[1] = expr("3", context);
    inner[2] = expr("4", context);
    const auto prefix = take(compose_series(outer, inner, context));
    CHECK(prefix.size() == 10);
    const int terms[]{0, 3, 22, 48, 32};
    for (std::size_t i = 0; i < prefix.size(); ++i)
        CHECK(equal(prefix[i], take(integer(i < 5 ? terms[i] : 0, context)), context));
    // O(x^4) in g first affects g^2 at degree 6, not degree 4.
    const auto square = take(compose_series({zero, zero, one, zero}, {zero, zero, one, two}, context));
    CHECK(square.size() == 6 && equal(square[4], one, context) && equal(square[5], expr("4", context), context));
    const auto short_outer = take(compose_series({one, one}, {zero, zero, one, two, one}, context));
    CHECK(short_outer.size() == 4 && equal(short_outer[3], two, context));
    CHECK(take(compose_series({one, zero, zero}, {zero, zero}, context)).size() == 6);
    const auto known = take(multiply_series({zero, zero, one, two}, {zero, two, one, one}, context));
    CHECK(known.size() == 5 && equal(known[3], two, context) && equal(known[4], expr("5", context), context));
    CHECK(take(multiply_series({zero, zero}, {zero, one}, context)).size() == 3);
    CHECK(equal(complex_composition[2], expr("-1", context), context));
    const auto a = expr("a", context), b = expr("b", context);
    const auto symbolic = take(multiply_series({a, one}, {b, one}, 3, context));
    CHECK(equal(symbolic[0], expr("a*b", context), context));
    CHECK(equal(symbolic[1], expr("a+b", context), context));
    CHECK(equal(symbolic[2], one, context));
    CHECK(take(add_series({}, {}, context)).empty());
    const auto empty = take(compose_series({}, {}, 4, context));
    for (const auto &value : empty) CHECK(equal(value, zero, context));
    const auto constant = take(compose_series(f, {}, 4, context));
    CHECK(equal(constant[0], one, context));
    for (std::size_t i = 1; i < constant.size(); ++i) CHECK(equal(constant[i], zero, context));
    return 0;
}

static int stored_precision() {
    Context context;
    const auto a = take(approximate(expr("1.2345", context), 3, context));
    const auto b = take(import_binary64(0.1, context));
    const auto two = expr("2", context);
    const auto product = take(multiply_series({a, b}, {two}, 2, context));
    const auto first = take(multiply(a, two, context)), second = take(multiply(b, two, context));
    CHECK(same_structure(product[0], first));
    CHECK(same_structure(product[1], second));
    CHECK(product[0].precision() == 3 && product[1].precision() == b.precision());
    CHECK(same_structure(take(add_series({}, {b}, context))[0], b));
    const auto zero = take(import_binary64(-0.0, context));
    const auto composition = take(compose_series({a, b}, {zero, two}, 2, context));
    CHECK(composition[0].precision() > 0 && composition[1].precision() == b.precision());
    CHECK(take(numeric_equal(composition[1], second, context)));
    return 0;
}

static int contracts() {
    Context setup;
    const auto one = expr("1", setup), zero = expr("0", setup);
    Context context;
    const auto bad_order = multiply_series({one}, {one}, 0, context);
    CHECK(!bad_order && bad_order.error().code == ErrorCode::InvalidArgument);
    const auto bad_composition = compose_series({one}, {one}, 2, context);
    CHECK(!bad_composition && bad_composition.error().code == ErrorCode::Domain);
    const auto unknown_constant = compose_series({one}, {expr("a", setup)}, 2, context);
    CHECK(!unknown_constant && unknown_constant.error().code == ErrorCode::Domain);
    auto moved = one;
    const auto retained = std::move(moved);
    (void)retained;
    const auto invalid = add_series({moved}, {}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    const auto aggregate = add_series({take(vector({one}, setup))}, {}, context);
    CHECK(!aggregate && aggregate.error().code == ErrorCode::InvalidArgument);
    Budget budget;
    budget.max_output_nodes = 3;
    Context small(budget);
    const auto repeated = add_series({one, one, one, one}, {}, small);
    CHECK(!repeated && repeated.error().code == ErrorCode::ResourceLimit);
    Context huge;
    const auto overflow = multiply_series({one}, {one}, std::numeric_limits<std::size_t>::max(), huge);
    CHECK(!overflow && overflow.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    CHECK(add_series({}, {}, cancelled).error().code == ErrorCode::Cancelled);
    CHECK(multiply_series({one}, {one}, 1, cancelled).error().code == ErrorCode::Cancelled);
    CHECK(compose_series({one}, {zero, one}, 2, cancelled).error().code == ErrorCode::Cancelled);
    return 0;
}

int main() {
    try {
        CHECK(cauchy_properties() == 0);
        CHECK(composition_and_complex() == 0);
        CHECK(stored_precision() == 0);
        CHECK(contracts() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
