#include <lmcas/modular.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <thread>
#include <type_traits>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
using algebra::Residue;

static_assert(!std::is_default_constructible_v<Residue>);
static_assert(!std::is_constructible_v<Residue, Expression, Expression>);
static_assert(std::is_nothrow_copy_constructible_v<Residue>);
static_assert(std::is_nothrow_move_constructible_v<Residue>);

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

Expression number(std::int64_t n, Context &context) {
    return value(integer(n, context));
}

Residue residue(std::int64_t n, std::int64_t m, Context &context) {
    return value(algebra::residue(number(n, context), number(m, context), context));
}

bool equals(const Expression &actual, const char *expected, Context &context) {
    return actual.precision() == 0 && value(numeric_equal(actual, value(parse(expected, context)), context));
}

bool canonical(const Residue &actual, Context &context) {
    return actual.value().precision() == 0 && actual.modulus().precision() == 0 &&
        value(numeric_compare(actual.value(), number(0, context), context)) >= 0 &&
        value(numeric_compare(actual.value(), actual.modulus(), context)) < 0;
}

bool arithmetic() {
    Context context;
    const auto a = residue(-20, 17, context), b = residue(9, 17, context);
    CHECK(equals(a.value(), "14", context));
    CHECK(equals(value(algebra::add(a, b, context)).value(), "6", context));
    CHECK(equals(value(algebra::subtract(a, b, context)).value(), "5", context));
    CHECK(equals(value(algebra::subtract(b, a, context)).value(), "12", context));
    CHECK(equals(value(algebra::multiply(a, b, context)).value(), "7", context));
    CHECK(equals(value(algebra::divide(a, b, context)).value(), "11", context));
    CHECK(equals(value(algebra::negate(a, context)).value(), "3", context));
    CHECK(equals(value(algebra::inverse(a, context)).value(), "11", context));
    CHECK(equals(value(algebra::power(a, number(-3, context), context)).value(), "5", context));
    CHECK(equals(value(algebra::power(a, number(0, context), context)).value(), "1", context));
    CHECK(equals(value(algebra::power(residue(0, 17, context), number(5, context), context)).value(), "0", context));
    CHECK(equals(value(algebra::power(residue(2, 5, context),
        number(std::numeric_limits<std::int64_t>::min(), context), context)).value(), "1", context));
    CHECK(equals(value(algebra::power(residue(2, 5, context),
        value(exact("-18446744073709551616", context)), context)).value(), "1", context));
    const auto minimum = value(algebra::residue(number(std::numeric_limits<std::int64_t>::min(), context),
                                               number(17, context), context));
    CHECK(equals(minimum.value(), "8", context));
    CHECK(algebra::same_structure(a, residue(31, 17, context)));
    CHECK(!algebra::same_structure(a, residue(14, 19, context)));
    CHECK(value(algebra::compare(a, b, context)) > 0);
    CHECK(value(algebra::compare(a, residue(14, 17, context), context)) == 0);
    CHECK(value(algebra::compare(a, residue(0, 19, context), context)) < 0);
    CHECK(value(algebra::compare(residue(0, 19, context), a, context)) > 0);

    for (int i = -12; i <= 12; ++i) {
        const auto x = residue(i, 11, context);
        CHECK(canonical(x, context));
        CHECK(equals(value(algebra::add(x, value(algebra::negate(x, context)), context)).value(), "0", context));
        CHECK(algebra::same_structure(value(algebra::subtract(value(algebra::add(x, residue(7, 11, context), context)),
                                                             residue(7, 11, context), context)), x));
        if (i % 11 != 0)
            CHECK(equals(value(algebra::multiply(x, value(algebra::inverse(x, context)), context)).value(), "1", context));
    }
    const auto trivial = residue(-19, 1, context);
    CHECK(equals(trivial.value(), "0", context));
    CHECK(equals(value(algebra::multiply(trivial, trivial, context)).value(), "0", context));
    CHECK(equals(value(algebra::negate(trivial, context)).value(), "0", context));
    CHECK(fails(algebra::inverse(trivial, context), ErrorCode::Domain));
    CHECK(fails(algebra::power(trivial, number(0, context), context), ErrorCode::Domain));
    CHECK(fails(algebra::power(residue(0, 17, context), number(0, context), context), ErrorCode::Domain));
    CHECK(fails(algebra::power(residue(0, 17, context), number(-1, context), context), ErrorCode::Domain));
    CHECK(fails(algebra::inverse(residue(6, 15, context), context), ErrorCode::Domain));
    CHECK(fails(algebra::divide(residue(3, 15, context), residue(6, 15, context), context), ErrorCode::Domain));
    const auto other = residue(1, 19, context);
    CHECK(fails(algebra::add(a, other, context), ErrorCode::Domain));
    CHECK(fails(algebra::subtract(a, other, context), ErrorCode::Domain));
    CHECK(fails(algebra::multiply(a, other, context), ErrorCode::Domain));
    CHECK(fails(algebra::divide(a, other, context), ErrorCode::Domain));
    return true;
}

bool large_arithmetic() {
    Context context;
    const auto modulus = value(exact("340282366920938463463374607431768211457", context));
    const auto a = value(algebra::residue(number(-1, context), modulus, context));
    const auto b = value(algebra::residue(number(-2, context), modulus, context));
    CHECK(equals(a.value(), "340282366920938463463374607431768211456", context));
    CHECK(equals(value(algebra::multiply(a, b, context)).value(), "2", context));
    CHECK(equals(value(algebra::add(a, b, context)).value(), "340282366920938463463374607431768211454", context));
    CHECK(equals(value(algebra::subtract(b, a, context)).value(), "340282366920938463463374607431768211456", context));
    CHECK(equals(value(algebra::inverse(a, context)).value(), "340282366920938463463374607431768211456", context));
    CHECK(equals(value(algebra::power(a, value(exact("18446744073709551616", context)), context)).value(), "1", context));
    CHECK(canonical(value(algebra::multiply(a, b, context)), context));
    return true;
}

bool bezout() {
    Context context;
    for (const auto a : {0, -30, 30, -81}) {
        for (const auto b : {0, -18, 18, 55}) {
            const auto left = number(a, context), right = number(b, context);
            const auto result = value(algebra::extended_gcd(left, right, context));
            CHECK(value(numeric_equal(result.gcd, number(std::gcd(a, b), context), context)));
            const auto identity = value(add(value(multiply(left, result.left, context)),
                                             value(multiply(right, result.right, context)), context));
            CHECK(value(numeric_equal(identity, result.gcd, context)));
        }
    }
    const auto both_zero = value(algebra::extended_gcd(number(0, context), number(0, context), context));
    CHECK(equals(both_zero.gcd, "0", context));
    CHECK(equals(both_zero.left, "1", context));
    CHECK(equals(both_zero.right, "0", context));
    const auto minimum = number(std::numeric_limits<std::int64_t>::min(), context);
    const auto large = value(exact("18446744073709551616", context));
    const auto result = value(algebra::extended_gcd(minimum, large, context));
    CHECK(equals(result.gcd, "9223372036854775808", context));
    CHECK(equals(value(add(value(multiply(minimum, result.left, context)),
                           value(multiply(large, result.right, context)), context)), "9223372036854775808", context));
    const auto huge = value(exact("340282366920938463463374607431768211457", context));
    const auto adjacent = value(subtract(huge, number(1, context), context));
    const auto coprime = value(algebra::extended_gcd(huge, adjacent, context));
    CHECK(equals(coprime.gcd, "1", context));
    CHECK(equals(value(add(value(multiply(huge, coprime.left, context)),
                           value(multiply(adjacent, coprime.right, context)), context)), "1", context));
    return true;
}

bool chinese_remainders() {
    Context context;
    const std::vector<Residue> inputs{residue(-1, 3, context), residue(3, 5, context), residue(2, 7, context)};
    const auto result = value(algebra::crt(inputs, context));
    CHECK(equals(result.value(), "23", context));
    CHECK(equals(result.modulus(), "105", context));
    for (const auto &input : inputs)
        CHECK(algebra::same_structure(value(algebra::residue(result.value(), input.modulus(), context)), input));
    CHECK(algebra::same_structure(value(algebra::crt({inputs[0]}, context)), inputs[0]));
    CHECK(algebra::same_structure(value(algebra::crt(residue(0, 1, context), inputs[0], context)), inputs[0]));
    CHECK(algebra::same_structure(value(algebra::crt(inputs[0], residue(0, 1, context), context)), inputs[0]));
    CHECK(equals(value(algebra::crt(residue(0, 1, context), residue(0, 1, context), context)).value(), "0", context));
    CHECK(fails(algebra::crt({}, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::crt(residue(1, 6, context), residue(1, 9, context), context), ErrorCode::Domain));
    CHECK(fails(algebra::crt({residue(1, 3, context), residue(1, 5, context), residue(1, 6, context)}, context),
                ErrorCode::Domain));
    const auto m = value(exact("18446744073709551616", context));
    const auto n = value(add(m, number(1, context), context));
    const auto left = value(algebra::residue(number(-1, context), m, context));
    const auto right = value(algebra::residue(number(-1, context), n, context));
    const auto wide = value(algebra::crt(left, right, context));
    CHECK(equals(wide.modulus(), "340282366920938463481821351505477763072", context));
    CHECK(equals(wide.value(), "340282366920938463481821351505477763071", context));
    CHECK(algebra::same_structure(value(algebra::residue(wide.value(), m, context)), left));
    CHECK(algebra::same_structure(value(algebra::residue(wide.value(), n, context)), right));
    CHECK(canonical(wide, context));
    return true;
}

bool reconstruction() {
    Context context;
    const auto modulus = value(exact("2305843009213693951", context));
    const auto bound = number(1073741823, context);
    // The actual reconstructed boundary fraction, not just a computed bound.
    const auto positive = value(algebra::reconstruct_rational(value(algebra::residue(bound, modulus, context)), context));
    CHECK(positive && equals(*positive, "1073741823", context));
    const auto negative = value(algebra::reconstruct_rational(
        value(algebra::residue(value(negate(bound, context)), modulus, context)), context));
    CHECK(negative && equals(*negative, "-1073741823", context));
    const auto one = value(algebra::residue(number(1, context), modulus, context));
    const auto denominator = value(algebra::residue(bound, modulus, context));
    const auto encoded = value(algebra::divide(one, denominator, context));
    const auto reciprocal = value(algebra::reconstruct_rational(encoded, context));
    CHECK(reciprocal && equals(*reciprocal, "1/1073741823", context));
    CHECK(equals(value(multiply(*reciprocal, bound, context)), "1", context));
    CHECK(equals(value(numbers::divmod(value(subtract(value(multiply(encoded.value(), bound, context)),
                                                      number(1, context), context)), modulus, context)).remainder, "0", context));
    const auto outside = value(algebra::reconstruct_rational(
        value(algebra::residue(number(1073741824, context), modulus, context)), context));
    CHECK(!outside);
    const auto huge = value(exact("340282366920938463463374607431768211457", context));
    const auto n = value(algebra::residue(number(-123, context), huge, context));
    const auto d = value(algebra::residue(number(97, context), huge, context));
    const auto wide = value(algebra::reconstruct_rational(value(algebra::divide(n, d, context)), context));
    CHECK(wide && equals(*wide, "-123/97", context));
    CHECK(!value(algebra::reconstruct_rational(residue(0, 1, context), context)));
    CHECK(!value(algebra::reconstruct_rational(residue(1, 2, context), context)));
    CHECK(!value(algebra::reconstruct_rational(residue(2, 8, context), context)));
    const auto endpoint = value(algebra::reconstruct_rational(residue(5, 9, context), context));
    CHECK(endpoint && equals(*endpoint, "1/2", context));
    const auto zero = value(algebra::reconstruct_rational(residue(0, 17, context), context));
    CHECK(zero && equals(*zero, "0", context));
    return true;
}

bool reconstruction_window() {
    // Independent machine-integer enumeration checks absence, both inclusive
    // endpoints, coprimality, congruence and uniqueness for odd/even moduli.
    for (int m = 1; m <= 80; ++m) {
        Context context;
        int bound = 0;
        while (2 * (bound + 1) * (bound + 1) < m) ++bound;
        for (int x = 0; x < m; ++x) {
            int count = 0, numerator = 0, denominator = 1;
            for (int d = 1; d <= bound; ++d) {
                for (int n = -bound; n <= bound; ++n) {
                    if (std::gcd(n, d) != 1 || std::gcd(d, m) != 1 || (x * d - n) % m != 0) continue;
                    ++count;
                    numerator = n;
                    denominator = d;
                }
            }
            CHECK(count <= 1);
            const auto actual = value(algebra::reconstruct_rational(residue(x, m, context), context));
            CHECK(actual.has_value() == (count == 1));
            if (actual) {
                const auto expected = value(rational(number(numerator, context), number(denominator, context), context));
                CHECK(actual->precision() == 0);
                CHECK(value(numeric_equal(*actual, expected, context)));
                CHECK(value(numeric_equal(value(multiply(*actual, number(denominator, context), context)),
                                          number(numerator, context), context)));
            }
        }
    }
    return true;
}

bool primes() {
    Context context;
    CHECK(value(algebra::next_prime(0, context)) == 2);
    CHECK(value(algebra::next_prime(1, context)) == 2);
    CHECK(value(algebra::next_prime(2, context)) == 3);
    CHECK(value(algebra::next_prime(3, context)) == 5);
    CHECK(value(algebra::next_prime(20, context)) == 23);
    constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
    constexpr std::uint64_t last_prime = UINT64_C(18446744073709551557);
    CHECK(value(algebra::next_prime(last_prime - 1, context)) == last_prime);
    CHECK(!value(algebra::next_prime(last_prime, context)));
    CHECK(!value(algebra::next_prime(maximum - 1, context)));
    CHECK(!value(algebra::next_prime(maximum, context)));
    CHECK(!value(algebra::is_good_prime(0, {}, context)));
    CHECK(!value(algebra::is_good_prime(1, {}, context)));
    CHECK(!value(algebra::is_good_prime(9, {number(2, context)}, context)));
    CHECK(!value(algebra::is_good_prime(341, {}, context)));
    CHECK(value(algebra::is_good_prime(7, {number(-30, context)}, context)));
    CHECK(!value(algebra::is_good_prime(5, {number(-30, context)}, context)));
    CHECK(!value(algebra::is_good_prime(7, {number(0, context)}, context)));
    const auto large = value(exact("18446744073709551616", context));
    const auto divisible = value(multiply(large, number(-7, context), context));
    CHECK(!value(algebra::is_good_prime(7, {divisible}, context)));
    CHECK(value(algebra::is_good_prime(7, {value(add(divisible, number(1, context), context))}, context)));
    const auto list = value(algebra::good_primes(4, {number(-30, context), large}, 0, context));
    CHECK(list.size() == 4);
    CHECK(equals(list[0], "7", context));
    CHECK(equals(list[1], "11", context));
    CHECK(equals(list[2], "13", context));
    CHECK(equals(list[3], "17", context));
    for (std::size_t i = 0; i < list.size(); ++i) {
        CHECK(value(numbers::is_prime(list[i], context)).verdict() == semantics::Verdict::Proven);
        CHECK(!value(numbers::divmod(number(-30, context), list[i], context)).remainder.number_properties()->zero);
        CHECK(!value(numbers::divmod(large, list[i], context)).remainder.number_properties()->zero);
        if (i != 0) CHECK(value(numeric_compare(list[i - 1], list[i], context)) < 0);
    }
    const auto high = value(algebra::good_primes(1, {}, last_prime - 1, context));
    CHECK(high.size() == 1 && equals(high[0], "18446744073709551557", context));
    CHECK(value(algebra::good_primes(0, {number(0, context)}, maximum, context)).empty());
    CHECK(fails(algebra::good_primes(1, {number(0, context)}, 0, context), ErrorCode::Domain));
    CHECK(fails(algebra::good_primes(1, {}, last_prime, context), ErrorCode::NumericalRange));
    return true;
}

bool input_contracts() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto approximate = value(algebra::residue(value(import_binary64(-20.0, context)),
                                                   value(import_binary64(17.0, context)), context));
    CHECK(equals(approximate.value(), "14", context));
    CHECK(equals(approximate.modulus(), "17", context));
    const auto real_complex = value(complex(value(import_binary64(20.0, context)),
                                            value(import_binary64(-0.0, context)), context));
    CHECK(equals(value(algebra::residue(real_complex, number(17, context), context)).value(), "3", context));
    CHECK(equals(value(algebra::power(residue(2, 5, context), value(import_binary64(-2.0, context)), context)).value(), "4", context));
    CHECK(value(algebra::is_good_prime(7, {value(import_binary64(30.0, context))}, context)));
    for (const auto &bad : {value(parse("3/2", context)), value(complex(one, one, context)),
                           value(infinity(InfinitySign::Positive, context)), value(import_binary64(1.5, context))}) {
        CHECK(fails(algebra::residue(bad, number(17, context), context), ErrorCode::Domain));
        CHECK(fails(algebra::residue(one, bad, context), ErrorCode::Domain));
        CHECK(fails(algebra::extended_gcd(one, bad, context), ErrorCode::Domain));
        CHECK(fails(algebra::power(approximate, bad, context), ErrorCode::Domain));
        CHECK(fails(algebra::is_good_prime(7, {bad}, context), ErrorCode::Domain));
    }
    CHECK(fails(algebra::residue(one, zero, context), ErrorCode::Domain));
    CHECK(fails(algebra::residue(one, number(-1, context), context), ErrorCode::Domain));
    CHECK(fails(algebra::residue(value(symbol("x", context)), one, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::residue(value(vector({one}, context)), one, context), ErrorCode::Domain));
    auto moved_expression = one;
    const auto retained_expression = std::move(moved_expression);
    CHECK(fails(algebra::residue(moved_expression, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::residue(one, moved_expression, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::extended_gcd(one, moved_expression, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::power(approximate, moved_expression, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::is_good_prime(4, {zero, moved_expression}, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::good_primes(1, {one, moved_expression}, 0, context), ErrorCode::InvalidArgument));
    CHECK(equals(retained_expression, "1", context));
    auto moved = approximate;
    const auto retained = std::move(moved);
    CHECK(fails(algebra::add(moved, retained, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::subtract(retained, moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::multiply(moved, retained, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::divide(retained, moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::negate(moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::inverse(moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::power(moved, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::compare(retained, moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::crt(moved, retained, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::crt({moved}, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebra::reconstruct_rational(moved, context), ErrorCode::InvalidArgument));
    CHECK(equals(retained.value(), "14", context));
    return true;
}

bool budgets() {
    Context source;
    const auto one = number(1, source), zero = number(0, source);
    const auto a = residue(2, 17, source);
    Budget budget;
    budget.max_steps = 0;
    Context no_work(budget);
    CHECK(fails(algebra::residue(one, one, no_work), ErrorCode::ResourceLimit));
    CHECK(fails(algebra::next_prime(0, no_work), ErrorCode::ResourceLimit));
    CHECK(fails(algebra::good_primes(0, {}, 0, no_work), ErrorCode::ResourceLimit));
    budget.max_steps = 10000000;
    budget.max_output_nodes = 1;
    Context no_pair(budget);
    CHECK(fails(algebra::residue(one, one, no_pair), ErrorCode::ResourceLimit));
    CHECK(fails(algebra::add(a, a, no_pair), ErrorCode::ResourceLimit));
    budget.max_output_nodes = 1000000;
    budget.max_integer_bits = 64;
    Context narrow(budget);
    const auto wide = value(exact("18446744073709551616", source));
    const auto first = value(algebra::residue(one, wide, source));
    const auto second = value(algebra::residue(one, value(add(wide, one, source)), source));
    CHECK(fails(algebra::crt(first, second, narrow), ErrorCode::ResourceLimit));
    budget.max_integer_bits = 1000000;
    budget.max_expansion_terms = 1;
    Context few_terms(budget);
    CHECK(fails(algebra::crt({a, a}, few_terms), ErrorCode::ResourceLimit));
    CHECK(fails(algebra::good_primes(2, {}, 0, few_terms), ErrorCode::ResourceLimit));
    CHECK(fails(algebra::is_good_prime(7, {one, one}, few_terms), ErrorCode::ResourceLimit));
    budget.max_expansion_terms = 100000;
    budget.max_steps = 10;
    Context search_budget(budget);
    CHECK(fails(algebra::next_prime(UINT64_C(18446744073709551557), search_budget), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(algebra::residue(one, one, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::add(a, a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::subtract(a, a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::multiply(a, a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::divide(a, a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::negate(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::inverse(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::power(a, zero, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::compare(a, a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::extended_gcd(zero, zero, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::crt({a}, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::reconstruct_rational(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::next_prime(0, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::is_good_prime(7, {}, cancelled), ErrorCode::Cancelled));
    CHECK(fails(algebra::good_primes(0, {}, 0, cancelled), ErrorCode::Cancelled));
    Context owner;
    bool wrong_thread = false;
    std::thread other([&] {
        wrong_thread = fails(algebra::inverse(a, owner), ErrorCode::WrongThread) &&
                       fails(algebra::next_prime(0, owner), ErrorCode::WrongThread);
    });
    other.join();
    CHECK(wrong_thread);
    return true;
}
} // namespace

int main() {
    return arithmetic() && large_arithmetic() && bezout() && chinese_remainders() &&
           reconstruction() && reconstruction_window() && primes() && input_contracts() && budgets() ? 0 : 1;
}
