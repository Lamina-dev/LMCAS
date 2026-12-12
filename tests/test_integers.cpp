#include <lmcas/numbers.hpp>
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
    return number.precision() == 0 && value(numeric_equal(number, value(exact(expected, context)), context));
}

bool word_boundaries() {
    Context context;
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto minimum = value(integer(std::numeric_limits<std::int64_t>::min(), context));
    const auto maximum = value(numbers::from_unsigned(std::numeric_limits<std::uint64_t>::max(), context));
    CHECK(equals(maximum, "18446744073709551615", context));
    CHECK(value(numbers::bit_length(maximum, context)) == 64);
    CHECK(value(numbers::bit_length(value(add(maximum, one, context)), context)) == 65);
    CHECK(value(numbers::bit_length(minimum, context)) == 64);
    CHECK(value(numbers::trailing_zeros(minimum, context)) == 63);
    CHECK(value(numbers::bit_length(zero, context)) == 0);
    CHECK(value(numbers::trailing_zeros(zero, context)) == 0);
    const auto division = value(numbers::divmod(minimum, value(integer(-1, context)), context));
    CHECK(equals(division.quotient, "9223372036854775808", context));
    CHECK(equals(division.remainder, "0", context));
    CHECK(equals(numbers::gcd(minimum, zero, context), "9223372036854775808", context));
    CHECK(equals(numbers::gcd(minimum, minimum, context), "9223372036854775808", context));
    CHECK(equals(numbers::lcm(minimum, value(integer(-2, context)), context), "9223372036854775808", context));
    CHECK(equals(numbers::integer_sqrt(maximum, context), "4294967295", context));
    CHECK(equals(numbers::shift_left(minimum, one, context), "-18446744073709551616", context));
    CHECK(equals(numbers::shift_right(minimum, value(integer(63, context)), context), "-1", context));
    CHECK(equals(numbers::shift_right(minimum, value(integer(64, context)), context), "0", context));
    CHECK(equals(numbers::from_unsigned(0, context), "0", context));
    return true;
}

bool integer_arithmetic() {
    Context context;
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    for (const auto a : {-7, 7}) {
        for (const auto b : {-3, 3}) {
            const auto result = value(numbers::divmod(value(integer(a, context)), value(integer(b, context)), context));
            CHECK(value(numeric_equal(result.quotient, value(integer(a / b, context)), context)));
            CHECK(value(numeric_equal(result.remainder, value(integer(a % b, context)), context)));
        }
    }
    const auto large = value(exact("340282366920938463463374607431768211457", context));
    const auto divisor = value(exact("18446744073709551616", context));
    const auto division = value(numbers::divmod(large, divisor, context));
    CHECK(value(numeric_equal(division.quotient, divisor, context)));
    CHECK(value(numeric_equal(division.remainder, one, context)));
    const auto reconstructed = value(add(value(multiply(division.quotient, divisor, context)), division.remainder, context));
    CHECK(value(numeric_equal(reconstructed, large, context)));
    const auto negative = value(numbers::divmod(value(negate(large, context)), divisor, context));
    CHECK(equals(negative.remainder, "-1", context));
    CHECK(equals(negative.quotient, "-18446744073709551616", context));
    CHECK(equals(numbers::integer_sqrt(large, context), "18446744073709551616", context));
    CHECK(equals(numbers::integer_sqrt(value(subtract(large, value(integer(2, context)), context)), context),
                 "18446744073709551615", context));
    CHECK(!value(numbers::is_perfect_square(large, context)));
    CHECK(value(numbers::is_perfect_square(value(subtract(large, one, context)), context)));
    CHECK(value(numbers::is_perfect_square(zero, context)));
    CHECK(!value(numbers::is_perfect_square(value(integer(-4, context)), context)));
    CHECK(equals(numbers::integer_sqrt(value(exact("2000000000000", context)), context), "1414213", context));
    CHECK(equals(numbers::gcd(zero, zero, context), "0", context));
    CHECK(equals(numbers::gcd(value(integer(-18, context)), value(integer(12, context)), context), "6", context));
    CHECK(equals(numbers::lcm(value(integer(-18, context)), value(integer(-12, context)), context), "36", context));
    CHECK(equals(numbers::lcm(large, zero, context), "0", context));
    const auto multiple = value(multiply(divisor, value(integer(15, context)), context));
    CHECK(value(numeric_equal(value(numbers::gcd(multiple, divisor, context)), divisor, context)));
    CHECK(value(numeric_equal(value(numbers::lcm(multiple, divisor, context)), multiple, context)));
    CHECK(fails(numbers::divmod(one, zero, context), ErrorCode::Domain));
    CHECK(fails(numbers::integer_sqrt(value(integer(-1, context)), context), ErrorCode::Domain));
    return true;
}

bool shifts() {
    Context context;
    const auto one = value(integer(1, context));
    const auto zero = value(integer(0, context));
    const auto large = value(exact("18446744073709551617", context));
    for (const auto shift : {1, 15, 16, 17, 63, 64, 65, 127}) {
        const auto count = value(integer(shift, context));
        const auto shifted = value(numbers::shift_left(large, count, context));
        CHECK(value(numeric_equal(value(numbers::shift_right(shifted, count, context)), large, context)));
        CHECK(value(numbers::bit_length(shifted, context)) == static_cast<std::size_t>(65 + shift));
        CHECK(value(numbers::trailing_zeros(shifted, context)) == static_cast<std::size_t>(shift));
        const auto negative = value(negate(shifted, context));
        CHECK(value(numbers::trailing_zeros(negative, context)) == static_cast<std::size_t>(shift));
        CHECK(value(numeric_equal(value(numbers::shift_right(negative, count, context)), value(negate(large, context)), context)));
    }
    CHECK(equals(numbers::shift_right(value(integer(-7, context)), one, context), "-3", context));
    CHECK(equals(numbers::shift_left(large, value(integer(64, context)), context),
                 "340282366920938463481821351505477763072", context));
    CHECK(equals(numbers::shift_right(large, value(integer(64, context)), context), "1", context));
    CHECK(equals(numbers::shift_right(large, value(integer(65, context)), context), "0", context));
    const auto huge = value(exact("18446744073709551616000000000000000000000", context));
    CHECK(equals(numbers::shift_right(large, huge, context), "0", context));
    CHECK(equals(numbers::shift_left(zero, huge, context), "0", context));
    CHECK(equals(numbers::shift_right(zero, huge, context), "0", context));
    CHECK(fails(numbers::shift_left(one, huge, context), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::shift_left(zero, value(integer(-1, context)), context), ErrorCode::Domain));
    CHECK(fails(numbers::shift_right(one, value(integer(-1, context)), context), ErrorCode::Domain));
    return true;
}

bool modular_arithmetic() {
    Context context;
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto three = value(integer(3, context));
    const auto five = value(integer(5, context));
    CHECK(equals(numbers::power_mod(value(integer(-2, context)), three, five, context), "2", context));
    CHECK(equals(numbers::power_mod(value(integer(-2, context)), two, five, context), "4", context));
    CHECK(equals(numbers::power_mod(value(integer(-5, context)), three, five, context), "0", context));
    CHECK(equals(numbers::power_mod(value(integer(-2, context)), three, value(integer(6, context)), context), "4", context));
    CHECK(equals(numbers::power_mod(two, zero, one, context), "0", context));
    CHECK(equals(numbers::power_mod(zero, three, five, context), "0", context));
    CHECK(equals(numbers::power_mod(two, zero, five, context), "1", context));
    const auto modulus = value(exact("18446744073709551617", context));
    const auto base = value(exact("-18446744073709551618", context));
    CHECK(equals(numbers::power_mod(base, three, modulus, context), "18446744073709551616", context));
    const auto exponent = value(exact("18446744073709551616", context));
    CHECK(equals(numbers::power_mod(three, exponent, value(integer(17, context)), context), "1", context));
    const auto max = value(numbers::from_unsigned(std::numeric_limits<std::uint64_t>::max(), context));
    const auto near_max = value(subtract(max, one, context));
    CHECK(equals(numbers::power_mod(near_max, two, max, context), "1", context));
    CHECK(value(numeric_equal(value(numbers::power_mod(near_max, three, max, context)), near_max, context)));
    const auto e1 = value(integer(71, context)), e2 = value(integer(93, context));
    const auto left = value(numbers::power_mod(base, value(add(e1, e2, context)), modulus, context));
    const auto right_product = value(multiply(value(numbers::power_mod(base, e1, modulus, context)),
                                             value(numbers::power_mod(base, e2, modulus, context)), context));
    const auto right = value(numbers::divmod(right_product, modulus, context)).remainder;
    CHECK(value(numeric_equal(left, right, context)));
    CHECK(fails(numbers::power_mod(zero, zero, five, context), ErrorCode::Domain));
    CHECK(fails(numbers::power_mod(zero, zero, one, context), ErrorCode::Domain));
    CHECK(fails(numbers::power_mod(two, value(integer(-1, context)), five, context), ErrorCode::Domain));
    CHECK(fails(numbers::power_mod(two, three, zero, context), ErrorCode::Domain));
    CHECK(fails(numbers::power_mod(two, three, value(integer(-5, context)), context), ErrorCode::Domain));
    return true;
}

bool combinatorics() {
    Context context;
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto hundred = value(integer(100, context));
    const auto fifty = value(integer(50, context));
    CHECK(equals(numbers::factorial(zero, context), "1", context));
    CHECK(equals(numbers::factorial(one, context), "1", context));
    CHECK(equals(numbers::factorial(value(integer(21, context)), context), "51090942171709440000", context));
    CHECK(equals(numbers::factorial(hundred, context),
        "93326215443944152681699238856266700490715968264381621468592963895217599993229915608941463976156518286253697920827223758251185210916864000000000000000000000000", context));
    CHECK(equals(numbers::combinations(hundred, fifty, context), "100891344545564193334812497256", context));
    CHECK(equals(numbers::permutations(value(integer(25, context)), value(integer(24, context)), context),
                 "15511210043330985984000000", context));
    CHECK(equals(numbers::multinomial(hundred, {fifty, fifty}, context), "100891344545564193334812497256", context));
    CHECK(equals(numbers::multinomial(value(integer(10, context)),
        {two, value(integer(3, context)), value(integer(5, context))}, context), "2520", context));
    CHECK(equals(numbers::multinomial(hundred, {}, context), "1", context));
    CHECK(equals(numbers::multinomial(zero, {zero, zero}, context), "1", context));
    const auto large = value(exact("18446744073709551616", context));
    CHECK(equals(numbers::combinations(large, two, context), "170141183460469231722463931679029329920", context));
    CHECK(equals(numbers::permutations(large, two, context), "340282366920938463444927863358058659840", context));
    CHECK(value(numeric_equal(value(numbers::combinations(large, one, context)), large, context)));
    CHECK(value(numeric_equal(value(numbers::combinations(large, value(subtract(large, one, context)), context)), large, context)));
    CHECK(equals(numbers::combinations(large, large, context), "1", context));
    CHECK(equals(numbers::permutations(large, zero, context), "1", context));
    CHECK(equals(numbers::combinations(one, large, context), "0", context));
    CHECK(equals(numbers::permutations(one, large, context), "0", context));
    CHECK(equals(numbers::combinations(zero, zero, context), "1", context));
    const auto negative = value(integer(-1, context));
    CHECK(fails(numbers::factorial(negative, context), ErrorCode::Domain));
    CHECK(fails(numbers::permutations(negative, zero, context), ErrorCode::Domain));
    CHECK(fails(numbers::combinations(one, negative, context), ErrorCode::Domain));
    CHECK(fails(numbers::multinomial(one, {negative, two}, context), ErrorCode::Domain));
    CHECK(fails(numbers::multinomial(two, {one}, context), ErrorCode::Domain));
    return true;
}

bool primality() {
    for (const char *prime : {"2", "3", "97", "2147483647", "18446744073709551557"}) {
        Context context;
        const auto proof = value(numbers::is_prime(value(exact(prime, context)), context));
        CHECK(proof.verdict() == semantics::Verdict::Proven);
    }
    for (const char *composite : {"-17", "0", "1", "4", "561", "341550071728321",
             "3825123056546413051", "18446744073709551615", "18446744073709551616",
             "18446744073709551617", "55340232221128654851"}) {
        Context context;
        CHECK(value(numbers::is_prime(value(exact(composite, context)), context)).verdict() == semantics::Verdict::Disproven);
    }
    Context context;
    const auto mersenne = value(exact("170141183460469231731687303715884105727", context));
    CHECK(value(numbers::is_prime(mersenne, context)).verdict() == semantics::Verdict::Undetermined);
    return true;
}

bool input_contracts() {
    Context context;
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto three = value(integer(3, context));
    const auto approximate = value(import_binary64(-7.0, context));
    const auto divided = value(numbers::divmod(approximate, three, context));
    CHECK(equals(divided.quotient, "-2", context));
    CHECK(equals(divided.remainder, "-1", context));
    CHECK(equals(numbers::integer_sqrt(value(import_binary64(1e20, context)), context), "10000000000", context));
    CHECK(equals(numbers::factorial(value(import_binary64(5.0, context)), context), "120", context));
    const auto real_complex = value(complex(value(import_binary64(12.0, context)), value(import_binary64(-0.0, context)), context));
    CHECK(equals(numbers::gcd(real_complex, value(integer(18, context)), context), "6", context));
    const auto negative_zero = value(import_binary64(-0.0, context));
    CHECK(equals(numbers::integer_sqrt(negative_zero, context), "0", context));
    CHECK(equals(numbers::shift_left(three, negative_zero, context), "3", context));
    const auto fraction = value(rational(one, value(integer(2, context)), context));
    const auto nonreal = value(complex(one, one, context));
    const auto infinite = value(infinity(InfinitySign::Positive, context));
    for (const auto &bad : {fraction, nonreal, infinite, value(import_binary64(1.5, context))}) {
        CHECK(fails(numbers::factorial(bad, context), ErrorCode::Domain));
        CHECK(fails(numbers::divmod(bad, one, context), ErrorCode::Domain));
        CHECK(fails(numbers::bit_length(bad, context), ErrorCode::Domain));
        CHECK(fails(numbers::is_prime(bad, context), ErrorCode::Domain));
    }
    CHECK(fails(numbers::gcd(value(symbol("n", context)), one, context), ErrorCode::InvalidArgument));
    CHECK(fails(numbers::gcd(value(vector({one}, context)), one, context), ErrorCode::Domain));
    auto moved = zero;
    const auto retained = std::move(moved);
    CHECK(fails(numbers::factorial(moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(numbers::divmod(one, moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(numbers::power_mod(one, one, moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(numbers::shift_right(one, moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(numbers::multinomial(one, {moved}, context), ErrorCode::InvalidArgument));
    CHECK(equals(numbers::factorial(retained, context), "1", context));
    return true;
}

bool budgets() {
    Context source;
    const auto zero = value(integer(0, source));
    const auto one = value(integer(1, source));
    const auto two = value(integer(2, source));
    const auto hundred = value(integer(100, source));
    const auto huge = value(exact("18446744073709551616000000000000000000000", source));
    Budget budget;
    budget.max_integer_bits = 1;
    Context tiny(budget);
    CHECK(value(numeric_equal(value(numbers::gcd(huge, one, tiny)), one, source)));
    CHECK(value(numeric_equal(value(numbers::shift_right(huge, huge, tiny)), zero, source)));
    CHECK(value(numeric_equal(value(numbers::lcm(huge, zero, tiny)), zero, source)));
    CHECK(value(numeric_equal(value(numbers::power_mod(one, huge, huge, tiny)), one, source)));
    CHECK(value(numeric_equal(value(numbers::combinations(huge, huge, tiny)), one, source)));
    CHECK(value(numeric_equal(value(numbers::permutations(huge, zero, tiny)), one, source)));
    CHECK(value(numeric_equal(value(numbers::multinomial(huge, {zero, huge, zero}, tiny)), one, source)));
    CHECK(fails(numbers::shift_left(one, hundred, tiny), ErrorCode::ResourceLimit));
    CHECK(fails(numbers::from_unsigned(std::numeric_limits<std::uint64_t>::max(), tiny), ErrorCode::ResourceLimit));
    budget.max_integer_bits = 97;
    Context binomial(budget);
    CHECK(equals(numbers::combinations(hundred, value(integer(50, source)), binomial),
                 "100891344545564193334812497256", binomial));
    budget.max_integer_bits = 32;
    Context small_result(budget);
    CHECK(fails(numbers::factorial(value(integer(21, source)), small_result), ErrorCode::ResourceLimit));
    budget.max_integer_bits = 1000000;
    budget.max_expansion_terms = 2;
    Context iterations(budget);
    CHECK(fails(numbers::combinations(hundred, value(integer(50, source)), iterations), ErrorCode::ResourceLimit));
    budget.max_expansion_terms = 100000;
    budget.max_steps = 100;
    Context limited_work(budget);
    CHECK(fails(numbers::factorial(hundred, limited_work), ErrorCode::ResourceLimit));
    CHECK(limited_work.steps_used() > 1);
    const auto wide = value(exact("1e400", source));
    const auto negative_wide = value(negate(wide, source));
    Context inspection(budget);
    CHECK(value(numbers::bit_length(wide, inspection)) == 1329);
    CHECK(value(numbers::bit_length(negative_wide, inspection)) == 1329);
    budget.max_steps = 0;
    Context no_work(budget);
    CHECK(fails(numbers::is_prime(two, no_work), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(numbers::factorial(zero, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::power_mod(one, zero, one, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::from_unsigned(0, cancelled), ErrorCode::Cancelled));
    Context owner;
    bool wrong_thread = false;
    std::thread other([&] { wrong_thread = fails(numbers::gcd(one, one, owner), ErrorCode::WrongThread); });
    other.join();
    CHECK(wrong_thread);
    NumericalPolicy invalid;
    invalid.precision = 0;
    Context invalid_context({}, invalid);
    CHECK(fails(numbers::bit_length(one, invalid_context), ErrorCode::InvalidArgument));
    return true;
}
} // namespace

int main() {
    return word_boundaries() && integer_arithmetic() && shifts() && modular_arithmetic() &&
           combinatorics() && primality() && input_contracts() && budgets() ? 0 : 1;
}
