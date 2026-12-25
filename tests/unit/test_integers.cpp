#include <lmcas/numbers.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <array>
#include <limits>
#include <thread>
#include <utility>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using test::fails;
using test::value;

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

bool exact_powers() {
    Context context;
    const auto one = value(integer(1, context)), two = value(integer(2, context));
    const auto large = value(exact("18446744073709551617", context));
    const auto cube = value(power(large, value(integer(3, context)), context));
    const auto square = value(multiply(large, large, context));
    CHECK(value(numeric_equal(cube, value(multiply(large, square, context)), context)));
    CHECK(value(numeric_equal(value(numbers::integer_sqrt(square, context)), large, context)));
    CHECK(value(numbers::is_perfect_square(square, context)));
    CHECK(!value(numbers::is_perfect_square(value(add(square, one, context)), context)));
    const auto ratio = value(exact("-0.0002400E+3", context));
    const auto inverse_cube = value(power(ratio, value(integer(-3, context)), context));
    const auto parts = value(numbers::rational_parts(inverse_cube, context));
    CHECK(equals(parts.numerator, "-15625", context) && equals(parts.denominator, "216", context));
    const auto record = value(encode(inverse_cube, context));
    CHECK(value(numeric_equal(value(decode(record, context)), inverse_cube, context)));
    const auto negative = value(negate(one, context));
    CHECK(equals(power(negative, large, context), "-1", context));
    CHECK(equals(power(negative, value(add(large, one, context)), context), "1", context));
    CHECK(fails(power(two, large, context), ErrorCode::ResourceLimit));
    const auto count = value(integer(128, context));
    Budget budget;
    budget.max_integer_bits = 128;
    Context limited(budget);
    CHECK(fails(power(two, count, limited), ErrorCode::ResourceLimit));
    budget.max_integer_bits = 129;
    Context boundary(budget);
    CHECK(equals(power(two, count, boundary), "340282366920938463463374607431768211456", context));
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

bool finite_arithmetic() {
    Context context;
    const auto info = value(numbers::small_divisors(180, context));
    CHECK(info.count == 18 && info.powers.size() == 3);
    CHECK(info.powers[0].prime == 2 && info.powers[0].exponent == 2);
    CHECK(info.powers[1].prime == 3 && info.powers[1].exponent == 2);
    CHECK(info.powers[2].prime == 5 && info.powers[2].exponent == 1);
    CHECK(value(numbers::small_divisors(1, context)).count == 1);
    const auto large = value(numbers::small_divisors(2 * 2305843009213693951ULL, context));
    CHECK(large.count == 4 && large.powers.size() == 2 && large.powers[1].prime == 2305843009213693951ULL);
    CHECK(fails(numbers::small_divisors(0, context), ErrorCode::Domain));
    CHECK(value(numbers::radix_trailing_zeros(value(integer(-432, context)), 12, context)) == 2);
    CHECK(fails(numbers::radix_trailing_zeros(value(integer(0, context)), 10, context), ErrorCode::Domain));
    return true;
}

bool integer_lines() {
    Context context;
    auto n = [&](int i) { return value(integer(i, context)); };
    CHECK(!value(numbers::integer_line({{n(6), n(-4), n(3)}}, {}, context)));
    const auto line = test::decided(numbers::integer_line({
        {n(1), n(-4), n(0), n(1)}, {n(1), n(0), n(-6), n(3)}},
        {{n(-4), n(22)}, {}, {}}, context));
    CHECK(line.parameter.lower && line.parameter.upper);
    CHECK(equals(*line.parameter.lower, "0", context) && equals(*line.parameter.upper, "2", context));
    CHECK((equals(line.origin[0], "-3", context) && equals(line.direction[0], "12", context)) ||
          (equals(line.origin[0], "21", context) && equals(line.direction[0], "-12", context)));
    const auto fixed = test::decided(numbers::integer_line({{n(0), n(2), n(8)}, {n(1), n(0), n(3)}}, {}, context));
    CHECK(equals(fixed.origin[0], "3", context) && equals(fixed.origin[1], "4", context));
    CHECK(!value(numbers::integer_line({{n(0), n(2), n(8)}}, {{}, {n(5), {}}}, context)));

    const auto x = value(symbol("x", context)), k = value(symbol("k", context));
    auto equal = [&](Expression lhs, int rhs) {
        return value(relations::relation(RelationOp::Equal, lhs, n(rhs), context));
    };
    const auto even = equal(value(remainder(x, n(2), context)), 0);
    const auto floor = equal(value(parse("floor(x/5)", context)), -1);
    const auto family = value(numbers::integer_line({floor, even}, {x}, {k}, {}, context));
    auto point = [&](int t) {
        auto entry = value(family.expression().child(0));
        return value(semantics::normalize(value(substitute(entry, value(rule(k, n(t), context)), context)), context));
    };
    const auto first = point(0), last = point(1);
    CHECK((equals(first, "-4", context) && equals(last, "-2", context)) ||
          (equals(first, "-2", context) && equals(last, "-4", context)));
    for (const auto &bad : {n(-1), n(2), value(rational(n(1), n(2), context))})
        CHECK(fails(semantics::specialize_conditions(family.conditions(), value(rule(k, bad, context)), context),
            ErrorCode::Domain));
    const auto negative = equal(value(remainder(x, n(-4), context)), -1);
    const auto positive = value(relations::relation(RelationOp::Greater, x, n(0), context));
    CHECK(value(numbers::integer_line({negative, positive}, {x}, {k}, {}, context)).expression().child_count() == 0);
    CHECK(fails(numbers::integer_line({even}, {x}, {x}, {}, context), ErrorCode::InvalidArgument));
    return true;
}

bool integer_lattices() {
    Context context;
    auto n = [&](int i) { return value(integer(i, context)); };
    auto p = [&](const char *source) { return value(parse(source, context)); };
    const auto x = p("x"), y = p("y"), z = p("z"), s = p("s"), t = p("t");
    const auto row = value(relations::relation(RelationOp::Equal, p("6*x+10*y+15*z"), n(1), context));
    const auto family = value(numbers::integer_line({row}, {x, y, z}, {s, t}, {}, context));
    for (const auto &parameter : {s, t})
        CHECK(fails(semantics::specialize_conditions(family.conditions(),
            value(rule(parameter, p("1/2"), context)), context), ErrorCode::Domain));
    auto point = [&](int i, int j) {
        const std::vector<Rule> args{value(rule(s, n(i), context)), value(rule(t, n(j), context))};
        std::array<std::int64_t, 3> result{};
        for (std::size_t k = 0; k < result.size(); ++k) {
            auto coordinate = value(substitute(value(family.expression().child(k)), args, context));
            result[k] = test::decided(numbers::to_int64(coordinate, context));
        }
        return result;
    };
    const auto origin = point(0, 0);
    auto u = point(1, 0), v = point(0, 1);
    CHECK(6 * origin[0] + 10 * origin[1] + 15 * origin[2] == 1);
    for (std::size_t i = 0; i < 3; ++i) {
        u[i] -= origin[i];
        v[i] -= origin[i];
    }
    // A proper sublattice would have a nonprimitive cross product.
    const auto a = u[1] * v[2] - u[2] * v[1], b = u[2] * v[0] - u[0] * v[2], c = u[0] * v[1] - u[1] * v[0];
    CHECK((a == 6 && b == 10 && c == 15) || (a == -6 && b == -10 && c == -15));
    CHECK(fails(numbers::integer_line({row}, {x, y, z}, {s}, {}, context), ErrorCode::InvalidArgument));
    CHECK(fails(numbers::integer_line({row}, {x, y, z}, {s, s}, {}, context), ErrorCode::InvalidArgument));

    const auto invalid = test::decided(numbers::integer_system({p("2*x+4*y+6*z-1")}, {x, y, z}, {}, context));
    CHECK(invalid.components.empty() && invalid.values.empty());
    CHECK(!value(numbers::integer_system({p("x*y-1")}, {x, y}, {}, context)));
    const auto fixed = test::decided(numbers::integer_system({p("x/2-y"), p("3*y+9")}, {x, y}, {}, context));
    CHECK(fixed.values.size() == 1 && fixed.components.empty());
    CHECK(equals(fixed.values[0][0], "-6", context) && equals(fixed.values[0][1], "-3", context));

    const auto first = value(symbol("k1_local", context)), reserved = value(symbol("k2_local", context));
    const auto free = test::decided(numbers::integer_system({p("x-2*y"), p("2*x-4*y")}, {x, y, first},
        {{reserved, semantics::Property::Nonzero}}, context));
    CHECK(free.components.size() == 1 && free.parameters.size() == 2 && free.conditions.size() == 1);
    for (const auto &parameter : free.parameters)
        CHECK(!same_structure(parameter, first) && !same_structure(parameter, reserved));

    const auto system = test::decided(numbers::integer_system({
        p("x+(z+w+r-1)/2"), p("3*y+z+2*w+3*r-2"), p("2*x+3*y+2*z+3*w+4*r-3")},
        {x, y, z, p("w"), p("r")}, {}, context));
    CHECK(system.parameters.size() == 3 && system.components.size() == 1);
    CHECK(system.components.front().values.size() == 1);
    const auto &coordinates = system.components.front().values.front();
    CHECK(coordinates.size() == 5);
    std::array<std::array<std::int64_t, 3>, 4> projected{};
    for (int i = 0; i <= 3; ++i) {
        std::vector<Rule> args;
        for (int j = 0; j < 3; ++j)
            args.push_back(value(rule(system.parameters[j], n(i == j + 1), context)));
        auto at = [&](int k) {
            return test::decided(numbers::to_int64(value(substitute(coordinates[k], args, context)), context));
        };
        auto &q = projected[i];
        q = {at(2), at(3), at(4)};
        CHECK(2 * at(0) + q[0] + q[1] + q[2] == 1);
        CHECK(3 * at(1) + q[0] + 2 * q[1] + 3 * q[2] == 2);
        if (i) for (int j = 0; j < 3; ++j) q[j] -= projected[0][j];
    }
    // The two independent congruences on (z,w,r) give index 2*3 in Z^3.
    const auto &d = projected[1], &e = projected[2], &f = projected[3];
    const auto det = d[0] * (e[1] * f[2] - e[2] * f[1]) - d[1] * (e[0] * f[2] - e[2] * f[0])
        + d[2] * (e[0] * f[1] - e[1] * f[0]);
    CHECK(det == 6 || det == -6);
    const auto incompatible = test::decided(numbers::integer_system(
        {p("x+y+z"), p("x-y+z-1")}, {x, y, z}, {}, context));
    CHECK(incompatible.values.empty() && incompatible.components.empty());

    const auto positive = value(relations::relation(RelationOp::Greater, p("x+y"), n(0), context));
    const auto region = value(numbers::integer_line({positive}, {x, y}, {s, t}, {}, context));
    for (int i : {-1, 0, 1}) for (int j : {-1, 0, 1}) {
        const std::vector<Rule> args{value(rule(s, n(i), context)), value(rule(t, n(j), context))};
        const auto coords = value(substitute(region.expression(), args, context));
        const auto sum = value(add(value(coords.child(0)), value(coords.child(1)), context));
        auto guards = semantics::specialize_conditions(region.conditions(), args, context);
        if (test::decided(numbers::to_int64(sum, context)) > 0) CHECK(value(std::move(guards)).empty());
        else CHECK(fails(std::move(guards), ErrorCode::Domain));
    }
    return true;
}

bool boxed_events() {
    Context context;
    auto n = [&](int i) { return value(integer(i, context)); };
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto event = value(relations::relation(RelationOp::Equal, value(add(x, y, context)), n(2), context));
    const auto given = value(relations::relation(RelationOp::Less, x, y, context));
    const std::vector<IntegerRange> box{{x, n(0), n(2)}, {y, n(0), n(2)}};
    CHECK(equals(test::decided(numbers::count_integer_points(event, box, {}, context)), "3", context));
    CHECK(equals(test::decided(numbers::count_integer_points(event, box, {n(2), n(3)}, context)), "10", context));
    const auto probability = test::decided(numbers::conditional_probability(event, given, box, context));
    CHECK(value(numeric_equal(probability, value(rational(n(1), n(3), context)), context)));
    CHECK(!value(numbers::count_integer_points(event, {box[0]}, {}, context)));
    CHECK(fails(numbers::conditional_probability(event, given, {{x, n(2), n(2)}, box[1]}, context),
                ErrorCode::Domain));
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
    Context modular_work(budget);
    CHECK(fails(numbers::power_mod(two, huge, wide, modular_work), ErrorCode::ResourceLimit));
    Context root_work(budget);
    CHECK(fails(numbers::integer_sqrt(wide, root_work), ErrorCode::ResourceLimit));
    budget.max_steps = 0;
    Context no_work(budget);
    CHECK(fails(numbers::is_prime(two, no_work), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(numbers::factorial(zero, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::power_mod(one, zero, one, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::integer_sqrt(huge, cancelled), ErrorCode::Cancelled));
    CHECK(fails(numbers::shift_left(one, huge, cancelled), ErrorCode::Cancelled));
    CHECK(fails(power(two, hundred, cancelled), ErrorCode::Cancelled));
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

int unit_test_integers(int, char **) {
    return word_boundaries() && integer_arithmetic() && shifts() && modular_arithmetic() &&
           exact_powers() && combinatorics() && primality() && finite_arithmetic() && integer_lines() && integer_lattices() &&
           boxed_events() && input_contracts() && budgets() ? 0 : 1;
}
