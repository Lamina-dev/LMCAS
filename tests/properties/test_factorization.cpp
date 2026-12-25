#include <lmcas/factorization.hpp>
#include <lmcas/modular.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using namespace lmcas::algebra;
using test::expr;
using test::number;
using test::take;

static bool zero(const Expression &value) { return value.number_properties()->zero; }

// Coefficient division, rather than the factorizer's modular multiplication,
// independently verifies each congruence (including rational denominators).
static bool congruent(const Expression &a, const Expression &b, const Expression &x,
                      const Expression &modulus, Context &context) {
    const auto difference = take(subtract(a, b, context));
    const auto values = take(coefficients(difference, x, CoefficientDomain::Rational, context));
    if (!values) return false;
    for (const auto &value : values->coefficients) {
        const auto parts = take(numbers::rational_parts(value, context));
        if (!take(numeric_equal(take(numbers::gcd(parts.denominator, modulus, context)), number(1, context), context)))
            return false;
        if (!zero(take(numbers::divmod(parts.numerator, modulus, context)).remainder)) return false;
    }
    return true;
}
static bool equal(const Expression &a, const Expression &b, const Expression &x, Context &context) {
    const auto values = take(coefficients(take(subtract(a, b, context)), x, CoefficientDomain::Rational, context));
    return values && values->coefficients.empty();
}
static Expression product(const std::vector<Expression> &values, Context &context) {
    auto result = number(1, context);
    for (const auto &value : values) result = take(multiply(result, value, context));
    return result;
}
static bool pair_identities(const Expression &f, const HenselPair &pair, const Expression &x, Context &context) {
    const auto factors = take(multiply(pair.g, pair.h, context));
    const auto bezout = take(add(take(multiply(pair.s, pair.g, context)), take(multiply(pair.t, pair.h, context)), context));
    return congruent(f, factors, x, pair.modulus, context) &&
           congruent(bezout, number(1, context), x, pair.modulus, context);
}
static bool reconstructs(const Expression &f, const RecombinedFactorization &result,
                         const Expression &x, Context &context) {
    auto value = take(multiply(result.factorization.coefficient, result.remaining_cofactor, context));
    for (const auto &factor : result.factorization.factors)
        value = take(multiply(value, take(power(factor.expression,
            take(numbers::from_unsigned(factor.multiplicity, context)), context)), context));
    return equal(value, f, x, context);
}
static bool symmetric(const LiftedFactorization &lifted, const Expression &x, Context &context) {
    const auto negative_modulus = take(negate(lifted.modulus, context));
    for (const auto &factor : lifted.factors) {
        const auto values = take(coefficients(factor, x, CoefficientDomain::Integer, context));
        if (!values) return false;
        for (const auto &value : values->coefficients) {
            auto twice = take(add(value, value, context));
            if (take(numeric_compare(twice, negative_modulus, context)) < 0 ||
                take(numeric_compare(twice, lifted.modulus, context)) >= 0) return false;
        }
    }
    return true;
}

static int finite_fields() {
    struct Case { const char *polynomial; std::uint64_t prime; std::size_t count; };
    for (const auto &test : {
        Case{"x+1", 2, 1}, Case{"x^2+x+1", 2, 1}, Case{"x^2-1", 3, 2},
        Case{"x^3-x", 5, 3}, Case{"3/2*(x^2-1)", 5, 2},
        Case{"x^4-1", 5, 4},
        Case{"(x^2+1)*(x^2+x+2)", 3, 2},
        Case{"x*(x+1)*(x^2+x+1)*(x^3+x+1)*(x^3+x^2+1)", 2, 5}}) {
        Context context;
        const auto x = take(symbol("x", context));
        const auto f = expr(test.polynomial, context);
        const auto modulus = take(numbers::from_unsigned(test.prime, context));
        const auto result = take(berlekamp_factor(f, x, test.prime, context));
        CHECK(result && result->prime == test.prime);
        CHECK(result->factors.size() == test.count && result->nullspace_basis.size() == test.count);
        CHECK(congruent(take(multiply(result->unit, product(result->factors, context), context)), f, x, modulus, context));
        std::size_t previous_size = 0;
        const auto degree = take(coefficients(f, x, CoefficientDomain::Rational, context))->coefficients.size() - 1;
        for (const auto &basis : result->nullspace_basis) {
            const auto values = take(coefficients(basis, x, CoefficientDomain::Integer, context));
            CHECK(values && values->coefficients.size() <= degree);
            // Distinct leading coordinates prove independence of this echelon basis.
            CHECK(values->coefficients.size() > previous_size);
            previous_size = values->coefficients.size();
            const auto frobenius = take(subtract(take(power(basis, modulus, context)), basis, context));
            const auto divided = take(div_mod(frobenius, f, x, CoefficientDomain::Rational, context));
            CHECK(divided && congruent(divided->remainder, number(0, context), x, modulus, context));
        }
        for (const auto &factor : result->factors) {
            const auto values = take(coefficients(factor, x, CoefficientDomain::Integer, context))->coefficients;
            CHECK(take(numeric_equal(values.back(), number(1, context), context)));
            CHECK(values.size() >= 2 && values.size() <= 4);
            if (values.size() <= 2) continue;
            // A quadratic or cubic is irreducible precisely when it has no field root.
            for (std::uint64_t root = 0; root < test.prime; ++root) {
                auto value = number(0, context);
                for (auto i = values.size(); i != 0; --i)
                    value = take(add(take(multiply(value, take(numbers::from_unsigned(root, context)), context)), values[i - 1], context));
                CHECK(!zero(take(numbers::divmod(value, modulus, context)).remainder));
            }
        }
    }
    Context context;
    const auto x = take(symbol("x", context));
    for (const auto source : {"0", "7", "1/6"}) {
        auto f = expr(source, context);
        auto result = take(berlekamp_factor(f, x, std::nullopt, context));
        CHECK(result && result->factors.empty() && result->nullspace_basis.empty());
        CHECK(take(is_good_prime(result->prime, {}, context)));
        CHECK(congruent(result->unit, f, x, take(numbers::from_unsigned(result->prime, context)), context));
    }
    for (const auto source : {"x^2+5*x+4", "3*x^2+4*x+1", "(x^2-1)/6"}) {
        auto f = expr(source, context);
        auto rejected = berlekamp_factor(f, x, 3, context);
        CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
        auto selected = take(berlekamp_factor(f, x, std::nullopt, context));
        CHECK(selected && selected->prime != 3);
    }
    CHECK(!take(berlekamp_factor(expr("x+approximate(1,15)", context), x, 5, context)));
    auto repeated = berlekamp_factor(expr("(x+1)^2", context), x, std::nullopt, context);
    CHECK(!repeated && repeated.error().code == ErrorCode::Domain);
    for (const std::uint64_t p : {0ULL, 1ULL, 4ULL, 341ULL}) {
        auto bad = berlekamp_factor(x, x, p, context);
        CHECK(!bad && bad.error().code == ErrorCode::Domain);
    }
    const std::uint64_t large_prime = 18446744073709551557ULL;
    auto large = take(berlekamp_factor(expr("123456789012345678901234567890123456789*x+1", context),
                                      x, large_prime, context));
    CHECK(large && large->prime == large_prime && large->factors.size() == 1);
    CHECK(congruent(take(multiply(large->unit, large->factors[0], context)),
                    expr("123456789012345678901234567890123456789*x+1", context), x,
                    take(numbers::from_unsigned(large_prime, context)), context));
    return 0;
}

static int inseparable() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto f = expr("3*x^30+(x^2+1)^9*(x-1)^3*(x+1)^2/2", context);
    auto result = take(factor_mod(f, x, 3, context));
    CHECK(result && result->factors.size() == 3);
    CHECK(take(numeric_equal(result->coefficient, number(2, context), context)));
    auto reconstructed = result->coefficient;
    for (const auto &item : result->factors) {
        const auto expected = item.multiplicity == 9 ? "x^2+1" : item.multiplicity == 3 ? "x+2" : "x+1";
        CHECK(equal(item.expression, expr(expected, context), x, context));
        reconstructed = take(multiply(reconstructed, take(power(item.expression,
            take(numbers::from_unsigned(item.multiplicity, context)), context)), context));
    }
    CHECK(congruent(reconstructed, f, x, number(3, context), context));
    result = take(factor_mod(expr("x^12+1", context), x, 2, context));
    CHECK(result && result->factors.size() == 2);
    for (const auto &item : result->factors) CHECK(item.multiplicity == 4);
    result = take(factor_mod(expr("5*x+10", context), x, 5, context));
    CHECK(result && result->factors.empty() && zero(result->coefficient));
    auto bad = factor_mod(expr("x+1/5", context), x, 5, context);
    CHECK(!bad && bad.error().code == ErrorCode::Domain);
    bad = factor_mod(x, x, 9, context);
    CHECK(!bad && bad.error().code == ErrorCode::Domain);
    return 0;
}

static int finite_extensions() {
    Context context;
    auto x = take(symbol("x", context)), a = take(symbol("a", context));
    auto modulus = expr("a^2+a+1", context);
    auto result = take(factor_mod_extension(expr("x^2+a", context), x, 2, a, modulus, context));
    CHECK(result && result->factors.size() == 1 && result->factors[0].multiplicity == 2);
    auto values = take(coefficients(result->factors[0].expression, x, CoefficientDomain::Symbolic, context));
    CHECK(values && values->coefficients.size() == 2);
    CHECK(equal(values->coefficients[0], expr("a+1", context), a, context));
    result = take(factor_mod_extension(expr("x^2+1", context), x, 3, a, expr("a^2+1", context), context));
    CHECK(result && result->factors.size() == 2);
    bool first = false, second = false;
    for (const auto &item : result->factors) {
        CHECK(item.multiplicity == 1);
        values = take(coefficients(item.expression, x, CoefficientDomain::Symbolic, context));
        CHECK(values && values->coefficients.size() == 2);
        first |= equal(values->coefficients[0], a, a, context);
        second |= equal(values->coefficients[0], expr("2*a", context), a, context);
    }
    CHECK(first && second);
    auto bad = factor_mod_extension(x, x, 2, a, expr("a^2+1", context), context);
    CHECK(!bad && bad.error().code == ErrorCode::Domain);
    return 0;
}

static int number_fields() {
    Context context;
    const auto x = take(symbol("x", context)), a = take(symbol("a", context));
    auto result = take(factor_extension(expr("a^3*(x^2-2)^2", context), x, a, expr("a^2-2", context), context));
    CHECK(result && result->factors.size() == 2);
    CHECK(equal(result->coefficient, expr("2*a", context), a, context));
    bool positive = false, negative = false;
    for (const auto &item : result->factors) {
        CHECK(item.multiplicity == 2);
        auto values = take(coefficients(item.expression, x, CoefficientDomain::Symbolic, context));
        CHECK(values && values->coefficients.size() == 2);
        CHECK(equal(values->coefficients[1], number(1, context), a, context));
        positive |= equal(values->coefficients[0], a, a, context);
        negative |= equal(values->coefficients[0], take(negate(a, context)), a, context);
    }
    CHECK(positive && negative);
    result = take(factor_extension(expr("x^2+a*x+a^2", context), x, a, expr("a^3-2", context), context));
    CHECK(result && result->factors.size() == 1 && result->factors[0].multiplicity == 1);
    result = take(factor_extension(expr("(a^2+1)*x+a^3", context), x, a, expr("a^2+1", context), context));
    CHECK(result && result->factors.empty() && equal(result->coefficient, take(negate(a, context)), a, context));
    auto bad = factor_extension(x, x, a, expr("a^2-1", context), context);
    CHECK(!bad && bad.error().code == ErrorCode::Domain);
    return 0;
}

static int pairs() {
    struct Case { const char *f, *g, *h, *s, *t; std::int64_t modulus; };
    for (const auto &test : {
        Case{"x^2-1", "x+1", "x-1", "2", "1", 3},
        Case{"x^2+3*x+2", "x+1", "x+2", "4", "1", 5},
        Case{"x^2+6*x+5", "x+1", "x+2", "2", "1", 3},
        Case{"x^2+10*x+21", "x+3", "x+2", "1", "4", 5},
        Case{"x^3-x", "x", "x^2-1", "x", "-1", 5},
        Case{"(2*x+1)*(3*x+1)", "2*x+1", "3*x+1", "3", "-2", 5},
        Case{"x^2-1", "x+1", "x-1", "8", "7", 15},
        Case{"2*x+2", "2", "x+1", "3", "0", 5}}) {
        Context context;
        const auto x = take(symbol("x", context));
        const auto f = expr(test.f, context);
        HenselPair pair{expr(test.g, context), expr(test.h, context), expr(test.s, context),
                        expr(test.t, context), number(test.modulus, context)};
        CHECK(pair_identities(f, pair, x, context));
        for (int iteration = 0; iteration < 3; ++iteration) {
            auto lifted = take(two_factor_lift(f, x, pair, context));
            CHECK(lifted && pair_identities(f, *lifted, x, context));
            CHECK(take(numeric_equal(lifted->modulus, take(multiply(pair.modulus, pair.modulus, context)), context)));
            CHECK(congruent(lifted->g, pair.g, x, pair.modulus, context));
            CHECK(congruent(lifted->h, pair.h, x, pair.modulus, context));
            const auto g_degree = take(coefficients(lifted->g, x, CoefficientDomain::Integer, context))->coefficients.size();
            const auto h_degree = take(coefficients(lifted->h, x, CoefficientDomain::Integer, context))->coefficients.size();
            CHECK(take(coefficients(lifted->s, x, CoefficientDomain::Integer, context))->coefficients.size() < h_degree);
            CHECK(take(coefficients(lifted->t, x, CoefficientDomain::Integer, context))->coefficients.size() < g_degree);
            pair = std::move(*lifted);
        }
    }
    Context context;
    const auto x = take(symbol("x", context));
    const auto f = expr("x^2-1", context);
    HenselPair pair{expr("x+1", context), expr("x-1", context), number(2, context), number(1, context), number(3, context)};
    auto bad_f = two_factor_lift(expr("x^2+1", context), x, pair, context);
    CHECK(!bad_f && bad_f.error().code == ErrorCode::Domain);
    pair.s = number(0, context);
    auto bad_bezout = two_factor_lift(f, x, pair, context);
    CHECK(!bad_bezout && bad_bezout.error().code == ErrorCode::Domain);
    pair.s = expr("2+3*x", context);
    auto bad_degree = two_factor_lift(f, x, pair, context);
    CHECK(!bad_degree && bad_degree.error().code == ErrorCode::Domain);
    pair.modulus = number(1, context);
    auto bad_modulus = two_factor_lift(f, x, pair, context);
    CHECK(!bad_modulus && bad_modulus.error().code == ErrorCode::Domain);
    HenselPair nonunit_pair{expr("3*x+1", context), x, number(1, context), number(0, context), number(3, context)};
    auto nonunit = two_factor_lift(expr("3*x^2+x", context), x, nonunit_pair, context);
    CHECK(!nonunit && nonunit.error().code == ErrorCode::Domain);
    const auto large_modulus = expr("2^80+1", context);
    HenselPair large_pair{expr("x+1", context), expr("x-1", context),
        take(divide(take(add(large_modulus, number(1, context), context)), number(2, context), context)),
        take(divide(take(subtract(large_modulus, number(1, context), context)), number(2, context), context)),
        large_modulus};
    CHECK(pair_identities(f, large_pair, x, context));
    auto large_lift = take(two_factor_lift(f, x, large_pair, context));
    CHECK(large_lift && pair_identities(f, *large_lift, x, context));
    CHECK(take(numbers::bit_length(large_lift->modulus, context)) > 160);
    return 0;
}

static int lifting_and_recombination() {
    struct Case { const char *f; std::uint64_t prime; std::size_t count; };
    for (const auto &test : {
        Case{"x^2-1", 3, 2}, Case{"x^3-x", 5, 3},
        Case{"(2*x+1)*(3*x+1)", 5, 2}, Case{"-6*(x-2)*(x+7)*(x+19)", 5, 3},
        Case{"(x^2+1)*(x-1)", 5, 2}, Case{"x^2+x+1", 7, 1},
        Case{"x^3-1", 7, 2}, Case{"(x-1)*(x+1)*(x+2)", 5, 3},
        Case{"x^3+15*x^2+71*x+105", 7, 3}, Case{"x^2+10*x+21", 5, 2},
        Case{"x^2+5*x+6", 2, 2}, Case{"x^2+3*x+2", 5, 2},
        Case{"x^3+6*x^2+11*x+6", 5, 3},
        Case{"(x+123456789012345678901234567890)*(x+1)", 7, 2}}) {
        Context context;
        const auto x = take(symbol("x", context));
        const auto f = expr(test.f, context);
        auto modular = take(berlekamp_factor(f, x, test.prime, context));
        CHECK(modular && !modular->factors.empty());
        auto seeds = modular->factors;
        seeds[0] = take(multiply(modular->unit, seeds[0], context));
        for (const auto height : {std::optional<std::size_t>{1}, std::optional<std::size_t>{3},
                                 std::optional<std::size_t>{5}, std::optional<std::size_t>{}}) {
            auto lifted = take(hensel_lift(f, seeds, x, test.prime, height, context));
            CHECK(lifted && lifted->factors.size() == seeds.size());
            CHECK(congruent(product(lifted->factors, context), f, x, lifted->modulus, context));
            CHECK(symmetric(*lifted, x, context));
            if (height) CHECK(take(numeric_equal(lifted->modulus,
                take(power(take(numbers::from_unsigned(test.prime, context)),
                           take(numbers::from_unsigned(*height, context)), context)), context)));
            if (!height) {
                auto recombined = take(zassenhaus_combine(f, *lifted, x, context));
                CHECK(recombined && reconstructs(f, *recombined, x, context));
                CHECK(recombined->completeness == FactorizationCompleteness::Complete);
                CHECK(recombined->factorization.factors.size() == test.count);
                CHECK(take(numeric_equal(recombined->remaining_cofactor, number(1, context), context)));
            }
        }
    }
    Context context;
    const auto x = take(symbol("x", context));
    const auto f = expr("x^3-x", context);
    auto lifted = take(hensel_lift(f, {x, expr("x-1", context), expr("x+1", context)}, x, 5, 40, context));
    CHECK(lifted && take(numbers::bit_length(lifted->modulus, context)) > 64);
    CHECK(congruent(product(lifted->factors, context), f, x, lifted->modulus, context));
    CHECK(symmetric(*lifted, x, context));
    auto recombined = take(zassenhaus_combine(f, *lifted, x, context));
    CHECK(recombined && recombined->completeness == FactorizationCompleteness::Complete && reconstructs(f, *recombined, x, context));
    auto constants = take(hensel_lift(expr("6*(x+1)", context),
        {number(2, context), expr("x+1", context), number(3, context)}, x, 5, 4, context));
    CHECK(constants && constants->factors.size() == 3);
    CHECK(congruent(product(constants->factors, context), expr("6*(x+1)", context), x, constants->modulus, context));
    const auto integer_f = expr("(2*x+1)*(3*x+1)", context);
    const auto rational_f = expr("(2*x+1)*(3*x+1)/7", context);
    auto rational_lift = take(hensel_lift(integer_f, {expr("2*x+1", context), expr("3*x+1", context)}, x, 5, std::nullopt, context));
    auto rational_result = take(zassenhaus_combine(rational_f, *rational_lift, x, context));
    CHECK(rational_result && rational_result->completeness == FactorizationCompleteness::Complete);
    CHECK(rational_result->factorization.factors.size() == 2 && reconstructs(rational_f, *rational_result, x, context));
    CHECK(take(numeric_compare(rational_lift->modulus, number(576, context), context)) > 0);
    const auto small_nonmonic = expr("(11*x+3)*(7*x+2)", context);
    LiftedFactorization exact_seeds{5, number(25, context), {expr("11*x+3", context), expr("7*x+2", context)}};
    auto small_result = take(zassenhaus_combine(small_nonmonic, exact_seeds, x, context));
    CHECK(small_result && small_result->completeness == FactorizationCompleteness::Complete);
    CHECK(small_result->factorization.factors.size() == 2 && reconstructs(small_nonmonic, *small_result, x, context));
    LiftedFactorization roots{7, number(49, context), {expr("x-18", context), expr("x-30", context)}};
    auto irreducible = expr("x^2+x+1", context);
    auto irreducible_result = take(zassenhaus_combine(irreducible, roots, x, context));
    CHECK(irreducible_result && irreducible_result->completeness == FactorizationCompleteness::Complete);
    CHECK(irreducible_result->factorization.factors.size() == 1 && reconstructs(irreducible, *irreducible_result, x, context));
    return 0;
}

static int incomplete_and_invalid() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto f = expr("x^4-1", context);
    LiftedFactorization composite{5, number(15625, context), {f}};
    auto result = take(zassenhaus_combine(f, composite, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Incomplete);
    CHECK(result->factorization.factors.empty() && reconstructs(f, *result, x, context));
    const auto partial_f = expr("(x^4-1)*(x-2)", context);
    composite.factors.push_back(expr("x-2", context));
    result = take(zassenhaus_combine(partial_f, composite, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Incomplete);
    CHECK(!result->factorization.factors.empty() && reconstructs(partial_f, *result, x, context));
    const auto tall = expr("(x+101)*(x+202)", context);
    auto low = take(hensel_lift(tall, {expr("x+1", context), expr("x+2", context)}, x, 5, 1, context));
    CHECK(low);
    result = take(zassenhaus_combine(tall, *low, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Incomplete);
    CHECK(reconstructs(tall, *result, x, context));
    LiftedFactorization empty{5, number(125, context), {}};
    result = take(zassenhaus_combine(f, empty, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Incomplete && reconstructs(f, *result, x, context));
    LiftedFactorization constant_seeds{5, number(125, context), {number(2, context), number(3, context)}};
    result = take(zassenhaus_combine(expr("6/7", context), constant_seeds, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Complete);
    CHECK(reconstructs(expr("6/7", context), *result, x, context));
    auto false_constant = zassenhaus_combine(expr("5/7", context), constant_seeds, x, context);
    CHECK(!false_constant && false_constant.error().code == ErrorCode::Domain);
    auto false_zero = zassenhaus_combine(number(0, context), constant_seeds, x, context);
    CHECK(!false_zero && false_zero.error().code == ErrorCode::Domain);
    for (const auto constant : {"0", "7/3"}) {
        auto value = expr(constant, context);
        result = take(zassenhaus_combine(value, empty, x, context));
        CHECK(result && result->completeness == FactorizationCompleteness::Complete && reconstructs(value, *result, x, context));
    }
    for (const auto &seeds : {std::vector<Expression>{}, std::vector<Expression>{number(0, context)},
             std::vector<Expression>{expr("x+1", context), expr("x+1", context)}}) {
        auto bad = hensel_lift(expr("x^2-1", context), seeds, x, 3, 2, context);
        CHECK(!bad && bad.error().code == ErrorCode::Domain);
    }
    auto noncoprime = hensel_lift(expr("(x+1)^2", context), {expr("x+1", context), expr("x+1", context)}, x, 3, 2, context);
    CHECK(!noncoprime && noncoprime.error().code == ErrorCode::Domain);
    auto bad_height = hensel_lift(x, {x}, x, 5, 0, context);
    CHECK(!bad_height && bad_height.error().code == ErrorCode::Domain);
    auto bad_prime = hensel_lift(x, {x}, x, 9, 2, context);
    CHECK(!bad_prime && bad_prime.error().code == ErrorCode::Domain);
    auto bad_input = hensel_lift(number(1, context), {number(1, context)}, x, 5, 2, context);
    CHECK(!bad_input && bad_input.error().code == ErrorCode::Domain);
    auto dropped = hensel_lift(expr("3*x+1", context), {expr("3*x+1", context)}, x, 3, 2, context);
    CHECK(!dropped && dropped.error().code == ErrorCode::Domain);
    composite.modulus = number(75, context);
    auto bad_modulus = zassenhaus_combine(partial_f, composite, x, context);
    CHECK(!bad_modulus && bad_modulus.error().code == ErrorCode::Domain);
    composite.modulus = number(125, context);
    auto bad_product = zassenhaus_combine(expr("x^5+3", context), composite, x, context);
    CHECK(!bad_product && bad_product.error().code == ErrorCode::Domain);
    CHECK(!take(hensel_lift(expr("x+1/2", context), {x}, x, 5, 2, context)));
    CHECK(!take(zassenhaus_combine(expr("x+sqrt(2)", context), empty, x, context)));
    return 0;
}

static int many_factors() {
    Context context;
    const auto x = take(symbol("x", context));
    auto f = number(1, context);
    LiftedFactorization lifted{1000000007, number(1000000007, context), {}};
    for (int i = 1; i <= 16; ++i) {
        auto factor = take(subtract(x, number(i, context), context));
        f = take(multiply(f, factor, context));
        lifted.factors.push_back(std::move(factor));
    }
    auto result = take(zassenhaus_combine(f, lifted, x, context));
    CHECK(result && result->factorization.factors.size() == 16);
    CHECK(result->completeness == FactorizationCompleteness::Complete && reconstructs(f, *result, x, context));
    return 0;
}

static int square_free() {
    Context context;
    const auto x = take(symbol("x", context));
    for (const auto source : {"0", "5", "x+3", "x^2-1", "(x-1)^2", "(x-1)^3*(x+1)",
                              "-6*(x-1)^3*(x+1)^2", "7/9*(2*x+1)^2*(x+3)", "3*(x^2-1)"}) {
        const auto f = expr(source, context);
        auto result = take(square_free_split(f, x, context));
        CHECK(result && equal(take(multiply(result->square_free, result->repeated_factor, context)), f, x, context));
        const auto repeated = take(coefficients(result->repeated_factor, x, CoefficientDomain::Rational, context));
        CHECK(result->had_repeated_factors == (repeated->coefficients.size() > 1));
        auto sf = take(square_free_factor(result->square_free, x, context));
        CHECK(sf);
        for (const auto &factor : sf->factors) CHECK(factor.multiplicity == 1);
    }
    auto nonmonic = take(square_free_split(expr("-6*(x-1)^3*(x+1)^2", context), x, context));
    CHECK(nonmonic && equal(nonmonic->square_free, expr("-6*(x-1)*(x+1)", context), x, context));
    CHECK(equal(nonmonic->repeated_factor, expr("(x-1)^2*(x+1)", context), x, context));
    return 0;
}

static int execution_failures() {
    Context source;
    const auto x = take(symbol("x", source));
    const auto f = expr("x^2-1", source);
    const auto g = expr("x+1", source), h = expr("x-1", source);
    const HenselPair pair{g, h, number(2, source), number(1, source), number(3, source)};
    const LiftedFactorization lifted{3, number(81, source), {g, h}};
    Budget budget;
    budget.max_steps = 0;
    Context exhausted(budget);
    auto finite = berlekamp_factor(f, x, 3, exhausted);
    CHECK(!finite && finite.error().code == ErrorCode::ResourceLimit);
    auto paired = two_factor_lift(f, x, pair, exhausted);
    CHECK(!paired && paired.error().code == ErrorCode::ResourceLimit);
    auto multi = hensel_lift(f, {g, h}, x, 3, 4, exhausted);
    CHECK(!multi && multi.error().code == ErrorCode::ResourceLimit);
    auto recombined = zassenhaus_combine(f, lifted, x, exhausted);
    CHECK(!recombined && recombined.error().code == ErrorCode::ResourceLimit);
    auto split = square_free_split(f, x, exhausted);
    CHECK(!split && split.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto stopped = zassenhaus_combine(f, lifted, x, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    auto cancelled_lift = hensel_lift(f, {g, h}, x, 3, std::nullopt, cancelled);
    CHECK(!cancelled_lift && cancelled_lift.error().code == ErrorCode::Cancelled);
    auto cancelled_finite = berlekamp_factor(f, x, 3, cancelled);
    CHECK(!cancelled_finite && cancelled_finite.error().code == ErrorCode::Cancelled);
    auto cancelled_pair = two_factor_lift(f, x, pair, cancelled);
    CHECK(!cancelled_pair && cancelled_pair.error().code == ErrorCode::Cancelled);
    auto cancelled_split = square_free_split(f, x, cancelled);
    CHECK(!cancelled_split && cancelled_split.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = berlekamp_factor(f, x, 3, source);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
        const auto pair_result = two_factor_lift(f, x, pair, source);
        const auto lift_result = hensel_lift(f, {g, h}, x, 3, 4, source);
        const auto recombined_result = zassenhaus_combine(f, lifted, x, source);
        const auto split_result = square_free_split(f, x, source);
        wrong_thread = wrong_thread && !pair_result && pair_result.error().code == ErrorCode::WrongThread &&
            !lift_result && lift_result.error().code == ErrorCode::WrongThread &&
            !recombined_result && recombined_result.error().code == ErrorCode::WrongThread &&
            !split_result && split_result.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    budget = {};
    budget.max_integer_bits = 8;
    Context small_integer(budget);
    auto too_high = hensel_lift(f, {g, h}, x, 3, 100, small_integer);
    CHECK(!too_high && too_high.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_output_nodes = 8;
    Context small_output(budget);
    auto too_many_nodes = berlekamp_factor(f, x, 3, small_output);
    CHECK(!too_many_nodes && too_many_nodes.error().code == ErrorCode::ResourceLimit);
    return 0;
}

int properties_test_factorization(int, char **) {
    try {
        if (finite_fields() || inseparable() || finite_extensions() || number_fields() || pairs() ||
            lifting_and_recombination() || incomplete_and_invalid() ||
            many_factors() || square_free() || execution_failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "factorization failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
