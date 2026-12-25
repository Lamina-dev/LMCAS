#pragma once

#include <lmcas/polynomial_system.hpp>
#include <lmcas/summation.hpp>

namespace lmcas::numbers {

struct IntegerDivision { Expression quotient; Expression remainder; };
struct RationalParts { Expression numerator; Expression denominator; };

LMCAS_KERNEL_API Outcome<Expression> from_unsigned(std::uint64_t value, Context &context);
/* Concrete scalar syntax excludes free symbols and uninterpreted calls, even under assumptions. */
LMCAS_KERNEL_API Outcome<bool> is_concrete_scalar(Expression value, Context &context);
/* Stored approximate integers are accepted without rounding; unresolved values return empty. */
LMCAS_KERNEL_API Outcome<std::optional<std::int64_t>> to_int64(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<std::uint64_t>> to_uint64(Expression value, Context &context);
/* Reduced exact ratio of a closed finite real value, including its stored approximate payload. */
LMCAS_KERNEL_API Outcome<RationalParts> rational_parts(Expression value, Context &context);
/* Closed integer inputs use their actual stored values; integer results are exact. */
LMCAS_KERNEL_API Outcome<IntegerDivision> divmod(Expression dividend, Expression divisor, Context &context);
LMCAS_KERNEL_API Outcome<Expression> integer_sqrt(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> gcd(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> lcm(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> power_mod(Expression base, Expression exponent, Expression modulus, Context &context);
LMCAS_KERNEL_API Outcome<Expression> shift_left(Expression value, Expression count, Context &context);
LMCAS_KERNEL_API Outcome<Expression> shift_right(Expression value, Expression count, Context &context);
LMCAS_KERNEL_API Outcome<std::size_t> bit_length(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::size_t> trailing_zeros(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<bool> is_perfect_square(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Proof> is_prime(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> factorial(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> permutations(Expression total, Expression selected, Context &context);
LMCAS_KERNEL_API Outcome<Expression> combinations(Expression total, Expression selected, Context &context);
LMCAS_KERNEL_API Outcome<Expression> multinomial(Expression total, const std::vector<Expression> &groups, Context &context);

struct PrimePower { std::uint64_t prime; unsigned exponent; };
struct DivisorInfo {
    std::vector<PrimePower> powers;
    std::uint32_t count;
};

/** Positive word-sized integers. Powers are in increasing prime order;
 * one has an empty product and one positive divisor. */
LMCAS_KERNEL_API Outcome<DivisorInfo> small_divisors(std::uint64_t value, Context &context);
/** Number of trailing zero digits in a nonzero integer, in radix >= 2. */
LMCAS_KERNEL_API Outcome<std::size_t> radix_trailing_zeros(Expression value, std::uint64_t radix, Context &context);

struct IntegerBounds {
    std::optional<Expression> lower;
    std::optional<Expression> upper;
};
struct IntegerLine {
    std::vector<Expression> origin;
    std::vector<Expression> direction;
    IntegerBounds parameter;
};

/** Solve integer rows [a..., b] meaning a.x = b, with optional inclusive
 * bounds per coordinate. The equality system must leave at most one free
 * variable. All solutions are origin + t direction for integer t in parameter;
 * missing endpoints are infinite. An empty result means infeasible. */
LMCAS_KERNEL_API Outcome<std::optional<IntegerLine>> integer_line(
    const std::vector<std::vector<Expression>> &rows, const std::vector<IntegerBounds> &bounds, Context &context);

/** Affine equalities and inequalities over integer coordinates, including
 * floor and remainder equalities with integer targets. The vector is in
 * variable order, empty if infeasible. Supply distinct parameter symbols in
 * basis order. Conditions bind the used parameters and any residual bounds. */
LMCAS_KERNEL_API Outcome<semantics::Result> integer_line(const std::vector<Expression> &constraints,
    const std::vector<Expression> &variables, const std::vector<Expression> &parameters,
    std::vector<semantics::Condition> inherited, Context &context);

/** As above, with fresh integer parameters. Scalar equations denote zero.
 * An empty optional means the system is outside the affine solver's domain. */
LMCAS_KERNEL_API Outcome<std::optional<solve::PolynomialSystemSolutions>> integer_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    std::vector<semantics::Condition> inherited, Context &context);

/** Count points satisfying a proposition on a finite inclusive integer box.
 * With group sizes, each coordinate k selects k distinct members of its
 * group and contributes a multiplicity C(size,k). Empty result: undecided. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> count_integer_points(Expression predicate,
    const std::vector<IntegerRange> &ranges, const std::vector<Expression> &group_sizes, Context &context);
/** Exact P(event | given) for uniformly distributed points of a finite
 * inclusive integer box. Empty result: undecided. Zero conditioning mass
 * is a domain error. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> conditional_probability(Expression event,
    Expression given, const std::vector<IntegerRange> &ranges, Context &context);

} // namespace lmcas::numbers
