#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::algebra {
namespace detail { struct ResidueAccess; }

/* Canonical exact integers, 0 <= value < modulus. Checked operations reject
 * moved-from values; read-only accessors require a live value. */
class Residue {
public:
    Residue(const Residue &) noexcept = default;
    Residue(Residue &&) noexcept = default;
    Residue &operator=(const Residue &) noexcept = default;
    Residue &operator=(Residue &&) noexcept = default;
    const Expression &value() const noexcept { return value_; }
    const Expression &modulus() const noexcept { return modulus_; }

private:
    friend struct detail::ResidueAccess;
    Residue(Expression value, Expression modulus) noexcept
        : value_(std::move(value)), modulus_(std::move(modulus)) {}
    Expression value_;
    Expression modulus_;
};

LMCAS_KERNEL_API Outcome<Residue> residue(Expression value, Expression modulus, Context &context);
LMCAS_KERNEL_API Outcome<Residue> add(Residue left, Residue right, Context &context);
LMCAS_KERNEL_API Outcome<Residue> subtract(Residue left, Residue right, Context &context);
LMCAS_KERNEL_API Outcome<Residue> multiply(Residue left, Residue right, Context &context);
LMCAS_KERNEL_API Outcome<Residue> divide(Residue left, Residue right, Context &context);
LMCAS_KERNEL_API Outcome<Residue> negate(Residue value, Context &context);
LMCAS_KERNEL_API Outcome<Residue> inverse(Residue value, Context &context);
LMCAS_KERNEL_API Outcome<Residue> power(Residue value, Expression exponent, Context &context);
LMCAS_KERNEL_API bool same_structure(const Residue &left, const Residue &right) noexcept;
/* Lexicographic order: modulus, then canonical value. */
LMCAS_KERNEL_API Outcome<int> compare(Residue left, Residue right, Context &context);

struct Bezout { Expression gcd; Expression left; Expression right; };
/* Nonnegative gcd; (0, 0) returns {0, 1, 0}. */
LMCAS_KERNEL_API Outcome<Bezout> extended_gcd(Expression left, Expression right, Context &context);
/* Positive pairwise-coprime moduli; the list overload requires a nonempty list. */
LMCAS_KERNEL_API Outcome<Residue> crt(Residue left, Residue right, Context &context);
LMCAS_KERNEL_API Outcome<Residue> crt(const std::vector<Residue> &values, Context &context);

/* B = floor(sqrt(floor((m - 1) / 2))). Returns a reduced n/d exactly when
 * |n| <= B, 1 <= d <= B, gcd(d,m) = 1 and x*d = n (mod m).
 * Empty means no fraction in this window, including B = 0. Since 2*B*B < m,
 * two such fractions have cross-difference divisible by m and smaller than m,
 * hence are equal. Integer bounds and inclusive endpoints are essential:
 * floor(sqrt(m/2)) with strict endpoint tests describes a different window. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> reconstruct_rational(Residue value, Context &context);

/* Strictly larger proven prime, or empty at the end of the uint64 range. */
LMCAS_KERNEL_API Outcome<std::optional<std::uint64_t>> next_prime(std::uint64_t after, Context &context);
/* Unlike a divisibility-only filter which assumes primality, this predicate
 * proves p prime as well. Composite p returns false. Coefficients must be
 * closed integers; approximate integral inputs use their actual stored value. */
LMCAS_KERNEL_API Outcome<bool> is_good_prime(std::uint64_t p,
    const std::vector<Expression> &leading, Context &context);
/* Strict ascending word primes, returned as exact Expressions. Zero count
 * returns empty. For positive count a zero coefficient is Domain, and word
 * search exhaustion is NumericalRange. No attempt limit besides Context. */
LMCAS_KERNEL_API Outcome<std::vector<Expression>> good_primes(std::size_t count,
    const std::vector<Expression> &leading, std::uint64_t after, Context &context);

} // namespace lmcas::algebra
