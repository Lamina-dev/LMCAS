#pragma once

#include "polynomial_internal.hpp"

namespace lmcas::algebra::root_detail {
using Polynomial = polynomial_detail::Coefficients;
using RemainderChain = std::vector<Polynomial>;

/* Exact Q coefficients in ascending order. Positive rescaling preserves the
 * signs used by Sturm root counts and Cauchy indices. */
RemainderChain signed_remainders(Polynomial first, Polynomial second, Context &context);
std::size_t sign_variations(const RemainderChain &chain, const Expression &point, Context &context);

struct RealRootData;
struct RealRootInterval {
    std::shared_ptr<const RealRootData> data;
    Expression lower;
    Expression upper;
    std::size_t ordinal;
    int lower_sign = 0;
};
/* A nonsingleton interval is open and isolates exactly one simple root.
 * A singleton records an exact rational root. All roots of one input share
 * immutable polynomial/Sturm data, and ordinal follows increasing real order. */
std::vector<RealRootInterval> isolate_real_roots(const Polynomial &polynomial, Context &context,
                                                  bool monic_square_free = false);
std::size_t real_root_count(const Polynomial &polynomial, Context &context);
/* Counts roots strictly inside (lower, upper). */
std::size_t real_root_count(const Polynomial &polynomial, const Expression &lower,
    const Expression &upper, Context &context);
const Polynomial &defining_polynomial(const RealRootInterval &root) noexcept;
void refine_real_root(RealRootInterval &root, Context &context);
int compare_real_roots(RealRootInterval left, RealRootInterval right, Context &context);

struct ComplexRootInterval { RealRootInterval real; RealRootInterval imaginary; };
using RootInterval = std::variant<RealRootInterval, ComplexRootInterval>;
/* Distinct roots: increasing real roots first, then nonreal roots ordered
 * lexicographically by exact real and imaginary coordinates. */
std::vector<RootInterval> isolate_roots(const Polynomial &polynomial, Context &context);

} // namespace lmcas::algebra::root_detail
