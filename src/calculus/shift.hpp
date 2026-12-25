#pragma once

#include "algebra/polynomial_resultant.hpp"
#include <lmcas/relations.hpp>
#include <algorithm>

namespace lmcas::calculus::shift {
using Poly = algebra::polynomial_detail::Coefficients;
using Work = algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::take;

inline Poly translate(const Poly &p, std::int64_t h, Work &w) {
    auto result = w.copy(p);
    if (!h || p.size() < 2) return result;
    const auto offset = take(integer(h, w.context()));
    // In-place Horner composition with k+h, in ascending coefficient order.
    for (std::size_t i = p.size() - 1; i; --i)
        for (std::size_t j = i; j < p.size(); ++j) {
            w.step();
            const auto term = take(multiply(offset, result[j], w.context()));
            result[j - 1] = w.normal(take(add(result[j - 1], term, w.context())));
        }
    return result;
}

inline std::vector<Expression> integer_roots(const Poly &p, Work &w) {
    if (p.empty()) throw algebra::polynomial_detail::Unsupported{};
    if (p.size() == 1) return {};
    // Exact isolation returns rational roots as numbers; no splitting
    // assumption is made on the remaining factors.
    auto roots = w.roots(w.square_free(w.copy(p)), solve::RootDomain::Real, true);
    w.storage(roots.size());
    std::vector<Expression> result;
    result.reserve(roots.size());
    for (auto &root : roots) {
        w.step();
        const auto properties = root.value.number_properties();
        if (properties && properties->integer) result.push_back(std::move(root.value));
    }
    return result;
}

inline bool excludes(const Expression &root, const Expression &lower, const Expression &upper, Work &w) {
    const auto less = [&](const Expression &a, const Expression &b) {
        if (a.number_properties() && b.number_properties()) return take(numeric_compare(a, b, w.context())) < 0;
        auto predicate = take(relations::relation(RelationOp::Less, a, b, w.context()));
        const auto proof = take(relations::truth(std::move(predicate), w.context()));
        return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
    };
    return less(root, lower) || less(upper, root);
}

// Res_k(a(k), b(k+h)) vanishes exactly at the shifts with nonconstant gcd:
// the leading coefficients in k do not depend on h.
inline std::vector<std::size_t> dispersion(const Poly &a, const Poly &b, Work &w) {
    if (a.empty() || b.empty()) throw algebra::polynomial_detail::Unsupported{};
    if (a.size() == 1 || b.size() == 1) return {};
    using algebra::polynomial_detail::RingPolynomial;
    const bool self = &a == &b;
    const auto left = w.square_free(w.copy(a));
    auto other = self ? Poly{} : w.square_free(w.copy(b));
    const auto &right = self ? left : other;
    w.storage(w.sum(left.size(), right.size()));
    RingPolynomial x(left.size()), y(right.size());
    for (std::size_t i = 0; i < left.size(); ++i)
        if (!w.is_zero(left[i])) x[i].push_back(left[i]);
    // [k^i] b(k+h) = b^(i)(h)/i!.
    y.front() = w.copy(right);
    for (std::size_t i = 1; i < right.size(); ++i)
        y[i] = w.scale_divide(w.differentiated(y[i - 1]), take(numbers::from_unsigned(i, w.context())),
            algebra::CoefficientDomain::Rational);
    auto resultant = algebra::polynomial_detail::ring_resultant(x, y, w);
    std::vector<std::size_t> shifts;
    if (self) {
        // Pair opposite differences of roots. After removing h^deg(a)
        // the self-resultant is a polynomial in h^2.
        shifts.push_back(0);
        std::size_t n = 0;
        for (std::size_t i = left.size() - 1; i < resultant.size(); i += 2) {
            w.step();
            resultant[n++] = std::move(resultant[i]);
        }
        resultant.resize(n, w.zero());
    }
    for (auto &root : integer_roots(resultant, w)) {
        if (root.number_properties()->signbit) continue;
        if (self) {
            if (!take(numbers::is_perfect_square(root, w.context()))) continue;
            root = take(numbers::integer_sqrt(root, w.context()));
        }
        const auto h = w.exponent_size(root);
        if (h > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()))
            throw Failure{ErrorCode::ResourceLimit, "polynomial shift overflow"};
        w.storage(w.sum(shifts.size(), 1));
        shifts.push_back(h);
    }
    // Gosper needs nearest translates first; additive reduction consumes
    // the same distances from the other end.
    std::sort(shifts.begin(), shifts.end());
    return shifts;
}
} // namespace lmcas::calculus::shift
