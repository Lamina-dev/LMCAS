#pragma once

#include "polynomial_internal.hpp"

namespace lmcas::algebra::polynomial_detail {

// Word primes below 2^31 keep sums and differences in one word.
class PrimeField {
public:
    using Word = std::uint32_t;
    using Vector = std::vector<Word>;

    PrimeField(Word prime, Context &context)
        : p(prime), execution_(context), modulus_(take(detail::Number::integer(p, execution_))) {}

    Word product(Word a, Word b) const { return static_cast<std::uint64_t>(a) * b % p; }
    Word subtract(Word a, Word b) const { return a < b ? a + p - b : a - b; }
    Word inverse(Word a) {
        Word b = 1;
        for (auto e = p - 2; e; e >>= 1) {
            take(execution_.step());
            if (e & 1) b = product(b, a);
            a = product(a, a);
        }
        return b;
    }
    Word reduce(const detail::Number &n) {
        take(execution_.step());
        if (auto v = n.small_unsigned()) return *v % p;
        auto r = detail::Number::integer_divmod(n, modulus_, execution_);
        if (!r) throw r.error();
        auto &v = r.value()[1];
        if (v.is_negative()) v = take(detail::Number::add(v, modulus_, execution_));
        return static_cast<Word>(take(v.to_u64(execution_)));
    }
    std::optional<Word> project(const Expression &value) {
        const auto &n = *detail::number(value);
        if (n.is_integer()) return reduce(n);
        auto parts = take(n.rational_parts(execution_));
        const auto d = reduce(parts[1]);
        if (!d) return std::nullopt;
        return product(reduce(parts[0]), inverse(d));
    }
    bool project(const Coefficients &values, Vector &out) {
        out.clear();
        out.reserve(values.size());
        for (const auto &value : values) {
            auto image = project(value);
            if (!image) return false;
            out.push_back(*image);
        }
        return out.back() != 0;
    }
    void accumulate(Vector &result, const Vector &v, Word scale, std::size_t offset = 0) {
        take(execution_.step(v.size()));
        for (std::size_t j = 0; j < v.size(); ++j)
            result[offset + j] = (result[offset + j] + std::uint64_t(scale) * v[j]) % p;
    }
    void multiply_mod(Vector &result, const Vector &a, const Vector &b, const Vector &modulus) {
        if (a.empty() || b.empty()) {
            result.clear();
            return;
        }
        result.assign(a.size() + b.size() - 1, 0);
        for (std::size_t i = 0; i < a.size(); ++i)
            if (a[i]) accumulate(result, b, a[i], i);
        remainder(result, modulus);
    }
    void remainder(Vector &a, const Vector &b) {
        const auto inv = b.back() == 1 ? 1 : inverse(b.back());
        while (a.size() >= b.size()) {
            take(execution_.step(b.size()));
            const auto factor = product(a.back(), inv);
            const auto shift = a.size() - b.size();
            a.pop_back();
            if (factor)
                for (std::size_t i = 0; i + 1 < b.size(); ++i)
                    a[shift + i] = subtract(a[shift + i], product(factor, b[i]));
            while (!a.empty() && !a.back()) a.pop_back();
        }
    }
    bool coprime(Vector a, Vector b) {
        while (!b.empty() && !b.back()) b.pop_back();
        while (b.size() > 1) {
            remainder(a, b);
            a.swap(b);
        }
        return !b.empty();
    }
    const Word p;

private:
    detail::Execution execution_;
    detail::Number modulus_;
};

} // namespace lmcas::algebra::polynomial_detail
