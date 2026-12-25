#include "quotient.hpp"
#include "prime_field.hpp"

#include <lmcas/modular.hpp>
#include <map>

namespace lmcas::algebra::ideals_detail {
namespace {
using namespace sparse_detail;
using polynomial_detail::Coefficients;
using polynomial_detail::PolynomialWork;
using polynomial_detail::PrimeField;
using Word = PrimeField::Word;
using Vector = PrimeField::Vector;

struct BadImage {};

// A column is reduced only when a power actually uses it. Exact columns
// belong to the quotient; their residues live for one prime, across trials.
class Image {
    struct Pivot { Vector column, relation; };
    using Entries = std::vector<std::pair<std::size_t, Word>>;
    Quotient &space_;
    SparseWork &work_;
    const std::vector<Polynomial> &basis_;
    PrimeField &field_;
    const std::size_t size_;
    std::vector<std::optional<Entries>> columns_;
    std::vector<Pivot> pivots_;

    const Entries &column(std::size_t axis, std::size_t index) {
        auto &slot = columns_[axis * size_ + index];
        if (slot) return *slot;
        const auto &exact = space_.action(work_, basis_, axis, index);
        work_.storage(exact.size());
        auto &entries = slot.emplace();
        entries.reserve(exact.size());
        for (const auto &[i, value] : exact) {
            auto r = field_.project(value);
            if (!r) throw BadImage{};
            if (*r) entries.emplace_back(i, *r);
        }
        return entries;
    }
    Vector multiply_form(const Vector &weights, const Vector &v) {
        Vector result(size_);
        for (std::size_t j = 0; j < weights.size(); ++j) {
            if (!weights[j]) continue;
            work_.step(size_);
            for (std::size_t k = 0; k < size_; ++k) {
                if (!v[k]) continue;
                const auto scale = field_.product(v[k], weights[j]);
                const auto &entries = column(j, k);
                work_.step(entries.size());
                for (auto [i, a] : entries)
                    result[i] = (result[i] + static_cast<std::uint64_t>(a) * scale) % field_.p;
            }
        }
        return result;
    }
    void subtract(Vector &v, const Vector &pivot, Word scale, std::size_t start = 0) {
        work_.step(pivot.size() - start);
        for (std::size_t i = start; i < pivot.size(); ++i)
            v[i] = field_.subtract(v[i], field_.product(scale, pivot[i]));
    }
    std::size_t reduce(Vector &v, Vector &relation) {
        work_.step(size_);
        for (std::size_t i = 0; i < size_; ++i) {
            if (!v[i]) continue;
            const auto &pivot = pivots_[i];
            if (pivot.column.empty()) return i;
            const auto scale = v[i];
            subtract(v, pivot.column, scale, i);
            subtract(relation, pivot.relation, scale);
        }
        return size_;
    }
    Vector minimal(const Vector &weights) {
        pivots_.clear();
        pivots_.resize(size_);
        Vector power(size_);
        power[0] = 1;
        for (std::size_t k = 0; ; ++k) {
            work_.storage(work_.sum(size_, k + 1));
            auto v = power;
            Vector relation(k + 1);
            relation[k] = 1;
            const auto i = reduce(v, relation);
            if (i == size_) return relation;
            const auto inv = field_.inverse(v[i]);
            for (auto &x : v) x = field_.product(x, inv);
            for (auto &x : relation) x = field_.product(x, inv);
            pivots_[i] = {std::move(v), std::move(relation)};
            power = multiply_form(weights, power);
        }
    }
    // In the subring F_p[T,x_i], reduction by the powers of T finds
    // x_i - f(T) or a new independent column. Only the latter can refine T.
    bool coordinate(std::size_t axis, Vector &relation) {
        Vector v(size_);
        for (auto [i, a] : column(axis, 0)) v[i] = a;
        relation.assign(size_, 0);
        return reduce(v, relation) == size_;
    }
    Vector derivative(const Vector &p) {
        Vector d(p.size() - 1);
        for (std::size_t i = 1; i < p.size(); ++i) d[i - 1] = field_.product(static_cast<Word>(i), p[i]);
        return d;
    }
public:
    Image(Quotient &space, SparseWork &work, const std::vector<Polynomial> &basis, PrimeField &field)
        : space_(space), work_(work), basis_(basis), field_(field), size_(space.standard.size()),
          columns_(space.products.size()) {}

    // Strict growth bounds the number of refinements. A failed specialization
    // is only a scheduling hint: non-reduced fibres may have just one point.
    Vector compute(Vector &weights, bool select) {
        auto p = minimal(weights);
        auto d = derivative(p);
        if ((!select && p.size() <= size_) || !field_.coprime(p, d)) throw BadImage{};
        Vector relation;
        while (p.size() <= size_) {
            std::vector<std::size_t> unresolved;
            for (std::size_t j = weights.size(); j-- > 0;)
                if (!coordinate(j, relation)) unresolved.push_back(j);
            bool refined = false;
            // A unit increment can merge old fibres (e.g. a translated
            // grid). Spend at most one trial per current projection value
            // on the offending axis before considering a denser form.
            for (auto j : unresolved) {
                const auto old = weights[j];
                for (std::size_t delta = 1; delta < p.size() && old + delta <= size_; ++delta) {
                    weights[j] = old + static_cast<Word>(delta);
                    auto next = minimal(weights);
                    if (next.size() <= p.size()) continue;
                    auto slope = derivative(next);
                    if (!field_.coprime(next, slope)) continue;
                    p = std::move(next);
                    d = std::move(slope);
                    refined = true;
                    break;
                }
                if (refined) break;
                weights[j] = old;
            }
            if (!refined) throw BadImage{};
        }
        // The last weight starts at one and can only increase. Recover
        // that coordinate from the parameter identity instead of lifting it.
        Vector values;
        values.reserve(work_.product(size_, weights.size()));
        values.insert(values.end(), p.begin(), p.end() - 1);
        Vector n;
        for (std::size_t j = 0; j + 1 < weights.size(); ++j) {
            if (!coordinate(j, relation)) throw BadImage{};
            for (auto &v : relation) v = field_.subtract(0, v);
            field_.multiply_mod(n, relation, d, p);
            n.resize(size_);
            values.insert(values.end(), n.begin(), n.end());
        }
        return values;
    }
};

// The two moduli are common to every entry. Compute the CRT inverse once.
void combine(Coefficients &lift, Expression &modulus, const Vector &image, PrimeField &field,
             PolynomialWork &work) {
    auto &context = work.context();
    const auto multiplier = field.inverse(field.reduce(*lmcas::detail::number(modulus)));
    for (std::size_t i = 0; i < lift.size(); ++i) {
        const auto difference = field.subtract(image[i], field.reduce(*lmcas::detail::number(lift[i])));
        if (!difference) continue;
        auto delta = take(integer(field.product(difference, multiplier), context));
        lift[i] = take(add(lift[i], take(multiply(modulus, delta, context)), context));
    }
    modulus = take(multiply(modulus, take(integer(field.p, context)), context));
}

std::optional<Univariate> recover(const Coefficients &lift, const Expression &modulus, const Vector &weights,
                                   std::size_t size, PolynomialWork &work) {
    auto &context = work.context();
    Univariate result;
    result.numerators.resize(weights.size());
    const auto bound = take(numbers::integer_sqrt(take(numbers::divmod(modulus,
        take(integer(2, context)), context)).quotient, context));
    const auto negative = take(subtract(modulus, bound, context));
    const auto centered = [&](const Expression &v) -> std::optional<Expression> {
        if (take(numeric_compare(v, bound, context)) <= 0) return v;
        if (take(numeric_compare(v, negative, context)) >= 0) return take(subtract(v, modulus, context));
        return std::nullopt;
    };
    auto denominator = work.one();
    for (std::size_t i = 0; i < lift.size(); ++i) {
        auto &row = i < size ? result.polynomial : result.numerators[i / size - 1];
        const auto &v = lift[i];
        auto value = centered(v);
        // Neighbouring coefficients often share a denominator. A short
        // centered numerator is only a candidate until the exact proof.
        if (!value && !lmcas::detail::number(denominator)->is_exact_one()) {
            auto scaled = take(multiply(v, denominator, context));
            auto n = centered(take(numbers::divmod(scaled, modulus, context)).remainder);
            if (n) value = take(divide(*n, denominator, context));
        }
        if (!value) {
            value = take(reconstruct_rational(take(residue(v, modulus, context)), context));
            if (!value) return std::nullopt;
            denominator = take(numbers::rational_parts(*value, context)).denominator;
        }
        LMCAS_PROFILE_COEFFICIENT(*value);
        row.push_back(std::move(*value));
    }
    result.polynomial.push_back(work.one());
    result.derivative = work.differentiated(result.polynomial);
    // T P' - D P is already reduced modulo the monic P.
    auto &last = result.numerators.back();
    last.reserve(size);
    for (std::size_t i = 0; i < size; ++i)
        last.push_back(take(multiply(result.polynomial[i],
            take(integer(-static_cast<std::int64_t>(size - i), context)), context)));
    result.parameter = weights.size() - 1;
    for (std::size_t j = 0; j + 1 < weights.size(); ++j) {
        auto &n = result.numerators[j];
        work.trim(n);
        if (!weights[j]) continue;
        result.parameter.reset();
        if (weights[j] == 1) last = work.combined(std::move(last), n, true);
        else last = work.combined(std::move(last), work.convolution(n, {take(integer(weights[j], context))}), true);
    }
    if (weights.back() == 1) work.trim(last);
    else {
        result.parameter.reset();
        last = work.scale_divide(std::move(last), take(integer(weights.back(), context)), CoefficientDomain::Rational);
    }
    return result;
}

// Split signed integers once, rather than doing arbitrary-precision
// division for every coefficient at every proof prime.
struct Integer {
    std::int64_t high;
    std::vector<std::int32_t> low;

    Word reduce(Word p) const {
        auto v = high % p;
        for (auto i = low.rbegin(); i != low.rend(); ++i)
            v = (v * (INT64_C(1) << 31) + *i) % p;
        return static_cast<Word>(v < 0 ? v + p : v);
    }
};

bool certify(const Univariate &r, std::size_t dimension,
             const std::vector<Expression> &generators, SparseWork &source, PolynomialWork &work) {
    constexpr auto domain = CoefficientDomain::Rational;
    const auto &p = r.polynomial;
    if (p.size() != dimension + 1 || work.gcd(work.copy(p), work.copy(r.derivative), domain).size() != 1)
        return false;
    // Clear a common denominator before bounding the integer residuals.
    auto &context = work.context();
    const auto include = [&](Expression &scale, const Expression &v) {
        if (lmcas::detail::number(v)->is_integer()) return;
        auto parts = take(numbers::rational_parts(v, context));
        scale = take(numbers::lcm(scale, parts.denominator, context));
    };
    auto scale = work.one();
    for (const auto &v : p) include(scale, v);
    for (const auto &n : r.numerators)
        for (const auto &v : n) include(scale, v);

    lmcas::detail::Execution execution(context);
    const auto radix = take(integer(INT64_C(1) << 31, context));
    const auto split = [&](Expression value, std::size_t &bits) {
        auto length = take(numbers::bit_length(value, context));
        bits = std::max(bits, length);
        Integer result;
        while (length > 63) {
            auto parts = take(numbers::divmod(value, radix, context));
            result.low.push_back(static_cast<std::int32_t>(
                take(lmcas::detail::number(parts.remainder)->to_i64(execution))));
            value = std::move(parts.quotient);
            length -= 31;
        }
        result.high = take(lmcas::detail::number(value)->to_i64(execution));
        return result;
    };
    // A strict upper bound 2^b on the coefficient 1-norm.
    const auto norm_bits = [](std::size_t bits, std::size_t count) {
        for (; count > 1; count = (count + 1) / 2) ++bits;
        return bits;
    };
    std::vector<std::vector<Integer>> rows;
    const auto append = [&](const Coefficients &values) {
        auto &row = rows.emplace_back();
        row.reserve(values.size());
        std::size_t bits = 0;
        for (const auto &v : values) row.push_back(split(v, bits));
        return norm_bits(bits, row.size());
    };
    const auto divisor_bits = append(work.primitive(work.convolution(p, {scale}), CoefficientDomain::Integer));
    auto height = append(work.convolution(r.derivative, {scale}));
    for (const auto &n : r.numerators) height = std::max(height, append(work.convolution(n, {scale})));

    // Transpose the sparse support. A homogeneous product contributes to
    // every equation in its column, including powers of the common divisor.
    using Powers = std::vector<std::size_t>;
    std::map<Powers, std::vector<std::pair<std::size_t, Integer>>> terms;
    std::vector<std::size_t> bounds;
    std::size_t bound = 0;
    for (const auto &generator : generators) {
        const auto row = source.input(generator);
        if (row.empty()) continue;
        const auto degree = work.exponent_size(source.degree(row.front().powers));
        if (!degree) return false;
        source.storage(source.product(row.size(), degree));
        auto common = work.one();
        for (const auto &term : row) include(common, term.coefficient);
        std::size_t bits = 0;
        for (const auto &term : row) {
            Powers indices(degree, 1);
            auto end = indices.end();
            for (std::size_t j = term.powers.size(); j-- > 0;) {
                const auto count = work.exponent_size(source.power_at(term.powers, j));
                end -= count;
                std::fill_n(end, count, j + 2);
            }
            terms[std::move(indices)].emplace_back(bounds.size(),
                split(take(multiply(common, term.coefficient, context)), bits));
        }
        // H = (s P')^degree F(N/P') has integer coefficients. Each pseudo-
        // division step by A = primitive(P) multiplies its 1-norm by at
        // most ||A||_1, including the cancelled leading term's contribution.
        const auto length = work.product(degree, dimension - 1);
        const auto divisions = length >= dimension ? length - dimension + 1 : 0;
        bounds.push_back(work.sum(norm_bits(bits, row.size()),
            work.sum(work.product(degree, height), work.product(divisions, divisor_bits))));
        bound = std::max(bound, bounds.back());
    }
    source.storage(source.product(bounds.size(), dimension));
    std::vector<Vector> inputs(rows.size()), sums(bounds.size(), Vector(dimension));
    // Sorted support visits all uses of a prefix together. Only keep the
    // current path, and reuse its buffers for the next monomial and prime.
    std::vector<Vector> products;
    std::uint64_t after = 1u << 30;
    for (std::size_t proved = 0; proved < bound;) {
        const auto prime = take(next_prime(after, context));
        if (!prime || *prime >= (1u << 31)) return false;
        after = *prime;
        PrimeField field(static_cast<Word>(after), context);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            auto &v = inputs[i];
            v.clear();
            for (const auto &x : rows[i]) {
                source.step(1 + x.low.size());
                v.push_back(x.reduce(field.p));
            }
        }
        auto &a = inputs.front();
        if (!a.back()) continue;
        if (a.back() != 1) {
            const auto inverse = field.inverse(a.back());
            for (auto &v : a) v = field.product(v, inverse);
        }
        const Powers *previous = nullptr;
        for (const auto &[powers, column] : terms) {
            const Vector *value = nullptr;
            for (const auto &[i, coefficient] : column) {
                if (proved >= bounds[i]) continue;
                source.step(1 + coefficient.low.size());
                const auto c = coefficient.reduce(field.p);
                if (!c) continue;
                if (!value) {
                    if (products.size() < powers.size() - 1) {
                        source.storage(source.product(powers.size() - 1, dimension));
                        products.resize(powers.size() - 1);
                    }
                    std::size_t shared = 0;
                    while (previous && shared < powers.size() && shared < previous->size() &&
                           powers[shared] == (*previous)[shared]) ++shared;
                    value = shared > 1 ? &products[shared - 2] : &inputs[powers.front()];
                    for (std::size_t k = std::max<std::size_t>(1, shared); k < powers.size(); ++k) {
                        field.multiply_mod(products[k - 1], *value, inputs[powers[k]], a);
                        value = &products[k - 1];
                    }
                    previous = &powers;
                }
                field.accumulate(sums[i], *value, c);
            }
        }
        for (const auto &sum : sums)
            if (std::any_of(sum.begin(), sum.end(), [](Word x) { return x != 0; })) return false;
        // Every coefficient of the integer pseudo-remainder is divisible
        // by all these distinct primes. Their product exceeds its bound.
        proved += 30;
    }
    // The last numerator recovers T by construction. Its D distinct
    // values give D distinct zeros, exhausting the quotient.
    return true;
}
} // namespace

std::optional<Univariate> reconstruct(Quotient &space, SparseWork &source,
    const std::vector<Polynomial> &basis, const std::vector<Expression> &generators,
    const std::vector<Expression> &variables) {
    auto &context = source.context();
    const auto size = space.standard.size();
    // The leading monomials and hence D are fixed over Q. A full power
    // basis with square-free relation modulo p certifies a nonzero Krylov
    // determinant and discriminant over Q when all used columns specialize.
    if (context.budget().max_integer_bits < 62 || size >= (1u << 30)) return std::nullopt;
    const auto table = source.product(size, source.sum(size, size));
    if (table > context.budget().max_expansion_terms || table > context.budget().max_output_nodes)
        return std::nullopt;
    PolynomialWork work(variables.back(), CoefficientDomain::Rational, context);
    Vector weights(variables.size());
    auto modulus = work.one();
    auto lift = work.blank(work.product(size, variables.size()));
    std::uint64_t after = 1u << 30;
    std::size_t accepted = 0, failures = 0;
    for (;;) {
        const auto prime = take(next_prime(after, context));
        if (!prime || *prime >= (1u << 31)) return std::nullopt;
        after = *prime;
        LMCAS_PROFILE_COUNT(ModularPrime);
        PrimeField field(static_cast<Word>(after), context);
        if (!accepted) {
            std::fill(weights.begin(), weights.end(), 0);
            weights.back() = 1;
        }
        Vector image;
        try {
            image = Image(space, source, basis, field).compute(weights, !accepted);
        } catch (const BadImage &) {
            LMCAS_PROFILE_COUNT(ModularBadPrime);
            // Retry an unlucky specialization once, then use triangular rows.
            if (++failures == 2) return std::nullopt;
            continue;
        }
        failures = 0;
        if (accepted >= context.budget().max_integer_bits / 31) return std::nullopt;
        combine(lift, modulus, image, field, work);
        ++accepted;
        if (accepted & (accepted - 1)) continue;
        auto candidate = recover(lift, modulus, weights, size, work);
        if (!candidate) {
            LMCAS_PROFILE_COUNT(ModularReconstructionMiss);
            continue;
        }
        if (certify(*candidate, size, generators, source, work)) return candidate;
        LMCAS_PROFILE_COUNT(ModularVerificationReject);
    }
}

} // namespace lmcas::algebra::ideals_detail
