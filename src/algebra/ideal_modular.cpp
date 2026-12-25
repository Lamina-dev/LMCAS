#include "ideal_algorithms.hpp"

#include <lmcas/modular.hpp>

#include <iterator>
#include <map>

namespace lmcas::algebra::ideals_detail {
namespace {
using namespace sparse_detail;

class ModularWork : public SparseWork {
    // Component zero is the polynomial; component i+1 multiplies generator i.
    // Every row operation acts on the polynomial and its certificate together.
    struct Key {
        std::size_t component;
        Monomial powers;
    };
    struct Earlier {
        ModularWork *work;
        bool operator()(const Key &a, const Key &b) const {
            if (a.component != b.component) return a.component < b.component;
            return work->compare(a.powers, b.powers) > 0;
        }
    };
    using Terms = std::map<Key, Residue, Earlier>;
    struct Row {
        std::size_t position;
        Terms terms;
        const Monomial &lead() const { return terms.begin()->first.powers; }
    };
    using Image = std::vector<Row>;
    using Basis = std::vector<Polynomial>;

    // The caller handles the leading term, which cancels in both a reduction
    // and an S-pair. All remaining keys follow it in the same order after shift.
    void add_tail(Terms &target, const Row &row, const Monomial &shift, const Residue &scale) {
        const bool unit = !compare(scale.value(), one_);
        for (auto it = std::next(row.terms.begin()); it != row.terms.end(); ++it) {
            step();
            auto value = unit ? it->second : take(multiply(it->second, scale, context()));
            const auto &key = it->first;
            auto [pos, inserted] = target.try_emplace(Key{key.component, shifted(key.powers, shift)}, std::move(value));
            if (inserted) {
                extent(product(target.size(), sum(variables_.size(), 2)));
                LMCAS_PROFILE_PEAK(PolynomialPeakTerms, target.size());
            } else {
                pos->second = take(add(pos->second, value, context()));
                if (zero(pos->second.value())) target.erase(pos);
            }
        }
    }
    bool extend(Image &basis, Row row) {
        auto &terms = row.terms;
        for (auto it = terms.begin(); it != terms.end() && !it->first.component;) {
            step();
            auto divisor = std::find_if(basis.begin(), basis.end(), [&](const Row &other) {
                return divides(other.lead(), it->first.powers);
            });
            if (divisor == basis.end()) {
                ++it;
                continue;
            }
            add_tail(terms, *divisor, difference(it->first.powers, divisor->lead()), take(negate(it->second, context())));
            it = terms.erase(it);
        }
        if (terms.empty() || terms.begin()->first.component) return false;
        if (compare(terms.begin()->second.value(), one_)) {
            auto scale = take(inverse(terms.begin()->second, context()));
            for (auto &term : terms) term.second = take(multiply(term.second, scale, context()));
        }
        LMCAS_PROFILE_ADD(SPairCandidate, basis.size());
        storage(sum(basis.size(), 1));
        basis.push_back(std::move(row));
        return true;
    }
    Image image(const Basis &generators, const Expression &prime) {
        Image basis;
        const auto one = take(residue(one_, prime, context()));
        const auto minus_one = take(negate(one, context()));
        std::size_t position = 0;
        for (std::size_t i = 0; i < generators.size(); ++i) {
            position = sum(position, 1);
            Row row{position, Terms(Earlier{this})};
            storage(product(sum(generators[i].size(), 1), sum(variables_.size(), 2)));
            for (const auto &term : generators[i]) {
                auto parts = take(numbers::rational_parts(term.coefficient, context()));
                auto value = take(residue(parts.numerator, prime, context()));
                if (compare(parts.denominator, one_)) {
                    auto denominator = take(residue(parts.denominator, prime, context()));
                    if (zero(denominator.value())) return {};
                    value = take(divide(value, denominator, context()));
                }
                if (zero(value.value())) {
                    if (row.terms.empty()) return {};
                    continue;
                }
                row.terms.emplace_hint(row.terms.end(), Key{0, copy(term.powers)}, std::move(value));
            }
            row.terms.emplace_hint(row.terms.end(), Key{position, identity()}, one);
            extend(basis, std::move(row));
        }
        for (std::size_t j = 1; j < basis.size(); ++j) {
            for (std::size_t i = 0; i < j; ++i) {
                position = sum(position, 1);
                const auto &a = basis[i].lead(), &b = basis[j].lead();
                std::size_t k = 0;
                while (k < a.size() && (zero(a, k) || zero(b, k))) ++k;
                if (k == a.size()) {
                    LMCAS_PROFILE_COUNT(SPairProductSkip);
                    continue;
                }
                auto common = lcm(a, b);
                // In this enumeration both edges through k < i are complete.
                for (k = 0; k < i; ++k) if (divides(basis[k].lead(), common)) break;
                if (k < i) {
                    LMCAS_PROFILE_COUNT(SPairChainSkip);
                    continue;
                }
                Row row{position, Terms(Earlier{this})};
                add_tail(row.terms, basis[i], difference(common, a), one);
                add_tail(row.terms, basis[j], difference(common, b), minus_one);
                LMCAS_PROFILE_COUNT(SPairReduction);
                if (!extend(basis, std::move(row))) LMCAS_PROFILE_COUNT(SPairZero);
            }
        }
        return basis;
    }
    // Compare the full pivot trace, not just the final leading ideal. Until
    // the first lost pivot, monic division commutes with specialization. That
    // pivot can only drop or vanish. Thus a later good prime displaces an
    // unlucky initial trace, and matching good traces lift the same certificate.
    int pattern(const Image &a, const Image &b) {
        for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
            step();
            if (a[i].position != b[i].position) return a[i].position < b[i].position ? 1 : -1;
            if (auto c = compare(a[i].lead(), b[i].lead())) return c;
        }
        return (a.size() > b.size()) - (a.size() < b.size());
    }
    void combine(Image &lift, Image &next) {
        auto left_zero = take(residue(zero_, lift.front().terms.begin()->second.modulus(), context()));
        auto right_zero = take(residue(zero_, next.front().terms.begin()->second.modulus(), context()));
        const auto one = take(crt(lift.front().terms.begin()->second, next.front().terms.begin()->second, context()));
        for (std::size_t i = 0; i < lift.size(); ++i) {
            auto &left = lift[i].terms, &right = next[i].terms;
            auto a = left.begin(), b = right.begin();
            auto earlier = left.key_comp();
            // A tail or certificate coefficient can vanish at just one prime.
            while (a != left.end() || b != right.end()) {
                step();
                if (b == right.end() || (a != left.end() && earlier(a->first, b->first))) {
                    a->second = take(crt(a->second, right_zero, context()));
                    ++a;
                } else if (a == left.end() || earlier(b->first, a->first)) {
                    extent(product(sum(left.size(), 1), sum(variables_.size(), 2)));
                    auto node = right.extract(b++);
                    node.mapped() = take(crt(left_zero, node.mapped(), context()));
                    left.insert(a, std::move(node));
                } else {
                    a->second = !compare(a->second.value(), one_) && !compare(b->second.value(), one_)
                        ? one : take(crt(a->second, b->second, context()));
                    ++a;
                    ++b;
                }
            }
        }
    }
    bool verify(const Basis &basis, const Basis &generators) {
        for (const auto &generator : generators)
            if (!remainder(copy(generator), basis).empty()) return false;
        for (std::size_t j = 1; j < basis.size(); ++j) {
            for (std::size_t i = 0; i < j; ++i) {
                const auto &a = basis[i], &b = basis[j];
                auto common = lcm(a.front().powers, b.front().powers);
                if (!remainder(s_pair(a, b, common), basis).empty()) return false;
            }
        }
        return true;
    }
    std::optional<Basis> reconstruct(const Image &lift, const Basis &generators) {
        Basis basis;
        storage(lift.size());
        basis.reserve(lift.size());
        Polynomial scratch;
        for (const auto &row : lift) {
            Polynomial polynomial, combination;
            for (const auto &[key, residue] : row.terms) {
                auto value = !compare(residue.value(), one_) ? std::optional<Expression>{one_}
                    : take(reconstruct_rational(residue, context()));
                if (!value) {
                    LMCAS_PROFILE_COUNT(ModularReconstructionMiss);
                    return std::nullopt;
                }
                LMCAS_PROFILE_COEFFICIENT(*value);
                if (!key.component) push_term(polynomial, {copy(key.powers), std::move(*value)});
                else add_multiple(combination, 0, generators[key.component - 1], 0, key.powers, *value, scratch);
            }
            if (!std::equal(polynomial.begin(), polynomial.end(), combination.begin(), combination.end(),
                [&](const Term &a, const Term &b) {
                    return !compare(a.powers, b.powers) && !compare(a.coefficient, b.coefficient);
                })) {
                LMCAS_PROFILE_COUNT(ModularVerificationReject);
                return std::nullopt;
            }
            basis.push_back(std::move(polynomial));
        }
        if (!verify(basis, generators)) {
            LMCAS_PROFILE_COUNT(ModularVerificationReject);
            return std::nullopt;
        }
        return basis;
    }
public:
    using SparseWork::SparseWork;
    Basis build(const std::vector<Expression> &input_generators) {
        storage(input_generators.size());
        Basis generators;
        for (const auto &expression : input_generators) {
            auto polynomial = input(expression);
            if (!polynomial.empty()) generators.push_back(std::move(polynomial));
        }
        if (generators.empty()) return {};
        Image lift;
        std::size_t primes = 0;
        std::uint64_t after = 65536;
        for (;;) {
            auto prime = take(next_prime(after, context()));
            if (!prime) throw Failure{ErrorCode::NumericalRange, "admissible word primes exhausted"};
            after = *prime;
            LMCAS_PROFILE_COUNT(ModularPrime);
            auto next = image(generators, take(numbers::from_unsigned(after, context())));
            if (next.empty()) {
                LMCAS_PROFILE_COUNT(ModularBadPrime);
                continue;
            }
            const auto order = pattern(next, lift);
            if (order < 0) {
                LMCAS_PROFILE_COUNT(ModularPatternReject);
                continue;
            }
            if (order > 0) {
                LMCAS_PROFILE_ADD(ModularPatternReject, primes);
                lift = std::move(next);
                primes = 1;
            } else {
                combine(lift, next);
                primes = sum(primes, 1);
            }
            if (auto result = reconstruct(lift, generators)) return std::move(*result);
        }
    }
};
} // namespace

std::vector<sparse_detail::Polynomial> modular(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return ModularWork(variables, order, context).build(generators);
}

} // namespace lmcas::algebra::ideals_detail
