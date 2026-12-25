#include "ideal_algorithms.hpp"

#include <map>

namespace lmcas::algebra::ideals_detail {
namespace {
using namespace sparse_detail;

class F5Work : public SparseWork {
    struct Label {
        std::size_t generator;
        Monomial signature;
        std::uint64_t support;
    };
    struct Pair {
        std::size_t i, j;
        Monomial common;
    };
    struct Earlier {
        SparseWork &work;
        bool operator()(const Monomial &a, const Monomial &b) const { return work.compare(a, b) < 0; }
    };

    std::vector<Polynomial> basis_;
    std::vector<Label> labels_;
    // Position over term: only the current generator has outstanding signatures.
    std::size_t first_ = 0;
    std::map<Monomial, Pair, Earlier> pending_{Earlier{*this}};
    std::vector<Monomial> syzygies_;

    const Monomial &leading(std::size_t i) const { return basis_[i].front().powers; }

    bool principal(const Monomial &signature) {
        // For g in the earlier ideal, g e_k - f_k rep(g) has signature LM(g) e_k.
        const auto mask = support(signature);
        for (std::size_t i = 0; i < first_; ++i) {
            step();
            if (!(labels_[i].support & ~mask) && divides(leading(i), signature)) return true;
        }
        return false;
    }
    bool rewritable(const Monomial &signature, const Pair &pair) {
        // Prefer the representative of this signature with the smallest lifted
        // leading monomial. After scaling, the difference has lower signature.
        for (std::size_t i = first_; i < basis_.size(); ++i) {
            step();
            if (i == pair.i || i == pair.j || !divides(labels_[i].signature, signature)) continue;
            auto shift = difference(signature, labels_[i].signature);
            if (compare(shifted(leading(i), shift), pair.common) < 0) return true;
        }
        return false;
    }
    void schedule(std::size_t i, std::size_t j) {
        step();
        if (!(labels_[i].support & labels_[j].support)) {
            LMCAS_PROFILE_COUNT(SPairProductSkip);
            return;
        }
        if (basis_[i].size() == 1 && basis_[j].size() == 1) {
            LMCAS_PROFILE_COUNT(SPairSyzygySkip);
            return;
        }
        auto common = lcm(leading(i), leading(j));
        auto signature = shifted(labels_[j].signature, difference(common, leading(j)));
        if (labels_[i].generator == labels_[j].generator) {
            auto other = shifted(labels_[i].signature, difference(common, leading(i)));
            const auto c = compare(signature, other);
            if (!c) {
                // Singular pair: neither side can regularly reduce the other.
                LMCAS_PROFILE_COUNT(SPairRewriteSkip);
                return;
            }
            if (c < 0) signature = std::move(other);
        }
        if (principal(signature)) {
            LMCAS_PROFILE_COUNT(SPairSyzygySkip);
            return;
        }
        auto pos = pending_.lower_bound(signature);
        if (pos != pending_.end() && compare(pos->first, signature) == 0) {
            LMCAS_PROFILE_COUNT(SPairRewriteSkip);
            if (compare(common, pos->second.common) < 0) pos->second = {i, j, std::move(common)};
            return;
        }
        extent(product(sum(pending_.size(), 1), sum(product(2, variables_.size()), 2)));
        pending_.emplace_hint(pos, std::move(signature), Pair{i, j, std::move(common)});
    }
    void extend(std::size_t generator, Monomial signature, Polynomial polynomial) {
        monic(polynomial);
        const auto j = basis_.size();
        storage(sum(j, 1));
        labels_.push_back({generator, std::move(signature), support(polynomial.front().powers)});
        basis_.push_back(std::move(polynomial));
        if (!labels_.back().support) {
            LMCAS_PROFILE_ADD(SPairUnitSkip, pending_.size());
            pending_.clear();
            return;
        }
        LMCAS_PROFILE_ADD(SPairCandidate, j);
        for (std::size_t i = 0; i < j; ++i) schedule(i, j);
    }
    Polynomial reduce(const Pair &pair, const Monomial &signature) {
        auto value = s_pair(basis_[pair.i], basis_[pair.j], pair.common);
        Polynomial scratch, result;

        std::size_t begin = 0;
        while (begin < value.size()) {
            auto &term = value[begin++];
            const auto mask = support(term.powers);
            std::size_t i = 0;
            for (; i < basis_.size(); ++i) {
                step();
                if ((labels_[i].support & ~mask) || !divides(leading(i), term.powers)) continue;
                if (i < first_ && basis_[i].size() == 1) break;
                auto shift = difference(term.powers, leading(i));
                if (i >= first_ && compare(shifted(labels_[i].signature, shift), signature) >= 0) continue;
                if (basis_[i].size() > 1) {
                    add_multiple(value, begin, basis_[i], 1, shift, take(negate(term.coefficient, context())), scratch);
                    begin = 0;
                }
                break;
            }
            if (i == basis_.size()) push_term(result, std::move(term));
        }
        return result;
    }
public:
    using SparseWork::SparseWork;

    std::vector<Polynomial> build(const std::vector<Expression> &generators) {
        storage(generators.size());
        for (std::size_t k = 0; k < generators.size(); ++k) {
            auto polynomial = input(generators[k]);
            // A unit finishes the ideal, but later inputs still need recognition.
            if (polynomial.empty() || (!labels_.empty() && !labels_.back().support)) continue;
            // Every multiple of a previous position is smaller than e_k.
            polynomial = remainder(std::move(polynomial), basis_);
            if (polynomial.empty()) continue;
            first_ = basis_.size();
            syzygies_.clear();
            extend(k, identity(), std::move(polynomial));
            while (!pending_.empty()) {
                step();
                auto node = pending_.extract(pending_.begin());
                auto &signature = node.key();
                if (std::any_of(syzygies_.begin(), syzygies_.end(), [&](const Monomial &s) {
                    step(); return divides(s, signature);
                })) {
                    LMCAS_PROFILE_COUNT(SPairSyzygySkip);
                    continue;
                }
                if (rewritable(signature, node.mapped())) {
                    LMCAS_PROFILE_COUNT(SPairRewriteSkip);
                    continue;
                }
                auto result = reduce(node.mapped(), signature);
                LMCAS_PROFILE_COUNT(SPairReduction);
                if (result.empty()) {
                    LMCAS_PROFILE_COUNT(SPairZero);
                    extent(product(sum(syzygies_.size(), 1), variables_.size()));
                    syzygies_.push_back(std::move(signature));
                } else extend(k, std::move(signature), std::move(result));
            }
        }
        return std::move(basis_);
    }
};
} // namespace

std::vector<sparse_detail::Polynomial> f5(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return F5Work(variables, order, context).build(generators);
}

} // namespace lmcas::algebra::ideals_detail
