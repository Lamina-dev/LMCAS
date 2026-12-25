#include "ideal_algorithms.hpp"

#include <map>

namespace lmcas::algebra::ideals_detail {
namespace {
using namespace sparse_detail;

class F4Work : public SparseWork {
    struct Pair {
        std::size_t i, j;
        Monomial common;
        Expression sugar;
    };
    struct Later {
        F4Work &work;
        bool operator()(const Pair &a, const Pair &b) const {
            if (const auto c = work.compare(a.sugar, b.sugar)) return c > 0;
            if (const auto c = work.compare(a.common, b.common)) return c > 0;
            return a.j != b.j ? a.j > b.j : a.i > b.i;
        }
    };
    std::vector<Polynomial> basis_;
    std::vector<Reducer> reducers_;
    std::vector<Pair> pending_;

    void extend(Polynomial polynomial, Expression sugar) {
        const auto &lead = polynomial.front().powers;
        const auto mask = support(lead);
        if (!mask) {
            basis_.clear();
            reducers_.clear();
            pending_.clear();
        }
        const auto j = basis_.size();
        storage(sum(j, 1));
        reducers_.push_back({take(subtract(sugar, degree(lead), context())), mask});
        LMCAS_PROFILE_ADD(SPairCandidate, j);
        for (std::size_t i = 0; i < j; ++i) {
            step();
            if (!(reducers_[i].support & mask)) {
                LMCAS_PROFILE_COUNT(SPairProductSkip);
                continue;
            }
            auto common = lcm(basis_[i].front().powers, lead);
            const auto &lift = compare(reducers_[i].excess, reducers_[j].excess) > 0 ?
                reducers_[i].excess : reducers_[j].excess;
            auto weight = take(add(degree(common), lift, context()));
            extent(product(sum(pending_.size(), 1), sum(variables_.size(), 3)));
            pending_.push_back({i, j, std::move(common), std::move(weight)});
            std::push_heap(pending_.begin(), pending_.end(), Later{*this});
        }
        basis_.push_back(std::move(polynomial));
    }

    struct Column;
    struct Entry { Column *column; Expression coefficient; };
    using Row = std::vector<Entry>;
    struct Pivot { Row tail; Expression sugar; bool fresh; };
    struct Column {
        const Monomial *powers;
        std::size_t index;
        std::optional<Pivot> pivot;
    };

    void eliminate(Row source, Expression sugar, std::size_t &slots) {
        const auto earlier = [](const Column *a, const Column *b) { return a->index < b->index; };
        std::map<Column *, Expression, decltype(earlier)> row(earlier);
        extent(sum(slots, source.size()));
        for (auto &entry : source) {
            step();
            row.emplace_hint(row.end(), entry.column, std::move(entry.coefficient));
        }
        for (auto it = row.begin(); it != row.end();) {
            step();
            const auto &pivot = it->first->pivot;
            if (!pivot) { ++it; continue; }
            if (compare(pivot->sugar, sugar) > 0) sugar = pivot->sugar;
            for (const auto &entry : pivot->tail) {
                step();
                auto value = take(multiply(it->second, entry.coefficient, context()));
                LMCAS_PROFILE_COEFFICIENT(value);
                auto pos = row.lower_bound(entry.column);
                if (pos == row.end() || pos->first != entry.column) {
                    extent(sum(slots, sum(row.size(), 1)));
                    row.emplace_hint(pos, entry.column, take(negate(value, context())));
                } else {
                    pos->second = take(subtract(pos->second, value, context()));
                    LMCAS_PROFILE_COEFFICIENT(pos->second);
                    if (zero(pos->second)) row.erase(pos);
                }
                LMCAS_PROFILE_PEAK(PolynomialPeakTerms, row.size());
            }
            // Every pivot tail lies strictly to the right, including new fill.
            it = row.erase(it);
        }
        if (row.empty()) {
            slots -= source.size();
            LMCAS_PROFILE_COUNT(SPairZero);
            return;
        }
        auto *column = row.begin()->first;
        auto scale = std::move(row.begin()->second);
        row.erase(row.begin());
        const bool unit = compare(scale, one_) == 0;
        // Reuse the input buffer for the normalized tail. During growth both
        // buffers and the elimination workspace are live.
        if (row.size() > source.size()) {
            extent(sum(slots, product(2, row.size())));
            slots = sum(slots, row.size() - source.size());
        }
        source.clear();
        source.reserve(row.size());
        for (auto &[key, coefficient] : row) {
            step();
            if (!unit) coefficient = take(divide(coefficient, scale, context()));
            LMCAS_PROFILE_COEFFICIENT(coefficient);
            source.push_back({key, std::move(coefficient)});
        }
        column->pivot = Pivot{std::move(source), std::move(sugar), true};
    }

    void batch() {
        const auto sugar = pending_.front().sugar;
        const auto greater = [&](const Monomial &a, const Monomial &b) { return compare(a, b) > 0; };
        std::map<Monomial, Column, decltype(greater)> columns(greater);
        std::vector<Row> rows;
        std::size_t slots = 0;
        const auto charge = [&](std::size_t size) {
            slots = sum(slots, size);
            extent(slots);
        };
        const auto column = [&](Monomial powers) {
            auto [it, inserted] = columns.try_emplace(std::move(powers));
            if (inserted) {
                charge(sum(variables_.size(), 1));
                it->second.powers = &it->first;
            }
            return &it->second;
        };
        do {
            step();
            std::pop_heap(pending_.begin(), pending_.end(), Later{*this});
            const auto &pair = pending_.back();
            auto polynomial = s_pair(basis_[pair.i], basis_[pair.j], pair.common);
            pending_.pop_back();
            LMCAS_PROFILE_COUNT(SPairReduction);
            if (polynomial.empty()) {
                LMCAS_PROFILE_COUNT(SPairZero);
                continue;
            }
            charge(sum(polynomial.size(), 1));
            auto &row = rows.emplace_back();
            row.reserve(polynomial.size());
            for (auto &term : polynomial)
                row.push_back({column(std::move(term.powers)), std::move(term.coefficient)});
            LMCAS_PROFILE_COUNT(MatrixRows);
        } while (!pending_.empty() && !compare(sugar, pending_.front().sugar));

        // A shifted reducer introduces only smaller monomials. One descending
        // traversal closes the column set and fixes the sparse matrix order.
        std::size_t index = 0;
        for (auto &[powers, col] : columns) {
            col.index = index++;
            const auto mask = support(powers);
            for (std::size_t i = 0; i < basis_.size(); ++i) {
                step();
                const auto &divisor = basis_[i];
                if ((reducers_[i].support & ~mask) || !divides(divisor.front().powers, powers)) continue;
                charge(divisor.size());
                Row tail;
                if (divisor.size() > 1) {
                    auto shift = difference(powers, divisor.front().powers);
                    tail.reserve(divisor.size() - 1);
                    for (std::size_t k = 1; k < divisor.size(); ++k)
                        tail.push_back({column(shifted(divisor[k].powers, shift)), divisor[k].coefficient});
                }
                auto lift = take(add(degree(powers), reducers_[i].excess, context()));
                col.pivot = Pivot{std::move(tail), std::move(lift), false};
                LMCAS_PROFILE_COUNT(MatrixRows);
                break;
            }
        }
        for (auto &row : rows) eliminate(std::move(row), sugar, slots);
        if (!columns.empty() && columns.rbegin()->second.pivot && !support(columns.rbegin()->first)) {
            extend(constant(one_), sugar);
            return;
        }
        for (auto &[powers, col] : columns) {
            step();
            if (!col.pivot || !col.pivot->fresh) continue;
            Polynomial polynomial;
            push_term(polynomial, {copy(powers), one_});
            for (auto &entry : col.pivot->tail)
                push_term(polynomial, {copy(*entry.column->powers), std::move(entry.coefficient)});
            extend(std::move(polynomial), std::move(col.pivot->sugar));
        }
    }
public:
    using SparseWork::SparseWork;
    std::vector<Polynomial> run(const std::vector<Expression> &generators) {
        storage(generators.size());
        for (const auto &generator : generators) {
            auto polynomial = input(generator);
            if (polynomial.empty()) continue;
            Sugar sugar{total_degree(polynomial), reducers_};
            polynomial = remainder(std::move(polynomial), basis_, basis_.size(), &sugar);
            if (polynomial.empty()) continue;
            monic(polynomial);
            extend(std::move(polynomial), std::move(sugar.degree));
        }
        while (!pending_.empty()) batch();
        return std::move(basis_);
    }
};
} // namespace

std::vector<sparse_detail::Polynomial> f4(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return F4Work(variables, order, context).run(generators);
}

} // namespace lmcas::algebra::ideals_detail
