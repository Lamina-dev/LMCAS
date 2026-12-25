#include <lmcas/ideals.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/rules.hpp>

#include <map>

#include "core/profile.hpp"
#include "ideal_algorithms.hpp"
#include "quotient.hpp"
#include "semantics/internal.hpp"

namespace lmcas::algebra {
namespace ideals_detail {
using sparse_detail::Monomial;
using sparse_detail::Polynomial;
struct BasisData {
    std::vector<Expression> variables;
    MonomialOrder order;
    bool reduced;
    std::vector<Expression> expressions;
    std::vector<Polynomial> polynomials;
    mutable std::shared_ptr<Quotient> quotient;
};
struct BasisAccess {
    static const BasisData &get(const GroebnerBasis &basis) {
        if (!basis) throw Failure{ErrorCode::InvalidArgument, "moved-from Groebner basis"};
        return *basis.data_;
    }
    static GroebnerBasis make(BasisData data) {
        return GroebnerBasis(std::make_shared<const BasisData>(std::move(data)));
    }
};
} // namespace ideals_detail

const std::vector<Expression> &GroebnerBasis::variables() const noexcept { return data_->variables; }
const std::vector<Expression> &GroebnerBasis::polynomials() const noexcept { return data_->expressions; }
MonomialOrder GroebnerBasis::order() const noexcept { return data_->order; }

namespace {
using namespace ideals_detail;
using namespace sparse_detail;

class IdealWork : public SparseWork {
public:
    using SparseWork::SparseWork;
    struct Pair {
        std::size_t i, j;
        Monomial common;
        Expression sugar;
    };
    bool coprime(const Monomial &a, const Monomial &b) {
        for (std::size_t i = 0; i < a.size(); ++i)
            if (!zero(a, i) && !zero(b, i)) return false;
        return true;
    }
    // Both arguments already divide the bound.
    bool smaller_lcm(const Monomial &a, const Monomial &b, const Monomial &bound) {
        for (std::size_t i = 0; i < a.size(); ++i) {
            step();
            if (compare(a, bound, i) < 0 && compare(b, bound, i) < 0) return true;
        }
        return false;
    }
    void append(std::vector<Polynomial> &basis, Polynomial polynomial) {
        storage(sum(basis.size(), 1));
        basis.push_back(std::move(polynomial));
    }
    std::vector<Polynomial> buchberger(const std::vector<Expression> &generators) {
        LMCAS_PROFILE_COUNT(BasisBuild);
        storage(generators.size());
        std::vector<Polynomial> basis;
        // Basis indices never change. Excess is the sugar degree minus the leading degree.
        std::vector<Reducer> reducers;
        std::vector<Pair> pending;
        std::vector<std::vector<bool>> complete;
        const auto leading = [&](std::size_t i) -> const Monomial & { return basis[i].front().powers; };
        const auto done = [&](std::size_t i, std::size_t j) -> bool {
            return complete[std::max(i, j)][std::min(i, j)];
        };
        const auto later = [&](const Pair &a, const Pair &b) {
            if (const auto c = compare(a.sugar, b.sugar)) return c > 0;
            if (const auto c = compare(a.common, b.common)) return c > 0;
            return a.j != b.j ? a.j > b.j : a.i > b.i;
        };
        const auto extend = [&](Polynomial polynomial, Expression sugar) {
            const auto j = basis.size();
            monic(polynomial);
            append(basis, std::move(polynomial));
            const auto &lead = leading(j);
            reducers.push_back({take(subtract(sugar, degree(lead), context())), support(lead)});
            LMCAS_PROFILE_ADD(SPairCandidate, j);
            extent(product(j, sum(j, 1)) / 2);
            step(j);
            complete.emplace_back(j, false);

            // Gebauer–Möller: replace an old pair only by two strictly smaller LCMs.
            // Such deletions are not completed reductions for the chain criterion.
            const auto end = std::remove_if(pending.begin(), pending.end(), [&](const Pair &pair) {
                step();
                return divides(lead, pair.common) && smaller_lcm(leading(pair.i), lead, pair.common) &&
                    smaller_lcm(leading(pair.j), lead, pair.common);
            });
            if (end != pending.end()) {
                LMCAS_PROFILE_ADD(SPairGebauerMoellerSkip, pending.end() - end);
                pending.erase(end, pending.end());
                std::make_heap(pending.begin(), pending.end(), later);
            }
            for (std::size_t i = 0; i < j; ++i) {
                step();
                if (!(reducers[i].support & reducers[j].support) || (lead.size() > 64 && coprime(leading(i), lead))) {
                    LMCAS_PROFILE_COUNT(SPairProductSkip);
                    complete[j][i] = true;
                    continue;
                }
                auto common = lcm(leading(i), lead);
                // Keep minimal new LCMs, breaking ties by the older index.
                // The other edge (i,k) predates this insertion even on an LCM tie.
                std::size_t k = 0;
                for (; k < j; ++k) {
                    step();
                    if (k != i && divides(leading(k), common) &&
                        (k < i || smaller_lcm(leading(k), lead, common))) break;
                }
                if (k != j) {
                    LMCAS_PROFILE_COUNT(SPairGebauerMoellerSkip);
                    continue;
                }
                const auto &lift = compare(reducers[i].excess, reducers[j].excess) > 0 ?
                    reducers[i].excess : reducers[j].excess;
                auto weight = take(add(degree(common), lift, context()));
                extent(product(sum(pending.size(), 1), sum(variables_.size(), 3)));
                pending.push_back({i, j, std::move(common), std::move(weight)});
                std::push_heap(pending.begin(), pending.end(), later);
            }
        };
        // Parse every generator even if an earlier one already generates the unit ideal.
        for (const auto &generator : generators) {
            auto polynomial = input(generator);
            if (polynomial.empty()) continue;
            Sugar sugar{total_degree(polynomial), reducers};
            polynomial = remainder(std::move(polynomial), basis, basis.size(), &sugar);
            if (!polynomial.empty()) extend(std::move(polynomial), std::move(sugar.degree));
        }
        while (!pending.empty()) {
            step();
            std::pop_heap(pending.begin(), pending.end(), later);
            auto pair = std::move(pending.back());
            pending.pop_back();
            bool chain = false;
            for (std::size_t k = 0; k < basis.size(); ++k) {
                step();
                if (k != pair.i && k != pair.j && done(pair.i, k) && done(pair.j, k) &&
                    divides(leading(k), pair.common)) {
                    chain = true;
                    break;
                }
            }
            if (chain) {
                LMCAS_PROFILE_COUNT(SPairChainSkip);
                complete[pair.j][pair.i] = true;
                continue;
            }
            Sugar sugar{std::move(pair.sugar), reducers};
            auto polynomial = remainder(s_pair(basis[pair.i], basis[pair.j], pair.common), basis, basis.size(), &sugar);
            LMCAS_PROFILE_COUNT(SPairReduction);
            if (polynomial.empty()) LMCAS_PROFILE_COUNT(SPairZero);
            else extend(std::move(polynomial), std::move(sugar.degree));
            complete[pair.j][pair.i] = true;
        }
        return basis;
    }
    void sort_tail(Polynomial &row) {
        std::sort(row.begin() + 1, row.end(), [&](const Term &a, const Term &b) {
            return compare(a.powers, b.powers) > 0;
        });
    }
    void sort_rows(std::vector<Polynomial> &basis) {
        std::sort(basis.begin(), basis.end(), [&](const Polynomial &a, const Polynomial &b) {
            return compare(a.front().powers, b.front().powers) > 0;
        });
    }
    std::vector<Polynomial> reduced(const std::vector<Polynomial> &basis, bool reorder = false) {
        std::vector<Polynomial> minimal;
        for (std::size_t i = 0; i < basis.size(); ++i) {
            step();
            bool redundant = false;
            for (std::size_t j = 0; j < basis.size(); ++j) {
                step();
                if (j == i || !divides(basis[j].front().powers, basis[i].front().powers)) continue;
                if (j < i || compare(basis[j].front().powers, basis[i].front().powers) != 0) { redundant = true; break; }
            }
            if (redundant) continue;
            auto row = copy(basis[i]);
            if (reorder) sort_tail(row);
            append(minimal, std::move(row));
        }
        std::vector<Polynomial> result;
        for (std::size_t i = 0; i < minimal.size(); ++i) {
            step();
            auto polynomial = remainder(copy(minimal[i]), minimal, i);
            monic(polynomial); append(result, std::move(polynomial));
        }
        sort_rows(result);
        return result;
    }
    GroebnerBasis certify(std::vector<Polynomial> basis, bool reduced = false) {
        storage(basis.size()); storage(variables_.size());
        std::vector<Expression> expressions;
        expressions.reserve(basis.size());
        for (const auto &variable : variables_) output(variable);
        for (const auto &polynomial : basis) {
            step();
            auto value = expression(polynomial); output(value); expressions.push_back(std::move(value));
        }
        return BasisAccess::make({variables_, order_, reduced, std::move(expressions), std::move(basis), {}});
    }
    GroebnerBasis reuse(const GroebnerBasis &basis) {
        for (const auto &variable : basis.variables()) output(variable);
        for (const auto &polynomial : basis.polynomials()) output(polynomial);
        return basis;
    }
    void measure(const BasisData &basis) {
        storage(basis.polynomials.size());
        for (const auto &expression : basis.expressions) take(detail::measure(expression, execution_));
    }
    std::optional<std::vector<Expression>> coefficients(const BasisData &basis, std::size_t row, std::size_t axis) {
        take(detail::measure(basis.expressions[row], execution_));
        const auto &polynomial = basis.polynomials[row];
        const auto &lead = polynomial.front().powers;
        // In Lex a zero prefix on the lead holds throughout the row, and equal axis powers are adjacent.
        for (std::size_t i = 0; i < axis; ++i)
            if (!zero(lead, i)) return std::nullopt;
        const auto exponent = power_at(lead, axis);
        const auto *highest = detail::number(exponent);
        const auto bits = take(highest->bit_length(execution_));
        take(execution_.integer_bits(bits));
        if (bits > std::numeric_limits<std::size_t>::digits) return std::nullopt;
        auto index = static_cast<std::size_t>(take(highest->to_u64(execution_)));
        std::vector<Expression> result;
        if (index >= result.max_size()) return std::nullopt;
        const auto count = sum(index, 1);
        storage(count);
        result.assign(count, zero_);
        std::size_t begin = 0;
        for (;;) {
            const auto &powers = polynomial[begin].powers;
            auto end = begin + 1;
            while (end < polynomial.size() && compare(polynomial[end].powers, powers, axis) == 0) ++end;
            result[index] = expression(polynomial, begin, end, axis + 1);
            if (end == polynomial.size()) break;
            begin = end;
            index = static_cast<std::size_t>(take(detail::number(power_at(polynomial[begin].powers, axis))->to_u64(execution_)));
        }
        for (const auto &coefficient : result) output(coefficient);
        return result;
    }
    bool forbidden(const Monomial &monomial, const std::vector<Polynomial> &basis) {
        for (const auto &polynomial : basis) { step(); if (divides(polynomial.front().powers, monomial)) return true; }
        return false;
    }
    std::optional<Monomial> bounds(const std::vector<Polynomial> &basis) {
        auto result = identity();
        if (forbidden(result, basis)) return result;
        for (const auto &polynomial : basis) {
            step();
            std::optional<std::size_t> variable;
            bool pure = true;
            for (std::size_t i = 0; i < variables_.size(); ++i) {
                if (zero(polynomial.front().powers, i)) continue;
                if (variable) { pure = false; break; }
                variable = i;
            }
            if (pure && variable) {
                const auto i = *variable;
                const auto &powers = polynomial.front().powers;
                if (zero(result, i) || compare(powers, result, i) < 0) set_power(result, i, power_at(powers, i));
            }
        }
        for (std::size_t i = 0; i < result.size(); ++i) if (zero(result, i)) return std::nullopt;
        return result;
    }
    // Count boxes cut at leading exponents, rather than enumerating every standard monomial.
    Expression count(const Monomial &bounds, const std::vector<const Monomial *> &leading, std::size_t variable) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (variable == variables_.size()) return leading.empty() ? one_ : zero_;
        storage(sum(leading.size(), 2));
        const auto bound = power_at(bounds, variable);
        std::vector<Expression> cuts{zero_, bound};
        for (const auto *monomial : leading) {
            step();
            auto exponent = power_at(*monomial, variable);
            if (compare(exponent, zero_) > 0 && compare(exponent, bound) < 0) cuts.push_back(std::move(exponent));
        }
        std::sort(cuts.begin(), cuts.end(), [&](const Expression &a, const Expression &b) { return compare(a, b) < 0; });
        cuts.erase(std::unique(cuts.begin(), cuts.end(), [&](const Expression &a, const Expression &b) { return compare(a, b) == 0; }), cuts.end());
        auto result = zero_;
        for (std::size_t i = 1; i < cuts.size(); ++i) {
            step(); storage(leading.size());
            std::vector<const Monomial *> active;
            for (const auto *monomial : leading) {
                step(); if (compare(power_at(*monomial, variable), cuts[i - 1]) <= 0) active.push_back(monomial);
            }
            auto width = take(subtract(cuts[i], cuts[i - 1], context()));
            result = take(add(result, take(multiply(width, count(bounds, active, variable + 1), context())), context()));
        }
        return result;
    }
    QuotientDimension dimension(const std::vector<Polynomial> &basis) {
        auto limits = bounds(basis);
        if (!limits) return InfiniteQuotientDimension{};
        if (forbidden(identity(), basis)) return FiniteQuotientDimension{zero_};
        storage(basis.size());
        std::vector<const Monomial *> leading;
        for (const auto &polynomial : basis) { step(); leading.push_back(&polynomial.front().powers); }
        auto value = count(*limits, leading, 0); output(value);
        return FiniteQuotientDimension{std::move(value)};
    }
    struct Priority {
        std::vector<std::size_t> source, target;
    };
    Priority priority(const std::vector<Expression> &variables) {
        storage(sum(variables.size(), variables_.size()));
        Priority result;
        result.source.reserve(variables.size());
        result.target.assign(variables_.size(), variables.size());
        for (std::size_t i = 0; i < variables.size(); ++i) {
            auto axis = variable_index(variables[i]);
            if (!axis) throw Failure{ErrorCode::InvalidArgument, "variable is not in the source basis"};
            result.source.push_back(*axis);
            result.target[*axis] = i;
        }
        return result;
    }
    struct Candidate {
        Monomial powers;
        std::size_t parent, axis;
    };
    Candidate pop(std::vector<Candidate> &queue) {
        step();
        std::pop_heap(queue.begin(), queue.end(), [&](const Candidate &a, const Candidate &b) {
            return compare(a.powers, b.powers) > 0;
        });
        auto next = std::move(queue.back());
        queue.pop_back();
        return next;
    }
    void successors(const Monomial &powers, std::size_t parent, std::vector<Candidate> &queue) {
        // The unique parent removes one factor of the first variable present.
        // Every divisor of a standard monomial is itself standard.
        for (std::size_t i = 0; i < powers.size(); ++i) {
            auto next = copy(powers);
            increment(next, i);
            extent(product(sum(queue.size(), 1), sum(powers.size(), 2)));
            queue.push_back({std::move(next), parent, i});
            std::push_heap(queue.begin(), queue.end(), [&](const Candidate &a, const Candidate &b) {
                return compare(a.powers, b.powers) > 0;
            });
            if (!zero(powers, i)) break;
        }
    }
    std::shared_ptr<Quotient> coordinates(const BasisData &basis) {
        auto cached = std::atomic_load(&basis.quotient);
        if (cached) {
            extent(product(cached->standard.size(), sum(variables_.size(), 1)));
            return cached;
        }
        LMCAS_PROFILE_COUNT(QuotientBuild);
        auto space = std::make_shared<Quotient>();
        std::vector<Candidate> queue;
        queue.push_back({identity(), 0, 0});
        while (!queue.empty()) {
            auto next = pop(queue);
            if (forbidden(next.powers, basis.polynomials)) continue;
            successors(next.powers, space->standard.size(), queue);
            extent(product(sum(space->standard.size(), 1), sum(variables_.size(), 1)));
            space->standard.push_back(std::move(next.powers));
        }
        const auto size = product(space->standard.size(), variables_.size());
        storage(size);
        space->products.resize(size);
        // Converted bases may be requested concurrently in different contexts.
        // Only publish complete, exact data; a failed request cannot poison it.
        if (!std::atomic_compare_exchange_strong(&basis.quotient, &cached, space)) return cached;
        return space;
    }
    using Row = std::map<std::size_t, Expression>;
    void accumulate(Row &row, const Column &column, const Expression &scale) {
        if (column.empty()) return;
        const bool unit = detail::number(scale)->is_exact_one();
        for (const auto &[i, coefficient] : column) {
            step();
            auto value = unit ? coefficient : detail::number(coefficient)->is_exact_one() ? scale :
                take(multiply(scale, coefficient, context()));
            auto [it, inserted] = row.try_emplace(i, std::move(value));
            if (inserted) extent(row.size());
            else {
                it->second = take(add(it->second, value, context()));
                if (zero(it->second)) { row.erase(it); continue; }
            }
            LMCAS_PROFILE_COEFFICIENT(it->second);
        }
    }
    Column normalized(Row &row, const Expression &pivot) {
        storage(row.size());
        Column result;
        result.reserve(row.size());
        const bool unit = detail::number(pivot)->is_exact_one();
        for (auto &[i, coefficient] : row) {
            if (!unit) coefficient = take(divide(coefficient, pivot, context()));
            LMCAS_PROFILE_COEFFICIENT(coefficient);
            result.emplace_back(i, std::move(coefficient));
        }
        return result;
    }
    std::vector<Polynomial> fglm(IdealWork &source, const BasisData &basis, const Priority &priority) {
        LMCAS_PROFILE_COUNT(FglmConvert);
        auto space = source.coordinates(basis);
        std::vector<Polynomial> result;
        if (space->standard.empty()) {
            append(result, constant(one_));
            return result;
        }
        // Each pivot depends only on earlier independent monomials. Store the
        // elimination factors and expand them only when a relation is found.
        struct Pivot { Column tail; std::size_t index; };
        struct Independent { Monomial powers; Column coordinates, factors; Expression lead; };
        storage(space->standard.size());
        std::vector<std::optional<Pivot>> pivots(space->standard.size());
        std::vector<Independent> independent;
        std::vector<Candidate> queue;
        queue.push_back({identity(), 0, 0});
        std::size_t entries = 0;
        while (!queue.empty()) {
            auto next = pop(queue);
            if (forbidden(next.powers, result)) continue;
            Row row;
            Column factors;
            if (independent.empty()) row.emplace(0, one_);
            else {
                const auto axis = priority.source[next.axis];
                const auto &parent = independent[next.parent].coordinates;
                for (const auto &[index, scale] : parent)
                    accumulate(row, space->action(source, basis.polynomials, axis, index), scale);
            }
            Column coordinates;
            if (independent.size() < pivots.size()) {
                storage(row.size());
                coordinates.assign(row.begin(), row.end());
            }
            while (!row.empty()) {
                const auto &pivot = pivots[row.begin()->first];
                if (!pivot) break;
                auto factor = take(negate(row.begin()->second, context()));
                row.erase(row.begin());
                accumulate(row, pivot->tail, factor);
                // Elimination removes the least coordinate, so each pivot occurs once.
                extent(sum(factors.size(), 1));
                factors.emplace_back(pivot->index, std::move(factor));
            }
            if (row.empty()) {
                Polynomial relation;
                push_term(relation, {std::move(next.powers), one_});
                for (auto &[index, factor] : factors) {
                    step();
                    row.emplace(index, std::move(factor));
                }
                while (!row.empty()) {
                    auto entry = row.extract(std::prev(row.end()));
                    const auto &base = independent[entry.key()];
                    auto scale = detail::number(base.lead)->is_exact_one() ? std::move(entry.mapped()) :
                        take(divide(entry.mapped(), base.lead, context()));
                    accumulate(row, base.factors, scale);
                    push_term(relation, {copy(base.powers), std::move(scale)});
                }
                append(result, std::move(relation));
                continue;
            }
            const auto first = row.begin()->first;
            auto lead = std::move(row.begin()->second);
            row.erase(row.begin());
            entries = sum(entries, sum(coordinates.size(), sum(row.size(), sum(factors.size(), 1))));
            extent(entries);
            pivots[first] = Pivot{normalized(row, lead), independent.size()};
            successors(next.powers, independent.size(), queue);
            independent.push_back({std::move(next.powers), std::move(coordinates),
                std::move(factors), std::move(lead)});
        }
        // Only minimal border monomials survive, with tails already standard.
        std::reverse(result.begin(), result.end());
        return result;
    }
    bool ordered(const std::vector<Polynomial> &basis, bool leads_only = false) {
        // In a finite quotient, preserving the leads gives inclusion of
        // initial ideals with equal colength. Only the tails need sorting.
        for (const auto &polynomial : basis) {
            step();
            for (std::size_t i = 1; i < polynomial.size(); ++i)
                if (compare(polynomial[leads_only ? 0 : i - 1].powers, polynomial[i].powers) < 0) return false;
        }
        return true;
    }
    GroebnerBasis convert(const GroebnerBasis &basis) {
        const auto &data = BasisAccess::get(basis);
        if (variables_.size() != data.variables.size())
            throw Failure{ErrorCode::InvalidArgument, "FGLM requires a permutation of the source variables"};
        IdealWork source(data.variables, data.order, context());
        source.measure(data);
        const auto axes = source.priority(variables_);
        if (!source.bounds(data.polynomials)) throw Failure{ErrorCode::Domain, "FGLM requires a finite quotient"};
        if (std::is_sorted(axes.source.begin(), axes.source.end()) &&
            (order_ == data.order || ordered(data.polynomials, true))) {
            if (!data.reduced) return certify(reduced(data.polynomials, order_ != data.order), true);
            return order_ == data.order ? reuse(basis) : reordered(data, 0);
        }
        return certify(fglm(source, data, axes), true);
    }
    std::vector<Polynomial> project(const std::vector<Polynomial> &lex, std::size_t count) {
        std::vector<Polynomial> result;
        for (const auto &polynomial : lex) {
            step();
            if (!count) {
                append(result, copy(polynomial));
                continue;
            }
            const auto &lead = polynomial.front().powers;
            bool keep = true;
            for (std::size_t i = 0; i < count; ++i)
                if (!zero(lead, i)) { keep = false; break; }
            if (!keep) continue;
            Polynomial projected;
            for (const auto &term : polynomial) {
                auto powers = identity();
                for (std::size_t i = 0; i < powers.size(); ++i)
                    set_power(powers, i, power_at(term.powers, count + i));
                push_term(projected, {std::move(powers), term.coefficient});
            }
            append(result, std::move(projected));
        }
        return result;
    }
    GroebnerBasis reordered(const BasisData &data, std::size_t count) {
        // Unchanged leads preserve both minimality and standard tails.
        auto rows = project(data.polynomials, count);
        for (auto &row : rows) sort_tail(row);
        sort_rows(rows);
        return certify(std::move(rows), true);
    }
    GroebnerBasis eliminate(const GroebnerBasis &basis) {
        const auto &data = BasisAccess::get(basis);
        IdealWork source(data.variables, data.order, context());
        source.measure(data);
        auto axes = source.priority(variables_);
        const auto count = data.variables.size() - variables_.size();
        if (variables_.size() == 1) LMCAS_PROFILE_COUNT(CoordinateEliminant);
        bool suffix = true;
        for (std::size_t i = 0; suffix && i < variables_.size(); ++i)
            suffix = axes.source[i] == count + i;
        if (suffix) {
            if (data.order == MonomialOrder::Lex) {
                if (count) return certify(project(data.polynomials, count), data.reduced);
                return reuse(basis);
            }
            if (variables_.empty() || ordered(data.polynomials)) return certify(project(data.polynomials, count));
        }
        if (source.bounds(data.polynomials)) {
            if (suffix && data.reduced && ordered(data.polynomials, true)) return reordered(data, count);
            // Restrict the FGLM traversal to the subring: dependencies there
            // generate the elimination ideal without visiting discarded variables.
            return certify(fglm(source, data, axes), true);
        }
        storage(data.variables.size());
        std::vector<Expression> order;
        order.reserve(data.variables.size());
        for (std::size_t i = 0; i < data.variables.size(); ++i)
            if (axes.target[i] == variables_.size()) order.push_back(data.variables[i]);
        order.insert(order.end(), variables_.begin(), variables_.end());
        IdealWork lex(order, MonomialOrder::Lex, context());
        auto polynomials = lex.buchberger(data.expressions);
        return certify(count ? project(polynomials, count) : std::move(polynomials));
    }
};

} // namespace

std::vector<Expression> ideals_detail::product_chart(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, Context &context) {
    IdealWork work(variables, MonomialOrder::Lex, context);
    const auto one = take(integer(1, context));
    std::optional<std::size_t> product;
    try {
        for (std::size_t i = 0; i < generators.size(); ++i) {
            const auto row = work.input(generators[i]);
            if (row.empty()) continue;
            const auto degree = work.degree(row.front().powers);
            if (row.size() == 2 && work.zero(work.degree(row.back().powers))) {
                if (product) return {};
                for (std::size_t j = 0; j < row.front().powers.size(); ++j)
                    if (work.compare(work.power_at(row.front().powers, j), one)) return {};
                product = i;
            } else {
                for (std::size_t j = 1; j < row.size(); ++j)
                    if (work.compare(work.degree(row[j].powers), degree)) return {};
            }
        }
    } catch (const sparse_detail::Unsupported &) { return {}; }
    if (!product) return {};
    std::vector<Expression> rows;
    const auto fixed = take(rule(variables.front(), one, context));
    for (std::size_t i = 0; i < generators.size(); ++i)
        if (i != *product) rows.push_back(take(substitute(generators[i], {fixed}, context)));
    rows.push_back(generators[*product]);
    return rows;
}

std::vector<Expression> ideals_detail::symmetric_differences(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, Context &context) {
    if (generators.size() != variables.size()) return {};
    IdealWork work(variables, MonomialOrder::Lex, context);
    std::vector<Polynomial> rows;
    try {
        for (const auto &generator : generators) work.append(rows, work.input(generator));
    } catch (const sparse_detail::Unsupported &) { return {}; }
    // Adjacent transpositions generate every permutation. In particular,
    // each pair of rows agrees on the diagonal of its two coordinates.
    for (std::size_t j = 1; j < rows.size(); ++j) {
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto &other = rows[i == j ? j - 1 : i == j - 1 ? j : i];
            if (rows[i].size() != other.size()) return {};
            for (const auto &term : rows[i]) {
                auto powers = work.copy(term.powers);
                powers.swap_axes(j - 1, j);
                auto it = std::lower_bound(other.begin(), other.end(), powers,
                    [&](const Term &t, const Monomial &m) { return work.compare(t.powers, m) > 0; });
                if (it == other.end() || work.compare(it->powers, powers) ||
                    work.compare(it->coefficient, term.coefficient)) return {};
            }
        }
    }
    std::vector<Expression> differences;
    const auto unit = work.identity();
    const auto one = take(integer(1, context)), minus = take(integer(-1, context));
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].empty()) return {};
        if (rows[i].size() == 1 && !work.compare(rows[i].front().powers, unit)) return differences;
        differences.push_back(work.expression(rows[i]));
        for (std::size_t j = i + 1; j < rows.size(); ++j) {
            Polynomial divisor, scratch;
            auto left = work.identity(), right = work.identity();
            work.set_power(left, i, one);
            work.set_power(right, j, one);
            work.push_term(divisor, {std::move(left), one});
            work.push_term(divisor, {std::move(right), minus});
            work.add_multiple(rows[j], 0, rows[i], 0, unit, minus, scratch);
            rows[j] = work.quotient(std::move(rows[j]), divisor);
        }
    }
    return {};
}

const Column &Quotient::action(SparseWork &work, const std::vector<Polynomial> &basis,
                               std::size_t axis, std::size_t index) {
    auto &slot = products[axis * standard.size() + index];
    auto cached = std::atomic_load(&slot);
    if (cached) return *cached;
    const auto find = [&](const Monomial &powers) {
        auto it = std::lower_bound(standard.begin(), standard.end(), powers,
            [&](const Monomial &a, const Monomial &b) { return work.compare(a, b) < 0; });
        return it != standard.end() && !work.compare(*it, powers) ? it : standard.end();
    };
    auto powers = work.copy(standard[index]);
    const auto one = take(integer(1, work.context()));
    work.increment(powers, axis);
    Column column;
    if (auto it = find(powers); it != standard.end()) {
        column.emplace_back(it - standard.begin(), one);
    } else {
        Polynomial value;
        work.push_term(value, {std::move(powers), one});
        auto normal = work.remainder(std::move(value), basis);
        work.storage(normal.size());
        column.reserve(normal.size());
        for (auto &term : normal) {
            auto pos = find(term.powers);
            if (pos == standard.end())
                throw Failure{ErrorCode::InternalInvariant, "normal form is outside quotient basis"};
            column.emplace_back(pos - standard.begin(), std::move(term.coefficient));
        }
    }
    // Slots are published once; the quotient owns the winning column.
    auto result = std::make_shared<const Column>(std::move(column));
    return std::atomic_compare_exchange_strong(&slot, &cached, result) ? *result : *cached;
}

LexRows ideals_detail::lex_rows(const GroebnerBasis &basis, Context &context) {
    const auto &data = BasisAccess::get(basis);
    IdealWork lex(data.variables, MonomialOrder::Lex, context);
    if (!lex.ordered(data.polynomials, true)) return LexRows::Unordered;
    // A mixed power can require solving over a nontrivial extension even
    // when the basis already has Lex order.
    for (const auto &row : data.polynomials) {
        std::size_t axis = 0;
        while (axis < data.variables.size() && lex.zero(row.front().powers, axis)) ++axis;
        if (axis == data.variables.size() || detail::number(lex.power_at(row.front().powers, axis))->is_exact_one()) continue;
        for (std::size_t i = 1; i < row.size(); ++i) {
            if (lex.zero(row[i].powers, axis)) continue;
            for (std::size_t j = axis + 1; j < data.variables.size(); ++j)
                if (!lex.zero(row[i].powers, j)) return LexRows::Coupled;
        }
    }
    return LexRows::Triangular;
}

std::optional<Univariate> ideals_detail::rational_univariate(const GroebnerBasis &basis,
    const std::vector<Expression> &generators, Context &context) {
    const auto &data = BasisAccess::get(basis);
    IdealWork source(data.variables, data.order, context);
    auto space = source.coordinates(data);
    return reconstruct(*space, source, data.polynomials, generators, data.variables);
}

std::optional<std::vector<Expression>> ideals_detail::lex_coefficients(const GroebnerBasis &basis,
    std::size_t row, std::size_t axis, Context &context) {
    const auto &data = BasisAccess::get(basis);
    if (data.order != MonomialOrder::Lex || row >= data.polynomials.size() || axis >= data.variables.size())
        throw Failure{ErrorCode::InvalidArgument, "invalid Lex row or axis"};
    return IdealWork(data.variables, data.order, context).coefficients(data, row, axis);
}

Outcome<std::optional<int>> monomial_compare(Expression left, Expression right,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context) {
    return recognized<int>([&] {
        IdealWork work(variables, order, context);
        auto a = work.monomial(left), b = work.monomial(right);
        return work.compare(a, b);
    });
}
Outcome<std::optional<Expression>> monomial_degree(Expression monomial,
    const std::vector<Expression> &variables, Context &context) {
    return recognized<Expression>([&] {
        IdealWork work(variables, MonomialOrder::Lex, context);
        auto result = work.degree(work.monomial(monomial)); work.output(result); return result;
    });
}
Outcome<std::optional<Expression>> monomial_lcm(Expression left, Expression right,
    const std::vector<Expression> &variables, Context &context) {
    return recognized<Expression>([&] {
        IdealWork work(variables, MonomialOrder::Lex, context);
        auto a = work.monomial(left), b = work.monomial(right);
        auto result = work.expression(work.lcm(a, b)); work.output(result); return result;
    });
}
Outcome<std::optional<bool>> monomial_divides(Expression divisor, Expression target,
    const std::vector<Expression> &variables, Context &context) {
    return recognized<bool>([&] {
        IdealWork work(variables, MonomialOrder::Lex, context);
        auto a = work.monomial(divisor), b = work.monomial(target);
        return work.divides(a, b);
    });
}
Outcome<std::optional<GroebnerBasis>> groebner_basis(std::vector<Expression> generators,
    std::vector<Expression> variables, MonomialOrder order, Context &context, GroebnerAlgorithm algorithm) {
    return recognized<GroebnerBasis>([&] {
        IdealWork work(variables, order, context);
        if (algorithm == GroebnerAlgorithm::Buchberger) return work.certify(work.buchberger(generators));
        LMCAS_PROFILE_COUNT(BasisBuild);
        switch (algorithm) {
        case GroebnerAlgorithm::F5: return work.certify(f5(generators, variables, order, context));
        case GroebnerAlgorithm::F4: return work.certify(f4(generators, variables, order, context));
        case GroebnerAlgorithm::Modular: return work.certify(modular(generators, variables, order, context));
        default: throw Failure{ErrorCode::InvalidArgument, "invalid Groebner algorithm"};
        }
    });
}
Outcome<GroebnerBasis> reduce_basis(const GroebnerBasis &basis, Context &context) {
    return checked<GroebnerBasis>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, data.order, context); work.measure(data);
        if (data.reduced) return work.reuse(basis);
        return work.certify(work.reduced(data.polynomials), true);
    });
}
Outcome<std::optional<Expression>> normal_form(Expression expression, const GroebnerBasis &basis, Context &context) {
    return recognized<Expression>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, data.order, context); work.measure(data);
        auto result = work.expression(work.remainder(work.input(expression), data.polynomials));
        work.output(result); return result;
    });
}
Outcome<std::optional<semantics::Proof>> ideal_membership(Expression expression, const GroebnerBasis &basis, Context &context) {
    return recognized<semantics::Proof>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, data.order, context); work.measure(data);
        const bool member = work.remainder(work.input(expression), data.polynomials).empty();
        return semantics::detail::SemanticAccess::proof(member ? semantics::Verdict::Proven : semantics::Verdict::Disproven);
    });
}
Outcome<GroebnerBasis> eliminate(const GroebnerBasis &basis, std::size_t count, Context &context) {
    return checked<GroebnerBasis>([&] {
        const auto &data = BasisAccess::get(basis);
        if (count > data.variables.size()) throw Failure{ErrorCode::InvalidArgument, "invalid elimination count"};
        if (!count) return IdealWork(data.variables, MonomialOrder::Lex, context).eliminate(basis);
        detail::Execution execution(context);
        take(execution.terms(data.variables.size() - count));
        take(execution.nodes(data.variables.size() - count));
        std::vector<Expression> variables(data.variables.begin() + count, data.variables.end());
        return IdealWork(variables, MonomialOrder::Lex, context).eliminate(basis);
    });
}
Outcome<GroebnerBasis> eliminate(const GroebnerBasis &basis, const std::vector<Expression> &retained, Context &context) {
    return checked<GroebnerBasis>([&] {
        IdealWork work(retained, MonomialOrder::Lex, context);
        return work.eliminate(basis);
    });
}
Outcome<QuotientDimension> quotient_dimension(const GroebnerBasis &basis, Context &context) {
    return checked<QuotientDimension>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, data.order, context); work.measure(data);
        return work.dimension(data.polynomials);
    });
}
Outcome<GroebnerBasis> fglm_convert(const GroebnerBasis &basis, MonomialOrder target,
                                   const std::vector<Expression> &variables, Context &context) {
    return checked<GroebnerBasis>([&] {
        IdealWork work(variables, target, context);
        return work.convert(basis);
    });
}
Outcome<GroebnerBasis> fglm_convert(const GroebnerBasis &basis, MonomialOrder target, Context &context) {
    return checked<GroebnerBasis>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, target, context);
        return work.convert(basis);
    });
}

} // namespace lmcas::algebra
