#include <lmcas/ideals.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/numbers.hpp>

#include "sparse_polynomial.hpp"
#include "semantics_internal.hpp"

namespace lmcas::algebra {
namespace ideals_detail {
using sparse_detail::Polynomial;
struct BasisData {
    std::vector<Expression> variables;
    MonomialOrder order;
    std::vector<Expression> expressions;
    std::vector<Polynomial> polynomials;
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
    Polynomial s_pair(const Polynomial &a, const Polynomial &b) {
        const auto common = lcm(a.front().powers, b.front().powers);
        Polynomial result;
        for (const auto *polynomial : {&a, &b}) {
            auto shift = difference(common, polynomial->front().powers);
            auto scale = take(divide(one_, polynomial->front().coefficient, context()));
            if (polynomial == &b) scale = take(negate(scale, context()));
            for (const auto &term : *polynomial) {
                auto powers = copy(shift);
                for (std::size_t j = 0; j < powers.size(); ++j) { step(); powers[j] = take(add(powers[j], term.powers[j], context())); }
                insert(result, std::move(powers), take(multiply(scale, term.coefficient, context())));
            }
        }
        return result;
    }
    void append(std::vector<Polynomial> &basis, Polynomial polynomial) {
        storage(sum(basis.size(), 1));
        basis.push_back(std::move(polynomial));
    }
    std::vector<Polynomial> buchberger(const std::vector<Expression> &generators) {
        storage(generators.size());
        std::vector<Polynomial> basis;
        // Parse every generator even if an earlier one already generates the unit ideal.
        for (const auto &generator : generators) {
            auto polynomial = remainder(input(generator), basis);
            if (polynomial.empty()) continue;
            monic(polynomial); append(basis, std::move(polynomial));
        }
        // Increasing second index visits exactly the pairs introduced by each new basis element.
        for (std::size_t j = 1; j < basis.size(); ++j) {
            for (std::size_t i = 0; i < j; ++i) {
                step();
                auto polynomial = remainder(s_pair(basis[i], basis[j]), basis);
                if (polynomial.empty()) continue;
                monic(polynomial); append(basis, std::move(polynomial));
            }
        }
        return basis;
    }
    std::vector<Polynomial> reduced(const std::vector<Polynomial> &basis) {
        std::vector<Polynomial> minimal;
        for (std::size_t i = 0; i < basis.size(); ++i) {
            step();
            bool redundant = false;
            for (std::size_t j = 0; j < basis.size(); ++j) {
                step();
                if (j == i || !divides(basis[j].front().powers, basis[i].front().powers)) continue;
                if (j < i || compare(basis[j].front().powers, basis[i].front().powers) != 0) { redundant = true; break; }
            }
            if (!redundant) append(minimal, copy(basis[i]));
        }
        std::vector<Polynomial> result;
        for (std::size_t i = 0; i < minimal.size(); ++i) {
            step();
            auto polynomial = remainder(copy(minimal[i]), minimal, i);
            monic(polynomial); append(result, std::move(polynomial));
        }
        std::sort(result.begin(), result.end(), [&](const Polynomial &a, const Polynomial &b) {
            return compare(a.front().powers, b.front().powers) > 0;
        });
        return result;
    }
    GroebnerBasis certify(std::vector<Polynomial> basis) {
        storage(basis.size()); storage(variables_.size());
        std::vector<Expression> expressions;
        expressions.reserve(basis.size());
        for (const auto &variable : variables_) output(variable);
        for (const auto &polynomial : basis) {
            step();
            auto value = expression(polynomial); output(value); expressions.push_back(std::move(value));
        }
        return BasisAccess::make({variables_, order_, std::move(expressions), std::move(basis)});
    }
    void measure(const BasisData &basis) {
        storage(basis.polynomials.size());
        for (const auto &expression : basis.expressions) take(detail::measure(expression, execution_));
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
                if (zero(polynomial.front().powers[i])) continue;
                if (variable) { pure = false; break; }
                variable = i;
            }
            if (pure && variable) {
                const auto i = *variable;
                const auto &exponent = polynomial.front().powers[i];
                if (zero(result[i]) || compare(exponent, result[i]) < 0) result[i] = exponent;
            }
        }
        for (const auto &bound : result) if (zero(bound)) return std::nullopt;
        return result;
    }
    // Count boxes cut at leading exponents, rather than enumerating every standard monomial.
    Expression count(const Monomial &bounds, const std::vector<const Monomial *> &leading, std::size_t variable) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (variable == variables_.size()) return leading.empty() ? one_ : zero_;
        storage(sum(leading.size(), 2));
        std::vector<Expression> cuts{zero_, bounds[variable]};
        for (const auto *monomial : leading) {
            step();
            if (compare((*monomial)[variable], zero_) > 0 && compare((*monomial)[variable], bounds[variable]) < 0)
                cuts.push_back((*monomial)[variable]);
        }
        std::sort(cuts.begin(), cuts.end(), [&](const Expression &a, const Expression &b) { return compare(a, b) < 0; });
        cuts.erase(std::unique(cuts.begin(), cuts.end(), [&](const Expression &a, const Expression &b) { return compare(a, b) == 0; }), cuts.end());
        auto result = zero_;
        for (std::size_t i = 1; i < cuts.size(); ++i) {
            step(); storage(leading.size());
            std::vector<const Monomial *> active;
            for (const auto *monomial : leading) {
                step(); if (compare((*monomial)[variable], cuts[i - 1]) <= 0) active.push_back(monomial);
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
    void enqueue(std::vector<Monomial> &queue, Monomial monomial, const std::vector<Polynomial> &basis) {
        if (forbidden(monomial, basis)) return;
        for (auto it = queue.begin(); it != queue.end(); ++it) {
            const auto comparison = compare(monomial, *it);
            if (!comparison) return;
            if (comparison < 0) {
                storage(product(sum(queue.size(), 1), sum(variables_.size(), 1)));
                queue.insert(it, std::move(monomial)); return;
            }
        }
        storage(product(sum(queue.size(), 1), sum(variables_.size(), 1))); queue.push_back(std::move(monomial));
    }
    void successors(const Monomial &monomial, std::vector<Monomial> &queue, const std::vector<Polynomial> &basis) {
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            step(); auto next = copy(monomial); next[i] = take(add(next[i], one_, context()));
            enqueue(queue, std::move(next), basis);
        }
    }
    std::vector<Monomial> standard(const std::vector<Polynomial> &basis) {
        std::vector<Monomial> queue, result;
        enqueue(queue, identity(), basis);
        while (!queue.empty()) {
            step(queue.size()); auto monomial = std::move(queue.front()); queue.erase(queue.begin());
            successors(monomial, queue, basis);
            storage(product(sum(result.size(), 1), sum(variables_.size(), 1))); result.push_back(std::move(monomial));
        }
        return result;
    }
    std::vector<Expression> coordinates(const Polynomial &polynomial, const std::vector<Monomial> &standard) {
        storage(standard.size()); std::vector<Expression> result(standard.size(), zero_);
        for (const auto &term : polynomial) {
            step(); bool found = false;
            for (std::size_t i = 0; i < standard.size(); ++i) {
                if (compare(term.powers, standard[i])) continue;
                result[i] = term.coefficient; found = true; break;
            }
            if (!found) throw Failure{ErrorCode::InternalInvariant, "normal form is outside quotient basis"};
        }
        return result;
    }
    std::vector<Polynomial> fglm(const BasisData &source) {
        if (!bounds(source.polynomials)) throw Failure{ErrorCode::Domain, "FGLM requires a finite quotient"};
        if (forbidden(identity(), source.polynomials)) {
            std::vector<Polynomial> result; append(result, constant(one_)); return result;
        }
        // Source normal forms are the quotient coordinates. Target monomials are
        // visited in increasing target order, and dependencies generate the border ideal.
        IdealWork source_work(source.variables, source.order, context());
        const auto standard_basis = source_work.standard(source.polynomials);
        std::vector<Monomial> queue, independent;
        std::vector<std::vector<Expression>> columns;
        storage(standard_basis.size());
        std::vector<bool> occupied(standard_basis.size(), false);
        std::vector<Polynomial> result;
        enqueue(queue, identity(), result);
        while (!queue.empty()) {
            step(queue.size()); auto monomial = std::move(queue.front()); queue.erase(queue.begin());
            if (forbidden(monomial, result)) continue;
            Polynomial singleton; source_work.insert(singleton, source_work.copy(monomial), one_);
            auto coordinates = source_work.coordinates(source_work.remainder(std::move(singleton), source.polynomials), standard_basis);
            bool zero_coordinates = true, new_coordinate = false;
            for (std::size_t i = 0; i < coordinates.size(); ++i) {
                step();
                if (zero(coordinates[i])) continue;
                zero_coordinates = false;
                new_coordinate |= !occupied[i];
            }
            if (zero_coordinates) {
                Polynomial relation; insert(relation, std::move(monomial), one_);
                append(result, std::move(relation));
                continue;
            }
            std::optional<Expression> combination;
            if (!new_coordinate) {
                storage(product(standard_basis.size(), columns.size()));
                std::vector<Expression> entries;
                entries.reserve(product(standard_basis.size(), columns.size()));
                for (std::size_t row = 0; row < standard_basis.size(); ++row) {
                    for (const auto &column : columns) { step(); entries.push_back(column[row]); }
                }
                auto coefficients = take(matrix(standard_basis.size(), columns.size(), std::move(entries), context()));
                storage(coordinates.size());
                auto rhs = take(vector(coordinates, context()));
                auto solution = take(linear_algebra::solve(std::move(coefficients), std::move(rhs), context()));
                if (!solution) throw Failure{ErrorCode::InternalInvariant, "exact quotient solve is undecided"};
                if (auto *unique = std::get_if<linear_algebra::UniqueSolution>(&*solution)) combination = unique->values;
                else if (!std::holds_alternative<linear_algebra::InconsistentSolution>(*solution))
                    throw Failure{ErrorCode::InternalInvariant, "quotient coordinates lost independence"};
            }
            if (combination) {
                Polynomial relation; insert(relation, std::move(monomial), one_);
                for (std::size_t i = 0; i < independent.size(); ++i) {
                    step(); insert(relation, copy(independent[i]), take(negate(take(combination->child(i)), context())));
                }
                append(result, std::move(relation));
            } else {
                successors(monomial, queue, result);
                storage(product(sum(independent.size(), 1), sum(variables_.size(), 1)));
                storage(product(sum(columns.size(), 1), standard_basis.size()));
                for (std::size_t i = 0; i < coordinates.size(); ++i) {
                    step(); occupied[i] = occupied[i] || !zero(coordinates[i]);
                }
                independent.push_back(std::move(monomial)); columns.push_back(std::move(coordinates));
            }
        }
        return reduced(result);
    }
};

} // namespace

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
    std::vector<Expression> variables, MonomialOrder order, Context &context) {
    return recognized<GroebnerBasis>([&] {
        IdealWork work(variables, order, context);
        return work.certify(work.buchberger(generators));
    });
}
Outcome<GroebnerBasis> reduce_basis(const GroebnerBasis &basis, Context &context) {
    return checked<GroebnerBasis>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, data.order, context); work.measure(data);
        return work.certify(work.reduced(data.polynomials));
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
        IdealWork work(data.variables, MonomialOrder::Lex, context); work.measure(data);
        if (count > data.variables.size()) throw Failure{ErrorCode::InvalidArgument, "invalid elimination count"};
        std::optional<GroebnerBasis> lex;
        if (data.order != MonomialOrder::Lex) lex = work.certify(work.buchberger(data.expressions));
        const auto &polynomials = lex ? BasisAccess::get(*lex).polynomials : data.polynomials;
        work.storage(data.variables.size() - count);
        std::vector<Expression> variables(data.variables.begin() + count, data.variables.end());
        IdealWork retained(variables, MonomialOrder::Lex, context);
        std::vector<Polynomial> result;
        for (const auto &polynomial : polynomials) {
            work.step(); bool keep = true;
            for (const auto &term : polynomial) {
                for (std::size_t i = 0; i < count; ++i) if (!work.zero(term.powers[i])) { keep = false; break; }
                if (!keep) break;
            }
            if (!keep) continue;
            Polynomial projected;
            for (const auto &term : polynomial) {
                retained.storage(variables.size());
                retained.insert(projected, Monomial(term.powers.begin() + count, term.powers.end()), term.coefficient);
            }
            retained.append(result, std::move(projected));
        }
        return retained.certify(std::move(result));
    });
}
Outcome<QuotientDimension> quotient_dimension(const GroebnerBasis &basis, Context &context) {
    return checked<QuotientDimension>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, data.order, context); work.measure(data);
        return work.dimension(data.polynomials);
    });
}
Outcome<GroebnerBasis> fglm_convert(const GroebnerBasis &basis, MonomialOrder target, Context &context) {
    return checked<GroebnerBasis>([&] {
        const auto &data = BasisAccess::get(basis);
        IdealWork work(data.variables, target, context); work.measure(data);
        return work.certify(work.fglm(data));
    });
}

} // namespace lmcas::algebra
