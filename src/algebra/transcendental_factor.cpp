#include <lmcas/transcendental_factor.hpp>
#include <lmcas/algebraization.hpp>
#include <lmcas/multivariate_factor.hpp>
#include <lmcas/numbers.hpp>

#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

namespace lmcas::algebra {
namespace {
using detail::Execution;
using detail::Recursion;
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

class FactorWork {
public:
    explicit FactorWork(Context &context) : execution_(context), one_(take(integer(1, context))) {}

    void step() { take(execution_.step()); }
    Context &context() { return execution_.context(); }
    bool same(const Expression &a, const Expression &b) {
        return take(detail::structural_equal(a, b, execution_));
    }
    bool is_one(const Expression &value) {
        return value.number_properties() && take(numeric_equal(value, one_, context()));
    }
    bool occurs(const Expression &value, const Expression &variable) {
        return take(detail::occurs_free(value, variable, execution_));
    }
    void condition(std::vector<semantics::Condition> &conditions, semantics::Condition value) {
        for (const auto &existing : conditions) {
            step();
            if (take(semantics::detail::condition_equal(existing, value, execution_))) return;
        }
        storage(conditions.size());
        conditions.push_back(std::move(value));
    }
    void source_domain(const Expression &expression, std::vector<semantics::Condition> &conditions) {
        detail::AssumptionScope scope(context(), conditions);
        const auto defined = take(semantics::query(expression, Property::Defined, context()));
        if (defined.conditions().empty() && defined.verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "transcendental factorization requires a defined input"};
        if (!defined.conditions().empty() || defined.verdict() == Verdict::Undetermined)
            condition(conditions, {expression, Property::Defined});
    }

    void harmonize(Algebraization &ring) {
        struct Phase { std::size_t index; Expression coefficient, body; bool used = false; };
        std::vector<Phase> phases;
        for (std::size_t i = 0; i < ring.restoration.size(); ++i) {
            step();
            const auto &atom = ring.restoration[i].right();
            if (atom.function() != Function::Exp) continue;
            auto parts = phase(take(atom.child(0)));
            const auto number = parts.first.number_properties();
            if (!number || !number->integer || number->zero) continue;
            storage(phases.size());
            phases.push_back({i, std::move(parts.first), std::move(parts.second)});
        }
        std::vector<Rule> replacements;
        for (std::size_t i = 0; i < phases.size(); ++i) {
            auto &first = phases[i];
            if (first.used) continue;
            auto divisor = first.coefficient;
            std::vector<std::size_t> group{i};
            for (std::size_t j = i + 1; j < phases.size(); ++j) {
                step();
                const auto &next = phases[j];
                if (next.used || next.coefficient.number_properties()->signbit !=
                    first.coefficient.number_properties()->signbit || !same(first.body, next.body)) continue;
                divisor = take(numbers::gcd(divisor, next.coefficient, context()));
                storage(group.size());
                group.push_back(j);
            }
            if (group.size() == 1) continue;
            if (first.coefficient.number_properties()->signbit && !divisor.number_properties()->signbit)
                divisor = take(negate(divisor, context()));
            const auto symbol = ring.restoration[first.index].left();
            const auto argument = is_one(divisor) ? first.body :
                take(multiply(divisor, first.body, context()));
            const auto atom = take(apply(Function::Exp, argument, context()));
            for (const auto index : group) {
                auto &member = phases[index];
                member.used = true;
                const auto exponent = take(divide(member.coefficient, divisor, context()));
                const auto replacement = is_one(exponent) ? symbol : take(power(symbol, exponent, context()));
                const auto &old = ring.restoration[member.index].left();
                if (!same(old, replacement)) {
                    storage(replacements.size());
                    replacements.push_back(take(rule(old, replacement, context())));
                }
            }
            ring.restoration[first.index] = take(rule(symbol, atom, context()));
        }
        if (replacements.empty()) return;
        for (auto &value : ring.expressions) value = take(substitute(value, replacements, context()));
        for (auto &value : ring.zero_relations) value = take(substitute(value, replacements, context()));
    }

    Expression reduce(Expression polynomial, const Algebraization &ring) {
        if (ring.zero_relations.empty()) return polynomial;
        const auto basis = take(groebner_basis(ring.zero_relations, ring.variables, MonomialOrder::Lex, context()));
        if (!basis) return polynomial;
        auto reduced = take(normal_form(polynomial, *basis, context()));
        return reduced ? std::move(*reduced) : polynomial;
    }

    std::optional<SubstitutionPolynomial> substitution(Expression expression, Expression variable) {
        auto ring = take(algebraize({expression}, {variable}, AlgebraizationPolicy::DependentCalls, context()));
        if (!ring) return std::nullopt;
        source_domain(expression, ring->conditions);
        harmonize(*ring);
        detail::AssumptionScope scope(context(), ring->conditions);
        for (const auto &candidate : ring->restoration) {
            step();
            if (!occurs(ring->expressions.front(), candidate.left())) continue;
            std::vector<Rule> others;
            for (const auto &replacement : ring->restoration) {
                step();
                if (!same(replacement.left(), candidate.left())) {
                    storage(others.size());
                    others.push_back(replacement);
                }
            }
            auto polynomial = take(substitute(ring->expressions.front(), others, context()));
            if (occurs(polynomial, variable)) continue;
            auto result = candidate_polynomial(polynomial, candidate.left(), candidate.right(),
                expression, variable, ring->conditions);
            if (result) return result;
        }
        if (!occurs(expression, variable)) return std::nullopt;
        return candidate_polynomial(expression, variable, variable, expression, variable, ring->conditions);
    }

    std::optional<TranscendentalFactorization> factor(Expression expression, Expression variable) {
        auto ring = take(algebraize({expression}, {variable}, AlgebraizationPolicy::PolynomialAtoms, context()));
        if (!ring) return std::nullopt;
        source_domain(expression, ring->conditions);
        harmonize(*ring);
        auto polynomial = reduce(ring->expressions.front(), *ring);
        auto decomposition = take(factor_multivariate(polynomial, ring->variables, MonomialOrder::Lex, context()));
        if (!decomposition) return std::nullopt;
        TranscendentalFactorization result{{}, std::move(ring->conditions)};
        detail::AssumptionScope scope(context(), result.conditions);
        append(result.factors, decomposition->coefficient);
        for (const auto &factor : decomposition->factors) {
            step();
            auto restored = take(substitute(factor.expression, ring->restoration, context()));
            if (!is_one(factor.multiplicity)) restored = take(power(restored, factor.multiplicity, context()));
            append(result.factors, std::move(restored));
        }
        append(result.factors, take(substitute(decomposition->remaining_cofactor, ring->restoration, context())));
        if (result.factors.empty()) result.factors.push_back(one_);
        for (const auto &factor : result.factors) output(factor);
        for (const auto &item : result.conditions) output(item);
        return result;
    }

private:
    void storage(std::size_t size) {
        if (size == std::numeric_limits<std::size_t>::max())
            throw Failure{ErrorCode::ResourceLimit, "transcendental factor storage overflow"};
        take(execution_.terms(size + 1));
        take(execution_.nodes(size + 1));
    }
    void output(const Expression &value) {
        take(detail::measure(value, execution_));
        const auto count = detail::ExpressionAccess::get(value)->occurrences;
        if (count > std::numeric_limits<std::size_t>::max() - output_nodes_)
            throw Failure{ErrorCode::ResourceLimit, "transcendental factor output overflow"};
        output_nodes_ += count;
        take(execution_.nodes(output_nodes_));
    }
    void output(const semantics::Condition &condition) {
        take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
    }
    void append(std::vector<Expression> &factors, Expression value) {
        if (is_one(value)) return;
        storage(factors.size());
        factors.push_back(std::move(value));
    }
    std::pair<Expression, Expression> phase(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (const auto number = value.number_properties(); number && number->integer)
            return {value, one_};
        if (value.kind() == Kind::Negate) {
            auto parts = phase(take(value.child(0)));
            parts.first = take(negate(parts.first, context()));
            return parts;
        }
        if (value.kind() == Kind::Multiply) {
            auto left = phase(take(value.child(0))), right = phase(take(value.child(1)));
            auto body = is_one(left.second) ? right.second : is_one(right.second) ? left.second :
                take(multiply(left.second, right.second, context()));
            return {take(multiply(left.first, right.first, context())), std::move(body)};
        }
        return {one_, value};
    }
    std::optional<SubstitutionPolynomial> candidate_polynomial(const Expression &expression,
        const Expression &candidate, const Expression &atom, const Expression &original,
        const Expression &variable, const std::vector<semantics::Condition> &conditions) {
        auto values = take(coefficients(expression, candidate, CoefficientDomain::Symbolic, context()));
        if (!values) return std::nullopt;
        for (const auto &coefficient : values->coefficients)
            if (occurs(coefficient, variable)) return std::nullopt;
        const auto fresh = take(detail::fresh_variable("u", {&original, &variable}, execution_));
        auto polynomial = take(algebra::polynomial(std::move(values->coefficients), fresh,
            CoefficientDomain::Symbolic, context()));
        SubstitutionPolynomial result{atom, fresh, std::move(polynomial.expression), conditions};
        const auto restoration = take(rule(candidate, atom, context()));
        for (const auto &item : values->conditions)
            condition(result.conditions, take(semantics::substitute(item, restoration, context())));
        const auto final_restoration = take(rule(fresh, atom, context()));
        for (const auto &item : polynomial.conditions)
            condition(result.conditions, take(semantics::substitute(item, final_restoration, context())));
        output(result.atom); output(result.variable); output(result.polynomial);
        for (const auto &item : result.conditions) output(item);
        return result;
    }

    Execution execution_;
    Expression one_;
    std::size_t output_nodes_ = 0;
};
} // namespace

Outcome<std::optional<TranscendentalFactorization>> factor_transcendental(
    Expression expression, Expression variable, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<TranscendentalFactorization>> {
        try { return FactorWork(context).factor(std::move(expression), std::move(variable)); }
        catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::optional<SubstitutionPolynomial>> substitution_polynomial(
    Expression expression, Expression variable, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<SubstitutionPolynomial>> {
        try { return FactorWork(context).substitution(std::move(expression), std::move(variable)); }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::algebra
