#include <lmcas/polynomial_system.hpp>
#include <lmcas/ideals.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/rules.hpp>

#include "parametric_roots.hpp"
#include "polynomial_internal.hpp"
#include "semantics_internal.hpp"

#include <algorithm>

namespace lmcas::solve {
namespace {
using algebra::polynomial_detail::take;
using algebra::polynomial_detail::Unsupported;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;

template<class T>
T recognized(Outcome<std::optional<T>> result) {
    auto value = take(std::move(result));
    if (!value) throw Unsupported{};
    return std::move(*value);
}

class SystemWork {
public:
    SystemWork(const std::vector<Expression> &equations, const std::vector<Expression> &variables,
               RootDomain domain, Context &context)
        : execution_(context), equations_(equations), variables_(variables), domain_(domain),
          zero_(take(integer(0, context))) {}

    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    void storage(std::size_t size) {
        take(execution_.terms(size));
        take(execution_.nodes(size));
    }
    std::size_t sum(std::size_t a, std::size_t b) {
        step();
        if (a > std::numeric_limits<std::size_t>::max() - b)
            throw Failure{ErrorCode::ResourceLimit, "polynomial system storage overflow"};
        return a + b;
    }
    void measure(const Expression &value, std::size_t &nodes) {
        take(detail::measure(value, execution_));
        nodes = sum(nodes, detail::ExpressionAccess::get(value)->occurrences);
        take(execution_.nodes(nodes));
    }
    void validate() {
        if (equations_.empty() || variables_.empty())
            throw Failure{ErrorCode::InvalidArgument, "polynomial system requires equations and variables"};
        if (domain_ != RootDomain::Real && domain_ != RootDomain::Complex)
            throw Failure{ErrorCode::InvalidArgument, "invalid polynomial root domain"};
        storage(equations_.size());
        storage(variables_.size());
        std::size_t nodes = 0;
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            measure(variables_[i], nodes);
            if (variables_[i].kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "polynomial system variable must be a symbol"};
            for (std::size_t j = 0; j < i; ++j) {
                step();
                if (take(detail::structural_equal(variables_[i], variables_[j], execution_)))
                    throw Failure{ErrorCode::InvalidArgument, "duplicate polynomial system variable"};
            }
        }
        bool scalar = false;
        for (const auto &equation : equations_) {
            measure(equation, nodes);
            if (equation.shape() == Shape{}) scalar = true;
            else if (!equation.shape() || equation.shape()->kind != ShapeKind::Proposition)
                throw Failure{ErrorCode::InvalidArgument, "expected scalar equation or proposition"};
        }
        if (!scalar) throw Failure{ErrorCode::InvalidArgument, "polynomial system requires a scalar equation"};
    }
    PolynomialSystemSolutions scoped(std::size_t index = 0) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (index != variables_.size()) {
            detail::AssumptionScope scope(context(), variables_[index],
                domain_ == RootDomain::Real ? BindingDomain::Real : BindingDomain::Complex);
            return scoped(index + 1);
        }
        detail::AssumptionScope scope(context(), result_.conditions);
        return solve();
    }

private:
    bool depends(const Expression &value, std::size_t count) {
        for (std::size_t i = 0; i < count; ++i) {
            step();
            if (take(detail::occurs_free(value, variables_[i], execution_))) return true;
        }
        return false;
    }
    bool depends(const Condition &condition, std::size_t count) {
        for (std::size_t i = 0; i < count; ++i) {
            step();
            if (take(semantics::detail::condition_occurs_free(condition, variables_[i], execution_))) return true;
        }
        return false;
    }
    Verdict query(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    }
    bool premise(Condition condition) {
        step();
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined)
            return proof.verdict() == Verdict::Proven;
        if (depends(condition, variables_.size()) ||
            take(semantics::detail::condition_free_variables(condition, execution_)).empty())
            throw Unsupported{};
        for (const auto &old : result_.conditions) {
            step();
            if (take(semantics::detail::condition_equal(old, condition, execution_, false)))
                return old.truth == condition.truth;
        }
        storage(sum(result_.conditions.size(), 1));
        result_.conditions.push_back(std::move(condition));
        return true;
    }
    bool premises(const std::vector<Condition> &conditions) {
        for (const auto &condition : conditions) if (!premise(condition)) return false;
        return true;
    }
    Expression normal(Expression value) {
        auto simplified = take(semantics::formal_simplify(value, context()));
        if (!premises(simplified.conditions())) throw Unsupported{};
        return simplified.expression();
    }
    bool project() {
        cleared_.reserve(equations_.size());
        for (const auto &equation : equations_) {
            step();
            if (equation.shape()->kind == ShapeKind::Proposition) {
                storage(sum(constraints_.size(), 1));
                constraints_.push_back({equation, Property::Truth});
                continue;
            }
            auto projected = recognized(semantics::detail::rational_form(equation, context()));
            for (auto &condition : projected.conditions) {
                if (depends(condition, variables_.size())) {
                    storage(sum(constraints_.size(), 1));
                    constraints_.push_back(std::move(condition));
                } else if (!premise(std::move(condition))) return false;
            }
            cleared_.push_back(std::move(projected.numerator));
        }
        return true;
    }
    std::vector<Expression> rational_roots(PolynomialSolutions solutions) {
        if (!premises(conditions(solutions))) throw Unsupported{};
        if (std::holds_alternative<AllPolynomialSolutions>(solutions)) throw Unsupported{};
        std::vector<Expression> result;
        if (auto *finite = std::get_if<FinitePolynomialSolutions>(&solutions)) {
            storage(finite->roots.size());
            result.reserve(finite->roots.size());
            for (auto &root : finite->roots) {
                step();
                result.push_back(std::move(root.value));
            }
        }
        return result;
    }
    std::vector<Expression> roots(const Expression &equation, const Expression &variable,
                                 algebra::PolynomialCoefficients coefficients, bool symbolic) {
        auto exact = take(solve::polynomial(equation, variable, domain_, context()));
        if (exact) return rational_roots(std::move(*exact));
        auto &c = coefficients.coefficients;
        if (c.empty() || c.size() > 3 || (!symbolic && c.size() > 2)) throw Unsupported{};
        if (!premises(coefficients.conditions)) throw Unsupported{};
        if (!premise({c.back(), Property::Nonzero})) throw Unsupported{};
        if (c.size() == 1) return {};
        if (c.size() == 2) {
            auto root = normal(take(divide(take(negate(c[0], context())), c[1], context())));
            if (domain_ == RootDomain::Real && !premise({root, Property::Real})) return {};
            return {std::move(root)};
        }
        // Only the symbolic degree-one/two domain needs formulas here. Higher
        // exact-Q degrees and algebraic-coefficient branches use the root owner.
        if (domain_ == RootDomain::Real)
            for (const auto &coefficient : c)
                if (!premise({coefficient, Property::Real})) throw Unsupported{};
        const auto two = take(integer(2, context()));
        const auto four = take(integer(4, context()));
        auto discriminant = normal(take(subtract(take(multiply(c[1], c[1], context())),
            take(multiply(four, take(multiply(c[2], c[0], context())), context())), context())));
        const auto denominator = take(multiply(two, c[2], context()));
        const auto negative_linear = take(negate(c[1], context()));
        const auto repeated = take(semantics::equivalent(discriminant, zero_, context()));
        if (!premises(repeated.conditions())) throw Unsupported{};
        if (repeated.verdict() == Verdict::Proven)
            return {normal(take(divide(negative_linear, denominator, context())))};
        if (domain_ == RootDomain::Real && !premise({discriminant, Property::Nonnegative})) return {};
        // The result has set semantics. An undecided repeated-root specialization
        // is excluded explicitly rather than returning two coincident points.
        if (!premise({discriminant, Property::Nonzero})) throw Unsupported{};
        const auto radical = take(apply(Function::Sqrt, discriminant, context()));
        auto negative = normal(take(divide(take(subtract(negative_linear, radical, context())), denominator, context())));
        auto positive = normal(take(divide(take(add(negative_linear, radical, context())), denominator, context())));
        return {std::move(negative), std::move(positive)};
    }
    Expression bound(const Expression &value) {
        return replacements_.empty() ? value : take(substitute(value, replacements_, context()));
    }
    bool residual(const Expression &value) {
        const auto defined = query(value, Property::Defined);
        if (defined == Verdict::Disproven) return false;
        if (defined == Verdict::Undetermined && !premise({value, Property::Defined})) return false;
        auto proof = take(semantics::equivalent(value, zero_, context()));
        if (!premises(proof.conditions())) return false;
        if (proof.verdict() == Verdict::Undetermined) throw Unsupported{};
        return proof.verdict() == Verdict::Proven;
    }
    bool domains(std::size_t remaining, std::vector<Condition> *guards = nullptr) try {
        for (const auto &condition : constraints_) {
            if (!guards && condition.property == Property::Truth) continue;
            auto bound = take(semantics::substitute(condition, replacements_, context()));
            if (depends(bound, remaining)) continue;
            if (!bound.scope && query(bound.subject, Property::Defined) == Verdict::Disproven) return false;
            if (guards && condition.property == Property::Truth) {
                const auto proof = take(semantics::query(bound, context()));
                if (!proof.conditions().empty() || proof.verdict() == Verdict::Undetermined) {
                    storage(sum(guards->size(), 1));
                    guards->push_back(std::move(bound));
                } else if (proof.verdict() != Verdict::Proven) return false;
                continue;
            }
            if (!premise(std::move(bound))) return false;
        }
        return true;
    } catch (const Failure &failure) {
        if (failure.code == ErrorCode::Domain) return false;
        throw;
    }
    void append() {
        std::vector<Condition> guards;
        if (!domains(0, &guards)) return;
        for (const auto &equation : equations_)
            if (equation.shape() == Shape{} && !residual(bound(equation))) return;
        if (!guards.empty()) {
            storage(sum(result_.components.size(), 1));
            result_.components.push_back({std::move(guards), {point_}});
            return;
        }
        storage(sum(result_.values.size(), 1));
        for (const auto &coordinate : point_) measure(coordinate, output_nodes_);
        result_.values.push_back(point_);
    }
    const std::vector<Expression> &coordinate_roots(std::size_t axis) {
        auto &cached = coordinate_roots_[axis];
        if (cached) return *cached;
        std::vector<Expression> reordered;
        reordered.reserve(variables_.size());
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            step();
            if (i != axis) reordered.push_back(variables_[i]);
        }
        reordered.push_back(variables_[axis]);
        auto basis = recognized(algebra::groebner_basis(cleared_, std::move(reordered), algebra::MonomialOrder::Lex, context()));
        auto eliminated = take(algebra::eliminate(basis, variables_.size() - 1, context()));
        for (const auto &equation : eliminated.polynomials()) {
            step();
            auto solutions = take(solve::polynomial(equation, variables_[axis], domain_, context()));
            if (!solutions || std::holds_alternative<AllPolynomialSolutions>(*solutions)) continue;
            cached = rational_roots(std::move(*solutions));
            return *cached;
        }
        throw Unsupported{};
    }
    void branch(std::size_t remaining, const std::vector<Expression> &candidates) {
        const auto axis = remaining - 1;
        for (const auto &candidate : candidates) {
            step();
            point_[axis] = candidate;
            replacements_.push_back(take(rule(variables_[axis], candidate, context())));
            search(remaining - 1);
            replacements_.pop_back();
        }
    }
    void search(std::size_t remaining) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (remaining && !domains(remaining)) return;
        std::optional<Expression> target;
        std::optional<algebra::PolynomialCoefficients> selected;
        for (const auto &equation : basis_->polynomials()) {
            auto reduced = bound(equation);
            if (!depends(reduced, remaining)) {
                if (!residual(reduced)) return;
                continue;
            }
            if (!remaining || depends(reduced, remaining - 1)) continue;
            auto coefficients = take(algebra::coefficients(reduced, variables_[remaining - 1],
                algebra::CoefficientDomain::Symbolic, context()));
            if (!coefficients || coefficients->coefficients.size() < 2) continue;
            if (!selected || coefficients->coefficients.size() < selected->coefficients.size()) {
                target = std::move(reduced);
                selected = std::move(*coefficients);
            }
        }
        if (!remaining) { append(); return; }
        if (target) {
            std::optional<std::vector<Expression>> candidates;
            try { candidates = roots(*target, variables_[remaining - 1], std::move(*selected), false); }
            catch (const Unsupported &) { /* Use the coordinate's exact-Q eliminant. */ }
            if (candidates) { branch(remaining, *candidates); return; }
        }
        branch(remaining, coordinate_roots(remaining - 1));
    }
    void single_variable() {
        std::optional<Expression> target;
        std::optional<algebra::PolynomialCoefficients> selected;
        for (const auto &equation : cleared_) {
            auto coefficients = recognized(algebra::coefficients(equation, variables_[0],
                algebra::CoefficientDomain::Symbolic, context()));
            if (coefficients.coefficients.empty()) continue;
            if (!selected || coefficients.coefficients.size() < selected->coefficients.size()) {
                target = equation;
                selected = std::move(coefficients);
            }
        }
        if (!target) {
            basis_ = recognized(algebra::groebner_basis(cleared_, variables_, algebra::MonomialOrder::Lex, context()));
            components();
            return;
        }
        auto candidates = roots(*target, variables_[0], std::move(*selected), true);
        for (const auto &candidate : candidates) {
            step();
            point_[0] = candidate;
            replacements_.push_back(take(rule(variables_[0], candidate, context())));
            append();
            replacements_.pop_back();
        }
    }
    void real_generators(const Expression &equation, std::vector<Expression> &generators) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        const auto kind = equation.kind();
        if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::NaryAdd) {
            bool positive = true, negative = true;
            for (std::size_t i = 0; i < equation.child_count() && (positive || negative); ++i) {
                auto term = take(equation.child(i));
                const bool sub = i && kind == Kind::Subtract;
                positive &= query(term, sub ? Property::Nonpositive : Property::Nonnegative) == Verdict::Proven;
                negative &= query(term, sub ? Property::Nonnegative : Property::Nonpositive) == Verdict::Proven;
            }
            // A sum of like-signed real terms vanishes exactly at their common zeros.
            if (positive || negative) {
                for (std::size_t i = 0; i < equation.child_count(); ++i)
                    real_generators(take(equation.child(i)), generators);
                return;
            }
        }
        storage(sum(generators.size(), 1));
        generators.push_back(equation);
    }
    void components() {
        auto solutions = recognized(parametric_detail::components(
            basis_->polynomials(), variables_, domain_, std::move(constraints_), context()));
        for (auto &item : solutions.cases) {
            if (item.values.empty()) continue;
            if (item.conditions.empty()) {
                const auto first = std::partition(item.values.begin(), item.values.end(), [&](const auto &row) {
                    for (std::size_t i = 0; i < variables_.size(); ++i)
                        if (take(detail::structural_equal(row[i], variables_[i], execution_))) return true;
                    return false;
                });
                for (auto point = first; point != item.values.end(); ++point) {
                    storage(sum(result_.values.size(), 1));
                    for (const auto &coordinate : *point) measure(coordinate, output_nodes_);
                    result_.values.push_back(std::move(*point));
                }
                item.values.erase(first, item.values.end());
            }
            if (!item.values.empty()) {
                storage(sum(result_.components.size(), 1));
                result_.components.push_back(std::move(item));
            }
        }
    }
    PolynomialSystemSolutions solve() {
        if (project()) {
            point_.assign(variables_.size(), zero_);
            replacements_.reserve(variables_.size());
            if (variables_.size() == 1) single_variable();
            else {
                basis_ = recognized(algebra::groebner_basis(cleared_, variables_, algebra::MonomialOrder::Lex, context()));
                auto dimension = take(algebra::quotient_dimension(*basis_, context()));
                if (domain_ == RootDomain::Real && std::holds_alternative<algebra::InfiniteQuotientDimension>(dimension)) {
                    std::vector<Expression> generators;
                    for (const auto &equation : cleared_) real_generators(equation, generators);
                    if (generators.size() != cleared_.size()) {
                        cleared_ = std::move(generators);
                        basis_ = recognized(algebra::groebner_basis(cleared_, variables_, algebra::MonomialOrder::Lex, context()));
                        dimension = take(algebra::quotient_dimension(*basis_, context()));
                    }
                }
                if (std::holds_alternative<algebra::InfiniteQuotientDimension>(dimension)) components();
                else if (!take(numeric_equal(std::get<algebra::FiniteQuotientDimension>(dimension).value, zero_, context()))) {
                    coordinate_roots_.resize(variables_.size());
                    search(variables_.size());
                }
            }
        }
        for (const auto &condition : result_.conditions)
            take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
        for (const auto &item : result_.components) {
            for (const auto &condition : item.conditions)
                take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
            for (const auto &row : item.values)
                for (const auto &coordinate : row) measure(coordinate, output_nodes_);
        }
        return std::move(result_);
    }

    detail::Execution execution_;
    const std::vector<Expression> &equations_;
    const std::vector<Expression> &variables_;
    RootDomain domain_;
    Expression zero_;
    std::vector<Expression> cleared_;
    std::vector<Condition> constraints_;
    std::optional<algebra::GroebnerBasis> basis_;
    std::vector<std::optional<std::vector<Expression>>> coordinate_roots_;
    std::vector<Expression> point_;
    std::vector<Rule> replacements_;
    PolynomialSystemSolutions result_;
    std::size_t output_nodes_ = 0;
};
} // namespace

Outcome<std::optional<PolynomialSystemSolutions>> polynomial_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    RootDomain domain, Context &context) {
    return algebra::polynomial_detail::recognized<PolynomialSystemSolutions>([&] {
        SystemWork work(equations, variables, domain, context);
        work.validate();
        return work.scoped();
    });
}

} // namespace lmcas::solve
