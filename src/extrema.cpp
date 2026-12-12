#include <lmcas/extrema.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/polynomial_system.hpp>
#include <lmcas/rules.hpp>

#include "differentiation_internal.hpp"
#include "expression_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"

#include <type_traits>

namespace lmcas::calculus {
namespace {
using detail::Execution;
using semantics::Condition;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}
template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    return detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Unresolved &) { return std::remove_reference_t<decltype(operation().value())>{}; }
        catch (const Failure &failure) { return failure; }
    });
}

class Extrema {
public:
    explicit Extrema(Context &context) : execution(context) {}
    Context &context() { return execution.context(); }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution));
        if (!value.shape() || value.shape()->kind != ShapeKind::Scalar) throw Unresolved{};
    }
    void variables(const std::vector<Expression> &values) {
        take(execution.step());
        if (values.empty()) throw Failure{ErrorCode::InvalidArgument, "variable list cannot be empty"};
        take(execution.terms(values.size()));
        for (std::size_t i = 0; i < values.size(); ++i) {
            take(detail::measure(values[i], execution));
            if (values[i].kind() != ExpressionKind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "extrema variables must be symbols"};
            for (std::size_t j = 0; j < i; ++j)
                if (take(detail::structural_equal(values[i], values[j], execution)))
                    throw Failure{ErrorCode::InvalidArgument, "extrema variables must be distinct"};
        }
    }
    void append(const Condition &condition) {
        for (const auto &old : conditions) {
            take(execution.step());
            if (take(semantics::detail::condition_equal(old, condition, execution))) return;
        }
        take(execution.terms(conditions.size() + 1));
        conditions.push_back(condition);
    }
    void append(const std::vector<Condition> &premises) {
        for (const auto &condition : premises) append(condition);
    }
    bool independent(const Expression &value, const std::vector<Expression> &variables) {
        for (const auto &variable : variables)
            if (take(detail::occurs_free(value, variable, execution))) return false;
        return true;
    }
    Expression normal(Expression value) {
        detail::AssumptionScope scope(context(), conditions);
        auto result = take(semantics::detail::polynomial_normal_form(value, context()));
        append(result.conditions());
        return result.expression();
    }
    std::vector<Expression> gradient(const Expression &value, const std::vector<Expression> &variables) {
        std::vector<Expression> result;
        result.reserve(variables.size());
        for (const auto &variable : variables) {
            const auto partial = [&] {
                detail::AssumptionScope scope(context(), conditions);
                return take(detail::differentiate_with_conditions(value, variable, context()));
            }();
            if (partial.kind() == ResultKind::Unevaluated) throw Unresolved{};
            append(partial.conditions());
            result.push_back(partial.expression());
        }
        return result;
    }
    bool require(const Expression &value, Property property, bool truth = true) {
        return require({value, property, truth});
    }
    bool require(const Condition &condition) {
        auto checked = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return semantics::query(condition, context());
        }();
        if (!checked && checked.error().code == ErrorCode::Domain) return false;
        const auto proof = take(std::move(checked));
        append(proof.conditions());
        if (proof.verdict() == Verdict::Disproven) return false;
        if (proof.verdict() == Verdict::Undetermined) {
            if (take(semantics::detail::condition_free_variables(condition, execution)).empty()) throw Unresolved{};
            append(condition);
        }
        return true;
    }
    std::vector<Rule> replacements(const std::vector<Expression> &variables,
                                   const std::vector<Expression> &values) {
        if (variables.size() != values.size())
            throw Failure{ErrorCode::InternalInvariant, "stationary solution dimension differs"};
        std::vector<Rule> result;
        result.reserve(variables.size());
        for (std::size_t i = 0; i < variables.size(); ++i)
            result.push_back(take(rule(variables[i], values[i], context())));
        return result;
    }
    bool certify(const std::vector<Expression> &sources, const std::vector<Expression> &equations,
                 const std::vector<Condition> &premises, const std::vector<Rule> &rules) try {
        for (const auto &source : sources) {
            const auto value = take(substitute(source, rules, context()));
            if (!require(value, Property::Defined) || !require(value, Property::Real)) return false;
        }
        for (const auto &condition : premises) {
            if (!require(take(semantics::substitute(condition, rules, context())))) return false;
        }
        for (const auto &equation : equations) {
            const auto value = take(substitute(equation, rules, context()));
            if (!require(value, Property::Defined) || !require(value, Property::Real)) return false;
            const auto proof = [&] {
                detail::AssumptionScope scope(context(), conditions);
                return take(semantics::query(normal(value), Property::Nonzero, context()));
            }();
            append(proof.conditions());
            if (proof.verdict() == Verdict::Proven) return false;
            if (proof.verdict() != Verdict::Disproven) throw Unresolved{};
        }
        return true;
    } catch (const Failure &failure) {
        if (failure.code == ErrorCode::Domain) return false;
        throw;
    }
    std::size_t entries(std::size_t rows, std::size_t cols) {
        const auto limit = execution.limits().max_output_nodes;
        if (cols && rows > limit / cols)
            throw Failure{ErrorCode::ResourceLimit, "extrema matrix budget exhausted"};
        const auto count = rows * cols;
        take(execution.terms(count));
        take(execution.nodes(count));
        return count;
    }
    std::vector<CriticalPoint> affine(const std::vector<Expression> &equations,
                                      const std::vector<Expression> &variables, const Expression &occupied) {
        std::vector<Expression> coefficients, rhs;
        coefficients.reserve(entries(equations.size(), variables.size()));
        rhs.reserve(equations.size());
        const auto zero = take(integer(0, context()));
        for (auto remainder : equations) {
            for (const auto &variable : variables) {
                auto row = take(algebra::coefficients(remainder, variable,
                    algebra::CoefficientDomain::Symbolic, context()));
                if (!row || row->coefficients.size() > 2) throw Unresolved{};
                append(row->conditions);
                const auto coefficient = row->coefficients.size() == 2 ? row->coefficients[1] : zero;
                if (!independent(coefficient, variables)) throw Unresolved{};
                coefficients.push_back(coefficient);
                remainder = row->coefficients.empty() ? zero : row->coefficients[0];
            }
            if (!independent(remainder, variables)) throw Unresolved{};
            rhs.push_back(take(negate(remainder, context())));
        }
        const auto solved = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(linear_algebra::solve(take(matrix(equations.size(), variables.size(),
                std::move(coefficients), context())), take(vector(std::move(rhs), context())), context()));
        }();
        if (!solved) throw Unresolved{};
        if (std::holds_alternative<linear_algebra::InconsistentSolution>(*solved)) return {};
        CriticalPoint point{{}, {}, ExtremumClassification::Inconclusive};
        point.coordinates.reserve(variables.size());
        if (const auto *unique = std::get_if<linear_algebra::UniqueSolution>(&*solved)) {
            for (std::size_t i = 0; i < variables.size(); ++i)
                point.coordinates.push_back(take(unique->values.child(i)));
        } else {
            const auto &family = std::get<linear_algebra::ParametricSolution>(*solved);
            point.parameters.reserve(family.free_columns.size());
            for (std::size_t i = 0; i < family.free_columns.size(); ++i)
                point.parameters.push_back(take(detail::fresh_variable("critical_" + std::to_string(i),
                    {&occupied}, execution)));
            for (std::size_t i = 0; i < variables.size(); ++i) {
                auto coordinate = take(family.particular.child(i));
                for (std::size_t j = 0; j < point.parameters.size(); ++j)
                    coordinate = take(add(coordinate, take(multiply(
                        take(family.basis.child(i * point.parameters.size() + j)), point.parameters[j], context())), context()));
                point.coordinates.push_back(normal(std::move(coordinate)));
            }
        }
        std::vector<CriticalPoint> result;
        result.push_back(std::move(point));
        return result;
    }
    ExtremumClassification classify(const semantics::Result &hessian, const std::vector<Rule> &rules) {
        if (hessian.kind() == ResultKind::Unevaluated) return ExtremumClassification::Inconclusive;
        Extrema premises(context());
        premises.append(conditions);
        for (const auto &condition : hessian.conditions()) {
            const auto substituted = take(semantics::substitute(condition, rules, context()));
            auto proof = [&] {
                detail::AssumptionScope scope(context(), premises.conditions);
                return semantics::query(substituted, context());
            }();
            if (!proof && proof.error().code == ErrorCode::Domain) return ExtremumClassification::Inconclusive;
            const auto checked = take(std::move(proof));
            if (checked.verdict() != Verdict::Proven)
                return ExtremumClassification::Inconclusive;
            premises.append(checked.conditions());
        }
        const auto classified = [&] {
            detail::AssumptionScope scope(context(), premises.conditions);
            return linear_algebra::classify_quadratic_form(
                take(substitute(hessian.expression(), rules, context())), context());
        }();
        if (!classified && classified.error().code == ErrorCode::Domain) return ExtremumClassification::Inconclusive;
        const auto kind = take(classified);
        if (!kind) return ExtremumClassification::Inconclusive;
        append(premises.conditions);
        using Q = linear_algebra::QuadraticClassification;
        switch (*kind) {
        case Q::PositiveDefinite: return ExtremumClassification::LocalMinimum;
        case Q::NegativeDefinite: return ExtremumClassification::LocalMaximum;
        case Q::Indefinite: return ExtremumClassification::Saddle;
        case Q::PositiveSemidefinite:
        case Q::NegativeSemidefinite: return ExtremumClassification::Degenerate;
        }
        return ExtremumClassification::Inconclusive;
    }
    void measure(const Expression &value, std::size_t &count) {
        take(detail::measure(value, execution));
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution.limits().max_output_nodes - count)
            throw Failure{ErrorCode::ResourceLimit, "extrema result occurrence budget exhausted"};
        count += size;
    }
    void finish(std::size_t &count) {
        for (const auto &condition : conditions)
            take(semantics::detail::measure_condition(condition, execution, count));
    }
    Execution execution;
    std::vector<Condition> conditions;
};

std::vector<Condition> real_variables(const std::vector<Expression> &variables) {
    std::vector<Condition> facts;
    facts.reserve(variables.size());
    for (const auto &variable : variables) facts.push_back({variable, Property::Real});
    return facts;
}
} // namespace

Outcome<std::optional<ExtremaCandidates>> find_extrema(
    Expression value, const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<std::optional<ExtremaCandidates>> {
        Extrema work(context);
        work.variables(variables);
        work.scalar(value);
        const auto real = real_variables(variables);
        detail::AssumptionScope scope(context, real);
        const auto gradient = work.gradient(value, variables);
        auto finite = take(solve::polynomial_system(gradient, variables, solve::RootDomain::Real, context));
        Extrema output(context);
        std::vector<CriticalPoint> points;
        if (finite && finite->components.empty()) {
            output.append(finite->conditions);
            take(work.execution.terms(finite->values.size()));
            points.reserve(finite->values.size());
            for (auto &coordinates : finite->values)
                points.push_back({std::move(coordinates), {}, ExtremumClassification::Inconclusive});
        } else {
            auto occupied = variables;
            occupied.push_back(value);
            points = work.affine(gradient, variables, take(vector(std::move(occupied), context)));
        }
        if (points.empty()) {
            std::size_t count = 0;
            output.finish(count);
            return std::optional<ExtremaCandidates>{ExtremaCandidates{{}, std::move(output.conditions)}};
        }
        const auto hessian = calculus::hessian(value, variables, context);
        if (!hessian && hessian.error().code != ErrorCode::Domain) throw hessian.error();
        ExtremaCandidates result;
        result.points.reserve(points.size());
        for (auto &point : points) {
            Extrema candidate(context);
            candidate.append(output.conditions);
            const auto parameters = real_variables(point.parameters);
            candidate.append(parameters);
            detail::AssumptionScope parameter_scope(context, parameters);
            const auto rules = candidate.replacements(variables, point.coordinates);
            if (!candidate.certify({value}, gradient, work.conditions, rules)) continue;
            if (hessian) point.classification = candidate.classify(hessian.value(), rules);
            output.append(candidate.conditions);
            result.points.push_back(std::move(point));
        }
        std::size_t count = 0;
        for (const auto &point : result.points) {
            for (const auto &coordinate : point.coordinates) output.measure(coordinate, count);
            for (const auto &parameter : point.parameters) output.measure(parameter, count);
        }
        output.finish(count);
        result.conditions = std::move(output.conditions);
        return std::optional<ExtremaCandidates>{std::move(result)};
    });
}

Outcome<std::optional<LagrangeCandidates>> lagrange_candidates(
    Expression objective, const std::vector<Expression> &constraints,
    const std::vector<Expression> &variables, Context &context) {
    return guarded([&]() -> Outcome<std::optional<LagrangeCandidates>> {
        Extrema work(context);
        work.variables(variables);
        if (constraints.empty()) throw Failure{ErrorCode::InvalidArgument, "constraint list cannot be empty"};
        take(work.execution.terms(constraints.size()));
        work.scalar(objective);
        for (const auto &constraint : constraints) work.scalar(constraint);
        auto sources = constraints;
        sources.push_back(objective);
        auto occupied_values = sources;
        occupied_values.insert(occupied_values.end(), variables.begin(), variables.end());
        const auto occupied = take(vector(std::move(occupied_values), context));
        auto all_variables = variables;
        for (std::size_t i = 0; i < constraints.size(); ++i) {
            take(work.execution.terms(all_variables.size() + 1));
            all_variables.push_back(take(detail::fresh_variable("lambda_" + std::to_string(i + 1),
                {&occupied}, work.execution)));
        }
        const auto real = real_variables(all_variables);
        detail::AssumptionScope scope(context, real);
        auto equations = work.gradient(objective, variables);
        for (std::size_t j = 0; j < constraints.size(); ++j) {
            const auto gradient = work.gradient(constraints[j], variables);
            for (std::size_t i = 0; i < variables.size(); ++i)
                equations[i] = take(subtract(equations[i], take(multiply(all_variables[variables.size() + j],
                    gradient[i], context)), context));
        }
        for (auto &equation : equations) equation = work.normal(std::move(equation));
        equations.insert(equations.end(), constraints.begin(), constraints.end());
        const auto solutions = take(solve::polynomial_system(equations, all_variables, solve::RootDomain::Real, context));
        if (!solutions || !solutions->components.empty()) throw Unresolved{};
        Extrema output(context);
        output.append(solutions->conditions);
        LagrangeCandidates result;
        take(work.execution.terms(solutions->values.size()));
        result.values.reserve(solutions->values.size());
        for (const auto &coordinates : solutions->values) {
            Extrema candidate(context);
            candidate.append(output.conditions);
            const auto rules = candidate.replacements(all_variables, coordinates);
            if (!candidate.certify(sources, equations, work.conditions, rules)) continue;
            output.append(candidate.conditions);
            std::vector<Expression> projected(coordinates.begin(), coordinates.begin() + variables.size());
            bool duplicate = false;
            for (const auto &old : result.values) {
                duplicate = true;
                for (std::size_t i = 0; i < old.size(); ++i) {
                    const auto proof = take(semantics::equivalent(old[i], projected[i], context));
                    if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) { duplicate = false; break; }
                }
                if (duplicate) break;
            }
            if (!duplicate) result.values.push_back(std::move(projected));
        }
        std::size_t count = 0;
        for (const auto &point : result.values)
            for (const auto &coordinate : point) output.measure(coordinate, count);
        output.finish(count);
        result.conditions = std::move(output.conditions);
        return std::optional<LagrangeCandidates>{std::move(result)};
    });
}
} // namespace lmcas::calculus
