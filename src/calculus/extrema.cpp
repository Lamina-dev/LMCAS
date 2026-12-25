#include <lmcas/extrema.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/multivariate.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/polynomial_system.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>

#include "differentiation_internal.hpp"
#include "algebra/algebraic_internal.hpp"
#include "algebra/rational_projection.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
#include "semantics/real_order.hpp"

#include <algorithm>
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
        catch (const algebra::polynomial_detail::Unsupported &) {
            return std::remove_reference_t<decltype(operation().value())>{};
        }
        catch (const Failure &failure) { return failure; }
    });
}

class Extrema {
public:
    explicit Extrema(Context &context) : execution(context) {}
    Context &context() { return execution.context(); }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution));
        if (!value.shape() || value.shape()->kind != ShapeKind::Scalar ||
            detail::ExpressionAccess::get(value)->has_approximation) throw Unresolved{};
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
    int compare(const Expression &left, const Expression &right) {
        auto order = take(detail::compare_real_values(left, right, execution));
        if (!order) throw Unresolved{};
        return *order;
    }
    Expression reduced(Expression value) {
        if (value.number_properties() || value.kind() == ExpressionKind::AlgebraicRoot) return value;
        if (detail::ExpressionAccess::get(value)->has_algebraic) {
            if (auto image = take(detail::selected_root_image(value, execution))) return std::move(*image);
        } else if (auto exact = take(detail::normalize_real_value(value, execution))) return std::move(*exact);
        auto result = take(semantics::simplify(value, context()));
        if (!result.conditions().empty()) throw Unresolved{};
        return result.expression();
    }
    Expression at(const Expression &value, const std::vector<Rule> &rules) {
        return reduced(take(substitute(value, rules, context())));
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
    std::optional<solve::PolynomialSystemSolutions> stationary_system(
        const std::vector<Expression> &equations, const std::vector<Expression> &variables) {
        // Elimination can turn a nonalgebraic equation into a constant after
        // another row fixes a coordinate. Check the full system before binding.
        for (const auto &variable : variables) {
            algebra::polynomial_detail::PolynomialWork ring(variable, algebra::CoefficientDomain::Symbolic, context());
            for (const auto &equation : equations) ring.exact_tree(equation, true);
        }
        return take(solve::polynomial_system(equations, variables, solve::RootDomain::Real, context()));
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

using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::RationalProjection;

// Split only multiplicative factors. Rebuilding the remaining graph without
// cancellation keeps the original rational domain, even for a zero product.
std::optional<Expression> split_exponential(const Expression &value, RationalProjection &projection,
        Coefficients &phase, Execution &execution, bool divisor = false) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    auto &ring = projection.work();
    ring.step();
    if (value.function() == Function::Exp) {
        phase = ring.combined(std::move(phase), ring.input(take(value.child(0))), divisor);
        return ring.one();
    }
    using Kind = ExpressionKind;
    if (value.kind() != Kind::Multiply && value.kind() != Kind::NaryMultiply &&
        value.kind() != Kind::Divide && value.kind() != Kind::Negate) return {};
    const auto &children = detail::compound(*detail::ExpressionAccess::get(value))->children;
    bool changed = false;
    std::size_t index = 0;
    if (children.size() > 2) ring.storage(children.size());
    auto factors = take(detail::map_children(children, [&](const Expression &child) -> Outcome<Expression> {
        const bool denominator = index++ == 1 && value.kind() == Kind::Divide;
        auto factor = split_exponential(child, projection, phase, execution, divisor != denominator);
        if (!factor) return child;
        changed = true;
        return std::move(*factor);
    }));
    if (!changed) return {};
    return take(detail::rebuild_structure(value, std::move(factors), execution));
}

Coefficients stationary_polynomial(const Expression &value, RationalProjection &projection, Execution &execution) {
    Coefficients phase;
    auto factor = split_exponential(value, projection, phase, execution);
    auto &ring = projection.work();
    const auto fraction = projection.input(factor ? *factor : value);
    const auto &p = fraction.numerator, &q = fraction.denominator;
    // (p exp(h)/q)' has the sign of (p' + p h') q - p q' off the holes.
    auto slope = ring.differentiated(p);
    if (phase.size() > 1)
        slope = ring.combined(std::move(slope), ring.convolution(p, ring.differentiated(phase)));
    return ring.combined(ring.convolution(slope, q), ring.convolution(p, ring.differentiated(q)), true);
}

std::optional<ExtremaCandidates> univariate_candidates(const Expression &value, const Expression &variable,
                                                       Extrema &work) try {
    RationalProjection projection(variable, work.context());
    auto slope = stationary_polynomial(value, projection, work.execution);
    if (slope.empty()) return {};
    auto &ring = projection.work();
    const auto curvature = ring.differentiated(slope);
    auto roots = ring.roots(std::move(slope), solve::RootDomain::Real);
    ExtremaCandidates result;
    std::size_t count = 0;
    for (auto &root : roots) {
        bool excluded = false;
        for (const auto &hole : projection.holes())
            if (!work.compare(ring.evaluated(hole, root.value), ring.zero())) { excluded = true; break; }
        if (excluded) continue;
        const int sign = work.compare(ring.evaluated(curvature, root.value), ring.zero());
        work.measure(root.value, count);
        result.points.push_back({{std::move(root.value)}, {}, sign > 0 ? ExtremumClassification::LocalMinimum :
            sign < 0 ? ExtremumClassification::LocalMaximum : ExtremumClassification::Degenerate});
    }
    work.append(ring.premises());
    work.finish(count);
    result.conditions = std::move(work.conditions);
    return result;
} catch (const algebra::polynomial_detail::Unsupported &) {
    return {};
}

class Bounds {
public:
    explicit Bounds(Extrema &work) : work_(work) {}
    void consider(const Expression &value, const std::vector<Expression> &point) {
        const auto update = [&](std::optional<GlobalBound> &bound, bool lower) {
            const auto order = bound ? work_.compare(value, bound->value) : 0;
            if (order && (order < 0) != lower) return;
            if (!bound || order) bound = GlobalBound{value, {}};
            if (!point.empty()) {
                take(work_.execution.terms(bound->points.size() + 1));
                bound->points.push_back(point);
            }
        };
        update(low_, true);
        update(high_, false);
    }
    GlobalExtrema finish() {
        if (!low_) throw Failure{ErrorCode::Domain, "empty optimization domain"};
        std::size_t count = 0;
        for (const auto *bound : {&*low_, &*high_}) {
            work_.measure(bound->value, count);
            for (const auto &point : bound->points)
                for (const auto &coordinate : point) work_.measure(coordinate, count);
        }
        work_.finish(count);
        return {std::move(*low_), std::move(*high_), std::move(work_.conditions)};
    }
private:
    Extrema &work_;
    std::optional<GlobalBound> low_, high_;
};

GlobalExtrema interval_extrema(Extrema &work, const Expression &objective, const Expression &variable,
        Expression domain, const std::vector<Expression> &coordinates, solve::SolutionConditions guards) {
    auto &context = work.context();
    detail::AssumptionScope scope(context, variable);
    if (!guards.restrictions.empty()) {
        std::vector<solve::IntervalCase> branches;
        take(solve::restrict_domain(variable, domain, guards.restrictions, guards.premises, branches, context));
        if (!guards.restrictions.empty()) throw Unresolved{};
    }
    work.append(guards.premises);
    RationalProjection projection(variable, context);
    auto &ring = projection.work();
    auto slope = stationary_polynomial(objective, projection, work.execution);
    const bool constant = slope.empty();
    auto roots = ring.roots(std::move(slope), solve::RootDomain::Real);
    std::sort(roots.begin(), roots.end(), [&](const auto &a, const auto &b) {
        return take(numeric_compare(a.value, b.value, context)) < 0;
    });
    std::vector<Expression> holes;
    for (const auto &hole : projection.holes()) {
        for (const auto &root : ring.roots(ring.copy(hole), solve::RootDomain::Real)) {
            ring.storage(ring.sum(holes.size(), 1));
            holes.push_back(take(sets::interval(root.value, root.value, true, true, context)));
        }
    }
    work.append(ring.premises());
    detail::AssumptionScope premises(context, work.conditions);
    auto spans = holes.empty() ? take(sets::normalize(domain, context)) :
        take(sets::difference(domain, take(sets::interval_union(std::move(holes), context)), context));
    if (!spans) throw Unresolved{};

    Bounds bounds(work);
    const auto attained = [&](const Expression &point) {
        const std::vector<Rule> rules{take(rule(variable, point, context))};
        std::vector<Expression> row;
        if (coordinates.empty()) row.push_back(point);
        else {
            row.reserve(coordinates.size());
            for (const auto &coordinate : coordinates) row.push_back(work.at(coordinate, rules));
        }
        bounds.consider(work.at(objective, rules), row);
    };
    const auto boundary = [&](const Expression &point, bool closed, LimitDirection side) {
        if (closed) return attained(point);
        if (const auto p = point.number_properties(); p && !p->finite) side = LimitDirection::Both;
        auto limit = take(calculus::limit(take(lmcas::limit(objective,
            {variable, point, BindingDomain::Real, side}, context)), context));
        const auto *result = std::get_if<semantics::Result>(&limit);
        if (!result || result->kind() != ResultKind::Value) throw Unresolved{};
        bounds.consider(result->expression(), {});
    };
    auto root = roots.begin();
    for (std::size_t i = 0; i < spans->child_count(); ++i) {
        const auto span = take(spans->child(i));
        const auto lower = take(span.child(0)), upper = take(span.child(1));
        if (!work.compare(lower, upper)) { attained(lower); continue; }
        if (constant) throw Unresolved{};
        const auto closure = *span.interval_closure();
        boundary(lower, closure.lower_closed, LimitDirection::FromAbove);
        while (root != roots.end() && work.compare(root->value, lower) <= 0) ++root;
        while (root != roots.end() && work.compare(root->value, upper) < 0) {
            attained(root->value);
            ++root;
        }
        boundary(upper, closure.upper_closed, LimitDirection::FromBelow);
    }
    return bounds.finish();
}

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
        if (variables.size() == 1) {
            auto result = univariate_candidates(value, variables.front(), work);
            if (result) return result;
        }
        const auto gradient = work.gradient(value, variables);
        auto finite = work.stationary_system(gradient, variables);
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
        const auto solutions = work.stationary_system(equations, all_variables);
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

Outcome<std::optional<GlobalExtrema>> global_extrema(
    Expression objective, Expression variable, Expression domain, Context &context,
    std::vector<Condition> inherited) {
    return guarded([&]() -> Outcome<std::optional<GlobalExtrema>> {
        Extrema work(context);
        const std::vector<Expression> variables{variable};
        work.variables(variables);
        work.scalar(objective);
        take(detail::measure(domain, work.execution));
        if (domain.kind() != ExpressionKind::Interval && domain.kind() != ExpressionKind::IntervalUnion)
            throw Failure{ErrorCode::InvalidArgument, "optimization domain must be an interval or interval union"};
        if (detail::ExpressionAccess::get(domain)->has_approximation ||
            take(detail::occurs_free(domain, variable, work.execution))) throw Unresolved{};
        auto guards = take(solve::solution_conditions(variables, true, std::move(inherited), context));
        return std::optional<GlobalExtrema>{interval_extrema(work, objective, variable,
            std::move(domain), {}, std::move(guards))};
    });
}

Outcome<std::optional<GlobalExtrema>> global_extrema(
    Expression objective, Expression constraint, const std::vector<Expression> &variables,
    const std::vector<solve::Inequality> &restrictions, Context &context, std::vector<Condition> inherited) {
    return guarded([&]() -> Outcome<std::optional<GlobalExtrema>> {
        Extrema work(context);
        work.variables(variables);
        work.scalar(objective);
        if (constraint.relation_op() == RelationOp::Equal)
            constraint = take(subtract(take(constraint.child(0)), take(constraint.child(1)), context));
        work.scalar(constraint);
        take(work.execution.terms(restrictions.size()));
        for (const auto &restriction : restrictions) work.scalar(restriction.expression);
        auto guards = take(solve::solution_conditions(variables, true, std::move(inherited), context));
        const auto real = real_variables(variables);
        detail::AssumptionScope scope(context, real);
        const auto level = take(algebra::multivariate_properties(constraint, variables, context));
        if (!level) throw Unresolved{};
        if (take(numeric_equal(level->total_degree, take(integer(1, context)), context))) {
            if (variables.size() != 2) throw Unresolved{};
            std::vector<Expression> occupied{objective, constraint, variables[0], variables[1]};
            for (const auto &restriction : restrictions) occupied.push_back(restriction.expression);
            for (const auto &guard : guards.restrictions) {
                auto symbols = take(semantics::detail::condition_free_variables(guard, work.execution));
                take(work.execution.terms(occupied.size() + symbols.size()));
                occupied.insert(occupied.end(), symbols.begin(), symbols.end());
            }
            auto line = work.affine({constraint}, variables, take(vector(std::move(occupied), context)));
            if (line.size() != 1 || line[0].parameters.size() != 1 || !work.conditions.empty()) throw Unresolved{};
            const auto &parameter = line[0].parameters[0];
            const auto rules = work.replacements(variables, line[0].coordinates);
            std::vector<solve::Inequality> reduced;
            reduced.reserve(restrictions.size());
            for (const auto &restriction : restrictions)
                reduced.push_back({take(substitute(restriction.expression, rules, context)), restriction.relation});
            auto feasible = take(solve::inequalities(reduced, parameter, context));
            if (!feasible) throw Unresolved{};
            work.append(feasible->conditions);
            guards.restrictions = take(semantics::specialize_conditions(guards.restrictions, rules, context));
            return std::optional<GlobalExtrema>{interval_extrema(work, take(substitute(objective, rules, context)),
                parameter, std::move(feasible->intervals), line[0].coordinates, std::move(guards))};
        }
        if (!restrictions.empty() || !guards.restrictions.empty() ||
            !take(numeric_equal(level->total_degree, take(integer(2, context)), context)) ||
            !take(algebra::multivariate_properties(objective, variables, context))) throw Unresolved{};
        work.append(guards.premises);

        // A definite quadratic has compact levels. Only its center can be
        // singular; away from that level the multiplier equations are necessary.
        auto center = take(find_extrema(constraint, variables, context));
        if (!center || !center->conditions.empty() || center->points.size() != 1 ||
            !center->points[0].parameters.empty()) throw Unresolved{};
        const auto &point = center->points[0];
        const bool convex = point.classification == ExtremumClassification::LocalMinimum;
        if (!convex && point.classification != ExtremumClassification::LocalMaximum) throw Unresolved{};
        const auto rules = work.replacements(variables, point.coordinates);
        const auto sign = work.compare(work.at(constraint, rules), take(integer(0, context)));
        Bounds bounds(work);
        if (!sign) {
            bounds.consider(work.at(objective, rules), point.coordinates);
        } else if ((sign < 0) == convex) {
            auto candidates = take(lagrange_candidates(objective, {constraint}, variables, context));
            if (!candidates || !candidates->conditions.empty() || candidates->values.empty()) throw Unresolved{};
            for (auto &row : candidates->values) {
                const auto value = work.at(objective, work.replacements(variables, row));
                for (auto &coordinate : row) coordinate = work.reduced(std::move(coordinate));
                bounds.consider(value, row);
            }
        }
        return std::optional<GlobalExtrema>{bounds.finish()};
    });
}
} // namespace lmcas::calculus
