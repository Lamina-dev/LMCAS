#include <lmcas/solve.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/transcendental_factor.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>

#include "bounded_families.hpp"
#include "semantics/tasks_internal.hpp"

#include <algorithm>
#include <array>
#include <unordered_map>

namespace lmcas::solve {
namespace {
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using semantics::detail::checked;
using semantics::detail::take;

RootDomain default_domain(const Expression &variable, detail::Execution &execution) {
    auto &context = execution.context();
    if (const auto *assumptions = context.assumptions()) {
        for (const auto &fact : assumptions->facts()) {
            take(execution.step());
            if (fact.truth && fact.property == Property::Complex &&
                take(detail::structural_equal(fact.subject, variable, execution))) {
                const auto proof = take(semantics::query(variable, Property::Real, context));
                if (take(semantics::resolve(proof, context)) != Verdict::Proven) return RootDomain::Complex;
                break;
            }
        }
    }
    return RootDomain::Real;
}

bool contains(const Conditions &conditions, const Condition &condition, detail::Execution &execution) {
    return std::any_of(conditions.begin(), conditions.end(), [&](const auto &prior) {
        return take(semantics::detail::condition_equal(prior, condition, execution));
    });
}

void append(Conditions &conditions, Condition condition, detail::Execution &execution) {
    if (contains(conditions, condition, execution)) return;
    take(execution.terms(conditions.size() + 1));
    conditions.push_back(std::move(condition));
}

template<class Variables>
SolutionConditions split(const Variables &variables, bool real, Conditions inherited, detail::Execution &execution) {
    const auto depends = [&](const Condition &fact) {
        for (const auto &variable : variables)
            if (take(semantics::detail::condition_occurs_free(fact, variable, execution))) return true;
        return false;
    };
    auto &context = execution.context();
    SolutionConditions result;
    for (auto &fact : inherited) {
        take(semantics::detail::validate_condition(fact, context));
        auto &target = depends(fact) ? result.restrictions : result.premises;
        append(target, std::move(fact), execution);
    }
    const auto *assumptions = context.assumptions();
    if (!assumptions || assumptions->facts().empty()) return result;
    Conditions domains;
    domains.reserve(variables.size());
    for (const auto &variable : variables)
        domains.push_back({variable, real ? Property::Real : Property::Complex});
    const auto base = take(Assumptions::empty(context));
    const auto implied = take(base->with_facts(std::move(domains), context));
    for (const auto &fact : assumptions->facts()) {
        if (depends(fact) && !contains(implied->facts(), fact, execution))
            append(result.restrictions, fact, execution);
    }
    return result;
}

template<class Rules>
bool accept(const Rules &replacements, const Conditions &restrictions, Conditions &guards,
            detail::Execution &execution) {
    auto &context = execution.context();
    for (const auto &fact : restrictions) {
        auto bound = semantics::substitute(fact, replacements, context);
        if (!bound && bound.error().code == ErrorCode::Domain) return false;
        auto condition = take(std::move(bound));
        // An unchanged coordinate is still free. Its own assumptions cannot
        // discharge the restriction on the returned component.
        if (!take(semantics::detail::condition_equal(condition, fact, execution))) {
            auto proof = semantics::query(condition, context);
            if (!proof && proof.error().code == ErrorCode::Domain) return false;
            const auto verdict = take(semantics::resolve(take(std::move(proof)), context));
            if (verdict == Verdict::Disproven) return false;
            if (verdict == Verdict::Proven) continue;
        }
        const auto prior = std::find_if(guards.begin(), guards.end(), [&](const auto &guard) {
            return take(semantics::detail::condition_equal(guard, condition, execution, false));
        });
        if (prior != guards.end()) {
            if (prior->truth != condition.truth) return false;
            continue;
        }
        take(execution.terms(guards.size() + 1));
        guards.push_back(std::move(condition));
    }
    return true;
}

std::optional<RealSolutionFamilies> complex_exponential(const Expression &scalar, const Expression &variable,
                                                       detail::Execution &execution) {
    auto &context = execution.context();
    detail::AssumptionScope domain(context, variable, BindingDomain::Complex);
    const auto substitution = take(algebra::substitution_polynomial(scalar, variable, context));
    if (!substitution || substitution->atom.function() != Function::Exp ||
        take(semantics::check_conditions(substitution->conditions, context)) != Verdict::Proven) return {};
    const auto proven = [&](const Expression &x, Property property) {
        return take(semantics::resolve(take(semantics::query(x, property, context)), context)) == Verdict::Proven;
    };
    const auto affine = [&](const Expression &value, const Expression &symbol) {
        auto result = take(algebra::coefficients(value, symbol, algebra::CoefficientDomain::Symbolic, context));
        if (result && (result->coefficients.size() != 2 ||
            take(semantics::check_conditions(result->conditions, context)) != Verdict::Proven ||
            !proven(result->coefficients[1], Property::Nonzero))) result.reset();
        return result;
    };
    const auto phase = affine(take(substitution->atom.child(0)), variable);
    if (!phase) return {};
    const auto outer = affine(substitution->polynomial, substitution->variable);
    if (!outer) return {};
    auto target = take(divide(take(negate(outer->coefficients[0], context)), outer->coefficients[1], context));
    target = take(semantics::normalize(std::move(target), context));
    if (!proven(target, Property::Finite)) return {};
    if (proven(target, Property::Zero)) return RealSolutionFamilies{};
    Conditions conditions;
    if (!proven(target, Property::Nonzero)) conditions.push_back({target, Property::Nonzero});
    detail::AssumptionScope nonzero(context, conditions);
    const auto k = take(detail::fresh_variable("k", {&scalar, &variable}, execution));
    const auto zero = take(integer(0, context)), one = take(integer(1, context));
    const auto pi = take(apply(Function::Acos, take(integer(-1, context)), context));
    auto turns = take(multiply(take(integer(2, context)), k, context));
    // On the negative real axis expose the principal half-turn explicitly.
    if (proven(target, Property::Negative)) {
        turns = take(add(turns, one, context));
        target = take(negate(target, context));
    }
    auto value = take(multiply(take(complex(zero, one, context)), take(multiply(turns, pi, context)), context));
    if (!same_structure(target, one))
        value = take(add(take(apply(Function::Ln, target, context)), value, context));
    const auto &c = phase->coefficients;
    if (!proven(c[0], Property::Zero)) value = take(subtract(value, c[0], context));
    if (!same_structure(c[1], one)) value = take(divide(value, c[1], context));
    std::size_t nodes = detail::ExpressionAccess::get(value)->occurrences;
    if (nodes == std::numeric_limits<std::size_t>::max())
        throw Failure{ErrorCode::ResourceLimit, "solution output size overflow"};
    take(execution.nodes(++nodes));
    for (const auto &fact : conditions) take(semantics::detail::measure_condition(fact, execution, nodes));
    return RealSolutionFamilies{{{std::move(value), {k}, std::move(conditions), 1}}};
}

struct IndexBound { bool lower; std::int64_t index; };

std::optional<IndexBound> index_bound(const Condition &condition, const Expression &parameter,
                                      detail::Execution &execution) {
    auto &context = execution.context();
    detail::AssumptionScope integers(context, parameter, BindingDomain::Integer);
    const auto predicate = take(condition_predicate(condition, context));
    if (!predicate || !predicate->relation_op()) return {};
    const auto op = *predicate->relation_op();
    if (op == RelationOp::Equal || op == RelationOp::NotEqual) return {};
    auto difference = take(subtract(take(predicate->child(0)), take(predicate->child(1)), context));
    auto line = take(algebra::coefficients(difference, parameter, algebra::CoefficientDomain::Symbolic, context));
    if (!line || !line->conditions.empty() || line->coefficients.size() != 2) return {};
    auto &c = line->coefficients;
    for (auto &entry : c) entry = take(semantics::normalize(std::move(entry), context));
    // Cancel a common pi/2 before rounding. Never round a numerical
    // approximation to decide whether an endpoint belongs to the family.
    auto offset = detail::half_pi_multiple(c[0], execution);
    auto step = detail::half_pi_multiple(c[1], execution);
    const auto *a = offset && step ? &*offset : detail::number(c[0]);
    const auto *b = offset && step ? &*step : detail::number(c[1]);
    if (!a || !b || a->is_approximate() || b->is_approximate() ||
        !a->is_finite() || !b->is_finite() || b->is_zero()) return {};
    const bool lower = (op == RelationOp::Greater || op == RelationOp::GreaterEqual) != b->is_negative();
    const bool strict = op == RelationOp::Greater || op == RelationOp::Less;
    const auto boundary = take(detail::Number::divide(take(a->negate(execution)), *b, execution));
    auto bound = take(detail::make_number(boundary.integer_image(lower != strict ? Function::Ceil : Function::Floor,
                                                                 execution), execution));
    if (strict) bound = take(add(bound, take(integer(lower ? 1 : -1, context)), context));
    auto index = take(numbers::to_int64(bound, context));
    if (!index) return {};
    return IndexBound{lower, *index};
}

} // namespace

void expand_bounded(std::vector<RealSolutionFamily> &families, detail::Execution &execution) {
    auto &context = execution.context();
    std::vector<RealSolutionFamily> points;
    std::unordered_multimap<std::uint64_t, std::size_t> seen;
    std::size_t nodes = 0;
    const auto expand = [&](const RealSolutionFamily &family) {
        if (family.integer_parameters.size() != 1 || family.conditions.size() < 2) return false;
        const auto &k = family.integer_parameters.front();
        std::optional<std::int64_t> first, last;
        Conditions remaining;
        for (const auto &condition : family.conditions) {
            auto bound = index_bound(condition, k, execution);
            if (!bound) remaining.push_back(condition);
            else if (bound->lower) {
                if (!first || *first < bound->index) first = bound->index;
            } else if (!last || *last > bound->index) last = bound->index;
        }
        if (!first || !last) return false;
        for (auto i = *first; i <= *last; ++i) {
            take(execution.step());
            auto replacement = take(rule(k, take(integer(i, context)), context));
            Conditions guards;
            if (accept(replacement, remaining, guards, execution)) {
                auto value = take(semantics::normalize(take(substitute(family.value, replacement, context)), context));
                if (auto angle = detail::half_pi_multiple(value, execution)) {
                    auto multiple = take(detail::make_number(detail::Number::divide(*angle,
                        take(detail::Number::integer(2, execution)), execution), execution));
                    auto pi = take(apply(Function::Acos, take(integer(-1, context)), context));
                    value = take(semantics::normalize(take(multiply(multiple, pi, context)), context));
                }
                const auto duplicate = [&] {
                    if (families.size() == 1) return false;
                    const auto key = structural_hash(value);
                    auto matches = seen.equal_range(key);
                    for (auto it = matches.first; it != matches.second; ++it) {
                        take(execution.step());
                        auto &point = points[it->second];
                        if (same_structure(value, point.value) &&
                            std::equal(guards.begin(), guards.end(), point.conditions.begin(), point.conditions.end(),
                                [](const auto &a, const auto &b) { return semantics::same_structure(a, b); })) {
                            if (point.multiplicity != family.multiplicity) point.multiplicity = 0;
                            return true;
                        }
                    }
                    seen.emplace(key, points.size());
                    return false;
                };
                if (!duplicate()) {
                    const auto size = detail::ExpressionAccess::get(value)->occurrences;
                    if (size > execution.limits().max_output_nodes - nodes)
                        throw Failure{ErrorCode::ResourceLimit, "solution output size overflow"};
                    nodes += size;
                    for (const auto &fact : guards) take(semantics::detail::measure_condition(fact, execution, nodes));
                    take(execution.terms(points.size() + 1));
                    points.push_back({std::move(value), {}, std::move(guards), family.multiplicity});
                }
            }
            if (i == *last) break;
        }
        return true;
    };
    families.erase(std::remove_if(families.begin(), families.end(), expand), families.end());
    take(execution.terms(families.size() + points.size()));
    if (families.empty()) families = std::move(points);
    else for (auto &point : points) families.push_back(std::move(point));
}

namespace {
void avoid_capture(RealSolutionFamily &family, const Expression &source, const Expression &variable,
                   const SolutionConditions &constraints, detail::Execution &execution) {
    auto &context = execution.context();
    for (auto &parameter : family.integer_parameters) {
        const auto mentions = [&](const auto &fact) {
            return take(semantics::detail::condition_occurs_free(fact, parameter, execution));
        };
        if (std::none_of(constraints.restrictions.begin(), constraints.restrictions.end(), mentions) &&
            std::none_of(constraints.premises.begin(), constraints.premises.end(), mentions)) continue;
        // Reserve the outer names for freshening only. They must not be
        // treated as assumptions about the original local parameter.
        auto fresh = [&] {
            detail::AssumptionScope outer(context, constraints.premises);
            detail::AssumptionScope bound(context, constraints.restrictions);
            detail::AssumptionScope local(context, family.conditions);
            return take(detail::fresh_variable("k", {&source, &variable, &family.value}, execution));
        }();
        const auto replacement = take(rule(parameter, fresh, context));
        family.value = take(substitute(std::move(family.value), replacement, context));
        for (auto &fact : family.conditions)
            fact = take(semantics::substitute(std::move(fact), replacement, context));
        parameter = std::move(fresh);
    }
}
} // namespace

Outcome<SolutionConditions> solution_conditions(const std::vector<Expression> &variables,
    bool real, Conditions inherited, Context &context) {
    return checked([&]() -> Outcome<SolutionConditions> {
        detail::Execution execution(context);
        take(execution.step());
        take(execution.terms(variables.size()));
        return split(variables, real, std::move(inherited), execution);
    });
}

Outcome<void> append_conditions(Conditions &result, Conditions conditions, Context &context) {
    return checked([&]() -> Outcome<void> {
        detail::Execution execution(context);
        take(execution.step());
        for (auto &fact : conditions) append(result, std::move(fact), execution);
        return {};
    });
}

Outcome<bool> constrain(const std::vector<Expression> &variables, const std::vector<Expression> &values,
    const Conditions &restrictions, Conditions &guards, Context &context) {
    return checked([&]() -> Outcome<bool> {
        detail::Execution execution(context);
        take(execution.step());
        if (variables.size() != values.size())
            return Failure{ErrorCode::InvalidArgument, "missing solution coordinates"};
        if (restrictions.empty()) return true;
        if (variables.size() == 1)
            return accept(take(rule(variables.front(), values.front(), context)), restrictions, guards, execution);
        take(execution.terms(variables.size()));
        std::vector<Rule> replacements;
        replacements.reserve(variables.size());
        for (std::size_t i = 0; i < variables.size(); ++i)
            if (!take(detail::structural_equal(variables[i], values[i], execution)))
                replacements.push_back(take(rule(variables[i], values[i], context)));
        return accept(replacements, restrictions, guards, execution);
    });
}

Outcome<std::optional<Expression>> condition_predicate(const Condition &condition, Context &context) {
    return checked([&]() -> Outcome<std::optional<Expression>> {
        take(semantics::detail::validate_condition(condition, context));
        if (condition.scope) return std::optional<Expression>{};
        const auto compare = [&](RelationOp op) {
            return take(relations::relation(op, condition.subject, take(integer(0, context)), context));
        };
        const auto belongs = [&](NumberDomain domain) {
            return take(relations::membership(condition.subject, take(sets::number_domain(domain, context)), context));
        };
        auto predicate = condition.subject;
        switch (condition.property) {
        case Property::Truth: break;
        case Property::Zero: predicate = compare(RelationOp::Equal); break;
        case Property::Nonzero: predicate = compare(RelationOp::NotEqual); break;
        case Property::Positive: predicate = compare(RelationOp::Greater); break;
        case Property::Nonnegative: predicate = compare(RelationOp::GreaterEqual); break;
        case Property::Negative: predicate = compare(RelationOp::Less); break;
        case Property::Nonpositive: predicate = compare(RelationOp::LessEqual); break;
        case Property::Integer: predicate = belongs(NumberDomain::Integers); break;
        case Property::Rational: predicate = belongs(NumberDomain::Rationals); break;
        case Property::Real: predicate = belongs(NumberDomain::Reals); break;
        case Property::Finite: case Property::Complex: predicate = belongs(NumberDomain::Complexes); break;
        case Property::Natural: case Property::PositiveInteger:
            predicate = take(relations::logical_and(belongs(NumberDomain::Integers),
                compare(condition.property == Property::Natural ? RelationOp::GreaterEqual : RelationOp::Greater),
                context));
            break;
        default: return std::optional<Expression>{};
        }
        if (!condition.truth) predicate = take(relations::logical_not(std::move(predicate), context));
        return std::optional<Expression>{std::move(predicate)};
    });
}

Outcome<Conditions> predicate_restrictions(Expression &predicate, Conditions restrictions,
                                          bool has_branches, Context &context) {
    return checked([&]() -> Outcome<Conditions> {
        detail::Execution execution(context);
        take(execution.step());
        if (!has_branches) {
            const auto converted = [&](const auto &fact) {
                auto guard = take(condition_predicate(fact, context));
                if (!guard) return false;
                predicate = take(relations::logical_and(std::move(*guard), std::move(predicate), context));
                return true;
            };
            restrictions.erase(std::remove_if(restrictions.begin(), restrictions.end(), converted), restrictions.end());
        }
        return std::move(restrictions);
    });
}

Outcome<EquationSolutions> equation(Expression expression, Expression variable,
    std::optional<RootDomain> domain, Conditions inherited, Context &context) {
    return checked([&]() -> Outcome<EquationSolutions> {
        detail::Execution execution(context);
        take(detail::measure(variable, execution));
        take(detail::measure(expression, execution));
        if (variable.kind() != ExpressionKind::Symbol || !(variable.shape() == Shape{}))
            return Failure{ErrorCode::InvalidArgument, "solve variable must be a scalar symbol"};
        if (!domain) domain = default_domain(variable, execution);
        if (*domain != RootDomain::Real && *domain != RootDomain::Complex)
            return Failure{ErrorCode::InvalidArgument, "invalid equation domain"};
        const bool real = *domain == RootDomain::Real;
        const bool equality = expression.relation_op() == RelationOp::Equal;
        if (!equality && !(expression.shape() == Shape{}))
            return Failure{ErrorCode::InvalidArgument, "solve requires a scalar or an equality"};
        const auto defined = take(semantics::query(expression, Property::Defined, context));
        if (take(semantics::resolve(defined, context)) == Verdict::Disproven)
            return Failure{ErrorCode::Domain, "undefined equation"};
        auto constraints = split(std::array<Expression, 1>{variable}, real, std::move(inherited), execution);
        auto &restrictions = constraints.restrictions;
        auto &premises = constraints.premises;
        const auto admissible = [&](const Expression &value, Conditions &guards) {
            return restrictions.empty() || accept(take(rule(variable, value, context)), restrictions, guards, execution);
        };
        const auto region = [&](bool explicit_set, std::optional<Expression> interval = {},
                                std::vector<RealSolutionFamily> families = {}) -> EquationSolutions {
            auto set = interval ? std::move(*interval) :
                take(sets::number_domain(real ? NumberDomain::Reals : NumberDomain::Complexes, context));
            SolutionRegion result{std::move(set), {}, {}, {}};
            take(restrict_domain(variable, result.domain, restrictions, premises, result.branches, context));
            if (!explicit_set || !restrictions.empty()) {
                if (expression.relation_op() != RelationOp::Equal)
                    expression = take(relations::relation(RelationOp::Equal, std::move(expression),
                        take(integer(0, context)), context));
                result.restrictions = take(predicate_restrictions(expression, std::move(restrictions), false, context));
                result.predicate = std::move(expression);
            }
            return {EquationRegion{std::move(variable), std::move(result), std::move(families)}, std::move(premises)};
        };
        auto scalar = equality ? take(subtract(take(expression.child(0)), take(expression.child(1)), context)) : expression;
        if (!(scalar.shape() == Shape{}))
            return Failure{ErrorCode::InvalidArgument, "solve requires scalar sides of an equality"};
        auto roots = take(polynomial(scalar, variable, *domain, context));
        if (!roots && !real) {
            // Real inversion handles quotients directly. In the complex domain,
            // retain the excluded divisors of an exact polynomial numerator.
            detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
            const auto finite = take(semantics::query(scalar, Property::Finite, context));
            if (take(semantics::resolve(finite, context)) != Verdict::Disproven) {
                auto fraction = take(semantics::detail::rational_form(scalar, context));
                if (fraction && !take(detail::structural_equal(scalar, fraction->numerator, execution))) {
                    roots = take(polynomial(std::move(fraction->numerator), variable, *domain, context));
                    if (roots) for (auto &fact : fraction->conditions) {
                        const bool bound = take(semantics::detail::condition_occurs_free(fact, variable, execution));
                        append(bound ? restrictions : premises, std::move(fact), execution);
                    }
                }
            }
        }
        std::vector<SolutionPoint> points;
        if (roots) {
            take(append_conditions(premises, conditions(std::move(*roots)), context));
            if (std::holds_alternative<AllPolynomialSolutions>(*roots)) return region(true);
            if (auto *finite = std::get_if<FinitePolynomialSolutions>(&*roots)) {
                points.reserve(finite->roots.size());
                for (auto &root : finite->roots) {
                    Conditions guards;
                    if (admissible(root.value, guards))
                        points.push_back({std::move(root.value), root.multiplicity, std::move(guards)});
                }
            }
        } else {
            RealSolutions result;
            if (real) result = take(transcendental(expression, variable, context));
            else {
                auto complex = complex_exponential(scalar, variable, execution);
                if (!complex) return region(false);
                result = std::move(*complex);
            }
            if (auto *families = std::get_if<RealSolutionFamilies>(&result)) {
                auto &values = families->values;
                const auto rejected = [&](RealSolutionFamily &family) {
                    avoid_capture(family, expression, variable, constraints, execution);
                    return !admissible(family.value, family.conditions);
                };
                values.erase(std::remove_if(values.begin(), values.end(), rejected), values.end());
                if (real && !restrictions.empty()) expand_bounded(values, execution);
                if (std::any_of(values.begin(), values.end(), [](const auto &family) {
                        return !family.integer_parameters.empty();
                    })) return region(false, {}, std::move(values));
                points.reserve(values.size());
                for (auto &family : values)
                    points.push_back({std::move(family.value), family.multiplicity, std::move(family.conditions)});
            } else if (auto *pending = std::get_if<RealPreimage>(&result)) {
                expression = std::move(pending->predicate);
                variable = std::move(pending->variable);
                return region(false);
            } else if (auto *all = std::get_if<AllRealSolutions>(&result)) {
                take(append_conditions(premises, std::move(all->conditions), context));
                return region(true);
            } else if (auto *interval = std::get_if<IntervalCase>(&result)) {
                take(append_conditions(premises, std::move(interval->conditions), context));
                return region(true, std::move(interval->intervals));
            } else {
                take(append_conditions(premises, std::move(std::get<NoRealSolutions>(result).conditions), context));
            }
        }
        return EquationSolutions{std::move(points), std::move(premises)};
    });
}
} // namespace lmcas::solve
