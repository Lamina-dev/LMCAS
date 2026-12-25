#include "reasoning.hpp"
#include "calculus/limits/internal.hpp"
#include "units/quantity_internal.hpp"
#include "core/profile.hpp"
#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/summation.hpp>
#include <lmcas/transforms.hpp>

#include <new>
#include <stdexcept>
#include <utility>

namespace lmcas::semantics {
namespace {
using detail::Execution;
using detail::Kind;
using detail::Normalization;
using detail::Reasoning;
using detail::normalize_scalar;
using detail::take;
using detail::value_binding;

template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    try { return operation(); }
    catch (const Failure &failure) { return failure; }
    catch (const std::bad_alloc &) { return Failure{ErrorCode::AllocationFailure, "semantic allocation failed"}; }
    catch (const std::length_error &) { return Failure{ErrorCode::ResourceLimit, "semantic container limit exceeded"}; }
}

Outcome<Result> simplify_impl(const Expression &expression, Context &context, bool formal) {
    return guarded([&]() -> Outcome<Result> {
        Reasoning reasoning(context);
        reasoning.measure(expression);
        std::vector<Condition> conditions;
        auto result = reasoning.rewrite(expression, formal, conditions);
        const bool scalar_arithmetic = !value_binding(context) &&
            !lmcas::detail::ExpressionAccess::get(result)->has_approximation;
        if (scalar_arithmetic && result.child_count())
            result = normalize_scalar(result, reasoning.execution(), Normalization::AfterRewrite);
        std::size_t count = 0;
        reasoning.measure(result, count);
        for (const auto &condition : conditions) reasoning.measure(condition, count);
        const auto kind = result.has_pending_operation() ? ResultKind::Unevaluated :
            conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
        return detail::SemanticAccess::result(kind, std::move(result), std::move(conditions));
    });
}
} // namespace

Outcome<Result> detail::evaluate_binding(const Expression &expression, Reasoning &reasoning) {
    auto &context = reasoning.context();
    if (expression.kind() == Kind::Transform) {
        auto transformed = analysis::evaluate_transform(expression, context);
        if (!transformed) return transformed.error();
        if (!transformed.value()) return SemanticAccess::result(ResultKind::Unevaluated, expression, {});
        auto &answer = *transformed.value();
        std::vector<Condition> conditions;
        const auto retain = [&](const std::vector<Condition> &premises) {
            for (const auto &condition : premises) {
                const auto proof = take(query(condition, context));
                if (proof.verdict() == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "transform condition or convergence region is false"};
                if (proof.verdict() == Verdict::Undetermined)
                    reasoning.append(conditions, condition.subject, condition.property, condition.truth, condition.scope);
                for (const auto &premise : proof.conditions())
                    reasoning.append(conditions, premise.subject, premise.property, premise.truth, premise.scope);
            }
        };
        retain(answer.conditions);
        if (expression.transform_type() != TransformType::InverseLaplace) retain(answer.region);
        const auto kind = conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
        return SemanticAccess::result(kind, std::move(answer.value), std::move(conditions));
    }
    if (expression.kind() == Kind::Quantifier) {
        const auto truth = relations::truth(expression, context);
        if (!truth) return truth.error();
        if (truth.value().verdict() == Verdict::Undetermined)
            return SemanticAccess::result(ResultKind::Unevaluated, expression, {});
        return SemanticAccess::result(ResultKind::Value,
            take(integer(truth.value().verdict() == Verdict::Proven ? 1 : 0, context)), {});
    }
    if (expression.kind() == Kind::SetBuilder) {
        auto normalized = sets::normalize(expression, context);
        if (!normalized) return normalized.error();
        if (!normalized.value()) return SemanticAccess::result(ResultKind::Unevaluated, expression, {});
        return SemanticAccess::result(ResultKind::Value, std::move(*normalized.value()), {});
    }
    return expression.kind() == Kind::Integral ? calculus::integrate(expression, context) :
        expression.kind() == Kind::Limit ? lmcas::detail::limit_value(expression, context) :
        expression.kind() == Kind::Summation ? analysis::sum(expression, context) :
        expression.kind() == Kind::Product ? analysis::product(expression, context) :
        calculus::differentiate(expression, context);
}

Outcome<Expression> normalize(Expression expression, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        take(execution.step());
        take(lmcas::detail::measure(expression, execution));
        if (!expression.child_count() || value_binding(context)) return std::move(expression);
        return normalize_scalar(expression, execution);
    });
}

Outcome<Result> detail::polynomial_normal_form(const Expression &value, Context &context) {
    return guarded([&]() -> Outcome<Result> {
        Reasoning reasoning(context);
        reasoning.measure(value);
        std::vector<Condition> conditions;
        auto result = reasoning.rewrite(value, true, conditions);
        const auto facts = reasoning.infer(result);
        if (!facts.approximate && facts.is(Property::Finite)) {
            std::vector<Reasoning::Radical> radicals;
            auto circular = reasoning.polynomial_identities(result, radicals, true);
            if (!reasoning.same(result, circular)) {
                lmcas::detail::AssumptionScope scope(context, conditions);
                const auto reduced = take(algebra::cancel(circular, context));
                for (const auto &condition : reduced.conditions())
                    reasoning.append(conditions, condition.subject, condition.property, condition.truth, condition.scope);
                result = reduced.expression();
            }
            result = reasoning.polynomial_normal_form(std::move(result), conditions);
        }
        std::size_t count = 0;
        reasoning.measure(result, count);
        for (const auto &condition : conditions) reasoning.measure(condition, count);
        const auto kind = conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
        return SemanticAccess::result(kind, std::move(result), std::move(conditions));
    });
}

Outcome<std::optional<detail::RationalExpression>> detail::rational_form(const Expression &value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<RationalExpression>> {
        Reasoning reasoning(context);
        reasoning.measure(value);
        if (!value.shape()) return std::optional<RationalExpression>{};
        if (value.shape()->kind != ShapeKind::Scalar)
            return Failure{ErrorCode::InvalidArgument, "rational projection requires a scalar expression"};
        const auto facts = reasoning.property_facts(value, Property::Finite);
        if (facts.values == undefined || (facts.values & finite) == 0)
            return Failure{ErrorCode::Domain, "rational projection requires a finite expression"};
        if (facts.approximate) return std::optional<RationalExpression>{};
        auto result = reasoning.rational_form(value);
        if (result) {
            std::size_t nodes = 0;
            reasoning.measure(result->numerator, nodes);
            if (result->denominator) reasoning.measure(*result->denominator, nodes);
            for (const auto &condition : result->conditions) reasoning.measure(condition, nodes);
        }
        return result;
    });
}

Outcome<Proof> query(const Expression &expression, Property property, Context &context) {
    return guarded([&]() -> Outcome<Proof> {
        const auto *node = lmcas::detail::ExpressionAccess::get(expression);
        if (node && node->intrinsically_finite && !node->has_approximation &&
            (property == Property::Defined || property == Property::Finite || property == Property::Complex ||
             property == Property::Divergent)) {
            if (value_binding(context)) return Reasoning(context).query_property(expression, property);
            // Construction still has to reject an inconsistent premise frame.
            detail::ScopedFacts facts(context);
            Execution execution(context);
            take(lmcas::detail::measure(expression, execution));
            return detail::SemanticAccess::proof(property == Property::Divergent ? Verdict::Disproven : Verdict::Proven);
        }
        Reasoning reasoning(context);
        return reasoning.query_property(expression, property);
    });
}
Outcome<std::optional<int>> detail::zero_endpoint_order(const Expression &subject, bool zero_first, Context &context) {
    LMCAS_PROFILE_SCOPE(ZeroEndpointOrder);
    return guarded([&]() -> Outcome<std::optional<int>> {
        // The endpoint and its visible premises stay fixed throughout this comparison.
        Reasoning reasoning(context);
        const auto proven = [&](Property property) {
            const auto proof = take(reasoning.query_property(subject, property));
            return proof.verdict() == Verdict::Proven && proof.conditions().empty();
        };
        if (proven(Property::Positive)) return std::optional<int>{zero_first ? -1 : 1};
        if (proven(Property::Negative)) return std::optional<int>{zero_first ? 1 : -1};
        if (proven(Property::Zero) || proven(zero_first ? Property::Nonnegative : Property::Nonpositive))
            return std::optional<int>{0};
        return std::optional<int>{};
    });
}

Outcome<void> detail::equality_properties(const Expression &value, EqualityProperties &properties, Context &context) {
    return guarded([&]() -> Outcome<void> {
        Reasoning reasoning(context);
        for (std::size_t i = 0; i < properties.size(); ++i) {
            if (properties[i]) continue;
            const auto proof = take(reasoning.query_property(value, transferred_properties[i]));
            if (proof.verdict() != Verdict::Undetermined && proof.conditions().empty())
                properties[i] = proof.verdict() == Verdict::Proven;
        }
        return {};
    });
}

Outcome<void> detail::validate_facts(const std::vector<Condition> &facts, std::size_t inherited, Context &context) {
    return guarded([&]() -> Outcome<void> {
        Reasoning reasoning(context);
        auto &execution = reasoning.execution();
        const auto atomic = [](const Condition &fact) {
            return !fact.scope && fact.subject.kind() == Kind::Symbol &&
                fact.property != Property::Truth && fact.property != Property::Periodic;
        };
        const auto mentions = [&](const Condition &fact, const Expression &symbol) {
            return take(condition_occurs_free(fact, symbol, execution));
        };
        // Independent symbol declarations cannot change a closed component. Once
        // a new premise touches an old compound, check all equivalent subjects.
        bool symbols = true, independent = true;
        if (inherited) {
            for (std::size_t j = inherited; j < facts.size(); ++j)
                if (!atomic(facts[j])) { independent = false; break; }
            for (std::size_t i = 0; i < inherited; ++i) {
                if (atomic(facts[i])) continue;
                symbols = false;
                if (!independent) break;
                for (std::size_t j = inherited; j < facts.size(); ++j)
                    if (mentions(facts[i], facts[j].subject)) { independent = false; break; }
            }
        }
        for (std::size_t i = 0; i < facts.size(); ++i) {
            const auto &fact = facts[i];
            if (i < inherited && (symbols || independent)) {
                if (!atomic(fact)) continue;
                bool affected = false;
                for (std::size_t j = inherited; j < facts.size(); ++j)
                    if (mentions(facts[j], fact.subject)) { affected = true; break; }
                if (!affected) continue;
            }
            auto proof = guarded([&]() {
                return fact.scope ? semantics::query(fact, context) :
                    reasoning.query_property(fact.subject, fact.property, true);
            });
            if (!proof) {
                if (proof.error().code == ErrorCode::Domain)
                    return Failure{ErrorCode::ConflictingRules, "hypothesis has an undefined subject"};
                return proof.error();
            }
            const bool contradiction = !fact.scope && !fact.truth ?
                proof.value().verdict() == Verdict::Proven : proof.value().verdict() == Verdict::Disproven;
            if (contradiction)
                return Failure{ErrorCode::ConflictingRules, "contradictory semantic hypotheses"};
        }
        return {};
    });
}
Outcome<Result> simplify(const Expression &expression, Context &context) {
    return simplify_impl(expression, context, false);
}
Outcome<Result> formal_simplify(const Expression &expression, Context &context) {
    return simplify_impl(expression, context, true);
}
Outcome<Proof> equivalent(const Expression &left, const Expression &right, Context &context) {
    return guarded([&]() -> Outcome<Proof> {
        Reasoning reasoning(context);
        reasoning.measure(left);
        reasoning.measure(right);
        auto a = left, b = right;
        auto a_facts = reasoning.infer(a), b_facts = reasoning.infer(b);
        if (a_facts.values == detail::undefined || b_facts.values == detail::undefined)
            return Failure{ErrorCode::Domain, "equivalence operand is undefined"};
        std::vector<Condition> conditions;
        // Domain-preserving normalization can discharge closed substituted premises.
        if (!a_facts.is(Property::Defined)) {
            a = reasoning.rewrite(a, false, conditions);
            a_facts = reasoning.infer(a);
        }
        if (!b_facts.is(Property::Defined)) {
            b = reasoning.rewrite(b, false, conditions);
            b_facts = reasoning.infer(b);
        }
        if (!a_facts.is(Property::Defined)) reasoning.append(conditions, left, Property::Defined);
        if (!b_facts.is(Property::Defined)) reasoning.append(conditions, right, Property::Defined);
        if (left.shape() && right.shape() && !(left.shape() == right.shape()))
            return detail::SemanticAccess::proof(Verdict::Disproven, std::move(conditions));
        if (reasoning.same(left, right))
            return detail::SemanticAccess::proof(Verdict::Proven, std::move(conditions));
        if (lmcas::detail::ExpressionAccess::get(left)->has_quantity ||
            lmcas::detail::ExpressionAccess::get(right)->has_quantity) {
            const auto a_dimension = take(units::dimension_of(left, context));
            const auto b_dimension = take(units::dimension_of(right, context));
            if (!a_dimension || !b_dimension)
                return detail::SemanticAccess::proof(Verdict::Undetermined, std::move(conditions));
            if (take(units::compare(*a_dimension, *b_dimension, context)) != 0)
                return detail::SemanticAccess::proof(Verdict::Disproven, std::move(conditions));
        }
        reasoning.use_numeric_hypotheses();
        a = reasoning.rewrite(a, true, conditions);
        b = reasoning.rewrite(b, true, conditions);
        if (a.quantity()) a = take(lmcas::detail::quantity_comparison_value(a, context));
        if (b.quantity()) b = take(lmcas::detail::quantity_comparison_value(b, context));
        const auto numeric = take(lmcas::detail::numeric_identity(a, b, reasoning.execution()));
        if (numeric)
            return detail::SemanticAccess::proof(*numeric ? Verdict::Proven : Verdict::Disproven,
                                                std::move(conditions));
        if (reasoning.equal(a, b)) return detail::SemanticAccess::proof(Verdict::Proven, std::move(conditions));
        if (a.shape() && b.shape() && a.shape()->kind == ShapeKind::Scalar && b.shape()->kind == ShapeKind::Scalar &&
            !a_facts.approximate && !b_facts.approximate &&
            a_facts.is(Property::Finite) && b_facts.is(Property::Finite)) {
            if (reasoning.equal_scaled_terms(a, b))
                return detail::SemanticAccess::proof(Verdict::Proven, std::move(conditions));
            std::vector<Reasoning::Radical> radical_basis;
            auto difference = reasoning.rational_radicals(take(subtract(a, b, context)), radical_basis);
            if (reasoning.is(difference, Property::Nonzero))
                return detail::SemanticAccess::proof(Verdict::Disproven, std::move(conditions));
            auto numerator = reasoning.cleared_numerator(difference);
            auto candidate = numerator ? std::move(*numerator) : std::move(difference);
            const auto normalized = reasoning.polynomial_normal_form(std::move(candidate), conditions, true);
            const auto expanded_facts = reasoning.infer(normalized);
            if (expanded_facts.values == detail::zero)
                return detail::SemanticAccess::proof(Verdict::Proven, std::move(conditions));
            if (expanded_facts.is(Property::Nonzero))
                return detail::SemanticAccess::proof(Verdict::Disproven, std::move(conditions));
        }
        auto &execution = reasoning.execution();
        const auto find_piecewise = [&](const auto &self, const Expression &value) -> std::optional<Expression> {
            take(execution.step());
            lmcas::detail::Recursion recursion(execution);
            if (!recursion) throw recursion.error();
            if (value.binding_scope() || !(value.shape() == Shape{})) return {};
            if (value.kind() == Kind::Piecewise) return value;
            for (std::size_t i = 0; i < value.child_count(); ++i)
                if (auto found = self(self, take(value.child(i)))) return found;
            return {};
        };
        auto choice = find_piecewise(find_piecewise, a);
        if (!choice) choice = find_piecewise(find_piecewise, b);
        if (choice) {
            const auto replace = [&](const auto &self, const Expression &value,
                                     const Expression &source, const Expression &selected) -> Expression {
                take(execution.step());
                lmcas::detail::Recursion recursion(execution);
                if (!recursion) throw recursion.error();
                if (structural_hash(value) == structural_hash(source) && reasoning.same(value, source)) return selected;
                if (!value.child_count() || value.binding_scope()) return value;
                bool changed = false;
                auto children = take(lmcas::detail::map_children(
                    lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(value))->children,
                    [&](const Expression &child) -> Outcome<Expression> {
                        auto result = self(self, child, source, selected);
                        changed = changed || lmcas::detail::ExpressionAccess::get(child) !=
                            lmcas::detail::ExpressionAccess::get(result);
                        return result;
                    }));
                return changed ? take(lmcas::detail::rebuild_structure(value, std::move(children), execution)) : value;
            };
            const auto left_property = a_facts.is(Property::Real) ? Property::Real :
                a_facts.is(Property::Finite) ? Property::Finite : Property::Defined;
            const auto right_property = b_facts.is(Property::Real) ? Property::Real :
                b_facts.is(Property::Finite) ? Property::Finite : Property::Defined;
            const auto prove = [&](const auto &self, const Expression &lhs, const Expression &rhs,
                                   const Expression &piecewise) -> bool {
                take(execution.step());
                lmcas::detail::Recursion recursion(execution);
                if (!recursion) throw recursion.error();
                std::vector<Condition> path, projected;
                projected.reserve(2);
                bool visited = false;
                const auto branch = [&](const Expression &selected) {
                    try {
                        lmcas::detail::AssumptionScope stratum(context, path);
                        detail::ScopedFacts source_facts(context);
                        auto left_value = replace(replace, lhs, piecewise, selected);
                        auto right_value = replace(replace, rhs, piecewise, selected);
                        projected.clear();
                        projected.push_back({left_value, left_property});
                        projected.push_back({right_value, right_property});
                        lmcas::detail::AssumptionScope values(context, projected);
                        detail::ScopedFacts selected_facts(context);
                        visited = true;
                        auto next = find_piecewise(find_piecewise, left_value);
                        if (!next) next = find_piecewise(find_piecewise, right_value);
                        if (next) return self(self, left_value, right_value, *next);
                        const auto proof = take(equivalent(left_value, right_value, context));
                        if (proof.verdict() != Verdict::Proven) return false;
                        for (const auto &premise : proof.conditions()) {
                            const auto known = take(query(premise, context));
                            if (known.verdict() != Verdict::Proven || !known.conditions().empty()) return false;
                        }
                        return true;
                    } catch (const Failure &failure) {
                        if (failure.code == ErrorCode::ConflictingRules) return true;
                        throw;
                    }
                };
                for (std::size_t i = 0; i + 1 < piecewise.child_count(); i += 2) {
                    take(execution.step());
                    const auto test = take(piecewise.child(i + 1));
                    path.push_back({test, Property::Truth});
                    if (!branch(take(piecewise.child(i)))) return false;
                    path.pop_back();
                    path.push_back({test, Property::Truth, false});
                }
                if (piecewise.child_count() % 2 && !branch(take(piecewise.child(piecewise.child_count() - 1))))
                    return false;
                return visited;
            };
            lmcas::detail::AssumptionScope premises(context, conditions);
            if (prove(prove, a, b, *choice))
                return detail::SemanticAccess::proof(Verdict::Proven, std::move(conditions));
        }
        return detail::SemanticAccess::proof(Verdict::Undetermined, std::move(conditions));
    });
}

} // namespace lmcas::semantics

