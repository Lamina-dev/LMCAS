#include <lmcas/semantics.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/summation.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/transforms.hpp>

#include "expression_internal.hpp"
#include "semantics_internal.hpp"
#include "scope.hpp"
#include "limit_internal.hpp"
#include "relations_internal.hpp"
#include "quantity_internal.hpp"
#include "piecewise_internal.hpp"
#include "real_order.hpp"
#include "profile.hpp"

#include <new>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace lmcas::semantics {
namespace {
using Execution = lmcas::detail::Execution;
using Recursion = lmcas::detail::Recursion;
using Kind = ExpressionKind;

/* Possible scalar categories. Finite complex values remain separate from the
 * two extended-real endpoints. */
constexpr unsigned undefined = 1U;
constexpr unsigned nonreal = 2U;
constexpr unsigned negative_integer = 4U;
constexpr unsigned negative_fraction = 8U;
constexpr unsigned zero = 16U;
constexpr unsigned positive_integer = 32U;
constexpr unsigned positive_fraction = 64U;
constexpr unsigned negative_infinity = 128U;
constexpr unsigned positive_infinity = 256U;
constexpr unsigned infinite = negative_infinity | positive_infinity;
constexpr unsigned negative = negative_integer | negative_fraction;
constexpr unsigned positive = positive_integer | positive_fraction;
constexpr unsigned real = negative | zero | positive;
constexpr unsigned integral = negative_integer | zero | positive_integer;
constexpr unsigned finite = nonreal | real;
constexpr unsigned extended_real = real | infinite;
constexpr unsigned defined = finite | infinite;
constexpr unsigned nonzero = defined & ~zero;
constexpr unsigned all = undefined | defined;

unsigned property_mask(Property property) {
    switch (property) {
    case Property::Defined: return defined;
    case Property::Real: return real;
    case Property::ExtendedReal: return extended_real;
    case Property::Finite: return finite;
    case Property::Integer: return integral;
    case Property::Nonzero: return nonzero;
    case Property::Positive: return positive | positive_infinity;
    case Property::Nonnegative: return zero | positive | positive_infinity;
    case Property::PrincipalLogInterior: return nonreal | positive;
    case Property::Complex: return finite;
    case Property::Natural: return zero | positive_integer;
    case Property::PositiveInteger: return positive_integer;
    case Property::Negative: return negative | negative_infinity;
    case Property::Nonpositive: return negative | zero | negative_infinity;
    case Property::Zero: return zero;
    case Property::Divergent: return infinite;
    case Property::Rational:
    case Property::Algebraic:
    case Property::Transcendental:
    case Property::PositiveDefinite:
    case Property::PositiveSemidefinite:
    case Property::Truth:
    case Property::Periodic:
    case Property::Even:
    case Property::Odd:
    case Property::Bounded:
    case Property::Unbounded:
    case Property::Continuous:
    case Property::Differentiable:
    case Property::Increasing:
    case Property::Decreasing:
    case Property::Nondecreasing:
    case Property::Nonincreasing:
    case Property::NegativeDefinite:
    case Property::NegativeSemidefinite:
    case Property::Indefinite: return 0;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid semantic property"};
}
Verdict verdict(unsigned possibilities, Property property) {
    const auto mask = property_mask(property);
    if ((possibilities & mask) == 0) return Verdict::Disproven;
    if ((possibilities & ~mask) == 0) return Verdict::Proven;
    return Verdict::Undetermined;
}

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
    try { return operation(); }
    catch (const Failure &failure) { return failure; }
    catch (const std::bad_alloc &) { return Failure{ErrorCode::AllocationFailure, "semantic allocation failed"}; }
    catch (const std::length_error &) { return Failure{ErrorCode::ResourceLimit, "semantic container limit exceeded"}; }
}

struct Facts {
    unsigned values;
    bool approximate;
    bool is(Property property) const { return verdict(values, property) == Verdict::Proven; }
};

struct PolynomialShape {
    std::uint64_t functions;
    bool constant;
    bool piecewise;
};
struct Cached {
    Expression expression;
    std::optional<Facts> facts[2];
    std::optional<Expression> expansion;
    bool expanded = false;
    std::optional<PolynomialShape> polynomial_shape;
    std::optional<std::uint64_t> polynomial_residue;
    bool residue_computed = false;
    std::optional<bool> visible;
    const lmcas::detail::AssumptionScope *visibility_scope = nullptr;
    const lmcas::detail::AssumptionScope *visibility_frame = nullptr;
    bool matching_hypothesis[2]{};
    bool relational[2]{};
};

struct EvaluatedBinding {
    Expression expression;
    Outcome<Result> result;
};

class Reasoning {
public:
    explicit Reasoning(Context &context)
        : scoped_facts_(context), execution_(context), facts_(scoped_facts_.facts()) {
        if (facts_)
            for (const auto &fact : *facts_) {
                take(execution_.step());
                relational_ |= fact.property == Property::Truth && fact.subject.kind() == Kind::Relation;
                zero_facts_ |= !fact.scope && fact.truth && fact.property == Property::Zero;
            }
    }

    Execution &execution() noexcept { return execution_; }
    Context &context() noexcept { return execution_.context(); }

    void measure(const Expression &expression, std::size_t &count) {
        take(lmcas::detail::measure(expression, execution_));
        const auto nodes = lmcas::detail::ExpressionAccess::get(expression)->occurrences;
        if (nodes > execution_.limits().max_output_nodes - count)
            throw Failure{ErrorCode::ResourceLimit, "semantic expression occurrence budget exhausted"};
        count += nodes;
    }
    void measure(const Condition &condition, std::size_t &count) {
        take(detail::measure_condition(condition, execution_, count));
    }
    void measure(const Expression &expression) {
        std::size_t count = 0;
        measure(expression, count);
    }

    bool same(const Expression &left, const Expression &right) {
        return take(lmcas::detail::structural_equal(left, right, execution_));
    }

    bool number_is(const Expression &expression, std::int64_t value) {
        const auto *number = lmcas::detail::number(expression);
        if (!number) return false;
        if (value == 0) return number->is_zero();
        if (!number->is_finite() || !number->is_integer() ||
            number->is_negative() != (value < 0)) return false;
        return take(number->compare(take(lmcas::detail::Number::integer(value, execution_)), execution_)) == 0;
    }

    Facts infer(const Expression &expression) {
        LMCAS_PROFILE_SCOPE(Infer);
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        // Numeric nodes have intrinsic facts; the scope validates their premises.
        if (lmcas::detail::number(expression)) return infer_value(expression);
        if ((!facts_ || facts_->empty()) &&
            lmcas::detail::AssumptionScope::current(context()) == scoped_facts_.base_scope() &&
            expression.child_count() == 0)
            return infer_value(expression);
        auto &entry = cached(expression);
        const auto mode = static_cast<unsigned>(structural_);
        if (entry.facts[mode] && entry.matching_hypothesis[mode] == matching_hypothesis_ &&
            entry.relational[mode] == relational_) {
            LMCAS_PROFILE_COUNT(InferCacheHit);
            return *entry.facts[mode];
        }
        Facts result = infer_value(expression);
        const bool sign_known = result.values != 0 &&
            ((result.values & ~negative) == 0 || (result.values & ~positive) == 0 || result.values == zero);
        if (!structural_ && !result.approximate && !sign_known && (result.values & real) && expression.shape() == Shape{}) {
            const auto sign = lmcas::detail::certify_real_sign(expression, execution_);
            if (!sign) {
                if (sign.error().code != ErrorCode::Domain) throw sign.error();
                result.values = undefined;
            } else if (sign.value()) {
                result.values &= *sign.value() < 0 ? negative : *sign.value() > 0 ? positive : zero;
            }
        }
        const auto apply = [&](const std::vector<Condition> &facts,
                               const lmcas::detail::AssumptionScope *frame) {
            for (const auto &fact : facts) {
                take(execution_.step());
                if (fact.scope) continue;
                auto mask = property_mask(fact.property);
                if (detail::extended_property(fact.property)) {
                    if (!fact.truth) continue;
                    if (fact.property == Property::Rational) mask = real;
                    else if (fact.property == Property::Algebraic || fact.property == Property::Transcendental) mask = finite;
                    else continue;
                }
                if (!mask) continue;
                if (structural_hash(expression) == structural_hash(fact.subject) &&
                    same(expression, fact.subject)) {
                    if (!visible(fact.subject, frame)) continue;
                    result.values &= fact.truth ? mask : all & ~mask;
                } else if (!result.approximate && fact.subject.kind() == Kind::Negate &&
                           same(take(fact.subject.child(0)), expression) && visible(fact.subject, frame) &&
                           !has_approximation(fact.subject)) {
                    unsigned allowed = 0;
                    for (unsigned category = undefined; category <= positive_infinity; category <<= 1U)
                        if (static_cast<bool>(mask & opposite(category)) == fact.truth) allowed |= category;
                    result.values &= allowed;
                } else if (fact.truth && (fact.property == Property::Positive || fact.property == Property::Nonnegative ||
                           fact.property == Property::Negative || fact.property == Property::Nonpositive ||
                           fact.property == Property::Zero) &&
                    !result.approximate && visible(fact.subject, frame) && !has_approximation(fact.subject)) {
                    const auto scale = proportional(expression, fact.subject);
                    if (scale && !scale->is_zero()) {
                        if (fact.property == Property::Zero) result.values &= zero;
                        else {
                            const bool strict = fact.property == Property::Positive || fact.property == Property::Negative;
                            const bool positive = (fact.property == Property::Positive ||
                                fact.property == Property::Nonnegative) != scale->is_negative();
                            result.values &= property_mask(positive ? (strict ? Property::Positive : Property::Nonnegative) :
                                (strict ? Property::Negative : Property::Nonpositive));
                        }
                    } else if (fact.property == Property::Positive || fact.property == Property::Nonnegative) {
                        const auto order = shift_order(expression, fact.subject);
                        if (order && *order >= 0)
                            result.values &= *order > 0 ? positive | positive_infinity : property_mask(fact.property);
                    }
                }
                if (!structural_ && fact.truth && (mask & ~nonzero) == 0 &&
                    (result.values & ~nonzero) && fact.subject.shape() &&
                    fact.subject.shape()->kind == ShapeKind::Scalar &&
                    visible(fact.subject, frame) && nonzero_factor(fact.subject, expression)) {
                    // Factor facts inherit the source premise's scope and extended-number domain.
                    result.values &= nonzero;
                }
                const auto allowed = fact.truth ? mask : all & ~mask;
                if (!structural_ && !matching_hypothesis_ && !result.approximate && result.is(Property::Finite) &&
                    (result.values & ~allowed) && same_polynomial(expression, fact.subject, frame))
                    result.values &= allowed;
            }
        };
        if (facts_) apply(*facts_, scoped_facts_.scope());
        for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.scope(); scope = scope->parent())
            if (scope->conditions()) apply(*scope->conditions(), scope);
        if (!structural_ && relational_ && result.is(Property::ExtendedReal) &&
            (verdict(result.values, Property::Positive) == Verdict::Undetermined ||
             verdict(result.values, Property::Nonnegative) == Verdict::Undetermined ||
             verdict(result.values, Property::Zero) == Verdict::Undetermined)) {
            if (!order_zero_) order_zero_ = take(integer(0, context()));
            std::optional<unsigned> known;
            // Algebraic property queries can add a rewrite proof to these signs.
            if (!lmcas::detail::ExpressionAccess::get(expression)->has_algebraic && result.is(Property::Real))
                known = ((result.values & negative) ? 1U : 0U) | ((result.values & zero) ? 2U : 0U) |
                    ((result.values & positive) ? 4U : 0U);
            const auto order = take(detail::assumed_order(expression, *order_zero_, context(), known));
            result.values &= ((order & 1U) ? negative | negative_infinity : 0U) |
                ((order & 2U) ? zero : 0U) | ((order & 4U) ? positive | positive_infinity : 0U);
        }
        if (!result.values)
            throw Failure{ErrorCode::ConflictingRules, "contradictory semantic hypotheses"};
        entry.facts[mode] = result;
        entry.matching_hypothesis[mode] = matching_hypothesis_;
        entry.relational[mode] = relational_;
        return result;
    }

    Facts structural_facts(const Expression &expression) {
        if (structural_) return infer(expression);
        struct Guard {
            bool &value;
            bool saved;
            ~Guard() { value = saved; }
        } guard{structural_, structural_};
        structural_ = true;
        return infer(expression);
    }

    Facts property_facts(const Expression &expression, Property property) {
        // Resolve structural facts before equivalent-expression and order searches.
        const auto facts = structural_facts(expression);
        if (verdict(facts.values, property) == Verdict::Undetermined ||
            ((facts.values & undefined) && facts.values != undefined)) return infer(expression);
        return facts;
    }

    bool is(const Expression &expression, Property property) {
        return property_facts(expression, property).is(property);
    }

    Outcome<Proof> query_property(const Expression &expression, Property property, bool full = false) {
        LMCAS_PROFILE_SCOPE(Query);
#ifdef LMCAS_KERNEL_PROFILE
        struct ActiveQuery {
            const Context *context;
            const lmcas::detail::Node *node;
            Property property;
            const lmcas::detail::AssumptionScope *scope;
            const std::vector<Condition> *facts;
            std::size_t size;
            bool matching, full;
            const ActiveQuery *parent;
        };
        static thread_local const ActiveQuery *active = nullptr;
        const ActiveQuery current{&context(), lmcas::detail::ExpressionAccess::get(expression), property,
            lmcas::detail::AssumptionScope::current(context()), facts_, facts_ ? facts_->size() : 0,
            matching_hypothesis_, full, active};
        for (auto previous = active; previous; previous = previous->parent)
            if (previous->context == current.context && previous->node == current.node &&
                previous->property == current.property && previous->scope == current.scope &&
                previous->facts == current.facts && previous->size == current.size &&
                previous->matching == current.matching && previous->full == current.full) {
                LMCAS_PROFILE_COUNT(QueryRepeat);
                break;
            }
        struct QueryGuard {
            const ActiveQuery *&slot;
            const ActiveQuery *saved;
            ~QueryGuard() { slot = saved; }
        } query_guard{active, active};
        active = &current;
#endif
        measure(expression);
        if (detail::extended_property(property)) {
            if (expression.kind() == Kind::Piecewise) {
                lmcas::detail::Recursion recursion(execution());
                if (!recursion) return recursion.error();
                const auto selected = take(lmcas::detail::select_piecewise(expression, execution()));
                if (selected) return semantics::query(take(expression.child(*selected)), property, context());
            }
            return detail::query_extended(expression, property, context());
        }
        (void)property_mask(property);
        if (property != Property::Defined && !expression.shape() &&
            expression.symbol_domain() != SymbolDomain::Value &&
            !(expression.symbolic_function() && expression.symbolic_function()->result_domain() == SymbolDomain::Value)) {
            if (expression.kind() == Kind::Piecewise) {
                lmcas::detail::Recursion recursion(execution());
                if (!recursion) return recursion.error();
                const auto selected = take(lmcas::detail::select_piecewise(expression, execution()));
                if (selected) return semantics::query(take(expression.child(*selected)), property, context());
            }
            return detail::SemanticAccess::proof(Verdict::Undetermined);
        }
        if (expression.shape() && expression.shape()->kind != ShapeKind::Scalar && property != Property::Defined)
            return Failure{ErrorCode::InvalidArgument, "scalar property requires a scalar expression"};
        auto facts = full ? infer(expression) : property_facts(expression, property);
        std::vector<Condition> conditions;
        if (verdict(facts.values, property) == Verdict::Undetermined && !facts.approximate &&
            lmcas::detail::ExpressionAccess::get(expression)->has_algebraic) {
            try {
                const auto normalized = rewrite(expression, false, conditions);
                facts = infer(normalized);
            } catch (const Failure &failure) {
                if (failure.code == ErrorCode::Domain && property == Property::Defined)
                    return detail::SemanticAccess::proof(Verdict::Disproven);
                throw;
            }
        }
        if (property != Property::Defined && facts.values == undefined)
            return Failure{ErrorCode::Domain, "property of an undefined expression"};
        return detail::SemanticAccess::proof(verdict(facts.values, property), std::move(conditions));
    }

    void append(std::vector<Condition> &conditions, const Expression &expression, Property property,
                bool truth = true, const std::optional<FunctionalScope> &scope = {}) {
        const Condition candidate{expression, property, truth, scope};
        for (const auto &condition : conditions)
            if (take(detail::condition_equal(condition, candidate, execution_))) return;
        take(execution_.step());
        if (conditions.size() >= execution_.limits().max_expansion_terms)
            throw Failure{ErrorCode::ResourceLimit, "semantic condition budget exhausted"};
        std::size_t count = 0;
        for (const auto &condition : conditions) measure(condition, count);
        measure(candidate, count);
        conditions.push_back(candidate);
    }

    bool require(const Expression &expression, Property property, bool formal,
                 std::vector<Condition> &conditions) {
        const auto proof = verdict(property_facts(expression, property).values, property);
        if (proof == Verdict::Proven) return true;
        if (proof == Verdict::Disproven || !formal) return false;
        append(conditions, expression, property);
        return true;
    }

    bool require_finite(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
        const auto values = property_facts(expression, Property::Finite).values;
        return require(expression, values & infinite ? Property::Finite : Property::Defined, formal, conditions);
    }

    bool require_finite_nonzero(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
        const auto values = property_facts(expression, Property::Finite).values;
        if (verdict(values, Property::Finite) == Verdict::Disproven) return false;
        return require(expression, Property::Nonzero, formal, conditions) &&
               (!(values & infinite) || require(expression, Property::Finite, formal, conditions));
    }

    void use_numeric_hypotheses() { numeric_hypotheses_ = true; }
    std::optional<Expression> known_number(const Expression &symbol) {
        std::optional<Expression> result;
        const auto inspect = [&](const std::vector<Condition> &facts,
                                 const lmcas::detail::AssumptionScope *frame) {
            for (const auto &fact : facts) {
                take(execution_.step());
                if (!((fact.property == Property::Nonzero && !fact.truth) ||
                      (fact.property == Property::Zero && fact.truth)) ||
                    fact.subject.kind() != Kind::Subtract || !visible(fact.subject, frame) ||
                    has_approximation(fact.subject)) continue;
                const auto left = take(fact.subject.child(0)), right = take(fact.subject.child(1));
                const auto *value = same(symbol, left) ? &right : same(symbol, right) ? &left : nullptr;
                const auto *number = value ? lmcas::detail::number(*value) : nullptr;
                if (!number || !number->is_finite() || !is(fact.subject, Property::Zero)) continue;
                if (result && take(numeric_compare(*result, *value, context())) != 0)
                    throw Failure{ErrorCode::ConflictingRules, "conflicting exact numeric hypotheses"};
                result = *value;
            }
        };
        if (facts_) inspect(*facts_, scoped_facts_.scope());
        for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.scope(); scope = scope->parent())
            if (scope->conditions()) inspect(*scope->conditions(), scope);
        return result;
    }
    Expression rewrite(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (expression.binding_scope()) return rewrite_binding(expression, formal, conditions);
        if (expression.kind() == Kind::NaryAdd || expression.kind() == Kind::NaryMultiply) {
            auto children = take(lmcas::detail::map_children(
                lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(expression))->children,
                [&](const Expression &child) -> Outcome<Expression> { return rewrite(child, formal, conditions); }));
            auto result = take(lmcas::detail::evaluate_nary(expression.kind(), std::move(children), execution_));
            if (result.kind() != Kind::NaryAdd && result.kind() != Kind::NaryMultiply)
                return rewrite(result, formal, conditions);
            if (result.precision()) return result;
            auto folded = take(result.child(0));
            for (std::size_t i = 1; i < result.child_count(); ++i)
                folded = take(lmcas::detail::binary(result.kind() == Kind::NaryAdd ? Kind::Add : Kind::Multiply,
                    std::move(folded), take(result.child(i)), execution_));
            return rewrite(folded, formal, conditions);
        }
        if (expression.kind() == Kind::Piecewise) {
            const auto selected = select_piecewise(expression);
            return selected ? rewrite(take(expression.child(*selected)), formal, conditions) : expression;
        }
        if (expression.kind() == Kind::RoundResult)
            return take(lmcas::detail::round_result(take(expression.child(0)), expression.precision(), execution_));
        auto facts = numeric_hypotheses_ && expression.kind() == Kind::Symbol
            ? infer(expression) : property_facts(expression, Property::Defined);
        if (facts.values & infinite) facts = infer(expression);
        if (facts.values == undefined) throw Failure{ErrorCode::Domain, "expression is undefined"};
        if (numeric_hypotheses_ && expression.kind() == Kind::Symbol) {
            if (facts.values == zero) return take(integer(0, context()));
            if (auto number = known_number(expression)) return std::move(*number);
        }
        if (expression.quantity()) {
            auto child = take(expression.child(0));
            auto value = rewrite(child, formal, conditions);
            return same(child, value) ? expression : rebuild(expression, {std::move(value)});
        }
        if (expression.shape() && expression.shape()->kind == ShapeKind::Proposition) return expression;
        // Declared rounding boundaries retain their evaluation order.
        if (expression.child_count() == 0) return expression;
        if (facts.approximate && expression.shape() && expression.shape()->kind == ShapeKind::Scalar)
            return take(lmcas::detail::evaluate_numeric(expression, expression.precision(), execution_));
        if (expression.shape() && expression.shape()->kind == ShapeKind::Scalar &&
            (facts.values == positive_infinity || facts.values == negative_infinity))
            return take(infinity(facts.values == negative_infinity ? InfinitySign::Negative : InfinitySign::Positive,
                                 context()));
        if (lmcas::detail::ExpressionAccess::get(expression)->has_algebraic &&
            expression.shape() && expression.shape()->kind == ShapeKind::Scalar) {
            auto reduced = take(lmcas::detail::reduce_algebraic(expression, execution_));
            if (reduced) return std::move(*reduced);
        }
        // Smaller numeric and single-radical forms have local rules below.
        if (!facts.approximate && expression.shape() == Shape{} &&
            lmcas::detail::ExpressionAccess::get(expression)->occurrences > 4 &&
            ((expression.kind() >= Kind::Add && expression.kind() <= Kind::Negate) ||
             expression.function() == Function::Sqrt)) {
            auto reduced = take(lmcas::detail::normalize_real_value(expression, execution_));
            // Do not rationalize an equally compact quotient: its directed
            // enclosure can be much tighter than the expanded surd product.
            if (reduced && lmcas::detail::ExpressionAccess::get(*reduced)->occurrences <
                lmcas::detail::ExpressionAccess::get(expression)->occurrences)
                return std::move(*reduced);
        }
        if (!expression.shape() || expression.shape()->kind != ShapeKind::Scalar || expression.symbolic_function()) {
            std::vector<Expression> children;
            if (!expression.shape() || expression.shape()->kind != ShapeKind::Scalar)
                take(execution_.terms(expression.child_count()));
            for (std::size_t i = 0; i < expression.child_count(); ++i) {
                auto child = take(expression.child(i));
                auto result = rewrite(child, formal, conditions);
                if (children.empty() && !same(child, result)) {
                    children.reserve(expression.child_count());
                    for (std::size_t j = 0; j < i; ++j) children.push_back(take(expression.child(j)));
                    children.push_back(std::move(result));
                } else if (!children.empty()) children.push_back(std::move(result));
            }
            auto rebuilt = children.empty() ? expression : rebuild(expression, std::move(children));
            auto value = take(lmcas::detail::evaluate_aggregate(rebuilt, execution_));
            return same(value, rebuilt) ? std::move(rebuilt) : rewrite(value, formal, conditions);
        }
        if (expression.kind() == Kind::Call && expression.child_count() != 1) {
            std::vector<Expression> children;
            take(execution_.terms(expression.child_count()));
            for (std::size_t i = 0; i < expression.child_count(); ++i) {
                auto child = take(expression.child(i));
                auto result = rewrite(child, formal, conditions);
                if (children.empty() && !same(child, result)) {
                    children.reserve(expression.child_count());
                    for (std::size_t j = 0; j < i; ++j) children.push_back(take(expression.child(j)));
                    children.push_back(std::move(result));
                } else if (!children.empty()) children.push_back(std::move(result));
            }
            return rewrite_call(expression, std::move(children), formal, conditions);
        }
        if (expression.kind() == Kind::Multiply && !expression.precision())
            if (auto combined = algebraic_product(expression, formal, conditions)) return std::move(*combined);
        auto a = rewrite(take(expression.child(0)), formal, conditions);
        std::optional<Expression> right;
        if (expression.child_count() != 1)
            right = rewrite(take(expression.child(1)), formal, conditions);
        return rewrite_scalar(expression, std::move(a), std::move(right), facts, formal, conditions);
    }

    Expression rewrite_scalar(const Expression &expression, Expression a,
        std::optional<Expression> right, Facts facts, bool formal, std::vector<Condition> &conditions) {
        if (expression.child_count() == 1) {
            if (expression.kind() == Kind::Negate) {
                if (a.quantity()) return take(lmcas::detail::quantity_negate(a, context()));
                if (a.kind() == Kind::Negate) return take(a.child(0));
                if (take(lmcas::detail::numeric_parts(a, execution_)).real) return take(negate(a, context()));
                if (!expression.precision() && !a.precision() && a.kind() == Kind::Subtract &&
                    !lmcas::detail::ExpressionAccess::get(a)->has_quantity)
                    return take(subtract(take(a.child(1)), take(a.child(0)), context()));
                if (a.kind() == Kind::Complex && !a.precision())
                    return rewrite(take(complex(take(negate(take(a.child(0)), context())),
                        take(negate(take(a.child(1)), context())), context())), formal, conditions);
                return same(a, take(expression.child(0))) ? expression : take(negate(a, context()));
            }
            if (expression.kind() == Kind::Call) return rewrite_call(expression, a, formal, conditions);
            return expression;
        }
        auto b = std::move(*right);
        if (expression.kind() >= Kind::Add && expression.kind() <= Kind::Power &&
            (a.quantity() || b.quantity()))
            return take(lmcas::detail::quantity_binary(expression.kind(), a, b, context()));
        const auto operation = expression.kind();
        const bool complex_square = operation == Kind::Power && a.kind() == Kind::Complex && number_is(b, 2);
        if (!a.precision() && !b.precision() && (complex_square ||
            (operation >= Kind::Add && operation <= Kind::Divide &&
                (a.kind() == Kind::Complex || b.kind() == Kind::Complex))) &&
            !(take(lmcas::detail::numeric_parts(a, execution_)).real &&
                take(lmcas::detail::numeric_parts(b, execution_)).real) &&
            (a.kind() == Kind::Complex || is(a, Property::Real)) &&
            (b.kind() == Kind::Complex || is(b, Property::Real)) &&
            require_finite(a, formal, conditions) && require_finite(b, formal, conditions) &&
            (operation != Kind::Divide || require(b, Property::Nonzero, formal, conditions))) {
            const auto zero = take(integer(0, context()));
            const auto &right = complex_square ? a : b;
            const auto ar = a.kind() == Kind::Complex ? take(a.child(0)) : a;
            const auto ai = a.kind() == Kind::Complex ? take(a.child(1)) : zero;
            const auto br = right.kind() == Kind::Complex ? take(right.child(0)) : right;
            const auto bi = right.kind() == Kind::Complex ? take(right.child(1)) : zero;
            const auto op = [&](Kind kind, const Expression &left, const Expression &right) {
                return rewrite(take(lmcas::detail::binary(kind, left, right, execution_)), formal, conditions);
            };
            Expression real = zero, imag = zero;
            if (operation == Kind::Add || operation == Kind::Subtract) {
                real = op(operation, ar, br);
                imag = op(operation, ai, bi);
            } else {
                real = op(operation == Kind::Divide ? Kind::Add : Kind::Subtract,
                    op(Kind::Multiply, ar, br), op(Kind::Multiply, ai, bi));
                imag = op(operation == Kind::Divide ? Kind::Subtract : Kind::Add,
                    op(Kind::Multiply, ai, br), op(Kind::Multiply, ar, bi));
                if (operation == Kind::Divide) {
                    const auto norm = op(Kind::Add, op(Kind::Multiply, br, br), op(Kind::Multiply, bi, bi));
                    real = op(Kind::Divide, real, norm);
                    imag = op(Kind::Divide, imag, norm);
                }
            }
            return rewrite(take(complex(std::move(real), std::move(imag), context())), formal, conditions);
        }
        const bool a_zero = number_is(a, 0), b_zero = number_is(b, 0);
        const bool a_one = number_is(a, 1), b_one = number_is(b, 1);
        const auto condition_count = conditions.size();
        switch (expression.kind()) {
        case Kind::Add:
            if (a_zero) return b;
            if (b_zero) return a;
            if (opposites(a, b) && require_finite(a, formal, conditions)) return take(integer(0, context()));
            if (!expression.precision() && !a.precision() && !b.precision()) {
                for (const bool reverse : {false, true}) {
                    const auto &difference = reverse ? b : a;
                    const auto &term = reverse ? a : b;
                    if (difference.kind() == Kind::Subtract && same(take(difference.child(1)), term) &&
                        require_finite(term, formal, conditions))
                        return take(difference.child(0));
                }
            }
            if (trig_pair(a, b, formal, conditions)) return take(integer(1, context()));
            break;
        case Kind::Subtract:
            if (b_zero) return a;
            if (a_zero) return take(negate(b, context()));
            if (same(a, b) && require_finite(a, formal, conditions)) return take(integer(0, context()));
            if (!a.precision() && !b.precision() && a.kind() == Kind::Add) {
                const auto *right_number = lmcas::detail::number(b);
                if (right_number && right_number->is_finite()) {
                    for (std::size_t i = 0; i < 2; ++i) {
                        const auto constant = take(a.child(i));
                        const auto *number = lmcas::detail::number(constant);
                        if (!number || !number->is_finite()) continue;
                        auto combined = take(subtract(constant, b, context()));
                        return rewrite(take(add(take(a.child(1 - i)), std::move(combined), context())),
                            formal, conditions);
                    }
                }
            }
            break;
        case Kind::Multiply:
            if (a_one) return b;
            if (b_one) return a;
            if (a_zero && require_finite(b, formal, conditions)) return a;
            if (b_zero && require_finite(a, formal, conditions)) return b;
            if (number_is(a, -1)) return take(negate(b, context()));
            if (number_is(b, -1)) return take(negate(a, context()));
            if (inverse_pair(a, b) && require_finite_nonzero(a, formal, conditions)) return take(integer(1, context()));
            if (inverse_pair(b, a) && require_finite_nonzero(b, formal, conditions)) return take(integer(1, context()));
            if (!lmcas::detail::ExpressionAccess::get(expression)->has_approximation) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto &fraction = i == 0 ? a : b;
                    if (fraction.kind() != Kind::Divide || fraction.precision()) continue;
                    const auto &factor = i == 0 ? b : a;
                    const auto divisor = take(fraction.child(1));
                    const auto numerator = take(fraction.child(0));
                    if (same(factor, divisor) && require_finite_nonzero(divisor, formal, conditions) &&
                        require_finite(numerator, formal, conditions)) return numerator;
                    if (factor.kind() != Kind::Multiply) continue;
                    for (std::size_t j = 0; j < 2; ++j) {
                        if (!same(take(factor.child(j)), divisor)) continue;
                        const auto rest = take(factor.child(1 - j));
                        if (require_finite_nonzero(divisor, formal, conditions) &&
                            require_finite(rest, formal, conditions) && require_finite(numerator, formal, conditions))
                            return rewrite(take(multiply(rest, numerator, context())), formal, conditions);
                    }
                }
            }
            if (!a.precision() && !b.precision() &&
                ((a.function() == Function::Sign && b.function() == Function::Abs) ||
                 (b.function() == Function::Sign && a.function() == Function::Abs))) {
                const auto argument = take(a.child(0));
                if (same(argument, take(b.child(0))) && is(argument, Property::Real))
                    return argument;
            }
            if (a.function() == Function::Abs && same(a, b)) {
                const auto argument = take(a.child(0));
                if (is(argument, Property::Real))
                    return take(power(argument, take(integer(2, context())), context()));
            }
            if (a.function() == Function::Sqrt && b.function() == Function::Sqrt) {
                const auto argument = take(a.child(0)), other = take(b.child(0));
                if (same(a, b) || (!matching_hypothesis_ && !a.precision() && !b.precision() &&
                    same_polynomial(argument, other, lmcas::detail::AssumptionScope::current(context())))) {
                    if (is(argument, Property::Nonnegative) || require_finite(argument, formal, conditions))
                        return argument;
                } else if (const auto left = argument.number_properties(), right = other.number_properties();
                    left && right && left->finite && right->finite && !argument.precision() && !other.precision()) {
                    auto root = take(apply(Function::Sqrt, take(multiply(argument, other, context())), context()));
                    if (left->signbit && right->signbit) root = take(negate(std::move(root), context()));
                    return root;
                } else if (is(argument, Property::Nonnegative) && is(other, Property::Nonnegative)) {
                    return take(apply(Function::Sqrt, take(multiply(argument, other, context())), context()));
                }
            }
            if (a.function() == Function::Exp && b.function() == Function::Exp) {
                const auto argument = take(a.child(0)), other = take(b.child(0));
                if (opposites(argument, other) && require_finite(argument, formal, conditions))
                    return take(integer(1, context()));
            }
            break;
        case Kind::Divide:
            if (b_one) return a;
            if (a_zero && require(b, Property::Nonzero, formal, conditions)) return a;
            if (same(a, b) && require_finite_nonzero(b, formal, conditions)) return take(integer(1, context()));
            if (a.function() == Function::Gamma && b.function() == Function::Gamma) {
                if (auto ratio = shifted_gamma(a, b, formal, conditions)) return std::move(*ratio);
            }
            if (a.kind() == Kind::Multiply) {
                const auto left = take(a.child(0)), right = take(a.child(1));
                if (same(left, b) && require_finite_nonzero(b, formal, conditions) &&
                    require_finite(right, formal, conditions)) return right;
                if (same(right, b) && require_finite_nonzero(b, formal, conditions) &&
                    require_finite(left, formal, conditions)) return left;
            }
            if (const auto divisor = b.number_properties();
                divisor && divisor->finite && !divisor->zero && !a.number_properties()) {
                const auto reciprocal = take(divide(take(integer(1, context())), b, context()));
                if (number_is(reciprocal, -1)) return take(negate(a, context()));
                return take(multiply(reciprocal, a, context()));
            }
            break;
        case Kind::Power:
            if (b_one) return a;
            if (b_zero && require(a, Property::Nonzero, formal, conditions)) return take(integer(1, context()));
            if (!a.precision() && !b.precision() && a.kind() == Kind::Negate) {
                const auto exponent = b.number_properties();
                if (exponent && exponent->finite && exponent->integer &&
                    require_finite(a, formal, conditions)) {
                    const auto sign = take(power(take(integer(-1, context())), b, context()));
                    auto magnitude = rewrite(take(power(take(a.child(0)), b, context())), formal, conditions);
                    return number_is(sign, 1) ? magnitude : take(negate(std::move(magnitude), context()));
                }
            }
            if (!a.precision() && !b.precision() && a.kind() == Kind::Multiply && number_is(b, 2)) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto coefficient = take(a.child(i));
                    const auto *number = lmcas::detail::number(coefficient);
                    if (!number || !number->is_finite() || number->is_approximate() || number->is_zero()) continue;
                    if (!is(a, Property::Finite)) break;
                    const auto factor = take(power(coefficient, b, context()));
                    const auto magnitude = rewrite(take(power(take(a.child(1 - i)), b, context())), formal, conditions);
                    return rewrite(take(multiply(factor, magnitude, context())), formal, conditions);
                }
            }
            if (!a.precision() && !b.precision() && a.kind() == Kind::Power) {
                const auto exponent = b.number_properties();
                const auto base = take(a.child(0)), inner = take(a.child(1));
                if ((is(inner, Property::Positive) && is(b, Property::PositiveInteger) &&
                     require_finite(base, formal, conditions)) ||
                    (exponent && exponent->finite && exponent->integer &&
                     require_finite_nonzero(base, formal, conditions) && require_finite(inner, formal, conditions)))
                    return rewrite(take(power(base, take(multiply(inner, b, context())), context())), formal, conditions);
            }
            if (!a.precision() && !b.precision() && a.kind() == Kind::Divide &&
                number_is(take(a.child(0)), 1)) {
                const auto exponent = b.number_properties();
                const auto divisor = take(a.child(1));
                if (exponent && exponent->finite && exponent->integer &&
                    require_finite_nonzero(divisor, formal, conditions))
                    return rewrite(take(power(divisor, take(negate(b, context())), context())), formal, conditions);
            }
            if (a_one && require(b, Property::Defined, formal, conditions)) return a;
            if (a_zero && (facts.values == zero || is(b, Property::Positive))) return a;
            if (const auto exponent = b.number_properties(); exponent && exponent->finite && !exponent->integer) {
                const auto doubled = take(add(b, b, context()));
                if (const auto integer = doubled.number_properties(); integer && integer->integer) {
                    auto root = take(apply(Function::Sqrt, a, context()));
                    return number_is(doubled, 1) ? root : take(power(root, doubled, context()));
                }
            }
            if (a.function() == Function::Sqrt) {
                const auto exponent = b.number_properties();
                if (exponent && exponent->finite && exponent->integer) {
                    const auto x = take(a.child(0));
                    if (require_finite(x, formal, conditions)) {
                        const auto two = take(integer(2, context()));
                        const auto half = take(divide(b, two, context()));
                        if (const auto integral = half.number_properties(); integral && integral->integer)
                            return number_is(half, 1) ? x : take(power(x, half, context()));
                        const auto reduced = take(divide(take(subtract(b, take(integer(1, context())), context())), two, context()));
                        const auto factor = number_is(reduced, 1) ? x : take(power(x, reduced, context()));
                        return take(multiply(a, factor, context()));
                    }
                }
            }
            if (a.function() == Function::Sign && !a.precision() && !b.precision()) {
                const auto *exponent = lmcas::detail::number(b);
                const auto argument = take(a.child(0));
                if (exponent && exponent->is_finite() && exponent->is_integer() &&
                    !exponent->is_negative() && !exponent->is_zero() && is(argument, Property::Real)) {
                    if (integer_residue(*exponent, 2)) return a;
                    if (is(argument, Property::Nonzero)) return take(integer(1, context()));
                }
            }
            if (a.function() == Function::Abs) {
                const auto exponent = b.number_properties();
                if (exponent && exponent->finite && exponent->integer) {
                    const auto x = take(a.child(0));
                    if (is(x, Property::Real)) {
                        const auto half = take(divide(b, take(integer(2, context())), context()));
                        if (const auto integral = half.number_properties(); integral && integral->integer)
                            return take(power(x, b, context()));
                        const auto reduced = take(subtract(b, take(integer(1, context())), context()));
                        return take(multiply(a, take(power(x, reduced, context())), context()));
                    }
                }
            }
            break;
        case Kind::Complex:
            if (b_zero && require(a, Property::Real, formal, conditions)) return a;
            break;
        default: break;
        }
        conditions.erase(conditions.begin() + condition_count, conditions.end());
        if (can_fold(expression.kind(), a, b)) return fold(expression.kind(), a, b);
        if (same(a, take(expression.child(0))) && same(b, take(expression.child(1)))) return expression;
        return rebuild(expression, {std::move(a), std::move(b)});
    }

    bool equal(const Expression &left, const Expression &right) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (same(left, right)) return true;
        const auto numeric = take(lmcas::detail::numeric_identity(left, right, execution_));
        if (numeric) return *numeric;
        if (left.kind() != right.kind() || !(left.shape() == right.shape()) ||
            !same_target(left, right) || left.child_count() != right.child_count()) return false;
        // Structural identity is the only symbolic theorem across rounding boundaries.
        if (infer(left).approximate || infer(right).approximate) return false;
        if (left.child_count() == 0) return false;
        if (const auto *variable = lmcas::detail::binding_variable(left)) {
            for (std::size_t i = 1; i < left.child_count(); ++i)
                if (!equal(take(left.child(i)), take(right.child(i)))) return false;
            lmcas::detail::AssumptionScope scope(context(), *variable, left.binding_scope()->domain);
            Reasoning body(context());
            return body.equal(take(left.child(0)), take(right.child(0)));
        }
        bool ordered = true;
        for (std::size_t i = 0; i < left.child_count(); ++i) {
            if (!equal(take(left.child(i)), take(right.child(i)))) { ordered = false; break; }
        }
        if (ordered) return true;
        if (left.shape() && left.shape()->kind == ShapeKind::Scalar &&
            (left.kind() == Kind::Add || left.kind() == Kind::Multiply))
            return equal(take(left.child(0)), take(right.child(1))) && equal(take(left.child(1)), take(right.child(0)));
        return false;
    }
    bool equal_scaled_terms(const Expression &left, const Expression &right) {
        const auto ratio = proportional(left, right);
        return ratio && take(ratio->compare(take(Number::integer(1, execution_)), execution_)) == 0;
    }

    std::optional<Expression> cleared_numerator(const Expression &value) {
        auto result = fraction_form(value, nullptr, true);
        if (!result) return std::nullopt;
        return std::move(result->numerator);
    }
    std::optional<detail::RationalExpression> rational_form(const Expression &value) {
        std::vector<Condition> conditions;
        auto result = fraction_form(value, &conditions);
        if (!result) return std::nullopt;
        return detail::RationalExpression{std::move(result->numerator),
            std::move(result->denominator), std::move(conditions)};
    }

    std::optional<Expression> real_square_root(const Expression &value) {
        std::optional<Expression> root;
        if (value.kind() == Kind::Power) {
            const auto base = take(value.child(0)), exponent = take(value.child(1));
            const auto properties = exponent.number_properties();
            if (!properties || !properties->finite || !properties->integer ||
                !is(base, Property::Real)) return std::nullopt;
            const auto half = take(divide(exponent, take(integer(2, context())), context()));
            const auto half_properties = half.number_properties();
            if (!half_properties || !half_properties->integer) return std::nullopt;
            root = number_is(half, 1) ? base : take(power(base, half, context()));
        } else if (value.kind() == Kind::Multiply && same(take(value.child(0)), take(value.child(1)))) {
            root = take(value.child(0));
        }
        if (!root) return std::nullopt;
        if (is(*root, Property::Nonnegative)) return root;
        if (is(*root, Property::Real)) return take(apply(Function::Abs, *root, context()));
        return std::nullopt;
    }

    struct Radical {
        Expression expression;
        Expression argument;
    };
    Expression canonical_radical(const Expression &value, std::vector<Radical> &basis) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.function() != Function::Sqrt) return value;
        auto argument = take(value.child(0));
        if (!is(argument, Property::Finite)) return value;
        if (const auto root = real_square_root(argument)) return *root;
        const auto kind = argument.kind();
        if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::Multiply ||
            kind == Kind::Divide || kind == Kind::Power || kind == Kind::Negate) {
            auto fraction = fraction_form(argument, nullptr);
            if (fraction && fraction->denominator) {
                std::vector<Condition> conditions;
                const auto denominator = rewrite(*fraction->denominator, false, conditions);
                const auto facts = infer(denominator);
                if (conditions.empty() && facts.is(Property::Positive) && facts.is(Property::Finite)) {
                    const auto numerator = rewrite(fraction->numerator, false, conditions);
                    if (conditions.empty()) {
                        const auto top = canonical_radical(take(apply(Function::Sqrt, numerator, context())), basis);
                        const auto bottom = canonical_radical(take(apply(Function::Sqrt, denominator, context())), basis);
                        return take(divide(top, bottom, context()));
                    }
                }
            }
            argument = take(algebra::expand(argument, context())).expression();
            std::vector<Condition> conditions;
            auto normalized = rewrite(argument, false, conditions);
            if (conditions.empty() && !same(argument, normalized))
                argument = take(algebra::expand(normalized, context())).expression();
        }
        if (const auto root = real_square_root(argument)) return *root;
        for (const auto &root : basis) {
            take(execution_.step());
            if (same(argument, root.argument)) return root.expression;
            auto ratio = proportional(argument, root.argument);
            if (!ratio || ratio->is_negative() || ratio->is_zero()) continue;
            auto factor = take(ratio->exact_square_root(execution_));
            if (factor)
                return take(multiply(take(lmcas::detail::make_number(std::move(*factor), execution_)),
                    root.expression, context()));
            if (!argument.number_properties()) {
                const auto base = root.expression;
                auto scale = take(apply(Function::Sqrt,
                    take(lmcas::detail::make_number(std::move(*ratio), execution_)), context()));
                scale = canonical_radical(scale, basis);
                return take(multiply(scale, base, context()));
            }
        }
        take(execution_.terms(basis.size() + 1));
        basis.push_back({value, std::move(argument)});
        return value;
    }
    Expression rational_radicals(const Expression &value, std::vector<Radical> &basis) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.precision() || value.binding_scope()) return value;
        if (value.function() == Function::Sqrt) return canonical_radical(value, basis);
        std::vector<Expression> children;
        bool changed = false;
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            const auto original = take(value.child(i));
            auto child = rational_radicals(original, basis);
            if (!changed && !same(child, original)) {
                changed = true;
                children.reserve(value.child_count());
                for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
            }
            if (changed) children.push_back(std::move(child));
        }
        return changed ? rebuild(value, std::move(children)) : value;
    }

    Expression polynomial_identities(const Expression &value, std::vector<Radical> &radicals,
                                    bool quotients_only = false) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.precision() || value.binding_scope()) return value;
        if (const auto function = value.function()) {
            if (*function == Function::Tan || *function == Function::Cot ||
                *function == Function::Sec || *function == Function::Csc) {
                const auto argument = take(value.child(0));
                const bool cosine = *function == Function::Tan || *function == Function::Sec;
                const auto numerator = *function == Function::Tan || *function == Function::Cot ?
                    take(apply(cosine ? Function::Sin : Function::Cos, argument, context())) :
                    take(integer(1, context()));
                const auto denominator = take(apply(cosine ? Function::Cos : Function::Sin, argument, context()));
                return take(divide(numerator, denominator, context()));
            }
            if (quotients_only ||
                (*function != Function::Sqrt && *function != Function::Sin && *function != Function::Cos))
                return value;
        }
        std::vector<Expression> children;
        bool changed = false;
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            const auto original = take(value.child(i));
            auto child = polynomial_identities(original, radicals, quotients_only);
            if (!changed && !same(child, original)) {
                changed = true;
                children.reserve(value.child_count());
                for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
            }
            if (changed) children.push_back(std::move(child));
        }
        auto result = changed ? rebuild(value, std::move(children)) : value;
        if (quotients_only) return result;
        if (result.function() == Function::Sqrt) return canonical_radical(result, radicals);
        if (result.kind() == Kind::Multiply || result.kind() == Kind::NaryMultiply) {
            if (result.kind() == Kind::Multiply)
                if (const auto identity = take(lmcas::detail::circular_product(
                    take(result.child(0)), take(result.child(1)), execution_))) return *identity;
            if (auto first = circular_first(result, result)) {
                auto second = circular_partner(result, *first);
                const auto identity = take(lmcas::detail::circular_product(*first, *second, execution_));
                const auto rest = strip_factors(result, first, second);
                if (identity && (!rest || is(*rest, Property::Finite)))
                    return rest ? take(multiply(*rest, *identity, context())) : *identity;
            }
        }
        if (result.kind() == Kind::Multiply && exponential_count(result) > 1) {
            std::optional<Expression> argument;
            auto rest = strip_exponentials(result, argument);
            const auto expanded = take(algebra::expand(*argument, context()));
            auto combined = take(apply(Function::Exp, expanded.expression(), context()));
            return rest ? take(multiply(*rest, combined, context())) : combined;
        }
        if (result.kind() != Kind::Power) return result;
        const auto base = take(result.child(0)), exponent = take(result.child(1));
        const auto properties = exponent.number_properties();
        if (base.function() == Function::Exp && properties && properties->finite && properties->integer)
            return take(apply(Function::Exp, take(multiply(take(base.child(0)), exponent, context())), context()));
        if ((base.function() != Function::Sin && base.function() != Function::Cos) ||
            !properties || !properties->finite ||
            !properties->integer || properties->signbit || properties->zero || number_is(exponent, 1))
            return result;
        const auto two = take(integer(2, context())), one = take(integer(1, context()));
        const auto argument = take(base.child(0));
        const auto shape = argument.shape();
        const bool structural = shape && shape->kind == ShapeKind::Scalar &&
            !argument.precision() && !argument.quantity();
        // The enclosing rewrite checks the domain of exact scalar identity trees.
        const auto binary = [&](Kind kind, const Expression &left, const Expression &right) {
            if (structural && (!lmcas::detail::number(left) || !lmcas::detail::number(right)))
                return take(lmcas::detail::make_compound(kind, {left, right}, 0, 0, 0, execution_));
            return take(lmcas::detail::binary(kind, left, right, execution_));
        };
        auto parts = take(lmcas::detail::Number::integer_divmod(
            *lmcas::detail::number(exponent), *lmcas::detail::number(two), execution_));
        const bool odd = !parts[1].is_zero();
        const auto doubled = binary(Kind::Multiply, two, argument);
        const auto cosine = structural && !lmcas::detail::number(doubled) ?
            take(lmcas::detail::make_compound(Kind::Call, doubled, 0, 0, 0, execution_, Function::Cos)) :
            take(apply(Function::Cos, doubled, context()));
        auto factor = binary(Kind::Divide, binary(
            base.function() == Function::Sin ? Kind::Subtract : Kind::Add, one, cosine), two);
        if (take(parts[0].compare(*lmcas::detail::number(one), execution_)) != 0)
            factor = binary(Kind::Power, factor, take(lmcas::detail::make_number(std::move(parts[0]), execution_)));
        return odd ? binary(Kind::Multiply, factor, base) : factor;
    }
    Expression polynomial_normal_form(Expression value, std::vector<Condition> &conditions, bool zero_test = false) {
        for (;;) {
            auto numerator = zero_test ? cleared_numerator(value) : std::nullopt;
            const auto normalized_input = rewrite(numerator ? *numerator : value, true, conditions);
            const auto expanded = take(algebra::expand(normalized_input, context()));
            std::vector<Radical> radicals;
            auto normalized = rewrite(polynomial_identities(expanded.expression(), radicals), true, conditions);
            normalized = cancel_logarithms(normalized);
            if (same(value, normalized)) return normalized;
            const auto facts = structural_facts(normalized);
            if (facts.values == zero || facts.is(Property::Nonzero)) return normalized;
            value = std::move(normalized);
        }
    }

private:
    Expression cancel_logarithms(const Expression &value) {
        if (value.precision() || (value.kind() != Kind::Add && value.kind() != Kind::Subtract) ||
            !(polynomial_shape(value).functions &
              (std::uint64_t{1} << (static_cast<unsigned>(Function::Ln) % 64)))) return value;
        std::vector<std::pair<Expression, Number>> logarithms;
        std::optional<Expression> remainder;
        auto numerator = take(Number::integer(0, execution_));
        auto denominator = take(Number::integer(1, execution_));
        const auto collect = [&](const auto &self, const Expression &term, bool negative) -> void {
            Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            take(execution_.step());
            if (term.kind() == Kind::Add || term.kind() == Kind::Subtract) {
                self(self, take(term.child(0)), negative);
                self(self, take(term.child(1)), negative != (term.kind() == Kind::Subtract));
                return;
            }
            if (term.kind() == Kind::Negate) {
                self(self, take(term.child(0)), !negative);
                return;
            }
            const auto logarithm = scale_basis(term);
            if (logarithm.function() == Function::Ln) {
                const auto argument = take(logarithm.child(0));
                // These laws require known positive finite reals, not formal premises.
                if (is(argument, Property::Real) && is(argument, Property::Positive)) {
                    auto coefficient = proportional(term, logarithm);
                    if (coefficient && !coefficient->is_zero()) {
                        if (negative) coefficient = take(coefficient->negate(execution_));
                        auto parts = take(coefficient->rational_parts(execution_));
                        numerator = take(Number::integer_gcd(numerator, parts[0], execution_));
                        denominator = take(Number::integer_lcm(denominator, parts[1], execution_));
                        take(execution_.terms(1));
                        logarithms.emplace_back(argument, std::move(*coefficient));
                        return;
                    }
                }
            }
            auto rest = negative ? take(negate(term, context())) : term;
            remainder = remainder ? take(add(*remainder, rest, context())) : std::move(rest);
        };
        collect(collect, value, false);
        if (logarithms.size() < 2) return value;
        const auto scale = take(Number::divide(numerator, denominator, execution_));
        auto product = take(integer(1, context()));
        for (const auto &term : logarithms) {
            auto exponent = take(lmcas::detail::make_number(
                take(Number::divide(term.second, scale, execution_)), execution_));
            product = take(multiply(product, take(power(term.first, exponent, context())), context()));
        }
        // Only remove a zero log sum; never expand ordinary logs into larger forms.
        std::vector<Condition> conditions;
        product = rewrite(product, false, conditions);
        std::vector<Radical> radicals;
        auto difference = rational_radicals(take(subtract(product, take(integer(1, context())), context())), radicals);
        auto normalized = polynomial_normal_form(std::move(difference), conditions, true);
        if (!conditions.empty() || !number_is(normalized, 0)) return value;
        return remainder ? std::move(*remainder) : take(integer(0, context()));
    }

    std::optional<Expression> algebraic_product(const Expression &product, bool formal,
                                               std::vector<Condition> &conditions) {
        const auto find = [&](const auto &self, const Expression &factor) -> std::optional<Expression> {
            Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            take(execution_.step());
            if (factor.precision()) return std::nullopt;
            if (factor.function() == Function::Sign) {
                const auto argument = take(factor.child(0));
                if (is(argument, Property::Real)) {
                    const auto partner = [&](const auto &visit, const Expression &node) -> std::optional<Expression> {
                        Recursion recursion(execution_);
                        if (!recursion) throw recursion.error();
                        take(execution_.step());
                        if (node.precision()) return std::nullopt;
                        if (same(node, argument) ||
                            (node.function() == Function::Abs && same(take(node.child(0)), argument))) return node;
                        if (node.kind() == Kind::Multiply || node.kind() == Kind::NaryMultiply)
                            for (std::size_t i = 0; i < node.child_count(); ++i)
                                if (auto found = visit(visit, take(node.child(i)))) return found;
                        return std::nullopt;
                    };
                    auto second = partner(partner, product);
                    if (second) {
                        const bool argument_factor = same(*second, argument);
                        std::optional<Expression> first = factor;
                        auto rest = strip_factors(product, first, second);
                        const auto count = conditions.size();
                        if (!rest || require_finite(*rest, formal, conditions)) {
                            auto combined = argument_factor ? take(apply(Function::Abs, argument, context())) : argument;
                            if (rest) combined = take(multiply(std::move(*rest), std::move(combined), context()));
                            return rewrite(combined, formal, conditions);
                        }
                        conditions.erase(conditions.begin() + count, conditions.end());
                    }
                }
            }
            if (factor.kind() == Kind::Power) {
                auto exponent = take(factor.child(1));
                const auto p = exponent.number_properties();
                auto base = take(factor.child(0));
                const auto shape = base.shape();
                if (p && p->finite && !p->integer && shape && shape->kind == ShapeKind::Scalar) {
                    bool skipped = false;
                    const auto partner = [&](const auto &visit, const Expression &node) -> std::optional<Expression> {
                        Recursion recursion(execution_);
                        if (!recursion) throw recursion.error();
                        take(execution_.step());
                        if (node.precision()) return std::nullopt;
                        if (!skipped && same(node, factor)) { skipped = true; return std::nullopt; }
                        if (same(node, base)) return node;
                        if (node.kind() == Kind::Power) {
                            const auto q = take(node.child(1)).number_properties();
                            if (q && q->finite && same(take(node.child(0)), base)) return node;
                        } else if (node.function() == Function::Sqrt && same(take(node.child(0)), base)) {
                            return node;
                        }
                        if (node.kind() == Kind::Multiply || node.kind() == Kind::NaryMultiply)
                            for (std::size_t i = 0; i < node.child_count(); ++i)
                                if (auto found = visit(visit, take(node.child(i)))) return found;
                        return std::nullopt;
                    };
                    auto second = partner(partner, product);
                    if (second) {
                        auto other = same(*second, base) ? take(integer(1, context())) :
                            second->kind() == Kind::Power ? take(second->child(1)) :
                            take(divide(take(integer(1, context())), take(integer(2, context())), context()));
                        const auto q = other.number_properties();
                        const bool positive = !p->zero && !p->signbit && !q->zero && !q->signbit;
                        const auto count = conditions.size();
                        if (positive ? require_finite(base, formal, conditions) :
                            require_finite_nonzero(base, formal, conditions)) {
                            std::optional<Expression> first = factor;
                            auto rest = strip_factors(product, first, second);
                            if (!rest || require_finite(*rest, formal, conditions)) {
                                auto combined = take(power(std::move(base),
                                    take(add(std::move(exponent), std::move(other), context())), context()));
                                if (rest) combined = take(multiply(std::move(*rest), std::move(combined), context()));
                                return rewrite(combined, formal, conditions);
                            }
                        }
                        conditions.erase(conditions.begin() + count, conditions.end());
                    }
                }
            }
            if (factor.kind() == Kind::Multiply || factor.kind() == Kind::NaryMultiply)
                for (std::size_t i = 0; i < factor.child_count(); ++i)
                    if (auto combined = self(self, take(factor.child(i)))) return combined;
            return std::nullopt;
        };
        return find(find, product);
    }

    std::optional<Expression> circular_partner(const Expression &value, const Expression &factor) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.function() == Function::Sin || value.function() == Function::Cos)
            return value.function() != factor.function() && same(take(value.child(0)), take(factor.child(0))) ?
                std::optional<Expression>{value} : std::nullopt;
        if (value.kind() != Kind::Multiply && value.kind() != Kind::NaryMultiply) return std::nullopt;
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (auto partner = circular_partner(take(value.child(i)), factor)) return partner;
        return std::nullopt;
    }
    std::optional<Expression> circular_first(const Expression &value, const Expression &product) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.function() == Function::Sin || value.function() == Function::Cos)
            return circular_partner(product, value) ? std::optional<Expression>{value} : std::nullopt;
        if (value.kind() != Kind::Multiply && value.kind() != Kind::NaryMultiply) return std::nullopt;
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (auto first = circular_first(take(value.child(i)), product)) return first;
        return std::nullopt;
    }
    std::optional<Expression> strip_factors(const Expression &value, std::optional<Expression> &first,
                                           std::optional<Expression> &second) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!first && !second) return value;
        if (first && same(value, *first)) {
            first.reset();
            return std::nullopt;
        }
        if (second && same(value, *second)) {
            second.reset();
            return std::nullopt;
        }
        if (value.kind() == Kind::NaryMultiply) {
            std::optional<Expression> rest;
            bool changed = false;
            for (std::size_t i = 0; i < value.child_count(); ++i) {
                const auto child = take(value.child(i));
                auto factor = strip_factors(child, first, second);
                if (!changed && (!factor || !same(child, *factor))) {
                    changed = true;
                    for (std::size_t j = 0; j < i; ++j)
                        rest = rest ? take(multiply(*rest, take(value.child(j)), context())) : take(value.child(j));
                }
                if (changed && factor) rest = rest ? take(multiply(*rest, *factor, context())) : *factor;
            }
            return changed ? rest : std::optional<Expression>{value};
        }
        if (value.kind() != Kind::Multiply) return value;
        auto left = strip_factors(take(value.child(0)), first, second);
        auto right = strip_factors(take(value.child(1)), first, second);
        if (!left) return right;
        if (!right) return left;
        if (same(*left, take(value.child(0))) && same(*right, take(value.child(1)))) return value;
        return take(multiply(*left, *right, context()));
    }
    unsigned exponential_count(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.function() == Function::Exp) return 1;
        if (value.kind() != Kind::Multiply) return 0;
        const auto left = exponential_count(take(value.child(0)));
        return left >= 2 ? 2 : std::min(2U, left + exponential_count(take(value.child(1))));
    }
    std::optional<Expression> strip_exponentials(const Expression &value, std::optional<Expression> &argument) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.function() == Function::Exp) {
            const auto term = take(value.child(0));
            argument = argument ? take(add(*argument, term, context())) : term;
            return {};
        }
        if (value.kind() != Kind::Multiply) return value;
        auto left = strip_exponentials(take(value.child(0)), argument);
        auto right = strip_exponentials(take(value.child(1)), argument);
        if (!left) return right;
        if (!right) return left;
        if (same(*left, take(value.child(0))) && same(*right, take(value.child(1)))) return value;
        return take(multiply(*left, *right, context()));
    }

    std::optional<std::size_t> select_piecewise(const Expression &expression) {
        return take(lmcas::detail::select_piecewise(expression, execution_));
    }

    Facts piecewise_facts(const Expression &expression) {
        std::size_t first = 0;
        for (; first + 1 < expression.child_count(); first += 2) {
            const auto proof = lmcas::detail::piecewise_condition(take(expression.child(first + 1)), execution_);
            if (!proof) {
                if (proof.error().code != ErrorCode::Domain) throw proof.error();
                return {undefined, false};
            }
            if (proof.value() == Verdict::Undetermined) break;
            if (proof.value() == Verdict::Proven) return infer(take(expression.child(first)));
        }
        if (first + 1 >= expression.child_count())
            return expression.child_count() % 2 ? infer(take(expression.child(expression.child_count() - 1))) :
                Facts{undefined, false};
        unsigned values = 0;
        bool approximate = false;
        std::vector<Condition> path;
        const auto include_branch = [&](const Expression &value) {
            try {
                lmcas::detail::AssumptionScope selected(context(), path);
                Reasoning branch(context());
                const auto facts = branch.infer(value);
                values |= facts.values;
                approximate = approximate || facts.approximate;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::ConflictingRules) throw;
            }
        };
        for (std::size_t i = first; i + 1 < expression.child_count(); i += 2) {
            take(execution_.step());
            const auto condition = take(expression.child(i + 1));
            Verdict truth;
            try {
                lmcas::detail::AssumptionScope prefix(context(), path);
                Reasoning predicate(context());
                const auto proof = lmcas::detail::piecewise_condition(condition, execution_);
                if (!proof) {
                    if (proof.error().code != ErrorCode::Domain) throw proof.error();
                    return {values | undefined, approximate};
                }
                truth = proof.value();
                if (truth == Verdict::Undetermined &&
                    (predicate.property_facts(condition, Property::Defined).values & undefined))
                    values |= undefined;
            } catch (const Failure &failure) {
                if (failure.code == ErrorCode::ConflictingRules) return {values, approximate};
                throw;
            }
            if (truth != Verdict::Disproven) {
                path.push_back({condition, Property::Truth});
                include_branch(take(expression.child(i)));
                path.pop_back();
            }
            if (truth == Verdict::Proven) return {values, approximate};
            path.push_back({condition, Property::Truth, false});
        }
        if (expression.child_count() % 2) include_branch(take(expression.child(expression.child_count() - 1)));
        else {
            try {
                lmcas::detail::AssumptionScope remainder(context(), path);
                detail::ScopedFacts domain(context());
                values |= undefined;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::ConflictingRules) throw;
            }
        }
        return {values, approximate};
    }

    struct FractionForm {
        Expression numerator;
        std::optional<Expression> denominator;
    };
    Expression fraction_binary(Kind kind, const Expression &left, const Expression &right) {
        if (can_fold(kind, left, right)) return fold(kind, left, right);
        // Fraction projection has already certified finite operands and the
        // integer-power domain. Do not restart inference for each cross product.
        return take(lmcas::detail::make_compound(kind, {left, right}, 0, 0, 0, execution_));
    }
    std::optional<Expression> denominator_product(std::optional<Expression> left,
                                                  std::optional<Expression> right) {
        if (!left) return right;
        if (!right) return left;
        return fraction_binary(Kind::Multiply, *left, *right);
    }
    Expression numerator_product(Expression value, const std::optional<Expression> &factor) {
        return factor ? fraction_binary(Kind::Multiply, value, *factor) : std::move(value);
    }
    bool fraction_requirement(const Expression &value, Property property, std::vector<Condition> *conditions) {
        if (!conditions) return infer(value).is(property);
        return property == Property::Finite ? require_finite(value, true, *conditions) :
            require(value, property, true, *conditions);
    }
    // Finite nonzero denominators make a common numerator an equivalent zero test.
    std::optional<FractionForm> fraction_form(const Expression &value,
        std::vector<Condition> *conditions = nullptr, bool elementary = false) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (elementary && !value.precision() && value.function() &&
            fraction_requirement(value, Property::Finite, conditions)) {
            const auto function = *value.function();
            const auto argument = take(value.child(0));
            const auto call = [&](Function f) { return take(apply(f, argument, context())); };
            switch (function) {
            case Function::Expm1:
                return FractionForm{take(subtract(call(Function::Exp), take(integer(1, context())), context())),
                    std::nullopt};
            case Function::Log1p:
                return FractionForm{take(apply(Function::Ln,
                    take(add(take(integer(1, context())), argument, context())), context())), std::nullopt};
            case Function::Tan:
                return FractionForm{call(Function::Sin), call(Function::Cos)};
            case Function::Cot:
                return FractionForm{call(Function::Cos), call(Function::Sin)};
            case Function::Sec:
                return FractionForm{take(integer(1, context())), call(Function::Cos)};
            case Function::Csc:
                return FractionForm{take(integer(1, context())), call(Function::Sin)};
            case Function::Tanh:
                return fraction_form(take(divide(call(Function::Sinh), call(Function::Cosh), context())),
                    conditions, true);
            case Function::Sinh:
            case Function::Cosh: {
                const auto positive = call(Function::Exp);
                const auto negative = take(apply(Function::Exp, take(negate(argument, context())), context()));
                return FractionForm{take(lmcas::detail::binary(
                    function == Function::Sinh ? Kind::Subtract : Kind::Add,
                    positive, negative, execution_)), take(integer(2, context()))};
            }
            case Function::Log10:
                return FractionForm{call(Function::Ln),
                    take(apply(Function::Ln, take(integer(10, context())), context()))};
            case Function::Log:
                return FractionForm{call(Function::Ln),
                    take(apply(Function::Ln, take(value.child(1)), context()))};
            default: break;
            }
        }
        const auto kind = value.kind();
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
            kind != Kind::Divide && kind != Kind::Negate && kind != Kind::Power) {
            if (!fraction_requirement(value, Property::Finite, conditions)) return std::nullopt;
            return FractionForm{value, std::nullopt};
        }
        const auto left = take(value.child(0));
        auto a = fraction_form(left, conditions, elementary);
        if (!a) return std::nullopt;
        if (kind == Kind::Negate) {
            return FractionForm{take(negate(std::move(a->numerator), context())), std::move(a->denominator)};
        }
        const auto right = take(value.child(1));
        if (kind == Kind::Power) {
            const auto exponent = right.number_properties();
            if (conditions && exponent && exponent->integer && !right.precision() && exponent->zero) {
                if (!fraction_requirement(left, Property::Finite, conditions) ||
                    !fraction_requirement(left, Property::Nonzero, conditions)) return std::nullopt;
                return FractionForm{take(integer(1, context())), std::nullopt};
            }
            if (!exponent || !exponent->integer || right.precision() != 0 || exponent->zero) {
                if (!fraction_requirement(value, Property::Finite, conditions)) return std::nullopt;
                return FractionForm{value, std::nullopt};
            }
            if (!a->denominator && !exponent->signbit)
                return FractionForm{same(a->numerator, left) ? value :
                    fraction_binary(Kind::Power, a->numerator, right), std::nullopt};
            if (exponent->signbit && !fraction_requirement(left, Property::Nonzero, conditions)) return std::nullopt;
            const auto magnitude = exponent->signbit ? take(negate(right, context())) : right;
            auto numerator = fraction_binary(Kind::Power, a->numerator, magnitude);
            std::optional<Expression> denominator;
            if (a->denominator) denominator = fraction_binary(Kind::Power, *a->denominator, magnitude);
            if (exponent->signbit)
                return FractionForm{denominator ? std::move(*denominator) : take(integer(1, context())),
                                    std::move(numerator)};
            return FractionForm{std::move(numerator), std::move(denominator)};
        }
        auto b = fraction_form(right, conditions, elementary);
        if (!b) return std::nullopt;
        if (kind == Kind::Divide) {
            if (!fraction_requirement(right, Property::Finite, conditions) ||
                !fraction_requirement(right, Property::Nonzero, conditions)) return std::nullopt;
            auto numerator = numerator_product(std::move(a->numerator), b->denominator);
            auto denominator = denominator_product(std::move(a->denominator), std::move(b->numerator));
            return FractionForm{std::move(numerator), std::move(denominator)};
        }
        if (!a->denominator && !b->denominator)
            return FractionForm{same(a->numerator, left) && same(b->numerator, right) ? value :
                fraction_binary(kind, a->numerator, b->numerator), std::nullopt};
        if (kind == Kind::Multiply)
            return FractionForm{fraction_binary(kind, a->numerator, b->numerator),
                                denominator_product(std::move(a->denominator), std::move(b->denominator))};
        if (a->denominator && b->denominator && same(*a->denominator, *b->denominator))
            return FractionForm{fraction_binary(kind, a->numerator, b->numerator), std::move(a->denominator)};
        auto numerator = fraction_binary(kind, numerator_product(std::move(a->numerator), b->denominator),
                                        numerator_product(std::move(b->numerator), a->denominator));
        return FractionForm{std::move(numerator),
                            denominator_product(std::move(a->denominator), std::move(b->denominator))};
    }

    using Number = lmcas::detail::Number;
    const Number *scale_coefficient(const Expression &value) {
        const auto *number = lmcas::detail::number(value);
        return number && number->is_finite() && !number->is_approximate() ? number : nullptr;
    }
    Expression scale_basis(Expression value) {
        for (;;) {
            take(execution_.step());
            if (value.kind() == Kind::Negate) {
                value = take(value.child(0));
            } else if (value.kind() == Kind::Multiply) {
                const auto left = take(value.child(0)), right = take(value.child(1));
                if (scale_coefficient(left)) value = right;
                else if (scale_coefficient(right)) value = left;
                else break;
            } else if (value.kind() == Kind::Divide && scale_coefficient(take(value.child(1)))) {
                value = take(value.child(0));
            } else break;
        }
        return value;
    }
    std::optional<Number> proportional(const Expression &source, const Expression &target) {
        LMCAS_PROFILE_SCOPE(Proportional);
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (structural_hash(source) == structural_hash(target) && same(source, target))
            return take(Number::integer(1, execution_));
        if (source.kind() == Kind::Multiply && target.kind() == Kind::Multiply &&
            source.shape() == Shape{} && target.shape() == Shape{}) {
            const auto &left = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(source))->children;
            const auto &right = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(target))->children;
            if (structural_hash(left[0]) == structural_hash(right[1]) &&
                structural_hash(left[1]) == structural_hash(right[0]) &&
                same(left[0], right[1]) && same(left[1], right[0]))
                return take(Number::integer(1, execution_));
        }
        const auto *a = scale_coefficient(source), *b = scale_coefficient(target);
        if (a && b && !b->is_zero()) return take(Number::divide(*a, *b, execution_));
        if (source.kind() == Kind::Divide && target.kind() == Kind::Divide) {
            auto numerator = proportional(take(source.child(0)), take(target.child(0)));
            if (!numerator) return std::nullopt;
            auto denominator = proportional(take(source.child(1)), take(target.child(1)));
            if (denominator && !denominator->is_zero())
                return take(Number::divide(*numerator, *denominator, execution_));
            return std::nullopt;
        }
        if (source.kind() == Kind::Negate) {
            auto scale = proportional(take(source.child(0)), target);
            if (scale) return take(scale->negate(execution_));
            return std::nullopt;
        }
        if (target.kind() == Kind::Negate) {
            auto scale = proportional(source, take(target.child(0)));
            if (scale) return take(scale->negate(execution_));
            return std::nullopt;
        }
        for (bool reverse : {false, true}) {
            const auto &value = reverse ? target : source;
            if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide) continue;
            for (std::size_t i = 0; i < 2; ++i) {
                if (value.kind() == Kind::Divide && i == 0) continue;
                const auto coefficient = take(value.child(i));
                const auto *number = scale_coefficient(coefficient);
                if (!number || number->is_zero()) continue;
                const auto other = take(value.child(1 - i));
                auto scale = reverse ? proportional(source, other) : proportional(other, target);
                if (!scale) return std::nullopt;
                return (value.kind() == Kind::Divide) != reverse ?
                    take(Number::divide(*scale, *number, execution_)) :
                    take(Number::multiply(*scale, *number, execution_));
            }
        }
        if (source.kind() == target.kind() && (source.kind() == Kind::Add || source.kind() == Kind::Subtract)) {
            for (const bool reverse : {false, true}) {
                auto left = proportional(take(source.child(0)), take(target.child(reverse ? 1 : 0)));
                if (!left) continue;
                auto right = proportional(take(source.child(1)), take(target.child(reverse ? 0 : 1)));
                if (right && take(left->compare(*right, execution_)) == 0) {
                    if (reverse && source.kind() == Kind::Subtract)
                        return take(left->negate(execution_));
                    return left;
                }
            }
        }
        return std::nullopt;
    }
    bool zero_premise(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (const auto *number = lmcas::detail::number(value)) return number->is_zero();
        const auto matches = [&](const std::vector<Condition> &facts,
                                 const lmcas::detail::AssumptionScope *frame) {
            for (const auto &fact : facts) {
                take(execution_.step());
                if (!fact.scope && fact.truth && fact.property == Property::Zero &&
                    structural_hash(value) == structural_hash(fact.subject) &&
                    same(value, fact.subject) && visible(fact.subject, frame)) return true;
            }
            return false;
        };
        if (zero_facts_ && matches(*facts_, scoped_facts_.scope())) return true;
        for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.scope(); scope = scope->parent())
            if (scope->conditions() && matches(*scope->conditions(), scope)) return true;
        if (value.kind() == Kind::Negate) return zero_premise(take(value.child(0)));
        if (value.kind() == Kind::Power) {
            const auto exponent = take(value.child(1));
            const auto *number = lmcas::detail::number(exponent);
            if (number && number->is_finite() && number->is_integer() &&
                !number->is_negative() && !number->is_zero())
                return zero_premise(take(value.child(0)));
        }
        return false;
    }
    bool nonzero_factor(const Expression &source, const Expression &factor) {
        LMCAS_PROFILE_SCOPE(NonzeroFactor);
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (structural_hash(source) == structural_hash(factor) && same(source, factor)) return true;
        if (!source.shape() || source.shape()->kind != ShapeKind::Scalar) return false;
        const auto kind = source.kind();
        if (kind == Kind::Multiply || kind == Kind::Divide) {
            if (nonzero_factor(take(source.child(0)), factor) || nonzero_factor(take(source.child(1)), factor)) return true;
        } else if (kind == Kind::Negate) {
            if (nonzero_factor(take(source.child(0)), factor)) return true;
        } else if (kind == Kind::Power) {
            const auto exponent = take(source.child(1));
            const auto *number = lmcas::detail::number(exponent);
            if (number && number->is_finite() &&
                nonzero_factor(take(source.child(0)), factor)) return true;
        } else if ((source.function() == Function::Sqrt || source.function() == Function::Abs) &&
                   nonzero_factor(take(source.child(0)), factor)) return true;
        if (has_approximation(source) || has_approximation(factor)) return false;
        if (kind == Kind::Add || kind == Kind::Subtract) {
            const auto left = take(source.child(0)), right = take(source.child(1));
            if (zero_premise(left) && nonzero_factor(right, factor)) return true;
            if (zero_premise(right) && nonzero_factor(left, factor)) return true;
        }
        if ((kind == Kind::Add || kind == Kind::Subtract) &&
            (factor.kind() == Kind::Add || factor.kind() == Kind::Subtract)) {
            const auto bases = square_difference_bases(kind, take(source.child(0)), take(source.child(1)));
            if (bases) {
                for (const bool reverse : {false, true}) {
                    const auto left = proportional(bases->first, take(factor.child(reverse ? 1 : 0)));
                    if (!left || left->is_zero()) continue;
                    const auto right = proportional(bases->second, take(factor.child(reverse ? 0 : 1)));
                    if (right && (take(left->compare(*right, execution_)) == 0 ||
                        take(left->compare(take(right->negate(execution_)), execution_)) == 0)) return true;
                }
            }
        }
        const auto scale = proportional(source, factor);
        return scale && !scale->is_zero();
    }

    PolynomialShape polynomial_shape(const Expression &value) {
        LMCAS_PROFILE_SCOPE(PolynomialShape);
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        auto &entry = cached(value);
        if (entry.polynomial_shape) return *entry.polynomial_shape;
        PolynomialShape shape{0, false, value.kind() == Kind::Piecewise};
        if (const auto number = value.number_properties()) {
            shape.constant = !number->zero;
        } else {
            if (value.function()) shape.functions = std::uint64_t{1} << (static_cast<unsigned>(*value.function()) % 64);
            std::optional<PolynomialShape> first;
            for (std::size_t i = 0; i < value.child_count(); ++i) {
                const auto child = polynomial_shape(take(value.child(i)));
                shape.functions |= child.functions;
                shape.piecewise = shape.piecewise || child.piecewise;
                if (!i) first = child;
                if (value.kind() == Kind::Add || value.kind() == Kind::Subtract)
                    shape.constant = shape.constant || child.constant;
                else if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide)
                    shape.constant = i ? shape.constant && child.constant : child.constant;
            }
            if (first && (value.kind() == Kind::Power || value.kind() == Kind::Negate))
                shape.constant = first->constant;
        }
        entry.polynomial_shape = shape;
        return shape;
    }
    static constexpr std::uint64_t residue_prime = 65521;

    std::uint64_t residue_power(std::uint64_t base, std::uint64_t exponent) {
        std::uint64_t result = 1;
        while (exponent) {
            take(execution_.step());
            if (exponent & 1) result = result * base % residue_prime;
            exponent >>= 1;
            if (exponent) base = base * base % residue_prime;
        }
        return result;
    }
    std::uint64_t integer_residue(const Number &number, std::uint64_t modulus) {
        auto value = number.to_i64(execution_);
        if (!value) {
            if (value.error().code != ErrorCode::NumericalRange) throw value.error();
            auto parts = take(Number::integer_divmod(number, take(Number::unsigned_integer(modulus, execution_)),
                                                    execution_));
            value = parts[1].to_i64(execution_);
        }
        const auto remainder = take(value) % static_cast<std::int64_t>(modulus);
        return static_cast<std::uint64_t>(remainder < 0 ?
            remainder + static_cast<std::int64_t>(modulus) : remainder);
    }
    std::optional<std::uint64_t> polynomial_residue(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        auto &entry = cached(value);
        if (entry.residue_computed) return entry.polynomial_residue;
        entry.polynomial_residue = [&]() -> std::optional<std::uint64_t> {
            if (value.precision() || value.quantity()) return {};
            if (const auto *number = lmcas::detail::number(value)) {
                if (!number->is_finite()) return {};
                if (number->is_integer()) return integer_residue(*number, residue_prime);
                auto parts = take(number->rational_parts(execution_));
                const auto denominator = integer_residue(parts[1], residue_prime);
                if (!denominator) return {};
                return integer_residue(parts[0], residue_prime) *
                    residue_power(denominator, residue_prime - 2) % residue_prime;
            }
            if (value.kind() == Kind::Symbol) return structural_hash(value) % residue_prime;
            // Expansion keeps function calls as atoms after expanding their arguments.
            if (value.function()) {
                if (value.function() == Function::Sqrt) {
                    // Root arguments already have polynomial residues; their
                    // algebraic relation is checked in the common radical basis.
                    const auto argument = polynomial_residue(take(value.child(0)));
                    if (!argument) return {};
                    return ((static_cast<std::uint64_t>(Function::Sqrt) + 1) * 257 + *argument) % residue_prime;
                }
                if (value.child_count() == 1) {
                    const auto argument = take(value.child(0));
                    const auto *number = lmcas::detail::number(argument);
                    if (number && number->is_finite() && !number->is_approximate())
                        return structural_hash(value) % residue_prime;
                }
                const auto *expanded = expanded_hypothesis(value);
                if (!expanded) return {};
                if (!expanded->function()) return polynomial_residue(*expanded);
                if (expanded->child_count() == 1 && lmcas::detail::number(take(expanded->child(0))))
                    return structural_hash(*expanded) % residue_prime;
                auto residue = static_cast<std::uint64_t>(*expanded->function()) + 1;
                for (std::size_t i = 0; i < expanded->child_count(); ++i) {
                    const auto child = polynomial_residue(take(expanded->child(i)));
                    if (!child) return {};
                    residue = (residue * 257 + *child) % residue_prime;
                }
                return residue;
            }
            const auto kind = value.kind();
            if (kind != Kind::Negate && (kind < Kind::Add || kind > Kind::Power)) return {};
            const auto left = polynomial_residue(take(value.child(0)));
            if (!left) return {};
            if (kind == Kind::Negate) return (residue_prime - *left) % residue_prime;
            if (kind == Kind::Power) {
                const auto exponent = take(value.child(1));
                const auto *number = lmcas::detail::number(exponent);
                if (!number || !number->is_finite() || !number->is_integer() || number->is_approximate())
                    return {};
                if (!*left) return !number->is_zero() && !number->is_negative() ?
                    std::optional<std::uint64_t>(0) : std::nullopt;
                return residue_power(*left, integer_residue(*number, residue_prime - 1));
            }
            const auto right = polynomial_residue(take(value.child(1)));
            if (!right) return {};
            switch (kind) {
            case Kind::Add: return (*left + *right) % residue_prime;
            case Kind::Subtract: return (*left + residue_prime - *right) % residue_prime;
            case Kind::Multiply: return *left * *right % residue_prime;
            case Kind::Divide:
                if (!*right) return {};
                return *left * residue_power(*right, residue_prime - 2) % residue_prime;
            default: return {};
            }
        }();
        entry.residue_computed = true;
        return entry.polynomial_residue;
    }
    const Expression *expanded_hypothesis(const Expression &value) {
        LMCAS_PROFILE_SCOPE(ExpandedHypothesis);
        auto &entry = cached(value);
        if (!entry.expanded) {
            entry.expanded = true;
            auto expanded = algebra::expand(value, context());
            if (!expanded) {
                if (expanded.error().code == ErrorCode::Domain) return nullptr;
                throw expanded.error();
            }
            if (expanded.value().conditions().empty()) entry.expansion = expanded.value().expression();
        }
        return entry.expansion ? &*entry.expansion : nullptr;
    }
    bool same_polynomial(const Expression &left, const Expression &right,
                         const lmcas::detail::AssumptionScope *frame) {
        LMCAS_PROFILE_SCOPE(SamePolynomial);
        if (!left.child_count() || !right.child_count()) return false;
        const auto a_shape = polynomial_shape(left), b_shape = polynomial_shape(right);
        if (a_shape.piecewise || b_shape.piecewise ||
            a_shape.functions != b_shape.functions || a_shape.constant != b_shape.constant) return false;
        if (has_approximation(left) || has_approximation(right) || !visible(right, frame)) return false;
        struct Match {
            const Context *context;
            const Expression *subject;
            const Match *parent;
        };
        static thread_local const Match *current_match = nullptr;
        for (auto match = current_match; match; match = match->parent)
            if (match->context == &context() &&
                (lmcas::detail::ExpressionAccess::get(*match->subject) == lmcas::detail::ExpressionAccess::get(right) ||
                 (structural_hash(*match->subject) == structural_hash(right) &&
                  take(lmcas::detail::structural_equal(*match->subject, right, execution_))))) return false;
        // Nested expansion queries share the current hypothesis dependency chain.
        struct Guard {
            bool &active;
            const Match *&current;
            Match match;
            Guard(bool &value, const Match *&current, Context &context, const Expression &subject)
                : active(value), current(current), match{&context, &subject, current} {
                active = true;
                current = &match;
            }
            ~Guard() { current = match.parent; active = false; }
        } guard(matching_hypothesis_, current_match, context(), right);
        // A common radical basis gives domain premises the same exact
        // polynomial certificate as ordinary expressions.
        const auto a_residue = polynomial_residue(left), b_residue = polynomial_residue(right);
        const bool different = a_residue && b_residue && a_residue != b_residue;
        const auto sqrt_mask = std::uint64_t{1} << (static_cast<unsigned>(Function::Sqrt) % 64);
        if (different && !(a_shape.functions & sqrt_mask)) return false;
        if (!is(right, Property::Finite)) return false;
        if (!different) {
            const auto *a = expanded_hypothesis(left), *b = expanded_hypothesis(right);
            if (a && b && equal(*a, *b)) return true;
        }
        if (!(a_shape.functions & sqrt_mask)) return false;
        std::vector<Radical> radicals;
        auto a = rational_radicals(left, radicals), b = rational_radicals(right, radicals);
        if (same(left, a) && same(right, b)) return false;
        std::vector<Condition> conditions;
        const auto difference = take(lmcas::detail::make_compound(
            Kind::Subtract, {a, b}, 0, 0, 0, execution_));
        const auto numerator = cleared_numerator(difference);
        const auto expanded = take(algebra::expand(numerator ? *numerator : difference, context()));
        if (!expanded.conditions().empty()) return false;
        const auto normalized = rewrite(expanded.expression(), true, conditions);
        return conditions.empty() && number_is(normalized, 0);
    }
    bool visible(const Expression &expression, const lmcas::detail::AssumptionScope *frame = nullptr) {
        if (!frame) frame = scoped_facts_.base_scope();
        const auto *current = lmcas::detail::AssumptionScope::current(context());
        auto scope = current;
        while (scope != frame && !scope->variable()) scope = scope->parent();
        if (scope == frame) return true;
        auto &entry = cached(expression);
        if (entry.visible && entry.visibility_scope == current && entry.visibility_frame == frame)
            return *entry.visible;
        entry.visibility_scope = current;
        entry.visibility_frame = frame;
        for (; scope != frame; scope = scope->parent())
            if (scope->variable() &&
                take(lmcas::detail::occurs_free(expression, *scope->variable(), execution_))) {
                entry.visible = false;
                return false;
            }
        entry.visible = true;
        return true;
    }

    bool visible(const Condition &condition) {
        if (!condition.scope) return visible(condition.subject);
        const auto *frame = scoped_facts_.base_scope();
        for (auto scope = lmcas::detail::AssumptionScope::current(context());
             scope != frame; scope = scope->parent())
            if (scope->variable() &&
                take(detail::condition_occurs_free(condition, *scope->variable(), execution_))) return false;
        return true;
    }

    std::optional<Expression> shifted_gamma(const Expression &a, const Expression &b,
                                            bool formal, std::vector<Condition> &conditions) {
        const auto left = take(a.child(0)), right = take(b.child(0));
        if (scale_coefficient(left) && scale_coefficient(right))
            return take(lmcas::detail::gamma_ratio(a, b, execution_));
        if (!formal && !is(a, Property::Finite) && !is(b, Property::Finite)) return {};
        const auto *difference = expanded_hypothesis(take(subtract(left, right, context())));
        const auto *shift = difference ? scale_coefficient(*difference) : nullptr;
        if (!shift || !shift->is_integer()) return {};
        // Regularity at the lower argument excludes poles and zero factors
        // throughout its forward recurrence, including the other endpoint.
        const bool inverse = shift->is_negative();
        if (!require_finite(inverse ? a : b, formal, conditions)) return {};
        const auto &base = inverse ? left : right;
        const auto count = take(lmcas::detail::gamma_shift_count(*shift, execution_));
        if (!count) return take(integer(1, context()));
        const auto product = [&](auto &self, std::size_t start, std::size_t size) -> Expression {
            Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            take(execution_.step());
            if (size == 1) {
                if (!start) return base;
                auto offset = take(lmcas::detail::make_number(Number::unsigned_integer(start, execution_), execution_));
                return take(add(base, std::move(offset), context()));
            }
            const auto half = size / 2;
            return take(multiply(self(self, start, half), self(self, start + half, size - half), context()));
        };
        auto result = product(product, 0, count);
        if (inverse) return take(divide(take(integer(1, context())), std::move(result), context()));
        return result;
    }

    std::optional<int> shift_order(const Expression &expression, const Expression &premise) {
        const Expression *left = &expression, *right = &premise;
        const lmcas::detail::Number *a = nullptr, *b = nullptr;
        bool subtract_a = false, subtract_b = false;
        const auto split = [](const Expression &value, const Expression *&base,
                              const lmcas::detail::Number *&offset, bool &subtract) {
            if (value.kind() != Kind::Add && value.kind() != Kind::Subtract) return;
            const auto &children = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(value))->children;
            offset = lmcas::detail::number(children[1]);
            if (offset) {
                base = &children[0];
                subtract = value.kind() == Kind::Subtract;
            } else if (value.kind() == Kind::Add) {
                offset = lmcas::detail::number(children[0]);
                if (offset) base = &children[1];
            }
        };
        split(expression, left, a, subtract_a);
        split(premise, right, b, subtract_b);
        if ((!a && !b) || (a && (!a->is_finite() || a->is_approximate())) ||
            (b && (!b->is_finite() || b->is_approximate())) || !same(*left, *right)) return {};
        if (!a || a->is_zero())
            return !b || b->is_zero() ? 0 : b->is_negative() != subtract_b ? 1 : -1;
        if (!b || b->is_zero()) return a->is_negative() != subtract_a ? -1 : 1;
        const auto order = subtract_a == subtract_b ? take(a->compare(*b, execution_)) :
            take(a->compare(take(b->negate(execution_)), execution_));
        return subtract_a ? -order : order;
    }

    bool has_approximation(const Expression &expression) {
        take(execution_.step());
        return lmcas::detail::ExpressionAccess::get(expression)->has_approximation;
    }

    const Outcome<Result> &evaluate_binding(const Expression &expression) {
        take(execution_.step());
        const auto hash = structural_hash(expression);
        const auto range = evaluated_bindings_.equal_range(hash);
        for (auto entry = range.first; entry != range.second; ++entry)
            if (same(expression, entry->second.expression)) return entry->second.result;
        struct Active {
            const Context *context;
            const Expression *expression;
            const Active *parent;
        };
        static thread_local const Active *active = nullptr;
        for (auto frame = active; frame; frame = frame->parent)
            if (frame->context == &context() && same(expression, *frame->expression)) {
                // An assertion about this binding can be used while its outer
                // evaluation is pending, but cannot recursively supply a value.
                auto pending = detail::SemanticAccess::result(ResultKind::Unevaluated, expression, {});
                return evaluated_bindings_.emplace(
                    hash, EvaluatedBinding{expression, std::move(pending)})->second.result;
            }
        struct Guard {
            const Active *&slot;
            Active frame;
            ~Guard() { slot = frame.parent; }
        } guard{active, {&context(), &expression, active}};
        active = &guard.frame;
        auto result = [&]() -> Outcome<Result> {
            if (expression.kind() == Kind::Transform) {
                auto transformed = analysis::evaluate_transform(expression, context());
                if (!transformed) return transformed.error();
                if (!transformed.value()) return detail::SemanticAccess::result(ResultKind::Unevaluated, expression, {});
                auto &answer = *transformed.value();
                std::vector<Condition> conditions;
                const auto retain = [&](const std::vector<Condition> &premises) {
                    for (const auto &condition : premises) {
                        const auto proof = take(query(condition, context()));
                        if (proof.verdict() == Verdict::Disproven)
                            throw Failure{ErrorCode::Domain, "transform condition or convergence region is false"};
                        if (proof.verdict() == Verdict::Undetermined)
                            append(conditions, condition.subject, condition.property, condition.truth, condition.scope);
                        for (const auto &premise : proof.conditions())
                            append(conditions, premise.subject, premise.property, premise.truth, premise.scope);
                    }
                };
                retain(answer.conditions);
                retain(answer.region);
                const auto kind = conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
                return detail::SemanticAccess::result(kind, std::move(answer.value), std::move(conditions));
            }
            if (expression.kind() == Kind::Quantifier) {
                const auto truth = relations::truth(expression, context());
                if (!truth) return truth.error();
                if (truth.value().verdict() == Verdict::Undetermined)
                    return detail::SemanticAccess::result(ResultKind::Unevaluated, expression, {});
                return detail::SemanticAccess::result(ResultKind::Value,
                    take(integer(truth.value().verdict() == Verdict::Proven ? 1 : 0, context())), {});
            }
            if (expression.kind() == Kind::SetBuilder) {
                auto normalized = sets::normalize(expression, context());
                if (!normalized) return normalized.error();
                if (!normalized.value()) return detail::SemanticAccess::result(ResultKind::Unevaluated, expression, {});
                return detail::SemanticAccess::result(ResultKind::Value, std::move(*normalized.value()), {});
            }
            return expression.kind() == Kind::Integral ? calculus::integrate(expression, context()) :
                expression.kind() == Kind::Limit ? lmcas::detail::limit_value(expression, context()) :
                expression.kind() == Kind::Summation ? analysis::sum(expression, context()) :
                expression.kind() == Kind::Product ? analysis::product(expression, context()) :
                calculus::differentiate(expression, context());
        }();
        return evaluated_bindings_.emplace(hash, EvaluatedBinding{expression, std::move(result)})->second.result;
    }

    Expression rewrite_binding(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
        if (expression.kind() == Kind::Quantifier || expression.kind() == Kind::SetBuilder) {
            const auto &evaluated = evaluate_binding(expression);
            if (!evaluated) throw evaluated.error();
            if (evaluated.value().kind() == ResultKind::Value) return evaluated.value().expression();
        }
        if (expression.kind() == Kind::Primitive) {
            if (property_facts(expression, Property::Defined).values == undefined)
                throw Failure{ErrorCode::Domain, "primitive is outside its domain"};
            return expression;
        }
        auto outside = rewrite(take(expression.child(1)), formal, conditions);
        auto upper = expression.child_count() == 3 ?
            std::optional<Expression>(rewrite(take(expression.child(2)), formal, conditions)) : std::nullopt;
        const auto *variable = lmcas::detail::binding_variable(expression);
        auto body = take(expression.child(0));
        if (expression.kind() != Kind::Summation && expression.kind() != Kind::Product) {
            lmcas::detail::AssumptionScope scope(context(), *variable, expression.binding_scope()->domain);
            Reasoning scoped(context());
            std::vector<Condition> local;
            body = scoped.rewrite(body, false, local);
        }
        auto rebuilt = expression;
        if (!same(body, take(expression.child(0))) || !same(outside, take(expression.child(1))) ||
            (upper && !same(*upper, take(expression.child(2))))) {
            if (upper) {
                std::vector<Expression> children;
                children.reserve(3);
                children.push_back(std::move(body));
                children.push_back(std::move(outside));
                children.push_back(std::move(*upper));
                rebuilt = take(lmcas::detail::rebuild_structure(expression, std::move(children), execution_));
            } else {
                rebuilt = take(lmcas::detail::rebuild_structure(
                    expression, {std::move(body), std::move(outside)}, execution_));
            }
        }
        const auto &evaluated = evaluate_binding(rebuilt);
        if (!evaluated) throw evaluated.error();
        if (property_facts(rebuilt, Property::Defined).values == undefined)
            throw Failure{ErrorCode::Domain, "expression is undefined"};
        const auto &result = evaluated.value();
        if (result.kind() == ResultKind::Unevaluated) return rebuilt;
        if (!result.conditions().empty()) {
            if (!formal) return rebuilt;
            for (const auto &condition : result.conditions()) {
                if (!visible(condition)) return rebuilt;
                if (take(detail::condition_occurs_free(condition, *variable, execution_))) {
                    bool free_outside = false;
                    for (std::size_t i = 1; i < rebuilt.child_count() && !free_outside; ++i)
                        free_outside = take(lmcas::detail::occurs_free(take(rebuilt.child(i)), *variable, execution_));
                    if (!free_outside) return rebuilt;
                }
            }
            for (const auto &condition : result.conditions())
                append(conditions, condition.subject, condition.property, condition.truth, condition.scope);
        }
        return result.expression();
    }

    bool same_target(const Expression &left, const Expression &right) {
        if (left.function() != right.function()) return false;
        const auto *left_variable = lmcas::detail::binding_variable(left);
        const auto *right_variable = lmcas::detail::binding_variable(right);
        if (left_variable || right_variable)
            return left_variable && right_variable && left.binding_scope()->domain == right.binding_scope()->domain &&
                left.limit_direction() == right.limit_direction() && left.transform_type() == right.transform_type() &&
                left.quantifier_type() == right.quantifier_type() && same(*left_variable, *right_variable);
        const auto *a = left.symbolic_function(), *b = right.symbolic_function();
        if (!a || !b) return a == b;
        if (a->arity() != b->arity() || a->name().size() != b->name().size()) return false;
        take(execution_.step(a->name().size()));
        return same_structure(*a, *b);
    }

    Cached &cached(const Expression &expression) {
        take(execution_.step());
        if (!expression) throw Failure{ErrorCode::InvalidArgument, "moved-from expression"};
        const auto hash = structural_hash(expression);
        const auto range = cache_.equal_range(hash);
        for (auto entry = range.first; entry != range.second; ++entry) {
            take(execution_.step());
            if (same(expression, entry->second.expression)) return entry->second;
        }
        return cache_.emplace(hash,
            Cached{expression, {}, {}, false, {}, {}, false, {}, nullptr, nullptr, {}, {}})->second;
    }

    Verdict positive_real_part(const Expression &expression) {
        const auto facts = infer(expression);
        if (facts.is(Property::Real)) return verdict(facts.values, Property::Positive);
        if (expression.kind() == Kind::Complex)
            return verdict(property_facts(take(expression.child(0)), Property::Positive).values, Property::Positive);
        return Verdict::Undetermined;
    }

    Facts infer_value(const Expression &expression) {
        LMCAS_PROFILE_SCOPE(InferValue);
        const auto *node = lmcas::detail::ExpressionAccess::get(expression);
        if (expression.kind() == Kind::Piecewise) return piecewise_facts(expression);
        if (const auto *info = expression.quantity()) {
            take(lmcas::detail::validate_quantity_info(*info, execution_));
            return infer(take(expression.child(0)));
        }
        if (node->has_quantity) {
            auto dimension = units::dimension_of(expression, context());
            if (!dimension) {
                if (dimension.error().code == ErrorCode::Domain)
                    return {undefined, expression.precision() != 0};
                throw dimension.error();
            }
            if (!dimension.value()) return {all, expression.precision() != 0};
        }
        const auto properties = expression.number_properties();
        if (properties) {
            unsigned values = zero;
            if (!properties->finite)
                values = properties->signbit ? negative_infinity : positive_infinity;
            else if (!properties->zero)
                values = properties->signbit ? (properties->integer ? negative_integer : negative_fraction)
                                             : (properties->integer ? positive_integer : positive_fraction);
            return {values, expression.precision() != 0};
        }
        if (const auto *root = lmcas::detail::algebraic(expression)) {
            const auto &facts = root->properties();
            if (!facts.real) return {nonreal, false};
            if (!facts.sign) return {zero, false};
            return {facts.sign < 0 ? (facts.integer ? negative_integer : negative_fraction) :
                (facts.integer ? positive_integer : positive_fraction), false};
        }
        if (expression.kind() == Kind::Symbol) {
            for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.base_scope(); scope = scope->parent())
                if (scope->variable() && same(expression, *scope->variable()))
                    return {scope->domain() == BindingDomain::Integer ? integral :
                        scope->domain() == BindingDomain::Real ? real :
                        scope->domain() == BindingDomain::Value ? defined : finite, false};
            return {expression.symbol_domain() == SymbolDomain::Value ? defined : finite, false};
        }
        if (expression.kind() == Kind::NaryAdd || expression.kind() == Kind::NaryMultiply) {
            auto children = take(lmcas::detail::map_children(
                lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(expression))->children,
                [](const Expression &child) -> Outcome<Expression> { return child; }));
            auto result = take(lmcas::detail::evaluate_nary(expression.kind(), std::move(children), execution_));
            if (result.kind() != Kind::NaryAdd && result.kind() != Kind::NaryMultiply) return infer(result);
            bool finite_children = true, defined_children = true;
            for (std::size_t i = 0; i < expression.child_count(); ++i) {
                const auto child = infer(take(expression.child(i)));
                if (child.values == undefined) return {undefined, has_approximation(expression)};
                finite_children = finite_children && child.is(Property::Finite);
                defined_children = defined_children && child.is(Property::Defined);
            }
            return {finite_children ? finite :
                (defined_children && expression.shape() && expression.shape()->kind != ShapeKind::Scalar ? defined : all),
                has_approximation(expression)};
        }
        if (expression.kind() == Kind::Quantifier) {
            const auto domain = take(lmcas::detail::proposition_defined(expression, context()));
            return {domain == Verdict::Proven ? defined : domain == Verdict::Disproven ? undefined : all,
                has_approximation(expression)};
        }
        if (expression.kind() == Kind::SetBuilder) {
            const auto &evaluated = evaluate_binding(expression);
            if (!evaluated) {
                if (evaluated.error().code == ErrorCode::Domain) return {undefined, false};
                throw evaluated.error();
            }
            if (evaluated.value().kind() == ResultKind::Value &&
                !same(expression, evaluated.value().expression()))
                return infer(evaluated.value().expression());
            auto domain = infer(take(expression.child(1)));
            lmcas::detail::AssumptionScope scope(context(), *lmcas::detail::binding_variable(expression), BindingDomain::Value);
            Reasoning scoped(context());
            const auto predicate = scoped.infer(take(expression.child(0)));
            if (domain.values == undefined || predicate.values == undefined) return {undefined, has_approximation(expression)};
            return {(domain.values & undefined) || (predicate.values & undefined) ? all : defined,
                has_approximation(expression)};
        }
        if (expression.kind() == Kind::Primitive) {
            const auto point = infer(take(expression.child(1)));
            const auto property = expression.binding_scope()->domain == BindingDomain::Real ?
                Property::Real : Property::Finite;
            if (verdict(point.values, property) == Verdict::Disproven)
                return {undefined, has_approximation(expression)};
            return {undefined | finite, has_approximation(expression)};
        }
        if (expression.binding_scope()) {
            const auto &evaluated = evaluate_binding(expression);
            if (!evaluated) {
                if (evaluated.error().code == ErrorCode::Domain) return {undefined, false};
                throw evaluated.error();
            }
            const auto &result = evaluated.value();
            if (result.kind() == ResultKind::Value && result.conditions().empty() &&
                !same(expression, result.expression()))
                return infer(result.expression());
            return {all, has_approximation(expression)};
        }
        if (expression.shape() && expression.shape()->kind == ShapeKind::Proposition) {
            const auto domain = take(lmcas::detail::proposition_defined(expression, context()));
            return {domain == Verdict::Proven ? defined : domain == Verdict::Disproven ? undefined : all,
                    expression.precision() != 0};
        }
        if (expression.symbolic_function()) {
            Facts result{expression.symbolic_function()->result_domain() == SymbolDomain::Value ? all : undefined | finite, false};
            for (std::size_t i = 0; i < expression.child_count(); ++i) {
                const auto child = infer(take(expression.child(i)));
                result.approximate = result.approximate || child.approximate;
                if (child.values == undefined) result.values = undefined;
            }
            return result;
        }
        if (!expression.shape() || expression.shape()->kind != ShapeKind::Scalar) {
            unsigned values = expression.shape() ? defined : all;
            bool approximate = expression.precision() != 0;
            for (std::size_t i = 0; i < expression.child_count(); ++i) {
                const auto child = infer(take(expression.child(i)));
                approximate = approximate || child.approximate;
                if (child.values == undefined) values = undefined;
                else if (child.values & undefined) values |= undefined;
                if (expression.kind() == Kind::Interval) {
                    const auto endpoint = verdict(child.values, Property::ExtendedReal);
                    if (endpoint == Verdict::Disproven) values = undefined;
                    else if (endpoint == Verdict::Undetermined) values |= undefined;
                }
                if (expression.kind() == Kind::Divide && i == 1) {
                    const auto divisor = verdict(child.values, Property::Nonzero);
                    if (divisor == Verdict::Disproven) values = undefined;
                    else if (divisor == Verdict::Undetermined) values |= undefined;
                }
            }
            return {values, approximate};
        }
        const auto a_expression = take(expression.child(0));
        const auto a = infer(a_expression);
        if (expression.kind() == Kind::Call)
            return expression.child_count() == 1 && *expression.function() != Function::Max &&
                *expression.function() != Function::Min ? call_facts(*expression.function(), a_expression, a) :
                call_facts(expression);
        if (expression.kind() == Kind::Negate) {
            unsigned values = a.values & (undefined | nonreal | zero);
            if (a.values & negative_integer) values |= positive_integer;
            if (a.values & negative_fraction) values |= positive_fraction;
            if (a.values & positive_integer) values |= negative_integer;
            if (a.values & positive_fraction) values |= negative_fraction;
            if (a.values & negative_infinity) values |= positive_infinity;
            if (a.values & positive_infinity) values |= negative_infinity;
            return {values, a.approximate};
        }
        if (expression.kind() == Kind::Approximate || expression.kind() == Kind::RoundResult) {
            // Rounding may turn a nonzero value into zero or a fraction into an integer.
            unsigned values = a.values & (undefined | nonreal | zero | infinite);
            if (a.values & negative) values |= negative | zero;
            if (a.values & positive) values |= positive | zero;
            return {values, true};
        }
        const auto b_expression = take(expression.child(1));
        const auto b = infer(b_expression);
        if ((expression.kind() == Kind::Divide && b.values == zero) ||
            (expression.kind() == Kind::Power && a.values == zero &&
             (b.values & ~(zero | negative | undefined)) == 0))
            return {undefined, a.approximate || b.approximate};
        if (expression.kind() == Kind::Power) {
            const auto *base = lmcas::detail::number(a_expression);
            const auto *exponent = lmcas::detail::number(b_expression);
            if (base && exponent) {
                const auto result = take(lmcas::detail::extended_power_class(*base, *exponent, execution_));
                if (result != lmcas::detail::ExtendedResult::Finite)
                    return {extended_values(result), a.approximate || b.approximate};
            }
        }
        if (!a.approximate && !b.approximate && !((a.values | b.values) & infinite) &&
            expression.kind() != Kind::Power && can_fold(expression.kind(), a_expression, b_expression))
            return infer(fold(expression.kind(), a_expression, b_expression));
        if (a.values == undefined || b.values == undefined) return {undefined, a.approximate || b.approximate};
        unsigned values = 0;
        if ((expression.kind() == Kind::Add || expression.kind() == Kind::Subtract ||
             expression.kind() == Kind::Multiply) &&
            (a.values & defined) == finite && (b.values & defined) == finite) {
            values = finite;
        } else {
            for (unsigned av = nonreal; av <= positive_infinity; av <<= 1U)
                if (a.values & av)
                    for (unsigned bv = nonreal; bv <= positive_infinity; bv <<= 1U)
                        if (b.values & bv) values |= binary_values(expression.kind(), av, bv, a_expression, b_expression);
        }
        if ((a.values | b.values) & undefined) values |= undefined;
        const bool approximate = a.approximate || b.approximate;
        if (!approximate &&
            (expression.kind() == Kind::Subtract || expression.kind() == Kind::Divide) && same(a_expression, b_expression)) {
            values = a.values & (undefined | infinite) ? undefined : 0;
            if (expression.kind() == Kind::Subtract) {
                if (a.values & finite) values |= zero;
            } else {
                if (a.values & zero) values |= undefined;
                if (a.values & (finite & ~zero)) values |= positive_integer;
            }
        } else if (!approximate && expression.kind() == Kind::Subtract &&
                   a.is(Property::Finite) && b.is(Property::Finite) &&
                   (lmcas::detail::algebraic(a_expression) || lmcas::detail::algebraic(b_expression))) {
            // Numeric identity compares closed values, not symbolic inequivalence.
            const auto identity = take(lmcas::detail::numeric_identity(a_expression, b_expression, execution_));
            if (identity) values = *identity ? zero : values & ~zero;
        }
        if (!approximate && expression.kind() == Kind::Multiply && same(a_expression, b_expression) && a.is(Property::Real)) {
            values &= undefined;
            if (a.values & zero) values |= zero;
            if (a.values & (real & ~zero)) values |= a.is(Property::Integer) ? positive_integer : positive;
        }
        if (!approximate && (values & zero) && (values & ~zero) &&
            (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract) &&
            a.is(Property::Finite) && b.is(Property::Finite)) {
            // Factoring exposes the premises on both sides of a quadratic interval.
            if (const auto factored = square_difference(expression.kind(), a_expression, b_expression))
                values &= factored->values;
        }
        if (!approximate && expression.kind() == Kind::Subtract)
            if (const auto ordered = exponential_difference(a_expression, b_expression))
                values &= ordered->values;
        if (!approximate && (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract)) {
            const Expression *call = nullptr;
            if ((expression.kind() == Kind::Add && number_is(b_expression, 1)) ||
                (expression.kind() == Kind::Subtract && number_is(b_expression, -1)))
                call = &a_expression;
            else if (expression.kind() == Kind::Add && number_is(a_expression, 1))
                call = &b_expression;
            if (call && (call->function() == Function::LambertW || call->function() == Function::LambertWMinusOne)) {
                const auto argument = take(call->child(0));
                if (const auto sign = lambert_offset_sign(*call->function(), argument, infer(argument)))
                    values &= *sign;
            }
        }
        if (!approximate && (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract) &&
            (values & zero) && (values & ~zero) && a.is(Property::Real) && b.is(Property::Real)) {
            const auto angle = take(lmcas::detail::circular_angle_combination(
                expression.kind(), a_expression, b_expression, execution_));
            if (angle) values &= angle->is_zero() ? zero : angle->is_negative() ? negative : positive;
        }
        if (approximate && values != undefined && expression.kind() != Kind::Complex) {
            if (values & negative) values |= negative | zero;
            if (values & positive) values |= positive | zero;
            if (values & nonreal) values |= finite;
        }
        return {values, approximate};
    }

    std::optional<unsigned> lambert_offset_sign(Function function, const Expression &argument, Facts input) {
        if (input.approximate || !input.is(Property::Real)) return {};
        if (function == Function::LambertW &&
            (input.values & ~(zero | positive)) == 0) return positive;
        if (function == Function::LambertWMinusOne &&
            !is(take(negate(argument, context())), Property::Positive)) return {};
        const auto edge = take(apply(Function::Exp, take(integer(-1, context())), context()));
        const auto margin = infer(take(add(argument, edge, context())));
        if (margin.is(Property::Positive))
            return function == Function::LambertW ? positive : negative;
        if (margin.values == zero) return zero;
        return {};
    }

    std::optional<Facts> exponential_difference(const Expression &a, const Expression &b) {
        if (a.function() != Function::Exp && b.function() != Function::Exp) return {};
        if (a.function() != Function::Exp && !number_is(a, 1)) return {};
        if (b.function() != Function::Exp && !number_is(b, 1)) return {};
        const auto left = a.function() == Function::Exp ? take(a.child(0)) : take(integer(0, context()));
        const auto right = b.function() == Function::Exp ? take(b.child(0)) : take(integer(0, context()));
        if (!is(left, Property::Real) || !is(right, Property::Real)) return {};
        const auto difference = infer(take(subtract(left, right, context())));
        unsigned signs = difference.values & zero;
        if (difference.values & negative) signs |= negative;
        if (difference.values & positive) signs |= positive;
        return Facts{signs, false};
    }

    std::optional<std::pair<Expression, Expression>> square_difference_bases(
        Kind kind, Expression a, Expression b) {
        LMCAS_PROFILE_SCOPE(SquareDifferenceBases);
        bool negative_a = false, negative_b = kind == Kind::Subtract;
        const auto root = [&](Expression term, bool &negative) -> std::optional<Expression> {
            if (term.kind() == Kind::Negate) {
                negative = !negative;
                term = take(term.child(0));
            } else if (term.kind() == Kind::Multiply) {
                const auto left = take(term.child(0)), right = take(term.child(1));
                if (number_is(left, -1) || number_is(right, -1)) {
                    negative = !negative;
                    term = number_is(left, -1) ? right : left;
                }
            }
            if (term.kind() == Kind::Power && number_is(take(term.child(1)), 2))
                return take(term.child(0));
            if (term.kind() == Kind::Power) {
                const auto exponent = take(term.child(1));
                const auto *number = lmcas::detail::number(exponent);
                if (number && number->is_integer() && number->is_finite() &&
                    !number->is_approximate() && !number->is_negative() && !number->is_zero()) {
                    auto halves = take(lmcas::detail::Number::integer_divmod(*number,
                        take(lmcas::detail::Number::integer(2, execution_)), execution_));
                    if (halves[1].is_zero()) {
                        const auto half = take(lmcas::detail::make_number(std::move(halves[0]), execution_));
                        return take(lmcas::detail::binary(Kind::Power, take(term.child(0)), half, execution_));
                    }
                }
            }
            if (term.kind() == Kind::Multiply && same(take(term.child(0)), take(term.child(1))))
                return take(term.child(0));
            if (const auto *number = lmcas::detail::number(term); number && number->is_finite()) {
                auto magnitude = number->is_negative() ? std::optional<lmcas::detail::Number>{take(number->negate(execution_))} :
                    std::nullopt;
                negative = negative != number->is_negative();
                auto exact = take((magnitude ? *magnitude : *number).exact_square_root(execution_));
                if (exact) return take(lmcas::detail::make_number(std::move(*exact), execution_));
            }
            return {};
        };
        auto left = root(std::move(a), negative_a);
        if (!left) return {};
        auto right = root(std::move(b), negative_b);
        if (!right || negative_a == negative_b) return {};
        if (negative_a) std::swap(left, right);
        return std::make_pair(std::move(*left), std::move(*right));
    }

    std::optional<Facts> square_difference(Kind kind, Expression a, Expression b) {
        LMCAS_PROFILE_SCOPE(SquareDifference);
        const auto bases = square_difference_bases(kind, std::move(a), std::move(b));
        if (!bases) return {};
        const auto difference = take(lmcas::detail::make_compound(Kind::Subtract,
            {bases->first, bases->second}, 0, 0, 0, execution_));
        const auto sum = take(lmcas::detail::make_compound(Kind::Add,
            {bases->first, bases->second}, 0, 0, 0, execution_));
        return infer(take(lmcas::detail::make_compound(Kind::Multiply, {difference, sum}, 0, 0, 0, execution_)));
    }

    bool can_fold(Kind kind, const Expression &a, const Expression &b) {
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
            kind != Kind::Divide && kind != Kind::Power) return false;
        const auto left = take(lmcas::detail::numeric_parts(a, execution_));
        const auto right = take(lmcas::detail::numeric_parts(b, execution_));
        if (!left.real || !right.real) return false;
        return kind != Kind::Power || ((!right.imaginary || right.imaginary->is_zero()) &&
            (right.real->is_integer() || !left.real->is_finite() || !right.real->is_finite()));
    }

    Expression fold(Kind kind, const Expression &a, const Expression &b) {
        switch (kind) {
        case Kind::Add: return take(add(a, b, context()));
        case Kind::Subtract: return take(subtract(a, b, context()));
        case Kind::Multiply: return take(multiply(a, b, context()));
        case Kind::Divide: return take(divide(a, b, context()));
        case Kind::Power: return take(power(a, b, context()));
        default: throw Failure{ErrorCode::InternalInvariant, "invalid numeric fold"};
        }
    }

    static unsigned extended_values(lmcas::detail::ExtendedResult result) {
        using Result = lmcas::detail::ExtendedResult;
        switch (result) {
        case Result::PositiveZero:
        case Result::NegativeZero: return zero;
        case Result::One: return positive_integer;
        case Result::PositiveInfinity: return positive_infinity;
        case Result::NegativeInfinity: return negative_infinity;
        case Result::Undefined: return undefined;
        case Result::Finite: break;
        }
        throw Failure{ErrorCode::InternalInvariant, "expected extended arithmetic result"};
    }

    static lmcas::detail::ExtendedOperand extended_operand(unsigned category) {
        return {static_cast<bool>(category & infinite),
                static_cast<bool>(category & (negative | negative_infinity)),
                category == zero, category != nonreal};
    }

    unsigned binary_values(Kind kind, unsigned a, unsigned b, const Expression &base, const Expression &exponent) {
        take(execution_.step());
        if ((a | b) & infinite) {
            using Binary = lmcas::detail::NumericBinary;
            std::optional<Binary> operation;
            switch (kind) {
            case Kind::Add: operation = Binary::Add; break;
            case Kind::Subtract: operation = Binary::Subtract; break;
            case Kind::Multiply: operation = Binary::Multiply; break;
            case Kind::Divide: operation = Binary::Divide; break;
            case Kind::Complex: return undefined;
            case Kind::Power:
                if (a & infinite) {
                    if (const auto *number = lmcas::detail::number(exponent)) {
                        const auto endpoint = take(lmcas::detail::Number::infinity(
                            a == negative_infinity ? InfinitySign::Negative : InfinitySign::Positive, execution_));
                        return extended_values(take(lmcas::detail::extended_power_class(endpoint, *number, execution_)));
                    }
                }
                if (b & infinite) {
                    if (const auto *number = lmcas::detail::number(base)) {
                        const auto endpoint = take(lmcas::detail::Number::infinity(
                            b == negative_infinity ? InfinitySign::Negative : InfinitySign::Positive, execution_));
                        return extended_values(take(lmcas::detail::extended_power_class(*number, endpoint, execution_)));
                    }
                }
                // An abstract finite base may lie on either side of one.
                return a == nonreal || b == nonreal ? undefined : undefined | extended_real;
            default: throw Failure{ErrorCode::InternalInvariant, "unexpected extended arithmetic kind"};
            }
            return extended_values(lmcas::detail::extended_arithmetic(*operation, extended_operand(a), extended_operand(b)));
        }
        switch (kind) {
        case Kind::Complex:
            if (a == nonreal || b == nonreal) return undefined;
            return b == zero ? a : nonreal;
        case Kind::Add:
        case Kind::Subtract: {
            if (kind == Kind::Subtract) b = opposite(b);
            if (a == zero) return b;
            if (b == zero) return a;
            if (a == nonreal && b == nonreal) return finite;
            if (a == nonreal || b == nonreal) return nonreal;
            const bool integers = (a & integral) && (b & integral);
            if ((a & negative) && (b & negative)) return integers ? negative_integer : negative;
            if ((a & positive) && (b & positive)) return integers ? positive_integer : positive;
            return integers ? integral : real;
        }
        case Kind::Multiply:
        case Kind::Divide: {
            if (kind == Kind::Divide && b == zero) return undefined;
            if (a == zero || b == zero) return zero;
            if (a == nonreal && b == nonreal) return finite & ~zero;
            if (a == nonreal || b == nonreal) return nonreal;
            const bool negative_result = static_cast<bool>(a & negative) != static_cast<bool>(b & negative);
            const bool integers = kind == Kind::Multiply && (a & integral) && (b & integral);
            return negative_result ? (integers ? negative_integer : negative) : (integers ? positive_integer : positive);
        }
        case Kind::Power: {
            if (a == zero) {
                if (b != nonreal) return b & positive ? zero : undefined;
                const auto allowed = positive_real_part(exponent);
                return allowed == Verdict::Proven ? zero :
                       allowed == Verdict::Disproven ? undefined : zero | undefined;
            }
            if (b == zero) return positive_integer;
            if (a == nonreal || b == nonreal) return finite & ~zero;
            if (a & positive) {
                if ((a & integral) && b == positive_integer) return positive_integer;
                return positive;
            }
            if (!(b & integral)) return nonreal;
            if (exponent.number_properties() && exponent.precision() == 0) {
                auto half = take(divide(exponent, take(integer(2, context())), context()));
                const auto half_properties = half.number_properties();
                if (half_properties && half_properties->integer)
                    return (a & integral) && b == positive_integer ? positive_integer : positive;
                return (a & integral) && b == positive_integer ? negative_integer : negative;
            }
            return (a & integral) && b == positive_integer ? negative_integer | positive_integer : real & ~zero;
        }
        default: throw Failure{ErrorCode::InternalInvariant, "unexpected scalar arithmetic kind"};
        }
    }

    static unsigned opposite(unsigned category) {
        if (category == negative_integer) return positive_integer;
        if (category == negative_fraction) return positive_fraction;
        if (category == positive_integer) return negative_integer;
        if (category == positive_fraction) return negative_fraction;
        if (category == negative_infinity) return positive_infinity;
        if (category == positive_infinity) return negative_infinity;
        return category;
    }

    Facts call_facts(const Expression &expression) {
        const auto function = *expression.function();
        if (function == Function::Max || function == Function::Min) {
            unsigned values = 0;
            bool approximate = false, invalid = false, uncertain = false;
            for (std::size_t i = 0; i < expression.child_count(); ++i) {
                const auto child = infer(take(expression.child(i)));
                approximate = approximate || child.approximate;
                values |= child.values & extended_real;
                invalid = invalid || !(child.values & extended_real);
                uncertain = uncertain || (child.values & ~extended_real);
            }
            return {invalid ? undefined : values | (uncertain ? undefined : 0U), approximate};
        }
        const auto left = take(expression.child(0)), right = take(expression.child(1));
        const auto a = infer(left), b = infer(right);
        const bool approximate = a.approximate || b.approximate;
        if (a.values == undefined || b.values == undefined) return {undefined, approximate};
        unsigned values = (a.values | b.values) & undefined;
        if (function == Function::Remainder) {
            if (!(a.values & real) || !(b.values & (real & ~zero))) return {undefined, approximate};
            values |= zero | (a.values & negative ? negative : 0U) | (a.values & positive ? positive : 0U);
            if (a.is(Property::Integer) && b.is(Property::Integer)) values &= integral;
            if ((a.values & ~real) || (b.values & ~(real & ~zero))) values |= undefined;
        } else if (function == Function::Atan2) {
            for (unsigned av = nonreal; av <= positive_infinity; av <<= 1U)
                for (unsigned bv = nonreal; bv <= positive_infinity; bv <<= 1U) {
                    if (!(a.values & av) || !(b.values & bv)) continue;
                    if (av == zero && bv == zero) {
                        const auto norm = take(add(take(multiply(left, left, context())),
                            take(multiply(right, right, context())), context()));
                        if (is(norm, Property::Nonzero)) continue;
                    }
                    if (!(av & extended_real) || !(bv & extended_real) || (av == zero && bv == zero))
                        values |= undefined;
                    else if (bv == positive_infinity && (av & real)) values |= zero;
                    else if (av & (negative | negative_infinity)) values |= negative;
                    else if (av & (positive | positive_infinity)) values |= positive;
                    else if (bv & (positive | positive_infinity)) values |= zero;
                    else if (const auto properties = left.number_properties())
                        values |= properties->signbit ? negative : positive;
                    else values |= negative | positive;
                }
        } else if (function == Function::Log) {
            if (!(b.values & positive) || number_is(right, 1)) return {undefined, approximate};
            const auto logarithm = call_facts(Function::Ln, left, a);
            values |= logarithm.values;
            if (values & real) {
                const unsigned signs = values & real;
                values &= ~real;
                if (signs & zero) values |= zero;
                if (signs & (negative | positive)) values |= real & ~zero;
            }
            const auto difference = take(subtract(right, take(integer(1, context())), context()));
            if (!b.is(Property::Positive) || !b.is(Property::Finite) ||
                !is(difference, Property::Nonzero)) values |= undefined;
            if (a.values & infinite) values |= undefined;
        } else if (function == Function::Beta) {
            if (a.is(Property::Positive) && a.is(Property::Real) &&
                b.is(Property::Positive) && b.is(Property::Real))
                values |= positive;
            else {
                const auto pole = [](Facts x, Facts y) {
                    return (x.values == zero && y.is(Property::Positive) && y.is(Property::Real)) ||
                        (x.values == negative_integer && y.values == positive_fraction);
                };
                if (pole(a, b) || pole(b, a)) return {undefined, approximate};
                const bool regular_a = !(a.values & (undefined | zero | negative_integer | infinite));
                const bool regular_b = !(b.values & (undefined | zero | negative_integer | infinite));
                values |= a.is(Property::Real) && b.is(Property::Real) ? real : finite;
                if (!regular_a || !regular_b) values |= undefined;
            }
        } else {
            throw Failure{ErrorCode::InternalInvariant, "unexpected multiargument function"};
        }
        return {values, approximate};
    }

    Facts call_facts(Function function, const Expression &argument, Facts input) {
        const auto circular = take(lmcas::detail::circular_image(function, argument, execution_));
        if (circular.pole) return {undefined, input.approximate};
        if (circular.value) return infer(*circular.value);
        const auto special = take(lmcas::detail::special_function_image(function, argument, execution_));
        if (special) {
            auto result = infer(*special);
            result.approximate = result.approximate || input.approximate;
            return result;
        }
        if (function == Function::Sign || function == Function::Floor ||
            function == Function::Ceil || function == Function::Round) {
            const auto parts = take(lmcas::detail::numeric_parts(argument, execution_));
            if (parts.real && (!parts.imaginary || parts.imaginary->is_zero()) && parts.real->is_finite()) {
                const auto result = take(parts.real->integer_image(function, execution_));
                return {result.is_zero() ? zero : result.is_negative() ? negative_integer : positive_integer,
                        input.approximate};
            }
        }
        if (circular.sign)
            return {*circular.sign < 0 ? negative : *circular.sign > 0 ? positive : zero, input.approximate};
        if (function == Function::LambertW || function == Function::LambertWMinusOne) {
            if (const auto offset = lambert_offset_sign(function, argument, input)) {
                if (*offset == zero) return {negative_integer, false};
                if (function == Function::LambertWMinusOne) return {negative, false};
                return {(input.values & zero) | ((input.values & negative) ? negative_fraction : 0U) |
                    ((input.values & positive) ? positive : 0U), false};
            }
        }
        unsigned values = input.values & undefined;
        const bool algebraic_argument = argument.kind() == Kind::Number || argument.kind() == Kind::AlgebraicRoot ||
            (argument.kind() == Kind::Complex && take(lmcas::detail::numeric_parts(argument, execution_)).real);
        for (unsigned category = nonreal; category <= positive_infinity; category <<= 1U) {
            if (!(input.values & category)) continue;
            if (category & infinite) {
                using Value = lmcas::detail::InfiniteFunctionValue;
                switch (lmcas::detail::infinite_function_value(function, category == negative_infinity)) {
                case Value::Undefined: values |= undefined; break;
                case Value::Zero: values |= zero; break;
                case Value::PositiveInfinity: values |= positive_infinity; break;
                case Value::NegativeInfinity: values |= negative_infinity; break;
                case Value::One: values |= positive_integer; break;
                case Value::Two: values |= positive_integer; break;
                case Value::NegativeOne: values |= negative_integer; break;
                case Value::HalfPi: values |= category == negative_infinity ? negative : positive; break;
                }
                continue;
            }
            const bool algebraic = algebraic_argument || (category & integral);
            switch (function) {
            case Function::Sin:
                values |= category == zero ? zero : category == nonreal ?
                    (algebraic ? finite & ~zero : finite) : algebraic ? real & ~zero : real;
                break;
            case Function::Cos:
                values |= category == zero ? positive_integer : category == nonreal ?
                    (algebraic ? finite & ~zero : finite) : algebraic ? real & ~zero : real;
                break;
            case Function::Tan:
            case Function::Cot:
            case Function::Sec:
            case Function::Csc:
                if (category == zero)
                    values |= function == Function::Tan ? zero : function == Function::Sec ? positive_integer : undefined;
                else if (category == nonreal)
                    values |= function == Function::Tan || function == Function::Cot ? nonreal : finite & ~zero;
                else values |= (algebraic ? 0U : undefined) |
                    ((function == Function::Sec || function == Function::Csc || algebraic) ? real & ~zero : real);
                break;
            case Function::Sinh:
            case Function::Tanh:
            case Function::Asinh:
                if (category == zero) values |= zero;
                else if (category == nonreal)
                    values |= function == Function::Asinh ? nonreal : algebraic ? finite & ~zero :
                        function == Function::Tanh ? finite | undefined : finite;
                else values |= category & negative ? negative : positive;
                break;
            case Function::Cosh:
                values |= category == zero ? positive_integer : category == nonreal ?
                    (algebraic ? finite & ~zero : finite) : positive;
                break;
            case Function::Acosh:
                if (category == nonreal || (category & negative) || category == zero) values |= nonreal;
                else if (argument.number_properties()) {
                    const auto order = take(numeric_compare(argument, take(integer(1, context())), context()));
                    values |= order == 0 ? zero : order > 0 ? positive : nonreal;
                } else values |= finite;
                break;
            case Function::Atanh:
                if (category == zero) values |= zero;
                else if (category == nonreal) values |= nonreal;
                else if (argument.number_properties()) {
                    const auto low = take(numeric_compare(argument, take(integer(-1, context())), context()));
                    const auto high = take(numeric_compare(argument, take(integer(1, context())), context()));
                    values |= low == 0 || high == 0 ? undefined : low < 0 || high > 0 ? nonreal :
                        category & negative ? negative : positive;
                } else values |= finite | ((category & integral) ? undefined : 0U);
                break;
            case Function::Expm1:
                values |= category == zero ? zero : category == nonreal ? finite :
                    category & negative ? negative : positive;
                break;
            case Function::Log1p:
                if (category == zero) values |= zero;
                else if (category == nonreal) values |= nonreal;
                else if (category & positive) values |= positive;
                else if (argument.number_properties()) {
                    const auto order = take(numeric_compare(argument, take(integer(-1, context())), context()));
                    values |= order == 0 ? undefined : order < 0 ? nonreal : negative;
                } else values |= negative | nonreal | ((category & integral) ? undefined : 0U);
                break;
            case Function::Asin:
            case Function::Acos:
                if (category == zero) values |= function == Function::Asin ? zero : positive;
                else if (category == nonreal) values |= finite;
                else if (argument.number_properties()) {
                    const auto low = take(numeric_compare(argument, take(integer(-1, context())), context()));
                    const auto high = take(numeric_compare(argument, take(integer(1, context())), context()));
                    if (low < 0 || high > 0) values |= nonreal;
                    else if (function == Function::Asin) values |= category == zero ? zero : category & negative ? negative : positive;
                    else values |= high == 0 ? zero : positive;
                } else values |= finite;
                break;
            case Function::Atan:
                if (category == nonreal) {
                    const auto parts = take(lmcas::detail::numeric_parts(argument, execution_));
                    if (parts.real && parts.imaginary) {
                        const auto one = take(Number::integer(1, execution_));
                        const auto minus_one = take(Number::integer(-1, execution_));
                        values |= parts.real->is_zero() &&
                            (take(parts.imaginary->compare(one, execution_)) == 0 ||
                             take(parts.imaginary->compare(minus_one, execution_)) == 0) ? undefined : finite;
                    } else values |= undefined | finite;
                } else values |= category == zero ? zero : category & negative ? negative : positive;
                break;
            case Function::Exp:
                values |= category == zero ? positive_integer : category == nonreal ? finite & ~zero : positive;
                break;
            case Function::Ln:
            case Function::Log10:
                if (category == zero) values |= undefined;
                else if (category == nonreal || (category & negative)) values |= nonreal;
                else if (argument.number_properties()) {
                    const auto comparison = take(numeric_compare(argument, take(integer(1, context())), context()));
                    values |= comparison == 0 ? zero : comparison < 0 ? negative : positive;
                } else values |= real;
                break;
            case Function::Sqrt:
                values |= category == zero ? zero : category & positive ? positive : nonreal;
                break;
            case Function::Abs:
                values |= category == zero ? zero : category & integral ? positive_integer : positive;
                break;
            case Function::RealPart:
                values |= category == nonreal ? real : category;
                break;
            case Function::ImagPart:
                values |= category == nonreal ? real & ~zero : zero;
                break;
            case Function::Conjugate:
                values |= category;
                break;
            case Function::Arg:
                values |= category == zero ? undefined : category & positive ? zero :
                    category & negative ? positive : real & ~zero;
                break;
            case Function::Erf:
            case Function::Si:
                values |= category == zero ? zero : category == nonreal ? finite :
                    category & negative ? negative : positive;
                break;
            case Function::Zeta:
                if (category == nonreal) values |= finite;
                else if (category != positive_integer) values |= real;
                else if (argument.number_properties()) values |= number_is(argument, 1) ? undefined : positive;
                else values |= positive | undefined;
                break;
            case Function::EllipticE:
            case Function::EllipticK:
                if (category == nonreal) values |= finite;
                else if (category & (negative | zero)) values |= positive;
                else if (argument.number_properties()) {
                    const auto order = take(numeric_compare(argument, take(integer(1, context())), context()));
                    if (order > 0) values |= nonreal;
                    else if (order == 0 && function == Function::EllipticK) values |= undefined;
                    else values |= positive;
                } else values |= positive | nonreal | (function == Function::EllipticK ? undefined : 0U);
                break;
            case Function::Erfc:
                values |= category == nonreal ? finite : category == zero ? positive_integer : positive;
                break;
            case Function::Ei:
                values |= category == zero ? undefined : category == nonreal ? finite :
                    category & negative ? negative : real;
                break;
            case Function::Ci:
                values |= category == zero ? undefined : category & negative ? nonreal :
                    category == nonreal ? finite : real;
                break;
            case Function::Li:
                if (category == zero || number_is(argument, 1)) values |= undefined;
                else if (category & positive) {
                    if (argument.number_properties()) values |= real;
                    else {
                        const auto offset = infer(take(subtract(argument, take(integer(1, context())), context())));
                        if (offset.values == zero) values |= undefined;
                        else values |= real | (offset.is(Property::Nonzero) ? 0U : undefined);
                    }
                }
                else values |= finite;
                break;
            case Function::Gamma:
            case Function::LogGamma:
            case Function::Digamma:
                if (category == zero || category == negative_integer) values |= undefined;
                else if (function == Function::Gamma)
                    values |= category & positive ? positive : category == negative_fraction ? real & ~zero : finite & ~zero;
                else if (function == Function::LogGamma)
                    values |= category & positive ? (number_is(argument, 1) || number_is(argument, 2) ? zero : real) : finite;
                else values |= category == nonreal ? finite : real;
                break;
            case Function::LambertW:
                values |= category == zero ? zero : category & positive ? positive : finite & ~zero;
                break;
            case Function::LambertWMinusOne:
                values |= category == zero ? undefined : category & positive ? nonreal : finite & ~zero;
                break;
            case Function::Sign:
                values |= category == nonreal ? undefined : category == zero ? zero :
                    category & negative ? negative_integer : positive_integer;
                break;
            case Function::Floor:
            case Function::Ceil:
            case Function::Round:
                if (category == nonreal) values |= undefined;
                else if (category & integral) values |= category;
                else if (category & negative)
                    values |= negative_integer | (function == Function::Floor ? 0U : zero);
                else values |= positive_integer | (function == Function::Ceil ? 0U : zero);
                break;
            case Function::Beta:
            case Function::Atan2:
            case Function::Max:
            case Function::Min:
            case Function::Log:
            case Function::Remainder:
                throw Failure{ErrorCode::InternalInvariant, "unexpected unary function"};
            }
        }
        if ((values & undefined) && !input.approximate &&
            (function == Function::Tan || function == Function::Cot || function == Function::Sec ||
             function == Function::Csc || function == Function::Tanh)) {
            const auto denominator = take(apply(function == Function::Tanh ? Function::Cosh :
                function == Function::Cot || function == Function::Csc ? Function::Sin : Function::Cos,
                argument, context()));
            if (is(denominator, Property::Nonzero)) values &= ~undefined;
        }
        return {values, input.approximate};
    }

    Expression rebuild(const Expression &original, std::vector<Expression> children) {
        take(execution_.step());
        const auto kind = original.kind();
        if (kind >= Kind::Add && kind <= Kind::Divide &&
            children[0].shape() == Shape{} && children[1].shape() == Shape{} &&
            !lmcas::detail::ExpressionAccess::get(children[0])->has_quantity &&
            !lmcas::detail::ExpressionAccess::get(children[1])->has_quantity &&
            !lmcas::detail::ExpressionAccess::get(children[0])->has_algebraic &&
            !lmcas::detail::ExpressionAccess::get(children[1])->has_algebraic &&
            !can_fold(kind, children[0], children[1])) {
            auto result = take(lmcas::detail::make_compound(kind,
                {std::move(children[0]), std::move(children[1])}, 0, 0, 0, execution_));
            // Rewriting proves operand domains before rebuilding the scalar.
            if (property_facts(result, Property::Defined).values == undefined)
                throw Failure{ErrorCode::Domain, "expression is undefined under the current assumptions"};
            return result;
        }
        switch (original.kind()) {
        case Kind::Add: return take(add(std::move(children[0]), std::move(children[1]), context()));
        case Kind::Subtract: return take(subtract(std::move(children[0]), std::move(children[1]), context()));
        case Kind::Multiply: return take(multiply(std::move(children[0]), std::move(children[1]), context()));
        case Kind::Divide: return take(divide(std::move(children[0]), std::move(children[1]), context()));
        case Kind::Power: return take(power(std::move(children[0]), std::move(children[1]), context()));
        case Kind::Complex: return take(complex(std::move(children[0]), std::move(children[1]), context()));
        case Kind::Negate: return take(negate(std::move(children[0]), context()));
        case Kind::Approximate: return take(approximate(std::move(children[0]), original.precision(), context()));
        case Kind::RoundResult:
            return take(lmcas::detail::round_result(std::move(children[0]), original.precision(), execution_));
        case Kind::Call:
            if (const auto *function = original.symbolic_function())
                return take(apply(*function, std::move(children), context()));
            return take(apply(*original.function(), std::move(children), context()));
        case Kind::Vector: return take(vector(std::move(children), context()));
        case Kind::Matrix: return take(matrix(original.shape()->rows, original.shape()->cols, std::move(children), context()));
        case Kind::Tensor:
        case Kind::Piecewise:
        case Kind::Relation:
        case Kind::LogicalAnd:
        case Kind::LogicalOr:
        case Kind::LogicalNot:
        case Kind::LogicalImplies:
        case Kind::NaryAdd:
        case Kind::NaryMultiply:
            return take(lmcas::detail::rebuild_structure(original, std::move(children), execution_));
        case Kind::FiniteSet:
            return take(lmcas::detail::checked_compound(Kind::FiniteSet, std::move(children), 0, 0, 0, execution_));
        case Kind::Interval:
        case Kind::IntervalUnion:
        case Kind::Quantity:
            return take(lmcas::detail::checked_compound(original.kind(), std::move(children), 0, 0, 0,
                execution_, lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(original))->metadata));
        default: throw Failure{ErrorCode::InternalInvariant, "cannot rebuild scalar leaf"};
        }
    }

    bool opposites(const Expression &a, const Expression &b) {
        return (a.kind() == Kind::Negate && same(take(a.child(0)), b)) ||
               (b.kind() == Kind::Negate && same(a, take(b.child(0))));
    }
    bool inverse_pair(const Expression &a, const Expression &b) {
        return (b.kind() == Kind::Power && same(a, take(b.child(0))) && number_is(take(b.child(1)), -1)) ||
               (b.kind() == Kind::Divide && number_is(take(b.child(0)), 1) && same(a, take(b.child(1))));
    }
    bool trig_pair(const Expression &a, const Expression &b, bool formal, std::vector<Condition> &conditions) {
        if (a.kind() != Kind::Power || b.kind() != Kind::Power ||
            !number_is(take(a.child(1)), 2) || !number_is(take(b.child(1)), 2)) return false;
        const auto left = take(a.child(0)), right = take(b.child(0));
        if (!((left.function() == Function::Sin && right.function() == Function::Cos) ||
              (left.function() == Function::Cos && right.function() == Function::Sin))) return false;
        const auto x = take(left.child(0));
        return same(x, take(right.child(0))) && require_finite(x, formal, conditions);
    }

    Expression rewrite_call(const Expression &original, std::vector<Expression> children,
                            bool formal, std::vector<Condition> &conditions) {
        const auto function = *original.function();
        const auto child = [&](std::size_t i) {
            return children.empty() ? take(original.child(i)) : children[i];
        };
        const auto a = child(0);
        if (function == Function::Max || function == Function::Min) {
            bool identical = true;
            for (std::size_t i = 1; i < original.child_count(); ++i)
                identical = identical && same(a, child(i));
            if (identical && require(a, Property::ExtendedReal, formal, conditions)) return a;
        } else {
            const auto b = child(1);
            if (function == Function::Remainder) return take(lmcas::remainder(a, b, context()));
            if (function == Function::Log && (number_is(a, 1) || same(a, b)) &&
                require(original, Property::Defined, formal, conditions))
                return take(integer(number_is(a, 1) ? 0 : 1, context()));
            if (function == Function::Beta && (number_is(a, 1) || number_is(b, 1)) &&
                is(original, Property::Defined))
                return take(divide(take(integer(1, context())), number_is(a, 1) ? b : a, context()));
            if (function == Function::Atan2 && is(a, Property::Real) && is(b, Property::Real) &&
                is(original, Property::Defined)) {
                const auto properties = a.number_properties();
                if (properties && properties->zero && properties->signbit &&
                    is(b, Property::Negative))
                    return take(negate(take(apply(Function::Acos, take(integer(-1, context())), context())), context()));
                return rewrite(take(apply(Function::Arg, take(complex(b, a, context())), context())), formal, conditions);
            }
        }
        return children.empty() ? original : rebuild(original, std::move(children));
    }

    Expression rewrite_call(const Expression &original, const Expression &a, bool formal,
                            std::vector<Condition> &conditions) {
        const auto function = *original.function();
        if (a.quantity()) return take(apply(function, a, context()));
        const auto properties = a.number_properties();
        if (properties && !properties->finite) return take(apply(function, a, context()));
        const auto circular = take(lmcas::detail::circular_image(function, a, execution_));
        if (circular.pole) throw Failure{ErrorCode::Domain, "circular function has a pole"};
        if (circular.value) return *circular.value;
        const auto special = take(lmcas::detail::special_function_image(function, a, execution_));
        if (special) return *special;
        const bool is_zero = number_is(a, 0), is_one = number_is(a, 1);
        if (!a.precision()) {
            const auto inverse = a.function();
            const bool direct = (function == Function::Sin && inverse == Function::Asin) ||
                (function == Function::Cos && inverse == Function::Acos) ||
                (function == Function::Tan && inverse == Function::Atan && is(a, Property::Finite));
            const bool complementary = (function == Function::Sin && inverse == Function::Acos) ||
                (function == Function::Cos && inverse == Function::Asin);
            if (direct || complementary) {
                const auto inner = take(a.child(0));
                if (direct && is(inner, Property::Finite)) return inner;
                // Principal real inverse ranges fix the sign of the complementary root.
                if (complementary && is(a, Property::Real)) {
                    const auto square = take(power(inner, take(integer(2, context())), context()));
                    const auto radicand = take(subtract(take(integer(1, context())), square, context()));
                    return rewrite(take(apply(Function::Sqrt, radicand, context())), formal, conditions);
                }
            }
        }
        const auto reflected_argument = [&]() -> std::optional<Expression> {
            if (a.kind() == Kind::Negate) return take(a.child(0));
            if (properties && !a.precision() && properties->signbit) return take(negate(a, context()));
            if (a.kind() == Kind::Multiply && !a.precision()) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto coefficient = take(a.child(i));
                    const auto numeric = coefficient.number_properties();
                    if (numeric && numeric->finite && numeric->signbit)
                        return take(multiply(take(negate(coefficient, context())), take(a.child(1 - i)), context()));
                }
            }
            return std::nullopt;
        };
        switch (function) {
        case Function::Erf:
        case Function::Si:
        case Function::Zeta:
        case Function::EllipticE:
        case Function::EllipticK:
        case Function::LambertW:
        case Function::Erfc:
        case Function::Gamma:
        case Function::LogGamma:
            break;
        case Function::Sign:
        case Function::Floor:
        case Function::Ceil:
        case Function::Round: {
            const auto parts = take(lmcas::detail::numeric_parts(a, execution_));
            if (parts.real && (!parts.imaginary || parts.imaginary->is_zero()))
                return take(lmcas::detail::make_number(parts.real->integer_image(function, execution_), execution_));
            if (function != Function::Sign && is(a, Property::Integer)) return a;
            if (function == Function::Sign) {
                if (is(a, Property::Zero)) return take(integer(0, context()));
                if (is(a, Property::Real) && is(a, Property::Positive)) return take(integer(1, context()));
                if (is(a, Property::Real) && is(a, Property::Negative)) return take(integer(-1, context()));
            }
            break;
        }
        case Function::Max:
        case Function::Min:
            if (require(a, Property::ExtendedReal, formal, conditions)) return a;
            break;
        case Function::Ei:
        case Function::Ci:
        case Function::Li:
        case Function::Digamma:
        case Function::LambertWMinusOne:
        case Function::Beta:
        case Function::Atan2:
        case Function::Log:
        case Function::Remainder:
            break;
        case Function::Asin:
        case Function::Tan:
        case Function::Sinh:
        case Function::Tanh:
        case Function::Asinh:
        case Function::Atanh:
        case Function::Expm1:
        case Function::Log1p:
            if (is_zero) return a;
            break;
        case Function::Atan:
            if (is_zero) return a;
            if (is(a, Property::Real))
                if (const auto magnitude = reflected_argument())
                    return take(negate(take(apply(function, *magnitude, context())), context()));
            break;
        case Function::Acos:
        case Function::Acosh:
            if (is_one) return take(integer(0, context()));
            break;
        case Function::Sin:
            if (is_zero) return a;
            if (const auto magnitude = reflected_argument())
                return take(negate(take(apply(function, *magnitude, context())), context()));
            break;
        case Function::Cos:
        case Function::Cosh:
        case Function::Sec:
            if (is_zero) return take(integer(1, context()));
            if (function == Function::Cos && a.function() == Function::Abs &&
                is(take(a.child(0)), Property::Real))
                return take(apply(function, take(a.child(0)), context()));
            if (const auto magnitude = reflected_argument())
                return take(apply(function, *magnitude, context()));
            break;
        case Function::Cot:
        case Function::Csc:
            if (a.kind() == Kind::Negate)
                return take(negate(take(apply(function, {take(a.child(0))}, context())), context()));
            break;
        case Function::Exp:
            if (is_zero) return take(integer(1, context()));
            if (a.function() == Function::Ln) {
                const auto x = take(a.child(0));
                if (is(x, Property::Positive) || require_finite_nonzero(x, formal, conditions)) return x;
            }
            if (!a.precision()) {
                const auto logarithm = scale_basis(a);
                if (logarithm.function() == Function::Ln) {
                    auto scale = proportional(a, logarithm);
                    const auto x = take(logarithm.child(0));
                    if (scale && require_finite_nonzero(x, formal, conditions))
                        return rewrite(take(power(x,
                            take(lmcas::detail::make_number(std::move(*scale), execution_)), context())),
                            formal, conditions);
                }
            }
            break;
        case Function::Ln:
        case Function::Log10:
            if (is_one) return take(integer(0, context()));
            if (function == Function::Log10 && number_is(a, 10)) return take(integer(1, context()));
            if (const auto *number = scale_coefficient(a);
                number && !number->is_zero() && !number->is_negative()) {
                const auto one = take(Number::integer(1, execution_));
                if (take(number->compare(one, execution_)) < 0) {
                    // Orient positive rational arguments above one, without crossing the logarithm cut.
                    const auto reciprocal = take(lmcas::detail::make_number(
                        take(Number::divide(one, *number, execution_)), execution_));
                    return rewrite(take(negate(take(apply(function, reciprocal, context())), context())),
                        formal, conditions);
                }
            }
            if (function == Function::Ln && a.function() == Function::Exp) {
                const auto x = take(a.child(0));
                if (is(x, Property::Real)) return x;
            }
            break;
        case Function::Sqrt:
            if (is_zero || is_one) return a;
            if (const auto *number = lmcas::detail::number(a); number && number->is_finite() && !number->is_approximate()) {
                if (number->is_negative()) {
                    auto magnitude = take(number->negate(execution_));
                    auto root = take(magnitude.exact_square_root(execution_));
                    if (root) return take(complex(take(integer(0, context())),
                        take(lmcas::detail::make_number(std::move(*root), execution_)), context()));
                } else {
                    auto root = take(number->exact_square_root(execution_));
                    if (root) return take(lmcas::detail::make_number(std::move(*root), execution_));
                }
            }
            if (const auto product = a.kind() == Kind::Negate ? take(a.child(0)) : a;
                product.kind() == Kind::Multiply) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto coefficient = take(product.child(i));
                    const auto *number = lmcas::detail::number(coefficient);
                    if (!number || !number->is_finite() || number->is_approximate() || number->is_zero()) continue;
                    auto root = number->is_negative() ?
                        take(take(number->negate(execution_)).exact_square_root(execution_)) :
                        take(number->exact_square_root(execution_));
                    if (!root) continue;
                    const auto factor = take(lmcas::detail::make_number(std::move(*root), execution_));
                    auto radicand = take(product.child(1 - i));
                    // Keep the sign in the radicand to preserve the principal branch.
                    if (number->is_negative() != (a.kind() == Kind::Negate))
                        radicand = take(negate(radicand, context()));
                    const auto remaining = rewrite(take(apply(Function::Sqrt,
                        radicand, context())), formal, conditions);
                    return rewrite(take(multiply(factor, remaining, context())), formal, conditions);
                }
            }
            if (const auto root = real_square_root(a)) return *root;
            if (is(a, Property::Real) && is(a, Property::Negative))
                return take(complex(take(integer(0, context())),
                    take(apply(Function::Sqrt, take(negate(a, context())), context())), context()));
            if (a.kind() == Kind::Complex && !a.precision()) {
                const auto x = take(a.child(0)), y = take(a.child(1));
                const auto xp = x.number_properties(), yp = y.number_properties();
                if (xp && yp && xp->finite && yp->finite) {
                    const auto square = take(add(take(multiply(x, x, context())),
                        take(multiply(y, y, context())), context()));
                    const auto magnitude = rewrite(take(apply(Function::Sqrt, square, context())), formal, conditions);
                    if (magnitude.number_properties()) {
                        const auto two = take(integer(2, context()));
                        const auto real = rewrite(take(apply(Function::Sqrt,
                            take(divide(take(add(magnitude, x, context())), two, context())), context())), formal, conditions);
                        auto imag = rewrite(take(apply(Function::Sqrt,
                            take(divide(take(subtract(magnitude, x, context())), two, context())), context())), formal, conditions);
                        if (yp->signbit) imag = take(negate(imag, context()));
                        return take(complex(real, imag, context()));
                    }
                }
            }
            break;
        case Function::RealPart:
        case Function::ImagPart:
        case Function::Conjugate: {
            if (is(a, Property::Real))
                return function == Function::ImagPart ? take(integer(0, context())) : a;
            if (a.kind() == Kind::Complex) {
                if (function == Function::RealPart) return take(a.child(0));
                if (function == Function::ImagPart) return take(a.child(1));
                return take(complex(take(a.child(0)), take(negate(take(a.child(1)), context())), context()));
            }
            if (function == Function::Conjugate && a.function() == Function::Conjugate)
                return take(a.child(0));
            if (!a.precision() && (a.kind() == Kind::Negate || a.kind() == Kind::Add || a.kind() == Kind::Subtract)) {
                std::vector<Expression> components;
                components.reserve(a.child_count());
                for (std::size_t i = 0; i < a.child_count(); ++i)
                    components.push_back(take(apply(function, take(a.child(i)), context())));
                return rewrite(rebuild(a, std::move(components)), formal, conditions);
            }
            if (!a.precision() && (a.kind() == Kind::Multiply || a.kind() == Kind::Divide)) {
                const auto left = take(a.child(0)), right = take(a.child(1));
                if (function == Function::Conjugate)
                    return rewrite(rebuild(a, {take(apply(function, left, context())),
                        take(apply(function, right, context()))}), formal, conditions);
                const auto ar = take(apply(Function::RealPart, left, context()));
                const auto ai = take(apply(Function::ImagPart, left, context()));
                const auto br = take(apply(Function::RealPart, right, context()));
                const auto bi = take(apply(Function::ImagPart, right, context()));
                const bool real_part = function == Function::RealPart;
                auto first = take(multiply(real_part ? ar : ai, br, context()));
                auto second = take(multiply(real_part ? ai : ar, bi, context()));
                auto numerator = (real_part == (a.kind() == Kind::Multiply)) ?
                    take(subtract(first, second, context())) : take(add(first, second, context()));
                if (a.kind() == Kind::Divide) {
                    const auto denominator = take(add(take(multiply(br, br, context())),
                        take(multiply(bi, bi, context())), context()));
                    numerator = take(divide(numerator, denominator, context()));
                }
                return rewrite(numerator, formal, conditions);
            }
            if (!a.precision() && a.kind() == Kind::Power) {
                const auto exponent = take(a.child(1));
                const auto *number = lmcas::detail::number(exponent);
                if (number && number->is_finite() && number->is_integer() &&
                    require_finite(a, formal, conditions)) {
                    const auto base = take(a.child(0));
                    if (function == Function::Conjugate)
                        return rewrite(take(power(take(apply(function, base, context())), exponent, context())), formal, conditions);
                    auto remaining = take(number->exact_integer(execution_));
                    const bool inverse = remaining.is_negative();
                    if (inverse) remaining = take(remaining.negate(execution_));
                    const auto one = take(integer(1, context())), two = take(integer(2, context()));
                    auto factor = rewrite(take(complex(take(apply(Function::RealPart, base, context())),
                        take(apply(Function::ImagPart, base, context())), context())), formal, conditions);
                    auto product = one;
                    while (!remaining.is_zero()) {
                        take(execution_.step());
                        auto parts = take(lmcas::detail::Number::integer_divmod(
                            remaining, *lmcas::detail::number(two), execution_));
                        if (!parts[1].is_zero())
                            product = rewrite(take(multiply(product, factor, context())), formal, conditions);
                        remaining = std::move(parts[0]);
                        if (!remaining.is_zero())
                            factor = rewrite(take(multiply(factor, factor, context())), formal, conditions);
                    }
                    if (inverse) product = rewrite(take(divide(one, product, context())), formal, conditions);
                    auto component = rewrite(take(apply(function, product, context())), formal, conditions);
                    for (;;) {
                        const auto expanded = take(algebra::expand(component, context()));
                        auto normalized = rewrite(expanded.expression(), formal, conditions);
                        if (same(component, normalized)) return normalized;
                        component = std::move(normalized);
                    }
                }
            }
            break;
        }
        case Function::Arg:
            if (is(a, Property::Positive)) return take(integer(0, context()));
            if (is(a, Property::Real) && is(a, Property::Negative))
                return take(apply(Function::Acos, take(integer(-1, context())), context()));
            if (a.kind() == Kind::Complex && !a.precision()) {
                const auto x = take(a.child(0)), y = take(a.child(1));
                const auto xf = infer(x), yf = infer(y);
                const auto pi = take(apply(Function::Acos, take(integer(-1, context())), context()));
                const bool negative_y = (yf.values & ~negative) == 0 ||
                    (y.number_properties() && y.number_properties()->zero && y.number_properties()->signbit);
                if (xf.is(Property::Nonzero) && xf.is(Property::Real)) {
                    auto angle = take(apply(Function::Atan, take(divide(y, x, context())), context()));
                    if (xf.is(Property::Positive)) return rewrite(angle, formal, conditions);
                    if ((xf.values & ~negative) == 0 &&
                        (yf.is(Property::Nonnegative) || negative_y))
                        return rewrite(negative_y ? take(subtract(angle, pi, context())) :
                            take(add(angle, pi, context())), formal, conditions);
                }
                if (xf.values == zero && yf.is(Property::Nonzero) &&
                    (yf.is(Property::Positive) || negative_y)) {
                    auto angle = take(divide(pi, take(integer(2, context())), context()));
                    return negative_y ? take(negate(angle, context())) : angle;
                }
            }
            break;
        case Function::Abs:
            if (is(a, Property::Nonnegative)) return a;
            if (is(a, Property::Real) && is(a, Property::Nonpositive)) return take(negate(a, context()));
            if (a.kind() == Kind::Complex && !a.precision()) {
                const auto real_part = take(a.child(0)), imaginary_part = take(a.child(1));
                const auto real_number = real_part.number_properties(), imaginary_number = imaginary_part.number_properties();
                if (real_number && imaginary_number && real_number->finite && imaginary_number->finite) {
                    const auto squared = take(add(take(multiply(real_part, real_part, context())),
                        take(multiply(imaginary_part, imaginary_part, context())), context()));
                    return rewrite(take(apply(Function::Sqrt, squared, context())), formal, conditions);
                }
            }
            break;
        }
        return same(a, take(original.child(0))) ? original : take(apply(function, {a}, context()));
    }

    detail::ScopedFacts scoped_facts_;
    Execution execution_;
    std::unordered_multimap<std::uint64_t, Cached> cache_;
    std::unordered_multimap<std::uint64_t, EvaluatedBinding> evaluated_bindings_;
    const std::vector<Condition> *facts_;
    std::optional<Expression> order_zero_;
    bool relational_ = false;
    bool zero_facts_ = false;
    bool structural_ = false;
    bool numeric_hypotheses_ = false;
    inline static thread_local bool matching_hypothesis_ = false;
};

Outcome<Result> simplify_impl(const Expression &expression, Context &context, bool formal) {
    return guarded([&]() -> Outcome<Result> {
        Reasoning reasoning(context);
        reasoning.measure(expression);
        std::vector<Condition> conditions;
        auto result = reasoning.rewrite(expression, formal, conditions);
        std::size_t count = 0;
        reasoning.measure(result, count);
        for (const auto &condition : conditions) reasoning.measure(condition, count);
        ResultKind kind = conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
        if (conditions.empty() && (result.child_count() != 0 || result.kind() == Kind::Call) &&
            reasoning.same(expression, result)) {
            kind = ResultKind::Unevaluated;
            if (result.shape() && result.shape()->kind == ShapeKind::Proposition &&
                take(relations::truth(result, context)).verdict() != Verdict::Undetermined)
                kind = ResultKind::Value;
        }
        return detail::SemanticAccess::result(kind, std::move(result), std::move(conditions));
    });
}
} // namespace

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
            for (auto scope = lmcas::detail::AssumptionScope::current(context); scope; scope = scope->parent())
                if (scope->domain() == BindingDomain::Value && scope->variable() &&
                    scope->variable()->symbol_domain() == SymbolDomain::Complex)
                    return Reasoning(context).query_property(expression, property);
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
        if (a_facts.values == undefined || b_facts.values == undefined)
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
            if (expanded_facts.values == zero)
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

