#include "tasks_internal.hpp"
#include <lmcas/relations.hpp>
#include "piecewise_internal.hpp"
#include "core/profile.hpp"

namespace lmcas::semantics::detail {
namespace {
using lmcas::detail::Execution;
using Kind = ExpressionKind;
constexpr unsigned less = 1, equal = 2, greater = 4, orders = 7;
unsigned relation_mask(RelationOp operation) {
    switch (operation) {
    case RelationOp::Equal: return equal;
    case RelationOp::NotEqual: return less | greater;
    case RelationOp::Less: return less;
    case RelationOp::LessEqual: return less | equal;
    case RelationOp::Greater: return greater;
    case RelationOp::GreaterEqual: return greater | equal;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid relation operation"};
}
unsigned reverse(unsigned mask) { return ((mask & less) ? greater : 0) | (mask & equal) | ((mask & greater) ? less : 0); }

struct Edge { Expression from; Expression to; bool strict; };
struct Reach { Expression value; bool strict; };
struct Comparison {
    const lmcas::detail::Node *left;
    const lmcas::detail::Node *right;
    std::optional<int> order;
};
struct KnownZeroOrder {
    const lmcas::detail::Node *subject;
    std::optional<int> forward;
    std::optional<int> backward;
};
std::optional<int> known_endpoint_order(unsigned mask) {
    if (mask == less) return -1;
    if (mask == greater) return 1;
    if (!(mask & greater)) return 0;
    return {};
}
std::optional<int> endpoint_order(const Expression &left, const Expression &right, Execution &execution) {
    LMCAS_PROFILE_SCOPE(EndpointOrder);
    if (take(lmcas::detail::structural_equal(left, right, execution))) return 0;
    const auto *a = lmcas::detail::number(left), *b = lmcas::detail::number(right);
    if (a && b) return take(a->compare(*b, execution));
    const Expression *subject = a && a->is_zero() ? &right : b && b->is_zero() ? &left : nullptr;
    if (subject && subject->shape() && subject->shape()->kind == ShapeKind::Scalar &&
        subject->kind() != Kind::Symbol && !subject->symbolic_function()) {
        auto &querying = SemanticAccess::environment(execution.context()).querying_endpoint;
        if (querying) return {};
        struct Guard {
            bool &active;
            ~Guard() { active = false; }
        } guard{querying};
        querying = true;
        return take(zero_endpoint_order(*subject, subject == &right, execution.context()));
    }
    return {};
}
unsigned reachable(const Expression &from, const Expression &to, const std::vector<Edge> &edges,
                   std::vector<Comparison> &comparisons, Execution &execution, const KnownZeroOrder *known) {
    std::vector<Reach> visited{{from, false}};
    unsigned result = 0;
    const auto compare = [&](const Expression &left, const Expression &right) -> std::optional<int> {
        const auto *a = lmcas::detail::number(left), *b = lmcas::detail::number(right);
        if ((!a || !a->is_zero()) && (!b || !b->is_zero())) return endpoint_order(left, right, execution);
        const auto *first = lmcas::detail::ExpressionAccess::get(left);
        const auto *second = lmcas::detail::ExpressionAccess::get(right);
        if (known && first == known->subject && b && b->is_zero()) {
            take(execution.step());
            return known->forward;
        }
        if (known && second == known->subject && a && a->is_zero()) {
            take(execution.step());
            return known->backward;
        }
        // Endpoints and visible facts stay fixed in both searches, including unknown orders.
        for (const auto &old : comparisons)
            if (old.left == first && old.right == second) {
                take(execution.step());
                return old.order;
            }
        const auto order = endpoint_order(left, right, execution);
        take(execution.terms(comparisons.size() + 1));
        comparisons.push_back({first, second, order});
        return order;
    };
    for (std::size_t i = 0; i < visited.size(); ++i) {
        const auto current = visited[i];
        const auto end = compare(current.value, to);
        if (end && *end <= 0) {
            const bool strict = current.strict || *end < 0;
            result |= strict ? 2U : 1U;
            if (strict) return result;
        }
        for (const auto &edge : edges) {
            take(execution.step());
            const auto link = compare(current.value, edge.from);
            if (!link || *link > 0) continue;
            const bool strict = current.strict || edge.strict || *link < 0;
            bool seen = false;
            for (const auto &entry : visited)
                if (entry.strict == strict && take(lmcas::detail::structural_equal(entry.value, edge.to, execution))) {
                    seen = true;
                    break;
                }
            if (!seen) {
                take(execution.terms(visited.size() + 1));
                visited.push_back({edge.to, strict});
            }
        }
    }
    return result;
}

class Closure {
public:
    Closure(std::vector<Condition> &facts, Context &context) : facts_(facts), execution_(context) {}
    void run(std::size_t inherited) {
        for (const auto &fact : facts_) take(measure_condition(fact, execution_, nodes_));
        if (facts_.size() == inherited) return;
        std::size_t processed = 0;
        std::size_t propagated = inherited;
        std::vector<std::size_t> pending, equalities;
        for (;;) {
            while (processed < facts_.size()) {
                const auto index = processed++;
                const auto &fact = facts_[index];
                const auto kind = fact.subject.kind();
                const bool proposition = fact.property == Property::Truth;
                if ((!fact.scope && kind == Kind::Piecewise) ||
                    (proposition && fact.truth && kind == Kind::LogicalImplies) ||
                    (kind == Kind::Multiply && fact.truth && fact.property == Property::Zero) ||
                    (!fact.truth && fact.property == Property::Nonzero &&
                     (kind == Kind::Multiply || kind == Kind::Divide || kind == Kind::Negate || kind == Kind::Power)))
                    pending.push_back(index);
                if (proposition && kind == Kind::Relation &&
                    *fact.subject.relation_op() == (fact.truth ? RelationOp::Equal : RelationOp::NotEqual))
                    equalities.push_back(index);
                // Only these one-step rules consult other hypotheses.
                if (index >= inherited || (proposition && (kind == Kind::Relation || kind == Kind::Membership)) ||
                    (fact.truth && ((kind == Kind::Divide && fact.property == Property::Zero) ||
                     (fact.scope && (fact.property == Property::Increasing || fact.property == Property::Decreasing)))))
                    derive(fact);
            }
            const auto size = facts_.size();
            // Compound guards and product zeros can gain evidence from other facts.
            std::size_t unresolved = 0;
            for (const auto index : pending) {
                take(execution_.step());
                const auto fact = facts_[index];
                if (fact.property == Property::Nonzero && fact.subject.kind() != Kind::Piecewise) {
                    if (!(fact.subject.shape() == Shape{})) continue;
                    // A failed nonzero test can also mean that the expression is undefined.
                    const auto proof = take(semantics::query(fact.subject, Property::Defined, context()));
                    if (proof.verdict() == Verdict::Proven && proof.conditions().empty())
                        append(fact.subject, Property::Zero);
                    else pending[unresolved++] = index;
                    continue;
                }
                if (fact.subject.kind() == Kind::Multiply) {
                    if (!(fact.subject.shape() == Shape{}) || fact.subject.precision()) continue;
                    bool resolved = false;
                    for (std::size_t i = 0; i < 2; ++i) {
                        const auto factor = take(fact.subject.child(i));
                        if (factor.number_properties()) continue;
                        const auto nz = take(semantics::query(factor, Property::Nonzero, context()));
                        if (nz.verdict() != Verdict::Proven || !nz.conditions().empty()) continue;
                        const auto finite = take(semantics::query(factor, Property::Finite, context()));
                        if (finite.verdict() != Verdict::Proven || !finite.conditions().empty()) continue;
                        append(take(fact.subject.child(1 - i)), Property::Zero);
                        resolved = true;
                        break;
                    }
                    if (!resolved) pending[unresolved++] = index;
                    continue;
                }
                if (fact.subject.kind() == Kind::Piecewise) {
                    const auto selected = take(lmcas::detail::select_piecewise(fact.subject, execution_));
                    if (selected) append(take(fact.subject.child(*selected)), fact.property, fact.truth);
                    else pending[unresolved++] = index;
                    continue;
                }
                const auto premise = take(fact.subject.child(0)), conclusion = take(fact.subject.child(1));
                const auto proof = take(relations::truth(premise, context()));
                // A known premise settles propagation before the conclusion query.
                if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) {
                    if (proof.verdict() == Verdict::Proven) append(conclusion, Property::Truth);
                    continue;
                }
                const auto denied = take(relations::truth(conclusion, context()));
                if (denied.verdict() == Verdict::Disproven && denied.conditions().empty()) append(premise, Property::Truth, false);
                else if (denied.verdict() != Verdict::Proven || !denied.conditions().empty())
                    pending[unresolved++] = index;
            }
            pending.resize(unresolved);
            const auto end = facts_.size();
            for (const auto index : equalities) propagate(index, index < propagated ? propagated : 0, end);
            propagated = size;
            if (size == facts_.size()) break;
        }
        take(validate_facts(facts_, inherited, context()));
    }
private:
    Context &context() { return execution_.context(); }
    void propagate(std::size_t index, std::size_t first, std::size_t end) {
        const auto left = take(facts_[index].subject.child(0)), right = take(facts_[index].subject.child(1));
        if (!(left.shape() == Shape{}) || !(right.shape() == Shape{})) return;
        EqualityProperties known{};
        for (std::size_t j = 0; j < end; ++j) {
            const auto &source = facts_[j];
            take(execution_.step());
            if (source.property == Property::Truth || source.scope) continue;
            const bool forward = take(lmcas::detail::structural_equal(source.subject, left, execution_));
            if (!forward && !take(lmcas::detail::structural_equal(source.subject, right, execution_))) continue;
            for (std::size_t k = 0; k < known.size(); ++k)
                if (source.property == transferred_properties[k]) known[k] = source.truth;
            if (j >= first) append(forward ? right : left, source.property, source.truth);
        }
        const auto transfer = [&](const Expression &from, const Expression &to) {
            if (to.number_properties()) return;
            auto inferred = known;
            take(equality_properties(from, inferred, context()));
            for (std::size_t k = 0; k < known.size(); ++k)
                if (!known[k] && inferred[k]) append(to, transferred_properties[k], *inferred[k]);
        };
        transfer(left, right);
        transfer(right, left);
    }
    void append(Expression value, Property property, bool truth = true,
                std::optional<FunctionalScope> scope = {}) {
        Condition candidate{std::move(value), property, truth, std::move(scope)};
        for (const auto &fact : facts_) {
            if (!take(condition_equal(fact, candidate, execution_, false))) continue;
            if (fact.truth != truth) throw Failure{ErrorCode::ConflictingRules, "contradictory semantic hypotheses"};
            return;
        }
        take(execution_.terms(facts_.size() + 1));
        take(measure_condition(candidate, execution_, nodes_));
        facts_.push_back(std::move(candidate));
    }
    bool is(const Expression &value, Property property) {
        return take(semantics::query(value, property, context())).verdict() == Verdict::Proven;
    }
    void derive(Condition fact) {
        const auto imply = [&](Property property, bool truth = true) {
            append(fact.subject, property, truth, fact.scope);
        };
        if (fact.scope) {
            const auto closure = *fact.scope->interval.interval_closure();
            append(take(fact.scope->interval.child(0)), closure.lower_closed ? Property::Real : Property::ExtendedReal);
            append(take(fact.scope->interval.child(1)), closure.upper_closed ? Property::Real : Property::ExtendedReal);
        }
        if (fact.property == Property::Bounded) imply(Property::Unbounded, !fact.truth);
        if (fact.property == Property::Unbounded) imply(Property::Bounded, !fact.truth);
        if (fact.truth) {
            switch (fact.property) {
            case Property::Even:
                imply(Property::Integer); imply(Property::Odd, false); break;
            case Property::Odd:
                imply(Property::Integer); imply(Property::Even, false); imply(Property::Nonzero); break;
            case Property::Differentiable: imply(Property::Continuous); break;
            case Property::Increasing:
                imply(Property::Nondecreasing); break;
            case Property::Decreasing:
                imply(Property::Nonincreasing); break;
            case Property::PositiveDefinite:
                imply(Property::PositiveSemidefinite);
                imply(Property::NegativeSemidefinite, false);
                imply(Property::NegativeDefinite, false);
                imply(Property::Indefinite, false); break;
            case Property::NegativeDefinite:
                imply(Property::NegativeSemidefinite);
                imply(Property::PositiveSemidefinite, false);
                imply(Property::PositiveDefinite, false);
                imply(Property::Indefinite, false); break;
            case Property::PositiveSemidefinite:
                imply(Property::NegativeDefinite, false); imply(Property::Indefinite, false); break;
            case Property::NegativeSemidefinite:
                imply(Property::PositiveDefinite, false); imply(Property::Indefinite, false); break;
            case Property::Indefinite:
                imply(Property::PositiveDefinite, false); imply(Property::NegativeDefinite, false);
                imply(Property::PositiveSemidefinite, false); imply(Property::NegativeSemidefinite, false); break;
            default: break;
            }
        } else {
            if (fact.property == Property::Continuous) imply(Property::Differentiable, false);
            if (fact.property == Property::Nondecreasing) imply(Property::Increasing, false);
            if (fact.property == Property::Nonincreasing) imply(Property::Decreasing, false);
        }
        if (fact.scope && fact.truth &&
            (fact.property == Property::Increasing || fact.property == Property::Decreasing)) {
            const auto ordered = take(relations::relation(RelationOp::Less,
                take(fact.scope->interval.child(0)), take(fact.scope->interval.child(1)), context()));
            if (take(relations::truth(ordered, context())).verdict() == Verdict::Proven) {
                imply(fact.property == Property::Increasing ? Property::Decreasing : Property::Increasing, false);
                imply(fact.property == Property::Increasing ? Property::Nonincreasing : Property::Nondecreasing, false);
            }
        }
        if (fact.scope) return;
        const auto function = fact.subject.function();
        if (fact.truth && function && fact.subject.shape() == Shape{}) {
            if (function == Function::Ln || function == Function::Log10) {
                if (fact.property == Property::Real) {
                    const auto argument = take(fact.subject.child(0));
                    append(argument, Property::Real);
                    append(argument, Property::Positive);
                } else if (fact.property == Property::Defined) {
                    append(take(fact.subject.child(0)), Property::Nonzero);
                }
            } else if ((function == Function::Abs || function == Function::Sqrt) &&
                       fact.property == Property::Nonzero) {
                append(take(fact.subject.child(0)), Property::Nonzero);
            }
        }
        if (fact.truth && fact.property == Property::Zero && fact.subject.kind() == Kind::Negate &&
            fact.subject.shape() == Shape{})
            append(take(fact.subject.child(0)), Property::Zero);
        if (fact.truth && fact.property == Property::Zero && fact.subject.kind() == Kind::Divide &&
            fact.subject.shape() == Shape{} && !fact.subject.precision()) {
            const auto denominator = take(fact.subject.child(1));
            if (is(denominator, Property::Finite)) {
                append(denominator, Property::Nonzero);
                append(take(fact.subject.child(0)), Property::Zero);
            }
        }
        if (fact.property == Property::Rational && fact.truth) append(fact.subject, Property::Real);
        if ((fact.property == Property::Algebraic || fact.property == Property::Transcendental) && fact.truth)
            append(fact.subject, Property::Finite);
        if (fact.truth && (fact.property == Property::Zero || fact.property == Property::Positive ||
                fact.property == Property::Negative || fact.property == Property::Nonnegative ||
                fact.property == Property::Nonpositive) && fact.subject.kind() == Kind::Multiply &&
            !fact.subject.precision()) {
            const auto shape = fact.subject.shape();
            if (shape && shape->kind == ShapeKind::Scalar) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto factor = take(fact.subject.child(i));
                    const auto *number = lmcas::detail::number(factor);
                    if (!number || !number->is_finite() || number->is_zero() || factor.precision()) continue;
                    auto property = fact.property;
                    if (property != Property::Zero) {
                        const bool negative = number->is_negative();
                        if (negative) {
                            switch (property) {
                            case Property::Positive: property = Property::Negative; break;
                            case Property::Negative: property = Property::Positive; break;
                            case Property::Nonnegative: property = Property::Nonpositive; break;
                            case Property::Nonpositive: property = Property::Nonnegative; break;
                            default: break;
                            }
                        }
                    }
                    append(take(fact.subject.child(1 - i)), property);
                }
            }
        }
        if (fact.truth && fact.subject.kind() == Kind::Power &&
            fact.subject.shape() == Shape{} && !fact.subject.precision()) {
            const auto exponent = take(fact.subject.child(1));
            const auto *number = lmcas::detail::number(exponent);
            if (number && number->is_finite() && !number->is_approximate()) {
                if (fact.property == Property::Zero && number->is_integer() &&
                    !number->is_zero() && !number->is_negative())
                    append(take(fact.subject.child(0)), Property::Zero);
                else if ((fact.property == Property::Nonzero && !number->is_zero()) ||
                         (fact.property == Property::Defined && number->is_negative()))
                    append(take(fact.subject.child(0)), Property::Nonzero);
            }
        }
        if (fact.property != Property::Truth) return;
        const auto kind = fact.subject.kind();
        if (kind == Kind::LogicalNot) {
            append(take(fact.subject.child(0)), Property::Truth, !fact.truth);
            return;
        }
        if ((kind == Kind::LogicalAnd && fact.truth) || (kind == Kind::LogicalOr && !fact.truth)) {
            append(take(fact.subject.child(0)), Property::Truth, fact.truth);
            append(take(fact.subject.child(1)), Property::Truth, fact.truth);
            return;
        }
        if (kind == Kind::LogicalImplies && !fact.truth) {
            append(take(fact.subject.child(0)), Property::Truth);
            append(take(fact.subject.child(1)), Property::Truth, false);
            return;
        }
        if (kind == Kind::Membership) {
            const auto set = take(fact.subject.child(1));
            if (const auto domain = set.number_domain()) {
                const auto value = take(fact.subject.child(0));
                switch (*domain) {
                case NumberDomain::Integers: append(value, Property::Integer, fact.truth); break;
                case NumberDomain::Rationals: append(value, Property::Rational, fact.truth); break;
                case NumberDomain::Reals: append(value, Property::Real, fact.truth); break;
                case NumberDomain::Complexes: append(value, Property::Complex, fact.truth); break;
                case NumberDomain::Expressions: case NumberDomain::NumericExpressions: break;
                }
            }
            if (fact.truth && set.kind() == Kind::Interval) {
                const auto value = take(fact.subject.child(0));
                const auto lower = take(set.child(0)), upper = take(set.child(1));
                const auto closure = *set.interval_closure();
                append(value, Property::ExtendedReal);
                append(take(relations::relation(closure.lower_closed ? RelationOp::GreaterEqual : RelationOp::Greater,
                    value, lower, context())), Property::Truth);
                append(take(relations::relation(closure.upper_closed ? RelationOp::LessEqual : RelationOp::Less,
                    value, upper, context())), Property::Truth);
                if (is(lower, Property::Bounded) && is(upper, Property::Bounded))
                    append(value, Property::Bounded);
            }
            return;
        }
        if (kind != Kind::Relation) return;
        const auto left = take(fact.subject.child(0)), right = take(fact.subject.child(1));
        append(left, Property::Defined);
        append(right, Property::Defined);
        if (!left.shape() || !right.shape() || left.shape()->kind != ShapeKind::Scalar ||
            right.shape()->kind != ShapeKind::Scalar) return;
        auto mask = relation_mask(*fact.subject.relation_op());
        if (!fact.truth) mask = orders & ~mask;
        if (*fact.subject.relation_op() != RelationOp::Equal && *fact.subject.relation_op() != RelationOp::NotEqual) {
            append(left, Property::ExtendedReal);
            append(right, Property::ExtendedReal);
        }
        if (!is(left, Property::Finite) || !is(right, Property::Finite)) return;
        auto difference = [&] {
            if (const auto *number = lmcas::detail::number(right);
                number && number->is_zero() && !number->is_approximate() &&
                !lmcas::detail::ExpressionAccess::get(left)->has_quantity) return left;
            const auto *a = lmcas::detail::ExpressionAccess::get(left);
            const auto *b = lmcas::detail::ExpressionAccess::get(right);
            if (!a->has_quantity && !b->has_quantity && !a->has_approximation && !b->has_approximation &&
                !(take(lmcas::detail::numeric_parts(left, execution_)).real &&
                  take(lmcas::detail::numeric_parts(right, execution_)).real))
                return take(lmcas::detail::make_compound(Kind::Subtract, {left, right}, 0, 0, 0, execution_));
            return take(subtract(left, right, context()));
        }();
        if (difference.child_count()) {
            auto normalized = take(semantics::simplify(difference, context()));
            if (normalized.conditions().empty()) difference = normalized.expression();
        }
        switch (mask) {
        case equal: append(difference, Property::Zero); break;
        case less | greater: append(difference, Property::Nonzero); break;
        case less: append(difference, Property::Negative); break;
        case less | equal: append(difference, Property::Nonpositive); break;
        case greater: append(difference, Property::Positive); break;
        case greater | equal: append(difference, Property::Nonnegative); break;
        default: break;
        }
    }
    std::vector<Condition> &facts_;
    Execution execution_;
    std::size_t nodes_ = 0;
};
} // namespace

Outcome<void> close_facts(std::vector<Condition> &facts, std::size_t inherited, Context &context) {
    LMCAS_PROFILE_SCOPE(CloseFacts);
    return checked([&]() -> Outcome<void> {
        Closure(facts, context).run(inherited);
        return {};
    });
}

Outcome<unsigned> assumed_order(const Expression &left, const Expression &right, Context &context,
    std::optional<unsigned> known_zero_order) {
    return checked([&]() -> Outcome<unsigned> {
        Execution execution(context);
        unsigned possible = orders;
        std::vector<Edge> edges;
        std::optional<Expression> zero;
        const auto append_edge = [&](const Expression &a, const Expression &b, bool strict) {
            for (auto &edge : edges) {
                if (!take(lmcas::detail::structural_equal(edge.from, a, execution)) ||
                    !take(lmcas::detail::structural_equal(edge.to, b, execution))) continue;
                edge.strict |= strict;
                return;
            }
            take(execution.terms(edges.size() + 1));
            edges.push_back({a, b, strict});
        };
        const auto constrain = [&](const Expression &a, const Expression &b, unsigned mask) {
            if (take(lmcas::detail::structural_equal(left, a, execution)) &&
                take(lmcas::detail::structural_equal(right, b, execution))) possible &= mask;
            if (take(lmcas::detail::structural_equal(left, b, execution)) &&
                take(lmcas::detail::structural_equal(right, a, execution))) possible &= reverse(mask);
            if (!a.shape() || !b.shape() || a.shape()->kind != ShapeKind::Scalar || b.shape()->kind != ShapeKind::Scalar) return;
            if (!(mask & greater)) append_edge(a, b, !(mask & equal));
            if (!(mask & less)) append_edge(b, a, !(mask & equal));
        };
        each_fact(execution, [&](const Condition &fact) {
            if (fact.property == Property::Truth && fact.subject.kind() == Kind::Relation) {
                auto mask = relation_mask(*fact.subject.relation_op());
                if (!fact.truth) mask = orders & ~mask;
                constrain(take(fact.subject.child(0)), take(fact.subject.child(1)), mask);
                return;
            }
            if (!fact.truth) return;
            unsigned mask = orders;
            switch (fact.property) {
            case Property::Positive: case Property::PositiveInteger: mask = greater; break;
            case Property::Nonnegative: case Property::Natural: mask = equal | greater; break;
            case Property::Negative: mask = less; break;
            case Property::Nonpositive: mask = less | equal; break;
            case Property::Zero: mask = equal; break;
            default: return;
            }
            if (!zero) {
                if (left.number_properties() && left.number_properties()->zero) zero = left;
                else if (right.number_properties() && right.number_properties()->zero) zero = right;
                else zero = take(integer(0, context));
            }
            constrain(fact.subject, *zero, mask);
        });
        std::vector<Comparison> comparisons;
        std::optional<KnownZeroOrder> known;
        if (known_zero_order) {
            const auto *number = lmcas::detail::number(right);
            if (number && number->is_zero())
                known = KnownZeroOrder{lmcas::detail::ExpressionAccess::get(left),
                    known_endpoint_order(*known_zero_order), known_endpoint_order(reverse(*known_zero_order))};
        }
        bool search = !edges.empty();
        if (search && known && !known->forward && !known->backward && !lmcas::detail::number(left)) {
            search = false;
            for (const auto &edge : edges)
                if (take(lmcas::detail::structural_equal(left, edge.from, execution)) ||
                    take(lmcas::detail::structural_equal(left, edge.to, execution))) {
                    search = true;
                    break;
                }
        }
        const auto forward = search ? reachable(left, right, edges, comparisons, execution, known ? &*known : nullptr) : 0U;
        const auto backward = search ? reachable(right, left, edges, comparisons, execution, known ? &*known : nullptr) : 0U;
        if (forward) possible &= (forward & 2U) ? less : less | equal;
        if (backward) possible &= (backward & 2U) ? greater : greater | equal;
        if (!possible) throw Failure{ErrorCode::ConflictingRules, "contradictory relation hypotheses"};
        return possible;
    });
}

Outcome<std::optional<bool>> assumed_truth(const Expression &value, Context &context) {
    return checked([&]() -> Outcome<std::optional<bool>> {
        Execution execution(context);
        if (!context.assumptions() && !lmcas::detail::AssumptionScope::current(context) &&
            (!ScopedFacts::current(context) || !ScopedFacts::current(context)->facts()))
            return std::optional<bool>{};
        Verdict result = Verdict::Undetermined;
        each_fact(execution, [&](const Condition &fact) {
            if (fact.property == Property::Truth &&
                take(lmcas::detail::structural_equal(value, fact.subject, execution)))
                result = merge(result, verdict(fact.truth));
        });
        if (value.kind() == Kind::Relation) {
            const auto possible = take(assumed_order(take(value.child(0)), take(value.child(1)), context));
            const auto wanted = relation_mask(*value.relation_op());
            if (!(possible & ~wanted)) result = merge(result, Verdict::Proven);
            else if (!(possible & wanted)) result = merge(result, Verdict::Disproven);
        }
        return result == Verdict::Undetermined ? std::optional<bool>{} :
            std::optional<bool>{result == Verdict::Proven};
    });
}
} // namespace lmcas::semantics::detail

namespace lmcas::semantics {

Outcome<Verdict> check_conditions(const std::vector<Condition> &conditions, Context &context) {
    lmcas::detail::Execution execution(context);
    if (conditions.empty()) {
        if (auto ready = execution.check(); !ready) return ready.error();
        return Verdict::Proven;
    }
    lmcas::detail::Recursion recursion(execution);
    if (!recursion) return recursion.error();
    for (const auto &condition : conditions) {
        const auto proof = query(condition, context);
        if (!proof) return proof.error();
        auto verdict = resolve(proof.value(), context);
        if (!verdict || verdict.value() != Verdict::Proven) return verdict;
    }
    return Verdict::Proven;
}

Outcome<Verdict> resolve(const Proof &proof, Context &context) {
    const auto premises = check_conditions(proof.conditions(), context);
    if (!premises) return premises.error();
    return premises.value() == Verdict::Proven ? proof.verdict() : Verdict::Undetermined;
}

Outcome<Proof> conditioned(Proof proof, const std::vector<Condition> &premises, Context &context) {
    const auto valid = check_conditions(premises, context);
    if (!valid) return valid.error();
    if (valid.value() != Verdict::Proven) return detail::SemanticAccess::proof(Verdict::Undetermined);
    return proof;
}

} // namespace lmcas::semantics
