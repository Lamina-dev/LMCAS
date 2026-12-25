#include "reasoning.hpp"
#include "piecewise_internal.hpp"
#include "real_order.hpp"
#include "numeric/rounding_internal.hpp"
#include "core/profile.hpp"

namespace lmcas::semantics::detail {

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

bool value_binding(Context &context) {
    for (auto scope = lmcas::detail::AssumptionScope::current(context); scope; scope = scope->parent())
        if (scope->domain() == BindingDomain::Value && scope->variable() &&
            scope->variable()->symbol_domain() == SymbolDomain::Complex) return true;
    return false;
}

bool special_cut(Function function) {
    switch (function) {
    case Function::Ln: case Function::Sqrt: case Function::Arg:
    case Function::Ei: case Function::E1: case Function::Ci: case Function::Li:
    case Function::LambertW: case Function::LambertWMinusOne:
    case Function::EllipticE: case Function::EllipticK: return true;
    default: return false;
    }
}

bool number_is(const Expression &expression, std::int64_t value, Execution &execution) {
    const auto *number = lmcas::detail::number(expression);
    if (!number) return false;
    if (value == 0) return number->is_zero();
    if (!number->is_finite() || !number->is_integer() ||
        number->is_negative() != (value < 0)) return false;
    return take(number->compare(take(lmcas::detail::Number::integer(value, execution)), execution)) == 0;
}

Reasoning::Reasoning(Context &context, const Reasoning *parent)
    : scoped_facts_(context, parent && parent->scoped_facts_.structural()), execution_(context),
      facts_(scoped_facts_.facts()), numeric_hypotheses_(parent && parent->numeric_hypotheses_),
      matching_hypothesis_(SemanticAccess::environment(context).matching_hypothesis) {
    if (facts_)
        for (const auto &fact : *facts_) {
            take(execution_.step());
            relational_ |= fact.property == Property::Truth && fact.subject.kind() == Kind::Relation;
            zero_facts_ |= !fact.scope && fact.truth && fact.property == Property::Zero;
        }
}

void Reasoning::measure(const Expression &expression, std::size_t &count) {
    take(lmcas::detail::measure(expression, execution_));
    const auto nodes = lmcas::detail::ExpressionAccess::get(expression)->occurrences;
    if (nodes > execution_.limits().max_output_nodes - count)
        throw Failure{ErrorCode::ResourceLimit, "semantic expression occurrence budget exhausted"};
    count += nodes;
}

void Reasoning::measure(const Condition &condition, std::size_t &count) {
    take(detail::measure_condition(condition, execution_, count));
}

void Reasoning::measure(const Expression &expression) {
    std::size_t count = 0;
    measure(expression, count);
}

Cached &Reasoning::cached(const Expression &expression) {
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

Facts Reasoning::infer(const Expression &expression) {
    if (!scoped_facts_.active(context())) return Reasoning(context(), this).infer(expression);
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
    const bool structural = scoped_facts_.structural();
    const auto mode = static_cast<unsigned>(structural);
    if (entry.facts[mode] && entry.matching_hypothesis[mode] == matching_hypothesis_ &&
        entry.relational[mode] == relational_) {
        LMCAS_PROFILE_COUNT(InferCacheHit);
        return *entry.facts[mode];
    }
    Facts result = infer_value(expression);
    const bool sign_known = result.values != 0 &&
        ((result.values & ~negative) == 0 || (result.values & ~positive) == 0 || result.values == zero);
    if (!structural && !result.approximate && !sign_known && (result.values & real) &&
        expression.shape() == Shape{} && !lmcas::detail::ExpressionAccess::get(expression)->has_symbol) {
        const auto sign = lmcas::detail::certify_real_sign(expression, execution_);
        if (!sign) {
            if (sign.error().code != ErrorCode::Domain) throw sign.error();
            result.values = undefined;
        } else if (sign.value()) {
            result.values &= *sign.value() < 0 ? negative : *sign.value() > 0 ? positive : zero;
        } else if ((result.values & zero) && result.is(Property::Real) &&
                   (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract)) {
            // A shifted branch can meet a factor or a pole. Only a
            // separating enclosure proves that their difference is nonzero.
            constexpr auto branches = (std::uint64_t{1} << (static_cast<unsigned>(Function::LambertW) % 64)) |
                (std::uint64_t{1} << (static_cast<unsigned>(Function::LambertWMinusOne) % 64));
            const auto a = take(expression.child(0)), b = take(expression.child(1));
            const bool translated_exp = (a.function() == Function::Exp && b.number_properties()) ||
                (b.function() == Function::Exp && a.number_properties());
            if (translated_exp || (polynomial_shape(expression).functions & branches)) {
                const auto order = take(lmcas::detail::enclose_closed_real_sign(expression, execution_, false));
                if (order) result.values &= *order < 0 ? negative : *order > 0 ? positive : zero;
            }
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
            if (!structural && fact.truth && (mask & ~nonzero) == 0 &&
                (result.values & ~nonzero) && fact.subject.shape() &&
                fact.subject.shape()->kind == ShapeKind::Scalar &&
                visible(fact.subject, frame) && nonzero_factor(fact.subject, expression)) {
                // Factor facts inherit the source premise's scope and extended-number domain.
                result.values &= nonzero;
            }
            const auto allowed = fact.truth ? mask : all & ~mask;
            if (!structural && !matching_hypothesis_ && !result.approximate && result.is(Property::Finite) &&
                (result.values & ~allowed) && same_polynomial(expression, fact.subject, frame))
                result.values &= allowed;
        }
    };
    if (facts_) apply(*facts_, scoped_facts_.scope());
    for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.scope(); scope = scope->parent())
        if (scope->conditions()) apply(*scope->conditions(), scope);
    if (!structural && relational_ && result.is(Property::ExtendedReal) &&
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

Facts Reasoning::structural_facts(const Expression &expression) {
    if (scoped_facts_.structural()) return infer(expression);
    // Predicates and premise closure can re-enter through public queries.
    struct Guard {
        bool &value;
        ~Guard() { value = false; }
    } guard{scoped_facts_.structural_};
    scoped_facts_.structural_ = true;
    return infer(expression);
}

Facts Reasoning::property_facts(const Expression &expression, Property property) {
    // Resolve structural facts before equivalent-expression and order searches.
    const auto facts = structural_facts(expression);
    if (scoped_facts_.structural()) return facts;
    if (verdict(facts.values, property) == Verdict::Undetermined ||
        ((facts.values & undefined) && facts.values != undefined)) return infer(expression);
    return facts;
}

bool Reasoning::is(const Expression &expression, Property property) {
    return property_facts(expression, property).is(property);
}

Outcome<Proof> Reasoning::query_property(const Expression &expression, Property property, bool full) {
    LMCAS_PROFILE_SCOPE(Query);
#ifdef LMCAS_KERNEL_PROFILE
    struct ActiveQuery {
        const SemanticAccess::Environment *environment;
        const lmcas::detail::Node *node;
        Property property;
        const lmcas::detail::AssumptionScope *scope;
        const std::vector<Condition> *facts;
        std::size_t size;
        bool matching, full;
        const ActiveQuery *parent;
    };
    static thread_local const ActiveQuery *active = nullptr;
    const ActiveQuery current{&SemanticAccess::environment(context()),
        lmcas::detail::ExpressionAccess::get(expression), property, lmcas::detail::AssumptionScope::current(context()),
        facts_, facts_ ? facts_->size() : 0,
        matching_hypothesis_, full, active};
    for (auto previous = active; previous; previous = previous->parent)
        if (previous->environment == current.environment && previous->node == current.node &&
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

std::optional<std::size_t> Reasoning::select_piecewise(const Expression &expression) {
    return take(lmcas::detail::select_piecewise(expression, execution_));
}

Facts Reasoning::piecewise_facts(const Expression &expression) {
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
            Reasoning branch(context(), this);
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
            Reasoning predicate(context(), this);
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

} // namespace lmcas::semantics::detail
