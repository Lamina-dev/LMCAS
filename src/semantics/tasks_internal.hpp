#pragma once

#include "core/expression_internal.hpp"
#include "internal.hpp"
#include "scope.hpp"

namespace lmcas::semantics::detail {

void retain_dependencies(const Expression &input, std::vector<Condition> &conditions,
                         lmcas::detail::Execution &execution, const Expression *bound = nullptr);

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
inline void take(Outcome<void> result) { if (!result) throw result.error(); }

template<class F> auto checked(F &&call) -> decltype(call()) {
    try { return call(); }
    catch (const Failure &failure) { return failure; }
    catch (const std::bad_alloc &) { return Failure{ErrorCode::AllocationFailure, "semantic allocation failed"}; }
    catch (const std::length_error &) { return Failure{ErrorCode::ResourceLimit, "semantic storage limit exceeded"}; }
}

inline bool visible(const Expression &value, const lmcas::detail::AssumptionScope *frame,
                    lmcas::detail::Execution &execution) {
    if (!frame)
        if (const auto active = ScopedFacts::current(execution.context())) frame = active->base_scope();
    for (auto scope = lmcas::detail::AssumptionScope::current(execution.context());
         scope != frame; scope = scope->parent()) {
        take(execution.step());
        if (scope->variable() && take(lmcas::detail::occurs_free(value, *scope->variable(), execution)))
            return false;
    }
    return true;
}

inline bool condition_visible(const Condition &fact, const lmcas::detail::AssumptionScope *frame,
                              lmcas::detail::Execution &execution) {
    if (!frame)
        if (const auto active = ScopedFacts::current(execution.context())) frame = active->base_scope();
    if (frame == lmcas::detail::AssumptionScope::current(execution.context())) return true;
    if (fact.scope) {
        for (auto scope = lmcas::detail::AssumptionScope::current(execution.context());
             scope != frame; scope = scope->parent()) {
            take(execution.step());
            if (!scope->variable()) continue;
            if (take(lmcas::detail::occurs_free(fact.scope->interval, *scope->variable(), execution))) return false;
            if (!take(lmcas::detail::structural_equal(*scope->variable(), fact.scope->variable, execution)) &&
                take(lmcas::detail::occurs_free(fact.subject, *scope->variable(), execution))) return false;
        }
        return true;
    }
    if (fact.property != Property::Periodic) return visible(fact.subject, frame, execution);
    const auto coordinate = take(period_coordinate(fact.subject, execution.context()));
    for (auto scope = lmcas::detail::AssumptionScope::current(execution.context());
         scope != frame; scope = scope->parent()) {
        take(execution.step());
        if (scope->variable() &&
            !take(lmcas::detail::structural_equal(*scope->variable(), coordinate, execution)) &&
            take(lmcas::detail::occurs_free(fact.subject, *scope->variable(), execution))) return false;
    }
    return true;
}

template<class F> void each_fact(lmcas::detail::Execution &execution, F &&call) {
    const auto visit = [&](const std::vector<Condition> &facts, const lmcas::detail::AssumptionScope *frame) {
        for (const auto &fact : facts) {
            take(execution.step());
            if (condition_visible(fact, frame, execution)) call(fact);
        }
    };
    if (const auto frame = ScopedFacts::current(execution.context())) {
        if (frame->facts()) visit(*frame->facts(), frame->scope());
    } else if (execution.context().assumptions()) visit(execution.context().assumptions()->facts(), nullptr);
    const auto active = ScopedFacts::current(execution.context());
    const auto base = active ? (active->facts() ? active->scope() : active->base_scope()) : nullptr;
    for (auto scope = lmcas::detail::AssumptionScope::current(execution.context()); scope != base; scope = scope->parent())
        if (scope->conditions()) visit(*scope->conditions(), scope);
}

inline Verdict verdict(bool value) { return value ? Verdict::Proven : Verdict::Disproven; }
inline Verdict opposite(Verdict value) {
    return value == Verdict::Undetermined ? value : verdict(value == Verdict::Disproven);
}
inline Verdict merge(Verdict left, Verdict right) {
    if (left == Verdict::Undetermined) return right;
    if (right != Verdict::Undetermined && left != right)
        throw Failure{ErrorCode::ConflictingRules, "contradictory semantic hypotheses"};
    return left;
}

} // namespace lmcas::semantics::detail
