#include "reasoning.hpp"

namespace lmcas::semantics::detail {

Facts Reasoning::binding_facts(const Expression &expression) {
    const auto &evaluated = binding_result(expression);
    if (!evaluated) {
        if (evaluated.error().code == ErrorCode::Domain) return {undefined, false};
        throw evaluated.error();
    }
    const auto &result = evaluated.value();
    if (result.kind() == ResultKind::Value && result.conditions().empty() && !same(expression, result.expression()))
        return infer(result.expression());
    if (expression.kind() != Kind::SetBuilder) return {all, has_approximation(expression)};

    const auto domain = infer(take(expression.child(1)));
    lmcas::detail::AssumptionScope scope(context(), *lmcas::detail::binding_variable(expression), BindingDomain::Value);
    Reasoning scoped(context());
    const auto predicate = scoped.infer(take(expression.child(0)));
    if (domain.values == undefined || predicate.values == undefined) return {undefined, has_approximation(expression)};
    return {(domain.values & undefined) || (predicate.values & undefined) ? all : defined,
        has_approximation(expression)};
}

const Outcome<Result> &Reasoning::binding_result(const Expression &expression) {
    take(execution_.step());
    const auto hash = structural_hash(expression);
    const auto range = evaluated_bindings_.equal_range(hash);
    for (auto entry = range.first; entry != range.second; ++entry)
        if (same(expression, entry->second.expression)) return entry->second.result;
    struct Active {
        const SemanticAccess::Environment *environment;
        const Expression *expression;
        const Active *parent;
    };
    static thread_local const Active *active = nullptr;
    const auto *environment = &SemanticAccess::environment(context());
    for (auto frame = active; frame; frame = frame->parent)
        if (frame->environment == environment && same(expression, *frame->expression)) {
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
    } guard{active, {environment, &expression, active}};
    active = &guard.frame;
    auto result = evaluate_binding(expression, *this);
    return evaluated_bindings_.emplace(hash, EvaluatedBinding{expression, std::move(result)})->second.result;
}

Expression Reasoning::rewrite_binding(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
    if (expression.kind() == Kind::Quantifier || expression.kind() == Kind::SetBuilder) {
        const auto &evaluated = binding_result(expression);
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
    const auto &evaluated = binding_result(rebuilt);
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

} // namespace lmcas::semantics::detail
