#include <lmcas/calculus.hpp>
#include <lmcas/rules.hpp>

#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

namespace lmcas::calculus {
namespace {
using detail::Execution;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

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
        catch (const Failure &failure) { return failure; }
    });
}

void append(std::vector<Condition> &conditions, const std::vector<Condition> &premises, Execution &execution) {
    for (const auto &condition : premises) {
        bool found = false;
        for (const auto &existing : conditions) {
            take(execution.step());
            if (take(semantics::detail::condition_equal(existing, condition, execution))) {
                found = true;
                break;
            }
        }
        if (!found) {
            take(execution.terms(conditions.size() + 1));
            conditions.push_back(condition);
        }
    }
}

Result finish(Expression value, std::vector<Condition> conditions, Execution &execution) {
    take(detail::measure(value, execution));
    auto count = detail::ExpressionAccess::get(value)->occurrences;
    for (const auto &condition : conditions) {
        take(execution.step());
        take(semantics::detail::measure_condition(condition, execution, count));
    }
    const auto kind = conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
    return Access::result(kind, std::move(value), std::move(conditions));
}
} // namespace

Outcome<std::optional<solve::PolynomialSolutions>> preimages(
    Expression value, Expression variable, Expression target, solve::RootDomain domain, Context &context) {
    return guarded([&]() -> Outcome<std::optional<solve::PolynomialSolutions>> {
        Execution execution(context);
        take(detail::measure(value, execution));
        take(detail::measure(variable, execution));
        take(detail::measure(target, execution));
        if (variable.kind() != ExpressionKind::Symbol)
            return Failure{ErrorCode::InvalidArgument, "inverse variable must be a symbol"};
        if ((value.shape() && value.shape()->kind != ShapeKind::Scalar) ||
            (target.shape() && target.shape()->kind != ShapeKind::Scalar))
            return Failure{ErrorCode::InvalidArgument, "inverse calculus requires scalar values"};
        if (!value.shape() || !target.shape()) return std::optional<solve::PolynomialSolutions>{};
        const auto local = take(detail::fresh_variable("__inverse", {&value, &variable, &target}, execution));
        // Rebinding the body keeps target variables in their outer scope.
        auto body = take(substitute(std::move(value), take(rule(variable, local, context)), context));
        auto equation = take(subtract(std::move(body), std::move(target), context));
        return solve::polynomial(std::move(equation), local, domain, context);
    });
}

Outcome<std::optional<Result>> inverse_derivative(
    Expression value, Expression variable, Expression target, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Execution execution(context);
        const auto solutions = take(preimages(value, variable, std::move(target), solve::RootDomain::Real, context));
        if (!solutions) return std::optional<Result>{};
        if (std::holds_alternative<solve::NoPolynomialSolutions>(*solutions))
            return Failure{ErrorCode::Domain, "inverse derivative has no real preimage"};
        const auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*solutions);
        if (!finite || finite->roots.size() != 1) return std::optional<Result>{};

        auto task = take(derivative(std::move(value),
            {std::move(variable), finite->roots.front().value, BindingDomain::Real}, context));
        const auto slope = take(differentiate(std::move(task), context));
        if (slope.kind() == ResultKind::Unevaluated) return std::optional<Result>{};
        std::vector<Condition> conditions;
        append(conditions, finite->conditions, execution);
        append(conditions, slope.conditions(), execution);
        const auto nonzero = [&] {
            detail::AssumptionScope scope(context, conditions);
            return take(semantics::query(slope.expression(), Property::Nonzero, context));
        }();
        if (nonzero.verdict() == Verdict::Disproven)
            return Failure{ErrorCode::Domain, "inverse derivative is singular"};
        if (nonzero.verdict() != Verdict::Proven) return std::optional<Result>{};
        append(conditions, nonzero.conditions(), execution);
        const auto reciprocal = [&] {
            detail::AssumptionScope scope(context, conditions);
            return take(semantics::simplify(take(divide(take(integer(1, context)), slope.expression(), context)), context));
        }();
        append(conditions, reciprocal.conditions(), execution);
        return std::optional<Result>{finish(reciprocal.expression(), std::move(conditions), execution)};
    });
}
} // namespace lmcas::calculus
