#include "limit_internal.hpp"
#include "expression_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"
#include "integral_internal.hpp"

#include <lmcas/rules.hpp>

namespace lmcas::calculus {
namespace {
using detail::Execution;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

bool finished(const LimitResult &result, const Expression &variable, Execution &execution) {
    const auto *value = std::get_if<Result>(&result);
    if (!value) return true;
    if (value->kind() == ResultKind::Unevaluated || take(detail::occurs_free(value->expression(), variable, execution)))
        return false;
    take(detail::measure(value->expression(), execution));
    auto count = detail::ExpressionAccess::get(value->expression())->occurrences;
    for (const auto &condition : value->conditions()) {
        take(execution.step());
        if (take(semantics::detail::condition_occurs_free(condition, variable, execution))) return false;
        take(semantics::detail::measure_condition(condition, execution, count));
    }
    return true;
}
std::optional<LimitResult> integral_average_limit(
    const Expression &body, const LimitPoint &point, Context &context, Execution &execution) {
    if (point.domain != BindingDomain::Real || body.kind() != ExpressionKind::Divide) return std::nullopt;
    const auto numerator = take(body.child(0));
    if (numerator.kind() != ExpressionKind::Integral) return std::nullopt;
    const auto *coordinate = detail::binding_variable(numerator);
    if (!coordinate) return std::nullopt;
    const auto lower = take(numerator.child(1)), upper = take(numerator.child(2));
    const auto integrand = take(numerator.child(0)), denominator = take(body.child(1));
    if (take(detail::occurs_free(lower, point.variable, execution)) ||
        take(detail::occurs_free(integrand, point.variable, execution))) return std::nullopt;
    const auto finite = take(semantics::query(lower, Property::Finite, context));
    if (finite.verdict() != Verdict::Proven || !finite.conditions().empty()) return std::nullopt;
    std::vector<semantics::Condition> conditions;
    const auto evaluate = [&](const Expression &value, const LimitPoint &approach) -> std::optional<Expression> {
        const auto answer = take(calculus::limit(take(lmcas::limit(value, approach, context)), context));
        const auto *result = std::get_if<Result>(&answer);
        if (!result || result->kind() == ResultKind::Unevaluated) return std::nullopt;
        for (const auto &condition : result->conditions()) {
            if (take(semantics::detail::condition_occurs_free(condition, approach.variable, execution)))
                return std::nullopt;
            conditions.push_back(condition);
        }
        return result->expression();
    };
    const auto destination = evaluate(upper, point);
    if (!destination) return std::nullopt;
    const auto properties = destination->number_properties();
    if (!properties || properties->finite || properties->signbit) return std::nullopt;
    const auto positive_infinity = take(infinity(InfinitySign::Positive, context));
    const auto local = take(detail::fresh_variable(coordinate->symbol_name(), {&body, &point.at}, execution));
    const auto local_body = take(substitute(integrand, take(rule(*coordinate, local, context)), context));
    detail::AssumptionScope scope(context, local, BindingDomain::Real);
    const auto integrable = take(integral_detail::locally_integrable(
        local_body, {local, lower, positive_infinity}, context));
    if (integrable.verdict() != Verdict::Proven) return std::nullopt;
    conditions.insert(conditions.end(), integrable.conditions().begin(), integrable.conditions().end());
    const auto ell = evaluate(local_body, {local, positive_infinity, BindingDomain::Real, LimitDirection::Both});
    const auto ratio = evaluate(take(divide(upper, denominator, context)), point);
    if (!ell || !ratio) return std::nullopt;
    for (const auto *value : {&*ell, &*ratio}) {
        const auto valid = take(semantics::query(*value, Property::Finite, context));
        if (valid.verdict() != Verdict::Proven || !valid.conditions().empty()) return std::nullopt;
    }
    const auto product = take(semantics::simplify(take(multiply(*ell, *ratio, context)), context));
    conditions.insert(conditions.end(), product.conditions().begin(), product.conditions().end());
    return LimitResult{Access::result(conditions.empty() ? ResultKind::Value : ResultKind::Conditional,
        product.expression(), std::move(conditions))};
}
} // namespace

Outcome<LimitResult> limit(Expression input, Context &context) {
    return detail::guarded([&]() -> Outcome<LimitResult> {
        try {
            Execution execution(context);
            take(detail::measure(input, execution));
            if (input.kind() != ExpressionKind::Limit)
                return Failure{ErrorCode::InvalidArgument, "limit evaluation requires a Limit expression"};
            detail::Recursion recursion(execution);
            if (!recursion) return recursion.error();
            const auto &binding = std::get<detail::LimitVariable>(
                detail::compound(*detail::ExpressionAccess::get(input))->metadata);
            auto point = take(input.child(1));
            const auto defined = take(semantics::query(point, Property::Defined, context));
            if (defined.verdict() == Verdict::Disproven && defined.conditions().empty())
                return Failure{ErrorCode::Domain, "limit approach point is undefined"};
            if (defined.verdict() != Verdict::Proven || !defined.conditions().empty())
                return LimitResult{Access::result(ResultKind::Unevaluated, std::move(input), {})};
            if (binding.domain == BindingDomain::Real) {
                const auto real = take(semantics::query(point, Property::ExtendedReal, context));
                if (real.verdict() == Verdict::Disproven && real.conditions().empty())
                    return Failure{ErrorCode::Domain, "real limit requires an extended-real approach point"};
                if (real.verdict() != Verdict::Proven || !real.conditions().empty())
                    return LimitResult{Access::result(ResultKind::Unevaluated, std::move(input), {})};
            }
            const auto original_body = take(input.child(0));
            if (!take(detail::occurs_free(original_body, binding.variable, execution))) {
                const auto property = binding.domain == BindingDomain::Real ? Property::ExtendedReal : Property::Defined;
                const auto valid = take(semantics::query(original_body, property, context));
                if (valid.verdict() == Verdict::Disproven && valid.conditions().empty())
                    return Failure{ErrorCode::Domain, "constant limit is outside the requested domain"};
                if (valid.verdict() == Verdict::Proven && valid.conditions().empty())
                    return LimitResult{Access::result(ResultKind::Value, original_body, {})};
                return LimitResult{Access::result(ResultKind::Unevaluated, std::move(input), {})};
            }
            const auto local = take(detail::fresh_variable("__limit", {&input, &binding.variable}, execution));
            auto body = [&]() {
                detail::AssumptionScope original(context, binding.variable, binding.domain);
                detail::AssumptionScope rebound(context, local, binding.domain);
                return take(substitute(take(input.child(0)), take(rule(binding.variable, local, context)), context));
            }();
            if (const auto average = integral_average_limit(body,
                {local, point, binding.domain, binding.direction}, context, execution)) return *average;
            std::optional<LimitResult> result;
            {
                detail::AssumptionScope scope(context, local, binding.domain);
                const auto properties = point.number_properties();
                if (properties && !properties->finite) {
                    if (binding.domain == BindingDomain::Real) {
                        // The reciprocal parameter traverses exactly the requested tail.
                        auto reciprocal = take(divide(take(integer(properties->signbit ? -1 : 1, context)), local, context));
                        auto transformed = take(substitute(std::move(body), take(rule(local, std::move(reciprocal), context)), context));
                        const LimitPoint approach{local, take(integer(0, context)), BindingDomain::Real, LimitDirection::FromAbove};
                        result = take(detail::finite_limit(transformed, approach, context));
                        if (!result) result = take(detail::escape_limit(transformed, approach, context));
                    }
                } else {
                    const LimitPoint approach{local, std::move(point), binding.domain, binding.direction};
                    result = take(detail::finite_limit(body, approach, context));
                    if (!result) result = take(detail::escape_limit(body, approach, context));
                }
            }
            if (result && finished(*result, local, execution)) return std::move(*result);
            return LimitResult{Access::result(ResultKind::Unevaluated, std::move(input), {})};
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::calculus

namespace lmcas::detail {
Outcome<bool> limit_has_rounding(const Expression &expression, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    auto checked = execution.step();
    if (!checked) return checked.error();
    if (expression.precision()) return true;
    for (std::size_t i = 0; i < expression.child_count(); ++i) {
        auto child = expression.child(i);
        if (!child) return child.error();
        auto result = limit_has_rounding(child.value(), execution);
        if (!result || result.value()) return result;
    }
    return false;
}

Outcome<semantics::Result> limit_value(Expression input, Context &context) {
    auto result = calculus::limit(std::move(input), context);
    if (!result) return result.error();
    if (auto *value = std::get_if<semantics::Result>(&result.value())) return std::move(*value);
    return Failure{ErrorCode::Domain, "limit does not exist"};
}
} // namespace lmcas::detail
