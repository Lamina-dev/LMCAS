#include <lmcas/calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/rules.hpp>

#include "core/expression_internal.hpp"

namespace lmcas::calculus {
namespace {
using semantics::Property;
using semantics::Verdict;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

const Expression *known(const LimitResult &result) {
    const auto *value = std::get_if<semantics::Result>(&result);
    return value && value->kind() == semantics::ResultKind::Value && value->conditions().empty() ?
        &value->expression() : nullptr;
}

bool divergent(const LimitResult &result) {
    if (std::holds_alternative<LimitDoesNotExist>(result)) return true;
    const auto *value = known(result);
    return value && value->number_properties() && !value->number_properties()->finite;
}

Verdict different(const Expression &left, const Expression &right, Context &context) {
    // A jump requires a nonzero difference at the admitted parameter values.
    auto difference = take(subtract(left, right, context));
    auto proof = take(semantics::query(difference, Property::Nonzero, context)).verdict();
    if (proof != Verdict::Undetermined) return proof;
    const auto expanded = take(algebra::expand(difference, context));
    if (expanded.conditions().empty()) {
        const auto simplified = take(semantics::simplify(expanded.expression(), context));
        if (simplified.conditions().empty()) {
            difference = simplified.expression();
            proof = take(semantics::query(difference, Property::Nonzero, context)).verdict();
            if (proof != Verdict::Undetermined) return proof;
        }
    }
    const auto same = take(semantics::equivalent(left, right, context));
    return same.verdict() == Verdict::Proven && same.conditions().empty() ?
        Verdict::Disproven : Verdict::Undetermined;
}
} // namespace

Outcome<std::optional<Continuity>> continuity_at(
    Expression value, Expression variable, Expression point, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<Continuity>> {
        try {
            detail::Execution execution(context);
            take(detail::measure(value, execution));
            take(detail::measure(variable, execution));
            take(detail::measure(point, execution));
            if (variable.kind() != ExpressionKind::Symbol ||
                (value.shape() && value.shape()->kind != ShapeKind::Scalar) ||
                (point.shape() && point.shape()->kind != ShapeKind::Scalar))
                return Failure{ErrorCode::InvalidArgument, "continuity requires scalar values and a symbol variable"};
            if (!point.shape()) return std::optional<Continuity>{};
            const auto defined = take(semantics::query(point, Property::Defined, context)).verdict();
            if (defined == Verdict::Disproven)
                return Failure{ErrorCode::Domain, "continuity point is undefined"};
            if (defined != Verdict::Proven) return std::optional<Continuity>{};
            const auto real = take(semantics::query(point, Property::Real, context)).verdict();
            if (real == Verdict::Disproven)
                return Failure{ErrorCode::Domain, "continuity requires a finite real point"};
            if (real != Verdict::Proven) return std::optional<Continuity>{};

            const auto side = [&](LimitDirection direction) {
                return take(calculus::limit(take(lmcas::limit(value,
                    {variable, point, BindingDomain::Real, direction}, context)), context));
            };
            const auto left = side(LimitDirection::FromBelow);
            const auto right = side(LimitDirection::FromAbove);
            if (divergent(left) || divergent(right)) return std::optional<Continuity>{Continuity::Essential};
            const auto *a = known(left), *b = known(right);
            if (!a || !b) return std::optional<Continuity>{};
            if (take(semantics::query(*a, Property::Real, context)).verdict() != Verdict::Proven ||
                take(semantics::query(*b, Property::Real, context)).verdict() != Verdict::Proven)
                return std::optional<Continuity>{};
            const auto sides = different(*a, *b, context);
            if (sides == Verdict::Proven) return std::optional<Continuity>{Continuity::Jump};
            if (sides != Verdict::Disproven) return std::optional<Continuity>{};

            // Only point evaluation may turn a Domain failure into a removable hole.
            auto at = substitute(value, take(rule(variable, point, context)), context);
            if (!at) {
                if (at.error().code == ErrorCode::Domain) return std::optional<Continuity>{Continuity::Removable};
                return at.error();
            }
            const auto point_defined = take(semantics::query(at.value(), Property::Defined, context)).verdict();
            if (point_defined == Verdict::Disproven) return std::optional<Continuity>{Continuity::Removable};
            if (point_defined != Verdict::Proven) return std::optional<Continuity>{};
            auto simplified = take(semantics::simplify(at.value(), context));
            if (!simplified.conditions().empty()) return std::optional<Continuity>{};
            const auto comparison = different(*a, simplified.expression(), context);
            if (comparison == Verdict::Disproven) return std::optional<Continuity>{Continuity::Continuous};
            if (comparison == Verdict::Proven) return std::optional<Continuity>{Continuity::Removable};
            return std::optional<Continuity>{};
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::calculus
