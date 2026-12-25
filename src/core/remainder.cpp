#include <lmcas/numbers.hpp>

#include "remainder_internal.hpp"

namespace lmcas {
namespace {
using detail::Execution;
using detail::Kind;
using detail::Number;
using semantics::Property;
using semantics::Verdict;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

void take(Outcome<void> result) {
    if (!result) throw result.error();
}

Expression numeric_remainder(const Number &dividend, const Number &divisor,
    std::int64_t precision, Execution &execution) {
    if (!dividend.is_finite() || !divisor.is_finite())
        throw Failure{ErrorCode::Domain, "remainder requires finite real operands"};
    if (divisor.is_zero()) throw Failure{ErrorCode::Domain, "remainder divisor is zero"};
    std::optional<Number> exact_dividend, exact_divisor;
    if (dividend.is_approximate()) exact_dividend.emplace(take(dividend.exact_value(execution)));
    if (divisor.is_approximate()) exact_divisor.emplace(take(divisor.exact_value(execution)));
    const auto &a = exact_dividend ? *exact_dividend : dividend;
    const auto &b = exact_divisor ? *exact_divisor : divisor;
    auto result = [&]() -> Number {
        if (a.is_integer() && b.is_integer()) {
            auto division = take(Number::integer_divmod(a, b, execution));
            return std::move(division[1]);
        }
        auto quotient = take(Number::divide(a, b, execution));
        auto truncated = take(quotient.integer_image(quotient.is_negative() ? Function::Ceil : Function::Floor, execution));
        auto product = take(Number::multiply(truncated, b, execution));
        return take(Number::subtract(a, product, execution));
    }();
    if (precision) result = take(result.approximate(precision, execution));
    return take(detail::make_number(std::move(result), execution));
}
} // namespace

Outcome<Expression> detail::remainder(Expression dividend, Expression divisor,
    Execution &execution, bool expand_closed) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            auto &context = execution.context();
            Recursion recursion(execution);
            if (!recursion) return recursion.error();
            take(execution.step());
            for (const auto *value : {&dividend, &divisor}) {
                take(detail::measure(*value, execution));
                if (value->shape() && value->shape()->kind != ShapeKind::Scalar)
                    return Failure{ErrorCode::InvalidArgument, "remainder requires scalar operands"};
                if (detail::ExpressionAccess::get(*value)->has_quantity)
                    return Failure{ErrorCode::InvalidArgument, "remainder requires operands without units"};
            }
            auto precision = std::max(dividend.precision(), divisor.precision());
            const auto *a = detail::number(dividend), *b = detail::number(divisor);
            if (a && b) return numeric_remainder(*a, *b, precision, execution);

            const auto simplify = [&](Expression value) {
                auto result = take(semantics::simplify(value, context));
                if (result.kind() == semantics::ResultKind::Value && result.conditions().empty())
                    return result.expression();
                return value;
            };
            dividend = simplify(std::move(dividend));
            divisor = simplify(std::move(divisor));
            const auto require = [&](const Expression &value, Property property) {
                auto proof = take(semantics::query(value, property, context));
                if (!proof.conditions().empty()) return false;
                if (proof.verdict() == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, property == Property::Real ?
                        "remainder requires finite real operands" : "remainder divisor is zero"};
                return proof.verdict() == Verdict::Proven;
            };
            const bool real_dividend = require(dividend, Property::Real);
            const bool real_divisor = require(divisor, Property::Real);
            const bool nonzero_divisor = require(divisor, Property::Nonzero);
            const auto unevaluated = [&]() {
                return detail::checked_compound(Kind::Call, {dividend, divisor}, 0, 0, 0, execution, Function::Remainder);
            };
            if (!real_dividend || !real_divisor || !nonzero_divisor ||
                !take(numbers::is_concrete_scalar(dividend, context)) ||
                !take(numbers::is_concrete_scalar(divisor, context)))
                return unevaluated();

            // Keep unresolved operands in one call: expanding their quotient
            // would round too early when a later substitution supplies decimals.
            auto left = take(detail::exact_stored_entry(dividend, precision, execution));
            auto right = take(detail::exact_stored_entry(divisor, precision, execution));
            if (!left || !right) return unevaluated();
            a = detail::number(*left);
            b = detail::number(*right);
            if (a && b) return numeric_remainder(*a, *b, precision, execution);
            if (!expand_closed) return unevaluated();
            dividend = std::move(*left);
            divisor = std::move(*right);

            auto quotient = simplify(take(divide(dividend, divisor, context)));
            auto truncated = [&]() {
                if (const auto *number = detail::number(quotient))
                    return take(detail::make_number(number->integer_image(
                        number->is_negative() ? Function::Ceil : Function::Floor, execution), execution));
                // sign(q) * floor(abs(q)) is truncation toward zero.
                auto sign = take(apply(Function::Sign, quotient, context));
                auto magnitude = take(apply(Function::Abs, std::move(quotient), context));
                magnitude = take(apply(Function::Floor, std::move(magnitude), context));
                return take(multiply(std::move(sign), std::move(magnitude), context));
            }();
            auto product = take(multiply(std::move(truncated), divisor, context));
            auto result = take(subtract(dividend, std::move(product), context));
            if (precision) return detail::round_result(std::move(result), precision, execution);
            return simplify(std::move(result));
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<Expression> remainder(Expression dividend, Expression divisor, Context &context) {
    Execution execution(context);
    return detail::remainder(std::move(dividend), std::move(divisor), execution, false);
}
} // namespace lmcas
