#include "transform_internal.hpp"

namespace lmcas::analysis::transform_detail {
namespace {
std::optional<std::pair<Expression, Expression>> affine(
    const Expression &value, const Expression &variable, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (!work.depends(value, variable)) return std::pair<Expression, Expression>{work.zero, value};
    if (auto slope = work.linear(value, variable)) return std::pair<Expression, Expression>{*slope, work.zero};
    if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
        auto left = affine(take(value.child(0)), variable, work);
        auto right = affine(take(value.child(1)), variable, work);
        if (left && right) return std::pair<Expression, Expression>{
            work.binary(value.kind(), left->first, right->first),
            work.binary(value.kind(), left->second, right->second)};
    }
    return std::nullopt;
}
}
Transform inverse_laplace_core(const Expression &value, const Expression &spectral,
    const Expression &variable, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (auto result = linearity(value, spectral, variable, work, inverse_laplace_core)) return std::move(*result);
    Expression base = value;
    Expression order = work.one;
    if (value.kind() == Kind::Power) {
        const auto exponent = take(value.child(1));
        const auto *stored = detail::number(exponent);
        if (!stored || !stored->is_finite() || !stored->is_integer() || !stored->is_negative())
            throw Unsupported{};
        base = take(value.child(0));
        order = work.negative(take(detail::make_number(stored->exact_integer(work.execution), work.execution)));
    } else if (value.kind() == Kind::Divide && work.is(take(value.child(0)), 1)) {
        base = take(value.child(1));
        if (base.kind() == Kind::Power) {
            const auto exponent = take(base.child(1));
            const auto *stored = detail::number(exponent);
            if (!stored || !stored->is_finite() || !stored->is_integer() || stored->is_negative() || stored->is_zero())
                throw Unsupported{};
            order = take(detail::make_number(stored->exact_integer(work.execution), work.execution));
            base = take(base.child(0));
        }
    } else {
        throw Unsupported{};
    }
    const auto coefficients = affine(base, spectral, work);
    if (!coefficients || work.is(coefficients->first, 0)) throw Unsupported{};
    const auto pole = work.binary(Kind::Divide, work.negative(coefficients->second), coefficients->first);
    const auto degree = work.binary(Kind::Subtract, order, work.one);
    Expression result_value = work.one;
    // Avoid t^0: at t=0 that principal power is undefined in the kernel.
    if (!work.is(degree, 0)) result_value = work.binary(Kind::Divide,
        work.binary(Kind::Power, variable, degree), take(numbers::factorial(degree, work.context())));
    if (!work.is(pole, 0)) result_value = work.binary(Kind::Multiply, result_value,
        work.function(Function::Exp, work.binary(Kind::Multiply, pole, variable)));
    if (!work.is(coefficients->first, 1)) result_value = work.binary(Kind::Divide, result_value,
        work.binary(Kind::Power, coefficients->first, order));
    Transform result{std::move(result_value), {}, {}};
    work.premise(result.conditions, coefficients->first, Property::Finite);
    work.premise(result.conditions, coefficients->first, Property::Nonzero);
    work.premise(result.conditions, coefficients->second, Property::Finite);
    work.laplace_region(result, spectral, work.real_bound(pole, true));
    work.premise(result.conditions, variable, Property::Real);
    work.premise(result.conditions, variable, Property::Nonnegative);
    return result;
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> inverse_laplace(Expression value, Expression spectral,
    Expression variable, Context &context) {
    return transform_detail::run(std::move(value), std::move(spectral), std::move(variable),
        context, transform_detail::inverse_laplace_core);
}
} // namespace lmcas::analysis
