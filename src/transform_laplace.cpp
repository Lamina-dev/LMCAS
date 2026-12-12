#include "transform_internal.hpp"

namespace lmcas::analysis::transform_detail {
namespace {
std::optional<std::pair<Expression, Expression>> exponential_factor(
    const Expression &value, const Expression &variable, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (value.function() == Function::Exp) {
        if (auto rate = work.linear(take(value.child(0)), variable))
            return std::pair<Expression, Expression>{*rate, work.one};
    }
    if (value.kind() == Kind::Multiply) {
        for (std::size_t i = 0; i < 2; ++i) {
            auto found = exponential_factor(take(value.child(i)), variable, work);
            if (found) {
                const auto other = take(value.child(1 - i));
                found->second = work.is(found->second, 1) ? other :
                    work.binary(Kind::Multiply, found->second, other);
                return found;
            }
        }
    }
    return std::nullopt;
}
}

Transform laplace_core(const Expression &value, const Expression &variable,
    const Expression &spectral, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (auto result = linearity(value, variable, spectral, work, laplace_core)) return std::move(*result);
    if (!work.depends(value, variable)) {
        Transform result{work.binary(Kind::Divide, value, spectral), {}, {}};
        work.premise(result.conditions, value, Property::Finite);
        work.laplace_region(result, spectral, work.zero);
        return result;
    }
    if (const auto degree = work.degree(value, variable)) {
        Transform result{work.binary(Kind::Divide, take(numbers::factorial(*degree, work.context())),
            work.binary(Kind::Power, spectral, work.binary(Kind::Add, *degree, work.one))), {}, {}};
        work.laplace_region(result, spectral, work.zero);
        return result;
    }
    if (const auto shift = exponential_factor(value, variable, work)) {
        auto result = laplace_core(shift->second, variable, spectral, work);
        work.premise(result.conditions, shift->first, Property::Finite);
        const auto argument = work.binary(Kind::Subtract, spectral, shift->first);
        result.value = work.replace(result.value, spectral, argument);
        const auto bound = work.real_bound(shift->first, true);
        const auto region_argument = work.binary(Kind::Subtract, spectral, bound);
        auto region = std::move(result.region);
        for (auto &condition : region) {
            condition.subject = work.replace(condition.subject, spectral, region_argument);
            work.append(result.region, std::move(condition), true);
        }
        work.premise(result.region, spectral, Property::Real, true);
        return result;
    }
    const auto function = value.function();
    if (function == Function::Sin || function == Function::Cos ||
        function == Function::Sinh || function == Function::Cosh) {
        const auto frequency = work.linear(take(value.child(0)), variable);
        if (!frequency) throw Unsupported{};
        const bool hyperbolic = function == Function::Sinh || function == Function::Cosh;
        const bool odd = function == Function::Sin || function == Function::Sinh;
        const auto denominator = work.binary(hyperbolic ? Kind::Subtract : Kind::Add,
            work.binary(Kind::Power, spectral, work.number(2)),
            work.binary(Kind::Power, *frequency, work.number(2)));
        Transform result{work.binary(Kind::Divide, odd ? *frequency : spectral, denominator), {}, {}};
        work.premise(result.conditions, *frequency, Property::Finite);
        Expression bound = work.zero;
        if (hyperbolic) {
            if (frequency->kind() == Kind::Complex)
                bound = work.function(Function::Abs, take(frequency->child(0)));
            else
                bound = work.function(Function::Abs, *frequency);
        } else {
            bound = work.real_bound(*frequency, false);
        }
        work.laplace_region(result, spectral, bound);
        return result;
    }
    throw Unsupported{};
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> laplace(Expression value, Expression variable,
    Expression spectral, Context &context) {
    return transform_detail::run(std::move(value), std::move(variable), std::move(spectral),
        context, transform_detail::laplace_core);
}
} // namespace lmcas::analysis
