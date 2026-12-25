#include "internal.hpp"

#include <lmcas/numbers.hpp>

namespace lmcas::analysis::transform_detail {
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

namespace {
Expression digamma(const Expression &order, Work &work) {
    const auto *n = detail::number(order);
    if (!n || !n->is_integer() || work.is(order, 1)) return work.function(Function::Digamma, order);
    // psi(n) = psi(1) + H_(n-1), with psi(1) = -EulerGamma.
    const auto shift = work.binary(Kind::Subtract, order, work.one);
    const auto count = take(detail::gamma_shift_count(*detail::number(shift), work.execution));
    auto sum = work.zero;
    for (std::size_t i = 0; i < count; ++i) {
        take(work.execution.step());
        const auto k = take(numbers::from_unsigned(i + 1, work.context()));
        sum = work.binary(Kind::Add, sum, work.binary(Kind::Divide, work.one, k));
    }
    return work.binary(Kind::Add, sum, work.function(Function::Digamma, work.one));
}
}

std::optional<Transform> laplace_power(const Expression &value, const Expression &input,
    const Expression &output, Work &work, bool inverse) {
    auto factor = work.one;
    auto power = work.exponent(value, input);
    const bool reciprocal = value.kind() == Kind::Divide;
    if (value.function() == Function::Ln) {
        factor = value;
        power = work.zero;
    } else if (reciprocal || value.kind() == Kind::Multiply) {
        factor = take(value.child(0));
        power = work.exponent(take(value.child(1)), input);
        if (!power && !reciprocal) {
            power = work.exponent(factor, input);
            factor = take(value.child(1));
        }
    }
    if (!power || work.depends(*power, input)) return std::nullopt;
    Transform result{work.one, {}, {}};
    auto slope = work.zero, offset = work.one;
    if (!work.is(factor, 1)) {
        const auto linear = work.affine(factor, input, work.function(Function::Ln, input));
        if (!linear) return std::nullopt;
        slope = linear->first;
        offset = linear->second;
        work.premise(result.conditions, slope, Property::Finite);
        work.premise(result.conditions, offset, Property::Finite);
    }

    if (reciprocal != inverse) *power = work.negative(*power);
    const auto order = inverse ? *power : work.binary(Kind::Add, *power, work.one);
    const auto proven = [&](const Expression &subject, Property property) {
        const auto proof = take(semantics::query(subject, property, work.context()));
        return take(semantics::resolve(proof, work.context())) == Verdict::Proven;
    };
    const auto *q = detail::number(order);
    if (!q || !q->is_finite() || q->is_negative() || q->is_zero()) {
        if (!inverse && proven(order, Property::Nonpositive)) {
            if (proven(slope, Property::Nonzero) || proven(offset, Property::Nonzero)) throw Divergent{};
            throw Unsupported{};
        }
        work.premise(result.conditions, order, Property::Real, true);
        work.premise(result.conditions, order, Property::Positive, true);
    }
    work.laplace_region(result, inverse ? input : output, work.zero);
    const auto degree = inverse ? work.binary(Kind::Subtract, order, work.one) : *power;
    const auto *n = detail::number(degree);
    const auto gamma = n && n->is_integer() ? take(numbers::factorial(degree, work.context())) :
        work.function(Function::Gamma, order);

    // Differentiate Gamma(q)/s^q or t^(q-1)/Gamma(q) in q. The inverse
    // has the opposite sign because d(s^-q)/dq = -ln(s) s^-q.
    const bool logarithmic = !work.is(slope, 0);
    auto numerator = offset;
    if (logarithmic) {
        if (!inverse && work.complex_spectrum) work.premise(result.region, output, Property::Nonzero, true);
        auto term = work.binary(Kind::Subtract, digamma(order, work), work.function(Function::Ln, output));
        if (!work.is(slope, 1)) term = work.binary(Kind::Multiply, slope, term);
        numerator = work.is(offset, 0) ? term : work.binary(Kind::Add, offset, term);
    }
    auto denominator = gamma;
    if (inverse) {
        work.premise(result.conditions, output, Property::Real);
        const bool regular = !logarithmic && (work.is(degree, 0) || proven(degree, Property::Positive));
        work.premise(result.conditions, output, regular ? Property::Nonnegative : Property::Positive);
        if (!work.is(degree, 0)) {
            const auto monomial = work.is(degree, 1) ? output : work.binary(Kind::Power, output, degree);
            numerator = work.is(numerator, 1) ? monomial : work.binary(Kind::Multiply, monomial, numerator);
        }
    } else {
        if (!work.is(gamma, 1)) numerator = work.is(numerator, 1) ? gamma : work.binary(Kind::Multiply, gamma, numerator);
        denominator = work.is(order, 1) ? output : work.binary(Kind::Power, output, order);
    }
    result.value = work.is(denominator, 1) ? numerator : work.binary(Kind::Divide, numerator, denominator);
    return result;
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
    if (value.kind() == Kind::Piecewise) return compact_transform(value, variable, spectral, work, false);
    if (auto result = laplace_power(value, variable, spectral, work, false)) return std::move(*result);
    if (const auto shift = exponential_factor(value, variable, work)) {
        const auto frequency = take(detail::fresh_variable("__laplace", {&value, &spectral}, work.execution));
        auto result = laplace_core(shift->second, variable, frequency, work);
        work.premise(result.conditions, shift->first, Property::Finite);
        const auto shifted = [&](const Expression &rate) {
            const auto *number = detail::number(rate);
            return number && number->is_negative() ?
                work.binary(Kind::Add, spectral, work.negative(rate)) :
                work.binary(Kind::Subtract, spectral, rate);
        };
        const auto argument = shifted(shift->first);
        result.value = work.replace(result.value, frequency, argument);
        if (!result.region.empty()) {
            auto axis = argument;
            if (!work.complex_spectrum) {
                const auto bound = work.real_bound(shift->first, true);
                if (!take(detail::structural_equal(bound, shift->first, work.execution))) axis = shifted(bound);
            }
            auto region = std::move(result.region);
            for (auto &condition : region) {
                condition.subject = work.replace(condition.subject, frequency, axis);
                work.append(result.region, std::move(condition), true);
            }
            if (!work.complex_spectrum) work.premise(result.region, spectral, Property::Real, true);
        }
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
