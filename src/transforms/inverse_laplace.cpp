#include "internal.hpp"
#include "algebra/polynomial_internal.hpp"

#include <lmcas/algebra.hpp>
#include <lmcas/numbers.hpp>

namespace lmcas::analysis::transform_detail {
namespace {
// Invert (s^2+b)^(-k-1) by pairing the principal parts at the two poles.
// In descending powers of t the even and odd terms multiply sin(wt)/w
// and -t*cos(wt) respectively, with w^2=b. Horner uses -b*t^2.
Expression quadratic_power(std::size_t k, const Expression &b, const Expression &sine,
    const Expression &cosine, const Expression &t, Work &work) {
    if (!k) return sine;
    const auto integer = [&](std::size_t n) { return take(numbers::from_unsigned(n, work.context())); };
    const auto order = integer(k);
    auto coefficient = work.binary(Kind::Divide, work.one, take(numbers::factorial(order, work.context())));
    const auto x = work.binary(Kind::Multiply, work.negative(b), work.binary(Kind::Multiply, t, t));
    auto even = work.zero, odd = work.zero;
    for (auto j = k;; --j) {
        take(work.execution.step());
        auto &sum = j % 2 ? odd : even;
        sum = work.is(sum, 0) ? coefficient :
            work.binary(Kind::Add, coefficient, work.binary(Kind::Multiply, x, sum));
        if (!j) break;
        const auto d = integer(k - j + 1);
        const auto ratio = work.binary(Kind::Divide,
            work.binary(Kind::Multiply, integer(j), work.binary(Kind::Add, order, d)),
            work.binary(Kind::Multiply, work.number(2), d));
        coefficient = work.binary(Kind::Multiply, coefficient, ratio);
    }
    auto numerator = work.binary(Kind::Subtract, work.binary(Kind::Multiply, even, sine),
        work.binary(Kind::Multiply, odd, work.binary(Kind::Multiply, t, cosine)));
    return work.binary(Kind::Divide, numerator,
        work.binary(Kind::Power, work.binary(Kind::Multiply, work.number(2), b), order));
}

std::optional<Transform> rational_power(const Expression &numerator, const Expression &denominator,
    const Expression &order, const Expression &spectral, const Expression &variable, Work &work) try {
    constexpr auto domain = algebra::CoefficientDomain::Symbolic;
    algebra::polynomial_detail::PolynomialWork polynomial(spectral, domain, work.context());
    const auto q = polynomial.input(denominator);
    if (q.size() != 2 && q.size() != 3) return std::nullopt;
    auto p = polynomial.input(numerator);
    const auto degree = q.size() - 1;
    const auto count = take(detail::gamma_shift_count(*detail::number(order), work.execution));
    if (p.size() > polynomial.product(degree, count)) return std::nullopt;
    Transform result{work.zero, {}, {}};
    work.premise(result.conditions, q.back(), Property::Nonzero, true);
    const auto scale = [&](const Expression &factor, const Expression &value) {
        if (work.is(factor, 0)) return work.zero;
        return work.is(factor, 1) ? value : work.binary(Kind::Multiply, factor, value);
    };
    const auto shift = polynomial.normal(work.binary(Kind::Divide, work.negative(q[degree - 1]),
        degree == 1 ? q.back() : scale(work.number(2), q.back())));
    const auto square = degree == 1 ? work.zero : polynomial.normal(work.binary(Kind::Subtract,
        work.binary(Kind::Divide, q[0], q[2]), scale(shift, shift)));
    auto bound = work.real_bound(shift, true);
    auto frequency = work.zero, phase = work.zero, cosine = work.zero;
    bool hyperbolic = false;
    const bool single_pole = polynomial.is_zero(square);
    if (!single_pole) {
        const auto negative = take(semantics::query(square, Property::Negative, work.context()));
        hyperbolic = negative.verdict() == Verdict::Proven && negative.conditions().empty();
        frequency = work.function(Function::Sqrt, hyperbolic ? work.negative(square) : square);
        const auto reduced = take(semantics::simplify(frequency, work.context()));
        if (reduced.kind() == semantics::ResultKind::Value && reduced.conditions().empty())
            frequency = reduced.expression();
        phase = scale(frequency, variable);
        cosine = work.function(hyperbolic ? Function::Cosh : Function::Cos, phase);
        const auto growth = hyperbolic ? frequency : work.real_bound(frequency, false);
        if (!work.is(growth, 0)) bound = work.binary(Kind::Add, bound, growth);
    }
    const auto add = [&](const Expression &term) {
        result.value = work.is(result.value, 0) ? term : work.binary(Kind::Add, result.value, term);
    };
    // P/Q^n = rem(P,Q)/Q^n + quo(P,Q)/Q^(n-1), without expanding Q^n.
    for (auto n = count; !p.empty(); --n) {
        auto part = polynomial.division(std::move(p), q, false, domain);
        p = std::move(part.quotient);
        const auto &r = part.remainder;
        if (r.empty()) continue;
        const auto exponent = take(numbers::from_unsigned(n, work.context()));
        const auto leading = n == 1 ? q.back() : work.binary(Kind::Power, q.back(), exponent);
        // Write the remainder as a*(s-shift)+b before applying the shift theorem.
        const auto a = r.size() == 2 ? work.binary(Kind::Divide, r[1], leading) : work.zero;
        const auto constant = polynomial.evaluated(r, shift);
        const auto b = work.is(constant, 0) ? work.zero : work.binary(Kind::Divide, constant, leading);
        const auto k = work.binary(Kind::Subtract, exponent, work.one);
        const auto power = degree == 1 ? k : scale(work.number(2), k);
        if (single_pole) {
            auto term = degree == 1 ? b : work.binary(Kind::Add, a, scale(b,
                work.binary(Kind::Divide, variable, work.binary(Kind::Add, power, work.one))));
            if (n != 1)
                term = scale(work.binary(Kind::Divide, work.binary(Kind::Power, variable, power),
                    take(numbers::factorial(power, work.context()))), term);
            add(term);
            continue;
        }
        if (n != 1 || !work.is(b, 0)) work.premise(result.conditions, frequency, Property::Nonzero, true);
        const auto inverse = [&](std::size_t index) {
            const auto sine = work.binary(Kind::Divide,
                work.function(hyperbolic ? Function::Sinh : Function::Sin, phase), frequency);
            return quadratic_power(index, square, sine, cosine, variable, work);
        };
        // s/Q^(k+1) = -(d/ds Q^(-k))/(2k) in the shifted coordinate.
        if (!work.is(a, 0))
            add(scale(a, n == 1 ? cosine : scale(work.binary(Kind::Divide, variable, power), inverse(n - 2))));
        if (!work.is(b, 0))
            add(n == 1 ? scale(work.binary(Kind::Divide, b, frequency),
                work.function(hyperbolic ? Function::Sinh : Function::Sin, phase)) : scale(b, inverse(n - 1)));
    }
    for (const auto &condition : polynomial.premises()) work.append(result.conditions, condition);
    if (!work.is(shift, 0))
        result.value = work.binary(Kind::Multiply, work.function(Function::Exp, scale(shift, variable)), result.value);
    work.laplace_region(result, spectral, bound);
    work.premise(result.conditions, variable, Property::Real);
    work.premise(result.conditions, variable, Property::Nonnegative);
    return result;
} catch (const algebra::polynomial_detail::Unsupported &) {
    return std::nullopt;
}

Transform inverse_pair(const Expression &value, const Expression &spectral,
    const Expression &variable, Work &work, Strategy strategy) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (auto result = laplace_power(value, spectral, variable, work, true)) return std::move(*result);
    if (value.kind() == Kind::Divide) {
        const auto denominator = take(value.child(1));
        if (denominator.kind() != Kind::Power)
            if (auto result = rational_power(take(value.child(0)), denominator, work.one, spectral, variable, work))
                return std::move(*result);
    }
    if (auto result = linearity(value, spectral, variable, work, strategy)) return std::move(*result);
    Expression numerator = work.one;
    Expression base = value;
    Expression order = work.one;
    if (value.kind() == Kind::Power) {
        const auto exponent = take(value.child(1));
        const auto *stored = detail::number(exponent);
        if (!stored || !stored->is_finite() || !stored->is_integer() || !stored->is_negative())
            throw Unsupported{};
        base = take(value.child(0));
        order = work.negative(take(detail::make_number(stored->exact_integer(work.execution), work.execution)));
    } else if (value.kind() == Kind::Divide) {
        numerator = take(value.child(0));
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
    const auto coefficients = work.affine(base, spectral, spectral);
    if (!coefficients || !work.is(numerator, 1)) {
        if (value.kind() == Kind::Power || take(value.child(1)).kind() == Kind::Power)
            if (auto result = rational_power(numerator, base, order, spectral, variable, work))
                return std::move(*result);
        throw Unsupported{};
    }
    if (work.is(coefficients->first, 0)) throw Unsupported{};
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

Transform inverse_part(const Expression &value, const Expression &spectral,
    const Expression &variable, Work &work) {
    return inverse_pair(value, spectral, variable, work, inverse_part);
}
} // namespace

Transform inverse_laplace_core(const Expression &value, const Expression &spectral,
    const Expression &variable, Work &work) {
    try {
        return inverse_pair(value, spectral, variable, work, inverse_laplace_core);
    } catch (const Unsupported &) {
        // Decompose only once. A nonzero polynomial part needs distributions.
        auto parts = take(algebra::real_partial_fractions(value, spectral, work.context()));
        if (!parts) throw;
        auto result = inverse_part(parts->expression, spectral, variable, work);
        for (auto &condition : parts->conditions)
            work.append(result.region, std::move(condition), true);
        return result;
    }
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> inverse_laplace(Expression value, Expression spectral,
    Expression variable, Context &context) {
    return transform_detail::run(std::move(value), std::move(spectral), std::move(variable),
        context, transform_detail::inverse_laplace_core);
}
} // namespace lmcas::analysis
