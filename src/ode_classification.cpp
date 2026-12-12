#include <lmcas/ode_classification.hpp>

#include "ode_first_order_internal.hpp"

#include <type_traits>

namespace lmcas::ode {
namespace {
using strategy_detail::RealPrimitiveWork;
using strategy_detail::Unsupported;
using strategy_detail::take;
using strategy_detail::variables;
using Kind = ExpressionKind;
using semantics::Property;

struct Monomial { Expression coefficient; Expression exponent; };


Monomial monomial(const Expression &value, const Expression &y, RealPrimitiveWork &work, bool real) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, y)) return {value, work.zero()};
    if (take(detail::structural_equal(value, y, work.execution()))) return {work.one(), work.one()};
    if (value.kind() == Kind::Negate) {
        auto term = monomial(take(value.child(0)), y, work, real);
        term.coefficient = work.negative(term.coefficient);
        return term;
    }
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
        const auto left = monomial(take(value.child(0)), y, work, real);
        const auto right = monomial(take(value.child(1)), y, work, real);
        return {work.arithmetic(value.kind(), left.coefficient, right.coefficient),
                work.arithmetic(value.kind() == Kind::Multiply ? Kind::Add : Kind::Subtract,
                                left.exponent, right.exponent)};
    }
    if (value.kind() == Kind::Power &&
        take(detail::structural_equal(take(value.child(0)), y, work.execution()))) {
        const auto exponent = take(value.child(1));
        const auto *number = detail::number(exponent);
        if (number && number->is_finite() && (real || number->is_integer()) && !number->is_approximate())
            return {work.one(), exponent};
    }
    if (real && value.function() == Function::Sqrt &&
        same_structure(take(value.child(0)), y))
        return {work.one(), work.arithmetic(Kind::Divide, work.one(), take(integer(2, work.context())))};
    throw Unsupported{};
}

void collect(const Expression &value, const Expression &y, const Expression &factor,
             std::vector<Monomial> &terms, RealPrimitiveWork &work, bool real) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
        collect(take(value.child(0)), y, factor, terms, work, real);
        collect(take(value.child(1)), y,
            value.kind() == Kind::Subtract ? work.negative(factor) : factor, terms, work, real);
        return;
    }
    if (value.kind() == Kind::Negate) {
        collect(take(value.child(0)), y, work.negative(factor), terms, work, real);
        return;
    }
    if (value.kind() == Kind::Complex) {
        collect(take(value.child(0)), y, factor, terms, work, real);
        const auto imaginary = take(complex(work.zero(), work.one(), work.context()));
        collect(take(value.child(1)), y, work.arithmetic(Kind::Multiply, factor, imaginary), terms, work, real);
        return;
    }
    auto term = monomial(value, y, work, real);
    term.coefficient = work.arithmetic(Kind::Multiply, factor, term.coefficient);
    for (auto &old : terms) {
        work.step();
        if (take(numeric_equal(old.exponent, term.exponent, work.context()))) {
            old.coefficient = work.arithmetic(Kind::Add, old.coefficient, term.coefficient);
            return;
        }
    }
    take(work.execution().terms(terms.size() + 1));
    terms.push_back(std::move(term));
}

FirstOrderForm first_order(FirstOrderKind kind, const Expression &rhs,
                          const Expression &x, const Expression &y, RealPrimitiveWork &work, bool real) {
    switch (kind) {
    case FirstOrderKind::Separable: {
        auto split = strategy_detail::factors(rhs, x, y, work);
        return SeparatedFactors{std::move(split.first), std::move(split.second)};
    }
    case FirstOrderKind::Linear: {
        const auto slope = strategy_detail::general_derivative(rhs, y, work, real);
        if (work.depends(slope, y)) throw Unsupported{};
        auto q = work.expanded(work.arithmetic(Kind::Subtract, rhs,
            work.arithmetic(Kind::Multiply, slope, y)));
        if (work.depends(q, y)) {
            if (work.is_zero(q)) q = work.zero();
            else {
                // Specialization proposes a y-free coefficient; symbolic equality certifies it.
                const auto residual = q;
                try { q = work.substitute(q, y, work.zero()); }
                catch (const Failure &failure) {
                    if (failure.code == ErrorCode::Domain) throw Unsupported{};
                    throw;
                }
                if (work.depends(q, y) || !work.equal(residual, q)) throw Unsupported{};
            }
        }
        return LinearCoefficients{work.negative(slope), q};
    }
    case FirstOrderKind::Homogeneous: {
        const auto dx = strategy_detail::general_derivative(rhs, x, work, real);
        const auto dy = strategy_detail::general_derivative(rhs, y, work, real);
        const auto euler = work.expanded(work.arithmetic(Kind::Add,
            work.arithmetic(Kind::Multiply, x, dx), work.arithmetic(Kind::Multiply, y, dy)));
        if (!work.is_zero(euler)) throw Unsupported{};
        return Homogeneous{};
    }
    case FirstOrderKind::Bernoulli: {
        std::vector<Monomial> terms;
        collect(rhs, y, work.one(), terms, work, real);
        auto linear = work.zero();
        const Monomial *nonlinear = nullptr;
        for (const auto &term : terms) {
            work.step();
            if (work.is_zero(term.coefficient)) continue;
            if (take(numeric_equal(term.exponent, work.one(), work.context()))) {
                linear = term.coefficient;
            } else {
                if (take(numeric_equal(term.exponent, work.zero(), work.context())) || nonlinear)
                    throw Unsupported{};
                nonlinear = &term;
            }
        }
        if (!nonlinear) throw Unsupported{};
        return BernoulliCoefficients{work.negative(linear), nonlinear->coefficient, nonlinear->exponent};
    }
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown first-order ODE kind"};
}

FirstOrderClassification finish(FirstOrderForm form, RealPrimitiveWork &work) {
    std::visit([&](const auto &value) {
        using T = std::decay_t<decltype(value)>;
        if constexpr (std::is_same_v<T, SeparatedFactors>) {
            work.measure_output(value.x_factor);
            work.measure_output(value.y_factor);
        } else if constexpr (std::is_same_v<T, LinearCoefficients> || std::is_same_v<T, BernoulliCoefficients>) {
            work.measure_output(value.p);
            work.measure_output(value.q);
            if constexpr (std::is_same_v<T, BernoulliCoefficients>) work.measure_output(value.exponent);
        }
    }, form);
    work.measure_conditions();
    return {std::move(form), work.conditions()};
}

/* Allocate a replacement vector only when a stored numeric leaf changed. */
std::vector<Expression> stored_coefficients(const std::vector<Expression> &input, RealPrimitiveWork &work) {
    std::vector<Expression> result;
    for (std::size_t i = 0; i < input.size(); ++i) {
        auto value = work.stored_scalar(input[i]);
        if (result.empty() && detail::ExpressionAccess::get(value) != detail::ExpressionAccess::get(input[i])) {
            take(work.execution().terms(input.size()));
            result.reserve(input.size());
            for (std::size_t j = 0; j < i; ++j) result.push_back(input[j]);
            result.push_back(std::move(value));
        } else if (!result.empty()) result.push_back(std::move(value));
    }
    return result;
}

HigherOrderClassification higher_order(HigherOrderKind kind, const std::vector<Expression> &coefficients,
                                      const Expression &x, RealPrimitiveWork &work) {
    if (kind != HigherOrderKind::ConstantCoefficient && kind != HigherOrderKind::Euler)
        throw Failure{ErrorCode::InvalidArgument, "unknown higher-order ODE kind"};
    if (coefficients.empty()) throw Unsupported{};
    if (kind == HigherOrderKind::Euler) {
        if (work.is_zero(coefficients.front())) throw Unsupported{};
        work.require(coefficients.front(), Property::Nonzero);
        if (coefficients.size() > 1) work.require(x, Property::Nonzero);
    }
    std::vector<Expression> extracted;
    take(work.execution().terms(coefficients.size()));
    extracted.reserve(coefficients.size());
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
        work.step();
        auto value = coefficients[i];
        const auto order = coefficients.size() - i - 1;
        if (kind == HigherOrderKind::Euler && order && !work.is_zero(value)) {
            const auto exponent = take(numbers::from_unsigned(order, work.context()));
            value = work.arithmetic(Kind::Divide, value, work.arithmetic(Kind::Power, x, exponent));
            if (work.depends(value, x)) value = strategy_detail::cancelled(value, work);
        } else value = work.normal(value);
        if (work.depends(value, x)) throw Unsupported{};
        work.require(value, Property::Defined);
        work.require(value, kind == HigherOrderKind::Euler ? Property::Real : Property::Finite);
        work.measure_output(value);
        extracted.push_back(std::move(value));
    }
    work.measure_conditions();
    return {kind, std::move(extracted), work.conditions()};
}
} // namespace

Outcome<std::optional<FirstOrderClassification>> recognize_first_order(
    FirstOrderKind kind, Expression rhs, Expression x, Expression y, Context &context, BindingDomain domain) {
    return algebra::polynomial_detail::recognized<FirstOrderClassification>([&] {
        const bool real = strategy_detail::real_domain(domain);
        RealPrimitiveWork work(context);
        variables(x, y, work, real);
        const auto stored = work.stored_scalar(rhs);
        return finish(first_order(kind, work.normal(stored), x, y, work, real), work);
    });
}

Outcome<std::optional<FirstOrderClassification>> classify_first_order(
    Expression rhs, Expression x, Expression y, Context &context, BindingDomain domain) {
    return algebra::polynomial_detail::recognized<FirstOrderClassification>([&] {
        const bool real = strategy_detail::real_domain(domain);
        RealPrimitiveWork work(context);
        variables(x, y, work, real);
        const auto normalized = work.normal(work.stored_scalar(rhs));
        for (const auto kind : {FirstOrderKind::Separable, FirstOrderKind::Linear,
                                FirstOrderKind::Homogeneous, FirstOrderKind::Bernoulli}) {
            RealPrimitiveWork trial(context);
            for (const auto &condition : work.conditions()) trial.append(condition);
            try { return finish(first_order(kind, normalized, x, y, trial, real), trial); }
            catch (const Unsupported &) {}
        }
        throw Unsupported{};
    });
}

Outcome<std::optional<ExactClassification>> recognize_exact(
    Expression m, Expression n, Expression x, Expression y, Context &context, BindingDomain domain) {
    return algebra::polynomial_detail::recognized<ExactClassification>([&] {
        const bool real = strategy_detail::real_domain(domain);
        RealPrimitiveWork work(context);
        variables(x, y, work, real);
        m = work.stored_scalar(m);
        n = work.stored_scalar(n);
        if (!work.equal(strategy_detail::general_derivative(m, y, work, real),
                        strategy_detail::general_derivative(n, x, work, real))) throw Unsupported{};
        work.measure_conditions();
        return ExactClassification{work.conditions()};
    });
}

Outcome<std::optional<HigherOrderClassification>> recognize_higher_order(
    HigherOrderKind kind, const std::vector<Expression> &coefficients, Expression x, Context &context) {
    return algebra::polynomial_detail::recognized<HigherOrderClassification>([&] {
        RealPrimitiveWork work(context);
        work.variable(x);
        const auto stored = stored_coefficients(coefficients, work);
        return higher_order(kind, stored.empty() ? coefficients : stored, x, work);
    });
}

Outcome<std::optional<HigherOrderClassification>> classify_higher_order(
    const std::vector<Expression> &coefficients, Expression x, Context &context) {
    return algebra::polynomial_detail::recognized<HigherOrderClassification>([&] {
        RealPrimitiveWork work(context);
        work.variable(x);
        const auto stored = stored_coefficients(coefficients, work);
        const auto &prepared = stored.empty() ? coefficients : stored;
        for (const auto kind : {HigherOrderKind::ConstantCoefficient, HigherOrderKind::Euler}) {
            RealPrimitiveWork trial(context);
            for (const auto &condition : work.conditions()) trial.append(condition);
            try { return higher_order(kind, prepared, x, trial); }
            catch (const Unsupported &) {}
        }
        throw Unsupported{};
    });
}

} // namespace lmcas::ode
