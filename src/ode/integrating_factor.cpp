#include <lmcas/ode_first_order.hpp>

#include "first_order_internal.hpp"
#include "calculus/integration/primitive.hpp"
#include "algebra/rational_projection.hpp"
#include <algorithm>

namespace lmcas::ode {
namespace {
using calculus::ConditionalWork;
using calculus::primitive_detail::RealPrimitiveWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using Kind = ExpressionKind;
using semantics::Property;

IntegratingFactor finish(Expression value, ConditionalWork &work, bool real) {
    work.require(value, Property::Defined);
    work.require(value, real ? Property::Real : Property::Finite);
    work.require(value, Property::Nonzero);
    work.measure_output(value);
    work.measure_conditions();
    return {std::move(value), work.release_conditions()};
}
} // namespace

Expression strategy_detail::real_integrating_factor(const Expression &value, const Expression &x,
    ConditionalWork &work) {
    work.input(value);
    const auto normalized = work.expanded(value);
    std::vector<Expression> candidates{x}, terms;
    const auto collect = [&](const auto &self, const Expression &node, bool summand) -> void {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (!(node.shape() == Shape{})) return;
        if (summand && (node.kind() == Kind::Add || node.kind() == Kind::Subtract)) {
            self(self, take(node.child(0)), true);
            self(self, node.kind() == Kind::Subtract
                ? work.negative(take(node.child(1))) : take(node.child(1)), true);
            return;
        }
        if (summand) terms.push_back(node);
        if (work.depends(node, x) && std::none_of(candidates.begin(), candidates.end(),
                [&](const Expression &old) { return same_structure(old, node); }))
            candidates.push_back(node);
        for (std::size_t i = 0; i < node.child_count(); ++i) self(self, take(node.child(i)), false);
    };
    collect(collect, normalized, true);
    for (const auto &h : candidates) {
        ConditionalWork trial(work.context());
        for (const auto &condition : work.conditions()) trial.append(condition);
        try {
            trial.require(h, Property::Nonzero);
            const auto derivative = trial.differentiate(h, x);
            if (trial.is_zero(derivative)) continue;
            const auto logarithmic = trial.arithmetic(Kind::Divide, derivative, h);
            for (const auto &term : terms) {
                RealPrimitiveWork attempt(work.context());
                for (const auto &condition : trial.conditions()) attempt.append(condition);
                const auto residue = calculus::primitive_detail::chain_scale(attempt, term, logarithmic, x);
                if (!residue) continue;
                const auto properties = residue->number_properties();
                if (!properties || !properties->finite || !properties->integer || properties->zero) continue;
                const auto rest = attempt.expanded(attempt.arithmetic(Kind::Subtract, normalized, term));
                const auto factor = attempt.arithmetic(Kind::Multiply,
                    attempt.arithmetic(Kind::Power, h, *residue),
                    attempt.function(Function::Exp, attempt.primitive(rest, x)));
                if (!attempt.equal(attempt.differentiate(factor, x),
                        attempt.arithmetic(Kind::Multiply, value, factor))) continue;
                attempt.require(factor, Property::Nonzero);
                attempt.require(factor, Property::Real);
                for (const auto &condition : attempt.conditions()) work.append(condition);
                return factor;
            }
        } catch (const Unsupported &) {
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain && failure.code != ErrorCode::ConflictingRules) throw;
        }
    }
    work.variable(x);
    // k/x admits x^k for integral k, not merely the positive-side exp(k ln x).
    const auto residue = work.expanded(work.arithmetic(Kind::Multiply, value, x));
    Expression factor = work.one();
    if (!work.depends(residue, x) && residue.number_properties() && residue.number_properties()->integer &&
        !work.is_zero(residue)) {
        work.require(x, Property::Nonzero);
        factor = work.arithmetic(Kind::Power, x, residue);
    } else {
        RealPrimitiveWork search(work.context());
        const auto primitive = [&] {
            detail::AssumptionScope scope(work.context(), work.conditions());
            return search.primitive(value, x);
        }();
        for (const auto &condition : search.conditions()) work.append(condition);
        factor = work.function(Function::Exp, primitive);
    }
    work.require(factor, Property::Nonzero);
    work.require(factor, Property::Real);
    return factor;
}

strategy_detail::PowerReduction strategy_detail::power_reduction(
    const Expression &m, const Expression &n, const Expression &u, ConditionalWork &work) {
    if (work.is_zero(n)) throw Unsupported{};
    // Project M/N without imposing N != 0. For denominator d(t)u^h,
    // numerator degrees h+1 and j give k=h+1-j. Clearing u algebraically
    // keeps turning points lost by treating -M/N as an explicit slope.
    algebra::polynomial_detail::RationalProjection projection(
        u, work.context(), algebra::CoefficientDomain::Symbolic);
    auto ratio = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        return projection.input(take(divide(m, n, work.context())));
    }();
    for (const auto &condition : projection.work().premises()) work.append(condition);
    const auto linear = ratio.denominator.size();
    if (!linear) throw Unsupported{};
    for (std::size_t i = 0; i + 1 < linear; ++i)
        if (!work.is_zero(ratio.denominator[i])) throw Unsupported{};
    const auto &d = ratio.denominator.back();
    work.require(d, Property::Nonzero);
    auto k = work.one(), p = work.zero(), q = work.zero();
    bool nonlinear = false;
    for (std::size_t i = 0; i < ratio.numerator.size(); ++i) {
        const auto &coefficient = ratio.numerator[i];
        if (work.is_zero(coefficient)) continue;
        if (i == linear) {
            p = coefficient;
            continue;
        }
        if (nonlinear) throw Unsupported{};
        nonlinear = true;
        k = work.arithmetic(Kind::Subtract, take(numbers::from_unsigned(linear, work.context())),
            take(numbers::from_unsigned(i, work.context())));
        q = work.negative(coefficient);
    }
    const auto scaled = [&](const Expression &coefficient) {
        return cancelled(work.arithmetic(Kind::Divide, work.arithmetic(Kind::Multiply, k, coefficient), d), work);
    };
    return {k, scaled(p), scaled(q)};
}

Expression strategy_detail::integrating_factor(bool in_x, const Expression &m, const Expression &n,
    const Expression &difference, const Expression &x, const Expression &y, ConditionalWork &work, bool real) {
    const auto &divisor = in_x ? n : m;
    if (work.is_zero(divisor)) throw Unsupported{};
    work.require(divisor, Property::Nonzero);
    const auto ratio = work.expanded(work.arithmetic(Kind::Divide,
        in_x ? difference : work.negative(difference), divisor));
    if (work.depends(ratio, in_x ? y : x)) throw Unsupported{};
    const auto mu = general_integrating_factor(ratio, in_x ? x : y, work, real);
    const auto weighted_m = work.arithmetic(Kind::Multiply, mu, m);
    const auto weighted_n = work.arithmetic(Kind::Multiply, mu, n);
    if (!work.equal(general_derivative(weighted_m, y, work, real), general_derivative(weighted_n, x, work, real)))
        throw Unsupported{};
    return mu;
}

Outcome<std::optional<IntegratingFactor>> integrating_factor(
    Expression m, Expression n, Expression x, Expression y, Context &context, BindingDomain domain) {
    return algebra::polynomial_detail::recognized<IntegratingFactor>([&] {
        const bool real = strategy_detail::real_domain(domain);
        ConditionalWork work(context);
        strategy_detail::variables(x, y, work, real);
        m = real ? work.stored_input(std::move(m)) : work.stored_scalar(std::move(m));
        n = real ? work.stored_input(std::move(n)) : work.stored_scalar(std::move(n));
        const auto difference = work.expanded(work.arithmetic(Kind::Subtract,
            strategy_detail::general_derivative(m, y, work, real),
            strategy_detail::general_derivative(n, x, work, real)));
        if (work.is_zero(difference)) return finish(work.one(), work, real);
        for (const bool in_x : {true, false}) {
            ConditionalWork trial(context);
            for (const auto &condition : work.conditions()) trial.append(condition);
            try {
                return finish(strategy_detail::integrating_factor(in_x, m, n, difference, x, y, trial, real), trial, real);
            } catch (const Unsupported &) {}
        }
        for (const bool inverse : {false, true}) {
            const auto &t = inverse ? y : x, &u = inverse ? x : y;
            const auto &a = inverse ? n : m, &b = inverse ? m : n;
            ConditionalWork trial(context);
            for (const auto &condition : work.conditions()) trial.append(condition);
            try {
                const auto reduction = strategy_detail::power_reduction(a, b, u, trial);
                auto mu = strategy_detail::general_integrating_factor(reduction.p, t, trial, real);
                const auto power = trial.arithmetic(Kind::Subtract, reduction.k, trial.one());
                if (!trial.is_zero(power))
                    mu = trial.arithmetic(Kind::Multiply, mu, trial.arithmetic(Kind::Power, u, power));
                const auto factor = take(algebra::cancel(take(divide(mu, b, context)), context)).expression();
                // Certify the cancelled candidate on its own domain, not on
                // the smaller chart used to discover it.
                ConditionalWork clean(context);
                for (const auto &condition : work.conditions()) clean.append(condition);
                if (real) clean.input(factor);
                else static_cast<void>(clean.stored_scalar(factor));
                clean.require(factor, Property::Nonzero);
                if (clean.equal(strategy_detail::general_derivative(
                        clean.arithmetic(Kind::Multiply, factor, m), y, clean, real),
                        strategy_detail::general_derivative(
                        clean.arithmetic(Kind::Multiply, factor, n), x, clean, real)))
                    return finish(factor, clean, real);
            } catch (const Unsupported &) {
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
        }
        throw Unsupported{};
    });
}

} // namespace lmcas::ode
