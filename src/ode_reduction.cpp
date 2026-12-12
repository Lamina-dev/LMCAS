#include <lmcas/ode_reduction.hpp>

#include "ode_first_order_internal.hpp"

namespace lmcas::ode {
namespace {
using strategy_detail::RealPrimitiveWork;
using strategy_detail::Unsupported;
using strategy_detail::take;
using Kind = ExpressionKind;
using semantics::Property;

std::vector<Expression> coefficients(const Expression &value, const Expression &variable,
                                     RealPrimitiveWork &work) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    auto result = take(algebra::coefficients(value, variable,
        algebra::CoefficientDomain::Symbolic, work.context()));
    if (!result) throw Unsupported{};
    for (const auto &condition : result->conditions) work.append(condition);
    return std::move(result->coefficients);
}

struct Reduction {
    RealPrimitiveWork &source;
    const Expression &x, &y, &v;
    Expression time, p, q;
    bool fitted;
    std::vector<ExplicitSolution> solutions;

    template<class Formula>
    void branch(Formula formula) {
        auto &context = source.context();
        RealPrimitiveWork work(context);
        try {
            for (const auto &condition : source.conditions()) work.append(condition);
            auto value = formula(work);
            work.input(value);
            const auto velocity = work.differentiate(value, x);
            const std::vector<Rule> path{take(rule(y, value, context)), take(rule(v, velocity, context))};
            RealPrimitiveWork region(context);
            strategy_detail::specialize_conditions(work.conditions(), path, region);
            source.measure_output(value);
            for (const auto &condition : region.conditions()) source.measure_output(condition);
            take(source.execution().terms(solutions.size() + 1));
            solutions.push_back({std::move(value), {}, region.release_conditions()});
            if (!fitted) {
                source.measure_output(p);
                source.measure_output(q);
                solutions.back().parameters = {p, q};
            }
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
    }
};

// v' = a v^2 + b. For a != 0, z = exp(-a y) solves z'' + ab z = 0.
// The homogeneous coordinates include constant slopes, even at a double root.
void quadratic_velocity(Reduction &r, const Expression &a, const Expression &b) {
    r.branch([&](RealPrimitiveWork &w) {
        w.require(a, Property::Zero);
        const auto half = w.arithmetic(Kind::Divide, b, take(integer(2, w.context())));
        const auto speed = w.arithmetic(Kind::Add, r.q, w.arithmetic(Kind::Multiply, half, r.time));
        return w.arithmetic(Kind::Add, r.p, w.arithmetic(Kind::Multiply, speed, r.time));
    });
    if (r.source.is_zero(a)) return;
    const auto product = r.source.arithmetic(Kind::Multiply, a, b);
    for (auto sign : {Property::Zero, Property::Positive, Property::Negative}) {
        r.branch([&](RealPrimitiveWork &w) {
            w.require(a, Property::Nonzero);
            w.require(sign == Property::Zero ? b : product, sign);
            auto even = w.one(), odd = r.time;
            if (sign != Property::Zero) {
                const bool circular = sign == Property::Positive;
                const auto rate = w.function(Function::Sqrt, circular ? product : w.negative(product));
                auto phase = w.arithmetic(Kind::Multiply, rate, r.time);
                if (!r.fitted && circular) {
                    phase = w.arithmetic(Kind::Add, phase, r.q);
                    const auto log = w.logarithm(w.function(Function::Cos, phase));
                    return w.arithmetic(Kind::Subtract, r.p, w.arithmetic(Kind::Divide, log, a));
                }
                even = w.function(circular ? Function::Cos : Function::Cosh, phase);
                odd = w.arithmetic(Kind::Divide, w.function(circular ? Function::Sin : Function::Sinh, phase), rate);
            }
            if (!r.fitted) {
                const auto z = w.arithmetic(Kind::Add, w.arithmetic(Kind::Multiply, r.p, even),
                    w.arithmetic(Kind::Multiply, r.q, odd));
                return w.negative(w.arithmetic(Kind::Divide, w.logarithm(z), a));
            }
            const auto z = w.arithmetic(Kind::Subtract, even,
                w.arithmetic(Kind::Multiply, w.arithmetic(Kind::Multiply, a, r.q), odd));
            w.require(z, Property::Positive);
            return w.arithmetic(Kind::Subtract, r.p,
                w.arithmetic(Kind::Divide, w.function(Function::Ln, z), a));
        });
    }
}

// z = y + h, z z'' = v^2 + d. The first integral (v^2+d)/z^2 = k^2
// holds across a turning point; solve z'' = k^2 z without dividing by v.
void inverse_affine(Reduction &r, const Expression &a, const Expression &b) {
    auto &work = r.source;
    const auto quotient = [&](const Expression &numerator) {
        const auto ratio = work.arithmetic(Kind::Divide, numerator, a);
        detail::AssumptionScope scope(work.context(), work.conditions());
        auto result = take(algebra::cancel(ratio, work.context()));
        for (const auto &condition : result.conditions()) work.append(condition);
        return work.normal(result.expression());
    };
    const auto z = coefficients(quotient(work.one()), r.y, work);
    if (z.size() != 2 || !work.equal(z[1], work.one())) throw Unsupported{};
    const auto d = quotient(b);
    if (work.depends(d, r.y)) throw Unsupported{};
    if (r.fitted) {
        r.branch([&](RealPrimitiveWork &w) {
            w.require(d, Property::Positive);
            const auto initial = w.arithmetic(Kind::Add, r.p, z[0]);
            w.require(initial, Property::Nonzero);
            const auto energy = w.arithmetic(Kind::Add, w.arithmetic(Kind::Multiply, r.q, r.q), d);
            const auto k = w.arithmetic(Kind::Divide, w.function(Function::Sqrt, energy),
                w.function(Function::Abs, initial));
            const auto phase = w.arithmetic(Kind::Multiply, k, r.time);
            const auto even = w.arithmetic(Kind::Multiply, initial, w.function(Function::Cosh, phase));
            const auto odd = w.arithmetic(Kind::Multiply, w.arithmetic(Kind::Divide, r.q, k),
                w.function(Function::Sinh, phase));
            return w.arithmetic(Kind::Subtract, w.arithmetic(Kind::Add, even, odd), z[0]);
        });
        return;
    }
    for (bool negative : {false, true}) {
        r.branch([&](RealPrimitiveWork &w) {
            w.require(d, Property::Positive);
            w.require(r.p, Property::Positive);
            const auto phase = w.arithmetic(Kind::Multiply, r.p, w.arithmetic(Kind::Subtract, r.x, r.q));
            const auto amplitude = w.arithmetic(Kind::Divide, w.function(Function::Sqrt, d), r.p);
            const auto value = w.arithmetic(Kind::Multiply, amplitude, w.function(Function::Cosh, phase));
            return w.arithmetic(Kind::Subtract, negative ? w.negative(value) : value, z[0]);
        });
    }
}

// For z'' = a z^n, separation on v^2 = 2 a z^(n+1)/(n+1) uses
// z/z0 > 0. The signed initial logarithmic derivative selects the direction.
Expression power_orbit(const Reduction &r, const Expression &force, RealPrimitiveWork &w) {
    const auto terms = coefficients(force, r.y, w);
    if (terms.size() < 2) throw Unsupported{};
    const auto n = take(numbers::from_unsigned(terms.size() - 1, w.context()));
    const auto &a = terms.back(), &next = terms[terms.size() - 2];
    w.require(a, Property::Nonzero);
    const auto shift = w.arithmetic(Kind::Divide, next, w.arithmetic(Kind::Multiply, n, a));
    const auto z = w.arithmetic(Kind::Add, r.y, shift);
    if (!w.equal(force, w.arithmetic(Kind::Multiply, a, w.arithmetic(Kind::Power, z, n))))
        throw Unsupported{};
    const auto initial = w.arithmetic(Kind::Add, r.p, shift);
    w.require(initial, Property::Nonzero);
    const auto two = take(integer(2, w.context()));
    const auto degree = w.arithmetic(Kind::Add, n, w.one());
    const auto potential = w.arithmetic(Kind::Multiply,
        w.arithmetic(Kind::Divide, w.arithmetic(Kind::Multiply, two, a), degree),
        w.arithmetic(Kind::Power, initial, degree));
    if (!w.primitive_identity(w.arithmetic(Kind::Power, r.q, two), potential)) throw Unsupported{};
    const auto rate = w.arithmetic(Kind::Divide, r.q, initial);
    const auto t = w.arithmetic(Kind::Multiply, rate, r.time);
    const auto scale = [&] {
        if (terms.size() == 2) return w.function(Function::Exp, t);
        const auto exponent = w.arithmetic(Kind::Divide, w.arithmetic(Kind::Subtract, n, w.one()), two);
        const auto base = w.arithmetic(Kind::Subtract, w.one(), w.arithmetic(Kind::Multiply, exponent, t));
        w.require(base, Property::Positive);
        return w.arithmetic(Kind::Power, base, w.arithmetic(Kind::Divide, w.negative(w.one()), exponent));
    }();
    return w.arithmetic(Kind::Subtract, w.arithmetic(Kind::Multiply, initial, scale), shift);
}

// F = A sin(b y + c). At the separatrix the half phase u satisfies
// u' = m sin(u), m^2 = A b. A phase shift by pi reverses the sign of A.
Expression harmonic_orbit(const Reduction &r, const Expression &force, RealPrimitiveWork &w) {
    auto wave = force;
    while (wave.kind() == Kind::Multiply || wave.kind() == Kind::Divide || wave.kind() == Kind::Negate) {
        w.step();
        const auto left = take(wave.child(0));
        if (wave.kind() == Kind::Multiply && !w.depends(left, r.y)) wave = take(wave.child(1));
        else wave = left;
    }
    if (wave.function() != Function::Sin && wave.function() != Function::Cos) throw Unsupported{};
    const auto amplitude = w.substitute(force, wave, w.one());
    if (w.depends(amplitude, r.y) || !w.equal(force, w.arithmetic(Kind::Multiply, amplitude, wave)))
        throw Unsupported{};
    const auto phase = coefficients(take(wave.child(0)), r.y, w);
    if (phase.size() != 2) throw Unsupported{};
    const auto two = take(integer(2, w.context()));
    const auto pi = w.function(Function::Acos, w.negative(w.one()));
    auto offset = phase[0];
    if (wave.function() == Function::Cos)
        offset = w.arithmetic(Kind::Add, offset, w.arithmetic(Kind::Divide, pi, two));
    auto square = w.arithmetic(Kind::Multiply, amplitude, phase[1]);
    const auto positive = [&](const Expression &value) {
        detail::AssumptionScope scope(w.context(), w.conditions());
        const auto proof = take(semantics::query(value, Property::Positive, w.context()));
        return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
    };
    if (positive(w.negative(square))) {
        square = w.negative(square);
        offset = w.arithmetic(Kind::Add, offset, pi);
    }
    w.require(square, Property::Positive);
    const auto frequency = w.arithmetic(Kind::Divide, phase[1], two);
    const auto origin = w.arithmetic(Kind::Divide, offset, two);
    const auto initial = w.arithmetic(Kind::Add, w.arithmetic(Kind::Multiply, frequency, r.p), origin);
    const auto sine = w.function(Function::Sin, initial);
    w.require(sine, Property::Nonzero);
    const auto m = w.arithmetic(Kind::Divide, w.arithmetic(Kind::Multiply, frequency, r.q), sine);
    if (!w.primitive_identity(w.arithmetic(Kind::Power, m, two), square)) throw Unsupported{};
    const auto tangent = w.arithmetic(Kind::Divide, sine,
        w.arithmetic(Kind::Add, w.one(), w.function(Function::Cos, initial)));
    const auto scale = w.function(Function::Exp, w.arithmetic(Kind::Multiply, m, r.time));
    auto angle = w.arithmetic(Kind::Multiply, two,
        w.function(Function::Atan, w.arithmetic(Kind::Multiply, tangent, scale)));
    // Keep the winding of the initial angle outside the principal chart.
    if (!positive(w.arithmetic(Kind::Add, pi, initial)) || !positive(w.arithmetic(Kind::Subtract, pi, initial))) {
        const auto principal = w.arithmetic(Kind::Multiply, two, w.function(Function::Atan, tangent));
        angle = w.arithmetic(Kind::Add, angle, w.arithmetic(Kind::Subtract, initial, principal));
    }
    return w.arithmetic(Kind::Divide, w.arithmetic(Kind::Subtract, angle, origin), frequency);
}

} // namespace

Outcome<std::optional<std::vector<ExplicitSolution>>> reduce_autonomous(
    Expression rhs, Expression x, Expression y, Expression v, Context &context,
    std::optional<Expression> point, const std::vector<Expression> &data) {
    return algebra::polynomial_detail::recognized<std::vector<ExplicitSolution>>([&] {
        RealPrimitiveWork work(context);
        strategy_detail::variables(x, y, work, true);
        work.variable(v);
        if (same_structure(v, x) || same_structure(v, y))
            throw Failure{ErrorCode::InvalidArgument, "ODE variables must be distinct symbols"};
        if (data.size() != (point ? 2u : 0u))
            throw Failure{ErrorCode::InvalidArgument, "second-order initial data require point, value and slope"};
        rhs = work.normal(work.stored_input(rhs));
        if (work.depends(rhs, x)) throw Unsupported{};
        const auto initial = [&](const Expression &value) {
            if (work.depends(value, x) || work.depends(value, y) || work.depends(value, v))
                throw Failure{ErrorCode::InvalidArgument, "initial data must be independent of the variables"};
            return work.normal(work.stored_input(value));
        };
        auto p = point ? initial(data[0]) : take(detail::fresh_variable("C1", {&rhs, &x, &y, &v}, work.execution()));
        auto q = point ? initial(data[1]) : take(detail::fresh_variable("C2", {&rhs, &x, &y, &v, &p}, work.execution()));
        if (point) {
            *point = initial(*point);
            const std::vector<Rule> at{take(rule(x, *point, context)), take(rule(y, p, context)), take(rule(v, q, context))};
            strategy_detail::specialize_conditions(work.conditions(), at, work);
        } else {
            work.variable(p);
            work.variable(q);
        }
        Reduction r{work, x, y, v, point ? work.arithmetic(Kind::Subtract, x, *point) : x,
                    std::move(p), std::move(q), point.has_value(), {}};
        const auto terms = coefficients(rhs, v, work);
        if (terms.size() > 3 || (terms.size() > 1 && !work.is_zero(terms[1]))) throw Unsupported{};
        const auto &a = terms.size() == 3 ? terms[2] : work.zero();
        const auto &b = terms.empty() ? work.zero() : terms[0];
        if (!work.depends(a, y) && !work.depends(b, y)) quadratic_velocity(r, a, b);
        else if (work.depends(a, y)) inverse_affine(r, a, b);
        else if (r.fitted && work.is_zero(a)) {
            if (work.is_zero(r.q) && work.is_zero(work.substitute(b, y, r.p)))
                r.branch([&](RealPrimitiveWork &) { return r.p; });
            else if (b.function() || b.kind() == Kind::Multiply || b.kind() == Kind::Divide || b.kind() == Kind::Negate) {
                try { r.branch([&](RealPrimitiveWork &w) { return harmonic_orbit(r, b, w); }); }
                catch (const Unsupported &) {}
            }
            if (r.solutions.empty()) r.branch([&](RealPrimitiveWork &w) { return power_orbit(r, b, w); });
        }
        if (r.solutions.empty()) throw Unsupported{};
        return std::move(r.solutions);
    });
}

} // namespace lmcas::ode
