#include "internal.hpp"
#include "calculus/series/internal.hpp"
#include "calculus/integration/primitive.hpp"

#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/summation.hpp>

#include <algorithm>

namespace lmcas::analysis::transform_detail {
namespace {
// In the falling factorial basis the j-th moment is x^j G^(j)(x), x=a/z.
struct Generator {
    bool factorial = false;
    std::optional<Function> numerator;
    std::optional<Expression> order;

    bool entire() const { return numerator == Function::Binomial || (factorial && !numerator); }
};

Expression binomial_moments(const series_detail::Coefficients &c, const Expression &m,
    const Expression &x, Work &work) {
    const auto shifted = work.binary(Kind::Add, work.one, x);
    auto sum = work.zero, scale = work.one;
    for (std::size_t j = 0; j < c.size(); ++j) {
        take(work.execution.step());
        const auto degree = take(numbers::from_unsigned(j, work.context()));
        const auto exponent = work.binary(Kind::Subtract, m, degree);
        const auto properties = exponent.number_properties();
        if (properties && properties->signbit) break;
        if (!work.is(c[j], 0)) {
            // The last surviving derivative is constant even at x = -1.
            auto factor = work.one;
            if (!work.is(exponent, 0)) {
                factor = work.binary(Kind::Power, shifted, exponent);
                if (!properties) {
                    const auto equal = take(relations::relation(RelationOp::Equal, m, degree, work.context()));
                    const auto greater = take(relations::relation(RelationOp::Greater, m, degree, work.context()));
                    factor = take(piecewise({{work.one, equal}, {factor, greater}}, work.zero, work.context()));
                }
            }
            auto term = work.binary(Kind::Multiply, c[j], scale);
            sum = work.binary(Kind::Add, sum, work.binary(Kind::Multiply, term, factor));
        }
        if (work.is(exponent, 0)) break;
        if (j + 1 < c.size())
            scale = work.binary(Kind::Multiply, scale, work.binary(Kind::Multiply, exponent, x));
    }
    return sum;
}

Expression moments(const series_detail::Coefficients &c, const Expression &a,
    const Expression &z, const Generator &g, Work &work) {
    if (c.empty()) return work.zero;
    if (g.factorial || g.numerator) {
        const auto x = work.binary(Kind::Divide, a, z);
        if (g.numerator == Function::Binomial) return binomial_moments(c, *g.order, x, work);
        const bool falling = g.numerator == Function::Falling;
        auto image = work.one, ratio = x;
        if (g.order) {
            const auto shifted = work.binary(falling ? Kind::Add : Kind::Subtract, work.one, x);
            image = work.binary(Kind::Power, shifted, falling ? *g.order : work.negative(*g.order));
            ratio = work.binary(Kind::Divide, x, shifted);
        } else image = work.function(Function::Exp, x);
        auto sum = c.back();
        for (std::size_t j = c.size() - 1; j > 0; --j) {
            auto term = work.binary(Kind::Multiply, ratio, sum);
            if (g.order) {
                const auto shift = take(numbers::from_unsigned(j - 1, work.context()));
                const auto factor = work.binary(falling ? Kind::Subtract : Kind::Add, *g.order, shift);
                term = work.binary(Kind::Multiply, factor, term);
            }
            sum = work.binary(Kind::Add, c[j - 1], term);
        }
        return work.binary(Kind::Multiply, image, sum);
    }
    const auto difference = work.binary(Kind::Subtract, z, a);
    auto sum = c.back();
    for (std::size_t j = c.size() - 1; j > 0; --j) {
        const auto scale = work.binary(Kind::Multiply, take(numbers::from_unsigned(j, work.context())), a);
        sum = work.binary(Kind::Add, c[j - 1], work.binary(Kind::Multiply,
            work.binary(Kind::Divide, scale, difference), sum));
    }
    const auto geometric = work.binary(Kind::Divide, z, difference);
    return !sum.precision() && work.is(sum, 1) ? geometric : work.binary(Kind::Multiply, geometric, sum);
}

// Pair the two exponential modes before evaluation. With x = a/z and
// D = 1 - 2 x cos(w) + x^2, the j-th falling moment has numerator
// j! x^j sum_k binom(j+1,k) (-x)^k f(p+(j-k)w) over D^(j+1).
// This identity does not require z to be real.
Expression harmonic_moments(const series_detail::Coefficients &c, const Expression &a,
    const Expression &z, Function f, const Expression &w, const Expression &p, Work &work) {
    const auto x = work.binary(Kind::Divide, a, z);
    const auto twice = work.binary(Kind::Multiply, work.number(2), work.function(Function::Cos, w));
    const auto denominator = work.binary(Kind::Add, work.one,
        work.binary(Kind::Multiply, x, work.binary(Kind::Subtract, x, twice)));
    const auto ratio = work.binary(Kind::Divide, x, denominator);
    take(work.execution.terms(c.size() + 1));
    series_detail::Coefficients samples;
    samples.reserve(c.size() + 1);
    samples.push_back(work.function(f, work.binary(Kind::Subtract, p, w)));
    auto angle = p;
    for (std::size_t j = 0; j < c.size(); ++j) {
        if (j) {
            const auto shift = take(numbers::from_unsigned(j, work.context()));
            angle = work.binary(Kind::Add, p, work.binary(Kind::Multiply, shift, w));
        }
        samples.push_back(work.function(f, angle));
    }
    auto sum = work.zero;
    for (std::size_t j = c.size(); j-- > 0;) {
        const auto order = take(numbers::from_unsigned(j + 1, work.context()));
        if (!work.is(sum, 0))
            sum = work.binary(Kind::Multiply, work.binary(Kind::Multiply, order, ratio), sum);
        if (work.is(c[j], 0)) continue;
        auto term = samples.front();
        for (std::size_t k = j + 1; k-- > 0;) {
            take(work.execution.step());
            auto sample = samples[j + 1 - k];
            if (k) {
                const auto degree = take(numbers::from_unsigned(k, work.context()));
                const auto choose = take(apply(Function::Binomial, {order, degree}, work.context()));
                sample = work.binary(Kind::Multiply, choose, sample);
            }
            term = work.binary(Kind::Subtract, sample, work.binary(Kind::Multiply, x, term));
        }
        if (!work.is(c[j], 1)) term = work.binary(Kind::Multiply, c[j], term);
        sum = work.is(sum, 0) ? term : work.binary(Kind::Add, term, sum);
    }
    return work.binary(Kind::Divide, sum, denominator);
}

Expression select(const Expression &condition, Expression yes, Expression no, Work &work) {
    std::vector<PiecewiseBranch> branches;
    branches.push_back({std::move(yes), condition});
    return take(piecewise(std::move(branches), std::move(no), work.context()));
}

void zero_on(Transform &result, const Expression &condition, Work &work) {
    result.value = select(condition, work.zero, std::move(result.value), work);
    for (auto &bound : result.region)
        bound.subject = select(condition, work.one, std::move(bound.subject), work);
}

Transform piecewise_sequence(const Expression &value, const Expression &index,
    const Expression &spectral, Work &work) {
    Transform result{work.zero, {}, {}};
    const auto pieces = work.pieces(value, index, SignalDomain::Sequence, result);
    for (const auto &piece : pieces) {
        if (!piece.upper.number_properties()->finite) {
            const auto shifted = work.is(piece.lower, 0) ? piece.value :
                work.replace(piece.value, index, work.binary(Kind::Add, index, piece.lower));
            auto tail = z_core(shifted, index, spectral, work);
            if (!work.is(piece.lower, 0) && !work.is(tail.value, 0)) {
                const auto delay = work.binary(Kind::Power, spectral, piece.lower);
                tail.value = work.binary(Kind::Divide, tail.value, delay);
                work.premise(tail.region, spectral, Property::Nonzero, true);
                if (!work.depends(shifted, index) &&
                    take(semantics::query(shifted, Property::Nonzero, work.context())).verdict() == Verdict::Undetermined)
                    zero_on(tail, take(relations::relation(RelationOp::Equal, shifted, work.zero, work.context())), work);
            }
            work.merge(result, std::move(tail));
            continue;
        }
        auto lower = piece.lower;
        if (work.is(lower, 0)) {
            const auto initial = work.replace(piece.value, index, work.zero);
            work.premise(result.conditions, initial, Property::Finite);
            result.value = work.binary(Kind::Add, result.value, initial);
            if (work.is(piece.upper, 0)) continue;
            lower = work.one;
        }
        // A polynomial vanishing at d+1 consecutive indices vanishes identically.
        // Only the positive-index samples can introduce a pole at zero.
        const auto polynomial = take(algebra::coefficients(piece.value, index,
            algebra::CoefficientDomain::Symbolic, work.context()));
        if (polynomial && !polynomial->conditions.empty()) {
            auto guards = take(analysis::range_conditions(polynomial->conditions,
                {index, lower, piece.upper}, work.context()));
            if (!guards) throw Unsupported{};
            for (auto &guard : *guards) work.append(result.conditions, std::move(guard));
        }
        std::optional<Expression> empty;
        if (polynomial || same_structure(lower, piece.upper)) {
            auto point = lower;
            const auto count = polynomial ? polynomial->coefficients.size() : 1;
            bool nonzero = false;
            for (std::size_t j = 0; j < count; ++j) {
                take(work.execution.step());
                const auto sample = work.replace(piece.value, index, point);
                work.premise(result.conditions, sample, Property::Finite);
                const auto proof = take(semantics::query(sample, Property::Nonzero, work.context()));
                const auto verdict = take(semantics::resolve(proof, work.context()));
                if (verdict == Verdict::Proven) {
                    nonzero = true;
                    break;
                }
                if (verdict == Verdict::Undetermined) {
                    const auto test = take(relations::relation(RelationOp::Equal, sample, work.zero, work.context()));
                    empty = empty ? take(relations::logical_and(*empty, test, work.context())) : test;
                }
                if (same_structure(point, piece.upper)) break;
                point = work.binary(Kind::Add, point, work.one);
            }
            if (nonzero) empty.reset();
            else if (!empty) continue;
        }
        auto term = work.zero;
        if (same_structure(lower, piece.upper)) {
            const auto sample = work.replace(piece.value, index, lower);
            term = work.binary(Kind::Divide, sample, work.binary(Kind::Power, spectral, lower));
        } else {
            const auto body = work.binary(Kind::Multiply, piece.value,
                work.binary(Kind::Power, work.binary(Kind::Divide, work.one, spectral), index));
            const auto sum = take(analysis::sum(body, {index, lower, piece.upper}, work.context()));
            if (sum.kind() == semantics::ResultKind::Unevaluated) throw Unsupported{};
            for (auto condition : sum.conditions()) {
                if (work.depends(condition.subject, spectral)) {
                    if (empty) condition.subject = select(*empty, work.one, std::move(condition.subject), work);
                    work.append(result.region, std::move(condition), true);
                } else work.append(result.conditions, std::move(condition));
            }
            term = sum.expression();
        }
        auto domain = spectral;
        if (empty) {
            term = select(*empty, work.zero, std::move(term), work);
            domain = select(*empty, work.one, spectral, work);
        }
        work.premise(result.region, domain, Property::Nonzero, true);
        result.value = work.binary(Kind::Add, result.value, term);
    }
    return result;
}

struct Mode {
    Expression base;
    std::optional<Expression> harmonics;
    Generator generator;
    series_detail::Coefficients coefficients;
};

Mode sequence_mode(const Expression &value, const Expression &index, Transform &result, Work &work) {
    auto base = work.one;
    std::optional<Expression> harmonics;
    Generator generator;
    series_detail::Work series(work.context());
    const auto nonzero_samples = [&](const Expression &factor) {
        const auto upper = take(infinity(InfinitySign::Positive, work.context()));
        auto guards = take(analysis::range_conditions({{factor, Property::Nonzero}},
            {index, work.zero, upper}, work.context()));
        if (!guards) throw Unsupported{};
        for (auto &guard : *guards) work.append(result.conditions, std::move(guard));
    };
    const auto polynomial = [&](auto &self, const Expression &factor, bool reciprocal, bool denominator) -> Expression {
        detail::Recursion recursion(work.execution);
        if (!recursion) throw recursion.error();
        take(work.execution.step());
        const auto kind = factor.kind();
        if (kind == Kind::Multiply || kind == Kind::NaryMultiply || kind == Kind::Divide) {
            auto weight = work.one;
            for (std::size_t j = 0; j < factor.child_count(); ++j) {
                const bool divisor = j && kind == Kind::Divide;
                const auto part = self(self, take(factor.child(j)), reciprocal != divisor, denominator || divisor);
                if (work.is(part, 1)) continue;
                weight = !divisor && work.is(weight, 1) ? part :
                    work.binary(divisor ? Kind::Divide : Kind::Multiply, weight, part);
            }
            return weight;
        }
        if (!work.depends(factor, index)) {
            work.premise(result.conditions, factor, Property::Finite);
            if (denominator) work.premise(result.conditions, factor, Property::Nonzero);
            return factor;
        }
        const auto fn = factor.function();
        if (fn == Function::Factorial && reciprocal && same_structure(take(factor.child(0)), index)) {
            if (generator.factorial) throw Unsupported{};
            generator.factorial = true;
            return work.one;
        }
        if (!reciprocal && (fn == Function::Binomial || fn == Function::Rising || fn == Function::Falling) &&
            same_structure(take(factor.child(1)), index)) {
            const auto order = take(factor.child(0));
            if (work.depends(order, index)) return factor;
            if (generator.numerator) throw Unsupported{};
            generator.numerator = fn;
            generator.order = order;
            work.premise(result.conditions, order, fn == Function::Binomial ? Property::Natural : Property::Finite);
            if (denominator) {
                if (fn == Function::Binomial)
                    throw Failure{ErrorCode::Domain, "binomial denominator has finite support"};
                const auto m = fn == Function::Rising ? work.negative(order) : order;
                work.append(result.conditions, {m, Property::Natural, false});
            }
            return work.one;
        }
        const auto atom = kind == Kind::Power ? take(factor.child(0)) : factor;
        if (kind == Kind::Power && work.is(take(factor.child(1)), 0)) {
            const auto first = work.replace(atom, index, work.zero);
            work.premise(result.conditions, first, Property::Nonzero);
            nonzero_samples(atom);
            return work.one;
        }
        if ((atom.function() == Function::Sin || atom.function() == Function::Cos) &&
            (kind != Kind::Power || !work.depends(take(factor.child(1)), index))) {
            if (denominator) throw Unsupported{};
            const auto angle = work.affine(take(atom.child(0)), index, index);
            if (!angle) throw Unsupported{};
            work.premise(result.conditions, angle->first, Property::Finite);
            work.premise(result.conditions, angle->second, Property::Finite);
            harmonics = harmonics ? work.binary(Kind::Multiply, *harmonics, factor) : factor;
            return work.one;
        }
        if (kind != Kind::Power && fn != Function::Exp) {
            if (denominator) nonzero_samples(factor);
            return factor;
        }
        auto ratio = work.one, weight = work.one;
        if (kind == Kind::Power) {
            auto geometric = series_detail::geometric(factor, index, series, true);
            if (geometric) {
                ratio = std::move(geometric->base);
                weight = std::move(geometric->coefficient);
                // The first term contains a^0 even if the weight vanishes at zero.
                work.premise(result.conditions, ratio, Property::Finite);
                work.premise(result.conditions, ratio, Property::Nonzero);
            } else {
                const auto exponent = take(factor.child(1));
                if (work.depends(atom, index)) {
                    if (denominator || (exponent.number_properties() && exponent.number_properties()->signbit))
                        nonzero_samples(atom);
                    return factor;
                }
                const auto p = take(algebra::coefficients(exponent, index, algebra::CoefficientDomain::Integer,
                    work.context()));
                if (!p || !p->conditions.empty() || p->coefficients.size() != 2) throw Unsupported{};
                const auto &offset = p->coefficients[0];
                const auto &step = p->coefficients[1];
                work.premise(result.conditions, atom, Property::Finite);
                // A zero base is legal precisely when every sampled exponent is positive.
                if (denominator || work.is(offset, 0) || offset.number_properties()->signbit ||
                    step.number_properties()->signbit)
                    work.premise(result.conditions, atom, Property::Nonzero);
                ratio = work.binary(Kind::Power, atom, step);
                if (!work.is(offset, 0)) weight = work.binary(Kind::Power, atom, offset);
            }
        } else {
            const auto exponent = work.affine(take(factor.child(0)), index, index);
            if (!exponent) throw Unsupported{};
            work.premise(result.conditions, exponent->first, Property::Finite);
            work.premise(result.conditions, exponent->second, Property::Finite);
            ratio = work.function(Function::Exp, exponent->first);
            if (!work.is(exponent->second, 0)) weight = work.function(Function::Exp, exponent->second);
        }
        base = !reciprocal && work.is(base, 1) ? ratio :
            work.binary(reciprocal ? Kind::Divide : Kind::Multiply, base, ratio);
        return weight;
    };
    const auto weight = polynomial(polynomial, value, false, false);
    if (generator.numerator) {
        const bool needs_factorial = generator.numerator != Function::Binomial;
        if (generator.factorial != needs_factorial) throw Unsupported{};
    }
    if (generator.order && generator.factorial) {
        const bool rising = generator.numerator == Function::Rising;
        const auto info = generator.order->number_properties();
        if (info && info->integer && (info->zero || info->signbit == rising)) {
            if (rising) {
                generator.order = work.negative(*generator.order);
                base = work.negative(base);
            }
            generator.numerator = Function::Binomial;
            generator.factorial = false;
        } else if (work.is(*generator.order, rising ? 1 : -1)) {
            if (!rising) base = work.negative(base);
            generator = {};
        }
    }
    auto p = take(algebra::coefficients(weight, index, algebra::CoefficientDomain::Symbolic, work.context()));
    if (!p) throw Unsupported{};
    for (auto &condition : p->conditions) work.append(result.conditions, std::move(condition));
    return {std::move(base), std::move(harmonics), std::move(generator), std::move(p->coefficients)};
}

Transform mode_image(Mode &mode, const Expression &index, const Expression &spectral, Work &work) {
    Transform result{work.zero, {}, {}};
    auto &c = mode.coefficients;
    const auto &base = mode.base;
    const auto &harmonics = mode.harmonics;
    const auto &generator = mode.generator;
    series_detail::Work series(work.context());
    while (!c.empty() && series.is_zero(c.back())) c.pop_back();
    if (c.empty()) return result;
    series_detail::falling_coefficients(c, work.execution);
    std::optional<Expression> empty;
    std::vector<PiecewiseBranch> degrees;
    auto degree = work.zero;
    for (std::size_t j = c.size(); j-- > 0;) {
        const auto proof = take(semantics::query(c[j], Property::Nonzero, work.context()));
        const auto verdict = take(semantics::resolve(proof, work.context()));
        if (verdict == Verdict::Disproven) continue;
        const auto d = take(numbers::from_unsigned(j, work.context()));
        if (verdict == Verdict::Proven) {
            degree = d;
            empty.reset();
            break;
        }
        const auto test = take(relations::relation(RelationOp::Equal, c[j], work.zero, work.context()));
        empty = empty ? take(relations::logical_and(*empty, test, work.context())) : test;
        if (generator.factorial && generator.order && j)
            degrees.push_back({d, take(relations::logical_not(test, work.context()))});
    }
    if (!degrees.empty()) degree = take(piecewise(std::move(degrees), degree, work.context()));
    const bool rising = generator.numerator == Function::Rising;
    std::optional<Expression> terminates, impulse;
    bool initial_only = false;
    if (generator.order && (generator.entire() || !generator.order->number_properties())) {
        const auto m = rising ? work.negative(*generator.order) : *generator.order;
        if (generator.factorial) {
            const auto integers = take(sets::number_domain(NumberDomain::Integers, work.context()));
            const auto integral = take(relations::membership(m, integers, work.context()));
            const auto sign = take(relations::relation(RelationOp::GreaterEqual, work.real_bound(m, true),
                work.zero, work.context()));
            terminates = take(relations::logical_and(integral, sign, work.context()));
        }
        // P(n+1) has falling coefficients c[j]+(j+1)c[j+1]. Its first
        // nonzero coefficient locates the first positive sample of P.
        // A nonzero harmonic has no consecutive zeros, so 2(d+1) samples
        // suffice even when its zeros mask roots of the polynomial.
        const auto count = harmonics ? 2 * c.size() : c.size();
        for (std::size_t j = 0; j < count; ++j) {
            auto shifted = work.zero;
            if (harmonics) {
                const auto point = take(numbers::from_unsigned(j + 1, work.context()));
                const auto sample = series.normal(work.replace(*harmonics, index, point));
                if (series.is_zero(sample)) continue;
                auto k = std::min(j + 1, c.size() - 1);
                shifted = c[k];
                while (k) {
                    const auto factor = take(numbers::from_unsigned(j + 2 - k, work.context()));
                    shifted = series.arithmetic(Kind::Add, c[k - 1],
                        series.coefficient_product(Kind::Multiply, factor, shifted));
                    --k;
                }
                shifted = series.coefficient_product(Kind::Multiply, sample, shifted);
            } else if (j + 1 < c.size()) {
                const auto k = take(numbers::from_unsigned(j + 1, work.context()));
                shifted = series.arithmetic(Kind::Add, c[j], series.arithmetic(Kind::Multiply, k, c[j + 1]));
            } else shifted = c[j];
            if (series.is_zero(shifted)) continue;
            const auto bound = take(numbers::from_unsigned(j, work.context()));
            const auto within = take(relations::relation(RelationOp::LessEqual, work.real_bound(m, true),
                bound, work.context()));
            auto test = within;
            if (series.query(shifted, Property::Nonzero) != Verdict::Proven) {
                const auto zero = take(relations::relation(RelationOp::Equal, shifted, work.zero, work.context()));
                test = take(relations::logical_or(within, zero, work.context()));
            }
            impulse = impulse ? take(relations::logical_and(*impulse, test, work.context())) : test;
            if (same_structure(test, within)) break;
        }
        if (impulse && terminates) impulse = take(relations::logical_and(*terminates, *impulse, work.context()));
        if (impulse) {
            const auto verdict = take(semantics::resolve(take(relations::truth(*impulse, work.context())), work.context()));
            initial_only = verdict == Verdict::Proven;
            if (verdict != Verdict::Undetermined) impulse.reset();
        }
    }
    if (generator.entire() && !initial_only) {
        auto domain = spectral;
        if (impulse) domain = select(*impulse, work.one, spectral, work);
        work.premise(result.region, std::move(domain), Property::Nonzero, true);
    }
    const auto image = [&](const Expression &ratio) {
        if (initial_only) return c.front();
        auto value = moments(c, ratio, spectral, generator, work);
        if (generator.factorial && generator.order) {
            // P(n)(a)_n/n! behaves as n^(a+d-1). On the circle the
            // oscillation buys one power except at z = ratio (rising)
            // or -ratio (falling). At absolute convergence the Abel
            // limit there is zero, even for differentiated generators.
            const auto resonance = rising ? ratio : work.negative(ratio);
            const auto at_pole = take(relations::relation(RelationOp::Equal, spectral, resonance, work.context()));
            auto exponent = work.real_bound(*generator.order, true);
            if (rising) exponent = work.negative(exponent);
            const auto excess = work.binary(Kind::Subtract, exponent, degree);
            auto margin = work.binary(Kind::Subtract, work.function(Function::Abs, spectral),
                work.function(Function::Abs, ratio));
            const auto circle = take(relations::relation(RelationOp::Equal, margin, work.zero, work.context()));
            auto boundary = select(at_pole, excess, work.binary(Kind::Add, excess, work.one), work);
            margin = select(circle, std::move(boundary), margin, work);
            value = select(at_pole, work.zero, std::move(value), work);
            if (terminates) {
                const auto m = rising ? work.negative(*generator.order) : *generator.order;
                const auto x = work.binary(Kind::Divide, work.negative(resonance), spectral);
                value = select(*terminates, binomial_moments(c, m, x, work), std::move(value), work);
                margin = select(*terminates, work.function(Function::Abs, spectral), std::move(margin), work);
            }
            if (impulse) margin = select(*impulse, work.one, std::move(margin), work);
            work.premise(result.region, std::move(margin), Property::Positive, true);
        }
        if (impulse) value = select(*impulse, c.front(), std::move(value), work);
        return value;
    };
    if (!harmonics) {
        if (!generator.factorial && !generator.order) work.z_region(result, spectral, base);
        result.value = image(base);
        if (empty) zero_on(result, *empty, work);
        return result;
    }
    const auto angle = work.affine(take(harmonics->child(0)), index, index);
    if (!angle) throw Unsupported{};
    const auto &frequency = angle->first;
    const auto &phase = angle->second;
    const bool sine = harmonics->function() == Function::Sin;
    const auto step = work.function(Function::Sin, frequency);
    const auto first = work.function(*harmonics->function(), phase);
    if (initial_only) {
        result.value = series.coefficient_product(Kind::Multiply, c.front(), first);
        return result;
    }
    // Two successive zero samples force the entire harmonic to vanish.
    if (series.query(first, Property::Nonzero) != Verdict::Proven &&
        series.query(step, Property::Nonzero) != Verdict::Proven &&
        series.query(work.real_bound(frequency, false), Property::Nonzero) != Verdict::Proven) {
        if (series.is_zero(first) && series.is_zero(step)) return Transform{work.zero, {}, {}};
        const auto zero = take(relations::relation(RelationOp::Equal, first, work.zero, work.context()));
        const auto fixed = take(relations::relation(RelationOp::Equal, step, work.zero, work.context()));
        const auto vanishes = take(relations::logical_and(zero, fixed, work.context()));
        empty = empty ? take(relations::logical_or(*empty, vanishes, work.context())) : vanishes;
    }
    const auto harmonic_image = [&]() -> Expression {
        const auto two = work.number(2);
        if (!generator.factorial && !generator.order) {
            const auto growth = work.real_bound(frequency, false);
            if (work.is(growth, 0)) work.z_region(result, spectral, base);
            else {
                auto radius = work.function(Function::Exp, growth);
                if (!work.is(base, 1)) radius = work.binary(Kind::Multiply, base, radius);
                work.z_region(result, spectral, radius);
            }
        }
        if (!generator.numerator && !generator.factorial && c.size() == 1 && work.is(phase, 0)) {
            const auto cosine = work.binary(Kind::Multiply, base, work.function(Function::Cos, frequency));
            const auto denominator = work.binary(Kind::Add, work.binary(Kind::Subtract,
                work.binary(Kind::Power, spectral, two),
                work.binary(Kind::Multiply, work.binary(Kind::Multiply, two, spectral), cosine)),
                work.binary(Kind::Power, base, two));
            const auto numerator = sine ? work.binary(Kind::Multiply, base, step) :
                work.binary(Kind::Subtract, spectral, cosine);
            auto value = work.binary(Kind::Divide, work.binary(Kind::Multiply, spectral, numerator), denominator);
            return work.is(c.front(), 1) ? value : work.binary(Kind::Multiply, c.front(), value);
        }
        if (!generator.numerator && !generator.factorial &&
            series.query(frequency, Property::Real) == Verdict::Proven &&
            series.query(phase, Property::Real) == Verdict::Proven)
            return harmonic_moments(c, base, spectral, *harmonics->function(), frequency, phase, work);
        const auto i = take(complex(work.zero, work.one, work.context()));
        const auto branch = [&](const Expression &unit) {
            const auto ratio = work.function(Function::Exp, work.binary(Kind::Multiply, unit, frequency));
            auto term = image(work.binary(Kind::Multiply, base, ratio));
            if (!work.is(phase, 0)) term = work.binary(Kind::Multiply,
                work.function(Function::Exp, work.binary(Kind::Multiply, unit, phase)), term);
            return term;
        };
        return work.binary(Kind::Divide,
            work.binary(sine ? Kind::Subtract : Kind::Add, branch(i), branch(work.negative(i))),
            sine ? work.binary(Kind::Multiply, two, i) : two);
    };
    result.value = harmonic_image();
    if (empty) zero_on(result, *empty, work);
    return result;
}
} // namespace

Transform z_core(const Expression &value, const Expression &index, const Expression &spectral, Work &work) {
    if (work.is(value, 0)) return {value, {}, {}};
    Transform result{work.zero, {}, {}};
    std::vector<Mode> modes;
    series_detail::Work series(work.context());
    // Combine weights before taking any ROC. A cancelled pole cannot
    // restrict the sum, but the original sample domains still apply.
    const auto combine = [&](Mode mode, Expression scale) {
        if (mode.harmonics) {
            auto angle = work.affine(take(mode.harmonics->child(0)), index, index);
            if (!angle) throw Unsupported{};
            auto &[frequency, phase] = *angle;
            const auto fn = *mode.harmonics->function();
            // At a multiple of pi the harmonic is itself geometric.
            if (series.is_zero(work.function(Function::Sin, frequency))) {
                mode.base = series.coefficient_product(Kind::Multiply, mode.base,
                    work.function(Function::Cos, frequency));
                scale = series.coefficient_product(Kind::Multiply, scale, work.function(fn, phase));
                mode.harmonics.reset();
            } else {
                if (frequency.number_properties() && frequency.number_properties()->signbit) {
                    frequency = work.negative(frequency);
                    phase = work.negative(phase);
                    if (fn == Function::Sin) scale = work.negative(scale);
                }
                auto argument = work.is(frequency, 1) ? index : work.binary(Kind::Multiply, frequency, index);
                if (!work.is(phase, 0)) argument = work.binary(Kind::Add, argument, phase);
                mode.harmonics = work.function(fn, argument);
            }
        }
        if (!work.is(scale, 1))
            for (auto &c : mode.coefficients) c = series.coefficient_product(Kind::Multiply, scale, c);
        const auto same = [&](const std::optional<Expression> &a, const std::optional<Expression> &b) {
            return a && b ? series.same(*a, *b) : !a && !b;
        };
        for (auto &other : modes) {
            take(work.execution.step());
            if (other.generator.numerator != mode.generator.numerator ||
                other.generator.factorial != mode.generator.factorial ||
                !same(other.generator.order, mode.generator.order) ||
                !same(other.harmonics, mode.harmonics) || !series.same(other.base, mode.base)) continue;
            auto &c = other.coefficients;
            if (c.size() < mode.coefficients.size()) c.resize(mode.coefficients.size(), work.zero);
            for (std::size_t j = 0; j < mode.coefficients.size(); ++j)
                c[j] = series.arithmetic(Kind::Add, c[j], mode.coefficients[j]);
            return;
        }
        take(work.execution.terms(modes.size() + 1));
        modes.push_back(std::move(mode));
    };
    const auto collect = [&](auto &self, const Expression &term, const Expression &scale) -> void {
        detail::Recursion recursion(work.execution);
        if (!recursion) throw recursion.error();
        take(work.execution.step());
        const auto kind = term.kind();
        if (!work.depends(term, index)) {
            work.premise(result.conditions, term, Property::Finite);
            combine({work.one, {}, {}, {term}}, scale);
            return;
        }
        if (kind == Kind::Add || kind == Kind::NaryAdd || kind == Kind::Subtract) {
            for (std::size_t j = 0; j < term.child_count(); ++j) {
                const auto factor = kind == Kind::Subtract && j ? work.negative(scale) : scale;
                self(self, take(term.child(j)), factor);
            }
            return;
        }
        if (kind == Kind::Negate) {
            self(self, take(term.child(0)), work.negative(scale));
            return;
        }
        if (kind == Kind::Piecewise) {
            auto piece = piecewise_sequence(term, index, spectral, work);
            if (!work.is(scale, 1)) {
                piece.value = work.binary(Kind::Multiply, scale, piece.value);
                if (series.query(scale, Property::Nonzero) != Verdict::Proven)
                    zero_on(piece, take(relations::relation(RelationOp::Equal, scale, work.zero, work.context())), work);
            }
            work.merge(result, std::move(piece));
            return;
        }
        if (kind == Kind::Multiply || kind == Kind::Divide) {
            auto parts = work.split(term, index);
            if (!work.is(parts.first, 1) && !work.is(parts.second, 1)) {
                work.premise(result.conditions, parts.first, Property::Finite);
                self(self, parts.second, series.coefficient_product(Kind::Multiply, scale, parts.first));
                return;
            }
        }
        auto mode = sequence_mode(term, index, result, work);
        if (!mode.harmonics || mode.harmonics->function()) {
            combine(std::move(mode), scale);
            return;
        }
        calculus::ConditionalWork projection(work.context());
        try {
            const auto terms = calculus::primitive_detail::harmonic_terms(*mode.harmonics, projection);
            for (const auto &harmonic : terms) {
                if (work.is(harmonic.coefficient, 0)) continue;
                if (work.is(harmonic.factor, 1)) mode.harmonics.reset();
                else mode.harmonics = harmonic.factor;
                combine(mode, series.coefficient_product(Kind::Multiply, scale, harmonic.coefficient));
            }
        } catch (const calculus::primitive_detail::Unsupported &) { throw Unsupported{}; }
        for (auto &condition : projection.release_conditions()) {
            if (work.depends(condition.subject, index)) throw Unsupported{};
            work.append(result.conditions, std::move(condition));
        }
    };
    collect(collect, value, work.one);
    for (auto &mode : modes) {
        auto image = mode_image(mode, index, spectral, work);
        if (result.region.empty() && work.is(result.value, 0)) {
            result.value = std::move(image.value);
            result.region = std::move(image.region);
        } else if (!work.is(image.value, 0)) work.merge(result, std::move(image));
    }
    return result;
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> z_transform(Expression value, Expression index,
    Expression spectral, Context &context) {
    return transform_detail::run(std::move(value), std::move(index), std::move(spectral),
        context, transform_detail::z_core, true);
}
} // namespace lmcas::analysis
