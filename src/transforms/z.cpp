#include "internal.hpp"
#include "calculus/series/internal.hpp"
#include "calculus/integration/primitive.hpp"

#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/summation.hpp>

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
    return work.is(sum, 1) ? geometric : work.binary(Kind::Multiply, geometric, sum);
}
}
Transform z_core(const Expression &value, const Expression &index, const Expression &spectral, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (auto result = linearity(value, index, spectral, work, z_core)) return std::move(*result);
    if (value.kind() == Kind::Piecewise) {
        Transform result{work.zero, {}, {}};
        const auto pieces = work.pieces(value, index, SignalDomain::Sequence, result);
        for (const auto &piece : pieces) {
            if (!piece.upper.number_properties()->finite) {
                // Restart a one-sided tail at zero, preserving its own ROC.
                const auto shifted = work.is(piece.lower, 0) ? piece.value :
                    work.replace(piece.value, index, work.binary(Kind::Add, index, piece.lower));
                auto tail = z_core(shifted, index, spectral, work);
                if (!work.is(piece.lower, 0)) {
                    const auto delay = work.binary(Kind::Power, spectral, piece.lower);
                    tail.value = work.binary(Kind::Divide, tail.value, delay);
                    work.premise(tail.region, spectral, Property::Nonzero, true);
                }
                work.merge(result, std::move(tail));
                continue;
            }
            if (work.is(piece.upper, 0)) {
                const auto initial = work.replace(piece.value, index, work.zero);
                work.premise(result.conditions, initial, Property::Finite);
                result.value = work.binary(Kind::Add, result.value, initial);
                continue;
            }
            work.premise(result.region, spectral, Property::Nonzero, true);
            const auto body = work.binary(Kind::Multiply, piece.value,
                work.binary(Kind::Power, work.binary(Kind::Divide, work.one, spectral), index));
            const auto sum = take(analysis::sum(body, {index, piece.lower, piece.upper}, work.context()));
            if (sum.kind() == semantics::ResultKind::Unevaluated) throw Unsupported{};
            for (const auto &condition : sum.conditions()) work.append(result.conditions, condition);
            result.value = work.binary(Kind::Add, result.value, sum.expression());
        }
        return result;
    }
    if (!work.depends(value, index)) {
        Transform result{work.binary(Kind::Multiply, value, work.binary(Kind::Divide, spectral,
            work.binary(Kind::Subtract, spectral, work.one))), {}, {}};
        work.premise(result.conditions, value, Property::Finite);
        work.z_region(result, spectral, work.one);
        return result;
    }
    Transform result{work.zero, {}, {}};
    auto base = work.one;
    std::optional<Expression> harmonics;
    Generator generator;
    series_detail::Work series(work.context());
    const auto polynomial = [&](auto &self, const Expression &factor, bool reciprocal) -> Expression {
        detail::Recursion recursion(work.execution);
        if (!recursion) throw recursion.error();
        take(work.execution.step());
        const auto kind = factor.kind();
        if (kind == Kind::Multiply || kind == Kind::NaryMultiply || kind == Kind::Divide) {
            auto weight = work.one;
            for (std::size_t j = 0; j < factor.child_count(); ++j) {
                const bool divisor = j && kind == Kind::Divide;
                const auto part = self(self, take(factor.child(j)), reciprocal != divisor);
                if (work.is(part, 1)) continue;
                weight = !divisor && work.is(weight, 1) ? part :
                    work.binary(divisor ? Kind::Divide : Kind::Multiply, weight, part);
            }
            return weight;
        }
        if (!work.depends(factor, index)) return factor;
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
            return work.one;
        }
        const auto atom = kind == Kind::Power ? take(factor.child(0)) : factor;
        if ((atom.function() == Function::Sin || atom.function() == Function::Cos) &&
            (kind != Kind::Power || !work.depends(take(factor.child(1)), index))) {
            if (reciprocal) throw Unsupported{};
            const auto angle = work.affine(take(atom.child(0)), index, index);
            if (!angle) throw Unsupported{};
            work.premise(result.conditions, angle->first, Property::Finite);
            work.premise(result.conditions, angle->second, Property::Finite);
            harmonics = harmonics ? work.binary(Kind::Multiply, *harmonics, factor) : factor;
            return work.one;
        }
        if (kind != Kind::Power && fn != Function::Exp) return factor;
        auto ratio = work.one, weight = work.one;
        if (kind == Kind::Power) {
            if (const auto degree = work.degree(factor, index); degree && work.is(*degree, 0))
                throw Failure{ErrorCode::Domain, "zeroth sequence power is undefined at index zero"};
            auto geometric = series_detail::geometric(factor, index, series, true);
            if (!geometric) return factor;
            ratio = std::move(geometric->base);
            weight = std::move(geometric->coefficient);
            // The first term contains a^0 even if the weight vanishes at zero.
            work.premise(result.conditions, ratio, Property::Finite);
            work.premise(result.conditions, ratio, Property::Nonzero);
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
    const auto weight = polynomial(polynomial, value, false);
    if (generator.numerator) {
        const bool needs_factorial = generator.numerator != Function::Binomial;
        if (generator.factorial != needs_factorial) throw Unsupported{};
    }
    std::optional<Expression> zero_order, terminates;
    if (generator.order) {
        // rising(a,n)/n! = (-1)^n binomial(-a,n) when -a is natural.
        const bool rising = generator.numerator == Function::Rising;
        const auto info = generator.order->number_properties();
        if (!info) {
            zero_order = take(relations::relation(RelationOp::Equal, *generator.order, work.zero, work.context()));
            if (generator.factorial) {
                const auto integers = take(sets::number_domain(NumberDomain::Integers, work.context()));
                const auto integral = take(relations::membership(*generator.order, integers, work.context()));
                const auto sign = take(relations::relation(rising ? RelationOp::Less : RelationOp::Greater,
                    *generator.order, work.zero, work.context()));
                terminates = take(relations::logical_and(integral, sign, work.context()));
            }
        } else if (generator.factorial && info->integer && (info->zero || info->signbit == rising)) {
            if (rising) {
                generator.order = work.negative(*generator.order);
                base = work.negative(base);
            }
            generator.numerator = Function::Binomial;
            generator.factorial = false;
        }
    }
    auto p = take(algebra::coefficients(weight, index, algebra::CoefficientDomain::Symbolic, work.context()));
    if (!p) throw Unsupported{};
    for (auto &condition : p->conditions) work.append(result.conditions, std::move(condition));
    auto &c = p->coefficients;
    series_detail::falling_coefficients(c, work.execution);
    const bool initial_only = generator.order && work.is(*generator.order, 0);
    const auto image = [&](const Expression &ratio) {
        if (c.empty()) return work.zero;
        if (initial_only) return c.front();
        auto value = moments(c, ratio, spectral, generator, work);
        if (!zero_order) return value;
        // Select the initial sample before evaluating any inverse power of z.
        std::vector<PiecewiseBranch> branches{{c.front(), *zero_order}};
        if (terminates && c.size() > 1) {
            const bool rising = generator.numerator == Function::Rising;
            const auto m = rising ? work.negative(*generator.order) : *generator.order;
            const auto x = work.binary(Kind::Divide, rising ? work.negative(ratio) : ratio, spectral);
            branches.push_back({binomial_moments(c, m, x, work), *terminates});
        }
        return take(piecewise(std::move(branches), std::move(value), work.context()));
    };
    if (generator.entire() && !initial_only) {
        const auto domain = zero_order ? take(piecewise({{work.one, *zero_order}}, spectral, work.context())) : spectral;
        work.premise(result.region, domain, Property::Nonzero, true);
    }
    const auto region = [&](const Expression &radius) {
        if (!terminates) return work.z_region(result, spectral, radius);
        const auto magnitude = work.function(Function::Abs, spectral);
        const auto margin = work.binary(Kind::Subtract, magnitude, work.function(Function::Abs, radius));
        auto domain = take(piecewise({{work.one, *zero_order}, {magnitude, *terminates}}, margin, work.context()));
        work.premise(result.region, std::move(domain), Property::Positive, true);
    };
    const auto term_image = [&](const Expression &factor) -> Expression {
        if (work.is(factor, 1)) {
            if (!generator.entire()) region(base);
            return image(base);
        }
        const auto angle = work.affine(take(factor.child(0)), index, index);
        if (!angle) throw Unsupported{};
        const auto &[frequency, phase] = *angle;
        const bool sine = factor.function() == Function::Sin;
        const auto two = work.number(2);
        if (!generator.entire()) {
            const auto growth = work.real_bound(frequency, false);
            if (work.is(growth, 0)) region(base);
            else {
                const auto radius = work.function(Function::Exp, growth);
                region(work.is(base, 1) ? radius :
                    work.binary(Kind::Multiply, base, radius));
            }
        }
        if (!generator.numerator && !generator.factorial && c.size() == 1 && work.is(phase, 0)) {
            const auto cosine = work.binary(Kind::Multiply, base, work.function(Function::Cos, frequency));
            const auto denominator = work.binary(Kind::Add, work.binary(Kind::Subtract,
                work.binary(Kind::Power, spectral, two),
                work.binary(Kind::Multiply, work.binary(Kind::Multiply, two, spectral), cosine)),
                work.binary(Kind::Power, base, two));
            const auto numerator = sine ? work.binary(Kind::Multiply, base, work.function(Function::Sin, frequency)) :
                work.binary(Kind::Subtract, spectral, cosine);
            auto value = work.binary(Kind::Divide, work.binary(Kind::Multiply, spectral, numerator), denominator);
            return work.is(c.front(), 1) ? value : work.binary(Kind::Multiply, c.front(), value);
        }
        // Both branches are needed even for real angles: z may be complex.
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
    if (!harmonics || harmonics->function()) {
        result.value = term_image(harmonics ? *harmonics : work.one);
        return result;
    }
    calculus::ConditionalWork projection(work.context());
    try {
        for (const auto &term : calculus::primitive_detail::harmonic_terms(*harmonics, projection)) {
            if (work.is(term.coefficient, 0)) continue;
            const auto scaled = work.binary(Kind::Multiply, term.coefficient, term_image(term.factor));
            result.value = work.binary(Kind::Add, result.value, scaled);
        }
    } catch (const calculus::primitive_detail::Unsupported &) { throw Unsupported{}; }
    for (auto &condition : projection.release_conditions()) {
        if (work.depends(condition.subject, index)) throw Unsupported{};
        work.append(result.conditions, std::move(condition));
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
