#include <lmcas/series.hpp>
#include <lmcas/sets.hpp>

#include "internal.hpp"
#include "calculus/power_log.hpp"

namespace lmcas::analysis {
namespace {
using namespace series_detail;

SeriesRadius radius(Expression value, Work &work) {
    work.output(value);
    work.finish();
    return {std::move(value), std::move(work.conditions)};
}
SeriesConvergence verdict(bool converges, ConvergenceMethod method, Work &work) {
    work.finish();
    return {converges ? ConvergenceVerdict::Convergent : ConvergenceVerdict::Divergent,
        method, std::move(work.conditions)};
}

} // namespace

namespace series_detail {
std::optional<Geometric> geometric(const Expression &value, const Expression &index, Work &work, bool weighted) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (weighted && value.precision()) return {};
    if (value.kind() == Kind::Power) {
        const auto base = take(value.child(0)), exponent = take(value.child(1));
        if (work.depends(base, index)) return {};
        if (work.same(exponent, index)) return Geometric{work.one, base};
        if (value.precision() || !work.depends(exponent, index) ||
            work.query(base, Property::Nonzero) != Verdict::Proven) return {};
        const auto powers = take(algebra::coefficients(
            exponent, index, algebra::CoefficientDomain::Integer, work.context()));
        if (!powers || !powers->conditions.empty() || powers->coefficients.size() != 2) return {};
        return Geometric{work.arithmetic(Kind::Power, base, powers->coefficients[0]),
            work.arithmetic(Kind::Power, base, powers->coefficients[1])};
    }
    if (value.kind() == Kind::Negate) {
        auto result = geometric(take(value.child(0)), index, work, weighted);
        if (result) result->coefficient = weighted ? take(negate(result->coefficient, work.context())) :
            work.negative(result->coefficient);
        return result;
    }
    if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide) return {};
    const auto a = take(value.child(0)), b = take(value.child(1));
    auto left = geometric(a, index, work, weighted);
    if (!weighted && !left && work.depends(a, index)) return {};
    auto right = geometric(b, index, work, weighted);
    if (!left && !right) return {};
    if (!weighted && !right && work.depends(b, index)) return {};
    if (right && value.precision() && (left || value.kind() == Kind::Divide)) return {};
    if (right && value.kind() == Kind::Divide && work.query(right->base, Property::Nonzero) != Verdict::Proven)
        return {};
    auto base = work.coefficient_product(value.kind(), left ? left->base : work.one,
        right ? right->base : work.one);
    auto weight = left ? left->coefficient : a;
    const auto &other = right ? right->coefficient : b;
    if (!weighted) weight = work.coefficient_product(value.kind(), weight, other);
    else if (!work.same(other, work.one)) {
        if (value.kind() == Kind::Multiply && work.same(weight, work.one)) weight = other;
        else weight = take(detail::binary(value.kind(), weight, other, work.execution));
    }
    return Geometric{std::move(weight), std::move(base)};
}

std::optional<int> unit_comparison(const Expression &base, Work &work) {
    if (base.number_properties()) {
        const auto value = work.real_value(base);
        return work.compare(work.absolute(value), work.one);
    }
    if (base.kind() == Kind::Complex && take(base.child(0)).number_properties() &&
        take(base.child(1)).number_properties()) {
        const auto real = work.real_value(take(base.child(0)));
        const auto imag = work.real_value(take(base.child(1)));
        const auto square = work.arithmetic(Kind::Add,
            work.arithmetic(Kind::Multiply, real, real), work.arithmetic(Kind::Multiply, imag, imag));
        return work.compare(square, work.one);
    }
    return {};
}
} // namespace series_detail

namespace {
using namespace series_detail;

// Real logarithmico-exponential functions are eventually monotone (Hardy's
// theorem). A zero tail limit therefore proves decreasing magnitude; a zero
// limit alone would not suffice for a general oscillatory amplitude.
bool log_exp(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (work.same(value, index)) return true;
    if (!work.depends(value, index)) return work.query(value, Property::Real) == Verdict::Proven;
    switch (value.kind()) {
    case Kind::Add: case Kind::Subtract: case Kind::Negate: case Kind::Multiply: case Kind::Divide:
    case Kind::NaryAdd: case Kind::NaryMultiply: case Kind::Power: break;
    case Kind::Call:
        if (value.function() != Function::Exp && value.function() != Function::Ln &&
            value.function() != Function::Sqrt && value.function() != Function::Abs &&
            value.function() != Function::Log10 && value.function() != Function::Log1p &&
            value.function() != Function::Expm1) return false;
        break;
    default: return false;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!log_exp(take(value.child(i)), index, work)) return false;
    return true;
}

bool nonzero_tail(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (work.query(value, Property::Defined) == Verdict::Proven &&
        work.query(value, Property::Nonzero) == Verdict::Proven) return true;
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide)
        return nonzero_tail(take(value.child(0)), index, work) &&
            nonzero_tail(take(value.child(1)), index, work);
    if (value.kind() == Kind::Negate) return nonzero_tail(take(value.child(0)), index, work);
    const auto limit = work.tail_limit(value, index);
    return limit && work.query(*limit, Property::Nonzero) == Verdict::Proven;
}

using detail::PowerLog;

std::optional<PowerLog> power_log(const Expression &value, const Expression &index, Work &work) {
    auto item = detail::power_log(value, index, work.execution, work.zero, work.one, true);
    if (item) {
        item->coefficient = work.normal(std::move(item->coefficient));
        item->power = work.normal(std::move(item->power));
        item->log_power = work.normal(std::move(item->log_power));
    }
    return item;
}

bool below(const PowerLog &item, const Expression &threshold, Work &work) {
    const auto comparison = work.compare(item.power, threshold);
    return comparison < 0 || (!comparison && work.compare(item.log_power, threshold) < 0);
}

std::optional<SeriesConvergence> power_test(const Expression &input, const Expression &index, Work &work) {
    auto geometric = series_detail::geometric(input, index, work, true);
    auto item = power_log(geometric ? geometric->coefficient : input, index, work);
    if (!item || work.query(item->power, Property::Real) == Verdict::Disproven ||
        work.query(item->log_power, Property::Real) == Verdict::Disproven) return {};
    work.require(item->power, Property::Real);
    work.require(item->log_power, Property::Real);
    work.require(item->coefficient, Property::Finite);
    if (geometric) work.require(geometric->base, Property::Finite);
    if (work.is_zero(item->coefficient)) return verdict(true, ConvergenceMethod::Term, work);
    bool alternating = false;
    if (geometric) {
        const auto comparison = unit_comparison(geometric->base, work);
        if (!comparison) {
            auto margin = work.arithmetic(Kind::Subtract, work.one, work.absolute(geometric->base));
            if (work.query(margin, Property::Positive) == Verdict::Disproven) throw Unsupported{};
            work.require(margin, Property::Positive);
            return verdict(true, ConvergenceMethod::Ratio, work);
        }
        if (*comparison != 0) {
            if (*comparison > 0) work.require(item->coefficient, Property::Nonzero);
            return verdict(*comparison < 0, ConvergenceMethod::Ratio, work);
        }
        if (!geometric->base.number_properties()) throw Unsupported{};
        alternating = work.compare(geometric->base, work.zero) < 0;
    }
    const auto threshold = alternating ? work.zero : work.negative(work.one);
    auto margin = work.arithmetic(Kind::Subtract, threshold, item->power);
    const bool boundary = work.is_zero(margin);
    if (boundary) margin = work.arithmetic(Kind::Subtract, threshold, item->log_power);
    const auto proof = work.query(margin, Property::Positive);
    if (proof == Verdict::Undetermined) work.require(margin, Property::Positive);
    if (proof == Verdict::Disproven) {
        if (!boundary && work.query(margin, Property::Nonzero) != Verdict::Proven) throw Unsupported{};
        work.require(item->coefficient, Property::Nonzero);
    }
    return verdict(proof != Verdict::Disproven,
        alternating ? ConvergenceMethod::Leibniz : ConvergenceMethod::Power, work);
}

// A prefix of sum z^j/j! tends to exp(z), which is finite and nonzero
// even for complex z. It therefore contributes a unit root-test factor.
bool exponential_prefix(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (value.precision()) return false;
    if (value.kind() == Kind::Negate) return exponential_prefix(take(value.child(0)), index, work);
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
        auto sequence = take(value.child(0)), scale = take(value.child(1));
        if (value.kind() == Kind::Multiply && !work.depends(sequence, index)) std::swap(sequence, scale);
        if (work.depends(scale, index) || !exponential_prefix(sequence, index, work)) return false;
        work.require(scale, Property::Finite);
        work.require(scale, Property::Nonzero);
        return true;
    }
    if (value.kind() != Kind::Summation || !work.same(take(value.child(1)), work.zero)) return false;
    const auto top = take(algebra::coefficients(take(value.child(2)), index,
        algebra::CoefficientDomain::Integer, work.context()));
    if (!top || !top->conditions.empty() || top->coefficients.size() != 2 ||
        work.compare(top->coefficients[1], work.zero) <= 0) return false;
    const auto &j = *detail::binding_variable(value);
    detail::AssumptionScope binding(work.context(), j, BindingDomain::Integer);
    const auto body = take(value.child(0));
    if (body.kind() != Kind::Divide || work.same(j, index) || work.depends(body, index)) return false;
    const auto denominator = take(body.child(1));
    if (denominator.function() != Function::Gamma) return false;
    const auto argument = take(algebra::coefficients(take(denominator.child(0)), j,
        algebra::CoefficientDomain::Integer, work.context()));
    if (!argument || !argument->conditions.empty() || argument->coefficients.size() != 2 ||
        !work.same(argument->coefficients[0], work.one) || !work.same(argument->coefficients[1], work.one))
        return false;
    const auto numerator = take(body.child(0));
    if (work.same(numerator, work.one)) return true;
    const auto item = geometric(numerator, j, work);
    if (!item) return false;
    work.require(item->coefficient, Property::Finite);
    work.require(item->coefficient, Property::Nonzero);
    work.require(item->base, Property::Finite);
    work.require(item->base, Property::Nonzero);
    return true;
}

// Use a real interpolation only after separating integer parity. Taking
// the magnitude before the root also covers terms which vanish on the tail.
std::optional<Expression> root_limit(const Expression &term, const Expression &index, Work &work) {
    if (term.precision()) return {};
    // |b(n)^(an+c)|^(1/n) = |b(n)|^(a+c/n) even for signed bases
    // when the exponent is integer-valued on the tail.
    if (term.kind() == Kind::Power && work.depends(take(term.child(1)), index)) {
        const auto base = take(term.child(0)), exponent = take(term.child(1));
        if (discrete_power(base, index, work) || !log_exp(base, index, work)) return {};
        const auto magnitude = [&]() -> std::optional<Expression> {
            if (const auto limit = work.tail_limit(base, index)) {
                if (const auto n = limit->number_properties(); n && !n->finite) return work.infinite();
                return work.absolute(*limit);
            }
            return work.tail_limit(work.absolute(base), index);
        };
        if (work.same(exponent, index)) return magnitude();
        const auto p = take(algebra::coefficients(exponent, index, algebra::CoefficientDomain::Integer, work.context()));
        if (p && p->conditions.empty() && p->coefficients.size() == 2) {
            const auto &slope = p->coefficients[1];
            const bool increasing = work.compare(slope, work.zero) > 0;
            if (!increasing && !nonzero_tail(base, index, work)) return {};
            if (auto limit = magnitude()) {
                if (work.is_zero(*limit)) return increasing ? work.zero : work.infinite();
                if (const auto n = limit->number_properties(); n && !n->finite)
                    return increasing ? work.infinite() : work.zero;
                if (!increasing) work.require(*limit, Property::Nonzero);
                return work.arithmetic(Kind::Power, *limit, slope);
            }
        }
    }
    if (discrete_power(term, index, work) || !log_exp(term, index, work)) return {};
    if (term.function() == Function::Exp) {
        const auto argument = take(term.child(0));
        if (work.query(argument, Property::Real) == Verdict::Proven) {
            const auto rate = work.arithmetic(Kind::Divide, argument, index);
            return work.tail_limit(take(apply(Function::Exp, rate, work.context())), index);
        }
    }
    const auto exponent = work.arithmetic(Kind::Divide, work.one, index);
    return work.tail_limit(take(power(work.absolute(term), exponent, work.context())), index);
}

std::optional<int> compare_one(const Expression &value, Work &work) {
    if (const auto p = value.number_properties()) {
        if (!p->finite) return p->signbit ? -1 : 1;
        return work.compare(value, work.one);
    }
    const auto margin = work.arithmetic(Kind::Subtract, value, work.one);
    if (work.is_zero(margin)) return 0;
    if (work.query(margin, Property::Positive) == Verdict::Proven) return 1;
    if (work.query(margin, Property::Negative) == Verdict::Proven) return -1;
    return {};
}

SeriesConvergence comparison_test(const Expression &term, const Expression &index, Work &work) {
    if (term.precision() || !log_exp(term, index, work)) throw Unsupported{};
    // Real logarithmico-exponential germs are eventually of one sign and
    // monotone. Compare their integral at infinity after x = 1/t.
    detail::AssumptionScope real(work.context(), index, BindingDomain::Real);
    const std::vector<Condition> tail{{index, Property::Positive, true}};
    detail::AssumptionScope positive(work.context(), tail);
    // The germ checks the logarithm and power branches on the tail,
    // not on the entire positive axis (consider log(log(n))).
    detail::AssumptionScope premises(work.context(), work.conditions);
    auto inverse = work.arithmetic(Kind::Divide, work.one, index);
    auto density = take(substitute(term, take(rule(index, inverse, work.context())), work.context()));
    density = work.arithmetic(Kind::Divide, density, work.arithmetic(Kind::Multiply, index, index));
    const auto orders = integral_orders(density, index, work.context());
    for (const auto &order : orders) {
        if (work.is_zero(order.coefficient)) continue;
        for (const auto &rate : order.rates) {
            if (work.is_zero(rate)) continue;
            if (work.query(rate, Property::Positive) == Verdict::Proven)
                return verdict(true, ConvergenceMethod::Comparison, work);
            if (work.query(rate, Property::Negative) == Verdict::Proven &&
                work.query(order.coefficient, Property::Nonzero) == Verdict::Proven)
                return verdict(false, ConvergenceMethod::Comparison, work);
            throw Unsupported{};
        }
        throw Unsupported{};
    }
    return verdict(true, ConvergenceMethod::Comparison, work);
}

SeriesConvergence analyze(const Expression &input, const Expression &index, Work &work) {
    if (input.precision() && discrete_power(input, index, work) &&
        !(input.kind() == Kind::Power && work.same(take(input.child(1)), index))) throw Unsupported{};
    if (auto item = geometric(input, index, work)) {
        work.require(item->coefficient, Property::Finite);
        work.require(item->base, Property::Finite);
        if (work.is_zero(item->coefficient) || work.is_zero(item->base))
            return verdict(true, ConvergenceMethod::Geometric, work);
        const auto comparison = unit_comparison(item->base, work);
        if (comparison) {
            if (*comparison >= 0) work.require(item->coefficient, Property::Nonzero);
            return verdict(*comparison < 0, ConvergenceMethod::Geometric, work);
        }
    }
    const auto split = alternating(input, index, work);
    const auto &term = split.amplitude;
    if (auto item = monomial(term, index, work)) {
        work.require(item->coefficient, Property::Finite);
        if (work.is_zero(item->coefficient)) return verdict(true, ConvergenceMethod::Term, work);
        if (split.odd) {
            if (work.compare(item->exponent, work.zero) < 0)
                return verdict(true, ConvergenceMethod::Leibniz, work);
            work.require(item->coefficient, Property::Nonzero);
            return verdict(false, ConvergenceMethod::Term, work);
        }
        const bool converges = work.compare(item->exponent, work.negative(work.one)) < 0;
        if (!converges) work.require(item->coefficient, Property::Nonzero);
        return verdict(converges, ConvergenceMethod::Power, work);
    }
    if (auto result = power_test(input, index, work)) return *result;
    const bool discrete = discrete_power(term, index, work);
    if (split.odd && !discrete && log_exp(term, index, work)) {
        const auto limit = work.tail_limit(term, index);
        if (limit && work.is_zero(*limit)) return verdict(true, ConvergenceMethod::Leibniz, work);
        if (limit && work.query(*limit, Property::Nonzero) == Verdict::Proven)
            return verdict(false, ConvergenceMethod::Term, work);
    }

    // A ratio is a proof only when the term is nonzero on the declared tail.
    const bool root_first = term.kind() == Kind::Power && work.depends(take(term.child(1)), index);
    const auto root_test = [&]() -> std::optional<SeriesConvergence> {
        const auto limit = root_limit(term, index, work);
        if (!limit) return {};
        const auto order = compare_one(*limit, work);
        if (!order || !*order) return {};
        return verdict(*order < 0, ConvergenceMethod::Root, work);
    };
    if (root_first)
        if (auto result = root_test()) return *result;
    if (discrete) throw Unsupported{};
    if (nonzero_tail(term, index, work)) {
        const auto next = take(substitute(term,
            take(rule(index, work.arithmetic(Kind::Add, index, work.one), work.context())), work.context()));
        const auto ratio = work.absolute(work.arithmetic(Kind::Divide, next, term));
        const auto limit = work.tail_limit(ratio, index);
        if (limit) {
            const auto order = compare_one(*limit, work);
            if (order && *order) return verdict(*order < 0, ConvergenceMethod::Ratio, work);
            if (order) {
                // At ratio one, n(1-r_n) has the same limit as n(1/r_n-1).
                // Divergence of absolute values alone does not imply divergence.
                const auto correction = work.arithmetic(Kind::Multiply, index,
                    work.arithmetic(Kind::Subtract, work.one, ratio));
                const auto rate = work.tail_limit(correction, index);
                if (rate) {
                    const auto test = compare_one(*rate, work);
                    if (test && *test > 0) return verdict(true, ConvergenceMethod::Raabe, work);
                    if (test && *test < 0 && !split.odd &&
                        (work.query(term, Property::Positive) == Verdict::Proven ||
                         work.query(term, Property::Negative) == Verdict::Proven))
                        return verdict(false, ConvergenceMethod::Raabe, work);
                }
                // Ratio one implies root one. Absolute divergence alone
                // cannot settle an alternating series.
                if (split.odd) throw Unsupported{};
                return comparison_test(term, index, work);
            }
        }
    }
    if (!root_first)
        if (auto result = root_test()) return *result;
    if (!split.odd && log_exp(term, index, work)) {
        const auto limit = work.tail_limit(term, index);
        if (limit && work.query(*limit, Property::Nonzero) == Verdict::Proven)
            return verdict(false, ConvergenceMethod::Term, work);
        return comparison_test(term, index, work);
    }
    throw Unsupported{};
}
} // namespace

Outcome<std::optional<SeriesRadius>> convergence_radius(
    const std::vector<Expression> &coefficients, Expression variable, Context &context) {
    return recognized<SeriesRadius>([&] {
        Work work(context);
        work.variable(variable);
        if (coefficients.empty())
            throw Failure{ErrorCode::InvalidArgument, "polynomial coefficient list cannot be empty"};
        work.coefficients(coefficients);
        for (const auto &coefficient : coefficients) {
            if (work.depends(coefficient, variable))
                throw Failure{ErrorCode::InvalidArgument, "coefficient depends on the series variable"};
            work.require(coefficient, Property::Finite);
        }
        return radius(work.infinite(), work);
    });
}

Outcome<std::optional<SeriesRadius>> convergence_radius(
    Expression coefficient, Expression index, Context &context) {
    return recognized<SeriesRadius>([&] {
        Work work(context);
        work.variable(index);
        work.input(coefficient);
        detail::AssumptionScope binding(context, index, BindingDomain::Integer);
        const std::vector<Condition> tail{{index, Property::Positive, true}};
        detail::AssumptionScope positive(context, tail);
        if (auto item = geometric(coefficient, index, work)) {
            work.require(item->coefficient, Property::Finite);
            work.require(item->base, Property::Finite);
            if (work.is_zero(item->coefficient) || work.is_zero(item->base)) return radius(work.infinite(), work);
            work.require(item->coefficient, Property::Nonzero);
            work.require(item->base, Property::Nonzero);
            return radius(work.arithmetic(Kind::Divide, work.one, work.absolute(item->base)), work);
        }
        if (coefficient.kind() == Kind::Power && work.same(take(coefficient.child(0)), index) &&
            !work.depends(take(coefficient.child(1)), index)) {
            work.require(take(coefficient.child(1)), Property::Finite);
            return radius(work.one, work);
        }
        if (auto item = monomial(coefficient, index, work)) {
            work.require(item->coefficient, Property::Finite);
            if (work.is_zero(item->coefficient)) return radius(work.infinite(), work);
            work.require(item->coefficient, Property::Nonzero);
            return radius(work.one, work);
        }
        auto weighted = geometric(coefficient, index, work, true);
        const auto &factor = weighted ? weighted->coefficient : coefficient;
        if (weighted) work.require(weighted->base, Property::Finite);
        auto growth = work.one;
        if (auto item = power_log(factor, index, work)) {
            work.require(item->power, Property::Finite);
            work.require(item->log_power, Property::Finite);
            work.require(item->coefficient, Property::Finite);
            if (work.is_zero(item->coefficient)) return radius(work.infinite(), work);
            work.require(item->coefficient, Property::Nonzero);
        } else if (!exponential_prefix(factor, index, work)) {
            const auto limit = root_limit(factor, index, work);
            if (!limit) throw Unsupported{};
            growth = *limit;
        }
        if (work.is_zero(growth) || (weighted && work.is_zero(weighted->base)))
            return radius(work.infinite(), work);
        if (weighted) work.require(weighted->base, Property::Nonzero);
        if (const auto p = growth.number_properties(); p && !p->finite) return radius(work.zero, work);
        work.require(growth, Property::Positive);
        if (weighted) growth = work.coefficient_product(Kind::Multiply, growth, work.absolute(weighted->base));
        return radius(work.arithmetic(Kind::Divide, work.one, growth), work);
    });
}

Outcome<std::optional<ConvergenceInterval>> convergence_interval(
    Expression term, Expression index, Expression parameter, Context &context) {
    return recognized<ConvergenceInterval>([&] {
        Work work(context);
        work.input(term);
        work.variable(index);
        work.variable(parameter);
        if (work.same(index, parameter))
            throw Failure{ErrorCode::InvalidArgument, "series parameter must differ from its index"};
        detail::AssumptionScope binding(context, index, BindingDomain::Integer);
        detail::AssumptionScope real(context, parameter, BindingDomain::Real);
        const std::vector<Condition> tail{{index, Property::Positive, true}};
        detail::AssumptionScope positive(context, tail);
        auto geometric = series_detail::geometric(term, index, work, true);
        auto item = power_log(geometric ? geometric->coefficient : term, index, work);
        if (!item || work.depends(item->coefficient, parameter)) throw Unsupported{};
        work.require(item->coefficient, Property::Finite);
        if (work.is_zero(item->coefficient)) throw Unsupported{};
        work.require(item->coefficient, Property::Nonzero);
        const auto affine = [&](const Expression &expression) {
            auto p = take(algebra::coefficients(expression, parameter, algebra::CoefficientDomain::Rational, context));
            if (!p || !p->conditions.empty() || p->coefficients.size() != 2) throw Unsupported{};
            return std::move(p->coefficients);
        };
        const auto minus_one = work.negative(work.one);
        const auto finish = [&](Expression interval, Expression absolute) {
            work.output(interval);
            work.output(absolute);
            work.finish();
            return ConvergenceInterval{std::move(interval), std::move(absolute), std::move(work.conditions)};
        };
        const auto numeric = [](const Expression &value) {
            return value.number_properties() && value.number_properties()->finite;
        };
        if (geometric) {
            if (!numeric(item->power) || !numeric(item->log_power)) throw Unsupported{};
            const auto a = affine(geometric->base);
            auto left = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract, minus_one, a[0]), a[1]);
            auto right = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract, work.one, a[0]), a[1]);
            const bool absolute = below(*item, minus_one, work);
            bool l = below(*item, work.zero, work), r = absolute;
            if (work.compare(a[1], work.zero) < 0) {
                std::swap(left, right);
                std::swap(l, r);
            }
            return finish(take(sets::interval(left, right, l, r, context)),
                take(sets::interval(left, right, absolute, absolute, context)));
        }
        // Integral test: n^a log(n)^b is summable iff (a,b) < (-1,-1)
        // in lexicographic order.
        const bool log = work.same(item->power, minus_one);
        if (!log && !numeric(item->log_power)) throw Unsupported{};
        const auto a = affine(log ? item->log_power : item->power);
        auto edge = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract, minus_one, a[0]), a[1]);
        const bool closed = !log && work.compare(item->log_power, minus_one) < 0;
        auto interval = work.compare(a[1], work.zero) < 0 ?
            take(sets::interval(edge, work.infinite(), closed, false, context)) :
            take(sets::interval(work.infinite(false), edge, false, closed, context));
        return finish(interval, interval);
    });
}

namespace {
// c_k = B_(2k)/(2k)! from x F' = F - F^2 + x^2/4, F = (x/2)coth(x/2).
Coefficients bernoulli_weights(std::size_t order, Work &work) {
    if (order >= work.execution.limits().max_expansion_terms)
        throw Failure{ErrorCode::ResourceLimit, "Euler-Maclaurin order exceeds term limit"};
    work.storage(order + 1);
    Coefficients c;
    c.reserve(order + 1);
    c.push_back(take(rational(work.one, take(integer(12, work.context())), work.context())));
    for (std::size_t k = 2; k <= order + 1; ++k) {
        auto sum = work.zero;
        for (std::size_t j = 1; j < k; ++j) {
            work.step();
            sum = work.arithmetic(Kind::Subtract, sum, work.arithmetic(Kind::Multiply, c[j - 1], c[k - j - 1]));
        }
        const auto divisor = take(integer(static_cast<std::int64_t>(2 * k + 1), work.context()));
        c.push_back(work.arithmetic(Kind::Divide, sum, divisor));
    }
    return c;
}

// For a Laplace transform of a positive measure, expand 1/(1-exp(-t))
// under the integral. The partial fractions of coth(t/2) bound the error
// by the first omitted term for all t > 0. Combine bounds before cancellation.
std::pair<Expression, Expression> estimate_tail(const Expression &term, const Expression &index,
    const Expression &first, const Coefficients &weights, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    const auto kind = term.kind();
    if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::NaryAdd) {
        auto sum = work.zero, bound = work.zero;
        for (std::size_t i = 0; i < term.child_count(); ++i) {
            auto [part, error] = estimate_tail(take(term.child(i)), index, first, weights, work);
            sum = work.arithmetic(i && kind == Kind::Subtract ? Kind::Subtract : Kind::Add, sum, part);
            bound = work.arithmetic(Kind::Add, bound, error);
        }
        return {sum, bound};
    }
    if (kind == Kind::Negate) {
        auto [sum, bound] = estimate_tail(take(term.child(0)), index, first, weights, work);
        return {work.negative(sum), bound};
    }
    if (work.is_zero(term)) return {work.zero, work.zero};
    auto body = term, scale = work.one;
    bool reciprocal = false;
    if (kind == Kind::Multiply || kind == Kind::Divide) {
        auto left = take(term.child(0)), right = take(term.child(1));
        if (kind == Kind::Multiply && !work.depends(left, index)) std::swap(left, right);
        if (!work.depends(right, index)) {
            work.require(right, Property::Finite);
            if (kind == Kind::Divide) work.require(right, Property::Nonzero);
            auto [sum, bound] = estimate_tail(left, index, first, weights, work);
            return {work.arithmetic(kind, sum, right), work.arithmetic(kind, bound, work.absolute(right))};
        }
        if (kind != Kind::Divide || work.depends(left, index)) throw Unsupported{};
        work.require(left, Property::Finite);
        scale = left;
        body = right;
        reciprocal = true;
    }
    const auto affine = [&](const Expression &value) {
        auto p = take(algebra::coefficients(value, index, algebra::CoefficientDomain::Symbolic, work.context()));
        if (!p || !p->conditions.empty() || p->coefficients.size() != 2) throw Unsupported{};
        return std::move(p->coefficients);
    };
    auto endpoint = work.zero, integral = work.zero, rate = work.zero, increment = work.zero;
    if (body.function() == Function::Exp ||
        (body.kind() == Kind::Power && !work.depends(take(body.child(0)), index))) {
        const bool exp = body.function() == Function::Exp;
        const auto a = affine(take(body.child(exp ? 0 : 1)));
        auto slope = a[1];
        if (!exp) {
            const auto base = take(body.child(0));
            work.require(base, Property::Finite);
            work.require(base, Property::Positive);
            slope = work.arithmetic(Kind::Multiply, slope, take(apply(Function::Ln, base, work.context())));
        }
        rate = reciprocal ? slope : work.negative(slope);
        work.require(rate, Property::Finite);
        work.require(rate, Property::Positive);
        auto value = work.normal(take(substitute(body, take(rule(index, first, work.context())), work.context())));
        work.require(value, Property::Finite);
        endpoint = work.coefficient_product(reciprocal ? Kind::Divide : Kind::Multiply, scale, value);
        integral = work.arithmetic(Kind::Divide, endpoint, rate);
    } else {
        if (body.kind() != Kind::Power || work.depends(take(body.child(1)), index)) throw Unsupported{};
        auto p = take(body.child(1));
        if (!reciprocal) p = work.negative(p);
        work.require(p, Property::Finite);
        auto excess = work.arithmetic(Kind::Subtract, p, work.one);
        if (work.query(excess, Property::Positive) == Verdict::Disproven) throw Unsupported{};
        work.require(excess, Property::Positive);
        const auto a = affine(take(body.child(0)));
        work.require(a[1], Property::Finite);
        work.require(a[1], Property::Positive);
        auto base = work.arithmetic(Kind::Add, a[0], work.arithmetic(Kind::Multiply, a[1], first));
        work.require(base, Property::Finite);
        work.require(base, Property::Positive);
        increment = work.arithmetic(Kind::Divide, a[1], base);
        rate = work.arithmetic(Kind::Multiply, p, increment);
        endpoint = work.arithmetic(Kind::Divide, scale, work.arithmetic(Kind::Power, base, p));
        integral = work.arithmetic(Kind::Divide, endpoint, work.arithmetic(Kind::Multiply, excess, increment));
    }
    auto sum = work.arithmetic(Kind::Add, integral,
        work.arithmetic(Kind::Divide, endpoint, take(integer(2, work.context()))));
    auto derivative = work.arithmetic(Kind::Multiply, endpoint, rate);
    for (std::size_t k = 0; k + 1 < weights.size(); ++k) {
        work.step();
        sum = work.arithmetic(Kind::Add, sum, work.arithmetic(Kind::Multiply, weights[k], derivative));
        for (int i = 0; i < 2; ++i) {
            rate = work.arithmetic(Kind::Add, rate, increment);
            derivative = work.arithmetic(Kind::Multiply, derivative, rate);
        }
    }
    return {sum, work.absolute(work.arithmetic(Kind::Multiply, weights.back(), derivative))};
}
} // namespace

Outcome<std::optional<TailEstimate>> euler_maclaurin(
    Expression term, Expression index, Expression first, std::size_t order, Context &context) {
    return recognized<TailEstimate>([&] {
        Work work(context);
        work.variable(index);
        work.input(term);
        work.input(first);
        if (work.depends(first, index))
            throw Failure{ErrorCode::InvalidArgument, "tail endpoint depends on the series index"};
        if (term.precision() || first.precision()) throw Unsupported{};
        work.require(first, Property::Integer);
        detail::AssumptionScope binding(context, index, BindingDomain::Real);
        auto [value, error] = estimate_tail(term, index, first, bernoulli_weights(order, work), work);
        work.output(value);
        work.output(error);
        work.finish();
        return TailEstimate{std::move(value), std::move(error), std::move(work.conditions)};
    });
}

Outcome<std::optional<SeriesConvergence>> convergence_test(
    Expression term, Expression index, Context &context) {
    return recognized<SeriesConvergence>([&] {
        Work work(context);
        work.variable(index);
        work.input(term);
        detail::AssumptionScope binding(context, index, BindingDomain::Integer);
        const std::vector<Condition> tail{{index, Property::Positive, true}};
        detail::AssumptionScope positive(context, tail);
        return analyze(term, index, work);
    });
}

} // namespace lmcas::analysis
