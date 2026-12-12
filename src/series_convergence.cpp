#include <lmcas/series.hpp>

#include "series_internal.hpp"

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
std::optional<Geometric> geometric(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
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
        auto result = geometric(take(value.child(0)), index, work);
        if (result) result->coefficient = work.negative(result->coefficient);
        return result;
    }
    if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide) return {};
    const auto a = take(value.child(0)), b = take(value.child(1));
    if (!work.depends(b, index)) {
        auto result = geometric(a, index, work);
        if (result) result->coefficient = work.coefficient_product(value.kind(), result->coefficient, b);
        return result;
    }
    if (value.precision() && value.kind() == Kind::Divide) return {};
    auto right = geometric(b, index, work);
    if (!right) return {};
    if (!work.depends(a, index) && value.kind() == Kind::Multiply) {
        right->coefficient = work.coefficient_product(Kind::Multiply, a, right->coefficient);
        return right;
    }
    if (value.precision()) return {};
    if (value.kind() == Kind::Divide && work.query(right->base, Property::Nonzero) != Verdict::Proven)
        return {};
    const auto left = work.depends(a, index) ? geometric(a, index, work) :
        std::optional<Geometric>(Geometric{a, work.one});
    if (!left) return {};
    return Geometric{work.coefficient_product(value.kind(), left->coefficient, right->coefficient),
        work.coefficient_product(value.kind(), left->base, right->base)};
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
    if (discrete_power(term, index, work)) throw Unsupported{};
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
    if (split.odd && log_exp(term, index, work)) {
        const auto limit = work.tail_limit(term, index);
        if (limit && work.is_zero(*limit)) return verdict(true, ConvergenceMethod::Leibniz, work);
        if (limit && work.query(*limit, Property::Nonzero) == Verdict::Proven)
            return verdict(false, ConvergenceMethod::Term, work);
    }

    // A ratio is a proof only when the term is nonzero on the declared tail.
    // Integer assumptions are local: (-1)^n is never treated as a real phase.
    if (!nonzero_tail(term, index, work)) throw Unsupported{};
    const auto next = take(substitute(term,
        take(rule(index, work.arithmetic(Kind::Add, index, work.one), work.context())), work.context()));
    const auto ratio = work.absolute(work.arithmetic(Kind::Divide, next, term));
    const auto limit = work.tail_limit(ratio, index);
    if (!limit) throw Unsupported{};
    if (const auto properties = limit->number_properties(); properties && !properties->finite)
        return verdict(false, ConvergenceMethod::Ratio, work);
    if (limit->number_properties()) {
        const int comparison = work.compare(*limit, work.one);
        if (!comparison) throw Unsupported{};
        return verdict(comparison < 0, ConvergenceMethod::Ratio, work);
    }
    const auto margin = work.arithmetic(Kind::Subtract, work.one, *limit);
    if (work.query(margin, Property::Positive) == Verdict::Proven)
        return verdict(true, ConvergenceMethod::Ratio, work);
    if (work.query(margin, Property::Nonnegative) == Verdict::Disproven)
        return verdict(false, ConvergenceMethod::Ratio, work);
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
        throw Unsupported{};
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
