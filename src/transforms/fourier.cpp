#include "internal.hpp"

namespace lmcas::analysis::transform_detail {
namespace {
Transform gaussian_image(const Expression &rate, const Expression &variable, Work &work, bool inverse) {
    Transform result{work.one, {}, {}};
    work.positive_rate(result, rate);
    const auto four_rate = work.binary(Kind::Multiply, work.number(4), rate);
    const auto square = work.binary(Kind::Power, variable, work.number(2));
    const auto exponential = work.function(Function::Exp,
        work.negative(work.binary(Kind::Divide, square, four_rate)));
    const auto scale = inverse ? work.binary(Kind::Divide, work.one,
        work.function(Function::Sqrt, work.binary(Kind::Multiply, four_rate, work.pi()))) :
        work.function(Function::Sqrt, work.binary(Kind::Divide, work.pi(), rate));
    result.value = work.binary(Kind::Multiply, scale, exponential);
    work.premise(result.region, variable, Property::Real, true);
    return result;
}
void constant_integral(const Expression &value, Work &work) {
    const auto finite = take(semantics::query(value, Property::Finite, work.context()));
    if (finite.verdict() == Verdict::Disproven)
        throw Failure{ErrorCode::Domain, "Fourier integrand is not finite"};
    if (take(semantics::query(value, Property::Nonzero, work.context())).verdict() == Verdict::Proven)
        throw Divergent{};
    throw Unsupported{};
}
std::optional<Expression> cauchy_rate(const Expression &value, const Expression &variable, Work &work) {
    Expression denominator = value;
    if (value.kind() == Kind::Divide && work.is(take(value.child(0)), 1)) {
        denominator = take(value.child(1));
    } else if (value.kind() == Kind::Power && work.is(take(value.child(1)), -1)) {
        denominator = take(value.child(0));
    } else {
        return std::nullopt;
    }
    if (denominator.kind() != Kind::Add) return std::nullopt;
    for (std::size_t i = 0; i < 2; ++i) {
        const auto term = take(denominator.child(i));
        const auto degree = work.degree(term, variable);
        const auto constant = take(denominator.child(1 - i));
        if (degree && work.is(*degree, 2) && !work.depends(constant, variable)) {
            if (take(semantics::query(constant, Property::Real, work.context())).verdict() != Verdict::Proven)
                return std::nullopt;
            // A negative constant has real-axis poles, not an ordinary L1 transform.
            const auto positive = take(semantics::query(constant, Property::Positive, work.context()));
            if (positive.verdict() == Verdict::Disproven)
                throw Divergent{};
            if (positive.verdict() != Verdict::Proven) return std::nullopt;
            return work.function(Function::Sqrt, constant);
        }
    }
    return std::nullopt;
}
}

Transform fourier_core(const Expression &value, const Expression &variable,
    const Expression &spectral, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (auto result = linearity(value, variable, spectral, work, fourier_core)) return std::move(*result);
    if (!work.depends(value, variable)) constant_integral(value, work);
    if (value.kind() == Kind::Piecewise) return compact_transform(value, variable, spectral, work, true);
    if (const auto rate = work.gaussian(value, variable)) return gaussian_image(*rate, spectral, work, false);
    if (const auto rate = work.decay(value, variable)) {
        Transform result{work.one, {}, {}};
        work.positive_rate(result, *rate);
        result.value = work.binary(Kind::Divide, work.binary(Kind::Multiply, work.number(2), *rate),
            work.binary(Kind::Add, work.binary(Kind::Power, *rate, work.number(2)),
                work.binary(Kind::Power, spectral, work.number(2))));
        work.premise(result.region, spectral, Property::Real, true);
        return result;
    }
    if (value.function() == Function::Exp) {
        if (const auto rate = work.linear(take(value.child(0)), variable)) {
            if (take(semantics::query(*rate, Property::Real, work.context())).verdict() == Verdict::Proven)
                throw Divergent{};
        }
    }
    throw Unsupported{};
}
Transform inverse_fourier_core(const Expression &value, const Expression &spectral,
    const Expression &variable, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (auto result = linearity(value, spectral, variable, work, inverse_fourier_core)) return std::move(*result);
    if (!work.depends(value, spectral)) constant_integral(value, work);
    if (const auto rate = work.gaussian(value, spectral)) return gaussian_image(*rate, variable, work, true);
    if (const auto rate = cauchy_rate(value, spectral, work)) {
        Transform result{work.one, {}, {}};
        work.positive_rate(result, *rate);
        result.value = work.binary(Kind::Divide, work.function(Function::Exp,
            work.negative(work.binary(Kind::Multiply, *rate, work.function(Function::Abs, variable)))),
            work.binary(Kind::Multiply, work.number(2), *rate));
        work.premise(result.region, variable, Property::Real, true);
        return result;
    }
    throw Unsupported{};
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> fourier(Expression value, Expression variable,
    Expression spectral, Context &context) {
    return transform_detail::run(std::move(value), std::move(variable), std::move(spectral),
        context, transform_detail::fourier_core);
}
Outcome<std::optional<Transform>> inverse_fourier(Expression value, Expression spectral,
    Expression variable, Context &context) {
    return transform_detail::run(std::move(value), std::move(spectral), std::move(variable),
        context, transform_detail::inverse_fourier_core);
}
} // namespace lmcas::analysis
