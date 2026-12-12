#include "transform_internal.hpp"

namespace lmcas::analysis {
namespace {
using namespace transform_detail;

Transform convolution(const Expression &left, const Expression &right,
    const Expression &variable, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (work.is(left, 0) || work.is(right, 0)) return {work.zero, {}, {}};
    if (left.kind() == Kind::Add || left.kind() == Kind::Subtract) {
        try {
            auto result = convolution(take(left.child(0)), right, variable, work);
            work.merge(result, convolution(take(left.child(1)), right, variable, work), left.kind());
            return result;
        } catch (const Divergent &) {
            throw Unsupported{};
        }
    }
    if (right.kind() == Kind::Add || right.kind() == Kind::Subtract) {
        try {
            auto result = convolution(left, take(right.child(0)), variable, work);
            work.merge(result, convolution(left, take(right.child(1)), variable, work), right.kind());
            return result;
        } catch (const Divergent &) {
            throw Unsupported{};
        }
    }
    const auto first = work.split(left, variable);
    const auto second = work.split(right, variable);
    if ((!work.is(first.first, 1) || first.first.precision() != 0) && work.depends(first.second, variable)) {
        auto result = [&] {
            try { return convolution(first.second, right, variable, work); }
            catch (const Divergent &) {
                if (take(semantics::query(first.first, Property::Nonzero, work.context())).verdict() != Verdict::Proven)
                    throw Unsupported{};
                throw;
            }
        }();
        work.premise(result.conditions, first.first, Property::Finite);
        result.value = work.binary(Kind::Multiply, first.first, result.value);
        return result;
    }
    if ((!work.is(second.first, 1) || second.first.precision() != 0) && work.depends(second.second, variable)) {
        auto result = [&] {
            try { return convolution(left, second.second, variable, work); }
            catch (const Divergent &) {
                if (take(semantics::query(second.first, Property::Nonzero, work.context())).verdict() != Verdict::Proven)
                    throw Unsupported{};
                throw;
            }
        }();
        work.premise(result.conditions, second.first, Property::Finite);
        result.value = work.binary(Kind::Multiply, second.first, result.value);
        return result;
    }
    const auto a = work.gaussian(first.second, variable);
    const auto b = work.gaussian(second.second, variable);
    if (!a || !b) throw Unsupported{};
    Transform result{work.one, {}, {}};
    if (take(semantics::query(*a, Property::Real, work.context())).verdict() != Verdict::Proven ||
        take(semantics::query(*b, Property::Real, work.context())).verdict() != Verdict::Proven)
        throw Unsupported{};
    const auto sum = work.binary(Kind::Add, *a, *b);
    work.positive_rate(result, sum);
    const auto rate = work.binary(Kind::Divide, work.binary(Kind::Multiply, *a, *b), sum);
    const auto scale = work.function(Function::Sqrt, work.binary(Kind::Divide, work.pi(), sum));
    const auto square = work.binary(Kind::Power, variable, work.number(2));
    result.value = work.binary(Kind::Multiply, scale,
        work.function(Function::Exp, work.negative(work.binary(Kind::Multiply, rate, square))));
    work.premise(result.region, variable, Property::Real, true);
    return result;
}
}
Outcome<std::optional<Transform>> convolve(Expression left, Expression right,
    Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<Transform>([&] {
        transform_detail::Work work(context);
        work.variable(variable);
        work.input(left, variable);
        work.input(right, variable);
        try { return work.finish(convolution(left, right, variable, work)); }
        catch (const transform_detail::Divergent &) {
            throw Failure{ErrorCode::Domain, "convolution integral diverges"};
        }
    });
}
} // namespace lmcas::analysis
