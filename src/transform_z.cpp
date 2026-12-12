#include "transform_internal.hpp"

namespace lmcas::analysis::transform_detail {
namespace {
std::optional<Expression> exponential_sequence(const Expression &value, const Expression &index, Work &work) {
    if (value.kind() != Kind::Power ||
        !take(detail::structural_equal(take(value.child(1)), index, work.execution))) return std::nullopt;
    const auto base = take(value.child(0));
    return work.depends(base, index) ? std::nullopt : std::optional<Expression>(base);
}
}
Transform z_core(const Expression &value, const Expression &index, const Expression &spectral, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    take(work.execution.step());
    if (auto result = linearity(value, index, spectral, work, z_core)) return std::move(*result);
    if (!work.depends(value, index)) {
        Transform result{work.binary(Kind::Multiply, value, work.binary(Kind::Divide, spectral,
            work.binary(Kind::Subtract, spectral, work.one))), {}, {}};
        work.premise(result.conditions, value, Property::Finite);
        work.z_region(result, spectral, work.one);
        return result;
    }
    if (const auto degree = work.degree(value, index)) {
        if (work.is(*degree, 0))
            throw Failure{ErrorCode::Domain, "zeroth sequence power is undefined at index zero"};
        const auto difference = work.binary(Kind::Subtract, spectral, work.one);
        Expression numerator = spectral;
        if (work.is(*degree, 2)) {
            numerator = work.binary(Kind::Multiply, spectral, work.binary(Kind::Add, spectral, work.one));
        } else if (work.is(*degree, 3)) {
            const auto square = work.binary(Kind::Power, spectral, work.number(2));
            numerator = work.binary(Kind::Multiply, spectral, work.binary(Kind::Add,
                work.binary(Kind::Add, square, work.binary(Kind::Multiply, work.number(4), spectral)), work.one));
        } else if (!work.is(*degree, 1)) {
            throw Unsupported{};
        }
        Transform result{work.binary(Kind::Divide, numerator,
            work.binary(Kind::Power, difference, work.binary(Kind::Add, *degree, work.one))), {}, {}};
        work.z_region(result, spectral, work.one);
        return result;
    }
    auto base = exponential_sequence(value, index, work);
    bool weighted = false;
    if (!base && value.kind() == Kind::Multiply) {
        for (std::size_t i = 0; i < 2; ++i) {
            if (take(detail::structural_equal(take(value.child(i)), index, work.execution))) {
                base = exponential_sequence(take(value.child(1 - i)), index, work);
                weighted = base.has_value();
                if (base) break;
            }
        }
    }
    if (base) {
        Transform result{work.one, {}, {}};
        work.premise(result.conditions, *base, Property::Finite);
        // The first term contains a^0, even in n*a^n. Do not erase 0^0.
        work.premise(result.conditions, *base, Property::Nonzero);
        const auto difference = work.binary(Kind::Subtract, spectral, *base);
        result.value = weighted ? work.binary(Kind::Divide,
            work.binary(Kind::Multiply, *base, spectral), work.binary(Kind::Power, difference, work.number(2))) :
            work.binary(Kind::Divide, spectral, difference);
        work.z_region(result, spectral, *base);
        return result;
    }
    if (value.function() == Function::Sin || value.function() == Function::Cos) {
        const auto frequency = work.linear(take(value.child(0)), index);
        if (!frequency) throw Unsupported{};
        const auto cosine = work.function(Function::Cos, *frequency);
        const auto denominator = work.binary(Kind::Add, work.binary(Kind::Subtract,
            work.binary(Kind::Power, spectral, work.number(2)),
            work.binary(Kind::Multiply, work.binary(Kind::Multiply, work.number(2), spectral), cosine)), work.one);
        const auto factor = value.function() == Function::Sin ? work.function(Function::Sin, *frequency) :
            work.binary(Kind::Subtract, spectral, cosine);
        Transform result{work.binary(Kind::Divide, work.binary(Kind::Multiply, spectral, factor), denominator), {}, {}};
        work.premise(result.conditions, *frequency, Property::Finite);
        const auto growth = work.real_bound(*frequency, false);
        work.z_region(result, spectral, work.is(growth, 0) ? work.one : work.function(Function::Exp, growth));
        return result;
    }
    throw Unsupported{};
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> z_transform(Expression value, Expression index,
    Expression spectral, Context &context) {
    return transform_detail::run(std::move(value), std::move(index), std::move(spectral),
        context, transform_detail::z_core, true);
}
} // namespace lmcas::analysis
