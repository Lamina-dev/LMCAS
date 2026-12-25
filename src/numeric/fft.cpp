#include <lmcas/fft.hpp>

#include "core/expression_internal.hpp"

#include <lmmc/numeric_fft.h>

namespace lmcas::fft {
namespace {
using detail::Execution;
using detail::NumberNumericAccess;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}
struct DeleteArray {
    void operator()(lmmc_numeric_array_t *value) const noexcept { lmmc_numeric_array_delete(value); }
};
using Array = std::unique_ptr<lmmc_numeric_array_t, DeleteArray>;

Expression execute(Expression input, Direction direction, Algorithm algorithm,
    std::int64_t precision, bool padding, Context &context) {
    Execution execution(context);
    detail::NumericCall call(precision, execution);
    take(detail::measure(input, execution));
    if (input.kind() != ExpressionKind::Vector || !input.child_count())
        throw Failure{ErrorCode::InvalidArgument, "FFT requires a nonempty Vector"};
    if ((direction != Direction::Forward && direction != Direction::Inverse) ||
        (algorithm != Algorithm::Auto && algorithm != Algorithm::Radix4))
        throw Failure{ErrorCode::InvalidArgument, "invalid FFT direction or algorithm"};
    const auto count = input.child_count();
    if (count > (SIZE_MAX - 1) / 3)
        throw Failure{ErrorCode::ResourceLimit, "FFT result size overflow"};
    take(execution.nodes(3 * count + 1));
    // Bluestein's workspace is below 4*n. This covers its guard precision too.
    std::int64_t guard = 20;
    for (auto n = count; n; n /= 10) guard += 2;
    if (precision > LMMC_DECIMAL_MAX_PRECISION - guard)
        throw Failure{ErrorCode::ResourceLimit, "FFT precision exceeds Decimal range"};
    const auto work_precision = precision + guard;
    auto policy = execution.policy();
    policy.precision = work_precision;
    policy.emax = LMMC_DECIMAL_MAX_EMAX;
    policy.emin = LMMC_DECIMAL_MIN_EMIN;
    policy.rounding = Rounding::HalfEven;
    policy.clamp = false;
    Execution lowering(context, policy);
    std::vector<NumberNumericAccess::Decimal> owned;
    std::vector<const lmmc_decimal_t *> real, imaginary;
    owned.reserve(2 * count);
    real.reserve(count);
    imaginary.reserve(count);
    const auto zero = take(detail::Number::integer(0, lowering));
    auto zero_storage = take(NumberNumericAccess::materialize(zero, work_precision, lowering));
    for (std::size_t i = 0; i < count; ++i) {
        take(execution.step());
        auto entry = take(input.child(i));
        auto parts = take(detail::numeric_parts(entry, lowering));
        if (!parts.real) {
            entry = take(detail::round_result(std::move(entry), work_precision, lowering));
            parts = take(detail::numeric_parts(entry, lowering));
        }
        if (!parts.real || !parts.real->is_finite() || (parts.imaginary && !parts.imaginary->is_finite()))
            throw Failure{ErrorCode::Domain, "FFT entries must be finite numeric scalars"};
        owned.push_back(take(NumberNumericAccess::materialize(*parts.real, work_precision, lowering)));
        real.push_back(owned.back().get());
        if (parts.imaginary) {
            owned.push_back(take(NumberNumericAccess::materialize(*parts.imaginary, work_precision, lowering)));
            imaginary.push_back(owned.back().get());
        } else imaginary.push_back(zero_storage.get());
    }
    const auto result = padding ?
        lmmc_numeric_fft_radix4_pad_q(real.data(), imaginary.data(), count, &call.context) :
        lmmc_numeric_fft_q(real.data(), imaginary.data(), count,
            direction == Direction::Forward ? LMMC_NUMERIC_FFT_FORWARD : LMMC_NUMERIC_FFT_INVERSE,
            algorithm == Algorithm::Auto ? LMMC_NUMERIC_FFT_AUTO : LMMC_NUMERIC_FFT_RADIX4, &call.context);
    Array array(result.array);
    call.check(result.code, result.status);
    const auto size = lmmc_numeric_array_size(array.get());
    if (!array || !size || size % 2)
        throw Failure{ErrorCode::InternalInvariant, "invalid FFT result array"};
    if (size / 2 > (SIZE_MAX - 1) / 3)
        throw Failure{ErrorCode::ResourceLimit, "FFT result size overflow"};
    take(execution.nodes(3 * (size / 2) + 1));
    std::vector<Expression> output;
    output.reserve(size / 2);
    for (std::size_t i = 0; i < size; i += 2) {
        auto re = take(NumberNumericAccess::import(lmmc_numeric_array_get(array.get(), i), precision, execution));
        auto im = take(NumberNumericAccess::import(lmmc_numeric_array_get(array.get(), i + 1), precision, execution));
        output.push_back(take(detail::make_complex(std::array<detail::Number, 2>{std::move(re), std::move(im)}, execution)));
    }
    return take(detail::checked_compound(ExpressionKind::Vector, detail::Children(std::move(output)),
        size / 2, 1, 0, execution));
}
} // namespace

Outcome<Expression> transform(Expression input, Direction direction, std::int64_t precision,
    Context &context, Algorithm algorithm) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try { return execute(std::move(input), direction, algorithm, precision, false, context); }
        catch (const Failure &error) { return error; }
    });
}
Outcome<Expression> pad_radix4(Expression input, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try { return execute(std::move(input), Direction::Forward, Algorithm::Auto, precision, true, context); }
        catch (const Failure &error) { return error; }
    });
}
Outcome<std::size_t> next_radix4_size(std::size_t size, Context &context) {
    return detail::guarded([&]() -> Outcome<std::size_t> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            const auto result = lmmc_numeric_fft_radix4_next_size_q(size, &call.context);
            call.check(result.code, result.status);
            return result.size;
        } catch (const Failure &error) { return error; }
    });
}

} // namespace lmcas::fft
