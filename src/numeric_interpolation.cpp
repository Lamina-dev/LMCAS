#include <lmcas/interpolation.hpp>

#include "expression_internal.hpp"
#include <lmmc/numeric_interpolation.h>

namespace lmcas::interpolation {
namespace {
using detail::Execution;
using detail::NumberNumericAccess;

template<class T> T take(Outcome<T> value) {
    if (!value) throw value.error();
    return std::move(value).value();
}
void take(Outcome<void> value) { if (!value) throw value.error(); }

NumericalPolicy working_policy(std::int64_t precision, std::size_t count, Execution &execution) {
    std::int64_t extra = 16;
    do { ++extra; count /= 10; } while (count);
    if (precision > LMMC_DECIMAL_MAX_PRECISION - extra)
        throw Failure{ErrorCode::ResourceLimit, "interpolation precision exceeds Decimal limits"};
    auto policy = execution.policy();
    policy.precision = precision + extra;
    policy.emax = LMMC_DECIMAL_MAX_EMAX;
    policy.emin = LMMC_DECIMAL_MIN_EMIN;
    policy.rounding = Rounding::HalfEven;
    policy.clamp = false;
    return policy;
}

NumberNumericAccess::Decimal lower(Expression value, std::int64_t precision, Execution &execution) {
    take(detail::measure(value, execution));
    if (!detail::number(value)) value = take(detail::evaluate_numeric(std::move(value), precision, execution));
    const auto *scalar = take(detail::numeric_real(value, execution));
    if (!scalar || !detail::number(*scalar) || !detail::number(*scalar)->is_finite())
        throw Failure{ErrorCode::InvalidArgument, "interpolation input must be a finite real numeric value"};
    return take(NumberNumericAccess::materialize(*detail::number(*scalar), precision, execution));
}

std::size_t vector_size(const Expression &value, Execution &execution) {
    take(detail::measure(value, execution));
    if (value.kind() != ExpressionKind::Vector)
        throw Failure{ErrorCode::InvalidArgument, "interpolation requires explicit vectors"};
    return value.child_count();
}

struct Input {
    std::vector<NumberNumericAccess::Decimal> owned;
    std::vector<const lmmc_decimal_t *> pointers;

    Input(const Expression &value, std::int64_t precision, Execution &execution) {
        const auto count = value.child_count();
        take(execution.nodes(count));
        owned.reserve(count); pointers.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            owned.push_back(lower(take(value.child(i)), precision, execution));
            pointers.push_back(owned.back().get());
        }
    }
    const lmmc_decimal_t *const *data() const noexcept { return pointers.data(); }
};

Expression imported(lmmc_numeric_array_result_t result, std::size_t count,
    std::int64_t precision, detail::NumericCall &call, Execution &execution) {
    std::unique_ptr<lmmc_numeric_array_t, decltype(&lmmc_numeric_array_delete)>
        storage(result.array, lmmc_numeric_array_delete);
    call.check(result.code, result.status);
    if (!storage || lmmc_numeric_array_size(storage.get()) != count)
        throw Failure{ErrorCode::InternalInvariant, "invalid interpolation output size"};
    if (count == std::numeric_limits<std::size_t>::max())
        throw Failure{ErrorCode::ResourceLimit, "interpolation output exceeds storage limits"};
    take(execution.nodes(count + 1));
    std::vector<Expression> output;
    output.reserve(count);
    for (std::size_t i = 0; i < count; ++i)
        output.push_back(take(detail::make_number(NumberNumericAccess::import(
            lmmc_numeric_array_get(storage.get(), i), precision, execution), execution)));
    return take(vector(std::move(output), execution.context()));
}

lmmc_numeric_interpolation_method_t method(Method value) {
    switch (value) {
    case Method::Linear: return LMMC_NUMERIC_INTERPOLATION_LINEAR;
    case Method::Lagrange: return LMMC_NUMERIC_INTERPOLATION_LAGRANGE;
    case Method::CubicSpline: return LMMC_NUMERIC_INTERPOLATION_CUBIC_SPLINE;
    case Method::PCHIP: return LMMC_NUMERIC_INTERPOLATION_PCHIP;
    case Method::Akima: return LMMC_NUMERIC_INTERPOLATION_AKIMA;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown interpolation method"};
}
lmmc_numeric_spline_boundary_t boundary(Boundary value) {
    switch (value) {
    case Boundary::Natural: return LMMC_NUMERIC_SPLINE_NATURAL;
    case Boundary::Clamped: return LMMC_NUMERIC_SPLINE_CLAMPED;
    case Boundary::NotAKnot: return LMMC_NUMERIC_SPLINE_NOT_A_KNOT;
    case Boundary::Periodic: return LMMC_NUMERIC_SPLINE_PERIODIC;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown spline boundary"};
}
} // namespace

Outcome<Expression> evaluate(const Problem &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto selected = method(request.method);
            const auto count = vector_size(request.x, execution);
            if (vector_size(request.y, execution) != count)
                return Failure{ErrorCode::InvalidArgument, "interpolation sample counts differ"};
            const auto queries = vector_size(request.queries, execution);
            const auto policy = working_policy(precision, count, execution);
            Execution lowering(context, policy);
            const auto work = policy.precision;
            Input x(request.x, work, lowering), y(request.y, work, lowering), q(request.queries, work, lowering);
            lmmc_numeric_interpolation_request_t input{};
            input.method = selected;
            input.x = x.data(); input.y = y.data(); input.count = count;
            input.queries = q.data(); input.query_count = queries;
            std::array<NumberNumericAccess::Decimal, 4> controls;
            auto control = [&](const std::optional<Expression> &value, std::size_t i) {
                if (!value) throw Failure{ErrorCode::InvalidArgument, "missing interpolation control"};
                controls[i] = lower(*value, work, lowering);
                return controls[i].get();
            };
            if (selected == LMMC_NUMERIC_INTERPOLATION_CUBIC_SPLINE) {
                input.controls.boundary = boundary(request.controls.boundary);
                if (input.controls.boundary == LMMC_NUMERIC_SPLINE_CLAMPED) {
                    input.controls.derivative_left = control(request.controls.derivative_left, 0);
                    input.controls.derivative_right = control(request.controls.derivative_right, 1);
                } else if (input.controls.boundary == LMMC_NUMERIC_SPLINE_PERIODIC)
                    input.controls.periodic_tolerance = control(request.controls.periodic_tolerance, 2);
            } else if (selected == LMMC_NUMERIC_INTERPOLATION_AKIMA)
                input.controls.akima_tolerance = control(request.controls.akima_tolerance, 3);
            return imported(lmmc_numeric_interpolate_q(&input, &call.context), queries, precision, call, execution);
        } catch (const Failure &error) { return error; }
    });
}

Outcome<Expression> evaluate_grid(const GridProblem &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            lmmc_numeric_grid_interpolation_method_t selected;
            switch (request.method) {
            case GridMethod::Bilinear: selected = LMMC_NUMERIC_INTERPOLATION_BILINEAR; break;
            case GridMethod::Bicubic: selected = LMMC_NUMERIC_INTERPOLATION_BICUBIC; break;
            default: return Failure{ErrorCode::InvalidArgument, "unknown grid interpolation method"};
            }
            const auto nx = vector_size(request.x, execution), ny = vector_size(request.y, execution);
            const auto count = vector_size(request.query_x, execution);
            if (vector_size(request.query_y, execution) != count)
                return Failure{ErrorCode::InvalidArgument, "grid query counts differ"};
            take(detail::measure(request.values, execution));
            const auto shape = request.values.shape();
            if (request.values.kind() != ExpressionKind::Matrix || !shape || shape->rows != nx || shape->cols != ny)
                return Failure{ErrorCode::InvalidArgument, "grid sample dimensions differ"};
            const auto policy = working_policy(precision, std::max(nx, ny), execution);
            Execution lowering(context, policy);
            const auto work = policy.precision;
            Input x(request.x, work, lowering), y(request.y, work, lowering), z(request.values, work, lowering),
                qx(request.query_x, work, lowering), qy(request.query_y, work, lowering);
            lmmc_numeric_grid_interpolation_request_t input{};
            input.method = selected;
            input.x = x.data(); input.nx = nx; input.y = y.data(); input.ny = ny;
            input.values = z.data(); input.value_count = z.pointers.size();
            input.query_x = qx.data(); input.query_y = qy.data(); input.query_count = count;
            return imported(lmmc_numeric_interpolate_grid_q(&input, &call.context), count, precision, call, execution);
        } catch (const Failure &error) { return error; }
    });
}
} // namespace lmcas::interpolation
