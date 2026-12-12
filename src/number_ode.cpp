#include <lmcas/numeric_ode.hpp>

#include "expression_internal.hpp"

#include <lmmc/numeric_ode.h>

namespace lmcas::ode {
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

lmmc_numeric_ode_method_t method(Method value) {
    switch (value) {
    case Method::Euler: return LMMC_NUMERIC_ODE_EULER;
    case Method::RK4: return LMMC_NUMERIC_ODE_RK4;
    case Method::CashKarp: return LMMC_NUMERIC_ODE_CASH_KARP;
    case Method::ImplicitEuler: return LMMC_NUMERIC_ODE_IMPLICIT_EULER;
    case Method::Trapezoidal: return LMMC_NUMERIC_ODE_TRAPEZOIDAL;
    case Method::SDIRK4: return LMMC_NUMERIC_ODE_SDIRK4;
    case Method::GRK4T: return LMMC_NUMERIC_ODE_GRK4T;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown ODE method"};
}

Stop stop(lmmc_numeric_ode_stop_t value) {
    switch (value) {
    case LMMC_NUMERIC_ODE_COMPLETE: return Stop::Complete;
    case LMMC_NUMERIC_ODE_STEP_LIMIT: return Stop::StepLimit;
    case LMMC_NUMERIC_ODE_STEP_SIZE_LIMIT: return Stop::StepSizeLimit;
    case LMMC_NUMERIC_ODE_ROUNDOFF_LIMIT: return Stop::RoundoffLimit;
    case LMMC_NUMERIC_ODE_NEWTON_LIMIT: return Stop::NewtonLimit;
    case LMMC_NUMERIC_ODE_EXECUTION_FAILURE: break;
    }
    throw Failure{ErrorCode::InternalInvariant, "invalid ODE stop reason"};
}

Expression real(Expression value, std::int64_t precision, Execution &execution) {
    take(detail::measure(value, execution));
    if (!detail::number(value)) value = take(detail::evaluate_numeric(std::move(value), precision, execution));
    const auto *scalar = take(detail::numeric_real(value, execution));
    if (!scalar || !detail::number(*scalar) || !detail::number(*scalar)->is_finite())
        throw Failure{ErrorCode::Domain, "ODE input must be a finite real numeric value"};
    return *scalar;
}

Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}

struct Callbacks {
    const IVP &request;
    std::int64_t precision;
    Execution &execution;
    std::optional<Failure> failure;

    lmmc_numeric_code_t invoke(const Callback &callback, std::size_t count,
        const lmmc_decimal_t *time, const lmmc_decimal_t *const *state,
        lmmc_decimal_t *const *output, std::size_t dimension) noexcept {
        try {
            take(execution.check());
            if (dimension != request.initial_state.size())
                throw Failure{ErrorCode::InternalInvariant, "ODE callback dimension changed"};
            auto t = imported(time, precision, execution);
            std::vector<Expression> y;
            y.reserve(dimension);
            for (std::size_t i = 0; i < dimension; ++i)
                y.push_back(imported(state[i], precision, execution));
            auto values = take(callback(t, y, execution.context()));
            take(execution.check());
            if (values.size() != count)
                throw Failure{ErrorCode::InvalidArgument, "ODE callback output dimension mismatch"};
            take(execution.nodes(count));
            for (std::size_t i = 0; i < count; ++i) {
                auto value = real(std::move(values[i]), precision, execution);
                take(NumberNumericAccess::assign(output[i], *detail::number(value), precision, execution));
            }
            return LMMC_NUMERIC_OK;
        } catch (const Failure &error) {
            failure = error;
        } catch (const std::bad_alloc &) {
            failure = Failure{ErrorCode::AllocationFailure, "ODE callback allocation failed"};
        } catch (const std::length_error &) {
            failure = Failure{ErrorCode::ResourceLimit, "ODE callback storage limit exceeded"};
        } catch (...) {
            failure = Failure{ErrorCode::InternalInvariant, "ODE callback threw an exception"};
        }
        return LMMC_NUMERIC_INTERRUPTED;
    }

    static lmmc_numeric_code_t rhs(const lmmc_decimal_t *time,
        const lmmc_decimal_t *const *state, lmmc_decimal_t *const *output,
        std::size_t dimension, void *user, const lmmc_numeric_context_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        return self.invoke(self.request.rhs, dimension, time, state, output, dimension);
    }

    static lmmc_numeric_code_t jacobian(const lmmc_decimal_t *time,
        const lmmc_decimal_t *const *state, lmmc_decimal_t *const *output,
        std::size_t dimension, void *user, const lmmc_numeric_context_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        return self.invoke(self.request.jacobian, dimension * dimension, time, state, output, dimension);
    }

    static lmmc_numeric_code_t time_derivative(const lmmc_decimal_t *time,
        const lmmc_decimal_t *const *state, lmmc_decimal_t *const *output,
        std::size_t dimension, void *user, const lmmc_numeric_context_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        return self.invoke(self.request.time_derivative, dimension, time, state, output, dimension);
    }
};

} // namespace

Outcome<Solution> solve_ivp(const IVP &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Solution> {
        try {
            Execution execution(context);
            take(execution.check());
            detail::NumericCall call(precision, execution);
            const auto dimension = request.initial_state.size();
            if (!dimension || !request.rhs)
                return Failure{ErrorCode::InvalidArgument, "ODE requires an initial state and RHS"};
            const auto selected = method(request.method);
            const auto limit = std::numeric_limits<std::size_t>::max();
            if (dimension > limit - 7 || request.times.size() > limit - dimension - 7 ||
                (request.jacobian && dimension > limit / dimension))
                return Failure{ErrorCode::ResourceLimit, "ODE dimensions exceed storage limits"};
            take(execution.nodes(dimension + 1));
            take(execution.nodes(request.times.size()));
            if (request.jacobian) take(execution.nodes(dimension * dimension));

            std::vector<NumberNumericAccess::Decimal> owned;
            owned.reserve(dimension + request.times.size() + 7);
            auto lower = [&](const Expression &input) {
                auto value = real(input, precision, execution);
                owned.push_back(take(NumberNumericAccess::materialize(*detail::number(value), precision, execution)));
                return owned.back().get();
            };
            lmmc_numeric_ode_request_t input{};
            input.method = selected;
            input.dimension = dimension;
            input.initial_time = lower(request.initial_time);
            std::vector<const lmmc_decimal_t *> initial, times;
            initial.reserve(dimension);
            times.reserve(request.times.size());
            for (const auto &value : request.initial_state) initial.push_back(lower(value));
            for (const auto &value : request.times) times.push_back(lower(value));
            input.initial_state = initial.data();
            input.times = times.data();
            input.time_count = times.size();
            const auto &controls = request.controls;
            input.options.initial_step = lower(controls.initial_step);
            input.options.minimum_step = lower(controls.minimum_step);
            input.options.absolute_tolerance = lower(controls.absolute_tolerance);
            input.options.relative_tolerance = lower(controls.relative_tolerance);
            if (controls.maximum_step) input.options.maximum_step = lower(*controls.maximum_step);
            if (controls.safety) input.options.safety = lower(*controls.safety);
            input.options.maximum_steps = controls.maximum_steps;
            input.options.maximum_newton_iterations = controls.maximum_newton_iterations;
            Callbacks callbacks{request, precision, execution, std::nullopt};
            input.rhs = Callbacks::rhs;
            input.jacobian = request.jacobian ? Callbacks::jacobian : nullptr;
            input.time_derivative = request.time_derivative ? Callbacks::time_derivative : nullptr;
            input.user = &callbacks;
            const auto result = lmmc_numeric_ode_solve_q(&input, &call.context);
            std::unique_ptr<lmmc_numeric_ode_solution_t, decltype(&lmmc_numeric_ode_solution_delete)>
                storage(result.solution, lmmc_numeric_ode_solution_delete);
            execution.status(result.status);
            if (callbacks.failure) {
                auto failure = *callbacks.failure;
                failure.numeric_status |= result.status;
                return failure;
            }
            if (result.code != LMMC_NUMERIC_NONCONVERGENCE) call.check(result.code, result.status);
            if (!storage || result.dimension != dimension || result.samples > times.size())
                return Failure{ErrorCode::InternalInvariant, "invalid ODE solution"};
            if (result.samples == limit || result.samples + 1 > limit / (dimension + 1))
                return Failure{ErrorCode::ResourceLimit, "ODE solution exceeds storage limits"};
            take(execution.nodes((result.samples + 1) * (dimension + 1)));
            auto frame = [&](std::optional<std::size_t> sample) {
                auto time = imported(sample ? lmmc_numeric_ode_sample_time(storage.get(), *sample) :
                    lmmc_numeric_ode_last_time(storage.get()), precision, execution);
                std::vector<Expression> values;
                values.reserve(dimension);
                for (std::size_t i = 0; i < dimension; ++i)
                    values.push_back(imported(sample ? lmmc_numeric_ode_sample_value(storage.get(), *sample, i) :
                        lmmc_numeric_ode_last_value(storage.get(), i), precision, execution));
                return Sample{std::move(time), std::move(values)};
            };
            std::vector<Sample> samples;
            samples.reserve(result.samples);
            for (std::size_t i = 0; i < result.samples; ++i) samples.push_back(frame(i));
            return Solution{stop(result.stop), std::move(samples), frame(std::nullopt),
                result.accepted_steps, result.rejected_steps, result.rhs_evaluations,
                result.jacobian_evaluations, result.time_derivative_evaluations, result.status};
        } catch (const Failure &error) {
            return error;
        }
    });
}

} // namespace lmcas::ode
