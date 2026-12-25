#include <lmcas/numeric_ode.hpp>

#include "core/expression_internal.hpp"
#include "core/number_coordinates.hpp"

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
    case LMMC_NUMERIC_ODE_EVENT: return Stop::Event;
    case LMMC_NUMERIC_ODE_STEP_LIMIT: return Stop::StepLimit;
    case LMMC_NUMERIC_ODE_STEP_SIZE_LIMIT: return Stop::StepSizeLimit;
    case LMMC_NUMERIC_ODE_ROUNDOFF_LIMIT: return Stop::RoundoffLimit;
    case LMMC_NUMERIC_ODE_NEWTON_LIMIT: return Stop::NewtonLimit;
    case LMMC_NUMERIC_ODE_SINGULAR_JACOBIAN: return Stop::SingularJacobian;
    case LMMC_NUMERIC_ODE_STAGNATION: return Stop::Stagnation;
    case LMMC_NUMERIC_ODE_EXECUTION_FAILURE: break;
    }
    throw Failure{ErrorCode::InternalInvariant, "invalid ODE stop reason"};
}

Expression real(Expression value, std::int64_t precision, Execution &execution) {
    take(detail::measure(value, execution));
    if (!detail::number(value)) value = take(detail::round_result(std::move(value), precision, execution));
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

    static lmmc_numeric_code_t event(const lmmc_decimal_t *time,
        const lmmc_decimal_t *const *state, lmmc_decimal_t *const *output,
        std::size_t dimension, void *user, const lmmc_numeric_context_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        return self.invoke(self.request.event, 1, time, state, output, dimension);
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

            auto policy = execution.policy();
            policy.emax = LMMC_DECIMAL_MAX_EMAX;
            policy.emin = LMMC_DECIMAL_MIN_EMIN;
            policy.rounding = Rounding::HalfEven;
            policy.clamp = false;
            policy.precision = precision;
            Execution clock(context, policy);
            std::vector<Expression> grid;
            grid.reserve(request.times.size() + 1);
            grid.push_back(real(request.initial_time, precision, clock));
            int direction = 0;
            for (const auto &time : request.times) {
                auto value = real(time, precision, clock);
                const auto &before = *detail::number(grid.back()), &after = *detail::number(value);
                const int order = take(after.compare(before, clock));
                if (order) {
                    if (direction && direction != order)
                        return Failure{ErrorCode::InvalidArgument, "ODE sample times must be monotone"};
                    direction = order;
                    policy.precision = std::max(policy.precision,
                        detail::coordinate_precision(before, after, precision, clock));
                }
                grid.push_back(std::move(value));
            }

            std::vector<NumberNumericAccess::Decimal> owned;
            owned.reserve(dimension + request.times.size() + 7);
            // Truncation gives the original decade even just below a power of ten.
            auto trial_policy = policy;
            if (direction) trial_policy.rounding = Rounding::Down;
            Execution trial(context, trial_policy);
            std::vector<std::pair<Expression, lmmc_decimal_t *>> ratios;
            std::int64_t time_places = 0, step_places = 0, places = 0;
            auto coordinate = [&](const Expression &value, std::int64_t &bound) {
                const auto &number = *detail::number(value);
                owned.push_back(take(NumberNumericAccess::materialize(number, policy.precision, trial)));
                auto *stored = owned.back().get();
                if (direction && !number.is_integer()) {
                    auto digits = -lmmc_decimal_exponent(stored);
                    places = std::max(places, digits);
                    if (!number.is_approximate() && lmmc_decimal_digits(stored) == static_cast<std::size_t>(policy.precision) &&
                        take(number.compare(take(NumberNumericAccess::import(stored, policy.precision, trial)), trial))) {
                        const auto parts = NumberNumericAccess::lower(number, policy.precision, trial);
                        digits = static_cast<std::int64_t>(lmmc_decimal_digits(parts.denominator.get()));
                        ratios.emplace_back(value, stored);
                    }
                    bound = std::max(bound, digits);
                }
                return stored;
            };
            auto lower = [&](const Expression &input) {
                auto value = real(input, precision, execution);
                owned.push_back(take(NumberNumericAccess::materialize(*detail::number(value), precision, execution)));
                return owned.back().get();
            };
            lmmc_numeric_ode_request_t input{};
            input.method = selected;
            input.dimension = dimension;
            input.initial_time = coordinate(grid.front(), time_places);
            std::vector<const lmmc_decimal_t *> initial, times;
            initial.reserve(dimension);
            times.reserve(request.times.size());
            for (const auto &value : request.initial_state) initial.push_back(lower(value));
            for (std::size_t i = 1; i < grid.size(); ++i) times.push_back(coordinate(grid[i], time_places));
            input.initial_state = initial.data();
            input.times = times.data();
            input.time_count = times.size();
            const auto &controls = request.controls;
            input.options.initial_step = coordinate(real(controls.initial_step, policy.precision, clock), step_places);
            input.options.minimum_step = coordinate(real(controls.minimum_step, policy.precision, clock), step_places);
            input.options.absolute_tolerance = lower(controls.absolute_tolerance);
            input.options.relative_tolerance = lower(controls.relative_tolerance);
            if (controls.maximum_step)
                input.options.maximum_step = coordinate(real(*controls.maximum_step, policy.precision, clock), step_places);
            if (!ratios.empty()) {
                // On a common decimal grid, ceil(b)-ceil(a) <= n*ceil(h) if b-a=n*h.
                // A real nonzero remainder is at least 1/(den(a)*den(b)*den(h));
                // keep the accumulated projection error below that separation.
                auto separation = time_places * 2 + step_places + 1;
                for (auto n = controls.maximum_steps; n; n /= 10) ++separation;
                places = std::max(places, separation);
                trial_policy.rounding = Rounding::Ceiling;
                for (const auto &[value, stored] : ratios) {
                    const auto scale = lmmc_decimal_exponent(stored) + static_cast<std::int64_t>(lmmc_decimal_digits(stored));
                    if (places > LMMC_DECIMAL_MAX_PRECISION - scale)
                        return Failure{ErrorCode::ResourceLimit, "ODE time precision exceeds decimal limit"};
                    take(NumberNumericAccess::assign(stored, *detail::number(value), places + scale, trial));
                }
            }
            if (controls.safety) input.options.safety = lower(*controls.safety);
            input.options.maximum_steps = controls.maximum_steps;
            input.options.maximum_newton_iterations = controls.maximum_newton_iterations;
            Callbacks callbacks{request, precision, execution, std::nullopt};
            input.rhs = Callbacks::rhs;
            input.jacobian = request.jacobian ? Callbacks::jacobian : nullptr;
            input.time_derivative = request.time_derivative ? Callbacks::time_derivative : nullptr;
            input.user = &callbacks;
            input.dense_output = request.dense_output;
            input.event = request.event ? Callbacks::event : nullptr;
            input.event_direction = request.event_direction;
            input.terminal = request.terminal;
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
            if (result.samples >= limit - result.events ||
                result.samples + result.events + 1 > limit / (dimension + 1))
                return Failure{ErrorCode::ResourceLimit, "ODE solution exceeds storage limits"};
            take(execution.nodes((result.samples + result.events + 1) * (dimension + 1)));
            auto frame = [&](const lmmc_decimal_t *time, auto value) {
                std::vector<Expression> values;
                values.reserve(dimension);
                for (std::size_t i = 0; i < dimension; ++i)
                    values.push_back(imported(value(i), precision, execution));
                return Sample{imported(time, precision, execution), std::move(values)};
            };
            auto frames = [&](std::size_t count, auto time, auto value) {
                std::vector<Sample> data;
                data.reserve(count);
                for (std::size_t j = 0; j < count; ++j)
                    data.push_back(frame(time(storage.get(), j),
                        [&](std::size_t i) { return value(storage.get(), j, i); }));
                return data;
            };
            auto samples = frames(result.samples, lmmc_numeric_ode_sample_time, lmmc_numeric_ode_sample_value);
            auto events = frames(result.events, lmmc_numeric_ode_event_time, lmmc_numeric_ode_event_value);
            auto last = frame(lmmc_numeric_ode_last_time(storage.get()),
                [&](std::size_t i) { return lmmc_numeric_ode_last_value(storage.get(), i); });
            std::optional<Expression> norm;
            if (result.local_error_norm) {
                take(execution.nodes(1));
                norm = imported(result.local_error_norm, precision, execution);
            }
            return Solution{stop(result.stop), std::move(samples), std::move(last),
                result.accepted_steps, result.rejected_steps, result.rhs_evaluations,
                result.jacobian_evaluations, result.time_derivative_evaluations, result.status,
                std::move(norm), std::move(events), result.event_evaluations};
        } catch (const Failure &error) {
            return error;
        }
    });
}

} // namespace lmcas::ode
