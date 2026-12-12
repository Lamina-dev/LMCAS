#include <lmcas/numeric_optimization.hpp>

#include "expression_internal.hpp"

#include <lmmc/numeric_optimize.h>
#include <type_traits>

namespace lmcas::optimization {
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

lmmc_numeric_optimize_method_t method(Method value) {
    switch (value) {
    case Method::Newton: return LMMC_NUMERIC_OPTIMIZE_NEWTON;
    case Method::Broyden: return LMMC_NUMERIC_OPTIMIZE_BROYDEN;
    case Method::LBFGS: return LMMC_NUMERIC_OPTIMIZE_LBFGS;
    case Method::LevenbergMarquardt: return LMMC_NUMERIC_OPTIMIZE_LEVENBERG_MARQUARDT;
    case Method::GradientDescent: return LMMC_NUMERIC_OPTIMIZE_GRADIENT_DESCENT;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown optimization method"};
}

Stop stop(lmmc_numeric_optimize_stop_t value) {
    switch (value) {
    case LMMC_NUMERIC_OPTIMIZE_CONVERGED: return Stop::Converged;
    case LMMC_NUMERIC_OPTIMIZE_ITERATION_LIMIT: return Stop::IterationLimit;
    case LMMC_NUMERIC_OPTIMIZE_LINE_SEARCH_FAILED: return Stop::LineSearchFailed;
    case LMMC_NUMERIC_OPTIMIZE_SINGULAR_JACOBIAN: return Stop::SingularJacobian;
    case LMMC_NUMERIC_OPTIMIZE_ROUNDOFF_LIMIT: return Stop::RoundoffLimit;
    case LMMC_NUMERIC_OPTIMIZE_EXECUTION_FAILURE: break;
    }
    throw Failure{ErrorCode::InternalInvariant, "invalid optimization stop reason"};
}

Expression real(Expression value, std::int64_t precision, Execution &execution) {
    take(detail::measure(value, execution));
    if (!detail::number(value)) value = take(detail::evaluate_numeric(std::move(value), precision, execution));
    const auto *scalar = take(detail::numeric_real(value, execution));
    if (!scalar || !detail::number(*scalar) || !detail::number(*scalar)->is_finite())
        throw Failure{ErrorCode::Domain, "optimization input must be a finite real numeric value"};
    return *scalar;
}

Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}

struct Callbacks {
    const Problem &request;
    std::int64_t precision;
    Execution &execution;
    std::optional<Failure> failure;

    template<auto member>
    static lmmc_numeric_code_t invoke(const lmmc_decimal_t *const *state,
        std::size_t dimension, lmmc_decimal_t *const *output, std::size_t count,
        void *user, const lmmc_numeric_context_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        try {
            take(self.execution.check());
            if (dimension != self.request.initial_state.size())
                throw Failure{ErrorCode::InternalInvariant, "optimization callback dimension changed"};
            const auto &callback = self.request.*member;
            std::size_t expected = dimension;
            if constexpr (std::is_same_v<std::decay_t<decltype(callback)>, ScalarCallback>) {
                expected = 1;
            } else if constexpr (member == &Problem::jacobian) {
                expected = dimension * dimension;
            }
            if (count != expected)
                throw Failure{ErrorCode::InternalInvariant, "optimization callback output count changed"};
            take(self.execution.nodes(dimension));
            std::vector<Expression> frame;
            frame.reserve(dimension);
            for (std::size_t i = 0; i < dimension; ++i)
                frame.push_back(imported(state[i], self.precision, self.execution));
            auto values = take(callback(frame, self.execution.context()));
            take(self.execution.check());
            take(self.execution.nodes(count));
            auto assign = [&](std::size_t i, Expression value) {
                value = real(std::move(value), self.precision, self.execution);
                take(NumberNumericAccess::assign(output[i], *detail::number(value), self.precision, self.execution));
            };
            if constexpr (std::is_same_v<std::decay_t<decltype(callback)>, ScalarCallback>) {
                assign(0, std::move(values));
            } else {
                if (values.size() != count)
                    throw Failure{ErrorCode::InvalidArgument, "optimization callback output dimension mismatch"};
                for (std::size_t i = 0; i < count; ++i) assign(i, std::move(values[i]));
            }
            return LMMC_NUMERIC_OK;
        } catch (const Failure &error) {
            self.failure = error;
        } catch (const std::bad_alloc &) {
            self.failure = Failure{ErrorCode::AllocationFailure, "optimization callback allocation failed"};
        } catch (const std::length_error &) {
            self.failure = Failure{ErrorCode::ResourceLimit, "optimization callback storage limit exceeded"};
        } catch (...) {
            self.failure = Failure{ErrorCode::InternalInvariant, "optimization callback threw an exception"};
        }
        return LMMC_NUMERIC_INTERRUPTED;
    }
};

} // namespace

Outcome<Solution> solve(const Problem &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Solution> {
        try {
            Execution execution(context);
            take(execution.check());
            detail::NumericCall call(precision, execution);
            const auto selected = method(request.method);
            const bool minimize = request.method == Method::LBFGS || request.method == Method::GradientDescent;
            const bool jacobian = request.method == Method::Newton || request.method == Method::LevenbergMarquardt;
            const auto dimension = request.initial_state.size();
            if (!dimension || (minimize ? !request.objective || !request.gradient : !request.function))
                return Failure{ErrorCode::InvalidArgument, "optimization requires an initial state and callbacks"};
            const auto limit = std::numeric_limits<std::size_t>::max();
            if (dimension > limit - 3 || (!minimize && dimension > limit / dimension))
                return Failure{ErrorCode::ResourceLimit, "optimization dimensions exceed storage limits"};
            take(execution.nodes(dimension + 3));
            std::vector<NumberNumericAccess::Decimal> owned;
            owned.reserve(dimension + 3);
            auto lower = [&](const Expression &input) {
                auto value = real(input, precision, execution);
                owned.push_back(take(NumberNumericAccess::materialize(*detail::number(value), precision, execution)));
                return owned.back().get();
            };
            std::vector<const lmmc_decimal_t *> initial;
            initial.reserve(dimension);
            for (const auto &value : request.initial_state) initial.push_back(lower(value));
            lmmc_numeric_optimize_request_t input{};
            input.method = selected;
            input.dimension = dimension;
            input.initial_state = initial.data();
            const auto &controls = request.controls;
            input.options.absolute_tolerance = lower(controls.absolute_tolerance);
            input.options.relative_tolerance = lower(controls.relative_tolerance);
            input.options.maximum_iterations = controls.maximum_iterations;
            input.options.maximum_trials = controls.maximum_trials;
            input.options.lbfgs_memory = controls.lbfgs_memory;
            if (request.method == Method::LevenbergMarquardt && controls.initial_damping)
                input.options.initial_damping = lower(*controls.initial_damping);
            Callbacks callbacks{request, precision, execution, std::nullopt};
            input.function = minimize ? nullptr : Callbacks::invoke<&Problem::function>;
            input.jacobian = jacobian && request.jacobian ? Callbacks::invoke<&Problem::jacobian> : nullptr;
            input.objective = minimize ? Callbacks::invoke<&Problem::objective> : nullptr;
            input.gradient = minimize ? Callbacks::invoke<&Problem::gradient> : nullptr;
            input.user = &callbacks;
            const auto result = lmmc_numeric_optimize_q(&input, &call.context);
            std::unique_ptr<lmmc_numeric_optimize_solution_t, decltype(&lmmc_numeric_optimize_solution_delete)>
                storage(result.solution, lmmc_numeric_optimize_solution_delete);
            execution.status(result.status);
            if (callbacks.failure) {
                auto failure = *callbacks.failure;
                failure.numeric_status |= result.status;
                return failure;
            }
            if (result.code != LMMC_NUMERIC_NONCONVERGENCE) call.check(result.code, result.status);
            if (!storage || result.dimension != dimension)
                return Failure{ErrorCode::InternalInvariant, "invalid optimization solution"};
            take(execution.nodes(dimension + 3));
            std::vector<Expression> state;
            state.reserve(dimension);
            for (std::size_t i = 0; i < dimension; ++i)
                state.push_back(imported(lmmc_numeric_optimize_value(storage.get(), i), precision, execution));
            auto diagnostic = [&](const lmmc_decimal_t *value) -> std::optional<Expression> {
                if (!value) return std::nullopt;
                return imported(value, precision, execution);
            };
            return Solution{stop(result.stop), std::move(state),
                diagnostic(lmmc_numeric_optimize_residual(storage.get())),
                diagnostic(lmmc_numeric_optimize_gradient_norm(storage.get())),
                diagnostic(lmmc_numeric_optimize_objective(storage.get())),
                result.iterations, result.function_evaluations, result.jacobian_evaluations,
                result.objective_evaluations, result.gradient_evaluations, result.status};
        } catch (const Failure &error) {
            return error;
        }
    });
}

} // namespace lmcas::optimization
