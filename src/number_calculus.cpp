#include <lmcas/numeric_quadrature.hpp>
#include <lmcas/numeric_root.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/functions.hpp>
#include <limits>

#include "expression_internal.hpp"

#include <lmmc/numeric_quadrature.h>
#include <lmmc/numeric_root.h>

namespace lmcas::numeric {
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

Expression real(Expression value, std::int64_t precision, Execution &execution) {
    take(detail::measure(value, execution));
    if (!detail::number(value)) value = take(detail::evaluate_numeric(std::move(value), precision, execution));
    const auto *scalar = take(detail::numeric_real(value, execution));
    if (!scalar || !detail::number(*scalar) || !detail::number(*scalar)->is_finite())
        throw Failure{ErrorCode::Domain, "numeric algorithm requires a finite real value"};
    return *scalar;
}
Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}

struct Inputs {
    std::int64_t precision;
    Execution &execution;
    std::array<NumberNumericAccess::Decimal, 9> owned;
    std::size_t count = 0;

    const lmmc_decimal_t *lower(const Expression &input) {
        auto value = real(input, precision, execution);
        auto &storage = owned[count++];
        storage = take(NumberNumericAccess::materialize(*detail::number(value), precision, execution));
        return storage.get();
    }
    const lmmc_decimal_t *lower(const std::optional<Expression> &input) {
        return input ? lower(*input) : nullptr;
    }
};

struct Callbacks {
    const Callback &function;
    const Callback *derivative;
    std::int64_t precision;
    Execution &execution;
    std::optional<Failure> failure;

    lmmc_numeric_code_t invoke(const Callback &callback, const lmmc_decimal_t *argument,
                              lmmc_decimal_t *output) noexcept {
        try {
            take(execution.check());
            auto frame = imported(argument, precision, execution);
            auto value = take(callback(frame, execution.context()));
            take(execution.check());
            value = real(std::move(value), precision, execution);
            take(NumberNumericAccess::assign(output, *detail::number(value), precision, execution));
            return LMMC_NUMERIC_OK;
        } catch (const Failure &error) {
            failure = error;
        } catch (const std::bad_alloc &) {
            failure = Failure{ErrorCode::AllocationFailure, "scalar callback allocation failed"};
        } catch (const std::length_error &) {
            failure = Failure{ErrorCode::ResourceLimit, "scalar callback storage limit exceeded"};
        } catch (...) {
            failure = Failure{ErrorCode::InternalInvariant, "scalar callback threw an exception"};
        }
        return LMMC_NUMERIC_INTERRUPTED;
    }
    static lmmc_numeric_code_t value(const lmmc_decimal_t *argument, lmmc_decimal_t *output,
        void *user, const lmmc_numeric_context_t *, std::uint32_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        return self.invoke(self.function, argument, output);
    }
    static lmmc_numeric_code_t slope(const lmmc_decimal_t *argument, lmmc_decimal_t *output,
        void *user, const lmmc_numeric_context_t *, std::uint32_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        return self.invoke(*self.derivative, argument, output);
    }
};

lmmc_numeric_quadrature_method_t method(QuadratureMethod value) {
    switch (value) {
    case QuadratureMethod::Trapezoid: return LMMC_NUMERIC_QUADRATURE_TRAPEZOID;
    case QuadratureMethod::Simpson: return LMMC_NUMERIC_QUADRATURE_SIMPSON;
    case QuadratureMethod::Legendre: return LMMC_NUMERIC_QUADRATURE_LEGENDRE;
    case QuadratureMethod::AdaptiveSimpson: return LMMC_NUMERIC_QUADRATURE_ADAPTIVE_SIMPSON;
    case QuadratureMethod::Romberg: return LMMC_NUMERIC_QUADRATURE_ROMBERG;
    case QuadratureMethod::TanhSinh: return LMMC_NUMERIC_QUADRATURE_TANH_SINH;
    case QuadratureMethod::Hermite: return LMMC_NUMERIC_QUADRATURE_HERMITE;
    case QuadratureMethod::Laguerre: return LMMC_NUMERIC_QUADRATURE_LAGUERRE;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown quadrature method"};
}
QuadratureStop stop(lmmc_numeric_quadrature_stop_t value) {
    switch (value) {
    case LMMC_NUMERIC_QUADRATURE_COMPLETE: return QuadratureStop::Complete;
    case LMMC_NUMERIC_QUADRATURE_EVALUATION_LIMIT: return QuadratureStop::EvaluationLimit;
    case LMMC_NUMERIC_QUADRATURE_DEPTH_LIMIT: return QuadratureStop::DepthLimit;
    case LMMC_NUMERIC_QUADRATURE_LEVEL_LIMIT: return QuadratureStop::LevelLimit;
    case LMMC_NUMERIC_QUADRATURE_ROUNDOFF_LIMIT: return QuadratureStop::RoundoffLimit;
    case LMMC_NUMERIC_QUADRATURE_EXECUTION_FAILURE: break;
    }
    throw Failure{ErrorCode::InternalInvariant, "invalid quadrature stop reason"};
}
lmmc_numeric_root_method_t method(RootMethod value) {
    switch (value) {
    case RootMethod::Bisection: return LMMC_NUMERIC_ROOT_BISECTION;
    case RootMethod::Newton: return LMMC_NUMERIC_ROOT_NEWTON;
    case RootMethod::Secant: return LMMC_NUMERIC_ROOT_SECANT;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown scalar root method"};
}
RootStop stop(lmmc_numeric_root_stop_t value) {
    switch (value) {
    case LMMC_NUMERIC_ROOT_RESIDUAL_TOLERANCE: return RootStop::ResidualTolerance;
    case LMMC_NUMERIC_ROOT_BRACKET_TOLERANCE: return RootStop::BracketTolerance;
    case LMMC_NUMERIC_ROOT_STEP_TOLERANCE: return RootStop::StepTolerance;
    case LMMC_NUMERIC_ROOT_ITERATION_LIMIT: return RootStop::IterationLimit;
    case LMMC_NUMERIC_ROOT_DERIVATIVE_LIMIT: return RootStop::DerivativeLimit;
    case LMMC_NUMERIC_ROOT_SECANT_LIMIT: return RootStop::SecantLimit;
    case LMMC_NUMERIC_ROOT_ROUNDOFF_LIMIT: return RootStop::RoundoffLimit;
    case LMMC_NUMERIC_ROOT_STEP_SIZE_LIMIT: return RootStop::StepSizeLimit;
    case LMMC_NUMERIC_ROOT_EXECUTION_FAILURE: break;
    }
    throw Failure{ErrorCode::InternalInvariant, "invalid scalar root stop reason"};
}
} // namespace

Outcome<Callback> scalar_function(Expression expression, Expression variable, Context &context) {
    return detail::guarded([&]() -> Outcome<Callback> {
        try {
            Execution execution(context);
            take(detail::measure(expression, execution));
            take(detail::measure(variable, execution));
            if (variable.kind() != ExpressionKind::Symbol)
                return Failure{ErrorCode::InvalidArgument, "scalar callback variable must be a Symbol"};
            return Callback([expression = std::move(expression), variable = std::move(variable)](
                const Expression &argument, Context &invocation) -> Outcome<Expression> {
                return detail::guarded([&]() -> Outcome<Expression> {
                    try {
                        Execution current(invocation);
                        take(detail::measure(argument, current));
                        if (argument.precision() <= 0)
                            return Failure{ErrorCode::InvalidArgument, "scalar callback requires a working precision"};
                        auto replacement = take(rule(variable, argument, invocation));
                        auto value = take(substitute(expression, replacement, invocation));
                        return detail::evaluate_numeric(std::move(value), argument.precision(), current);
                    } catch (const Failure &error) {
                        return error;
                    }
                });
            });
        } catch (const Failure &error) {
            return error;
        }
    });
}

Outcome<QuadratureEstimate> quadrature(
    const QuadratureProblem &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<QuadratureEstimate> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            if (!request.function)
                return Failure{ErrorCode::InvalidArgument, "quadrature requires a function"};
            Inputs inputs{precision, execution, {}};
            Callbacks callbacks{request.function, nullptr, precision, execution, std::nullopt};
            lmmc_numeric_quadrature_request_t input{};
            input.method = method(request.method);
            input.function = Callbacks::value;
            input.user = &callbacks;
            if (request.method != QuadratureMethod::Hermite && request.method != QuadratureMethod::Laguerre) {
                input.lower = inputs.lower(request.lower);
                input.upper = inputs.lower(request.upper);
            }
            const auto &controls = request.controls;
            input.panels = controls.panels;
            input.order = controls.order;
            if (request.method == QuadratureMethod::AdaptiveSimpson || request.method == QuadratureMethod::Romberg ||
                request.method == QuadratureMethod::TanhSinh) {
                input.absolute_tolerance = inputs.lower(controls.absolute_tolerance);
                input.relative_tolerance = inputs.lower(controls.relative_tolerance);
            }
            input.maximum_depth = controls.maximum_depth;
            input.maximum_levels = controls.maximum_levels;
            input.maximum_evaluations = controls.maximum_evaluations;
            const auto result = lmmc_numeric_quadrature_q(&input, &call.context);
            NumberNumericAccess::Decimal value(result.value), error(result.absolute_error);
            execution.status(result.status);
            if (callbacks.failure) {
                auto failure = *callbacks.failure;
                failure.numeric_status |= result.status;
                return failure;
            }
            if (result.code != LMMC_NUMERIC_NONCONVERGENCE) call.check(result.code, result.status);
            if ((!value && error) || (result.code == LMMC_NUMERIC_OK && !value))
                return Failure{ErrorCode::InternalInvariant, "invalid quadrature estimate"};
            std::optional<Expression> estimate, absolute_error;
            if (value) estimate = imported(value.get(), precision, execution);
            if (error) absolute_error = imported(error.get(), precision, execution);
            return QuadratureEstimate{stop(result.stop), std::move(estimate), std::move(absolute_error),
                result.evaluations, result.refinements, context.numeric_status()};
        } catch (const Failure &error) {
            return error;
        }
    });
}

Outcome<QuadratureEstimate> quadrature_estimate(
    const QuadratureProblem &request, std::int64_t precision, Context &context) {
    if (request.method != QuadratureMethod::Simpson && request.method != QuadratureMethod::Legendre)
        return quadrature(request, precision, context);
    return detail::guarded([&]() -> Outcome<QuadratureEstimate> {
        try {
            auto controls = request.controls;
            if (request.method == QuadratureMethod::Simpson) {
                if (controls.panels > std::numeric_limits<std::size_t>::max() / 2)
                    return Failure{ErrorCode::ResourceLimit, "Simpson refinement count overflows"};
                controls.panels *= 2;
            } else {
                if (controls.order < 1 || controls.order > 20)
                    return Failure{ErrorCode::InvalidArgument, "Gaussian order must be in [1, 20]"};
                controls.order = controls.order == 20 ? 19 : controls.order + 1;
            }
            auto first = take(quadrature(request, precision, context));
            if (first.stop != QuadratureStop::Complete || !first.value) return first;
            if (controls.maximum_evaluations != Budget::unlimited && controls.maximum_evaluations) {
                if (first.evaluations >= controls.maximum_evaluations) {
                    first.stop = QuadratureStop::EvaluationLimit;
                    return first;
                }
                controls.maximum_evaluations -= first.evaluations;
            }
            QuadratureProblem comparison{request.method, std::move(controls),
                [&request](const Expression &value, Context &active) { return request.function(value, active); },
                request.lower, request.upper};
            auto second = take(quadrature(comparison, precision, context));
            if (second.evaluations > std::numeric_limits<std::size_t>::max() - first.evaluations)
                return Failure{ErrorCode::ResourceLimit, "quadrature evaluation count overflows"};
            first.evaluations += second.evaluations;
            if (second.stop != QuadratureStop::Complete || !second.value) {
                first.stop = second.stop;
                first.numeric_status = context.numeric_status();
                return first;
            }
            auto difference = take(subtract(*second.value, *first.value, context));
            if (request.method == QuadratureMethod::Simpson) {
                difference = take(divide(std::move(difference), take(integer(15, context)), context));
                first.value = take(approximate(
                    take(add(*second.value, difference, context)), precision, context));
            }
            first.absolute_error = take(approximate(
                take(apply(Function::Abs, std::move(difference), context)), precision, context));
            first.refinements = 1;
            first.numeric_status = context.numeric_status();
            return first;
        } catch (const Failure &error) {
            return error;
        }
    });
}

Outcome<RootEstimate> root(const RootProblem &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<RootEstimate> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            if (!request.function)
                return Failure{ErrorCode::InvalidArgument, "root search requires a function"};
            Inputs inputs{precision, execution, {}};
            Callbacks callbacks{request.function, &request.derivative, precision, execution, std::nullopt};
            lmmc_numeric_root_request_t input{};
            input.method = method(request.method);
            input.function = Callbacks::value;
            input.derivative = request.derivative ? Callbacks::slope : nullptr;
            input.user = &callbacks;
            if (request.method != RootMethod::Bisection) input.initial = inputs.lower(request.initial);
            if (request.method == RootMethod::Secant) input.second_initial = inputs.lower(request.second_initial);
            else {
                input.lower = inputs.lower(request.lower);
                input.upper = inputs.lower(request.upper);
            }
            const auto &controls = request.controls;
            input.residual_tolerance = inputs.lower(controls.residual_tolerance);
            input.absolute_step_tolerance = inputs.lower(controls.absolute_step_tolerance);
            input.relative_step_tolerance = inputs.lower(controls.relative_step_tolerance);
            input.minimum_derivative = inputs.lower(controls.minimum_derivative);
            if (request.method == RootMethod::Newton && !request.derivative)
                input.derivative_step = inputs.lower(controls.derivative_step);
            input.maximum_iterations = controls.maximum_iterations;
            input.minimum_step = inputs.lower(controls.minimum_step);
            switch (controls.step_tolerance) {
            case RootStepTolerance::Maximum:
                input.step_tolerance = LMMC_NUMERIC_ROOT_STEP_MAXIMUM;
                break;
            case RootStepTolerance::SumWithUnitScale:
                input.step_tolerance = LMMC_NUMERIC_ROOT_STEP_SUM_WITH_UNIT_SCALE;
                break;
            default:
                return Failure{ErrorCode::InvalidArgument, "unknown root step tolerance policy"};
            }
            const auto result = lmmc_numeric_root_q(&input, &call.context);
            NumberNumericAccess::Decimal value(result.root), function_value(result.function_value),
                residual(result.absolute_residual);
            execution.status(result.status);
            if (callbacks.failure) {
                auto failure = *callbacks.failure;
                failure.numeric_status |= result.status;
                return failure;
            }
            if (result.code != LMMC_NUMERIC_NONCONVERGENCE) call.check(result.code, result.status);
            if (bool(value) != bool(function_value) || bool(value) != bool(residual) ||
                (result.code == LMMC_NUMERIC_OK && !value))
                return Failure{ErrorCode::InternalInvariant, "invalid scalar root estimate"};
            std::optional<RootPoint> point;
            if (value) point = RootPoint{imported(value.get(), precision, execution),
                imported(function_value.get(), precision, execution), imported(residual.get(), precision, execution)};
            return RootEstimate{stop(result.stop), std::move(point), result.iterations,
                result.function_evaluations, result.derivative_evaluations, context.numeric_status()};
        } catch (const Failure &error) {
            return error;
        }
    });
}

} // namespace lmcas::numeric
