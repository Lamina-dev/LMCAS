#pragma once

#include <functional>
#include <optional>

#include <lmcas/expression.hpp>

namespace lmcas::ode {

enum class Method { Euler, RK4, CashKarp, ImplicitEuler, Trapezoidal, SDIRK4, GRK4T };
enum class Stop { Complete, StepLimit, StepSizeLimit, RoundoffLimit, NewtonLimit };

/* Steps are positive magnitudes; minimum_step may be zero. Tolerances are
 * nonnegative, with at least one positive for adaptive methods. An absent
 * maximum_step permits the remaining interval; absent safety selects 9/10.
 * maximum_steps counts attempted steps, including rejections. Both iteration
 * limits default to Budget::unlimited; explicit zero and finite limits are kept. */
struct Controls {
    Expression initial_step;
    Expression minimum_step;
    Expression absolute_tolerance;
    Expression relative_tolerance;
    std::size_t maximum_steps = Budget::unlimited;
    std::size_t maximum_newton_iterations = Budget::unlimited;
    std::optional<Expression> maximum_step = std::nullopt;
    std::optional<Expression> safety = std::nullopt;
};

/* Frames own immutable values and may be retained after a callback returns.
 * RHS/time derivative return dimension entries; Jacobian returns row-major
 * dimension*dimension entries. All entries must be finite real numeric values.
 * Failures propagate unchanged; exceptions never cross the C engine seam. */
using Callback = std::function<Outcome<std::vector<Expression>>(
    const Expression &, const std::vector<Expression> &, Context &)>;

struct IVP {
    Expression initial_time;
    std::vector<Expression> initial_state;
    std::vector<Expression> times;
    Method method;
    Controls controls;
    Callback rhs;
    Callback jacobian;
    Callback time_derivative;
};

struct Sample {
    Expression time;
    std::vector<Expression> state;
};

struct Solution {
    Stop stop;
    std::vector<Sample> samples;
    Sample last;
    std::size_t accepted_steps;
    std::size_t rejected_steps;
    std::size_t rhs_evaluations;
    std::size_t jacobian_evaluations;
    std::size_t time_derivative_evaluations;
    std::uint32_t numeric_status;
};

/* Precision is positive and explicit, independent of Context's default.
 * Times follow one monotone direction from initial_time; repeats and an empty
 * grid are allowed. Stored Decimal inputs retain their actual payload; rational
 * lowering and subsequent arithmetic use precision. Output/frame values carry
 * that precision, without rounding copied payloads a second time.
 * Scientific stopping returns samples and the last accepted state as a value;
 * execution errors return Failure. Local error control is not a certified
 * global error bound. Cancellation and work limits share the caller's Context. */
LMCAS_KERNEL_API Outcome<Solution> solve_ivp(
    const IVP &request, std::int64_t precision, Context &context);

} // namespace lmcas::ode
