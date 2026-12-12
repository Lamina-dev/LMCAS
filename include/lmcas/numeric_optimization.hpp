#pragma once

#include <functional>
#include <optional>

#include <lmcas/expression.hpp>

namespace lmcas::optimization {

enum class Method { Newton, Broyden, LBFGS, LevenbergMarquardt, GradientDescent };
enum class Stop { Converged, IterationLimit, LineSearchFailed, SingularJacobian, RoundoffLimit };

/* Tolerances satisfy absolute >= 0 and 0 <= relative < 1. maximum_iterations
 * counts accepted updates and must be positive. maximum_trials is positive for
 * minimization and LM; lbfgs_memory is positive for LBFGS, and initial_damping
 * is finite and positive for LM. Other method-specific controls are unused.
 * Iteration and trial limits default to Budget::unlimited. */
struct Controls {
    Expression absolute_tolerance;
    Expression relative_tolerance;
    std::size_t maximum_iterations = Budget::unlimited;
    std::size_t maximum_trials = Budget::unlimited;
    std::size_t lbfgs_memory = 0;
    std::optional<Expression> initial_damping = std::nullopt;
};

/* Frames own immutable values and may outlive the callback and Context.
 * Function/gradient return dimension entries; Jacobian returns row-major
 * dimension*dimension entries. All outputs must be finite real numeric values.
 * Failures propagate unchanged; exceptions never cross the C engine seam. */
using VectorCallback = std::function<Outcome<std::vector<Expression>>(
    const std::vector<Expression> &, Context &)>;
using ScalarCallback = std::function<Outcome<Expression>(
    const std::vector<Expression> &, Context &)>;

struct Problem {
    std::vector<Expression> initial_state;
    Method method;
    Controls controls;
    VectorCallback function;
    VectorCallback jacobian;
    VectorCallback gradient;
    ScalarCallback objective;
};

struct Solution {
    Stop stop;
    std::vector<Expression> state;
    std::optional<Expression> residual;
    std::optional<Expression> gradient_norm;
    std::optional<Expression> objective;
    std::size_t iterations;
    std::size_t function_evaluations;
    std::size_t jacobian_evaluations;
    std::size_t objective_evaluations;
    std::size_t gradient_evaluations;
    std::uint32_t numeric_status;
};

/* Precision is positive and explicit, independent of Context's default.
 * Stored initial payloads are copied exactly; rational lowering and arithmetic
 * use precision. Frames and results carry precision without re-rounding copies.
 * Scientific stops return the last accepted state and its known diagnostics;
 * execution errors return Failure. Convergence is a local residual/gradient
 * stopping test, not a global optimum proof. Cancellation and budgets use Context. */
LMCAS_KERNEL_API Outcome<Solution> solve(
    const Problem &request, std::int64_t precision, Context &context);

} // namespace lmcas::optimization
