#pragma once

#include <array>
#include <functional>
#include <optional>

#include <lmcas/expression.hpp>

namespace lmcas::optimization {

enum class Method { Newton, Broyden, LBFGS, LevenbergMarquardt, GradientDescent };
enum class Stop {
    Converged, IterationLimit, LineSearchFailed, SingularJacobian, RoundoffLimit,
    Stagnation, NumericalFailure
};

/** Tolerances satisfy absolute >= 0 and 0 <= relative < 1. maximum_iterations
 * counts accepted updates and must be positive. maximum_trials is positive for
 * minimization and LM; lbfgs_memory is positive for LBFGS, and initial_damping
 * is finite and positive for LM. Other method-specific controls are unused.
 * Iteration and trial limits default to Budget::unlimited. Optional LM bounds
 * are finite state-sized vectors containing the initial state in the closed
 * box. Empty vectors omit the corresponding side; equal bounds fix a variable. */
struct Controls {
    Expression absolute_tolerance;
    Expression relative_tolerance;
    std::size_t maximum_iterations = Budget::unlimited;
    std::size_t maximum_trials = Budget::unlimited;
    std::size_t lbfgs_memory = 0;
    std::optional<Expression> initial_damping = std::nullopt;
    std::vector<Expression> lower_bounds = {};
    std::vector<Expression> upper_bounds = {};
};

/** Frames own immutable values and may outlive the callback and Context.
 * For n parameters LM infers m>0 from the first residual vector. Later
 * residuals must have m entries and Jacobians m*n row-major entries.
 * For root methods m=n. Gradients have n entries. All outputs must be finite real values.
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

/** LM minimizes ||r||²/2. gradient_norm excludes components whose descent
 * points outside active bounds. step_rank is the numerical rank of the last
 * attempted free-variable model, zero before any step. */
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
    std::size_t residual_count;
    std::size_t step_rank;
    std::size_t rejected_trials;
};

/** Precision is positive and explicit, independent of Context's default.
 * Stored initial payloads are copied exactly; rational lowering and arithmetic
 * use precision. Frames and results carry precision without re-rounding copies.
 * Scientific stops return the last accepted state and its known diagnostics;
 * execution errors return Failure. Convergence is a local residual/gradient
 * stopping test, not a global optimum proof. Cancellation and budgets use Context. */
LMCAS_KERNEL_API Outcome<Solution> solve(
    const Problem &request, std::int64_t precision, Context &context);

struct LinearOptimum {
    Expression value;
    std::vector<Expression> point;
};

/** Maximize c*x under A*x <= b, with unrestricted real or integer variables
 * and exact rational coefficients. A is row-major with b.size() rows.
 * Infeasibility gives an empty result. An unbounded objective gives positive
 * infinity and a feasible point; otherwise point is one maximizer. */
LMCAS_KERNEL_API Outcome<std::optional<LinearOptimum>> maximize_linear(
    const std::vector<Expression> &c, const std::vector<Expression> &a,
    const std::vector<Expression> &b, NumberDomain domain, Context &context);

struct HalfPlane { Expression x, y, bound; };
struct LinearMaximum {
    Expression value;
    std::vector<std::array<Expression, 2>> points;
};

/** Maximize objective[0]*x + objective[1]*y over a bounded intersection
 * of closed half-planes a*x + b*y <= bound. All coefficients are exact
 * rational numbers. Reals returns vertices whose convex hull is the full
 * maximizing face; Integers returns every maximizing lattice point.
 * Empty result means infeasible. Unbounded regions are outside the domain. */
LMCAS_KERNEL_API Outcome<std::optional<LinearMaximum>> maximize_linear(
    const std::array<Expression, 2> &objective, const std::vector<HalfPlane> &constraints,
    NumberDomain domain, Context &context);

} // namespace lmcas::optimization
