#pragma once

#include <lmcas/sparse.hpp>

namespace lmcas::sparse {

enum class IterativeMethod { CG, BiCGStab, GMRES, MINRES, LSQR, LSMR };
enum class IterativeTermination { Residual, Stationary, IterationLimit, Stagnation, Breakdown, PrecisionLimit };
enum class Preconditioner { None, Jacobi, ILU0, ILUT };

inline const char *termination_name(IterativeTermination reason) noexcept {
    switch (reason) {
    case IterativeTermination::Residual: return "residual";
    case IterativeTermination::Stationary: return "stationary";
    case IterativeTermination::IterationLimit: return "iteration_limit";
    case IterativeTermination::Stagnation: return "stagnation";
    case IterativeTermination::Breakdown: return "breakdown";
    case IterativeTermination::PrecisionLimit: return "precision_limit";
    }
    return "unknown";
}

struct IterativeOptions {
    Expression absolute_tolerance;
    Expression relative_tolerance;
    std::size_t maximum_iterations = Budget::unlimited;
    std::size_t restart;
    Preconditioner preconditioner;
    Expression drop_tolerance;
    std::size_t maximum_fill;
};

/* Tolerance defaults are exact values; iterations default to Budget::unlimited.
 * Explicit iteration limits must be positive. Each numerical solve separately
 * requires explicit positive working precision. */
LMCAS_KERNEL_API Outcome<IterativeOptions> default_options(std::size_t problem_size, Context &context);

struct IterativeProblem {
    IterativeMethod method;
    Expression rhs;
    IterativeOptions options;
    std::optional<Expression> initial_guess{};
};

/* The callback receives an immutable vector and may retain an Expression copy.
 * The caller keeps user and the callbacks alive throughout the synchronous solve.
 * Both directions return vectors with the declared corresponding dimensions. */
using OperatorCallback = Outcome<Expression> (*)(const Expression &input, Context &context, void *user);
struct LinearOperator {
    std::size_t rows;
    std::size_t columns;
    OperatorCallback forward;
    OperatorCallback transpose;
    void *user;
};

struct IterativeResult {
    Expression solution;
    bool converged;
    std::size_t iterations;
    Expression initial_residual_norm;
    Expression final_residual_norm;
    std::uint32_t numeric_status;
    IterativeTermination termination;
    Expression solution_norm;
    std::optional<Expression> normal_residual_norm;
    std::optional<Expression> operator_norm_estimate;
    std::optional<Expression> condition_estimate;
};

/** CG requires a symmetric positive-definite operator; MINRES requires symmetry.
 * Matrix-free, LSQR and LSMR requests use None. Explicit MINRES also accepts
 * positive Jacobi. Other explicit methods accept all four preconditioners.
 * LSQR and LSMR accept rectangular operators with a transpose and seek the
 * minimum-norm least-squares correction to the initial guess (zero by default).
 * Only these methods return ||A^T(b-Ax)|| and, after a step, projected Frobenius
 * norm and condition estimates, not rank certificates. Norms and convergence
 * refer to the returned rounded solution. Only Residual and Stationary converge.
 * Callback/domain/resource failures use Outcome; successful values own their data. */
LMCAS_KERNEL_API Outcome<IterativeResult> iterative_solve(const Matrix &matrix,
    const IterativeProblem &problem, std::int64_t precision, Context &context);
LMCAS_KERNEL_API Outcome<IterativeResult> iterative_solve(const LinearOperator &operation,
    const IterativeProblem &problem, std::int64_t precision, Context &context);

} // namespace lmcas::sparse
