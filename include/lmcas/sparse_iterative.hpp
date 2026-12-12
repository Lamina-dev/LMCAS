#pragma once

#include <lmcas/sparse.hpp>

namespace lmcas::sparse {

enum class IterativeMethod { CG, BiCGStab, GMRES, MINRES, LSQR };
enum class Preconditioner { None, Jacobi, ILU0, ILUT };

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
};

/* CG requires a symmetric positive-definite operator; MINRES requires symmetry.
 * Matrix-free and LSQR requests use None. Explicit MINRES accepts None or positive
 * Jacobi. Other explicit methods accept all four preconditioners. Iteration/basis
 * exhaustion returns the last candidate with converged=false. Residual diagnostics
 * describe the returned target-rounded solution and have numerical accuracy.
 * Callback/domain/resource failures use Outcome; successful values own their data. */
LMCAS_KERNEL_API Outcome<IterativeResult> iterative_solve(const Matrix &matrix,
    const IterativeProblem &problem, std::int64_t precision, Context &context);
LMCAS_KERNEL_API Outcome<IterativeResult> iterative_solve(const LinearOperator &operation,
    const IterativeProblem &problem, std::int64_t precision, Context &context);

} // namespace lmcas::sparse
