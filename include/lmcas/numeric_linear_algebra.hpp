#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::decomposition {

struct SVDResult {
    Expression left;
    Expression singular_values;
    Expression right_transpose;
    std::size_t iterations;
    std::uint32_t numeric_status;
};

enum class EigenKind { Symmetric, General };
struct EigenResult {
    Expression values;
    std::optional<Expression> vectors;
    std::size_t iterations;
    std::uint32_t numeric_status;
};

/* Scaling and squaring for nonempty finite real or complex square matrices.
 * Precision is in decimal digits. Forward accuracy depends on conditioning. */
LMCAS_KERNEL_API Outcome<Expression> expm(Expression matrix, std::int64_t precision, Context &context);

/* Explicit numerical tasks on finite real matrices. Precision and iteration
 * limits are positive. Guarded Decimal work precedes final output rounding;
 * accuracy depends on conditioning. Exhausted iterations return Nonconvergence.
 * Existing linear_algebra rank and elimination tasks retain their exact contract.
 * Inputs preserve their stored payloads and all outputs own immutable graphs. */
LMCAS_KERNEL_API Outcome<SVDResult> svd(Expression matrix, std::size_t maximum_sweeps,
    std::int64_t precision, Context &context);
/* Symmetric values are ascending with orthogonal vector columns. General values
 * can be complex; repeated or defective spectra may have dependent vectors.
 * Values-only requests use the same eigenvalue algorithm and omit the matrix. */
LMCAS_KERNEL_API Outcome<EigenResult> eigen(Expression matrix, EigenKind kind, bool vectors,
    std::size_t maximum_iterations, std::int64_t precision, Context &context);

struct QZResult {
    Expression s;
    Expression t;
    Expression q;
    Expression z;
    std::size_t iterations;
    std::uint32_t numeric_status;
};
/* A=Q*S*Z^T, B=Q*T*Z^T for equal-sized real square matrices, including
 * singular B. S is quasi-triangular, T triangular, Q and Z orthogonal. */
LMCAS_KERNEL_API Outcome<QZResult> qz(Expression a, Expression b,
    std::size_t maximum_iterations, std::int64_t precision, Context &context);
/* Positive tolerance is an absolute strict singular-value cutoff. A finite
 * nonpositive tolerance selects max(rows,cols)*10^(1-precision)*sigma_max.
 * These projections use guarded factors before final rounding. Effective rank
 * describes this cutoff; pseudoinverse accuracy also depends on discarded values. */
LMCAS_KERNEL_API Outcome<Expression> pseudoinverse(Expression matrix, Expression tolerance,
    std::size_t maximum_sweeps, std::int64_t precision, Context &context);
LMCAS_KERNEL_API Outcome<std::size_t> effective_rank(Expression matrix, Expression tolerance,
    std::size_t maximum_sweeps, std::int64_t precision, Context &context);

} // namespace lmcas::decomposition
