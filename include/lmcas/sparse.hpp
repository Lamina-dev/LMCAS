#pragma once

#include <lmcas/expression.hpp>

namespace lmcas {
namespace detail { struct SparseData; struct SparseAccess; }
namespace sparse {

/* Canonical CSR with retained explicit zeros. Copies share immutable storage;
 * checked tasks reject moved-from owners. */
class Matrix {
public:
    Matrix(const Matrix &) noexcept = default;
    Matrix(Matrix &&) noexcept = default;
    Matrix &operator=(const Matrix &) noexcept = default;
    Matrix &operator=(Matrix &&) noexcept = default;
    ~Matrix() = default;
    explicit operator bool() const noexcept { return static_cast<bool>(data_); }
    LMCAS_KERNEL_API std::size_t rows() const noexcept;
    LMCAS_KERNEL_API std::size_t columns() const noexcept;
    /** Structural count, including explicit zeros and cancelled duplicates. */
    LMCAS_KERNEL_API std::size_t stored_entries() const noexcept;
    LMCAS_KERNEL_API std::int64_t precision() const noexcept;
private:
    explicit Matrix(std::shared_ptr<const detail::SparseData> data) noexcept : data_(std::move(data)) {}
    friend struct detail::SparseAccess;
    std::shared_ptr<const detail::SparseData> data_;
};

struct Triplet { std::size_t row, column; Expression value; };
enum class DirectMethod { LU, Cholesky, QR };
struct LUFactorization { Matrix permutation, lower, upper; };
struct QRFactorization { Matrix orthogonal, upper; };
struct SVDResult {
    Matrix left;
    Expression singular_values;
    Matrix right_transpose;
    std::size_t iterations;
};
enum class Spectrum { LargestAlgebraic, SmallestAlgebraic, LargestMagnitude };
struct EigenResult {
    Expression values, vectors, residual_norms;
    std::size_t iterations;
};
struct Diagnostics {
    std::size_t effective_rank;
    Expression cutoff;
    Expression condition_number;
};

/* Duplicate coordinates are combined stably using exact stored values, then
 * rounded once at the coordinate's highest precision. Unique entries retain
 * their scalar graph and metadata. Dimensions must be positive. Unresolved
 * duplicate stored values produce an empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> from_triplets(std::size_t rows, std::size_t columns,
    std::vector<Triplet> entries, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> from_dense(Expression value, Expression epsilon, Context &context);
LMCAS_KERNEL_API Outcome<Expression> to_dense(const Matrix &value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> diagonal(const Matrix &value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> element_at(const Matrix &value, std::size_t row, std::size_t column, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Triplet>> triplets(const Matrix &value, Context &context);
LMCAS_KERNEL_API Outcome<Matrix> transpose(const Matrix &value, Context &context);
/** Count mathematical nonzeros; empty when an entry's zero test is undecided. */
LMCAS_KERNEL_API Outcome<std::optional<std::size_t>> nonzero_count(const Matrix &value, Context &context);

/* Arithmetic requires proved finite real entries. Empty optional means a
 * premise is undecided. Stored operands are lifted exactly and outputs are
 * rounded once at the highest participating precision; exact inputs stay exact. */
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> add(const Matrix &left, const Matrix &right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> subtract(const Matrix &left, const Matrix &right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> multiply(const Matrix &left, const Matrix &right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> scale(const Matrix &value, Expression factor, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multiply(const Matrix &left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> norm(const Matrix &value, Context &context);
/** Square P A = L U with unit lower diagonal, including singular matrices. */
LMCAS_KERNEL_API Outcome<std::optional<LUFactorization>> lu(const Matrix &value, Context &context);
/** Rank of the exact stored values. Empty if a pivot cannot be decided. */
LMCAS_KERNEL_API Outcome<std::optional<std::size_t>> rank(const Matrix &value, Context &context);
/** Rank-sized Q R = A. Q has orthonormal columns; positive leading entries
 * of R advance strictly by column. At rank zero Q is e_1 and R is one zero row. */
LMCAS_KERNEL_API Outcome<std::optional<QRFactorization>> qr(const Matrix &value, Context &context);
/** Thin numerical U diag(s) V^T on finite real inputs, s descending.
 * Sweeps and decimal precision must be positive. Exhaustion is Nonconvergence.
 * Only actual fill is stored; singular vectors need not be sparse. */
LMCAS_KERNEL_API Outcome<SVDResult> svd(const Matrix &value, std::size_t maximum_sweeps,
    std::int64_t precision, Context &context);
/** Extremal Ritz pairs for a finite real symmetric matrix, 0 < count < n.
 * Order is descending (LA), ascending (SA), or descending magnitude (LM).
 * Columns are orthonormal up to rounding; a cut through a multiple eigenvalue
 * selects a subspace. Residuals are ||A v - lambda v||_2 for the returned pairs.
 * The iteration limit counts block Krylov steps. Exhaustion is Nonconvergence.
 * Residuals measure backward error, not a certificate of spectral ordering. */
LMCAS_KERNEL_API Outcome<EigenResult> eigsh(const Matrix &value, std::size_t count,
    Spectrum which, std::size_t maximum_iterations, std::int64_t precision, Context &context);
/** Nearest to finite real sigma, in increasing distance (larger value first
 * on ties). A shift in the spectrum includes its eigenspace up to count. */
LMCAS_KERNEL_API Outcome<EigenResult> eigsh(const Matrix &value, std::size_t count,
    Expression sigma, std::size_t maximum_iterations, std::int64_t precision, Context &context);
/** Count singular values strictly above a positive absolute tolerance, or
 * max(m,n) 10^(1-precision) sigma_max for nonpositive tolerance. The numerical
 * 2-norm condition number is +infinity at deficient effective rank. */
LMCAS_KERNEL_API Outcome<Diagnostics> diagnostics(const Matrix &value, Expression tolerance,
    std::size_t maximum_sweeps, std::int64_t precision, Context &context);
/** Solve with supplied factors, not the original matrix. Only active triangles
 * participate; unit lower diagonals are implicit. P and Q are trusted. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> lu_solve(const LUFactorization &factor,
    Expression right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> qr_solve(const QRFactorization &factor,
    Expression right, Context &context);
/** Vector or matrix RHS. LU uses exact nonzero pivots; Cholesky requires SPD.
 * QR returns the minimum-norm least-squares solution at any rank without
 * forming normal equations. No method uses a numerical singularity cutoff. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> solve(const Matrix &value, Expression right,
    DirectMethod method, Context &context);
LMCAS_KERNEL_API bool same_structure(const Matrix &left, const Matrix &right) noexcept;
LMCAS_KERNEL_API std::uint64_t structural_hash(const Matrix &value) noexcept;

} // namespace sparse
} // namespace lmcas
