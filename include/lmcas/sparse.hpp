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
    LMCAS_KERNEL_API std::size_t stored_entries() const noexcept;
    LMCAS_KERNEL_API std::int64_t precision() const noexcept;
private:
    explicit Matrix(std::shared_ptr<const detail::SparseData> data) noexcept : data_(std::move(data)) {}
    friend struct detail::SparseAccess;
    std::shared_ptr<const detail::SparseData> data_;
};

struct Triplet { std::size_t row, column; Expression value; };
enum class DirectMethod { LU, Cholesky };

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

/* Arithmetic requires proved finite real entries. Empty optional means a
 * premise is undecided. Stored operands are lifted exactly and outputs are
 * rounded once at the highest participating precision; exact inputs stay exact. */
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> add(const Matrix &left, const Matrix &right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> subtract(const Matrix &left, const Matrix &right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> multiply(const Matrix &left, const Matrix &right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Matrix>> scale(const Matrix &value, Expression factor, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multiply(const Matrix &left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> norm(const Matrix &value, Context &context);
/* LU uses exact nonzero pivoting. Cholesky uses square-root-free LDL^T with
 * strictly positive pivots. Neither method uses a numerical singularity cutoff. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> solve(const Matrix &value, Expression right,
    DirectMethod method, Context &context);
LMCAS_KERNEL_API bool same_structure(const Matrix &left, const Matrix &right) noexcept;
LMCAS_KERNEL_API std::uint64_t structural_hash(const Matrix &value) noexcept;

} // namespace sparse
} // namespace lmcas
