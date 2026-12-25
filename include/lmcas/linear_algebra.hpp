#pragma once

#include <lmcas/semantics.hpp>
#include <variant>

namespace lmcas::linear_algebra {

/* Empty results mean a required finiteness, pivot or final numeric evaluation is undecided.
 * Nonfinite coefficients are Domain errors; incompatible shapes are InvalidArgument.
 * Matrices are explicit row-major graphs, including zero-sized shapes.
 *
 * Approximate numeric inputs denote their exact stored values, not intervals
 * for unknown true quantities. Arithmetic and pivot/consistency proofs are
 * exact; final components round once at the highest participating precision.
 * Exact inputs stay exact. Still-symbolic components retain a RoundResult boundary,
 * which evaluates its exact body before the single final rounding.
 * Rounded solutions and bases are approximations, not exact residual certificates;
 * rank and consistency describe the unrounded stored-value problem. No tolerance or rounded
 * elimination fallback is used when exact work exhausts the Context budget. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> multiply(Expression left, Expression right, Context &context);
/* Structural transpose preserves entries and their individual precision metadata. */
LMCAS_KERNEL_API Outcome<Expression> transpose(Expression matrix, Context &context);
/* Conjugate transpose uses scalar conjugation and the final-rounding rule above. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> adjoint(Expression matrix, Context &context);
/* Structural constructors preserve diagonal entries and their individual metadata.
 * Empty vectors and size zero produce the explicit 0-by-0 matrix. */
LMCAS_KERNEL_API Outcome<Expression> identity(std::size_t size, Context &context);
LMCAS_KERNEL_API Outcome<Expression> diagonal(Expression entries, Context &context);
/* All int64 exponents are supported. Zero ignores the entries and returns exact I;
 * negative exponents require invertibility. Intermediate powers are never rounded. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> integer_power(
    Expression matrix, std::int64_t exponent, Context &context);
/** A^n for a scalar n proved to be a nonnegative integer. Symbolic powers
 * use the exact spectrum; a zero eigenvalue retains the n=0 case. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> natural_power(
    Expression matrix, Expression exponent, Context &context);
/** exp(t A) for a square matrix and finite scalar t. Unresolved spectral
 * collisions give no result, never an implicit distinct-root assumption. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> exponential(
    Expression matrix, Expression t, Context &context);
enum class Elementwise { Add, Subtract, Multiply, Divide, Power };
/* Equal vector/matrix shapes or scalar broadcasting on either side. Operand order
 * is retained; defined scalar operations determine the domain, including powers.
 * All result entries round once at the highest participating input precision. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> elementwise(
    Expression left, Expression right, Elementwise operation, Context &context);
struct ProductCheck {
    Expression exact_residual;
    semantics::Proof zero_residual;
};
/* Certifies the actual stored-value problem left*right=expected. The diagnostic
 * residual stays exact, so rounding cannot conceal a nonzero solution/basis error. */
LMCAS_KERNEL_API Outcome<std::optional<ProductCheck>> check_product(
    Expression left, Expression right, Expression expected, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> determinant(Expression matrix, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> inverse(Expression matrix, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<std::size_t>> rank(Expression matrix, Context &context);
struct RankCase {
    std::size_t rank;
    std::vector<semantics::Condition> conditions;
};
/* Split undecided pivots into zero/nonzero cases, retaining entry domains.
 * A single unconditional case gives the ordinary stored-value rank. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<RankCase>>> rank_cases(Expression matrix, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> rref(Expression matrix, Context &context);
struct RowReduction {
    Expression matrix;
    std::vector<std::size_t> pivot_columns;
};
/** Reduced row echelon form and its zero-based pivot columns. Pivot
 * selection uses the unrounded stored entries. */
LMCAS_KERNEL_API Outcome<std::optional<RowReduction>> rref_with_pivots(Expression matrix, Context &context);
/* Basis vectors are columns; full column rank produces an n-by-zero matrix. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> nullspace(Expression matrix, Context &context);
struct SmithForm {
    Expression diagonal;
    Expression left;
    Expression right;
};
/** D = U A V over the integers. U and V are unimodular; the positive
 * diagonal entries of D form a divisibility chain followed by zeros.
 * Integral stored values are used exactly and the factors are never rounded. */
LMCAS_KERNEL_API Outcome<std::optional<SmithForm>> smith(Expression matrix, Context &context);
struct HermiteForm {
    Expression echelon;
    Expression left;
};
/** Row Hermite form H = U A. U is unimodular. Pivots are positive,
 * entries above a pivot lie in [0,pivot), and zero rows come last. */
LMCAS_KERNEL_API Outcome<std::optional<HermiteForm>> hermite(Expression matrix, Context &context);
/* Trace uses diagonal precision. Trace, Kronecker products and norms accept
 * defined entries; extended-real entries follow the corresponding scalar operations. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> trace(Expression matrix, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> kronecker(Expression left, Expression right, Context &context);
enum class Norm { Frobenius, One, Infinity };
LMCAS_KERNEL_API Outcome<std::optional<Expression>> norm(Expression matrix, Norm kind, Context &context);
struct LUFactorization {
    Expression permutation;
    Expression lower;
    Expression upper;
};
/* P*A=L*U; L has unit diagonal. Exact zero columns permit singular factorizations.
 * Approximate factors follow the same final-rounding rule as solve/inverse. */
LMCAS_KERNEL_API Outcome<std::optional<LUFactorization>> lu(Expression matrix, Context &context);
struct QRFactorization {
    Expression orthogonal;
    Expression upper;
};
/* Thin real QR: Q^T Q=I and Q R=A. Wide or rank-deficient inputs are undecided.
 * Orthogonalization uses exact stored values before final component rounding. */
LMCAS_KERNEL_API Outcome<std::optional<QRFactorization>> qr(Expression matrix, Context &context);
/* Real SPD factorization A=L L^T with positive diagonal. Proven nonsymmetry
 * or nonpositive pivots are Domain errors; unproved premises are undecided. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> cholesky(Expression matrix, Context &context);
/* Moore-Penrose inverse, of shape n-by-m, including empty and deficient matrices.
 * Exact full-rank factorization and all four Penrose identities precede one final
 * rounding. No singular-value cutoff is used; unproved pivots are undecided. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> pseudoinverse(Expression matrix, Context &context);

/* Exactly n eigenvalues, including algebraic multiplicities. Triangular spectra
 * retain diagonal order. Quadratic spectra admit finite symbolic and complex
 * coefficients; higher rational degrees use the exact complex root owner. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> eigenvalues(Expression matrix, Context &context);
struct Eigenspace {
    Expression eigenvalue;
    std::size_t algebraic_multiplicity;
    Expression basis;
    std::vector<semantics::Condition> conditions;
};
/* One space per distinct eigenvalue on each applicable branch, in order of
 * first occurrence. Unit columns span the kernel; their count is the geometric
 * multiplicity. Quadratic collisions and pivot strata carry their premises.
 * Grouping and normalization precede any final rounding. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<Eigenspace>>> eigenspaces(Expression matrix, Context &context);
struct JordanForm {
    Expression basis;
    Expression form;
};
/* A P=P J, with generalized eigenvectors in the columns of P=basis and
 * unit superdiagonals in J=form. Blocks follow first occurrence of each
 * eigenvalue, longest first. Undecided collisions or pivots give no result. */
LMCAS_KERNEL_API Outcome<std::optional<JordanForm>> jordan(Expression matrix, Context &context);
/** Whether the square matrix is diagonalizable over the complex numbers.
 * Undecided eigenvalue collisions or eigenspace dimensions give no result. */
LMCAS_KERNEL_API Outcome<std::optional<bool>> diagonalizable(Expression matrix, Context &context);
struct PrincipalComponent {
    Expression directions;
    Expression variance_ratio;
};
/** Leading principal component of a real symmetric covariance matrix with
 * positive trace. On ties the columns span the full leading eigenspace;
 * the variance ratio is for any one unit direction in that space. */
LMCAS_KERNEL_API Outcome<std::optional<PrincipalComponent>> leading_principal_component(
    Expression covariance, Context &context);
enum class QuadraticClassification {
    PositiveDefinite, NegativeDefinite, PositiveSemidefinite, NegativeSemidefinite, Indefinite
};
/* Real symmetric square forms, classified by exact congruence, without a tolerance.
 * Proven nonsymmetry is Domain. Unproved signs or symmetry are undecided.
 * The nonempty zero form is PositiveSemidefinite; the empty form is undecided. */
LMCAS_KERNEL_API Outcome<std::optional<QuadraticClassification>> classify_quadratic_form(
    Expression matrix, Context &context);
struct PositiveDefinitenessRegions {
    Expression definite;
    Expression singular_semidefinite;
    std::vector<semantics::Condition> conditions;
};
/** Parameter intervals where a real symmetric matrix is positive definite
 * or singular positive semidefinite. The parameter ranges over the reals;
 * unsupported coefficient inequalities give no result. */
LMCAS_KERNEL_API Outcome<std::optional<PositiveDefinitenessRegions>> positive_definiteness_regions(
    Expression matrix, Expression parameter, Context &context);
/* Vectors are columns. Proven dependent columns are removed. Generic real
 * branches retain all input-domain and positive squared-norm premises. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> gram_schmidt(
    Expression column_vectors, bool normalize, Context &context);
/* f=x^T A x in the listed distinct Symbols. Coefficients may be symbolic;
 * their domain premises accompany A. Nonhomogeneous/nonpolynomial inputs are undecided. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> quadratic_form_matrix(
    Expression expression, const std::vector<Expression> &variables, Context &context);

struct UniqueSolution { Expression values; };
struct ParametricSolution {
    Expression particular;
    Expression basis;
    std::vector<std::size_t> free_columns;
};
struct InconsistentSolution {};
using LinearSolution = std::variant<UniqueSolution, ParametricSolution, InconsistentSolution>;

/* rhs is a vector or one-column matrix. Solution values are vectors. */
LMCAS_KERNEL_API Outcome<std::optional<LinearSolution>> solve(Expression coefficients, Expression rhs, Context &context);
/* Square A and matrix right-hand sides: solve_left(A, B) solves A X = B;
 * solve_right(B, A) solves X A = B. Singular A is Domain. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> solve_left(Expression coefficients, Expression rhs, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> solve_right(Expression rhs, Expression coefficients, Context &context);
/** Solve A X = B (or X A = B when right), using I when B is omitted.
 * Retains unresolved entry domains and det(A) != 0 as premises. A proved
 * singular coefficient matrix is a domain error, not a conditional result. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> solve_square(
    Expression coefficients, std::optional<Expression> rhs, bool right, Context &context);
/* Vector or matrix rhs; the result retains its kind and number of columns.
 * Only the active triangle participates; unit mode never reads stored diagonals.
 * A proved zero nonunit diagonal is Domain, an unproved pivot is undecided. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> solve_triangular(
    Expression coefficients, Expression rhs, bool upper, bool unit_diagonal, Context &context);
/* Minimum-norm least-squares solution for any m-by-n A, including deficient
 * and empty matrices. Each column satisfies A* (A X - B) = 0 and is orthogonal
 * to ker(A) before final rounding. Retains the RHS kind and column count. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> least_squares(
    Expression coefficients, Expression rhs, Context &context);
/* Factors follow the producer contracts P A=L U, Q R=A, and A=L L^T.
 * Solves use the supplied stored factors, not the original unrounded matrix.
 * LU's unit lower diagonal and inactive halves are ignored; QR uses thin real Q
 * and upper R; Cholesky uses only the real lower triangle. Factor provenance and
 * orthogonality are the caller's responsibility, not re-certified here. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> lu_solve(
    const LUFactorization &factor, Expression rhs, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> qr_solve(
    const QRFactorization &factor, Expression rhs, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> cholesky_solve(
    Expression lower, Expression rhs, Context &context);
/* Historical sign convention: det(matrix - variable * I), not det(variable * I - matrix).
 * Coefficients are computed exactly, then rounded individually at the final boundary. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> characteristic_polynomial(Expression matrix, Expression variable,
                                                                            Context &context);
/** Monic least-degree polynomial annihilating the stored matrix. The
 * indeterminate must be a symbol independent of the entries. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> minimal_polynomial(
    Expression matrix, Expression variable, Context &context);
/* Angles and scale factors must be finite real scalars. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> rotation(Expression angle, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> reflection(Expression angle, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> scaling(Expression sx, Expression sy, Context &context);

} // namespace lmcas::linear_algebra
