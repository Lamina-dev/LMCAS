#include <lmcas/linear_algebra.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/inequalities.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>

#include "core/expression_internal.hpp"
#include "equations/parametric_roots.hpp"
#include "semantics/internal.hpp"
#include "semantics/real_order.hpp"
#include "semantics/scope.hpp"

#include <array>

namespace lmcas::linear_algebra {
namespace {
using detail::Execution;
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;

struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

struct Entries {
    std::size_t rows;
    std::size_t cols;
    std::vector<Expression> values;
    Expression &at(std::size_t row, std::size_t col) { return values[row * cols + col]; }
    const Expression &at(std::size_t row, std::size_t col) const { return values[row * cols + col]; }
};
enum class Reduction { Reduced, Echelon, RankCases, Eigenbasis };
struct Elimination {
    Entries matrix;
    std::vector<std::size_t> pivots;
    std::size_t swaps;
    std::optional<std::size_t> split_column{};
};
struct OrthogonalColumns {
    Entries vectors;
    std::vector<Expression> squares;
};

class MatrixWork {
public:
    explicit MatrixWork(Context &context)
        : execution_(context), zero_(take(integer(0, context))), one_(take(integer(1, context))) {}

    void step() { take(execution_.step()); }
    Context &context() { return execution_.context(); }
    const Expression &zero() const { return zero_; }
    const Expression &one() const { return one_; }

    std::size_t sum(std::size_t a, std::size_t b) {
        step();
        if (a > std::numeric_limits<std::size_t>::max() - b)
            throw Failure{ErrorCode::ResourceLimit, "matrix dimension overflow"};
        return a + b;
    }
    std::size_t dimension_product(std::size_t rows, std::size_t cols) {
        step();
        if (cols != 0 && rows > std::numeric_limits<std::size_t>::max() / cols)
            throw Failure{ErrorCode::ResourceLimit, "matrix dimension overflow"};
        return rows * cols;
    }
    std::size_t count(std::size_t rows, std::size_t cols) {
        const auto result = dimension_product(rows, cols);
        take(execution_.terms(result));
        take(execution_.nodes(sum(result, 1)));
        return result;
    }
    Shape shape(const Expression &value, bool square = false, bool measure = true) {
        if (measure) take(detail::measure(value, execution_));
        else if (!value) throw Failure{ErrorCode::InvalidArgument, "invalid matrix"};
        const auto dimensions = value.shape();
        if (!dimensions) throw Unresolved{};
        if (dimensions->kind != ShapeKind::Matrix || (square && dimensions->rows != dimensions->cols))
            throw Failure{ErrorCode::InvalidArgument, "operation requires an explicit matrix of compatible shape", 0, 0, FailureReason::DimensionMismatch};
        if (value.kind() != Kind::Matrix) throw Unresolved{};
        return *dimensions;
    }
    Shape right_shape(const Expression &value, std::size_t rows) {
        take(detail::measure(value, execution_));
        const auto dimensions = value.shape();
        if (!dimensions) throw Unresolved{};
        if ((dimensions->kind != ShapeKind::Vector && dimensions->kind != ShapeKind::Matrix) ||
            dimensions->rows != rows)
            throw Failure{ErrorCode::InvalidArgument, "linear system right hand side has incompatible shape", 0, 0, FailureReason::DimensionMismatch};
        if (value.kind() != Kind::Vector && value.kind() != Kind::Matrix) throw Unresolved{};
        return *dimensions;
    }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution_));
        if (!value.shape()) throw Unresolved{};
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "matrix parameter must be scalar"};
    }
    void require(const Expression &value, Property property, FailureReason reason = FailureReason::None) {
        const auto verdict = take(semantics::query(value, property, context())).verdict();
        if (verdict == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "matrix coefficient is outside its domain", 0, 0, reason};
        if (verdict == Verdict::Undetermined) throw Unresolved{};
    }
    Expression simplified(Expression value) {
        auto result = take(semantics::simplify(value, context()));
        if (result.kind() == semantics::ResultKind::Value) return result.expression();
        return value;
    }
    Expression arithmetic(Kind kind, Expression left, Expression right) {
        auto value = take(detail::binary(kind, std::move(left), std::move(right), execution_));
        if (detail::number(value)) return value;
        return simplified(std::move(value));
    }
    Expression negative(Expression value) {
        return simplified(take(negate(std::move(value), context())));
    }
    Verdict nonzero(const Expression &value) {
        step();
        auto verdict = take(semantics::query(value, Property::Nonzero, context())).verdict();
        if (verdict != Verdict::Undetermined) return verdict;
        if (take(semantics::equivalent(value, zero_, context())).verdict() == Verdict::Proven)
            return Verdict::Disproven;
        auto expanded = take(algebra::expand(value, context()));
        if (expanded.kind() == semantics::ResultKind::Value)
            return take(semantics::query(expanded.expression(), Property::Nonzero, context())).verdict();
        return Verdict::Undetermined;
    }
    Entries entries(const Expression &value, Property domain = Property::Finite) {
        const auto dimensions = value.shape();
        if (!dimensions) throw Unresolved{};
        Entries result{dimensions->rows, dimensions->cols, {}};
        result.values.reserve(count(result.rows, result.cols));
        bool unknown = false;
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            step();
            auto entry = take(value.child(i));
            const auto admitted = take(semantics::query(entry, domain, context())).verdict();
            if (admitted == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "matrix entry is outside the operation domain"};
            unknown = unknown || admitted == Verdict::Undetermined;
            result.values.push_back(std::move(entry));
        }
        if (unknown) throw Unresolved{};
        for (auto &entry : result.values) {
            step();
            entry = exact_entry(std::move(entry));
        }
        return result;
    }
    Expression output(Entries entries) {
        return take(matrix(entries.rows, entries.cols, std::move(entries.values), context()));
    }
    Expression finish(Expression value) {
        if (precision_ == 0) return value;
        if (value.kind() != Kind::Matrix && value.kind() != Kind::Vector)
            return take(detail::round_result(std::move(value), precision_, execution_));
        std::vector<Expression> children;
        count(value.child_count(), 1);
        children.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            step();
            children.push_back(take(detail::round_result(take(value.child(i)), precision_, execution_)));
        }
        return value.kind() == Kind::Vector ? take(vector(std::move(children), context())) :
            take(matrix(value.shape()->rows, value.shape()->cols, std::move(children), context()));
    }
    Expression finish(Entries entries, bool column, std::int64_t participating_precision = 0) {
        const auto precision = std::max(precision_, participating_precision);
        if (precision != 0)
            for (auto &entry : entries.values) {
                step();
                entry = take(detail::round_result(std::move(entry), precision, execution_));
            }
        return column ? take(vector(std::move(entries.values), context())) : output(std::move(entries));
    }
    LinearSolution finish(LinearSolution value) {
        if (auto *unique = std::get_if<UniqueSolution>(&value)) unique->values = finish(std::move(unique->values));
        else if (auto *parametric = std::get_if<ParametricSolution>(&value)) {
            parametric->particular = finish(std::move(parametric->particular));
            parametric->basis = finish(std::move(parametric->basis));
        }
        return value;
    }
    Entries blank(std::size_t rows, std::size_t cols) {
        const auto size = count(rows, cols);
        take(execution_.step(size));
        return Entries{rows, cols, std::vector<Expression>(size, zero_)};
    }
    Entries triangular_entries(const Expression &value, bool upper, bool unit,
                               Property domain = Property::Finite) {
        const auto n = value.shape()->rows;
        auto result = blank(n, n);
        for (std::size_t row = 0; row < n; ++row) {
            step();
            if (unit) result.at(row, row) = one_;
            const auto begin = upper ? row + static_cast<std::size_t>(unit) : 0;
            const auto end = upper ? n : row + static_cast<std::size_t>(!unit);
            for (std::size_t col = begin; col < end; ++col) {
                step();
                auto entry = take(value.child(row * n + col));
                require(entry, domain);
                result.at(row, col) = exact_entry(std::move(entry));
            }
        }
        return result;
    }
    Entries triangular_solve(const Entries &input, Entries rhs, bool upper, bool unit) {
        for (std::size_t index = 0; index < input.rows; ++index) {
            step();
            const auto row = upper ? input.rows - 1 - index : index;
            if (!unit) {
                const auto proof = nonzero(input.at(row, row));
                if (proof == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "singular triangular matrix", 0, 0, FailureReason::SingularMatrix};
                if (proof == Verdict::Undetermined) throw Unresolved{};
            }
            const auto begin = upper ? row + 1 : 0, end = upper ? input.rows : row;
            for (std::size_t col = 0; col < rhs.cols; ++col) {
                step();
                auto entry = std::move(rhs.at(row, col));
                for (std::size_t k = begin; k < end; ++k) {
                    step();
                    entry = arithmetic(Kind::Subtract, std::move(entry),
                        arithmetic(Kind::Multiply, input.at(row, k), rhs.at(k, col)));
                }
                rhs.at(row, col) = unit ? std::move(entry) :
                    arithmetic(Kind::Divide, std::move(entry), input.at(row, row));
            }
        }
        return rhs;
    }
    Entries adjoint(Entries input) {
        for (auto &entry : input.values) {
            step();
            entry = simplified(take(apply(Function::Conjugate, std::move(entry), context())));
        }
        return transpose(std::move(input));
    }
    Entries integer_power(Entries input, std::int64_t exponent) {
        if (exponent < 0) input = solve_columns(std::move(input));
        auto remaining = exponent < 0 ? std::uint64_t{0} - static_cast<std::uint64_t>(exponent) :
                                       static_cast<std::uint64_t>(exponent);
        // Seed with the first selected power instead of multiplying by identity.
        std::optional<Entries> result;
        while (remaining != 0) {
            step();
            if (remaining & 1) {
                if (remaining == 1 && !result) return input;
                result = result ? product(*result, input) : input;
            }
            remaining >>= 1;
            if (remaining != 0) input = product(input, input);
        }
        return std::move(*result);
    }

    Expression squared_magnitude(const Expression &value) {
        if (value.kind() == Kind::Complex) {
            const auto real = take(value.child(0)), imaginary = take(value.child(1));
            return arithmetic(Kind::Add, arithmetic(Kind::Multiply, real, real),
                              arithmetic(Kind::Multiply, imaginary, imaginary));
        }
        if (detail::number(value)) return arithmetic(Kind::Multiply, value, value);
        const auto absolute = simplified(take(apply(Function::Abs, value, context())));
        return arithmetic(Kind::Multiply, absolute, absolute);
    }
    Expression absolute(const Expression &value) {
        if (value.kind() == Kind::Complex)
            return simplified(take(apply(Function::Sqrt, squared_magnitude(value), context())));
        return simplified(take(apply(Function::Abs, value, context())));
    }
    Expression maximum(Expression left, Expression right) {
        if (detail::number(left) && detail::number(right))
            return take(numeric_compare(left, right, context())) >= 0 ? std::move(left) : std::move(right);
        // Absolute-value axis sums are real; max(a,b)=(a+b+abs(a-b))/2.
        auto difference = arithmetic(Kind::Subtract, left, right);
        auto sum = arithmetic(Kind::Add, std::move(left), std::move(right));
        return arithmetic(Kind::Divide, arithmetic(Kind::Add, std::move(sum), absolute(difference)),
                          take(integer(2, context())));
    }
    Expression norm(const Entries &input, Norm kind) {
        if (kind == Norm::Frobenius) {
            auto sum = zero_;
            for (const auto &entry : input.values) {
                step();
                sum = arithmetic(Kind::Add, std::move(sum), squared_magnitude(entry));
            }
            return simplified(take(apply(Function::Sqrt, std::move(sum), context())));
        }
        if (kind != Norm::One && kind != Norm::Infinity)
            throw Failure{ErrorCode::InvalidArgument, "unknown matrix norm"};
        if (input.values.empty()) return zero_;
        const bool columns = kind == Norm::One;
        const auto axes = columns ? input.cols : input.rows, entries = columns ? input.rows : input.cols;
        auto result = zero_;
        for (std::size_t axis = 0; axis < axes; ++axis) {
            step();
            auto sum = zero_;
            for (std::size_t i = 0; i < entries; ++i) {
                step();
                sum = arithmetic(Kind::Add, std::move(sum), absolute(columns ? input.at(i, axis) : input.at(axis, i)));
            }
            result = axis == 0 ? std::move(sum) : maximum(std::move(result), std::move(sum));
        }
        return result;
    }
    std::array<Entries, 3> lu(Entries upper) {
        const auto n = upper.rows;
        auto permutation = blank(n, n), lower = blank(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            step();
            permutation.at(i, i) = lower.at(i, i) = one_;
        }
        for (std::size_t col = 0; col < n; ++col) {
            step();
            bool elimination_needed = false;
            for (std::size_t row = col + 1; row < n; ++row) {
                step();
                if (nonzero(upper.at(row, col)) != Verdict::Disproven) {
                    elimination_needed = true;
                    break;
                }
            }
            if (!elimination_needed) continue;
            std::size_t pivot = n;
            for (std::size_t row = col; row < n; ++row) {
                step();
                if (nonzero(upper.at(row, col)) == Verdict::Proven) {
                    pivot = row;
                    break;
                }
            }
            if (pivot == n) throw Unresolved{};
            if (pivot != col) {
                for (std::size_t j = 0; j < n; ++j) {
                    step();
                    std::swap(upper.at(pivot, j), upper.at(col, j));
                    std::swap(permutation.at(pivot, j), permutation.at(col, j));
                    if (j < col) std::swap(lower.at(pivot, j), lower.at(col, j));
                }
            }
            for (std::size_t row = col + 1; row < n; ++row) {
                step();
                if (nonzero(upper.at(row, col)) == Verdict::Disproven) continue;
                const auto factor = arithmetic(Kind::Divide, upper.at(row, col), upper.at(col, col));
                lower.at(row, col) = factor;
                upper.at(row, col) = zero_;
                for (std::size_t j = col + 1; j < n; ++j) {
                    step();
                    upper.at(row, j) = arithmetic(Kind::Subtract, upper.at(row, j),
                        arithmetic(Kind::Multiply, factor, upper.at(col, j)));
                }
            }
        }
        return {std::move(permutation), std::move(lower), std::move(upper)};
    }

    void premise(semantics::Condition condition) {
        const auto verdict = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::query(condition, context())).verdict();
        }();
        if (verdict != Verdict::Undetermined) {
            if (verdict == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "matrix premise is false"};
            return;
        }
        count(sum(conditions_.size(), 1), 1);
        conditions_.push_back(std::move(condition));
    }
    semantics::Result conditional(Expression value) {
        take(detail::measure(value, execution_));
        auto nodes = detail::ExpressionAccess::get(value)->occurrences;
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, nodes));
        const auto kind = conditions_.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions_));
    }
    Entries conditional_entries(const Expression &value, Property domain) {
        const auto dimensions = *value.shape();
        Entries result{dimensions.rows, dimensions.cols, {}};
        result.values.reserve(count(result.rows, result.cols));
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            step();
            auto entry = take(value.child(i));
            premise({entry, domain});
            detail::AssumptionScope scope(context(), conditions_);
            result.values.push_back(exact_entry(std::move(entry)));
        }
        return result;
    }
    Expression dot(const Entries &a, std::size_t i, const Entries &b, std::size_t j) {
        auto result = zero_;
        for (std::size_t row = 0; row < a.rows; ++row) {
            step();
            result = arithmetic(Kind::Add, std::move(result),
                arithmetic(Kind::Multiply, a.at(row, i), b.at(row, j)));
        }
        return result;
    }
    // Keep rational projections rational; introduce roots only after orthogonalization.
    OrthogonalColumns orthogonalize(Entries input, bool conditional, bool full_rank,
                                   Entries *projections = nullptr) {
        if (input.values.empty()) return {blank(input.rows, 0), {}};
        count(input.cols, 1);
        std::vector<Expression> squares;
        squares.reserve(input.cols);
        for (std::size_t col = 0; col < input.cols; ++col) {
            step();
            auto square = zero_;
            bool dependent = false;
            {
                detail::AssumptionScope scope(context(), conditions_);
                for (std::size_t previous = 0; previous < squares.size(); ++previous) {
                    step();
                    const auto coefficient = arithmetic(Kind::Divide,
                        dot(input, previous, input, col), squares[previous]);
                    if (projections) projections->at(previous, col) = coefficient;
                    for (std::size_t row = 0; row < input.rows; ++row) {
                        step();
                        input.at(row, col) = arithmetic(Kind::Subtract, input.at(row, col),
                            arithmetic(Kind::Multiply, coefficient, input.at(row, previous)));
                    }
                }
                square = dot(input, col, input, col);
                dependent = nonzero(square) == Verdict::Disproven;
                if (!dependent && !conditional) {
                    const auto proof = take(semantics::query(square, Property::Positive, context())).verdict();
                    if (proof != Verdict::Proven) {
                        const auto order = take(detail::compare_real_values(square, zero_, execution_));
                        if (!order || *order <= 0) throw Unresolved{};
                    }
                }
            }
            if (dependent) {
                if (full_rank) throw Unresolved{};
                continue;
            }
            if (conditional) premise({square, Property::Positive});
            if (projections) projections->at(col, col) = one_;
            if (col != squares.size()) {
                for (std::size_t row = 0; row < input.rows; ++row) {
                    step();
                    input.at(row, squares.size()) = std::move(input.at(row, col));
                }
            }
            squares.push_back(std::move(square));
        }
        if (squares.size() == input.cols) return {std::move(input), std::move(squares)};
        auto result = blank(input.rows, squares.size());
        for (std::size_t row = 0; row < result.rows; ++row) {
            step();
            for (std::size_t col = 0; col < result.cols; ++col) {
                step();
                result.at(row, col) = std::move(input.at(row, col));
            }
        }
        return {std::move(result), std::move(squares)};
    }
    Expression root_multiple(Expression coefficient, const Expression &square) {
        if (precision_ != 0 && detail::number(coefficient) && detail::number(square)) {
            const auto negative = coefficient.number_properties()->signbit;
            auto radicand = arithmetic(Kind::Multiply,
                arithmetic(Kind::Multiply, coefficient, coefficient), square);
            auto root = simplified(take(apply(Function::Sqrt, std::move(radicand), context())));
            return negative ? this->negative(std::move(root)) : std::move(root);
        }
        return arithmetic(Kind::Multiply, std::move(coefficient),
            simplified(take(apply(Function::Sqrt, square, context()))));
    }
    void normalize_column(Entries &vectors, std::size_t col, const Expression &square) {
        for (std::size_t row = 0; row < vectors.rows; ++row) {
            step();
            vectors.at(row, col) = root_multiple(
                arithmetic(Kind::Divide, std::move(vectors.at(row, col)), square), square);
        }
    }
    void normalize(OrthogonalColumns &basis) {
        for (std::size_t col = 0; col < basis.vectors.cols; ++col)
            normalize_column(basis.vectors, col, basis.squares[col]);
    }
    QRFactorization qr(Entries input) {
        auto upper = blank(input.cols, input.cols);
        auto basis = orthogonalize(std::move(input), false, true, &upper);
        for (std::size_t row = 0; row < upper.rows; ++row) {
            step();
            for (std::size_t col = row; col < upper.cols; ++col) {
                step();
                upper.at(row, col) = root_multiple(std::move(upper.at(row, col)), basis.squares[row]);
            }
        }
        normalize(basis);
        return {finish(output(std::move(basis.vectors))), finish(output(std::move(upper)))};
    }
    Expression cholesky(Entries input) {
        const auto n = input.rows;
        bool unknown = false;
        for (std::size_t row = 0; row < n; ++row) {
            step();
            for (std::size_t col = 0; col < row; ++col) {
                step();
                const auto difference = arithmetic(Kind::Subtract, input.at(row, col), input.at(col, row));
                const auto proof = nonzero(difference);
                if (proof == Verdict::Proven)
                    throw Failure{ErrorCode::Domain, "Cholesky input must be symmetric", 0, 0, FailureReason::NotPositiveDefinite};
                unknown = unknown || proof == Verdict::Undetermined;
            }
        }
        if (unknown) throw Unresolved{};
        auto lower = blank(n, n);
        count(n, 1);
        std::vector<Expression> diagonal;
        diagonal.reserve(n);
        for (std::size_t col = 0; col < n; ++col) {
            step();
            auto pivot = input.at(col, col);
            for (std::size_t k = 0; k < col; ++k) {
                step();
                pivot = arithmetic(Kind::Subtract, std::move(pivot),
                    arithmetic(Kind::Multiply, diagonal[k],
                        arithmetic(Kind::Multiply, lower.at(col, k), lower.at(col, k))));
            }
            require(pivot, Property::Positive, FailureReason::NotPositiveDefinite);
            diagonal.push_back(pivot);
            lower.at(col, col) = one_;
            for (std::size_t row = col + 1; row < n; ++row) {
                step();
                auto entry = input.at(row, col);
                for (std::size_t k = 0; k < col; ++k) {
                    step();
                    entry = arithmetic(Kind::Subtract, std::move(entry),
                        arithmetic(Kind::Multiply, diagonal[k],
                            arithmetic(Kind::Multiply, lower.at(row, k), lower.at(col, k))));
                }
                lower.at(row, col) = arithmetic(Kind::Divide, std::move(entry), pivot);
            }
        }
        for (std::size_t col = 0; col < n; ++col) {
            step();
            for (std::size_t row = col; row < n; ++row) {
                step();
                lower.at(row, col) = root_multiple(std::move(lower.at(row, col)), diagonal[col]);
            }
        }
        return finish(output(std::move(lower)));
    }
    void certify_product(const Entries &left, const Entries &right, Entries expected) {
        const auto verdict = check_product(left, right, std::move(expected)).zero_residual.verdict();
        if (verdict == Verdict::Disproven)
            throw Failure{ErrorCode::InternalInvariant, "invalid decomposition residual"};
        if (verdict == Verdict::Undetermined) throw Unresolved{};
    }
    void certify_hermitian(const Entries &input) {
        for (std::size_t row = 0; row < input.rows; ++row) {
            step();
            for (std::size_t col = row; col < input.cols; ++col) {
                step();
                const auto conjugate = simplified(take(apply(Function::Conjugate, input.at(col, row), context())));
                const auto verdict = nonzero(arithmetic(Kind::Subtract, input.at(row, col), conjugate));
                if (verdict == Verdict::Proven)
                    throw Failure{ErrorCode::InternalInvariant, "non-Hermitian decomposition projection"};
                if (verdict == Verdict::Undetermined) throw Unresolved{};
            }
        }
    }
    Entries full_rank_fit(const Entries &input, std::optional<Entries> rhs) {
        if (input.rows == input.cols) return solve_columns(input, std::move(rhs));
        auto transposed = adjoint(input);
        if (input.rows < input.cols)
            return product(transposed, solve_columns(product(input, transposed), std::move(rhs)));
        auto gram = product(transposed, input);
        return solve_columns(std::move(gram), rhs ? product(transposed, *rhs) : std::move(transposed));
    }
    // An omitted RHS denotes I, giving the Moore-Penrose inverse.
    Entries minimum_norm(const Entries &input, std::optional<Entries> rhs = std::nullopt) {
        auto reduced = eliminate(input, input.cols);
        const auto rank = reduced.pivots.size();
        if (rank == 0) return blank(input.cols, rhs ? rhs->cols : input.rows);
        const bool inverse = !rhs;
        Entries result{};
        if (rank == input.rows || rank == input.cols) {
            result = full_rank_fit(input, std::move(rhs));
        } else {
            // A=C R. Fit C Y to B, then solve R X=Y in range(R*), orthogonal to ker(A).
            auto columns = blank(input.rows, rank);
            for (std::size_t col = 0; col < rank; ++col) {
                step();
                for (std::size_t row = 0; row < input.rows; ++row) {
                    step();
                    columns.at(row, col) = input.at(row, reduced.pivots[col]);
                }
            }
            auto &rows = reduced.matrix;
            rows.rows = rank;
            rows.values.erase(rows.values.begin() + rank * input.cols, rows.values.end());
            certify_product(columns, rows, input);
            result = full_rank_fit(rows, full_rank_fit(columns, std::move(rhs)));
        }
        if (inverse) {
            const auto left = product(input, result), right = product(result, input);
            certify_product(left, input, input);
            certify_product(right, result, result);
            certify_hermitian(left);
            certify_hermitian(right);
        }
        return result;
    }
    std::optional<int> known_sign(const Expression &value) {
        step();
        if (const auto *number = detail::number(value))
            return number->is_zero() ? 0 : (number->is_negative() ? -1 : 1);
        const auto nz = take(semantics::query(value, Property::Nonzero, context())).verdict();
        if (nz == Verdict::Disproven) return 0;
        if (take(semantics::query(value, Property::Positive, context())).verdict() == Verdict::Proven) return 1;
        const auto nonnegative = take(semantics::query(value, Property::Nonnegative, context())).verdict();
        if (nonnegative == Verdict::Disproven) return -1;
        if (nonnegative == Verdict::Proven && nz == Verdict::Proven) return 1;
        return std::nullopt;
    }
    std::optional<int> sign(const Expression &value) {
        if (const auto known = known_sign(value)) return known;
        const auto expanded = take(algebra::expand(value, context()));
        if (expanded.kind() == semantics::ResultKind::Value)
            if (const auto known = known_sign(expanded.expression())) return known;
        if (take(semantics::equivalent(value, zero_, context())).verdict() == Verdict::Proven) return 0;
        return std::nullopt;
    }
    void require_symmetric(const Entries &input) {
        const auto n = input.rows;
        if (n == 0) throw Unresolved{};
        bool unknown = false;
        for (std::size_t row = 0; row < n; ++row) {
            step();
            for (std::size_t col = 0; col < row; ++col) {
                step();
                const auto proof = nonzero(arithmetic(Kind::Subtract, input.at(row, col), input.at(col, row)));
                if (proof == Verdict::Proven)
                    throw Failure{ErrorCode::Domain, "quadratic form input must be symmetric"};
                unknown = unknown || proof == Verdict::Undetermined;
            }
        }
        if (unknown) throw Unresolved{};
    }
    PositiveDefinitenessRegions positive_regions(const Entries &input, const Expression &parameter) {
        require_symmetric(input);
        // det(x I + A) has only real roots. Nonnegative coefficients exclude
        // positive roots, and the constant term distinguishes a zero root.
        using Relation = lmcas::solve::InequalityRelation;
        auto coefficients = characteristic(input);
        std::vector<lmcas::solve::Inequality> inequalities;
        inequalities.reserve(input.rows);
        for (std::size_t i = 1; i < coefficients.size(); ++i) {
            step();
            auto value = std::move(coefficients[i]);
            if (i % 2) value = negative(std::move(value));
            inequalities.push_back({std::move(value), Relation::GreaterEqual});
        }
        auto psd = take(lmcas::solve::inequalities(inequalities, parameter, context()));
        if (!psd) throw Unresolved{};
        auto nonsingular = take(lmcas::solve::rational_inequality(
            inequalities.back().expression, parameter, Relation::Greater, context()));
        if (!nonsingular) throw Unresolved{};
        auto definite = take(sets::intersect(psd->intervals, nonsingular->intervals, context()));
        if (!definite) throw Unresolved{};
        auto singular = take(sets::difference(std::move(psd->intervals), *definite, context()));
        if (!singular) throw Unresolved{};
        for (auto &condition : psd->conditions) premise(std::move(condition));
        for (auto &condition : nonsingular->conditions) premise(std::move(condition));
        auto nodes = sum(detail::ExpressionAccess::get(*definite)->occurrences,
                         detail::ExpressionAccess::get(*singular)->occurrences);
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, nodes));
        take(execution_.nodes(nodes));
        return {std::move(*definite), std::move(*singular), std::move(conditions_)};
    }
    QuadraticClassification classify_quadratic_form(Entries input) {
        require_symmetric(input);
        const auto n = input.rows;
        bool positive = false, negative = false, singular = false;
        for (std::size_t start = 0; start < n; ++start) {
            step();
            std::size_t pivot = n;
            bool unknown = false;
            for (std::size_t row = start; row < n; ++row) {
                const auto diagonal = sign(input.at(row, row));
                if (!diagonal) {
                    unknown = true;
                    continue;
                }
                if (*diagonal != 0) {
                    positive = positive || *diagonal > 0;
                    negative = negative || *diagonal < 0;
                    if (positive && negative) return QuadraticClassification::Indefinite;
                    if (pivot == n) pivot = row;
                    continue;
                }
                // A real restriction [[0,b],[b,c]] has determinant -b^2.
                for (std::size_t col = start; col < n; ++col) {
                    step();
                    if (col == row) continue;
                    const auto proof = nonzero(input.at(row, col));
                    if (proof == Verdict::Proven) return QuadraticClassification::Indefinite;
                    unknown = unknown || proof == Verdict::Undetermined;
                }
            }
            if (pivot == n) {
                if (unknown) throw Unresolved{};
                singular = true;
                break;
            }
            if (pivot != start) {
                for (std::size_t col = start; col < n; ++col) {
                    step();
                    std::swap(input.at(start, col), input.at(pivot, col));
                }
                for (std::size_t row = start; row < n; ++row) {
                    step();
                    std::swap(input.at(row, start), input.at(row, pivot));
                }
            }
            // Symmetric Schur elimination is congruence, so it preserves inertia.
            for (std::size_t row = start + 1; row < n; ++row) {
                step();
                if (nonzero(input.at(row, start)) == Verdict::Disproven) continue;
                const auto factor = arithmetic(Kind::Divide, input.at(row, start), input.at(start, start));
                for (std::size_t col = row; col < n; ++col) {
                    step();
                    if (nonzero(input.at(start, col)) == Verdict::Disproven) continue;
                    input.at(row, col) = arithmetic(Kind::Subtract, input.at(row, col),
                        arithmetic(Kind::Multiply, factor, input.at(start, col)));
                    if (row != col) input.at(col, row) = input.at(row, col);
                }
            }
        }
        if (positive) return singular ? QuadraticClassification::PositiveSemidefinite :
                                       QuadraticClassification::PositiveDefinite;
        if (negative) return singular ? QuadraticClassification::NegativeSemidefinite :
                                       QuadraticClassification::NegativeDefinite;
        return QuadraticClassification::PositiveSemidefinite;
    }
    Expression gram_schmidt(Entries input, bool normalized) {
        auto basis = orthogonalize(std::move(input), true, false);
        detail::AssumptionScope scope(context(), conditions_);
        if (normalized) normalize(basis);
        return finish(output(std::move(basis.vectors)));
    }
    void quadratic_coefficients(Expression expression, const std::vector<Expression> &variables,
                                std::size_t index, std::size_t degree, std::array<std::size_t, 2> powers,
                                Entries &result) {
        step();
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (index == variables.size()) {
            detail::AssumptionScope scope(context(), conditions_);
            if (nonzero(expression) == Verdict::Disproven) return;
            if (degree != 2) throw Unresolved{};
            if (powers[0] != powers[1])
                expression = arithmetic(Kind::Divide, std::move(expression), take(integer(2, context())));
            result.at(powers[0], powers[1]) = expression;
            result.at(powers[1], powers[0]) = std::move(expression);
            return;
        }
        auto coefficients = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(algebra::coefficients(std::move(expression), variables[index],
                algebra::CoefficientDomain::Symbolic, context()));
        }();
        if (!coefficients) throw Unresolved{};
        for (auto &condition : coefficients->conditions) premise(std::move(condition));
        for (std::size_t power = 0; power < coefficients->coefficients.size(); ++power) {
            step();
            if (power > 2 - degree) throw Unresolved{};
            auto next = powers;
            for (std::size_t i = 0; i < power; ++i) next[degree + i] = index;
            quadratic_coefficients(std::move(coefficients->coefficients[power]), variables,
                                   index + 1, degree + power, next, result);
        }
    }

    Expression product_entry(const Entries &a, const Entries &b, std::size_t row, std::size_t col) {
        return take(detail::exact_product_sum(
            a.cols == 0 ? nullptr : &a.at(row, 0), 1,
            a.cols == 0 ? nullptr : &b.at(0, col), b.cols, a.cols, execution_));
    }
    Entries product(const Entries &a, const Entries &b) {
        auto result = blank(a.rows, b.cols);
        for (std::size_t row = 0; row < a.rows; ++row) {
            step();
            for (std::size_t col = 0; col < b.cols; ++col) {
                step();
                result.at(row, col) = product_entry(a, b, row, col);
            }
        }
        return result;
    }

    ProductCheck check_product(const Entries &left, const Entries &right, Entries expected) {
        auto residual = product(left, right);
        auto verdict = Verdict::Proven;
        for (std::size_t i = 0; i < residual.values.size(); ++i) {
            step();
            residual.values[i] = arithmetic(Kind::Subtract, std::move(residual.values[i]),
                                           std::move(expected.values[i]));
            const auto nonzero_residual = nonzero(residual.values[i]);
            if (nonzero_residual == Verdict::Proven) verdict = Verdict::Disproven;
            else if (nonzero_residual == Verdict::Undetermined && verdict == Verdict::Proven)
                verdict = Verdict::Undetermined;
        }
        return ProductCheck{output(std::move(residual)), semantics::detail::SemanticAccess::proof(verdict)};
    }

    // Berkowitz's Toeplitz recurrence has no pivot or division premises.
    // Coefficients are descending powers of det(t I - A).
    std::vector<Expression> characteristic(const Entries &a) {
        count(sum(a.rows, 1), 1);
        std::vector<Expression> coefficients{one_};
        for (std::size_t start = a.rows; start-- > 0;) {
            step();
            const auto n = a.rows - start;
            std::vector<Expression> toeplitz;
            toeplitz.reserve(sum(n, 1));
            toeplitz.push_back(one_);
            toeplitz.push_back(negative(a.at(start, start)));
            std::vector<Expression> column;
            column.reserve(n - 1);
            for (std::size_t row = start + 1; row < a.rows; ++row) {
                step();
                column.push_back(a.at(row, start));
            }
            for (std::size_t power = 2; power <= n; ++power) {
                step();
                auto dot = zero_;
                for (std::size_t k = 0; k < column.size(); ++k) {
                    step();
                    auto term = arithmetic(Kind::Multiply, a.at(start, start + 1 + k), column[k]);
                    dot = k == 0 ? std::move(term) : arithmetic(Kind::Add, std::move(dot), std::move(term));
                }
                toeplitz.push_back(negative(std::move(dot)));
                if (power == n) break;
                std::vector<Expression> next;
                next.reserve(column.size());
                for (std::size_t row = start + 1; row < a.rows; ++row) {
                    step();
                    auto entry = zero_;
                    for (std::size_t k = 0; k < column.size(); ++k) {
                        step();
                        auto term = arithmetic(Kind::Multiply, a.at(row, start + 1 + k), column[k]);
                        entry = k == 0 ? std::move(term) : arithmetic(Kind::Add, std::move(entry), std::move(term));
                    }
                    next.push_back(std::move(entry));
                }
                column = std::move(next);
            }
            std::vector<Expression> next;
            next.reserve(sum(n, 1));
            for (std::size_t k = 0; k <= n; ++k) {
                step();
                auto entry = zero_;
                const auto last = std::min(k, coefficients.size() - 1);
                for (std::size_t j = 0; j <= last; ++j) {
                    step();
                    auto term = arithmetic(Kind::Multiply, toeplitz[k - j], coefficients[j]);
                    entry = j == 0 ? std::move(term) : arithmetic(Kind::Add, std::move(entry), std::move(term));
                }
                next.push_back(std::move(entry));
            }
            coefficients = std::move(next);
        }
        return coefficients;
    }

    Expression minimal_polynomial(const Expression &matrix, const Expression &variable) {
        if (take(detail::occurs_free(matrix, variable, execution_)))
            throw Failure{ErrorCode::InvalidArgument, "minimal polynomial variable occurs in matrix"};
        const auto input = entries(matrix);
        if (input.rows == 0) return one_;
        // The first dependent column in [vec(I), vec(A), ...] supplies
        // the monic relation. Cayley-Hamilton bounds its degree by n.
        auto powers = blank(input.values.size(), sum(input.rows, 1));
        for (std::size_t i = 0; i < input.rows; ++i) {
            step();
            powers.at(i * input.rows + i, 0) = one_;
        }
        std::optional<Entries> power;
        for (std::size_t k = 1; k <= input.rows; ++k) {
            step();
            if (k != 1) power = product(power ? *power : input, input);
            const auto &values = power ? power->values : input.values;
            for (std::size_t i = 0; i < values.size(); ++i) {
                step();
                powers.at(i, k) = values[i];
            }
        }
        auto reduced = eliminate(std::move(powers), input.rows);
        const auto degree = reduced.pivots.size();
        auto result = one_;
        for (std::size_t row = degree; row-- > 0;) {
            step();
            auto coefficient = finish(std::move(reduced.matrix.at(row, degree)));
            result = take(subtract(take(lmcas::multiply(std::move(result), variable, context())),
                                   std::move(coefficient), context()));
        }
        return result;
    }

    std::vector<lmcas::solve::PolynomialRoot> spectrum(
        const Entries &input, std::optional<Expression> *separation = nullptr) {
        const auto n = input.rows;
        count(n, 1);
        bool upper = true, lower = true;
        for (std::size_t row = 0; row < n && (upper || lower); ++row) {
            step();
            for (std::size_t col = 0; col < n; ++col) {
                step();
                if ((row > col && upper) || (row < col && lower)) {
                    if (nonzero(input.at(row, col)) != Verdict::Disproven) {
                        if (row > col) upper = false;
                        else lower = false;
                    }
                }
            }
        }
        std::vector<lmcas::solve::PolynomialRoot> roots;
        if (upper || lower) {
            roots.reserve(n);
            for (std::size_t i = 0; i < n; ++i) {
                step();
                auto value = simplified(input.at(i, i));
                if (separation) {
                    bool repeated = false;
                    for (auto &root : roots) {
                        step();
                        auto difference = arithmetic(Kind::Subtract, root.value, value);
                        const auto different = nonzero(difference);
                        if (different == Verdict::Undetermined) {
                            if (n != 2) throw Unresolved{};
                            *separation = std::move(difference);
                        }
                        if (different == Verdict::Disproven) {
                            ++root.multiplicity;
                            repeated = true;
                            break;
                        }
                    }
                    if (repeated) continue;
                }
                roots.push_back({std::move(value), 1});
            }
            return roots;
        }
        auto coefficients = characteristic(input);
        if (n == 2) {
            // Completing the square never divides by a parameter. Both signs
            // of the principal square root are needed, including at zero.
            const auto center = arithmetic(Kind::Divide, negative(coefficients[1]), take(integer(2, context())));
            auto square = arithmetic(Kind::Subtract,
                arithmetic(Kind::Multiply, center, center), std::move(coefficients[2]));
            if (separation) {
                const auto distinct = nonzero(square);
                if (distinct == Verdict::Undetermined) *separation = square;
                if (distinct == Verdict::Disproven) return {{center, 2}};
            }
            const auto offset = simplified(take(apply(Function::Sqrt, std::move(square), context())));
            return {{arithmetic(Kind::Subtract, center, offset), 1}, {arithmetic(Kind::Add, center, offset), 1}};
        }
        for (auto &coefficient : coefficients) {
            step();
            coefficient = simplified(std::move(coefficient));
            if (!detail::number(coefficient)) throw Unresolved{};
        }
        // Only rational constants reach this construction, so the indeterminate
        // cannot capture a parameter from the matrix.
        const auto variable = take(symbol("__matrix_eigenvalue", context()));
        std::reverse(coefficients.begin(), coefficients.end());
        auto polynomial = take(algebra::polynomial(std::move(coefficients), variable,
            algebra::CoefficientDomain::Rational, context()));
        auto solutions = take(lmcas::solve::polynomial(std::move(polynomial.expression), variable,
            lmcas::solve::RootDomain::Complex, context()));
        if (!solutions) throw Unresolved{};
        auto *finite = std::get_if<lmcas::solve::FinitePolynomialSolutions>(&*solutions);
        if (!finite) throw Failure{ErrorCode::InternalInvariant, "characteristic polynomial has no finite spectrum"};
        if (!finite->conditions.empty()) throw Unresolved{};
        return std::move(finite->roots);
    }
    std::vector<lmcas::solve::PolynomialRoot> resolved_spectrum(const Entries &input) {
        std::optional<Expression> separation;
        auto roots = spectrum(input, &separation);
        if (separation) throw Unresolved{};
        return roots;
    }
    std::vector<Expression> eigenvalues(const Entries &input) {
        const auto n = input.rows;
        auto roots = spectrum(input);
        std::vector<Expression> result;
        result.reserve(n);
        for (const auto &root : roots) {
            step();
            if (root.multiplicity > n - result.size())
                throw Failure{ErrorCode::InternalInvariant, "spectrum multiplicity exceeds matrix size"};
            for (std::size_t i = 0; i < root.multiplicity; ++i) {
                step();
                result.push_back(root.value);
            }
        }
        if (result.size() != n)
            throw Failure{ErrorCode::InternalInvariant, "incomplete characteristic spectrum"};
        return result;
    }
    Entries identity(std::size_t n) {
        auto result = blank(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            step();
            result.at(i, i) = one_;
        }
        return result;
    }
    void integral_entries(Entries &a) {
        for (auto &entry : a.values) {
            step();
            if (!detail::number(entry)) entry = simplified(std::move(entry));
            const auto *number = detail::number(entry);
            if (!number || !number->is_integer()) throw Unresolved{};
            take(number->check_exact(execution_));
        }
    }
    HermiteForm hermite(Entries a) {
        integral_entries(a);
        auto left = identity(a.rows);
        std::size_t row = 0;
        for (std::size_t col = 0; col < a.cols && row < a.rows; ++col) {
            auto &pivot = a.at(row, col);
            const auto reduce = [&](std::size_t i, bool above) {
                auto &entry = a.at(i, col);
                step();
                if (detail::number(entry)->is_zero()) return;
                auto qr = take(numbers::divmod(entry, pivot, context()));
                if (above && !detail::number(qr.remainder)->is_zero() && detail::number(qr.remainder)->is_negative())
                    qr.quotient = arithmetic(Kind::Subtract, qr.quotient, one_);
                if (detail::number(qr.quotient)->is_zero()) return;
                for (auto *m : {&a, &left}) {
                    for (std::size_t j = m == &a ? col : 0; j < m->cols; ++j) {
                        step();
                        const auto &y = m->at(row, j);
                        if (detail::number(y)->is_zero()) continue;
                        auto &x = m->at(i, j);
                        x = arithmetic(Kind::Subtract, x, arithmetic(Kind::Multiply, qr.quotient, y));
                    }
                }
            };
            for (std::size_t i = row + 1; i < a.rows; ++i) {
                step();
                while (!detail::number(a.at(i, col))->is_zero()) {
                    if (!detail::number(pivot)->is_zero()) reduce(i, false);
                    if (detail::number(a.at(i, col))->is_zero()) break;
                    for (auto *m : {&a, &left}) {
                        take(execution_.step(m->cols));
                        for (std::size_t j = 0; j < m->cols; ++j)
                            std::swap(m->at(i, j), m->at(row, j));
                    }
                }
            }
            if (detail::number(pivot)->is_zero()) continue;
            if (detail::number(pivot)->is_negative()) {
                for (auto *m : {&a, &left}) {
                    for (std::size_t j = 0; j < m->cols; ++j) {
                        step();
                        auto &x = m->at(row, j);
                        if (!detail::number(x)->is_zero()) x = take(negate(x, context()));
                    }
                }
            }
            for (std::size_t i = 0; i < row; ++i) reduce(i, true);
            ++row;
        }
        return {output(std::move(a)), output(std::move(left))};
    }
    SmithForm smith(Entries a) {
        integral_entries(a);
        auto left = identity(a.rows), right = identity(a.cols);
        // Apply each elementary operation to A and its corresponding multiplier.
        auto pair = [&](bool rows, std::size_t i, std::size_t j, auto operation) {
            for (auto *m : {&a, rows ? &left : &right}) {
                const auto size = rows ? m->cols : m->rows;
                take(execution_.step(size));
                for (std::size_t k = 0; k < size; ++k) {
                    if (rows) operation(m->at(i, k), m->at(j, k));
                    else operation(m->at(k, i), m->at(k, j));
                }
            }
        };
        auto exchange = [&](bool rows, std::size_t i, std::size_t j) {
            if (i != j) pair(rows, i, j, [](Expression &x, Expression &y) { std::swap(x, y); });
        };
        for (std::size_t k = 0; k < std::min(a.rows, a.cols); ++k) {
            auto &pivot = a.at(k, k);
            for (std::size_t i = k; i < a.rows && detail::number(pivot)->is_zero(); ++i) {
                for (std::size_t j = k; j < a.cols; ++j) {
                    step();
                    if (detail::number(a.at(i, j))->is_zero()) continue;
                    exchange(true, i, k);
                    exchange(false, j, k);
                    break;
                }
            }
            if (detail::number(pivot)->is_zero()) break;
            auto clear = [&](bool rows) {
                for (std::size_t i = k + 1; i < (rows ? a.rows : a.cols); ++i) {
                    step();
                    auto &entry = rows ? a.at(i, k) : a.at(k, i);
                    if (detail::number(entry)->is_zero()) continue;
                    auto qr = take(numbers::divmod(entry, pivot, context()));
                    if (!detail::number(qr.quotient)->is_zero()) {
                        pair(rows, i, k, [&](Expression &x, const Expression &y) {
                            if (&x == &entry || detail::number(y)->is_zero()) return;
                            x = arithmetic(Kind::Subtract, x, arithmetic(Kind::Multiply, qr.quotient, y));
                        });
                        entry = std::move(qr.remainder);
                    }
                    if (!detail::number(entry)->is_zero()) {
                        exchange(rows, i, k);
                        return false;
                    }
                }
                return true;
            };
            for (;;) {
                if (!clear(true) || !clear(false)) continue;
                if (detail::number(pivot)->is_negative()) {
                    pivot = take(negate(pivot, context()));
                    for (std::size_t j = 0; j < left.cols; ++j) {
                        step();
                        left.at(k, j) = take(negate(left.at(k, j), context()));
                    }
                }
                if (same_structure(pivot, one_)) break;
                // If the pivot does not divide the trailing block, expose a
                // nonmultiple in its row. The next Euclidean step lowers |pivot|.
                bool divides = true;
                for (std::size_t i = k + 1; i < a.rows && divides; ++i) {
                    for (std::size_t j = k + 1; j < a.cols; ++j) {
                        step();
                        const auto &x = a.at(i, j);
                        if (detail::number(x)->is_zero()) continue;
                        auto qr = take(numbers::divmod(x, pivot, context()));
                        if (detail::number(qr.remainder)->is_zero()) continue;
                        pair(true, k, i, [&](Expression &u, const Expression &v) {
                            if (!detail::number(v)->is_zero()) u = arithmetic(Kind::Add, u, v);
                        });
                        divides = false;
                        break;
                    }
                }
                if (divides) break;
            }
        }
        return {output(std::move(a)), output(std::move(left)), output(std::move(right))};
    }
    Expression det(Entries a) {
        step();
        if (a.rows == 0) return one_;
        if (a.rows == 1) return a.values.front();
        if (a.rows == 2)
            return arithmetic(Kind::Subtract,
                arithmetic(Kind::Multiply, a.at(0, 0), a.at(1, 1)),
                arithmetic(Kind::Multiply, a.at(0, 1), a.at(1, 0)));
        bool numeric = true;
        for (const auto &entry : a.values) {
            step();
            if (!take(detail::numeric_parts(entry, execution_)).real) { numeric = false; break; }
        }
        if (numeric) {
            const auto size = a.rows;
            auto result = eliminate(std::move(a), size, Reduction::Echelon);
            if (result.pivots.size() != size) return zero_;
            auto value = std::move(result.matrix.at(size - 1, size - 1));
            return result.swaps % 2 == 0 ? std::move(value) : negative(std::move(value));
        }
        auto coefficients = characteristic(a);
        return a.rows % 2 == 0 ? std::move(coefficients.back()) : negative(std::move(coefficients.back()));
    }

    Elimination eliminate(Entries a, std::size_t columns, Reduction reduction = Reduction::Reduced) {
        std::vector<std::size_t> pivots;
        const auto capacity = std::min(a.rows, columns);
        count(capacity, 1);
        pivots.reserve(capacity);
        auto previous = one_;
        std::size_t swaps = 0;
        for (std::size_t col = 0; col < columns && pivots.size() < a.rows; ++col) {
            step();
            const auto row = pivots.size();
            if (reduction == Reduction::Eigenbasis && row + 1 == a.rows) break;
            std::optional<std::size_t> pivot;
            bool unknown = false;
            for (std::size_t k = row; k < a.rows; ++k) {
                step();
                const auto proof = nonzero(a.at(k, col));
                if (proof == Verdict::Proven) { pivot = k; break; }
                unknown = unknown || proof == Verdict::Undetermined;
            }
            if (!pivot) {
                if (unknown && (reduction == Reduction::RankCases ||
                    (reduction == Reduction::Eigenbasis && a.rows == 2)))
                    return {std::move(a), std::move(pivots), swaps, col};
                if (unknown) throw Unresolved{};
                continue;
            }
            if (*pivot != row) {
                for (std::size_t k = 0; k < a.cols; ++k) {
                    step();
                    std::swap(a.at(row, k), a.at(*pivot, k));
                }
                ++swaps;
            }
            // The exact characteristic root already certifies singularity.
            // Once n-1 pivots are known the last row cannot add a constraint.
            if (reduction == Reduction::Eigenbasis && row + 2 == a.rows) {
                pivots.push_back(col);
                break;
            }
            const auto divisor = a.at(row, col);
            // Bareiss updates retain integer minors for integer inputs. Scaling is
            // required even for zero factors; divisions use the previous proven pivot.
            for (std::size_t target = row + 1; target < a.rows; ++target) {
                step();
                const auto factor = a.at(target, col);
                for (std::size_t k = col + 1; k < a.cols; ++k) {
                    step();
                    auto numerator = arithmetic(Kind::Subtract,
                        arithmetic(Kind::Multiply, divisor, a.at(target, k)),
                        arithmetic(Kind::Multiply, factor, a.at(row, k)));
                    if (row != 0) numerator = arithmetic(Kind::Divide, std::move(numerator), previous);
                    a.at(target, k) = std::move(numerator);
                }
                a.at(target, col) = zero_;
            }
            previous = divisor;
            pivots.push_back(col);
        }
        if (reduction == Reduction::Reduced || reduction == Reduction::Eigenbasis) {
            for (std::size_t row = pivots.size(); row-- > 0;) {
                step();
                const auto col = pivots[row];
                const auto divisor = a.at(row, col);
                for (std::size_t k = col + 1; k < a.cols; ++k) {
                    step();
                    a.at(row, k) = arithmetic(Kind::Divide, a.at(row, k), divisor);
                }
                a.at(row, col) = one_;
                for (std::size_t target = 0; target < row; ++target) {
                    step();
                    const auto factor = a.at(target, col);
                    if (nonzero(factor) != Verdict::Disproven) {
                        for (std::size_t k = col + 1; k < a.cols; ++k) {
                            step();
                            a.at(target, k) = arithmetic(Kind::Subtract, a.at(target, k),
                                arithmetic(Kind::Multiply, factor, a.at(row, k)));
                        }
                    }
                    a.at(target, col) = zero_;
                }
            }
        }
        return Elimination{std::move(a), std::move(pivots), swaps};
    }
    std::vector<RankCase> rank_cases(Entries input) {
        const auto columns = input.cols;
        auto result = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return eliminate(std::move(input), columns, Reduction::RankCases);
        }();
        const auto rank = result.pivots.size();
        std::vector<RankCase> cases;
        if (!result.split_column) {
            std::size_t nodes = 1;
            for (const auto &condition : conditions_)
                take(semantics::detail::measure_condition(condition, execution_, nodes));
            cases.push_back({rank, std::move(conditions_)});
            return cases;
        }
        // Prior pivots are proved nonzero. Only the trailing block can
        // change rank, and its entries already include the row reductions.
        const auto start = *result.split_column;
        std::vector<std::vector<Expression>> block;
        block.reserve(result.matrix.rows - rank);
        for (std::size_t i = rank; i < result.matrix.rows; ++i) {
            step();
            auto &row = block.emplace_back();
            row.reserve(columns - start);
            for (std::size_t j = start; j < columns; ++j) {
                step();
                row.push_back(std::move(result.matrix.at(i, j)));
            }
        }
        cases = take(lmcas::solve::parametric_detail::pivot_ranks(
            std::move(block), std::move(conditions_), context()));
        for (auto &item : cases) {
            step();
            item.rank += rank;
        }
        return cases;
    }
    Entries transpose(Entries input) {
        if (input.values.empty()) {
            std::swap(input.rows, input.cols);
            return input;
        }
        if (input.rows == input.cols) {
            for (std::size_t row = 0; row < input.rows; ++row) {
                step();
                for (std::size_t col = row + 1; col < input.cols; ++col) {
                    step();
                    std::swap(input.at(row, col), input.at(col, row));
                }
            }
            return input;
        }
        auto result = blank(input.cols, input.rows);
        for (std::size_t row = 0; row < input.rows; ++row) {
            step();
            for (std::size_t col = 0; col < input.cols; ++col) {
                step();
                result.at(col, row) = std::move(input.at(row, col));
            }
        }
        return result;
    }
    Entries solve_columns(Entries input, std::optional<Entries> rhs = std::nullopt,
        const Expression *untransposed = nullptr, bool conditional = false) {
        const auto size = input.rows;
        const auto columns = rhs ? rhs->cols : size;
        auto augmented = blank(size, sum(size, columns));
        for (std::size_t row = 0; row < size; ++row) {
            step();
            for (std::size_t col = 0; col < size; ++col) {
                step();
                augmented.at(row, col) = input.at(row, col);
            }
            if (rhs) {
                for (std::size_t col = 0; col < columns; ++col) {
                    step();
                    augmented.at(row, size + col) = rhs->at(row, col);
                }
            } else augmented.at(row, size + row) = one_;
        }
        try {
            auto result = eliminate(std::move(augmented), size);
            if (result.pivots.size() != size)
                throw Failure{ErrorCode::Domain, "singular coefficient matrix", 0, 0, FailureReason::SingularMatrix};
            auto solution = blank(size, columns);
            for (std::size_t row = 0; row < size; ++row) {
                step();
                for (std::size_t col = 0; col < columns; ++col) {
                    step();
                    solution.at(row, col) = std::move(result.matrix.at(row, size + col));
                }
            }
            return solution;
        } catch (const Unresolved &) {
            // Cayley-Hamilton needs only det(A) != 0, not a particular pivot chart.
            auto coefficients = characteristic(input);
            // Transposition preserves det(A); retain the caller's proof subject.
            const auto determinant = untransposed ? det(entries(*untransposed)) : size == 2 ? det(input) :
                size % 2 ? negative(coefficients.back()) : coefficients.back();
            const auto proof = nonzero(determinant);
            if (proof == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "singular coefficient matrix", 0, 0, FailureReason::SingularMatrix};
            if (proof == Verdict::Undetermined) {
                if (!conditional) throw;
                premise({determinant, Property::Nonzero});
            }
            detail::AssumptionScope scope(context(), conditions_);
            auto right = rhs ? std::move(*rhs) : blank(size, size);
            if (!rhs)
                for (std::size_t i = 0; i < size; ++i) right.at(i, i) = one_;
            auto solution = right;
            for (std::size_t k = 1; k < size; ++k) {
                step();
                solution = product(input, solution);
                for (std::size_t i = 0; i < solution.values.size(); ++i) {
                    step();
                    solution.values[i] = arithmetic(Kind::Add, std::move(solution.values[i]),
                        arithmetic(Kind::Multiply, coefficients[k], right.values[i]));
                }
            }
            const auto divisor = size % 2 ? determinant : negative(determinant);
            for (auto &entry : solution.values) {
                step();
                entry = arithmetic(Kind::Divide, std::move(entry), divisor);
            }
            return solution;
        }
    }
    Expression square_solution(const Expression &coefficients, const Expression *rhs,
                               bool right, bool conditional) {
        const auto a = shape(coefficients, true);
        if (rhs) {
            const auto b = shape(*rhs);
            if (a.rows != (right ? b.cols : b.rows))
                throw Failure{ErrorCode::InvalidArgument,
                    right ? "right solve dimensions differ" : "left solve dimensions differ",
                    0, 0, FailureReason::DimensionMismatch};
        }
        const auto input = [&](const Expression &matrix) {
            auto values = conditional ? conditional_entries(matrix, Property::Finite) : entries(matrix);
            if (right) return transpose(std::move(values));
            return values;
        };
        auto matrix = input(coefficients);
        std::optional<Entries> columns;
        if (rhs) columns = input(*rhs);
        detail::AssumptionScope scope(context(), conditions_);
        auto result = solve_columns(std::move(matrix), std::move(columns), right ? &coefficients : nullptr, conditional);
        if (right) result = transpose(std::move(result));
        return finish(output(std::move(result)));
    }
    std::vector<std::size_t> free_columns(const Elimination &result, std::size_t columns) {
        count(columns - result.pivots.size(), 1);
        std::vector<std::size_t> free;
        free.reserve(columns - result.pivots.size());
        std::size_t pivot = 0;
        for (std::size_t col = 0; col < columns; ++col) {
            step();
            if (pivot < result.pivots.size() && result.pivots[pivot] == col) ++pivot;
            else free.push_back(col);
        }
        return free;
    }
    Entries basis(const Elimination &result, std::size_t columns, const std::vector<std::size_t> &free) {
        auto output = blank(columns, free.size());
        for (std::size_t j = 0; j < free.size(); ++j) {
            step();
            output.at(free[j], j) = one_;
            for (std::size_t row = 0; row < result.pivots.size(); ++row) {
                step();
                output.at(result.pivots[row], j) = negative(result.matrix.at(row, free[j]));
            }
        }
        return output;
    }
    Entries shift(const Entries &input, const Expression &value) {
        take(execution_.step(input.values.size()));
        auto shifted = input;
        for (std::size_t i = 0; i < input.rows; ++i) {
            step();
            shifted.at(i, i) = arithmetic(Kind::Subtract, shifted.at(i, i), value);
        }
        return shifted;
    }
    void scale(Entries &matrix, const Expression &factor) {
        for (auto &entry : matrix.values) {
            step();
            if (const auto *number = detail::number(entry); number && number->is_zero()) continue;
            entry = arithmetic(Kind::Multiply, std::move(entry), factor);
        }
    }
    void add_diagonal(Entries &matrix, const Expression &value) {
        for (std::size_t i = 0; i < matrix.rows; ++i) {
            step();
            matrix.at(i, i) = arithmetic(Kind::Add, std::move(matrix.at(i, i)), value);
        }
    }
    std::optional<Entries> conjugate_exponential(const Entries &input, const Expression &t,
                                                const std::vector<lmcas::solve::PolynomialRoot> &roots) {
        if (roots.size() != 2 || roots.back().value.kind() != Kind::Complex) return {};
        const auto &z = roots.back().value;
        auto conjugate = simplified(take(apply(Function::Conjugate, z, context())));
        if (!same_structure(conjugate, roots.front().value)) return {};
        const auto center = take(z.child(0)), frequency = absolute(take(z.child(1)));
        if (nonzero(frequency) != Verdict::Proven) return {};
        // For a conjugate pair a +/- ib, B=(A-aI)/b satisfies B^2=-I
        // unless there are nontrivial Jordan blocks.
        auto result = shift(input, center);
        for (auto &entry : result.values) {
            step();
            entry = arithmetic(Kind::Divide, std::move(entry), frequency);
        }
        if (roots.front().multiplicity > 1 || roots.back().multiplicity > 1) {
            auto square = product(result, result);
            add_diagonal(square, one_);
            for (const auto &entry : square.values)
                if (nonzero(entry) != Verdict::Disproven) return {};
        }
        auto angle = arithmetic(Kind::Multiply, frequency, t);
        auto envelope = simplified(take(apply(Function::Exp, arithmetic(Kind::Multiply, center, t), context())));
        scale(result, arithmetic(Kind::Multiply, envelope, simplified(take(apply(Function::Sin, angle, context())))));
        add_diagonal(result, arithmetic(Kind::Multiply, envelope, simplified(take(apply(Function::Cos, angle, context())))));
        return result;
    }
    Entries matrix_function(const Entries &input, const Expression &argument, bool exponential) {
        const auto n = input.rows;
        if (n == 0) return identity(0);
        const auto roots = resolved_spectrum(input);
        if (exponential)
            if (auto result = conjugate_exponential(input, argument, roots)) return std::move(*result);
        std::vector<Expression> nodes, coefficients;
        nodes.reserve(n);
        coefficients.reserve(n);
        // Hermite interpolation in Newton form. For coincident nodes
        // the divided difference of order j is f^(j)(lambda)/j!.
        for (const auto &root : roots) {
            step();
            const auto start = nodes.size();
            const auto &lambda = root.value;
            auto factor = one_;
            const auto nz = exponential ? Verdict::Proven : nonzero(lambda);
            const auto value = exponential ?
                simplified(take(apply(Function::Exp, arithmetic(Kind::Multiply, argument, lambda), context()))) : one_;
            for (std::size_t j = 0; j < root.multiplicity; ++j) {
                step();
                nodes.push_back(lambda);
                const auto order = j == 0 ? zero_ : take(numbers::from_unsigned(j, context()));
                if (j != 0 && nz != Verdict::Disproven) {
                    auto numerator = argument;
                    if (!exponential && j > 1)
                        numerator = arithmetic(Kind::Subtract, argument, arithmetic(Kind::Subtract, order, one_));
                    factor = arithmetic(Kind::Divide, arithmetic(Kind::Multiply, factor, numerator), order);
                }
                if (exponential) {
                    coefficients.push_back(j == 0 ? value : arithmetic(Kind::Multiply, factor, value));
                } else if (nz == Verdict::Disproven) {
                    auto equal = take(relations::relation(RelationOp::Equal, argument, order, context()));
                    coefficients.push_back(simplified(take(piecewise({{one_, std::move(equal)}}, zero_, context()))));
                } else {
                    auto remaining = j == 0 ? argument : arithmetic(Kind::Subtract, argument, order);
                    auto term = arithmetic(Kind::Power, lambda, std::move(remaining));
                    if (j != 0) term = arithmetic(Kind::Multiply, factor, std::move(term));
                    if (nz == Verdict::Undetermined) {
                        auto less = take(relations::relation(RelationOp::Less, argument, order, context()));
                        auto equal = take(relations::relation(RelationOp::Equal, argument, order, context()));
                        term = take(piecewise({{zero_, std::move(less)}, {one_, std::move(equal)}},
                                              std::move(term), context()));
                    }
                    coefficients.push_back(std::move(term));
                }
                for (std::size_t i = start; i-- > 0;) {
                    step();
                    const auto &right = i + 1 == start ? coefficients.back() : coefficients[i + 1];
                    coefficients[i] = arithmetic(Kind::Divide,
                        arithmetic(Kind::Subtract, right, std::move(coefficients[i])),
                        arithmetic(Kind::Subtract, lambda, nodes[i]));
                }
            }
            // Entry i now represents the difference on nodes [i, end).
            std::reverse(coefficients.begin() + start, coefficients.end());
        }
        if (nodes.size() != n) throw Failure{ErrorCode::InternalInvariant, "incomplete characteristic spectrum"};
        if (n == 1) return {1, 1, std::move(coefficients)};
        auto result = shift(input, nodes[1]);
        scale(result, coefficients.front());
        add_diagonal(result, coefficients[1]);
        for (std::size_t k = 2; k < n; ++k) {
            step();
            result = product(shift(input, nodes[k]), result);
            add_diagonal(result, coefficients[k]);
        }
        return result;
    }

    std::pair<Elimination, bool> eigen_reduction(Entries shifted) {
        const auto n = shifted.rows;
        // Prefer a known off-diagonal pivot to division by a radical.
        const bool swap = n == 2 && !detail::number(shifted.at(0, 0)) &&
            nonzero(shifted.at(0, 1)) == Verdict::Proven;
        if (swap) {
            std::swap(shifted.at(0, 0), shifted.at(0, 1));
            std::swap(shifted.at(1, 0), shifted.at(1, 1));
        }
        return {eliminate(std::move(shifted), n, Reduction::Eigenbasis), swap};
    }
    std::vector<Eigenspace> eigenspaces(const Entries &input) {
        const auto n = input.rows;
        std::optional<Expression> separation;
        auto roots = spectrum(input, &separation);
        if (separation) {
            count(3, 1);
            roots.push_back({roots.front().value, 2});
        }
        std::vector<Eigenspace> result;
        result.reserve(roots.size());
        std::size_t nodes = 0;
        for (auto &root : roots) {
            std::vector<semantics::Condition> conditions;
            if (separation) conditions.push_back({*separation, Property::Nonzero, root.multiplicity == 1});
            detail::AssumptionScope scope(context(), conditions);
            const auto emit = [&](Entries vectors) {
                auto value = finish(root.value);
                auto columns = finish(std::move(vectors), false);
                nodes = sum(nodes, detail::ExpressionAccess::get(value)->occurrences);
                nodes = sum(nodes, detail::ExpressionAccess::get(columns)->occurrences);
                for (const auto &condition : conditions)
                    take(semantics::detail::measure_condition(condition, execution_, nodes));
                take(execution_.nodes(nodes));
                take(execution_.terms(result.size() + 1));
                result.push_back({std::move(value), root.multiplicity, std::move(columns), conditions});
            };
            auto [reduced, swap] = eigen_reduction(shift(input, root.value));
            if (reduced.split_column) {
                // A nonzero row (a,b) of a singular 2-by-2 matrix
                // certifies that (b,-a) spans its kernel.
                bool complete = false;
                for (std::size_t i = 0; i < 2; ++i) {
                    step();
                    const auto &a = reduced.matrix.at(i, 0), &b = reduced.matrix.at(i, 1);
                    auto square = arithmetic(Kind::Add, squared_magnitude(a), squared_magnitude(b));
                    const auto active = nonzero(square);
                    if (active == Verdict::Disproven) continue;
                    if (active == Verdict::Undetermined) conditions.push_back({square, Property::Nonzero});
                    Entries vectors{2, 1, {b, negative(a)}};
                    normalize_column(vectors, 0, square);
                    emit(std::move(vectors));
                    if (active == Verdict::Proven) { complete = true; break; }
                    conditions.back().truth = false;
                }
                if (!complete && root.multiplicity == 2) emit(identity(2));
                continue;
            }
            auto free = free_columns(reduced, n);
            if (free.empty() || free.size() > root.multiplicity)
                throw Failure{ErrorCode::InternalInvariant, "invalid eigenspace dimension"};
            auto vectors = basis(reduced, n, free);
            for (std::size_t j = 0; j < free.size(); ++j) {
                // The identity minor on the free rows proves independence
                // and contributes exactly one to each squared norm.
                auto square = one_;
                for (const auto pivot : reduced.pivots) {
                    step();
                    square = arithmetic(Kind::Add, std::move(square), squared_magnitude(vectors.at(pivot, j)));
                }
                normalize_column(vectors, j, square);
                if (swap) std::swap(vectors.at(0, j), vectors.at(1, j));
            }
            emit(std::move(vectors));
        }
        return result;
    }
    struct Kernel {
        Entries vectors;
        std::vector<std::size_t> free;
    };
    Kernel jordan_kernel(Entries power) {
        const auto n = power.rows;
        auto [reduced, swap] = eigen_reduction(std::move(power));
        if (reduced.split_column) throw Unresolved{};
        auto free = free_columns(reduced, n);
        auto vectors = basis(reduced, n, free);
        if (swap) {
            for (std::size_t j = 0; j < free.size(); ++j) {
                step();
                std::swap(vectors.at(0, j), vectors.at(1, j));
                free[j] = 1 - free[j];
            }
        }
        return {std::move(vectors), std::move(free)};
    }
    bool diagonalizable(const Entries &input) {
        const auto roots = resolved_spectrum(input);
        for (const auto &root : roots) {
            step();
            if (root.multiplicity == 1) continue;
            auto reduced = eigen_reduction(shift(input, root.value)).first;
            if (reduced.split_column) throw Unresolved{};
            if (input.rows - reduced.pivots.size() != root.multiplicity) return false;
        }
        return true;
    }
    PrincipalComponent leading_component(const Entries &input) {
        require_symmetric(input);
        const auto roots = resolved_spectrum(input);
        auto largest = zero_, total = zero_;
        for (const auto &root : roots) {
            step();
            auto sign = take(detail::compare_real_values(root.value, zero_, execution_));
            if (!sign) throw Unresolved{};
            if (*sign < 0) throw Failure{ErrorCode::Domain, "covariance matrix has negative variance"};
            if (*sign == 0) continue;
            auto order = take(detail::compare_real_values(root.value, largest, execution_));
            if (!order) throw Unresolved{};
            if (*order > 0) largest = root.value;
            total = arithmetic(Kind::Add, std::move(total), arithmetic(Kind::Multiply,
                root.value, take(numbers::from_unsigned(root.multiplicity, context()))));
        }
        if (same_structure(largest, zero_)) throw Failure{ErrorCode::Domain, "zero total variance"};
        auto basis = orthogonalize(jordan_kernel(shift(input, largest)).vectors, false, true);
        normalize(basis);
        auto directions = finish(std::move(basis.vectors), false);
        auto ratio = finish(arithmetic(Kind::Divide, largest, total));
        take(execution_.nodes(sum(detail::ExpressionAccess::get(directions)->occurrences,
                                  detail::ExpressionAccess::get(ratio)->occurrences)));
        return {std::move(directions), std::move(ratio)};
    }
    void jordan_blocks(const Entries &input, const lmcas::solve::PolynomialRoot &root,
                       Entries &vectors, Entries &form, std::size_t end) {
        const auto n = input.rows;
        auto shifted = shift(input, root.value);
        auto current = jordan_kernel(root.multiplicity == 1 ? std::move(shifted) : shifted);
        Entries previous{n, 0, {}};
        std::optional<Entries> power;
        for (std::size_t length = 1;; ++length) {
            step();
            // dim K_k - dim K_(k-1) counts chains of length at least k,
            // where K_k = ker N^k and N = A - lambda I.
            const auto dimension = current.vectors.cols;
            if (dimension <= previous.cols || dimension > root.multiplicity)
                throw Failure{ErrorCode::InternalInvariant, "invalid generalized eigenspace dimension"};
            const auto width = dimension - previous.cols;
            std::optional<Kernel> next;
            std::size_t extensions = 0;
            if (dimension < root.multiplicity) {
                power = product(power ? *power : shifted, shifted);
                next = jordan_kernel(*power);
                if (next->vectors.cols <= dimension || next->vectors.cols - dimension > width)
                    throw Failure{ErrorCode::InternalInvariant, "invalid Jordan chain count"};
                extensions = next->vectors.cols - dimension;
            }
            if (width > extensions) {
                // Tails for length k complement K_(k-1) + N K_(k+1) in K_k.
                // The free rows give coordinates in K_k, so nonpivot columns
                // of the transposed subspace select independent unit vectors.
                auto excluded = blank(sum(previous.cols, next ? next->vectors.cols : 0), dimension);
                for (std::size_t j = 0; j < dimension; ++j) {
                    step();
                    const auto row = current.free[j];
                    for (std::size_t i = 0; i < previous.cols; ++i) {
                        step();
                        excluded.at(i, j) = previous.at(row, i);
                    }
                    if (next) {
                        for (std::size_t i = 0; i < next->vectors.cols; ++i) {
                            step();
                            excluded.at(previous.cols + i, j) = product_entry(shifted, next->vectors, row, i);
                        }
                    }
                }
                const auto tails = free_columns(eliminate(std::move(excluded), dimension, Reduction::Echelon), dimension);
                if (tails.size() != width - extensions)
                    throw Failure{ErrorCode::InternalInvariant, "invalid Jordan quotient dimension"};
                for (std::size_t j = tails.size(); j-- > 0;) {
                    for (std::size_t k = 0; k < length; ++k) {
                        step();
                        const auto col = --end;
                        form.at(col, col) = root.value;
                        if (k != 0) form.at(col, col + 1) = one_;
                        for (std::size_t row = 0; row < n; ++row) {
                            step();
                            vectors.at(row, col) = k == 0 ? current.vectors.at(row, tails[j]) :
                                product_entry(shifted, vectors, row, col + 1);
                        }
                    }
                }
            }
            if (!next) break;
            previous = std::move(current.vectors);
            current = std::move(*next);
        }
    }
    JordanForm jordan(const Entries &input) {
        const auto roots = resolved_spectrum(input);
        const auto n = input.rows;
        auto vectors = blank(n, n), form = blank(n, n);
        std::size_t end = 0;
        for (const auto &root : roots) {
            step();
            if (root.multiplicity > n - end)
                throw Failure{ErrorCode::InternalInvariant, "spectrum multiplicity exceeds matrix size"};
            end += root.multiplicity;
            jordan_blocks(input, root, vectors, form, end);
        }
        if (end != n) throw Failure{ErrorCode::InternalInvariant, "incomplete characteristic spectrum"};
        auto p = finish(std::move(vectors), false), j = finish(std::move(form), false);
        take(execution_.nodes(sum(detail::ExpressionAccess::get(p)->occurrences,
                                  detail::ExpressionAccess::get(j)->occurrences)));
        return {std::move(p), std::move(j)};
    }
    Expression transform(Expression angle, bool reflect) {
        scalar(angle);
        require(angle, Property::Real);
        angle = exact_entry(std::move(angle));
        if (reflect) angle = arithmetic(Kind::Multiply, take(integer(2, context())), std::move(angle));
        auto cosine = simplified(take(apply(Function::Cos, angle, context())));
        auto sine = simplified(take(apply(Function::Sin, std::move(angle), context())));
        return reflect ? take(matrix(2, 2, {cosine, sine, sine, negative(cosine)}, context())) :
            take(matrix(2, 2, {cosine, negative(sine), sine, cosine}, context()));
    }

    Expression exact_entry(Expression value) {
        auto result = take(detail::exact_stored_entry(std::move(value), precision_, execution_));
        if (!result) throw Unresolved{};
        return std::move(*result);
    }

private:
    Execution execution_;
    Expression zero_;
    Expression one_;
    std::int64_t precision_ = 0;
    std::vector<semantics::Condition> conditions_;
};

template<class T, class F>
Outcome<std::optional<T>> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<T>> {
        try {
            MatrixWork work(context);
            return std::optional<T>{call(work)};
        } catch (const Unresolved &) {
            return std::optional<T>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<std::optional<Expression>> product_value(const Expression &left, const Expression &right,
                                                bool allow_column, Context &context,
                                                std::int64_t participating_precision = 0) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto a = work.shape(left);
        const bool column = allow_column && right && right.kind() == Kind::Vector;
        const auto b = column ? *right.shape() : work.shape(right);
        if (a.cols != b.rows)
            throw Failure{ErrorCode::InvalidArgument, "matrix product dimensions differ", 0, 0, FailureReason::DimensionMismatch};
        const auto l = work.entries(left), r = work.entries(right);
        return work.finish(work.product(l, r), column, participating_precision);
    });
}
} // namespace

Outcome<std::optional<Expression>> multiply(Expression left, Expression right, Context &context) {
    return product_value(left, right, false, context);
}
Outcome<Expression> identity(std::size_t size, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            MatrixWork work(context);
            return work.output(work.identity(size));
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
Outcome<Expression> diagonal(Expression entries, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            MatrixWork work(context);
            if (!entries || entries.kind() != Kind::Vector)
                return Failure{ErrorCode::InvalidArgument, "diagonal requires an explicit vector"};
            const auto n = entries.child_count();
            work.right_shape(entries, n);
            auto result = work.blank(n, n);
            for (std::size_t i = 0; i < n; ++i) {
                work.step();
                result.at(i, i) = take(entries.child(i));
            }
            return work.output(std::move(result));
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
Outcome<std::optional<Expression>> adjoint(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix);
        return work.finish(work.adjoint(work.entries(matrix, Property::Defined)), false);
    });
}
Outcome<std::optional<Expression>> integer_power(Expression matrix, std::int64_t exponent, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto dimensions = work.shape(matrix, true, exponent != 0);
        if (exponent == 0) return work.output(work.identity(dimensions.rows));
        return work.finish(work.integer_power(work.entries(matrix), exponent), false);
    });
}
Outcome<std::optional<Expression>> natural_power(Expression matrix, Expression exponent, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto dimensions = work.shape(matrix, true);
        work.scalar(exponent);
        work.require(exponent, Property::Natural);
        exponent = work.exact_entry(std::move(exponent));
        if (const auto n = take(numbers::to_int64(exponent, context))) {
            if (*n == 0) return work.output(work.identity(dimensions.rows));
            return work.finish(work.integer_power(work.entries(matrix), *n), false);
        }
        return work.finish(work.matrix_function(work.entries(matrix), exponent, false), false);
    });
}
Outcome<std::optional<Expression>> exponential(Expression matrix, Expression t, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        work.scalar(t);
        work.require(t, Property::Finite);
        t = work.exact_entry(std::move(t));
        return work.finish(work.matrix_function(work.entries(matrix), t, true), false);
    });
}
Outcome<std::optional<Expression>> elementwise(
    Expression left, Expression right, Elementwise operation, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        Kind kind;
        switch (operation) {
        case Elementwise::Add: kind = Kind::Add; break;
        case Elementwise::Subtract: kind = Kind::Subtract; break;
        case Elementwise::Multiply: kind = Kind::Multiply; break;
        case Elementwise::Divide: kind = Kind::Divide; break;
        case Elementwise::Power: kind = Kind::Power; break;
        default: throw Failure{ErrorCode::InvalidArgument, "unknown elementwise operation"};
        }
        if (!left || !right) throw Failure{ErrorCode::InvalidArgument, "invalid elementwise operand"};
        const auto a = left.shape(), b = right.shape();
        if (!a || !b) throw Unresolved{};
        const auto supported = [](ShapeKind shape) {
            return shape == ShapeKind::Scalar || shape == ShapeKind::Vector || shape == ShapeKind::Matrix;
        };
        if (!supported(a->kind) || !supported(b->kind) ||
            (a->kind != ShapeKind::Scalar && b->kind != ShapeKind::Scalar && !(*a == *b)))
            throw Failure{ErrorCode::InvalidArgument, "elementwise operand shapes differ", 0, 0, FailureReason::DimensionMismatch};
        const auto scalar = [&](Expression value) {
            work.scalar(value);
            work.require(value, Property::Defined);
            return work.exact_entry(std::move(value));
        };
        const auto array = [&](const Expression &value) {
            if (value.kind() != Kind::Vector && value.kind() != Kind::Matrix) throw Unresolved{};
            work.right_shape(value, value.shape()->rows);
            return work.entries(value, Property::Defined);
        };
        const auto apply = [&](Expression a, Expression b) {
            if (kind == Kind::Divide) work.require(b, Property::Nonzero);
            auto result = work.arithmetic(kind, std::move(a), std::move(b));
            work.require(result, Property::Defined);
            return result;
        };
        if (a->kind == ShapeKind::Scalar && b->kind == ShapeKind::Scalar) {
            auto l = scalar(std::move(left)), r = scalar(std::move(right));
            return work.finish(apply(std::move(l), std::move(r)));
        }
        if (a->kind == ShapeKind::Scalar) {
            const auto l = scalar(std::move(left));
            auto result = array(right);
            for (auto &entry : result.values) {
                work.step();
                entry = apply(l, std::move(entry));
            }
            return work.finish(std::move(result), b->kind == ShapeKind::Vector);
        }
        auto result = array(left);
        if (b->kind == ShapeKind::Scalar) {
            const auto r = scalar(std::move(right));
            for (auto &entry : result.values) {
                work.step();
                entry = apply(std::move(entry), r);
            }
        } else {
            auto r = array(right);
            for (std::size_t i = 0; i < result.values.size(); ++i) {
                work.step();
                result.values[i] = apply(std::move(result.values[i]), std::move(r.values[i]));
            }
        }
        return work.finish(std::move(result), a->kind == ShapeKind::Vector);
    });
}
Outcome<std::optional<Expression>> solve_triangular(
    Expression coefficients, Expression rhs, bool upper, bool unit_diagonal, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto a = work.shape(coefficients, true, false);
        const auto b = work.right_shape(rhs, a.rows);
        const auto input = work.triangular_entries(coefficients, upper, unit_diagonal);
        auto right = work.entries(rhs);
        return work.finish(work.triangular_solve(input, std::move(right), upper, unit_diagonal),
                           b.kind == ShapeKind::Vector);
    });
}
Outcome<std::optional<Expression>> least_squares(Expression coefficients, Expression rhs, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto a = work.shape(coefficients), b = work.right_shape(rhs, a.rows);
        const auto input = work.entries(coefficients);
        return work.finish(work.minimum_norm(input, work.entries(rhs)), b.kind == ShapeKind::Vector);
    });
}
Outcome<std::optional<Expression>> lu_solve(const LUFactorization &factor, Expression rhs, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto p = work.shape(factor.permutation, true), l = work.shape(factor.lower, true, false),
                   u = work.shape(factor.upper, true, false);
        if (p.rows != l.rows || l.rows != u.rows)
            throw Failure{ErrorCode::InvalidArgument, "LU factor dimensions differ", 0, 0, FailureReason::DimensionMismatch};
        const auto b = work.right_shape(rhs, p.rows);
        const auto permutation = work.entries(factor.permutation);
        const auto lower = work.triangular_entries(factor.lower, false, true),
                   upper = work.triangular_entries(factor.upper, true, false);
        auto right = work.product(permutation, work.entries(rhs));
        right = work.triangular_solve(lower, std::move(right), false, true);
        return work.finish(work.triangular_solve(upper, std::move(right), true, false),
                           b.kind == ShapeKind::Vector);
    });
}
Outcome<std::optional<Expression>> qr_solve(const QRFactorization &factor, Expression rhs, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto q = work.shape(factor.orthogonal), r = work.shape(factor.upper, true, false);
        if (q.rows < q.cols || q.cols != r.rows)
            throw Failure{ErrorCode::InvalidArgument, "QR factor dimensions differ", 0, 0, FailureReason::DimensionMismatch};
        const auto b = work.right_shape(rhs, q.rows);
        const auto orthogonal = work.transpose(work.entries(factor.orthogonal, Property::Real)),
                   upper = work.triangular_entries(factor.upper, true, false, Property::Real);
        auto right = work.product(orthogonal, work.entries(rhs, Property::Real));
        return work.finish(work.triangular_solve(upper, std::move(right), true, false),
                           b.kind == ShapeKind::Vector);
    });
}
Outcome<std::optional<Expression>> cholesky_solve(Expression lower, Expression rhs, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto a = work.shape(lower, true, false), b = work.right_shape(rhs, a.rows);
        auto input = work.triangular_entries(lower, false, false, Property::Real);
        auto right = work.triangular_solve(input, work.entries(rhs, Property::Real), false, false);
        input = work.transpose(std::move(input));
        return work.finish(work.triangular_solve(input, std::move(right), true, false),
                           b.kind == ShapeKind::Vector);
    });
}
Outcome<Expression> transpose(Expression matrix, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            MatrixWork work(context);
            const auto dimensions = work.shape(matrix);
            Entries entries{dimensions.cols, dimensions.rows, {}};
            entries.values.reserve(work.count(dimensions.rows, dimensions.cols));
            for (std::size_t i = 0; i < matrix.child_count(); ++i) {
                work.step();
                const auto source = (i % dimensions.rows) * dimensions.cols + i / dimensions.rows;
                entries.values.push_back(take(matrix.child(source)));
            }
            return work.output(std::move(entries));
        } catch (const Failure &failure) {
            return failure;
        } catch (const Unresolved &) {
            return Failure{ErrorCode::InvalidArgument, "transpose requires an explicit matrix"};
        }
    });
}
Outcome<std::optional<QRFactorization>> qr(Expression matrix, Context &context) {
    return run<QRFactorization>(context, [&](MatrixWork &work) {
        const auto dimensions = work.shape(matrix);
        auto entries = work.entries(matrix, Property::Real);
        if (dimensions.cols > dimensions.rows) throw Unresolved{};
        return work.qr(std::move(entries));
    });
}
Outcome<std::optional<Expression>> cholesky(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        return work.cholesky(work.entries(matrix, Property::Real));
    });
}
Outcome<std::optional<Expression>> pseudoinverse(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix);
        return work.finish(work.minimum_norm(work.entries(matrix)), false);
    });
}
Outcome<std::optional<QuadraticClassification>> classify_quadratic_form(Expression matrix, Context &context) {
    return run<QuadraticClassification>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        return work.classify_quadratic_form(work.entries(matrix, Property::Real));
    });
}
Outcome<std::optional<PositiveDefinitenessRegions>> positive_definiteness_regions(
    Expression matrix, Expression parameter, Context &context) {
    return run<PositiveDefinitenessRegions>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        work.scalar(parameter);
        if (parameter.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "matrix parameter must be a symbol"};
        detail::AssumptionScope scope(context, parameter, BindingDomain::Real);
        return work.positive_regions(work.entries(matrix, Property::Real), parameter);
    });
}
Outcome<std::optional<semantics::Result>> gram_schmidt(Expression column_vectors, bool normalize, Context &context) {
    return run<semantics::Result>(context, [&](MatrixWork &work) {
        work.shape(column_vectors);
        auto input = work.conditional_entries(column_vectors, Property::Real);
        return work.conditional(work.gram_schmidt(std::move(input), normalize));
    });
}
Outcome<std::optional<semantics::Result>> quadratic_form_matrix(
    Expression expression, const std::vector<Expression> &variables, Context &context) {
    return run<semantics::Result>(context, [&](MatrixWork &work) {
        work.scalar(expression);
        work.count(variables.size(), 1);
        for (std::size_t i = 0; i < variables.size(); ++i) {
            work.scalar(variables[i]);
            if (variables[i].kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "quadratic variables must be distinct symbols"};
            for (std::size_t j = 0; j < i; ++j) {
                work.step();
                if (variables[i].symbol_name() == variables[j].symbol_name())
                    throw Failure{ErrorCode::InvalidArgument, "quadratic variables must be distinct symbols"};
            }
        }
        if (expression.precision() != 0) throw Unresolved{};
        auto result = work.blank(variables.size(), variables.size());
        work.quadratic_coefficients(std::move(expression), variables, 0, 0, {}, result);
        return work.conditional(work.output(std::move(result)));
    });
}
Outcome<std::optional<Expression>> trace(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto dimensions = work.shape(matrix, true);
        work.require(matrix, Property::Defined);
        auto result = work.zero();
        for (std::size_t i = 0; i < dimensions.rows; ++i) {
            work.step();
            result = work.arithmetic(Kind::Add, std::move(result),
                work.exact_entry(take(matrix.child(i * dimensions.cols + i))));
        }
        return work.finish(std::move(result));
    });
}
Outcome<std::optional<Expression>> kronecker(Expression left, Expression right, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto a_shape = work.shape(left), b_shape = work.shape(right);
        const auto rows = work.dimension_product(a_shape.rows, b_shape.rows);
        const auto cols = work.dimension_product(a_shape.cols, b_shape.cols);
        work.count(rows, cols);
        const auto a = work.entries(left, Property::Defined), b = work.entries(right, Property::Defined);
        auto result = work.blank(rows, cols);
        if (!result.values.empty()) {
            for (std::size_t i = 0; i < a.rows; ++i) {
                work.step();
                for (std::size_t j = 0; j < a.cols; ++j) {
                    work.step();
                    for (std::size_t k = 0; k < b.rows; ++k) {
                        work.step();
                        for (std::size_t l = 0; l < b.cols; ++l) {
                            work.step();
                            result.at(i * b.rows + k, j * b.cols + l) =
                                work.arithmetic(Kind::Multiply, a.at(i, j), b.at(k, l));
                        }
                    }
                }
            }
        }
        return work.finish(work.output(std::move(result)));
    });
}
Outcome<std::optional<Expression>> norm(Expression matrix, Norm kind, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix);
        return work.finish(work.norm(work.entries(matrix, Property::Defined), kind));
    });
}
Outcome<std::optional<LUFactorization>> lu(Expression matrix, Context &context) {
    return run<LUFactorization>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        auto factors = work.lu(work.entries(matrix));
        return LUFactorization{work.finish(work.output(std::move(factors[0]))),
                               work.finish(work.output(std::move(factors[1]))),
                               work.finish(work.output(std::move(factors[2])))};
    });
}
Outcome<std::optional<ProductCheck>> check_product(
    Expression left, Expression right, Expression expected, Context &context) {
    return run<ProductCheck>(context, [&](MatrixWork &work) {
        const auto a = work.shape(left), b = work.shape(right), c = work.shape(expected);
        if (a.cols != b.rows || a.rows != c.rows || b.cols != c.cols)
            throw Failure{ErrorCode::InvalidArgument, "product certificate dimensions differ", 0, 0, FailureReason::DimensionMismatch};
        const auto l = work.entries(left), r = work.entries(right);
        return work.check_product(l, r, work.entries(expected));
    });
}
Outcome<std::optional<Expression>> determinant(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        return work.finish(work.det(work.entries(matrix)));
    });
}
Outcome<std::optional<Expression>> characteristic_polynomial(Expression matrix, Expression variable, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto shape = work.shape(matrix, true);
        work.scalar(variable);
        if (variable.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "characteristic polynomial variable must be a symbol"};
        auto coefficients = work.characteristic(work.entries(matrix));
        for (auto &coefficient : coefficients) {
            work.step();
            if (shape.rows % 2 != 0) coefficient = work.negative(std::move(coefficient));
            coefficient = work.finish(std::move(coefficient));
        }
        auto result = std::move(coefficients.front());
        for (std::size_t i = 1; i < coefficients.size(); ++i) {
            work.step();
            result = take(lmcas::add(take(lmcas::multiply(std::move(result), variable, context)),
                                    std::move(coefficients[i]), context));
        }
        return result;
    });
}
Outcome<std::optional<Expression>> minimal_polynomial(Expression matrix, Expression variable, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        work.scalar(variable);
        if (variable.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "minimal polynomial variable must be a symbol"};
        return work.minimal_polynomial(matrix, variable);
    });
}
Outcome<std::optional<std::size_t>> rank(Expression matrix, Context &context) {
    return run<std::size_t>(context, [&](MatrixWork &work) {
        const auto shape = work.shape(matrix);
        return work.eliminate(work.entries(matrix), shape.cols, Reduction::Echelon).pivots.size();
    });
}
Outcome<std::optional<std::vector<RankCase>>> rank_cases(Expression matrix, Context &context) {
    return run<std::vector<RankCase>>(context, [&](MatrixWork &work) {
        work.shape(matrix);
        return work.rank_cases(work.conditional_entries(matrix, Property::Finite));
    });
}
Outcome<std::optional<RowReduction>> rref_with_pivots(Expression matrix, Context &context) {
    return run<RowReduction>(context, [&](MatrixWork &work) {
        const auto shape = work.shape(matrix);
        auto result = work.eliminate(work.entries(matrix), shape.cols);
        return RowReduction{work.finish(std::move(result.matrix), false), std::move(result.pivots)};
    });
}
Outcome<std::optional<Expression>> rref(Expression matrix, Context &context) {
    auto result = rref_with_pivots(std::move(matrix), context);
    if (!result) return result.error();
    if (!result.value()) return std::optional<Expression>{};
    return std::optional<Expression>{std::move(result.value()->matrix)};
}
Outcome<std::optional<Expression>> nullspace(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        const auto shape = work.shape(matrix);
        auto result = work.eliminate(work.entries(matrix), shape.cols);
        return work.finish(work.output(work.basis(result, shape.cols, work.free_columns(result, shape.cols))));
    });
}
Outcome<std::optional<HermiteForm>> hermite(Expression matrix, Context &context) {
    return run<HermiteForm>(context, [&](MatrixWork &work) {
        work.shape(matrix);
        return work.hermite(work.entries(matrix, Property::Integer));
    });
}
Outcome<std::optional<SmithForm>> smith(Expression matrix, Context &context) {
    return run<SmithForm>(context, [&](MatrixWork &work) {
        work.shape(matrix);
        return work.smith(work.entries(matrix, Property::Integer));
    });
}
Outcome<std::optional<Expression>> inverse(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        return work.square_solution(matrix, nullptr, false, false);
    });
}
Outcome<std::optional<Expression>> solve_left(Expression coefficients, Expression rhs, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        return work.square_solution(coefficients, &rhs, false, false);
    });
}
Outcome<std::optional<Expression>> solve_right(Expression rhs, Expression coefficients, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        return work.square_solution(coefficients, &rhs, true, false);
    });
}
Outcome<std::optional<semantics::Result>> solve_square(
    Expression coefficients, std::optional<Expression> rhs, bool right, Context &context) {
    return run<semantics::Result>(context, [&](MatrixWork &work) {
        return work.conditional(work.square_solution(coefficients, rhs ? &*rhs : nullptr, right, true));
    });
}
Outcome<std::optional<LinearSolution>> solve(Expression coefficients, Expression rhs, Context &context) {
    return run<LinearSolution>(context, [&](MatrixWork &work) -> LinearSolution {
        const auto shape = work.shape(coefficients);
        if (!rhs)
            throw Failure{ErrorCode::InvalidArgument, "linear system right hand side has incompatible shape", 0, 0, FailureReason::DimensionMismatch};
        const auto rhs_shape = rhs.shape();
        if (!rhs_shape) throw Unresolved{};
        if ((rhs_shape->kind != ShapeKind::Vector && rhs_shape->kind != ShapeKind::Matrix) ||
            rhs_shape->cols != 1 || rhs_shape->rows != shape.rows)
            throw Failure{ErrorCode::InvalidArgument, "linear system right hand side has incompatible shape", 0, 0, FailureReason::DimensionMismatch};
        if (rhs.kind() != Kind::Vector && rhs.kind() != Kind::Matrix) throw Unresolved{};
        auto input = work.entries(coefficients), right = work.entries(rhs);
        auto augmented = work.blank(shape.rows, work.sum(shape.cols, 1));
        for (std::size_t row = 0; row < shape.rows; ++row) {
            work.step();
            bool zero_row = true;
            for (std::size_t col = 0; col < shape.cols; ++col) {
                work.step();
                if (zero_row)
                    zero_row = work.nonzero(input.at(row, col)) == Verdict::Disproven;
                augmented.at(row, col) = std::move(input.at(row, col));
            }
            augmented.at(row, shape.cols) = std::move(right.at(row, 0));
            if (zero_row && work.nonzero(augmented.at(row, shape.cols)) == Verdict::Proven)
                return InconsistentSolution{};
        }
        auto result = work.eliminate(std::move(augmented), shape.cols);
        bool unknown = false;
        for (std::size_t row = result.pivots.size(); row < shape.rows; ++row) {
            work.step();
            const auto proof = work.nonzero(result.matrix.at(row, shape.cols));
            if (proof == Verdict::Proven) return InconsistentSolution{};
            unknown = unknown || proof == Verdict::Undetermined;
        }
        if (unknown) throw Unresolved{};
        auto values = work.blank(shape.cols, 1);
        for (std::size_t row = 0; row < result.pivots.size(); ++row) {
            work.step();
            values.at(result.pivots[row], 0) = result.matrix.at(row, shape.cols);
        }
        auto particular = take(vector(std::move(values.values), context));
        if (result.pivots.size() == shape.cols) return work.finish(LinearSolution{UniqueSolution{std::move(particular)}});
        auto free = work.free_columns(result, shape.cols);
        auto basis = work.output(work.basis(result, shape.cols, free));
        return work.finish(LinearSolution{ParametricSolution{std::move(particular), std::move(basis), std::move(free)}});
    });
}
Outcome<std::optional<Expression>> rotation(Expression angle, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) { return work.finish(work.transform(std::move(angle), false)); });
}
Outcome<std::optional<Expression>> reflection(Expression angle, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) { return work.finish(work.transform(std::move(angle), true)); });
}
Outcome<std::optional<Expression>> scaling(Expression sx, Expression sy, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.scalar(sx);
        work.scalar(sy);
        work.require(sx, Property::Real);
        work.require(sy, Property::Real);
        sx = work.exact_entry(std::move(sx));
        sy = work.exact_entry(std::move(sy));
        return work.finish(take(matrix(2, 2, {std::move(sx), work.zero(), work.zero(), std::move(sy)}, context)));
    });
}

Outcome<std::optional<Expression>> eigenvalues(Expression matrix, Context &context) {
    return run<Expression>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        return work.finish(take(vector(work.eigenvalues(work.entries(matrix)), context)));
    });
}
Outcome<std::optional<std::vector<Eigenspace>>> eigenspaces(Expression matrix, Context &context) {
    return run<std::vector<Eigenspace>>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        return work.eigenspaces(work.entries(matrix));
    });
}
Outcome<std::optional<bool>> diagonalizable(Expression matrix, Context &context) {
    return run<bool>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        return work.diagonalizable(work.entries(matrix));
    });
}
Outcome<std::optional<PrincipalComponent>> leading_principal_component(Expression covariance, Context &context) {
    return run<PrincipalComponent>(context, [&](MatrixWork &work) {
        work.shape(covariance, true);
        return work.leading_component(work.entries(covariance, Property::Real));
    });
}
Outcome<std::optional<JordanForm>> jordan(Expression matrix, Context &context) {
    return run<JordanForm>(context, [&](MatrixWork &work) {
        work.shape(matrix, true);
        return work.jordan(work.entries(matrix));
    });
}

} // namespace lmcas::linear_algebra

namespace lmcas::detail {
Outcome<std::optional<Expression>> exact_stored_entry(
    Expression value, std::int64_t &precision, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        auto step = execution.step();
        if (!step) return step.error();
        Recursion recursion(execution);
        if (!recursion) return recursion.error();
        precision = std::max(precision, value.precision());
        if (const auto *numeric = number(value)) {
            if (!numeric->is_approximate()) return std::optional<Expression>{std::move(value)};
            auto result = make_number(numeric->exact_value(execution), execution);
            if (!result) return result.error();
            return std::optional<Expression>{std::move(result).value()};
        }
        if (value.precision() == 0) return std::optional<Expression>{std::move(value)};
        if (value.kind() == Kind::Quantity) {
            auto coefficient = exact_stored_entry(value.child(0).value(), precision, execution);
            if (!coefficient) return coefficient.error();
            if (!coefficient.value()) return std::optional<Expression>{};
            auto result = rebuild_structure(value, {std::move(*coefficient.value())}, execution);
            if (!result) return result.error();
            return std::optional<Expression>{std::move(result).value()};
        }
        if (value.kind() == Kind::Complex) {
            auto real = exact_stored_entry(value.child(0).value(), precision, execution);
            if (!real) return real.error();
            if (!real.value()) return std::optional<Expression>{};
            auto imaginary = exact_stored_entry(value.child(1).value(), precision, execution);
            if (!imaginary) return imaginary.error();
            if (!imaginary.value()) return std::optional<Expression>{};
            auto result = checked_compound(Kind::Complex,
                {std::move(*real.value()), std::move(*imaginary.value())}, 0, 0, 0, execution);
            if (!result) return result.error();
            return std::optional<Expression>{std::move(result).value()};
        }
        auto evaluated = evaluate_numeric(value, value.precision(), execution);
        if (!evaluated) return evaluated.error();
        auto parts = numeric_parts(evaluated.value(), execution);
        if (!parts) return parts.error();
        if (!parts.value().real) return std::optional<Expression>{};
        return exact_stored_entry(std::move(evaluated).value(), precision, execution);
    });
}

Outcome<Expression> exact_product_sum(
    const Expression *left, std::size_t left_stride, const Expression *right,
    std::size_t right_stride, std::size_t count, Execution &execution) {
    return guarded([&]() -> Outcome<Expression> {
        const auto arithmetic = [&](Kind kind, Expression a, Expression b) -> Outcome<Expression> {
            auto result = binary(kind, std::move(a), std::move(b), execution);
            if (!result || number(result.value())) return result;
            auto simplified = semantics::simplify(result.value(), execution.context());
            if (!simplified) return simplified.error();
            return simplified.value().kind() == semantics::ResultKind::Value ?
                simplified.value().expression() : std::move(result).value();
        };
        if (count == 0) return integer(0, execution.context());
        auto first_step = execution.step();
        if (!first_step) return first_step.error();
        auto sum = arithmetic(Kind::Multiply, left[0], right[0]);
        if (!sum) return sum.error();
        for (std::size_t i = 1; i < count; ++i) {
            auto step = execution.step();
            if (!step) return step.error();
            auto term = arithmetic(Kind::Multiply, left[i * left_stride], right[i * right_stride]);
            if (!term) return term.error();
            sum = arithmetic(Kind::Add, std::move(sum).value(), std::move(term).value());
            if (!sum) return sum.error();
        }
        return sum;
    });
}

Outcome<std::optional<Expression>> matrix_product(
    const Expression &left, const Expression &right, Context &context, std::int64_t participating_precision) {
    return linear_algebra::product_value(left, right, true, context, participating_precision);
}
} // namespace lmcas::detail
