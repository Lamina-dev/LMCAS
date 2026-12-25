#include "sparse_internal.hpp"
#include <map>
#include <set>

namespace lmcas::sparse {
namespace {
using namespace detail_sparse;
using Row = std::map<std::size_t, Expression, IndexLess>;
using Index = std::set<std::size_t, IndexLess>;

[[noreturn]] void dimensions(const char *message) {
    throw Failure{ErrorCode::InvalidArgument, message, 0, 0, FailureReason::DimensionMismatch};
}
[[noreturn]] void singular() {
    throw Failure{ErrorCode::Domain, "singular sparse matrix", 0, 0, FailureReason::SingularMatrix};
}

struct Right {
    Shape shape;
    std::size_t width;
    std::vector<Expression> values;

    void subtract(std::size_t target, std::size_t source, const Expression &factor, Work &work) {
        for (std::size_t j = 0; j < width; ++j) {
            take(work.execution.step());
            auto &entry = values[target * width + j];
            entry = work.arithmetic(Kind::Subtract, std::move(entry),
                work.arithmetic(Kind::Multiply, factor, values[source * width + j]));
        }
    }
    void divide(std::size_t row, const Expression &pivot, Work &work) {
        for (std::size_t j = 0; j < width; ++j) {
            take(work.execution.step());
            auto &entry = values[row * width + j];
            entry = work.arithmetic(Kind::Divide, std::move(entry), pivot);
        }
    }
};
Right right_hand_side(const Expression &right, std::size_t rows, Work &work) {
    take(detail::measure(right, work.execution));
    if (!right.shape()) throw Unresolved{};
    const auto shape = *right.shape();
    if ((shape.kind != ShapeKind::Vector && shape.kind != ShapeKind::Matrix) || shape.rows != rows)
        dimensions("sparse right hand side has incompatible shape");
    if (right.kind() != Kind::Vector && right.kind() != Kind::Matrix) throw Unresolved{};
    return {shape, shape.kind == ShapeKind::Vector ? 1 : shape.cols, work.entries(right)};
}

/* LU updates rows, QR updates columns. The reverse index contains only active
 * coefficients, so a diagonal problem never scans a dense row or column. */
struct Active {
    std::vector<Row> rows;
    std::vector<Index> columns;
    std::vector<std::size_t> coordinates;
    std::size_t stored = 0;

    Active(const SparseData &input, bool transpose, Work &work) {
        auto count = input.columns;
        // Very wide CSR can have far more empty columns than stored entries.
        if (count > input.rows && count > input.values.size()) {
            coordinates = input.column_indices;
            std::sort(coordinates.begin(), coordinates.end(), IndexLess{&work.execution});
            coordinates.erase(std::unique(coordinates.begin(), coordinates.end()), coordinates.end());
            count = coordinates.size();
        }
        const auto height = transpose ? count : input.rows;
        const auto width = transpose ? input.rows : count;
        storage(sum(std::max(height, width), input.values.size()), work.execution);
        take(work.execution.step(sum(height, width)));
        rows.reserve(height);
        columns.reserve(width);
        for (std::size_t i = 0; i < height; ++i) rows.emplace_back(IndexLess{&work.execution});
        for (std::size_t j = 0; j < width; ++j) columns.emplace_back(IndexLess{&work.execution});
        for (std::size_t row = 0; row < input.rows; ++row) {
            for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
                auto entry = work.exact(input.values[i]);
                if (work.nonzero(entry) == Verdict::Disproven) continue;
                auto column = input.column_indices[i];
                if (!coordinates.empty())
                    column = static_cast<std::size_t>(std::lower_bound(coordinates.begin(), coordinates.end(),
                        column, IndexLess{&work.execution}) - coordinates.begin());
                const auto r = transpose ? column : row;
                const auto c = transpose ? row : column;
                rows[r].emplace_hint(rows[r].end(), c, std::move(entry));
                columns[c].emplace_hint(columns[c].end(), r);
                ++stored;
            }
        }
    }
    void subtract(std::size_t row, std::size_t col, const Expression &factor, const Expression &term, Work &work) {
        take(work.execution.step());
        auto &target = rows[row];
        auto found = target.lower_bound(col);
        const bool present = found != target.end() && found->first == col;
        auto value = work.arithmetic(Kind::Subtract, present ? found->second : work.zero,
            work.arithmetic(Kind::Multiply, factor, term));
        if (work.nonzero(value) == Verdict::Disproven) {
            if (present) { target.erase(found); columns[col].erase(row); --stored; }
        } else if (present) found->second = std::move(value);
        else {
            storage(sum(std::max(rows.size(), columns.size()), sum(stored, 1)), work.execution);
            target.emplace_hint(found, col, std::move(value));
            columns[col].insert(row);
            ++stored;
        }
    }
};

struct LU { SparseData permutation, lower, upper; };
LU factor_lu(const SparseData &input, bool solving, Work &work) {
    const auto n = input.rows;
    if (n != input.columns) dimensions("sparse LU requires a square matrix");
    Active active(input, false, work);
    auto &execution = work.execution;
    const auto one = take(integer(1, execution.context()));
    LU lu{blank(n, n, execution), blank(n, n, execution), blank(n, n, execution)};
    std::vector<bool> used(n);
    std::size_t next = 0;
    for (std::size_t k = 0; k < n; ++k) {
        take(execution.step());
        auto &candidates = active.columns[k];
        auto pivot = n;
        for (auto row : candidates) {
            const auto &entries = active.rows[row];
            if (work.nonzero(entries.find(k)->second) == Verdict::Proven) { pivot = row; break; }
        }
        if (pivot == n) {
            if (!candidates.empty()) throw Unresolved{};
            if (solving) singular();
            // An all-zero active column needs no elimination, even for singular LU.
            while (used[next]) { take(execution.step()); ++next; }
            pivot = next;
        }
        used[pivot] = true;
        append(lu.permutation, pivot, one, execution);
        lu.permutation.row_offsets[k + 1] = k + 1;
        auto &entries = active.rows[pivot];
        for (auto &[column, value] : entries) {
            if (column < k) append(lu.lower, column, std::move(value), execution);
            else {
                active.columns[column].erase(pivot);
                append(lu.upper, column, std::move(value), execution);
            }
        }
        append(lu.lower, k, one, execution);
        lu.lower.row_offsets[k + 1] = lu.lower.values.size();
        lu.upper.row_offsets[k + 1] = lu.upper.values.size();
        active.stored -= entries.size();
        entries.clear();
        const auto start = lu.upper.row_offsets[k];
        for (auto row : candidates) {
            auto &coefficient = active.rows[row].find(k)->second;
            // Keep the multiplier in the physical row until its pivot is selected.
            coefficient = work.arithmetic(Kind::Divide, std::move(coefficient), lu.upper.values[start]);
            for (auto j = start + 1; j < lu.upper.values.size(); ++j)
                active.subtract(row, lu.upper.column_indices[j], coefficient, lu.upper.values[j], work);
        }
        candidates.clear();
    }
    return lu;
}

enum class Triangle { UnitLower, Upper, UnitUpper, UnitUpperTranspose };
void triangular(const SparseData &a, Triangle triangle, Right &rhs, Work &work) {
    const bool backward = triangle == Triangle::Upper || triangle == Triangle::UnitUpper;
    for (std::size_t i = 0; i < a.rows; ++i) {
        take(work.execution.step());
        const auto row = backward ? a.rows - 1 - i : i;
        const Expression *pivot = nullptr;
        for (auto j = a.row_offsets[row]; j < a.row_offsets[row + 1]; ++j) {
            const auto col = a.column_indices[j];
            if (row == col) pivot = &a.values[j];
            else if (triangle == Triangle::UnitUpperTranspose) {
                if (col > row) rhs.subtract(col, row, a.values[j], work);
            } else if ((col > row) == backward)
                rhs.subtract(row, col, work.exact(a.values[j]), work);
        }
        if (triangle == Triangle::Upper) {
            if (!pivot) singular();
            const auto value = work.exact(*pivot);
            const auto proof = work.nonzero(value);
            if (proof == Verdict::Disproven) singular();
            if (proof == Verdict::Undetermined) throw Unresolved{};
            rhs.divide(row, value, work);
        }
    }
}
void solve_lu(const SparseData &p, const SparseData &l, const SparseData &u, Right &rhs, Work &work) {
    rhs.values = right_product(p, rhs.values, rhs.width, false, work);
    triangular(l, Triangle::UnitLower, rhs, work);
    triangular(u, Triangle::Upper, rhs, work);
}

/* Right-looking modified Gram-Schmidt: A = V T, V^T V = D. As in squeezed
 * sparse QR, dependent columns consume no pivot row. V is stored in CSC;
 * T has unit leading entries. Only explicit QR output needs square roots. */
struct OrthogonalColumns {
    SparseData vectors, upper;
    std::vector<Expression> squares;
};
OrthogonalColumns orthogonalize(const SparseData &input, bool transpose, Work &work) {
    Active active(input, !transpose, work);
    const auto n = active.rows.size();
    auto &execution = work.execution;
    const auto capacity = std::max<std::size_t>(1, std::min(n, active.columns.size()));
    const auto one = take(integer(1, execution.context()));
    OrthogonalColumns result{blank(capacity, transpose ? input.columns : input.rows, execution),
        blank(capacity, transpose ? input.rows : input.columns, execution), {}};
    auto &v = result.vectors, &t = result.upper;
    result.squares.reserve(capacity);
    for (std::size_t k = 0; k < n; ++k) {
        take(execution.step());
        Row products(IndexLess{&execution});
        auto &column = active.rows[k];
        if (column.empty()) continue;
        const auto pivot = result.squares.size();
        if (pivot == capacity) break;
        for (auto &[row, value] : column) {
            auto &neighbors = active.columns[row];
            neighbors.erase(k);
            for (auto j : neighbors) {
                auto term = work.arithmetic(Kind::Multiply, value, active.rows[j].find(row)->second);
                auto [at, inserted] = products.try_emplace(j, std::move(term));
                if (!inserted) at->second = work.arithmetic(Kind::Add, std::move(at->second), std::move(term));
            }
            append(v, row, std::move(value), execution);
        }
        active.stored -= column.size();
        column.clear();
        v.row_offsets[pivot + 1] = v.values.size();
        const auto start = v.row_offsets[pivot];
        const auto *entries = v.values.data() + start;
        auto square = take(detail::exact_product_sum(entries, 1, entries, 1, v.values.size() - start, execution));
        if (!detail::number(square)) work.require(square, Property::Positive, FailureReason::SingularMatrix);
        append(t, k, one, execution);
        for (auto &[j, dot] : products) {
            if (work.nonzero(dot) == Verdict::Disproven) continue;
            auto factor = work.arithmetic(Kind::Divide, std::move(dot), square);
            for (auto i = start; i < v.values.size(); ++i)
                active.subtract(j, v.column_indices[i], factor, v.values[i], work);
            append(t, j, std::move(factor), execution);
        }
        t.row_offsets[pivot + 1] = t.values.size();
        result.squares.push_back(std::move(square));
    }
    v.rows = t.rows = std::max<std::size_t>(result.squares.size(), 1);
    v.row_offsets.resize(v.rows + 1);
    t.row_offsets.resize(t.rows + 1);
    if (!active.coordinates.empty())
        for (auto &index : (transpose ? v : t).column_indices) {
            take(execution.step());
            index = active.coordinates[index];
        }
    return result;
}
void project(const OrthogonalColumns &factor, Right &rhs, bool transpose, Work &work) {
    if (!transpose) rhs.values = right_product(factor.vectors, rhs.values, rhs.width, false, work);
    for (std::size_t i = 0; i < factor.squares.size(); ++i) rhs.divide(i, factor.squares[i], work);
    if (transpose) rhs.values = right_product(factor.vectors, rhs.values, rhs.width, true, work);
}
void zero_solution(std::size_t columns, Right &rhs, Work &work) {
    const auto count = product(columns, rhs.width);
    storage(count, work.execution);
    take(work.execution.step(count));
    rhs.values.assign(count, work.zero);
}

// T has full row rank. For T^T = W U, T^+ = W (W^T W)^-1 U^-T.
void solve_row_system(const SparseData &t, Right &rhs, Work &work) {
    auto right = orthogonalize(t, true, work);
    if (right.squares.size() != t.rows) singular();
    triangular(right.upper, Triangle::UnitUpperTranspose, rhs, work);
    project(right, rhs, true, work);
}
void solve_qr(const SparseData &input, Right &rhs, Work &work) {
    const bool wide = input.rows < input.columns;
    auto factor = orthogonalize(input, wide, work);
    if (factor.squares.empty()) return zero_solution(input.columns, rhs, work);
    const auto &t = factor.upper;
    if (!wide) {
        project(factor, rhs, false, work);
        if (t.rows == t.columns) triangular(t, Triangle::UnitUpper, rhs, work);
        else solve_row_system(t, rhs, work);
    } else {
        // A = T^T V^T. Project onto range(T^T) before solving V^T x = y.
        if (t.rows == t.columns) triangular(t, Triangle::UnitUpperTranspose, rhs, work);
        else {
            auto left = orthogonalize(t, true, work);
            project(left, rhs, false, work);
            triangular(left.upper, Triangle::UnitUpper, rhs, work);
        }
        project(factor, rhs, true, work);
    }
}

/* Square-root-free Cholesky: A = L D L^T. Schur columns and factor columns
 * contain only their actual fill; positive D is checked before division. */
void cholesky(const SparseData &input, std::vector<Expression> entries, Right &rhs, Work &work) {
    const auto n = input.rows;
    std::vector<Row> columns;
    columns.reserve(n);
    for (std::size_t i = 0; i < n; ++i) { take(work.execution.step()); columns.emplace_back(IndexLess{&work.execution}); }
    std::size_t stored = 0;
    for (std::size_t row = 0; row < n; ++row)
        for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
            const auto col = input.column_indices[i];
            const auto *mirror = find(input, col, row, work.execution);
            const auto &other = mirror ? entries[mirror - input.values.data()] : work.zero;
            const auto symmetry = work.nonzero(work.arithmetic(Kind::Subtract, entries[i], other));
            if (symmetry == Verdict::Proven) throw Failure{ErrorCode::Domain, "Cholesky requires a symmetric matrix", 0, 0, FailureReason::NotPositiveDefinite};
            if (symmetry == Verdict::Undetermined) throw Unresolved{};
        }
    for (std::size_t row = 0; row < n; ++row)
        for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
            take(work.execution.step());
            const auto col = input.column_indices[i];
            if (col <= row && work.nonzero(entries[i]) != Verdict::Disproven) {
                columns[col].emplace(row, std::move(entries[i])); ++stored;
            }
        }
    storage(sum(n, stored), work.execution);
    std::vector<std::vector<std::pair<std::size_t, Expression>>> factors(n);
    std::vector<Expression> diagonal;
    diagonal.reserve(n);
    for (std::size_t k = 0; k < n; ++k) {
        take(work.execution.step());
        const auto found = columns[k].find(k);
        const auto pivot = found == columns[k].end() ? work.zero : found->second;
        work.require(pivot, Property::Positive, FailureReason::NotPositiveDefinite);
        diagonal.push_back(pivot);
        auto &factor = factors[k];
        factor.reserve(columns[k].size() - 1);
        for (auto entry = columns[k].upper_bound(k); entry != columns[k].end(); ++entry) {
            take(work.execution.step());
            storage(sum(n, sum(stored, 1)), work.execution);
            auto multiplier = work.arithmetic(Kind::Divide, entry->second, pivot);
            rhs.subtract(entry->first, k, multiplier, work);
            factor.emplace_back(entry->first, std::move(multiplier)); ++stored;
        }
        for (std::size_t j = 0; j < factor.size(); ++j) {
            const auto column = factor[j].first;
            const auto original = columns[k].find(column)->second;
            for (std::size_t i = j; i < factor.size(); ++i) {
                take(work.execution.step());
                const auto row = factor[i].first;
                auto at = columns[column].lower_bound(row);
                const bool present = at != columns[column].end() && at->first == row;
                auto value = work.arithmetic(Kind::Subtract, present ? at->second : work.zero,
                    work.arithmetic(Kind::Multiply, factor[i].second, original));
                if (work.nonzero(value) == Verdict::Disproven) {
                    if (present) { columns[column].erase(at); --stored; }
                } else if (present) at->second = std::move(value);
                else {
                    storage(sum(n, sum(stored, 1)), work.execution);
                    columns[column].emplace_hint(at, row, std::move(value)); ++stored;
                }
            }
        }
        stored -= columns[k].size();
        columns[k].clear();
    }
    for (std::size_t k = n; k-- > 0;) {
        rhs.divide(k, diagonal[k], work);
        for (const auto &entry : factors[k]) rhs.subtract(k, entry.first, entry.second, work);
    }
}
} // namespace

Outcome<std::optional<LUFactorization>> lu(const Matrix &value, Context &context) {
    return arithmetic<LUFactorization>(context, [&](Work &work) {
        auto factor = factor_lu(data(value, work.execution), false, work);
        return LUFactorization{publish(std::move(factor.permutation), work.execution),
            work.finish(std::move(factor.lower)), work.finish(std::move(factor.upper))};
    });
}

Outcome<std::optional<std::size_t>> rank(const Matrix &value, Context &context) {
    return arithmetic<std::size_t>(context, [&](Work &work) {
        const auto &input = data(value, work.execution);
        return orthogonalize(input, input.rows < input.columns, work).squares.size();
    });
}

Outcome<std::optional<QRFactorization>> qr(const Matrix &value, Context &context) {
    return arithmetic<QRFactorization>(context, [&](Work &work) {
        const auto &input = data(value, work.execution);
        auto factor = orthogonalize(input, false, work);
        auto &v = factor.vectors, &t = factor.upper;
        if (factor.squares.empty()) {
            append(v, 0, take(integer(1, context)), work.execution);
            v.row_offsets[1] = 1;
        }
        for (std::size_t row = 0; row < factor.squares.size(); ++row) {
            const auto &square = factor.squares[row];
            auto root = work.simplified(take(apply(Function::Sqrt, square, context)));
            t.values[t.row_offsets[row]] = root;
            for (auto i = t.row_offsets[row] + 1; i < t.row_offsets[row + 1]; ++i)
                t.values[i] = work.arithmetic(Kind::Multiply, std::move(t.values[i]), root);
            for (auto i = v.row_offsets[row]; i < v.row_offsets[row + 1]; ++i)
                v.values[i] = work.arithmetic(Kind::Divide, std::move(v.values[i]), root);
        }
        return QRFactorization{work.finish(transposed(v, work.execution)), work.finish(std::move(t))};
    });
}

Outcome<std::optional<Expression>> lu_solve(const LUFactorization &factor, Expression right, Context &context) {
    return arithmetic<Expression>(context, [&](Work &work) {
        const auto &p = data(factor.permutation, work.execution), &l = data(factor.lower, work.execution),
                   &u = data(factor.upper, work.execution);
        if (p.rows != p.columns || l.rows != p.rows || l.columns != p.rows || u.rows != p.rows || u.columns != p.rows)
            dimensions("sparse LU factor dimensions differ");
        auto rhs = right_hand_side(right, p.rows, work);
        solve_lu(p, l, u, rhs, work);
        return work.finish(std::move(rhs.values), p.rows, rhs.shape);
    });
}

Outcome<std::optional<Expression>> qr_solve(const QRFactorization &factor, Expression right, Context &context) {
    return arithmetic<Expression>(context, [&](Work &work) {
        const auto &q = data(factor.orthogonal, work.execution), &r = data(factor.upper, work.execution);
        if (q.rows < q.columns || q.columns != r.rows || r.rows > r.columns)
            dimensions("sparse QR factor dimensions differ");
        auto rhs = right_hand_side(right, q.rows, work);
        rhs.values = right_product(q, rhs.values, rhs.width, true, work);
        if (r.rows == 1 && std::all_of(r.values.begin(), r.values.end(), [&](const Expression &entry) {
                return work.nonzero(work.exact(entry)) == Verdict::Disproven;
            })) zero_solution(r.columns, rhs, work);
        else if (r.rows == r.columns) triangular(r, Triangle::Upper, rhs, work);
        else {
            // Cancel each common normalization radical before the second QR.
            auto t = blank(r.rows, r.columns, work.execution);
            for (std::size_t row = 0; row < r.rows; ++row) {
                for (auto j = r.row_offsets[row]; j < r.row_offsets[row + 1]; ++j) {
                    if (r.column_indices[j] < row) continue;
                    auto entry = work.exact(r.values[j]);
                    if (work.nonzero(entry) == Verdict::Disproven) continue;
                    append(t, r.column_indices[j], std::move(entry), work.execution);
                }
                t.row_offsets[row + 1] = t.values.size();
                if (t.row_offsets[row] == t.values.size()) singular();
                const auto pivot = t.values[t.row_offsets[row]];
                if (work.nonzero(pivot) != Verdict::Proven) throw Unresolved{};
                rhs.divide(row, pivot, work);
                for (auto j = t.row_offsets[row]; j < t.values.size(); ++j)
                    t.values[j] = work.arithmetic(Kind::Divide, std::move(t.values[j]), pivot);
            }
            solve_row_system(t, rhs, work);
        }
        return work.finish(std::move(rhs.values), r.columns, rhs.shape);
    });
}

Outcome<std::optional<Expression>> solve(const Matrix &value, Expression right, DirectMethod method, Context &context) {
    return arithmetic<Expression>(context, [&](Work &work) {
        const auto &input = data(value, work.execution);
        if (method != DirectMethod::QR && input.rows != input.columns)
            dimensions("sparse direct solve requires a square matrix");
        if (method != DirectMethod::LU && method != DirectMethod::QR && method != DirectMethod::Cholesky)
            throw Failure{ErrorCode::InvalidArgument, "invalid sparse direct solve"};
        auto rhs = right_hand_side(right, input.rows, work);
        if (method == DirectMethod::LU) {
            auto factor = factor_lu(input, true, work);
            solve_lu(factor.permutation, factor.lower, factor.upper, rhs, work);
        } else if (method == DirectMethod::QR) solve_qr(input, rhs, work);
        else cholesky(input, work.entries(input.values), rhs, work);
        return work.finish(std::move(rhs.values), input.columns, rhs.shape);
    });
}
} // namespace lmcas::sparse
