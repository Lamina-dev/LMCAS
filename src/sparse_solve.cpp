#include "sparse_internal.hpp"
#include <map>
#include <set>

namespace lmcas::sparse {
namespace {
using namespace detail_sparse;
using Row = std::map<std::size_t, Expression, IndexLess>;
using Index = std::set<std::size_t, IndexLess>;

/* Rows keep their physical identity through pivoting. Only active entries
 * appear in the column index, so a diagonal/banded matrix never incurs a
 * dense pivot scan or dense elimination workspace. */
std::vector<Expression> lu(const SparseData &input, std::vector<Expression> entries,
                           std::vector<Expression> rhs, Work &work) {
    const auto n = input.rows;
    storage(sum(n, entries.size()), work.execution);
    std::vector<Row> rows;
    std::vector<Index> columns;
    rows.reserve(n); columns.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        take(work.execution.step());
        rows.emplace_back(IndexLess{&work.execution});
        columns.emplace_back(IndexLess{&work.execution});
    }
    std::size_t stored = 0;
    for (std::size_t row = 0; row < n; ++row)
        for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
            take(work.execution.step());
            if (work.nonzero(entries[i]) == Verdict::Disproven) continue;
            const auto col = input.column_indices[i];
            rows[row].emplace(col, std::move(entries[i]));
            columns[col].insert(row); ++stored;
        }
    std::vector<std::size_t> pivots;
    pivots.reserve(n);
    for (std::size_t k = 0; k < n; ++k) {
        take(work.execution.step());
        auto pivot = n;
        bool unknown = false;
        for (auto row : columns[k]) {
            const auto verdict = work.nonzero(rows[row].find(k)->second);
            if (verdict == Verdict::Proven) { pivot = row; break; }
            unknown = unknown || verdict == Verdict::Undetermined;
        }
        if (pivot == n) {
            if (unknown) throw Unresolved{};
            throw Failure{ErrorCode::Domain, "singular sparse matrix", 0, 0, FailureReason::SingularMatrix};
        }
        pivots.push_back(pivot);
        const auto diagonal = rows[pivot].find(k)->second;
        for (const auto &entry : rows[pivot]) columns[entry.first].erase(pivot);
        while (!columns[k].empty()) {
            const auto row = *columns[k].begin();
            const auto coefficient = rows[row].find(k);
            auto factor = work.arithmetic(Kind::Divide, coefficient->second, diagonal);
            rows[row].erase(coefficient); columns[k].erase(row); --stored;
            rhs[row] = work.arithmetic(Kind::Subtract, std::move(rhs[row]),
                work.arithmetic(Kind::Multiply, factor, rhs[pivot]));
            for (auto term = rows[pivot].upper_bound(k); term != rows[pivot].end(); ++term) {
                take(work.execution.step());
                auto found = rows[row].lower_bound(term->first);
                const bool present = found != rows[row].end() && found->first == term->first;
                auto value = work.arithmetic(Kind::Subtract, present ? found->second : work.zero,
                    work.arithmetic(Kind::Multiply, factor, term->second));
                if (work.nonzero(value) == Verdict::Disproven) {
                    if (present) { rows[row].erase(found); columns[term->first].erase(row); --stored; }
                } else if (present) found->second = std::move(value);
                else {
                    storage(sum(n, sum(stored, 1)), work.execution);
                    rows[row].emplace_hint(found, term->first, std::move(value));
                    columns[term->first].insert(row); ++stored;
                }
            }
        }
    }
    std::vector<Expression> result(n, work.zero);
    for (std::size_t k = n; k-- > 0;) {
        take(work.execution.step());
        const auto row = pivots[k];
        auto total = std::move(rhs[row]);
        for (auto term = rows[row].upper_bound(k); term != rows[row].end(); ++term) {
            take(work.execution.step());
            total = work.arithmetic(Kind::Subtract, std::move(total),
                work.arithmetic(Kind::Multiply, term->second, result[term->first]));
        }
        result[k] = work.arithmetic(Kind::Divide, std::move(total), rows[row].find(k)->second);
    }
    return result;
}

/* Square-root-free Cholesky: A = L D L^T. Schur columns and factor columns
 * contain only their actual fill; positive D is checked before division. */
std::vector<Expression> cholesky(const SparseData &input, std::vector<Expression> entries,
                                 std::vector<Expression> rhs, Work &work) {
    const auto n = input.rows;
    std::vector<Row> columns;
    columns.reserve(n);
    for (std::size_t i = 0; i < n; ++i) { take(work.execution.step()); columns.emplace_back(IndexLess{&work.execution}); }
    std::size_t stored = 0;
    for (std::size_t row = 0; row < n; ++row)
        for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
            const auto col = input.column_indices[i];
            auto first = input.row_offsets[col], last = input.row_offsets[col + 1];
            while (first < last) {
                take(work.execution.step());
                const auto middle = first + (last - first) / 2;
                if (input.column_indices[middle] < row) first = middle + 1;
                else last = middle;
            }
            const auto &other = first < input.row_offsets[col + 1] && input.column_indices[first] == row ? entries[first] : work.zero;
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
            rhs[entry->first] = work.arithmetic(Kind::Subtract, std::move(rhs[entry->first]),
                work.arithmetic(Kind::Multiply, multiplier, rhs[k]));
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
        auto total = work.arithmetic(Kind::Divide, std::move(rhs[k]), diagonal[k]);
        for (const auto &entry : factors[k]) {
            take(work.execution.step());
            total = work.arithmetic(Kind::Subtract, std::move(total),
                work.arithmetic(Kind::Multiply, entry.second, rhs[entry.first]));
        }
        rhs[k] = std::move(total);
    }
    return rhs;
}
} // namespace

Outcome<std::optional<Expression>> solve(const Matrix &value, Expression right, DirectMethod method, Context &context) {
    return arithmetic<Expression>(context, [&](Work &work) {
        const auto &input = data(value, work.execution);
        if (input.rows != input.columns)
            throw Failure{ErrorCode::InvalidArgument, "sparse direct solve requires a square matrix", 0, 0, FailureReason::DimensionMismatch};
        if (method != DirectMethod::LU && method != DirectMethod::Cholesky)
            throw Failure{ErrorCode::InvalidArgument, "invalid sparse direct solve"};
        take(detail::measure(right, work.execution));
        if (!right.shape()) throw Unresolved{};
        if (right.shape()->kind != ShapeKind::Vector || right.shape()->rows != input.rows)
            throw Failure{ErrorCode::InvalidArgument, "sparse right hand side has incompatible shape", 0, 0, FailureReason::DimensionMismatch};
        if (right.kind() != Kind::Vector) throw Unresolved{};
        auto entries = work.entries(input.values), rhs = work.entries(right);
        return work.finish(method == DirectMethod::LU ? lu(input, std::move(entries), std::move(rhs), work) :
            cholesky(input, std::move(entries), std::move(rhs), work));
    });
}
} // namespace lmcas::sparse
