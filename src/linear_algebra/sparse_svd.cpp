#include "sparse_decimal.hpp"

#include <numeric>
#include <unordered_map>

namespace lmcas::sparse {
namespace {
using namespace detail_sparse;
using detail::Number;
using Column = std::vector<std::pair<std::size_t, Number>>;
using Incidence = std::unordered_map<std::size_t, std::vector<std::size_t>>;

// One-sided Jacobi on the taller orientation. A sweep visits only pairs
// sharing a row; fill created by a rotation is indexed on the next sweep.
class Jacobi : private DecimalWork {
    const std::size_t m, n;
    std::vector<Column> b, v;
    std::vector<Number> sigma, scale;
    std::vector<std::size_t> order;
    std::size_t stored = 0, iterations = 0;

    Number length(const Column &column) {
        if (column.empty()) return take(Number::integer(0, work));
        auto largest = absolute(column.front().second);
        if (column.size() == 1) return largest;
        for (std::size_t i = 1; i < column.size(); ++i) {
            auto size = absolute(column[i].second);
            if (compare(size, largest) > 0) largest = std::move(size);
        }
        auto total = take(Number::integer(0, work));
        for (const auto &entry : column) {
            auto term = div(entry.second, largest);
            total = add(total, mul(term, term));
        }
        return mul(largest, root(total));
    }
    Number dot(const Column &x, const Column &y, const Number *sx = nullptr, const Number *sy = nullptr) {
        auto total = take(Number::integer(0, work));
        auto i = x.begin(), j = y.begin();
        while (i != x.end() && j != y.end()) {
            take(work.step());
            if (i->first < j->first) ++i;
            else if (j->first < i->first) ++j;
            else {
                auto term = sx ? mul(div(i->second, *sx), div(j->second, *sy)) : mul(i->second, j->second);
                total = add(total, term);
                ++i; ++j;
            }
        }
        return total;
    }
    Column combine(const Column &x, const Number &a, const Column &y, const Number &c) {
        Column result;
        auto i = x.begin(), j = y.begin();
        auto emit = [&](std::size_t row, Number value) {
            if (value.is_zero()) return;
            storage(sum(n, sum(stored, sum(result.size(), 1))), work);
            result.emplace_back(row, std::move(value));
        };
        while (i != x.end() || j != y.end()) {
            if (j == y.end() || (i != x.end() && i->first < j->first)) {
                emit(i->first, mul(a, i->second)); ++i;
            } else if (i == x.end() || j->first < i->first) {
                emit(j->first, mul(c, j->second)); ++j;
            } else {
                emit(i->first, add(mul(a, i->second), mul(c, j->second)));
                ++i; ++j;
            }
        }
        return result;
    }
    void rotate(Column &x, Column &y, const Number &c, const Number &s) {
        stored -= x.size() + y.size();
        auto first = combine(x, c, y, take(s.negate(work)));
        stored += first.size();
        y = combine(x, s, y, c);
        stored += y.size();
        x = std::move(first);
    }
    void update(std::size_t j, Number bound) {
        scale[j] = std::move(bound);
        sigma[j] = length(b[j]);
        // Deflate cancellation at guard precision, not small independent columns.
        if (!b[j].empty() && compare(sigma[j], mul(roundoff, scale[j])) <= 0) {
            stored -= b[j].size();
            b[j].clear();
            sigma[j] = take(Number::integer(0, work));
        }
    }
    void orthogonalize(std::size_t p, std::size_t q, const Number &correlation) {
        // Local scaling of the two-column Gram block avoids squared large norms.
        const bool smaller = compare(sigma[p], sigma[q]) <= 0;
        auto ratio = smaller ? div(sigma[p], sigma[q]) : div(sigma[q], sigma[p]);
        auto gap = take(Number::subtract(one, mul(ratio, ratio), work));
        auto cross = mul(ratio, correlation);
        cross = add(cross, cross);
        if (cross.is_zero()) throw Failure{ErrorCode::NumericalRange, "sparse SVD rotation underflow"};
        auto tangent = div(cross, add(gap, root(add(mul(gap, gap), mul(cross, cross)))));
        if (!smaller) tangent = take(tangent.negate(work));
        auto c = div(one, root(add(one, mul(tangent, tangent))));
        auto s = mul(c, tangent);
        rotate(b[p], b[q], c, s);
        if (!v.empty()) rotate(v[p], v[q], c, s);
        auto magnitude = absolute(s);
        auto first = add(mul(c, scale[p]), mul(magnitude, scale[q]));
        auto second = add(mul(magnitude, scale[p]), mul(c, scale[q]));
        update(p, std::move(first));
        update(q, std::move(second));
    }
    void index(Incidence &rows, std::size_t j) {
        for (const auto &entry : b[j]) {
            take(work.step());
            rows[entry.first].push_back(j);
        }
    }
    bool sweep(std::size_t limit) {
        Incidence rows;
        for (std::size_t j = 0; j < n; ++j) index(rows, j);
        bool changed = false;
        std::vector<std::size_t> seen(n, n), neighbors;
        for (std::size_t p = 0; p < n; ++p) {
            take(work.step());
            neighbors.clear();
            for (const auto &entry : b[p]) {
                const auto at = rows.find(entry.first);
                if (at == rows.end()) continue;
                for (auto q : at->second) {
                    take(work.step());
                    if (q > p && seen[q] != p) {
                        neighbors.push_back(q);
                        seen[q] = p;
                    }
                }
            }
            for (auto q : neighbors) {
                if (b[p].empty()) break;
                if (b[q].empty()) continue;
                auto correlation = dot(b[p], b[q], &sigma[p], &sigma[q]);
                if (compare(absolute(correlation), threshold) <= 0) continue;
                if (iterations == limit)
                    throw Failure{ErrorCode::Nonconvergence, "sparse SVD sweep limit exceeded"};
                orthogonalize(p, q, correlation);
                changed = true;
            }
        }
        return changed;
    }
    void normalize(Column &column, const Number &size) {
        for (auto &entry : column) entry.second = div(entry.second, size);
    }
    void complete() {
        if (!sigma[order.back()].is_zero()) {
            for (auto j : order) normalize(b[j], sigma[j]);
            return;
        }
        // Remaining leverage sums to at least one. Skip nearly spanned axes
        // rather than amplifying their cancellation error on normalization.
        const auto minimum = div(one, take(Number::unsigned_integer(m, work)));
        Incidence rows;
        std::size_t axis = 0;
        for (auto j : order) {
            if (sigma[j].is_zero()) {
                // Project successive coordinate axes twice against the accepted
                // basis. Only columns meeting the chosen axis contribute.
                while (b[j].empty()) {
                    take(work.step());
                    if (axis == m) throw Failure{ErrorCode::Nonconvergence, "sparse SVD basis lost rank"};
                    Column candidate;
                    candidate.emplace_back(axis, copy(one));
                    auto at = rows.find(axis++);
                    if (at != rows.end()) {
                        for (int pass = 0; pass < 2; ++pass) {
                            for (auto k : at->second) {
                                auto projection = dot(candidate, b[k]);
                                if (!projection.is_zero())
                                    candidate = combine(candidate, one, b[k], take(projection.negate(work)));
                            }
                        }
                        auto size = length(candidate);
                        if (compare(size, minimum) < 0) continue;
                        normalize(candidate, size);
                    }
                    stored = sum(stored, candidate.size());
                    storage(sum(n, stored), work);
                    b[j] = std::move(candidate);
                }
            } else normalize(b[j], sigma[j]);
            index(rows, j);
        }
    }
    Matrix vectors(const std::vector<Column> &columns, std::size_t size, bool transpose) {
        auto result = blank(n, size, output);
        std::size_t row = 0;
        for (auto j : order) {
            for (const auto &entry : columns[j]) append(result, entry.first, rounded(entry.second), output);
            result.row_offsets[++row] = result.values.size();
        }
        if (transpose) result = transposed(result, output);
        return publish(std::move(result), output);
    }
public:
    Jacobi(const SparseData &input, std::size_t sweeps, std::int64_t digits, bool vectors, Execution &execution)
        : DecimalWork(execution, digits, std::max(input.rows, input.columns), sweeps),
          m(std::max(input.rows, input.columns)), n(std::min(input.rows, input.columns)) {
        storage(sum(n, input.values.size()), work);
        b.resize(n);
        for (std::size_t row = 0; row < input.rows; ++row) {
            take(work.step());
            for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
                auto entry = real(input.values[i]);
                if (entry.is_zero()) continue;
                const auto col = input.column_indices[i];
                if (input.rows < input.columns) b[row].emplace_back(col, std::move(entry));
                else b[col].emplace_back(row, std::move(entry));
                ++stored;
            }
        }
        if (vectors) {
            stored = sum(stored, n);
            storage(sum(n, stored), work);
            v.resize(n);
            for (std::size_t j = 0; j < n; ++j) v[j].emplace_back(j, copy(one));
        }
        sigma.reserve(n);
        scale.reserve(n);
        for (const auto &column : b) {
            sigma.push_back(length(column));
            scale.push_back(copy(sigma.back()));
        }
        while (sweep(sweeps)) ++iterations;
    }
    SVDResult factors(bool wide) {
        take(work.step(n));
        order.resize(n);
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) {
            const int relation = compare(sigma[i], sigma[j]);
            return relation ? relation > 0 : i < j;
        });
        complete();
        std::vector<Expression> values;
        values.reserve(n);
        for (auto j : order) values.push_back(rounded(sigma[j]));
        auto singular = take(vector(std::move(values), output.context()));
        return {wide ? vectors(v, n, true) : vectors(b, m, true), std::move(singular),
            wide ? vectors(b, m, false) : vectors(v, n, false), iterations};
    }
    Diagnostics diagnostics(Expression tolerance) {
        auto cutoff = real(std::move(tolerance));
        const auto [smallest, largest] = std::minmax_element(sigma.begin(), sigma.end(),
            [&](const Number &x, const Number &y) { return compare(x, y) < 0; });
        if (cutoff.is_zero() || cutoff.is_negative())
            cutoff = mul(mul(*largest, decimal(1 - precision)), take(Number::unsigned_integer(m, work)));
        std::size_t rank = 0;
        for (const auto &size : sigma) rank += compare(size, cutoff) > 0;
        auto condition = rank == n ? rounded(div(*largest, *smallest)) :
            take(infinity(InfinitySign::Positive, output.context()));
        return {rank, rounded(cutoff), std::move(condition)};
    }
};
} // namespace

Outcome<SVDResult> svd(const Matrix &value, std::size_t maximum_sweeps,
    std::int64_t precision, Context &context) {
    return structural<SVDResult>(context, [&](Execution &execution) {
        const auto &input = data(value, execution);
        Jacobi jacobi(input, maximum_sweeps, precision, true, execution);
        return jacobi.factors(input.rows < input.columns);
    });
}
Outcome<Diagnostics> diagnostics(const Matrix &value, Expression tolerance,
    std::size_t maximum_sweeps, std::int64_t precision, Context &context) {
    return structural<Diagnostics>(context, [&](Execution &execution) {
        scalar(tolerance, execution);
        Jacobi jacobi(data(value, execution), maximum_sweeps, precision, false, execution);
        return jacobi.diagnostics(std::move(tolerance));
    });
}
} // namespace lmcas::sparse
