#include "sparse_decimal.hpp"
#include <lmcas/numeric_linear_algebra.hpp>

#include <iterator>
#include <map>
#include <numeric>
#include <random>
#include <set>

namespace lmcas::sparse {
namespace {
using namespace detail_sparse;
using Column = std::vector<Number>;
using Basis = std::vector<Column>;

// Thick restart (Wu & Simon), with a block of k independent starts so a
// multiple eigenspace can contribute more than one Ritz vector.
class BlockKrylov : private DecimalWork {
    const SparseData &a;
    const std::size_t n, k, limit;
    Spectrum which;
    std::optional<Number> sigma;
    using Row = std::map<std::size_t, Number, IndexLess>;
    std::vector<Row> factors;
    std::vector<std::size_t> pivot;
    Basis locked;
    Column entries;
    Number scale;
    bool diagonal = true;
    std::size_t iterations = 0;

    Number zero() { return take(Number::integer(0, work)); }
    Number dot(const Column &x, const Column &y) {
        auto total = zero();
        for (std::size_t i = 0; i < n; ++i) total = add(total, mul(x[i], y[i]));
        return total;
    }
    Column apply(const Column &x) {
        Column y;
        y.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            auto total = zero();
            for (auto j = a.row_offsets[i]; j < a.row_offsets[i + 1]; ++j)
                total = add(total, mul(entries[j], x[a.column_indices[j]]));
            y.push_back(std::move(total));
        }
        return y;
    }
    void subtract(Column &x, const Number &alpha, const Column &y) {
        if (alpha.is_zero()) return;
        for (std::size_t i = 0; i < n; ++i)
            x[i] = take(Number::subtract(x[i], mul(alpha, y[i]), work));
    }
    void extend(Basis &basis, Column x) {
        for (int pass = 0; pass < 2; ++pass) {
            for (const auto &q : locked) subtract(x, dot(x, q), q);
            if (&basis != &locked)
                for (const auto &q : basis) subtract(x, dot(x, q), q);
        }
        auto size = root(dot(x, x));
        if (compare(size, roundoff) <= 0) return;
        for (auto &entry : x) entry = div(entry, size);
        basis.push_back(std::move(x));
    }
    // Factor (A - sigma I) / scale once with partial row pivoting. Keep
    // multipliers below each pivot in physical rows, including after swaps.
    void factor_shift() {
        std::vector<std::set<std::size_t, IndexLess>> active;
        active.reserve(n);
        factors.reserve(n);
        pivot.assign(n, n);
        std::size_t stored = n;
        for (std::size_t i = 0; i < n; ++i) {
            active.emplace_back(IndexLess{&work});
            factors.emplace_back(IndexLess{&work});
        }
        auto insert = [&](std::size_t i, std::size_t j, Number value) {
            if (value.is_zero()) return;
            storage(++stored, work);
            factors[i].emplace(j, std::move(value));
            active[j].insert(i);
        };
        for (std::size_t i = 0; i < n; ++i) {
            auto d = take(sigma->negate(work));
            for (auto p = a.row_offsets[i]; p < a.row_offsets[i + 1]; ++p) {
                const auto j = a.column_indices[p];
                if (i == j) d = add(d, entries[p]);
                else insert(i, j, div(entries[p], scale));
            }
            insert(i, i, div(d, scale));
        }
        for (std::size_t j = 0; j < n; ++j) {
            auto largest = copy(roundoff);
            for (auto i : active[j]) {
                auto size = absolute(factors[i].at(j));
                if (compare(size, largest) > 0) {
                    pivot[j] = i;
                    largest = std::move(size);
                }
            }
            if (pivot[j] == n) {
                for (auto i : active[j]) {
                    factors[i].erase(j);
                    --stored;
                }
                continue;
            }
            const auto &row = factors[pivot[j]];
            const auto diagonal_entry = row.find(j);
            for (auto it = diagonal_entry; it != row.end(); ++it) active[it->first].erase(pivot[j]);
            for (auto i : active[j]) {
                auto &target = factors[i];
                auto &factor = target.at(j);
                factor = div(factor, diagonal_entry->second);
                for (auto it = std::next(diagonal_entry); it != row.end(); ++it) {
                    const auto col = it->first;
                    auto term = mul(factor, it->second);
                    auto found = target.find(col);
                    if (found == target.end()) insert(i, col, take(term.negate(work)));
                    else {
                        auto &entry = found->second;
                        entry = take(Number::subtract(entry, term, work));
                        if (entry.is_zero()) {
                            target.erase(found);
                            active[col].erase(i);
                            --stored;
                        }
                    }
                }
            }
        }
    }
    // With free columns set to zero, the triangular solve gives one
    // solution. Project out the nullspace to get the symmetric pseudoinverse.
    Column solve_shift(const Column *rhs, std::size_t free_column) {
        Column x;
        x.reserve(n);
        for (std::size_t j = 0; j < n; ++j) {
            if (pivot[j] == n || !rhs) {
                x.push_back(j == free_column ? copy(one) : zero());
                continue;
            }
            auto value = copy((*rhs)[pivot[j]]);
            for (const auto &[col, factor] : factors[pivot[j]]) {
                if (col >= j) break;
                value = take(Number::subtract(value, mul(factor, x[col]), work));
            }
            x.push_back(std::move(value));
        }
        for (std::size_t j = n; j-- > 0;) {
            if (pivot[j] == n) continue;
            const auto &row = factors[pivot[j]];
            auto d = row.find(j);
            for (auto it = std::next(d); it != row.end(); ++it)
                x[j] = take(Number::subtract(x[j], mul(it->second, x[it->first]), work));
            x[j] = div(x[j], d->second);
        }
        if (rhs) for (const auto &q : locked) subtract(x, dot(q, x), q);
        return x;
    }
    std::vector<std::size_t> select(const std::vector<const Number *> &values) {
        std::vector<std::size_t> order(values.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        const auto count = k - locked.size();
        Column keys;
        if (sigma) {
            keys.reserve(values.size());
            for (auto x : values) {
                if (diagonal) keys.push_back(absolute(take(Number::subtract(*x, *sigma, work))));
                else keys.push_back(take(x->approximate(precision + 4, work, x->is_negative())));
            }
        }
        std::partial_sort(order.begin(), order.begin() + count, order.end(), [&](std::size_t i, std::size_t j) {
            const auto &x = *values[i], &y = *values[j];
            if (sigma) {
                const auto distance = compare(keys[i], keys[j]);
                if (distance) return diagonal ? distance < 0 : distance > 0;
            } else if (which == Spectrum::LargestMagnitude) {
                const auto magnitude = compare(absolute(x), absolute(y));
                if (magnitude) return magnitude > 0;
            }
            const auto relation = compare(x, y);
            if (!relation) return i < j;
            return which == Spectrum::SmallestAlgebraic ? relation < 0 : relation > 0;
        });
        order.resize(count);
        return order;
    }
    EigenResult result(std::vector<Expression> values, std::vector<Expression> vectors,
                       std::vector<Expression> residuals) {
        auto &context = output.context();
        return {take(vector(std::move(values), context)), take(matrix(n, k, std::move(vectors), context)),
            take(vector(std::move(residuals), context)), iterations};
    }
    EigenResult axes() {
        const auto missing = zero();
        std::vector<const Number *> spectrum(n, &missing);
        for (std::size_t i = 0; i < n; ++i)
            for (auto j = a.row_offsets[i]; j < a.row_offsets[i + 1]; ++j)
                if (a.column_indices[j] == i) spectrum[i] = &entries[j];
        std::vector<Expression> values, residuals, vectors(product(n, k), rounded(missing));
        const auto order = select(spectrum);
        for (std::size_t j = 0; j < k; ++j) {
            const auto &x = *spectrum[order[j]];
            values.push_back(rounded(x));
            vectors[order[j] * k + j] = rounded(one);
            residuals.push_back(rounded(absolute(take(Number::subtract(x, *detail::number(values.back()), work)))));
        }
        return result(std::move(values), std::move(vectors), std::move(residuals));
    }
    decomposition::EigenResult project(Basis &basis, std::size_t capacity) {
        // Append the lower triangle as each block is processed. A deflated
        // direction shortens the next block rather than duplicating a vector.
        std::vector<Expression> triangle;
        for (std::size_t first = 0; first < basis.size();) {
            const auto end = basis.size();
            ++iterations;
            for (auto j = first; j < end; ++j) {
                auto y = sigma ? solve_shift(&basis[j], n) : apply(basis[j]);
                if (!sigma) for (auto &entry : y) entry = div(entry, scale);
                for (std::size_t i = 0; i <= j; ++i)
                    triangle.push_back(take(detail::make_number(dot(basis[i], y), work)));
                if (basis.size() < capacity && iterations < limit) extend(basis, std::move(y));
            }
            first = end;
        }
        const auto m = basis.size();
        std::vector<Expression> h(product(m, m), triangle.front());
        std::size_t index = 0;
        for (std::size_t j = 0; j < m; ++j)
            for (std::size_t i = 0; i <= j; ++i) h[j * m + i] = h[i * m + j] = triangle[index++];
        auto &context = work.context();
        auto projected = take(matrix(m, m, std::move(h), context));
        return take(decomposition::eigen(std::move(projected), decomposition::EigenKind::Symmetric,
            true, std::numeric_limits<std::size_t>::max(), policy.precision, context));
    }
    Number residual(const Column &x, const Number &lambda, Column r) {
        subtract(r, lambda, x);
        for (auto &entry : r) entry = div(entry, scale);
        return root(dot(r, r));
    }
    EigenResult finish(const Basis &basis, const Column &lambda) {
        std::vector<Expression> values, vectors, residuals;
        vectors.reserve(product(n, k));
        for (std::size_t i = 0; i < n; ++i)
            for (const auto &q : basis) vectors.push_back(rounded(q[i]));
        // Recompute from the rounded columns, not the projected eigenproblem.
        for (std::size_t j = 0; j < k; ++j) {
            values.push_back(rounded(lambda[j]));
            Column x;
            x.reserve(n);
            for (std::size_t i = 0; i < n; ++i) x.push_back(copy(*detail::number(vectors[i * k + j])));
            auto error = residual(x, copy(*detail::number(values.back())), apply(x));
            residuals.push_back(rounded(mul(scale, error)));
        }
        return result(std::move(values), std::move(vectors), std::move(residuals));
    }
public:
    BlockKrylov(const SparseData &input, std::size_t count, Spectrum target,
                std::size_t maximum, std::int64_t digits, Execution &execution)
        : DecimalWork(execution, digits, input.rows, maximum), a(input), n(input.rows),
          k(count), limit(maximum), which(target), scale(zero()) {
        if (n != a.columns || !k || k >= n)
            throw Failure{ErrorCode::InvalidArgument, "eigsh requires a square matrix and 0 < count < rows"};
        if (which != Spectrum::LargestAlgebraic && which != Spectrum::SmallestAlgebraic &&
            which != Spectrum::LargestMagnitude)
            throw Failure{ErrorCode::InvalidArgument, "unknown sparse eigenvalue selection"};
        storage(product(n, k), work);
        const auto missing = take(integer(0, work.context()));
        entries.reserve(a.values.size());
        for (std::size_t i = 0; i < n; ++i) {
            for (auto j = a.row_offsets[i]; j < a.row_offsets[i + 1]; ++j) {
                const auto col = a.column_indices[j];
                entries.push_back(real(a.values[j]));
                if (i != col) {
                    const auto *other = find(a, col, i, work);
                    if (!other || i < col) {
                        const auto &mirror = other ? *other : missing;
                        if (!lmcas::same_structure(a.values[j], mirror) &&
                            !take(numeric_equal(a.values[j], mirror, work.context())))
                            throw Failure{ErrorCode::Domain, "eigsh requires a symmetric matrix"};
                    }
                    if (!entries.back().is_zero()) diagonal = false;
                }
                auto size = absolute(entries.back());
                if (compare(size, scale) > 0) scale = std::move(size);
            }
        }
    }
    EigenResult solve(std::optional<Expression> shift = {}) {
        Column fixed;
        if (shift) {
            scalar(*shift, work);
            sigma = real(std::move(*shift));
            if (compare(absolute(*sigma), mul(scale, take(Number::integer(static_cast<std::int64_t>(n), work)))) > 0) {
                which = sigma->is_negative() ? Spectrum::SmallestAlgebraic : Spectrum::LargestAlgebraic;
                sigma.reset();
            }
        }
        if (diagonal) return axes();
        if (sigma) {
            factor_shift();
            for (std::size_t j = 0; j < n; ++j) {
                if (pivot[j] != n) continue;
                extend(locked, solve_shift(nullptr, j));
                if (locked.size() == fixed.size() ||
                    compare(residual(locked.back(), *sigma, apply(locked.back())), threshold) > 0)
                    throw Failure{ErrorCode::Nonconvergence, "eigsh could not resolve the shifted nullspace"};
                fixed.push_back(copy(*sigma));
                if (locked.size() == k) return finish(locked, fixed);
            }
        }
        const auto count = k - locked.size();
        const auto slots = std::min(work.limits().max_expansion_terms, work.limits().max_output_nodes - 1) / n;
        const auto capacity = std::min({n - locked.size(), slots - locked.size(), std::max<std::size_t>(12, product(3, count))});
        if (capacity <= count) throw Failure{ErrorCode::ResourceLimit, "no room to expand Krylov basis"};
        Basis basis;
        std::mt19937 random;
        for (std::size_t j = 0; j < count; ++j) {
            Column start;
            start.reserve(n);
            for (std::size_t i = 0; i < n; ++i)
                start.push_back(copy(take(Number::integer(static_cast<std::int64_t>(random()) - (1LL << 31), work))));
            extend(basis, std::move(start));
        }
        if (basis.size() != count) throw Failure{ErrorCode::Nonconvergence, "initial Krylov block lost rank"};
        while (iterations < limit) {
            auto ritz = project(basis, capacity);
            const auto m = basis.size();
            std::vector<const Number *> spectrum;
            spectrum.reserve(m);
            for (std::size_t i = 0; i < m; ++i) spectrum.push_back(detail::number(take(ritz.values.child(i))));
            Basis next;
            Column lambda;
            bool converged = true;
            for (auto j : select(spectrum)) {
                Column x;
                x.reserve(n);
                for (std::size_t i = 0; i < n; ++i) x.push_back(zero());
                for (std::size_t i = 0; i < m; ++i) {
                    const auto coefficient = take(ritz.vectors->child(i * m + j));
                    subtract(x, take(detail::number(coefficient)->negate(work)), basis[i]);
                }
                const auto rank = next.size();
                extend(next, std::move(x));
                if (next.size() == rank) throw Failure{ErrorCode::Nonconvergence, "Ritz vectors lost rank"};
                if (converged) {
                    const auto &v = next.back();
                    auto av = apply(v);
                    lambda.push_back(sigma ? dot(v, av) : mul(scale, *spectrum[j]));
                    converged = compare(residual(v, lambda.back(), std::move(av)), threshold) <= 0;
                }
            }
            if (converged) {
                if (locked.empty()) return finish(next, lambda);
                for (auto &x : next) locked.push_back(std::move(x));
                for (auto &x : lambda) fixed.push_back(std::move(x));
                return finish(locked, fixed);
            }
            basis = std::move(next);
        }
        throw Failure{ErrorCode::Nonconvergence, "eigsh block iteration limit exceeded"};
    }
};
} // namespace

Outcome<EigenResult> eigsh(const Matrix &value, std::size_t count, Spectrum which,
    std::size_t maximum_iterations, std::int64_t precision, Context &context) {
    return structural<EigenResult>(context, [&](Execution &execution) {
        BlockKrylov solver(data(value, execution), count, which, maximum_iterations, precision, execution);
        return solver.solve();
    });
}

Outcome<EigenResult> eigsh(const Matrix &value, std::size_t count, Expression sigma,
    std::size_t maximum_iterations, std::int64_t precision, Context &context) {
    return structural<EigenResult>(context, [&](Execution &execution) {
        BlockKrylov solver(data(value, execution), count, Spectrum::LargestMagnitude,
            maximum_iterations, precision, execution);
        return solver.solve(std::move(sigma));
    });
}
} // namespace lmcas::sparse
