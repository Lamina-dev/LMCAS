#include "sparse_internal.hpp"

namespace lmcas::sparse {
using namespace detail_sparse;

std::size_t Matrix::rows() const noexcept { return data_ ? data_->rows : 0; }
std::size_t Matrix::columns() const noexcept { return data_ ? data_->columns : 0; }
std::size_t Matrix::stored_entries() const noexcept { return data_ ? data_->values.size() : 0; }
std::int64_t Matrix::precision() const noexcept { return data_ ? data_->precision : 0; }

Outcome<std::optional<Matrix>> from_triplets(std::size_t rows, std::size_t columns, std::vector<Triplet> entries, Context &context) {
    return arithmetic<Matrix>(context, [&](Work &work) {
        auto &execution = work.execution;
        auto result = blank(rows, columns, execution);
        storage(sum(result.row_offsets.size(), entries.size()), execution);
        for (const auto &entry : entries) {
            take(execution.step());
            if (entry.row >= rows || entry.column >= columns)
                throw Failure{ErrorCode::InvalidArgument, "sparse coordinate out of range"};
            scalar(entry.value, execution);
            if (!entry.value.shape()) throw Unresolved{};
        }
        std::stable_sort(entries.begin(), entries.end(), [&](const Triplet &a, const Triplet &b) {
            take(execution.step());
            return a.row < b.row || (a.row == b.row && a.column < b.column);
        });
        for (std::size_t i = 0; i < entries.size();) {
            auto end = i + 1;
            while (end < entries.size() && entries[end].row == entries[i].row && entries[end].column == entries[i].column) {
                take(execution.step());
                ++end;
            }
            auto value = entries[i].value;
            if (end > i + 1) {
                std::int64_t precision = 0;
                auto first = take(detail::exact_stored_entry(std::move(value), precision, execution));
                if (!first) throw Unresolved{};
                value = std::move(*first);
                for (auto j = i + 1; j < end; ++j) {
                    auto next = take(detail::exact_stored_entry(entries[j].value, precision, execution));
                    if (!next) throw Unresolved{};
                    value = take(detail::binary(Kind::Add, std::move(value), std::move(*next), execution));
                    if (!detail::number(value)) {
                        auto simplified = take(semantics::simplify(value, context));
                        if (simplified.kind() == semantics::ResultKind::Value) value = simplified.expression();
                    }
                }
                if (precision) value = take(detail::round_result(std::move(value), precision, execution));
            }
            append(result, entries[i].column, std::move(value), execution);
            ++result.row_offsets[entries[i].row + 1];
            i = end;
        }
        for (std::size_t row = 0; row < rows; ++row) {
            take(execution.step());
            result.row_offsets[row + 1] += result.row_offsets[row];
        }
        return publish(std::move(result), execution);
    });
}

Outcome<std::optional<Matrix>> from_dense(Expression value, Expression epsilon, Context &context) {
    return arithmetic<Matrix>(context, [&](Work &work) {
        take(detail::measure(value, work.execution));
        if (!value.shape()) throw Unresolved{};
        if (value.shape()->kind != ShapeKind::Matrix)
            throw Failure{ErrorCode::InvalidArgument, "sparse conversion requires a matrix"};
        if (value.kind() != Kind::Matrix) throw Unresolved{};
        auto threshold = work.exact(std::move(epsilon));
        work.require(threshold, Property::Nonnegative);
        auto result = blank(value.shape()->rows, value.shape()->cols, work.execution);
        for (std::size_t row = 0; row < result.rows; ++row) {
            for (std::size_t col = 0; col < result.columns; ++col) {
                auto entry = take(value.child(row * result.columns + col));
                auto stored = work.exact(entry);
                auto magnitude = work.simplified(take(apply(Function::Abs, std::move(stored), context)));
                auto order = numeric_compare(magnitude, threshold, context);
                bool keep;
                if (order) keep = order.value() > 0;
                else {
                    if (order.error().code != ErrorCode::InvalidArgument) throw order.error();
                    const auto verdict = work.query(work.arithmetic(Kind::Subtract, magnitude, threshold), Property::Positive);
                    if (verdict == Verdict::Undetermined) throw Unresolved{};
                    keep = verdict == Verdict::Proven;
                }
                if (keep) append(result, col, std::move(entry), work.execution);
            }
            result.row_offsets[row + 1] = result.values.size();
        }
        return publish(std::move(result), work.execution);
    });
}

Outcome<Expression> to_dense(const Matrix &value, Context &context) {
    return structural<Expression>(context, [&](Execution &execution) {
        const auto &input = data(value, execution);
        const auto count = product(input.rows, input.columns);
        storage(count, execution);
        take(execution.step(count));
        std::vector<Expression> entries(count, take(integer(0, context)));
        for (std::size_t row = 0; row < input.rows; ++row)
            for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
                take(execution.step());
                entries[row * input.columns + input.column_indices[i]] = input.values[i];
            }
        return take(matrix(input.rows, input.columns, std::move(entries), context));
    });
}
Outcome<Expression> diagonal(const Matrix &value, Context &context) {
    return structural<Expression>(context, [&](Execution &execution) {
        const auto &input = data(value, execution);
        const auto count = std::min(input.rows, input.columns);
        storage(count, execution);
        auto zero = take(integer(0, context));
        std::vector<Expression> entries;
        entries.reserve(count);
        for (std::size_t row = 0; row < count; ++row) {
            take(execution.step());
            const auto *entry = find(input, row, row, execution);
            entries.push_back(entry ? *entry : zero);
        }
        return take(vector(std::move(entries), context));
    });
}
Outcome<Expression> element_at(const Matrix &value, std::size_t row, std::size_t column, Context &context) {
    return structural<Expression>(context, [&](Execution &execution) {
        const auto &input = data(value, execution);
        if (row >= input.rows || column >= input.columns)
            throw Failure{ErrorCode::InvalidArgument, "sparse coordinate out of range"};
        const auto *entry = find(input, row, column, execution);
        return entry ? *entry : take(integer(0, context));
    });
}
Outcome<std::vector<Triplet>> triplets(const Matrix &value, Context &context) {
    return structural<std::vector<Triplet>>(context, [&](Execution &execution) {
        const auto &input = data(value, execution);
        std::vector<Triplet> entries;
        entries.reserve(input.values.size());
        for (std::size_t row = 0; row < input.rows; ++row)
            for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
                take(execution.step());
                entries.push_back({row, input.column_indices[i], input.values[i]});
            }
        return entries;
    });
}
Outcome<Matrix> transpose(const Matrix &value, Context &context) {
    return structural<Matrix>(context, [&](Execution &execution) {
        const auto &input = data(value, execution);
        auto result = blank(input.columns, input.rows, execution);
        storage(sum(result.row_offsets.size(), input.values.size()), execution);
        for (auto column : input.column_indices) { take(execution.step()); ++result.row_offsets[column + 1]; }
        for (std::size_t row = 0; row < result.rows; ++row) {
            take(execution.step());
            result.row_offsets[row + 1] += result.row_offsets[row];
        }
        auto next = result.row_offsets;
        result.column_indices.resize(input.values.size());
        result.values.resize(input.values.size(), take(integer(0, context)));
        for (std::size_t row = 0; row < input.rows; ++row)
            for (auto i = input.row_offsets[row]; i < input.row_offsets[row + 1]; ++i) {
                take(execution.step());
                const auto at = next[input.column_indices[i]]++;
                result.column_indices[at] = row;
                result.values[at] = input.values[i];
            }
        return publish(std::move(result), execution);
    });
}

bool same_structure(const Matrix &left, const Matrix &right) noexcept {
    const auto *a = detail::SparseAccess::get(left), *b = detail::SparseAccess::get(right);
    if (a == b) return true;
    if (!a || !b || a->rows != b->rows || a->columns != b->columns ||
        a->row_offsets != b->row_offsets || a->column_indices != b->column_indices) return false;
    for (std::size_t i = 0; i < a->values.size(); ++i)
        if (!lmcas::same_structure(a->values[i], b->values[i])) return false;
    return true;
}
std::uint64_t structural_hash(const Matrix &value) noexcept {
    const auto *input = detail::SparseAccess::get(value);
    if (!input) return 0;
    std::uint64_t hash = 14695981039346656037ULL;
    const auto mix = [&](std::uint64_t entry) { hash ^= entry; hash *= 1099511628211ULL; };
    mix(input->rows); mix(input->columns);
    for (auto offset : input->row_offsets) mix(offset);
    for (std::size_t i = 0; i < input->values.size(); ++i) {
        mix(input->column_indices[i]); mix(lmcas::structural_hash(input->values[i]));
    }
    return hash;
}
} // namespace lmcas::sparse
