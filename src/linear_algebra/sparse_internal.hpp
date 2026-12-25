#pragma once

#include <lmcas/sparse.hpp>
#include <lmcas/semantics.hpp>
#include "core/expression_internal.hpp"

namespace lmcas::detail {
struct SparseData {
    std::size_t rows, columns;
    std::vector<std::size_t> row_offsets, column_indices;
    std::vector<Expression> values;
    std::int64_t precision = 0;
};
struct SparseAccess {
    static const SparseData *get(const sparse::Matrix &value) noexcept { return value.data_.get(); }
    static sparse::Matrix make(std::shared_ptr<const SparseData> data) noexcept {
        return sparse::Matrix(std::move(data));
    }
};
} // namespace lmcas::detail

namespace lmcas::sparse::detail_sparse {
using detail::Execution;
using detail::Kind;
using detail::SparseData;
using semantics::Property;
using semantics::Verdict;
struct Unresolved {};
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
inline void take(Outcome<void> result) { if (!result) throw result.error(); }
struct IndexLess {
    Execution *execution;
    bool operator()(std::size_t a, std::size_t b) const { take(execution->step()); return a < b; }
};
inline std::size_t sum(std::size_t a, std::size_t b) {
    if (a > std::numeric_limits<std::size_t>::max() - b)
        throw Failure{ErrorCode::ResourceLimit, "sparse storage size overflow"};
    return a + b;
}
inline std::size_t product(std::size_t a, std::size_t b) {
    if (b && a > std::numeric_limits<std::size_t>::max() / b)
        throw Failure{ErrorCode::ResourceLimit, "sparse storage size overflow"};
    return a * b;
}
inline void storage(std::size_t count, Execution &execution) {
    take(execution.terms(count));
    take(execution.nodes(sum(count, 1)));
}
inline void scalar(const Expression &value, Execution &execution) {
    take(detail::measure(value, execution));
    if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
        throw Failure{ErrorCode::InvalidArgument, "sparse entries must be scalar"};
}
inline const SparseData &data(const Matrix &value, Execution &execution) {
    take(execution.step());
    const auto *result = detail::SparseAccess::get(value);
    if (!result) throw Failure{ErrorCode::InvalidArgument, "invalid sparse matrix"};
    storage(sum(result->row_offsets.size(), result->values.size()), execution);
    take(execution.step(result->row_offsets.size()));
    std::size_t nodes = 1;
    for (const auto &entry : result->values) {
        scalar(entry, execution);
        nodes = sum(nodes, detail::ExpressionAccess::get(entry)->occurrences);
        take(execution.nodes(nodes));
    }
    return *result;
}
inline SparseData blank(std::size_t rows, std::size_t columns, Execution &execution) {
    if (!rows || !columns) throw Failure{ErrorCode::InvalidArgument, "sparse dimensions must be positive"};
    storage(sum(rows, 1), execution);
    take(execution.step(sum(rows, 1)));
    return {rows, columns, std::vector<std::size_t>(sum(rows, 1), 0), {}, {}, 0};
}
inline void append(SparseData &result, std::size_t column, Expression value, Execution &execution) {
    take(execution.step());
    storage(sum(result.row_offsets.size(), sum(result.values.size(), 1)), execution);
    result.column_indices.push_back(column);
    result.values.push_back(std::move(value));
}
inline Matrix publish(SparseData result, Execution &execution) {
    std::size_t nodes = 1;
    result.precision = 0;
    for (const auto &entry : result.values) {
        scalar(entry, execution);
        nodes = sum(nodes, detail::ExpressionAccess::get(entry)->occurrences);
        take(execution.nodes(nodes));
        result.precision = std::max(result.precision, entry.precision());
    }
    take(execution.step(result.row_offsets.size()));
    storage(sum(result.row_offsets.size(), result.values.size()), execution);
    return detail::SparseAccess::make(std::make_shared<const SparseData>(std::move(result)));
}
/** CSR of the transpose is CSC of the input, with sorted row indices. */
SparseData transposed(const SparseData &input, Execution &execution);
inline const Expression *find(const SparseData &value, std::size_t row, std::size_t column, Execution &execution) {
    auto first = value.row_offsets[row], last = value.row_offsets[row + 1];
    while (first < last) {
        take(execution.step());
        const auto middle = first + (last - first) / 2;
        if (value.column_indices[middle] < column) first = middle + 1;
        else last = middle;
    }
    return first < value.row_offsets[row + 1] && value.column_indices[first] == column ? &value.values[first] : nullptr;
}
class Work {
public:
    explicit Work(Context &context) : execution(context), zero(take(integer(0, context))) { take(execution.step()); }
    Verdict verdict(const semantics::Proof &proof) {
        if (proof.conditions().empty()) return proof.verdict();
        detail::Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        for (const auto &condition : proof.conditions())
            if (verdict(take(semantics::query(condition, execution.context()))) != Verdict::Proven)
                return Verdict::Undetermined;
        return proof.verdict();
    }
    Verdict query(const Expression &value, Property property) {
        return verdict(take(semantics::query(value, property, execution.context())));
    }
    void require(const Expression &value, Property property, FailureReason reason = FailureReason::None) {
        const auto verdict = query(value, property);
        if (verdict == Verdict::Disproven) throw Failure{ErrorCode::Domain, "sparse coefficient is outside its domain", 0, 0, reason};
        if (verdict == Verdict::Undetermined) throw Unresolved{};
    }
    Expression exact(Expression value) {
        scalar(value, execution);
        if (!value.shape()) throw Unresolved{};
        const auto *number = detail::number(value);
        if (!number || !number->is_finite()) require(value, Property::Real);
        auto result = take(detail::exact_stored_entry(std::move(value), precision, execution));
        if (!result) throw Unresolved{};
        return std::move(*result);
    }
    std::vector<Expression> entries(const std::vector<Expression> &values) {
        storage(values.size(), execution);
        std::vector<Expression> result;
        result.reserve(values.size());
        for (const auto &entry : values) result.push_back(exact(entry));
        return result;
    }
    std::vector<Expression> entries(const Expression &value) {
        storage(value.child_count(), execution);
        std::vector<Expression> result;
        result.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i) result.push_back(exact(take(value.child(i))));
        return result;
    }
    Expression simplified(Expression value) {
        auto result = take(semantics::simplify(value, execution.context()));
        return result.kind() == semantics::ResultKind::Value ? result.expression() : std::move(value);
    }
    Expression arithmetic(Kind kind, Expression left, Expression right) {
        auto result = take(detail::binary(kind, std::move(left), std::move(right), execution));
        return detail::number(result) ? std::move(result) : simplified(std::move(result));
    }
    Verdict nonzero(const Expression &value) {
        if (const auto *number = detail::number(value))
            return number->is_zero() ? Verdict::Disproven : Verdict::Proven;
        const auto answer = query(value, Property::Nonzero);
        if (answer != Verdict::Undetermined) return answer;
        return verdict(take(semantics::equivalent(value, zero, execution.context()))) == Verdict::Proven ?
            Verdict::Disproven : Verdict::Undetermined;
    }
    Expression finish(Expression value) {
        return precision ? take(detail::round_result(std::move(value), precision, execution)) : std::move(value);
    }
    Matrix finish(SparseData result) {
        if (precision) for (auto &entry : result.values) entry = finish(std::move(entry));
        return publish(std::move(result), execution);
    }
    Expression finish(std::vector<Expression> values, std::size_t rows, const Shape &shape) {
        if (precision) for (auto &entry : values) entry = finish(std::move(entry));
        return shape.kind == ShapeKind::Vector ? take(vector(std::move(values), execution.context())) :
            take(matrix(rows, shape.cols, std::move(values), execution.context()));
    }
    Execution execution;
    Expression zero;
    std::int64_t precision = 0;
};
std::vector<Expression> right_product(const SparseData &left, const std::vector<Expression> &right,
    std::size_t width, bool transpose, Work &work);
template<class T, class F> Outcome<T> structural(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<T> {
        try { Execution execution(context); take(execution.step()); return call(execution); }
        catch (const Failure &failure) { return failure; }
    });
}
template<class T, class F> Outcome<std::optional<T>> arithmetic(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<T>> {
        try { Work work(context); return std::optional<T>{call(work)}; }
        catch (const Unresolved &) { return std::optional<T>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::sparse::detail_sparse
