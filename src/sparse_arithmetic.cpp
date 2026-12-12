#include "sparse_internal.hpp"
#include <map>

namespace lmcas::sparse {
namespace {
using namespace detail_sparse;
Matrix combine(const Matrix &left, const Matrix &right, Kind kind, Work &work) {
    const auto &a = data(left, work.execution), &b = data(right, work.execution);
    if (a.rows != b.rows || a.columns != b.columns)
        throw Failure{ErrorCode::InvalidArgument, "sparse matrix shapes differ", 0, 0, FailureReason::DimensionMismatch};
    auto av = work.entries(a.values), bv = work.entries(b.values);
    auto result = blank(a.rows, a.columns, work.execution);
    for (std::size_t row = 0; row < a.rows; ++row) {
        auto i = a.row_offsets[row], j = b.row_offsets[row];
        const auto ae = a.row_offsets[row + 1], be = b.row_offsets[row + 1];
        while (i < ae || j < be) {
            take(work.execution.step());
            if (j == be || (i < ae && a.column_indices[i] < b.column_indices[j])) {
                append(result, a.column_indices[i], av[i], work.execution); ++i;
            } else if (i == ae || b.column_indices[j] < a.column_indices[i]) {
                append(result, b.column_indices[j], kind == Kind::Add ? bv[j] :
                    work.arithmetic(Kind::Subtract, work.zero, bv[j]), work.execution); ++j;
            } else {
                append(result, a.column_indices[i], work.arithmetic(kind, av[i], bv[j]), work.execution); ++i; ++j;
            }
        }
        result.row_offsets[row + 1] = result.values.size();
    }
    return work.finish(std::move(result));
}
} // namespace

Outcome<std::optional<Matrix>> add(const Matrix &left, const Matrix &right, Context &context) {
    return arithmetic<Matrix>(context, [&](Work &work) { return combine(left, right, Kind::Add, work); });
}
Outcome<std::optional<Matrix>> subtract(const Matrix &left, const Matrix &right, Context &context) {
    return arithmetic<Matrix>(context, [&](Work &work) { return combine(left, right, Kind::Subtract, work); });
}
Outcome<std::optional<Matrix>> scale(const Matrix &value, Expression factor, Context &context) {
    return arithmetic<Matrix>(context, [&](Work &work) {
        const auto &input = data(value, work.execution);
        factor = work.exact(std::move(factor));
        auto values = work.entries(input.values);
        auto result = blank(input.rows, input.columns, work.execution);
        result.row_offsets = input.row_offsets;
        for (std::size_t i = 0; i < values.size(); ++i)
            append(result, input.column_indices[i], work.arithmetic(Kind::Multiply, values[i], factor), work.execution);
        return work.finish(std::move(result));
    });
}
Outcome<std::optional<Matrix>> multiply(const Matrix &left, const Matrix &right, Context &context) {
    return arithmetic<Matrix>(context, [&](Work &work) {
        const auto &a = data(left, work.execution), &b = data(right, work.execution);
        if (a.columns != b.rows) throw Failure{ErrorCode::InvalidArgument, "sparse product shapes differ", 0, 0, FailureReason::DimensionMismatch};
        auto av = work.entries(a.values), bv = work.entries(b.values);
        auto result = blank(a.rows, b.columns, work.execution);
        for (std::size_t row = 0; row < a.rows; ++row) {
            take(work.execution.step());
            std::map<std::size_t, Expression, IndexLess> terms(IndexLess{&work.execution});
            for (auto i = a.row_offsets[row]; i < a.row_offsets[row + 1]; ++i) {
                const auto k = a.column_indices[i];
                for (auto j = b.row_offsets[k]; j < b.row_offsets[k + 1]; ++j) {
                    take(work.execution.step());
                    auto term = work.arithmetic(Kind::Multiply, av[i], bv[j]);
                    auto found = terms.lower_bound(b.column_indices[j]);
                    if (found == terms.end() || found->first != b.column_indices[j]) {
                        storage(sum(result.values.size(), sum(terms.size(), 1)), work.execution);
                        terms.emplace_hint(found, b.column_indices[j], std::move(term));
                    } else found->second = work.arithmetic(Kind::Add, std::move(found->second), std::move(term));
                }
            }
            for (auto &term : terms) append(result, term.first, std::move(term.second), work.execution);
            result.row_offsets[row + 1] = result.values.size();
        }
        return work.finish(std::move(result));
    });
}
Outcome<std::optional<Expression>> multiply(const Matrix &left, Expression right, Context &context) {
    return arithmetic<Expression>(context, [&](Work &work) {
        const auto &a = data(left, work.execution);
        take(detail::measure(right, work.execution));
        if (!right.shape()) throw Unresolved{};
        const auto shape = *right.shape();
        if ((shape.kind != ShapeKind::Vector && shape.kind != ShapeKind::Matrix) || shape.rows != a.columns)
            throw Failure{ErrorCode::InvalidArgument, "sparse product shapes differ", 0, 0, FailureReason::DimensionMismatch};
        if (right.kind() != Kind::Vector && right.kind() != Kind::Matrix) throw Unresolved{};
        const auto cols = shape.kind == ShapeKind::Vector ? 1 : shape.cols;
        auto av = work.entries(a.values), bv = work.entries(right);
        const auto count = product(a.rows, cols);
        storage(count, work.execution);
        take(work.execution.step(count));
        std::vector<Expression> output;
        output.reserve(count);
        for (std::size_t row = 0; row < a.rows; ++row)
            for (std::size_t col = 0; col < cols; ++col) {
                auto total = work.zero;
                for (auto i = a.row_offsets[row]; i < a.row_offsets[row + 1]; ++i) {
                    take(work.execution.step());
                    total = work.arithmetic(Kind::Add, std::move(total),
                        work.arithmetic(Kind::Multiply, av[i], bv[a.column_indices[i] * cols + col]));
                }
                output.push_back(work.finish(std::move(total)));
            }
        return shape.kind == ShapeKind::Vector ? take(vector(std::move(output), context)) :
            take(matrix(a.rows, cols, std::move(output), context));
    });
}
Outcome<std::optional<Expression>> norm(const Matrix &value, Context &context) {
    return arithmetic<Expression>(context, [&](Work &work) {
        auto values = work.entries(data(value, work.execution).values);
        auto square = take(detail::exact_product_sum(values.data(), 1, values.data(), 1, values.size(), work.execution));
        return work.finish(work.simplified(take(apply(Function::Sqrt, std::move(square), context))));
    });
}
} // namespace lmcas::sparse
