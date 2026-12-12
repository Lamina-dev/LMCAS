#include <lmcas/numeric_linear_algebra.hpp>

#include "expression_internal.hpp"
#include <lmmc/numeric_eigen.h>
#include <lmmc/numeric_svd.h>

namespace lmcas::decomposition {
namespace {
using detail::Execution;
using detail::NumberNumericAccess;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
using Real = NumberNumericAccess::Real;
Real lower(Expression value, std::int64_t precision, Execution &execution) {
    return NumberNumericAccess::lower(std::move(value), precision, execution,
        "numerical decomposition requires finite real values");
}
Shape dimensions(const Expression &input, std::size_t limit, Execution &execution) {
    if (!limit) throw Failure{ErrorCode::InvalidArgument, "decomposition iteration limit must be positive"};
    take(detail::measure(input, execution));
    if (input.kind() != ExpressionKind::Matrix || !input.shape() ||
        !input.shape()->rows || !input.shape()->cols)
        throw Failure{ErrorCode::InvalidArgument, "decomposition requires a nonempty matrix"};
    return *input.shape();
}
std::size_t product(std::size_t a, std::size_t b, Execution &execution) {
    if (a && b > SIZE_MAX / a)
        throw Failure{ErrorCode::ResourceLimit, "decomposition output size overflow"};
    const auto count = a * b;
    take(execution.nodes(count));
    return count;
}
struct Input {
    std::vector<Real> owned;
    std::vector<lmmc_numeric_real_view_t> views;
    Input(const Expression &value, std::int64_t precision, Execution &execution) {
        const auto count = value.child_count();
        take(execution.nodes(count));
        owned.reserve(count); views.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            owned.push_back(lower(take(value.child(i)), precision, execution));
            views.push_back(owned.back().view());
        }
    }
};
struct SVDStorage {
    lmmc_numeric_svd_result_t value;
    ~SVDStorage() { lmmc_numeric_svd_result_clear(&value); }
};
struct EigenStorage {
    lmmc_numeric_eigen_result_t value;
    ~EigenStorage() { lmmc_numeric_eigen_result_clear(&value); }
};
using Array = std::unique_ptr<lmmc_numeric_array_t, decltype(&lmmc_numeric_array_delete)>;
Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}
std::vector<Expression> elements(const lmmc_numeric_array_t *real,
    const lmmc_numeric_array_t *imaginary, std::size_t count,
    std::int64_t precision, Execution &execution) {
    if (!real || lmmc_numeric_array_size(real) != count ||
        (imaginary && lmmc_numeric_array_size(imaginary) != count))
        throw Failure{ErrorCode::InternalInvariant, "invalid decomposition output size"};
    take(execution.nodes(count));
    std::vector<Expression> output;
    output.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        auto re = imported(lmmc_numeric_array_get(real, i), precision, execution);
        if (imaginary) {
            auto im = imported(lmmc_numeric_array_get(imaginary, i), precision, execution);
            re = take(detail::checked_compound(ExpressionKind::Complex,
                detail::Children(std::move(re), std::move(im)), 0, 0, 0, execution));
        }
        output.push_back(std::move(re));
    }
    return output;
}
Expression matrix(const lmmc_numeric_array_t *real, const lmmc_numeric_array_t *imaginary,
    std::size_t rows, std::size_t columns, std::int64_t precision, Execution &execution) {
    auto values = elements(real, imaginary, product(rows, columns, execution), precision, execution);
    return take(detail::checked_compound(ExpressionKind::Matrix, detail::Children(std::move(values)),
        rows, columns, 0, execution));
}
}

Outcome<SVDResult> svd(Expression input, std::size_t maximum_sweeps,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<SVDResult> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto shape = dimensions(input, maximum_sweeps, execution);
            product(shape.rows, shape.rows, execution);
            product(shape.cols, shape.cols, execution);
            Input values(input, precision, execution);
            SVDStorage storage{lmmc_numeric_svd_q(values.views.data(), shape.rows, shape.cols,
                maximum_sweeps, &call.context)};
            const auto &result = storage.value;
            call.check(result.code, result.status);
            auto left = matrix(result.left, nullptr, shape.rows, shape.rows, precision, execution);
            const auto size = std::min(shape.rows, shape.cols);
            auto singular = take(detail::checked_compound(ExpressionKind::Vector,
                detail::Children(elements(result.singular, nullptr, size, precision, execution)),
                size, 1, 0, execution));
            auto right = matrix(result.right_transpose, nullptr, shape.cols, shape.cols, precision, execution);
            take(execution.check());
            return SVDResult{std::move(left), std::move(singular), std::move(right), result.iterations, result.status};
        } catch (const Failure &error) { return error; }
    });
}

Outcome<EigenResult> eigen(Expression input, EigenKind kind, bool vectors,
    std::size_t maximum_iterations, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<EigenResult> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto shape = dimensions(input, maximum_iterations, execution);
            if (shape.rows != shape.cols || (kind != EigenKind::Symmetric && kind != EigenKind::General))
                throw Failure{ErrorCode::InvalidArgument, "eigensystem requires a square matrix and valid strategy"};
            const bool symmetric = kind == EigenKind::Symmetric;
            if (symmetric) {
                for (std::size_t row = 0; row < shape.rows; ++row)
                    for (std::size_t column = 0; column < row; ++column)
                        if (take(numeric_compare(take(input.child(row * shape.cols + column)),
                            take(input.child(column * shape.cols + row)), context)) != 0)
                            throw Failure{ErrorCode::Domain, "symmetric eigensystem requires exact symmetry"};
            }
            if (vectors) product(shape.rows, shape.rows, execution);
            Input values(input, precision, execution);
            EigenStorage storage{lmmc_numeric_eigen_q(values.views.data(), shape.rows, symmetric,
                vectors, maximum_iterations, &call.context)};
            const auto &result = storage.value;
            call.check(result.code, result.status);
            if (!symmetric && (!result.imaginary_values || (vectors && !result.imaginary_vectors)))
                throw Failure{ErrorCode::InternalInvariant, "missing complex eigensystem components"};
            auto eigenvalues = take(detail::checked_compound(ExpressionKind::Vector,
                detail::Children(elements(result.real_values, result.imaginary_values, shape.rows,
                    precision, execution)), shape.rows, 1, 0, execution));
            std::optional<Expression> eigenvectors;
            if (vectors) eigenvectors = matrix(result.real_vectors, result.imaginary_vectors,
                shape.rows, shape.cols, precision, execution);
            take(execution.check());
            return EigenResult{std::move(eigenvalues), std::move(eigenvectors), result.iterations, result.status};
        } catch (const Failure &error) { return error; }
    });
}

Outcome<Expression> pseudoinverse(Expression input, Expression tolerance,
    std::size_t maximum_sweeps, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto shape = dimensions(input, maximum_sweeps, execution);
            Input values(input, precision, execution);
            auto cutoff = lower(std::move(tolerance), precision, execution);
            const auto result = lmmc_numeric_pinv_q(values.views.data(), shape.rows, shape.cols,
                cutoff.view(), maximum_sweeps, &call.context);
            Array storage(result.array, lmmc_numeric_array_delete);
            call.check(result.code, result.status);
            auto output = matrix(storage.get(), nullptr, shape.cols, shape.rows, precision, execution);
            take(execution.check());
            return output;
        } catch (const Failure &error) { return error; }
    });
}

Outcome<std::size_t> effective_rank(Expression input, Expression tolerance,
    std::size_t maximum_sweeps, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<std::size_t> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto shape = dimensions(input, maximum_sweeps, execution);
            Input values(input, precision, execution);
            auto cutoff = lower(std::move(tolerance), precision, execution);
            const auto result = lmmc_numeric_effective_rank_q(values.views.data(), shape.rows, shape.cols,
                cutoff.view(), maximum_sweeps, &call.context);
            call.check(result.code, result.status);
            take(execution.check());
            return result.rank;
        } catch (const Failure &error) { return error; }
    });
}
} // namespace lmcas::decomposition
