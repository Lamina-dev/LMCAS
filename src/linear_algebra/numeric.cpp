#include <lmcas/numeric_linear_algebra.hpp>

#include "core/number_input.hpp"
#include <lmmc/numeric_eigen.h>
#include <lmmc/numeric_svd.h>

namespace lmcas::decomposition {
namespace {
using detail::Execution;
using detail::Number;
using detail::NumberNumericAccess;
using detail::NumericInput;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

constexpr auto domain_message = "numerical decomposition requires finite real values";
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
struct SVDStorage {
    lmmc_numeric_svd_result_t value;
    ~SVDStorage() { lmmc_numeric_svd_result_clear(&value); }
};
struct EigenStorage {
    lmmc_numeric_eigen_result_t value;
    ~EigenStorage() { lmmc_numeric_eigen_result_clear(&value); }
};
struct QZStorage {
    lmmc_numeric_qz_result_t value;
    ~QZStorage() { lmmc_numeric_qz_result_clear(&value); }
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

using Entry = std::array<Number, 2>;
using Dense = std::vector<Entry>;

Dense exponential_input(const Expression &input, Execution &work) {
    const auto precision = work.policy().precision;
    Dense values;
    values.reserve(input.child_count());
    for (std::size_t i = 0; i < input.child_count(); ++i) {
        auto value = take(input.child(i));
        auto parts = take(detail::numeric_parts(value, work));
        if (!parts.real) {
            value = take(detail::round_result(std::move(value), precision, work));
            parts = take(detail::numeric_parts(value, work));
        }
        if (!parts.real || !parts.real->is_finite())
            throw Failure{ErrorCode::Domain, "matrix exponential requires finite numeric entries"};
        values.push_back({take(parts.real->approximate(precision, work)),
            parts.imaginary ? take(parts.imaginary->approximate(precision, work)) : take(Number::integer(0, work))});
    }
    return values;
}

Dense multiply(const Dense &a, const Dense &b, std::size_t n, Execution &work) {
    Dense result;
    result.reserve(a.size());
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            take(work.step(n));
            Entry sum{take(Number::integer(0, work)), take(Number::integer(0, work))};
            for (std::size_t k = 0; k < n; ++k) {
                const auto &x = a[i * n + k], &y = b[k * n + j];
                for (unsigned u = 0; u < 2; ++u) {
                    if (x[u].is_zero()) continue;
                    for (unsigned v = 0; v < 2; ++v) {
                        if (y[v].is_zero()) continue;
                        auto term = take(Number::multiply(x[u], y[v], work));
                        auto &component = sum[u ^ v];
                        component = u && v ? take(Number::subtract(component, term, work)) :
                            take(Number::add(component, term, work));
                    }
                }
            }
            result.push_back(std::move(sum));
        }
    }
    return result;
}

Dense exponential_series(const Dense &a, std::size_t n, Execution &work) {
    const auto precision = work.policy().precision;
    const auto epsilon = take(Number::stored_approximate("1e-" + std::to_string(precision), precision, work));
    const auto negative = take(epsilon.negate(work));
    const auto one = take(Number::integer(1, work));
    Dense sum;
    sum.reserve(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum.push_back({take(a[i][0].approximate(precision, work)), take(a[i][1].approximate(precision, work))});
        if (i % (n + 1) == 0) sum.back()[0] = take(Number::add(sum.back()[0], one, work));
    }
    Dense term;
    for (std::size_t k = 2; ; ++k) {
        term = multiply(k == 2 ? a : term, a, n, work);
        const auto divisor = take(Number::unsigned_integer(k, work));
        bool zero = true, small = true;
        for (std::size_t i = 0; i < term.size(); ++i) {
            for (unsigned j = 0; j < 2; ++j) {
                auto &x = term[i][j];
                if (x.is_zero()) continue;
                zero = false;
                x = take(Number::divide(x, divisor, work));
                sum[i][j] = take(Number::add(sum[i][j], x, work));
                if (small) small = x.is_negative() ? take(x.compare(negative, work)) > 0 :
                    take(x.compare(epsilon, work)) < 0;
            }
        }
        // A path through n vertices can first contribute at degree n-1.
        if (zero || (small && k >= n - 1)) return sum;
    }
}

Expression exponential(const Expression &input, std::int64_t precision, Execution &output) {
    take(output.decimal_context(precision));
    take(detail::measure(input, output));
    const auto shape = input.shape();
    if (input.kind() != ExpressionKind::Matrix || !shape || !shape->rows || shape->rows != shape->cols)
        throw Failure{ErrorCode::InvalidArgument, "matrix exponential requires a nonempty square matrix"};
    const auto n = shape->rows;
    product(n, n, output);

    // As in mpmath's Taylor expm, extra halvings trade series terms for squarings.
    const auto digits = take(Number::integer(precision, output));
    const auto extra = take(take(digits.integer_sqrt(output)).to_i64(output));
    NumericalPolicy policy;
    policy.precision = precision + 24 + extra;
    if (policy.precision > LMMC_DECIMAL_MAX_PRECISION)
        throw Failure{ErrorCode::ResourceLimit, "matrix exponential exceeds Decimal precision"};
    Execution work(output.context(), policy);
    auto a = exponential_input(input, work);
    auto norm = take(Number::integer(0, work));
    for (std::size_t i = 0; i < n; ++i) {
        auto row = take(Number::integer(0, work));
        for (std::size_t j = 0; j < n; ++j)
            for (const auto &x : a[i * n + j])
                if (!x.is_zero()) row = x.is_negative() ? take(Number::subtract(row, x, work)) :
                    take(Number::add(row, x, work));
        if (take(row.compare(norm, work)) > 0) norm = std::move(row);
    }
    if (!norm.is_zero()) {
        auto decimal = take(NumberNumericAccess::materialize(norm, policy.precision, work));
        const auto magnitude = std::max<std::int64_t>(0, lmmc_decimal_exponent(decimal.get()) +
            static_cast<std::int64_t>(lmmc_decimal_digits(decimal.get())));
        // 2^10 > 10^3. Allow for amplification by 2^s during squaring,
        // re-evaluating the original inputs rather than padding rounded entries.
        const auto s = 3 * magnitude + (magnitude + 2) / 3 + extra;
        const auto required = precision + 16 + extra + 2 * magnitude;
        if (required > policy.precision) {
            policy.precision = required;
            if (policy.precision > LMMC_DECIMAL_MAX_PRECISION)
                throw Failure{ErrorCode::ResourceLimit, "matrix exponential exceeds Decimal precision"};
            a = exponential_input(input, work);
        }
        const auto one = take(Number::integer(1, work));
        const auto scale = take(one.integer_shift(take(Number::integer(s, work)), true, work));
        for (auto &entry : a)
            for (auto &x : entry)
                if (!x.is_zero()) x = take(Number::divide(x, scale, work));
        a = exponential_series(a, n, work);
        for (std::int64_t i = 0; i < s; ++i) a = multiply(a, a, n, work);
    } else {
        for (std::size_t i = 0; i < n; ++i) a[i * n + i][0] = take(Number::integer(1, work));
    }

    std::vector<Expression> values;
    values.reserve(a.size());
    for (const auto &entry : a) {
        auto real = take(entry[0].approximate(precision, output));
        if (entry[1].is_zero()) values.push_back(take(detail::make_number(std::move(real), output)));
        else values.push_back(take(detail::make_complex(Entry{std::move(real),
            take(entry[1].approximate(precision, output))}, output)));
    }
    return take(detail::checked_compound(ExpressionKind::Matrix, detail::Children(std::move(values)), n, n, 0, output));
}
}

Outcome<Expression> expm(Expression input, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            return exponential(input, precision, execution);
        } catch (const Failure &error) { return error; }
    });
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
            NumericInput values(input, precision, execution, domain_message);
            SVDStorage storage{lmmc_numeric_svd_q(values.data(), shape.rows, shape.cols,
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
            NumericInput values(input, precision, execution, domain_message);
            EigenStorage storage{lmmc_numeric_eigen_q(values.data(), shape.rows, symmetric,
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

Outcome<QZResult> qz(Expression a, Expression b, std::size_t maximum_iterations,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<QZResult> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto lhs = dimensions(a, maximum_iterations, execution);
            const auto rhs = dimensions(b, maximum_iterations, execution);
            const auto n = lhs.rows;
            if (lhs.cols != n || rhs.rows != n || rhs.cols != n)
                throw Failure{ErrorCode::InvalidArgument, "QZ requires equal-sized square matrices"};
            product(n, n, execution);
            NumericInput first(a, precision, execution, domain_message);
            NumericInput second(b, precision, execution, domain_message);
            QZStorage storage{lmmc_numeric_qz_q(first.data(), second.data(), n,
                maximum_iterations, &call.context)};
            const auto &result = storage.value;
            call.check(result.code, result.status);
            QZResult output{matrix(result.s, nullptr, n, n, precision, execution),
                matrix(result.t, nullptr, n, n, precision, execution),
                matrix(result.q, nullptr, n, n, precision, execution),
                matrix(result.z, nullptr, n, n, precision, execution), result.iterations, result.status};
            take(execution.check());
            return output;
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
            NumericInput values(input, precision, execution, domain_message);
            auto cutoff = NumberNumericAccess::lower(std::move(tolerance), precision, execution, domain_message);
            const auto result = lmmc_numeric_pinv_q(values.data(), shape.rows, shape.cols,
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
            NumericInput values(input, precision, execution, domain_message);
            auto cutoff = NumberNumericAccess::lower(std::move(tolerance), precision, execution, domain_message);
            const auto result = lmmc_numeric_effective_rank_q(values.data(), shape.rows, shape.cols,
                cutoff.view(), maximum_sweeps, &call.context);
            call.check(result.code, result.status);
            take(execution.check());
            return result.rank;
        } catch (const Failure &error) { return error; }
    });
}
} // namespace lmcas::decomposition
