#include <lmcas/sparse_iterative.hpp>

#include "expression_internal.hpp"
#include "sparse_internal.hpp"
#include <lmmc/numeric_iterative.h>

namespace lmcas::sparse {
namespace {
using detail::Execution;
using detail::Number;
using detail::NumberNumericAccess;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

Expression real(Expression value, std::int64_t precision, Execution &execution) {
    take(detail::measure(value, execution));
    if (!detail::number(value)) value = take(detail::evaluate_numeric(std::move(value), precision, execution));
    const auto *scalar = take(detail::numeric_real(value, execution));
    if (!scalar || !detail::number(*scalar) || !detail::number(*scalar)->is_finite())
        throw Failure{ErrorCode::Domain, "iterative solve requires finite real values"};
    return *scalar;
}
using Real = NumberNumericAccess::Real;
Real lower(Expression value, std::int64_t precision, Execution &execution) {
    value = real(std::move(value), precision, execution);
    return NumberNumericAccess::lower(*detail::number(value), precision, execution);
}
struct Input {
    std::vector<Real> owned;
    std::vector<lmmc_numeric_real_view_t> views;
    Input(std::size_t size, Execution &execution) {
        take(execution.nodes(size));
        owned.reserve(size); views.reserve(size);
    }
    void append(Expression value, std::int64_t precision, Execution &execution) {
        owned.push_back(lower(std::move(value), precision, execution));
        views.push_back(owned.back().view());
    }
};
Input vector_input(const Expression &value, std::size_t size,
                   std::int64_t precision, Execution &execution) {
    if (!value || value.kind() != ExpressionKind::Vector || value.child_count() != size)
        throw Failure{ErrorCode::InvalidArgument, "iterative vector dimension mismatch"};
    Input input(size, execution);
    for (std::size_t i = 0; i < size; ++i) input.append(take(value.child(i)), precision, execution);
    return input;
}
Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}

lmmc_numeric_iterative_method_t method(IterativeMethod value) {
    switch (value) {
    case IterativeMethod::CG: return LMMC_NUMERIC_ITERATIVE_CG;
    case IterativeMethod::BiCGStab: return LMMC_NUMERIC_ITERATIVE_BICGSTAB;
    case IterativeMethod::GMRES: return LMMC_NUMERIC_ITERATIVE_GMRES;
    case IterativeMethod::MINRES: return LMMC_NUMERIC_ITERATIVE_MINRES;
    case IterativeMethod::LSQR: return LMMC_NUMERIC_ITERATIVE_LSQR;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown iterative method"};
}
lmmc_numeric_preconditioner_kind_t preconditioner(Preconditioner value) {
    switch (value) {
    case Preconditioner::None: return LMMC_NUMERIC_PRECONDITIONER_NONE;
    case Preconditioner::Jacobi: return LMMC_NUMERIC_PRECONDITIONER_JACOBI;
    case Preconditioner::ILU0: return LMMC_NUMERIC_PRECONDITIONER_ILU0;
    case Preconditioner::ILUT: return LMMC_NUMERIC_PRECONDITIONER_ILUT;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown iterative preconditioner"};
}

struct Callbacks {
    const LinearOperator &operation;
    Execution &execution;
    std::optional<Failure> failure;

    template<bool transpose>
    static lmmc_numeric_code_t invoke(void *user, const lmmc_decimal_t *const *input,
        std::size_t size, lmmc_decimal_t *const *output, std::size_t count,
        const lmmc_numeric_context_t *context) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        try {
            take(self.execution.check());
            const auto &operation = self.operation;
            if (size != (transpose ? operation.rows : operation.columns) ||
                count != (transpose ? operation.columns : operation.rows))
                throw Failure{ErrorCode::InternalInvariant, "iterative callback dimension changed"};
            const auto callback = transpose ? operation.transpose : operation.forward;
            if (!callback) throw Failure{ErrorCode::InvalidArgument, "iterative operator callback is required"};
            const auto precision = context->decimal.precision;
            take(self.execution.nodes(size));
            std::vector<Expression> entries;
            entries.reserve(size);
            for (std::size_t i = 0; i < size; ++i)
                entries.push_back(imported(input[i], precision, self.execution));
            auto frame = take(detail::checked_compound(ExpressionKind::Vector,
                detail::Children(std::move(entries)), size, 1, 0, self.execution));
            auto value = take(callback(frame, self.execution.context(), operation.user));
            take(self.execution.check());
            if (!value || value.kind() != ExpressionKind::Vector || value.child_count() != count)
                throw Failure{ErrorCode::InvalidArgument, "iterative callback output dimension mismatch"};
            take(self.execution.nodes(count));
            for (std::size_t i = 0; i < count; ++i) {
                auto scalar = real(take(value.child(i)), precision, self.execution);
                take(NumberNumericAccess::assign(output[i], *detail::number(scalar), precision, self.execution));
            }
            return LMMC_NUMERIC_OK;
        } catch (const Failure &error) {
            self.failure = error;
        } catch (const std::bad_alloc &) {
            self.failure = Failure{ErrorCode::AllocationFailure, "iterative callback allocation failed"};
        } catch (const std::length_error &) {
            self.failure = Failure{ErrorCode::ResourceLimit, "iterative callback storage limit exceeded"};
        } catch (...) {
            self.failure = Failure{ErrorCode::InternalInvariant, "iterative callback threw an exception"};
        }
        return LMMC_NUMERIC_INTERRUPTED;
    }
};
struct Storage {
    lmmc_numeric_iterative_result_t value;
    ~Storage() { lmmc_numeric_iterative_result_clear(&value); }
};
IterativeResult solve(const lmmc_numeric_sparse_view_t *matrix,
    const lmmc_numeric_linear_operator_t *operation, Callbacks *callbacks,
    const IterativeProblem &problem, std::int64_t precision, Execution &execution,
    detail::NumericCall &call) {
    const auto rows = matrix ? matrix->rows : operation->rows;
    const auto columns = matrix ? matrix->columns : operation->columns;
    auto rhs = vector_input(problem.rhs, rows, precision, execution);
    std::optional<Input> initial;
    if (problem.initial_guess) initial.emplace(vector_input(*problem.initial_guess, columns, precision, execution));
    const auto &options = problem.options;
    auto absolute = lower(options.absolute_tolerance, precision, execution);
    auto relative = lower(options.relative_tolerance, precision, execution);
    std::optional<Real> drop;
    if (options.preconditioner == Preconditioner::ILUT)
        drop.emplace(lower(options.drop_tolerance, precision, execution));
    lmmc_numeric_iterative_problem_t input{matrix, operation, rhs.views.data(),
        initial ? initial->views.data() : nullptr,
        {method(problem.method), absolute.view(), relative.view(), options.maximum_iterations,
         options.restart, preconditioner(options.preconditioner), drop ? drop->view() : lmmc_numeric_real_view_t{},
         options.maximum_fill}};
    Storage storage{lmmc_numeric_iterative_q(&input, &call.context)};
    if (callbacks && callbacks->failure) throw *callbacks->failure;
    const auto &result = storage.value;
    call.check(result.code, result.status);
    take(execution.nodes(columns));
    std::vector<Expression> entries;
    entries.reserve(columns);
    for (std::size_t i = 0; i < columns; ++i)
        entries.push_back(imported(lmmc_numeric_array_get(result.solution, i), precision, execution));
    auto solution = take(detail::checked_compound(ExpressionKind::Vector,
        detail::Children(std::move(entries)), columns, 1, 0, execution));
    auto initial_norm = imported(result.initial_residual_norm, precision, execution);
    auto final_norm = imported(result.final_residual_norm, precision, execution);
    take(execution.check());
    return {std::move(solution), result.converged != 0, result.iterations,
            std::move(initial_norm), std::move(final_norm), result.status};
}
}

Outcome<IterativeOptions> default_options(std::size_t problem_size, Context &context) {
    return detail::guarded([&]() -> Outcome<IterativeOptions> {
        try {
            Execution execution(context);
            if (!problem_size) return Failure{ErrorCode::InvalidArgument, "iterative problem size must be positive"};
            auto exact = [&](std::string_view value) {
                return take(detail::make_number(Number::exact(value, execution), execution));
            };
            auto absolute = exact("0.000000000001");
            auto relative = exact("0.00000001");
            auto drop = exact("0.0001");
            take(execution.check());
            return IterativeOptions{std::move(absolute), std::move(relative),
                Budget::unlimited, std::min<std::size_t>(problem_size, 30),
                Preconditioner::None, std::move(drop), 20};
        } catch (const Failure &error) { return error; }
    });
}

Outcome<IterativeResult> iterative_solve(const Matrix &matrix, const IterativeProblem &problem,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<IterativeResult> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto *data = detail::SparseAccess::get(matrix);
            if (!data) return Failure{ErrorCode::InvalidArgument, "sparse matrix owner is empty"};
            Input values(data->values.size(), execution);
            for (const auto &value : data->values) values.append(value, precision, execution);
            const lmmc_numeric_sparse_view_t input{data->rows, data->columns, data->values.size(),
                data->row_offsets.data(), data->column_indices.data(), values.views.data()};
            return solve(&input, nullptr, nullptr, problem, precision, execution, call);
        } catch (const Failure &error) { return error; }
    });
}

Outcome<IterativeResult> iterative_solve(const LinearOperator &operation, const IterativeProblem &problem,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<IterativeResult> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            Callbacks callbacks{operation, execution, std::nullopt};
            const lmmc_numeric_linear_operator_t input{operation.rows, operation.columns,
                operation.forward ? &Callbacks::invoke<false> : nullptr,
                operation.transpose ? &Callbacks::invoke<true> : nullptr, &callbacks};
            return solve(nullptr, &input, &callbacks, problem, precision, execution, call);
        } catch (const Failure &error) { return error; }
    });
}
} // namespace lmcas::sparse
