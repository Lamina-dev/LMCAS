#include <lmcas/sparse_iterative.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <stdexcept>

#include "support/check.hpp"
#include "support/context.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
namespace sp = lmcas::sparse;
using test::take;

Expression value(const char *text, Context &context) { return take(parse(text, context)); }
sp::Matrix sparse(const char *text, Context &context) {
    auto result = take(sp::from_dense(value(text, context), value("0", context), context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "closed sparse fixture was undecided"};
    return std::move(*result);
}
bool near(const Expression &actual, const Expression &expected, std::int64_t precision, Context &context) {
    const auto epsilon = value(precision == 15 ? "1e-12" : "1e-97", context);
    auto stored = take(parse(take(display(actual, context)), context));
    auto difference = take(subtract(std::move(stored), expected, context));
    return take(numeric_compare(difference, epsilon, context)) < 0 &&
        take(numeric_compare(difference, take(negate(epsilon, context)), context)) > 0;
}
sp::IterativeOptions options(std::size_t size, std::int64_t precision, Context &context) {
    auto result = take(sp::default_options(size, context));
    result.absolute_tolerance = value("0", context);
    result.relative_tolerance = value(precision == 15 ? "1e-12" : "1e-97", context);
    return result;
}
bool methods_and_preconditioners() {
    Context context;
    for (const auto precision : {15, 100}) {
        for (const auto method : {sp::IterativeMethod::CG, sp::IterativeMethod::BiCGStab,
                sp::IterativeMethod::GMRES, sp::IterativeMethod::MINRES,
                sp::IterativeMethod::LSQR, sp::IterativeMethod::LSMR}) {
            const bool symmetric = method == sp::IterativeMethod::CG || method == sp::IterativeMethod::MINRES;
            auto matrix = sparse(symmetric ? "matrix(2,2,4,1,1,3)" : "matrix(2,2,4,1,2,3)", context);
            auto rhs = value(symmetric ? "vector(6,7)" : "vector(6,8)", context);
            sp::IterativeProblem problem{method, rhs, options(2, precision, context)};
            auto result = take(sp::iterative_solve(matrix, problem, precision, context));
            CHECK(result.converged);
            CHECK(near(take(result.solution.child(0)), value("1", context), precision, context));
            CHECK(near(take(result.solution.child(1)), value("2", context), precision, context));
            CHECK(result.solution.precision() == precision);
        }
        for (const auto preconditioner : {sp::Preconditioner::Jacobi, sp::Preconditioner::ILU0, sp::Preconditioner::ILUT}) {
            auto matrix = sparse("matrix(3,3,4,1,0,2,5,1,0,1,3)", context);
            sp::IterativeProblem problem{sp::IterativeMethod::GMRES, value("vector(6,15,11)", context), options(3, precision, context)};
            problem.options.preconditioner = preconditioner;
            auto result = take(sp::iterative_solve(matrix, problem, precision, context));
            CHECK(result.converged);
            for (std::size_t i = 0; i < 3; ++i)
                CHECK(near(take(result.solution.child(i)), value(i == 0 ? "1" : i == 1 ? "2" : "3", context), precision, context));
        }
    }
    return true;
}

bool default_limits() {
    Context context;
    const auto defaults = take(sp::default_options(2, context));
    const auto largest = take(sp::default_options(Budget::unlimited, context));
    CHECK(largest.maximum_iterations == Budget::unlimited && largest.restart == 30 && largest.maximum_fill == 20);
    const auto empty = sp::default_options(0, context);
    CHECK(!empty && empty.error().code == ErrorCode::InvalidArgument);
    auto matrix = sparse("matrix(2,2,4,1,1,3)", context);
    sp::IterativeProblem problem{sp::IterativeMethod::CG, value("vector(6,7)", context), defaults};
    const auto solved = take(sp::iterative_solve(matrix, problem, 30, context));
    CHECK(solved.converged && solved.iterations > 0);
    CHECK(solved.termination == sp::IterativeTermination::Residual);
    CHECK(!solved.normal_residual_norm && !solved.operator_norm_estimate && !solved.condition_estimate);
    CHECK(near(take(solved.solution.child(0)), value("1", context), 15, context));
    CHECK(near(take(solved.solution.child(1)), value("2", context), 15, context));
    problem.options.maximum_iterations = 1;
    const auto limited = take(sp::iterative_solve(matrix, problem, 30, context));
    CHECK(!limited.converged && limited.iterations == 1);
    CHECK(limited.termination == sp::IterativeTermination::IterationLimit);
    CHECK(take(numeric_compare(limited.final_residual_norm, value("0", context), context)) > 0);
    problem.options.maximum_iterations = 0;
    const auto zero = sp::iterative_solve(matrix, problem, 30, context);
    CHECK(!zero && zero.error().code == ErrorCode::InvalidArgument);
    return true;
}

struct CallbackState {
    sp::Matrix matrix, transposed;
    std::optional<Expression> retained;
    std::string original;
    std::size_t forwards = 0, transposes = 0;
};
Outcome<Expression> apply(const Expression &input, Context &context, void *user, bool transposed) {
    auto &state = *static_cast<CallbackState *>(user);
    if (!state.retained) {
        state.retained = input;
        state.original = take(display(input, context));
    }
    const auto &matrix = transposed ? state.transposed : state.matrix;
    if (transposed) {
        ++state.transposes;
    } else ++state.forwards;
    auto result = take(sp::multiply(matrix, input, context));
    if (!result) return Failure{ErrorCode::InternalInvariant, "closed operator product was undecided"};
    return std::move(*result);
}
Outcome<Expression> forward(const Expression &input, Context &context, void *user) {
    return apply(input, context, user, false);
}
Outcome<Expression> transpose(const Expression &input, Context &context, void *user) {
    return apply(input, context, user, true);
}
bool matrix_free_and_least_squares() {
    Context context;
    for (const auto precision : {15, 100}) {
        auto matrix = sparse("matrix(3,2,1,0,0,1,1,1)", context);
        CallbackState state{matrix, take(sp::transpose(matrix, context)), std::nullopt, {}, 0, 0};
        sp::LinearOperator operation{3, 2, forward, transpose, &state};
        for (const auto method : {sp::IterativeMethod::LSQR, sp::IterativeMethod::LSMR}) {
            sp::IterativeProblem problem{method, value("vector(1,2,4)", context), options(2, precision, context)};
            auto result = take(sp::iterative_solve(operation, problem, precision, context));
            CHECK(result.converged && result.termination == sp::IterativeTermination::Stationary);
            CHECK(near(take(result.solution.child(0)), value("4/3", context), precision, context));
            CHECK(near(take(result.solution.child(1)), value("7/3", context), precision, context));
            CHECK(take(numeric_compare(result.final_residual_norm, value("1/2", context), context)) > 0);
            CHECK(result.normal_residual_norm && near(*result.normal_residual_norm, value("0", context), precision, context));
            CHECK(result.operator_norm_estimate && near(*result.operator_norm_estimate, value("2", context), precision, context));
            CHECK(result.condition_estimate && take(numeric_compare(*result.condition_estimate, value("2", context), context)) > 0);
            CHECK(state.forwards > 1 && state.transposes > 1);
            CHECK(state.retained && take(display(*state.retained, context)) == state.original);
            auto explicit_result = take(sp::iterative_solve(matrix, problem, precision, context));
            CHECK(explicit_result.converged);
            CHECK(near(take(explicit_result.solution.child(0)), value("4/3", context), precision, context));
            CHECK(near(take(explicit_result.solution.child(1)), value("7/3", context), precision, context));
        }
    }
    return true;
}

Outcome<Expression> typed_failure(const Expression &, Context &, void *) {
    return Failure{ErrorCode::ResourceLimit, "sentinel callback failure"};
}
Outcome<Expression> wrong_shape(const Expression &, Context &context, void *) { return value("1", context); }
Outcome<Expression> throwing(const Expression &, Context &, void *) { throw std::runtime_error("callback"); }
Outcome<Expression> cancel_transpose(const Expression &input, Context &context, void *user) {
    auto result = transpose(input, context, user);
    context.cancel();
    return result;
}
bool minimum_norm() {
    Context context;
    auto matrix = sparse("matrix(2,3,1,2,0,2,4,0)", context);
    CallbackState state{matrix, take(sp::transpose(matrix, context)), std::nullopt, {}, 0, 0};
    sp::LinearOperator operation{2, 3, forward, transpose, &state};
    for (const auto method : {sp::IterativeMethod::LSQR, sp::IterativeMethod::LSMR}) {
        sp::IterativeProblem problem{method, value("vector(1,3)", context), options(3, 15, context)};
        auto result = take(sp::iterative_solve(operation, problem, 15, context));
        CHECK(result.converged && result.termination == sp::IterativeTermination::Stationary);
        CHECK(result.solution.child_count() == 3);
        CHECK(near(take(result.solution.child(0)), value("7/25", context), 15, context));
        CHECK(near(take(result.solution.child(1)), value("14/25", context), 15, context));
        CHECK(near(take(result.solution.child(2)), value("0", context), 15, context));
        CHECK(result.operator_norm_estimate && near(*result.operator_norm_estimate, value("5", context), 15, context));
        CHECK(result.condition_estimate && near(*result.condition_estimate, value("1", context), 15, context));
        auto projection = take(sp::multiply(matrix, result.solution, context));
        CHECK(projection && near(take(projection->child(0)), value("7/5", context), 15, context));
        CHECK(near(take(projection->child(1)), value("14/5", context), 15, context));
        problem.initial_guess = take(parse(take(display(result.solution, context)), context));
        auto restart = take(sp::iterative_solve(matrix, problem, 15, context));
        CHECK(restart.converged && !restart.iterations && restart.normal_residual_norm);
        CHECK(!restart.operator_norm_estimate && !restart.condition_estimate);
        CHECK(near(restart.solution_norm, result.solution_norm, 15, context));
        problem.initial_guess = value("vector(0,0)", context);
        auto wrong = sp::iterative_solve(operation, problem, 15, context);
        CHECK(!wrong && wrong.error().code == ErrorCode::InvalidArgument);
        problem.initial_guess.reset();
        auto invalid = operation;
        invalid.transpose = nullptr;
        auto missing = sp::iterative_solve(invalid, problem, 15, context);
        CHECK(!missing && missing.error().code == ErrorCode::InvalidArgument);
        invalid.transpose = wrong_shape;
        auto shape = sp::iterative_solve(invalid, problem, 15, context);
        CHECK(!shape && shape.error().code == ErrorCode::InvalidArgument);
        Context cancelled;
        invalid.transpose = cancel_transpose;
        auto stopped = sp::iterative_solve(invalid, problem, 15, cancelled);
        CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    }
    return true;
}

bool rank_one_corrections() {
    Context context;
    const auto matrix = sparse("matrix(3,3,1,1,1,2,2,2,0,0,0)", context);
    CHECK(take(sp::rank(matrix, context)) == 1);
    const auto zero = value("0", context), one = value("1", context);
    for (const auto method : {sp::IterativeMethod::LSQR, sp::IterativeMethod::LSMR}) {
        sp::IterativeProblem problem{method, value("vector(3,6,1)", context), options(3, 15, context)};
        const auto fit = take(sp::iterative_solve(matrix, problem, 15, context));
        CHECK(fit.converged && fit.termination == sp::IterativeTermination::Stationary);
        CHECK(fit.condition_estimate && near(*fit.condition_estimate, one, 15, context));
        CHECK(near(fit.final_residual_norm, one, 15, context));
        CHECK(fit.normal_residual_norm && near(*fit.normal_residual_norm, zero, 15, context));
        for (std::size_t i = 0; i < 3; ++i)
            CHECK(near(take(fit.solution.child(i)), one, 15, context));

        // The minimum-norm correction leaves the initial kernel component intact.
        problem.initial_guess = value("vector(1,-1,0)", context);
        problem.rhs = value("vector(3,6,0)", context);
        const auto shifted = take(sp::iterative_solve(matrix, problem, 15, context));
        CHECK(shifted.converged && shifted.termination == sp::IterativeTermination::Residual);
        CHECK(near(shifted.final_residual_norm, zero, 15, context));
        CHECK(near(take(shifted.solution.child(0)), value("2", context), 15, context));
        CHECK(near(take(shifted.solution.child(1)), zero, 15, context));
        CHECK(near(take(shifted.solution.child(2)), one, 15, context));
    }
    return true;
}

bool failures_and_rounded_diagnostics() {
    Context context;
    auto matrix = sparse("matrix(1,1,3)", context);
    sp::IterativeProblem problem{sp::IterativeMethod::CG, value("vector(1)", context), options(1, 15, context)};
    problem.options.relative_tolerance = value("0", context);
    problem.options.maximum_iterations = 4;
    auto rounded = take(sp::iterative_solve(matrix, problem, 3, context));
    CHECK(!rounded.converged);
    CHECK(take(numeric_equal(take(rounded.solution.child(0)), value("0.333", context), context)));
    CHECK(take(numeric_equal(rounded.final_residual_norm, value("0.001", context), context)));
    // (2/3)(1/3) = 2/9 before rounding the initial solution to 0.333.
    sp::IterativeProblem rational{sp::IterativeMethod::CG, value("vector(2/9)", context),
        problem.options, value("vector(1/3)", context)};
    rational.options.absolute_tolerance = value("1e-10", context);
    const auto restart = take(sp::iterative_solve(sparse("matrix(1,1,2/3)", context), rational, 3, context));
    CHECK(!restart.converged && restart.iterations == 0);
    CHECK(restart.termination == sp::IterativeTermination::PrecisionLimit);
    CHECK(take(numeric_equal(restart.final_residual_norm, value("0.000222", context), context)));
    for (const auto method : {sp::IterativeMethod::LSQR, sp::IterativeMethod::LSMR}) {
        auto limited = problem;
        limited.method = method;
        limited.options.relative_tolerance = value("1e-10", context);
        auto result = take(sp::iterative_solve(matrix, limited, 3, context));
        CHECK(!result.converged && result.termination == sp::IterativeTermination::PrecisionLimit);
        CHECK(take(numeric_equal(result.solution_norm, value("0.333", context), context)));
        CHECK(result.normal_residual_norm && take(numeric_equal(*result.normal_residual_norm, value("0.003", context), context)));
    }
    auto missing_precision = sp::iterative_solve(matrix, problem, 0, context);
    CHECK(!missing_precision && missing_precision.error().code == ErrorCode::InvalidArgument);
    sp::LinearOperator operation{1, 1, typed_failure, nullptr, nullptr};
    auto failed = sp::iterative_solve(operation, problem, 15, context);
    CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
    CHECK(std::string(failed.error().message) == "sentinel callback failure");
    operation.forward = wrong_shape;
    auto shape = sp::iterative_solve(operation, problem, 15, context);
    CHECK(!shape && shape.error().code == ErrorCode::InvalidArgument);
    operation.forward = throwing;
    auto exception = sp::iterative_solve(operation, problem, 15, context);
    CHECK(!exception && exception.error().code == ErrorCode::InternalInvariant);
    CallbackState state{matrix, matrix, std::nullopt, {}, 0, 0};
    operation.forward = forward;
    operation.user = &state;
    problem.initial_guess = value("vector(1/3)", context);
    problem.options.absolute_tolerance = value("1e-12", context);
    auto initial = take(sp::iterative_solve(operation, problem, 15, context));
    CHECK(initial.converged && initial.iterations == 0);
    Context cancelled;
    cancelled.cancel();
    auto stopped = sp::iterative_solve(matrix, problem, 15, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Context limited(test::step_budget(2));
    auto exhausted = sp::iterative_solve(matrix, problem, 15, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return true;
}

bool moved_inputs() {
    Context context;
    auto matrix = sparse("matrix(1,1,2)", context);
    CallbackState state{matrix, matrix, std::nullopt, {}, 0, 0};
    sp::LinearOperator operation{1, 1, forward, transpose, &state};
    auto check = [&](const auto &source) {
        for (const bool initial : {false, true}) {
            sp::IterativeProblem problem{sp::IterativeMethod::CG, value("vector(2)", context), options(1, 15, context)};
            problem.initial_guess = value("vector(0)", context);
            auto &input = initial ? *problem.initial_guess : problem.rhs;
            auto live = std::move(input);
            CHECK(!input);
            auto failed = sp::iterative_solve(source, problem, 15, context);
            CHECK(!failed && failed.error().code == ErrorCode::InvalidArgument);
            input = std::move(live);
            auto result = take(sp::iterative_solve(source, problem, 15, context));
            CHECK(result.converged);
            CHECK(near(take(result.solution.child(0)), value("1", context), 15, context));
        }
        return true;
    };
    CHECK(check(matrix));
    CHECK(check(operation));
    return true;
}

Outcome<Expression> moved_result(const Expression &, Context &, void *user) {
    return *static_cast<Expression *>(user);
}
bool moved_callback_result() {
    Context context;
    auto matrix = sparse("matrix(1,1,2)", context);
    CallbackState state{matrix, matrix, std::nullopt, {}, 0, 0};
    auto moved = value("vector(2)", context);
    const auto rhs = std::move(moved);
    CHECK(!moved);
    sp::IterativeProblem problem{sp::IterativeMethod::CG, rhs, options(1, 15, context)};
    sp::LinearOperator operation{1, 1, moved_result, nullptr, &moved};
    auto failed = sp::iterative_solve(operation, problem, 15, context);
    CHECK(!failed && failed.error().code == ErrorCode::InvalidArgument);
    operation.forward = forward;
    operation.user = &state;
    auto result = take(sp::iterative_solve(operation, problem, 15, context));
    CHECK(result.converged && state.forwards > 0);
    CHECK(near(take(result.solution.child(0)), value("1", context), 15, context));
    return true;
}
}

int unit_test_sparse_iterative(int, char **) {
    try { return methods_and_preconditioners() && default_limits() && matrix_free_and_least_squares() &&
        minimum_norm() && rank_one_corrections() && failures_and_rounded_diagnostics() &&
        moved_inputs() && moved_callback_result() ? 0 : 1; }
    catch (const lmcas::Failure &error) { std::fprintf(stderr, "%s\n", error.message); return 1; }
}
