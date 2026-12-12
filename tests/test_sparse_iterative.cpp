#include <lmcas/sparse_iterative.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <stdexcept>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
namespace sp = lmcas::sparse;
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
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
                sp::IterativeMethod::GMRES, sp::IterativeMethod::MINRES, sp::IterativeMethod::LSQR}) {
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
    CHECK(near(take(solved.solution.child(0)), value("1", context), 15, context));
    CHECK(near(take(solved.solution.child(1)), value("2", context), 15, context));
    problem.options.maximum_iterations = 1;
    const auto limited = take(sp::iterative_solve(matrix, problem, 30, context));
    CHECK(!limited.converged && limited.iterations == 1);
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
        sp::IterativeProblem problem{sp::IterativeMethod::LSQR, value("vector(1,2,4)", context), options(2, precision, context)};
        auto result = take(sp::iterative_solve(operation, problem, precision, context));
        CHECK(result.converged);
        CHECK(near(take(result.solution.child(0)), value("4/3", context), precision, context));
        CHECK(near(take(result.solution.child(1)), value("7/3", context), precision, context));
        CHECK(take(numeric_compare(result.final_residual_norm, value("1/2", context), context)) > 0);
        CHECK(state.forwards > 1 && state.transposes > 1);
        CHECK(state.retained && take(display(*state.retained, context)) == state.original);
        auto explicit_matrix = sparse("matrix(3,2,1,0,0,1,1,1)", context);
        auto explicit_result = take(sp::iterative_solve(explicit_matrix, problem, precision, context));
        CHECK(explicit_result.converged);
        CHECK(near(take(explicit_result.solution.child(0)), value("4/3", context), precision, context));
        CHECK(near(take(explicit_result.solution.child(1)), value("7/3", context), precision, context));
    }
    return true;
}

Outcome<Expression> typed_failure(const Expression &, Context &, void *) {
    return Failure{ErrorCode::ResourceLimit, "sentinel callback failure"};
}
Outcome<Expression> wrong_shape(const Expression &, Context &context, void *) { return value("1", context); }
Outcome<Expression> throwing(const Expression &, Context &, void *) { throw std::runtime_error("callback"); }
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
    Budget budget;
    budget.max_steps = 2;
    Context limited(budget);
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

int main() {
    try { return methods_and_preconditioners() && default_limits() && matrix_free_and_least_squares() &&
        failures_and_rounded_diagnostics() && moved_inputs() && moved_callback_result() ? 0 : 1; }
    catch (const lmcas::Failure &error) { std::fprintf(stderr, "%s\n", error.message); return 1; }
}
