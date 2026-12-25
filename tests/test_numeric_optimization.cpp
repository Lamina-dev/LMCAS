#include <lmcas/numeric_optimization.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>
#include <lmmc/decimal_context.h>

#include <cstdio>
#include <stdexcept>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
using optimization::Method;
using optimization::Stop;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

Expression n(const char *text, Context &context) { return take(exact(text, context)); }

Budget budget() {
    Budget result;
    result.max_steps = 200'000'000;
    return result;
}

bool equal(const Expression &actual, const Expression &expected, Context &context) {
    return take(numeric_compare(actual, expected, context)) == 0;
}

bool near(const Expression &actual, const Expression &expected, const char *bound, Context &context) {
    auto error = take(apply(Function::Abs, take(subtract(actual, expected, context)), context));
    return take(numeric_compare(error, n(bound, context), context)) < 0;
}

optimization::ScalarCallback scalar(const char *text, Context &context) {
    auto expression = take(parse(text, context));
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    return [expression, x, y](const std::vector<Expression> &state, Context &owner) -> Outcome<Expression> {
        std::vector<Rule> rules{take(rule(x, state[0], owner))};
        if (state.size() == 2) rules.push_back(take(rule(y, state[1], owner)));
        return substitute(expression, rules, owner);
    };
}

optimization::VectorCallback vector_function(const char *text, Context &context) {
    auto callback = scalar(text, context);
    return [callback](const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
        auto value = take(callback(state, owner));
        std::vector<Expression> entries;
        for (std::size_t i = 0; i < value.child_count(); ++i) entries.push_back(take(value.child(i)));
        return entries;
    };
}

optimization::Problem root(Method method, Context &context) {
    return {{n("1", context)}, method,
        {n("1e-12", context), n("0", context), 100, 40, 7, n("0.01", context)},
        vector_function("vector(x^2-2)", context), {}, {}, {}};
}

optimization::Problem quadratic(Method method, Context &context) {
    return {{n("1", context)}, method,
        {n("0", context), n("0", context), 10, 40, 7, std::nullopt}, {}, {},
        vector_function("vector(2*x)", context), scalar("x^2", context)};
}

bool roots() {
    for (const auto precision : {15, 100}) {
        NumericalPolicy policy;
        policy.precision = 3;
        Context context(budget(), policy);
        const char *tolerance = precision == 15 ? "1e-12" : "1e-80";
        const char *bound = precision == 15 ? "2e-12" : "2e-80";
        for (const auto method : {Method::Newton, Method::Broyden, Method::LevenbergMarquardt}) {
            for (const bool supplied : {false, true}) {
                if (supplied && method == Method::Broyden) continue;
                auto request = root(method, context);
                request.controls.absolute_tolerance = n(tolerance, context);
                if (supplied) request.jacobian = vector_function("vector(2*x)", context);
                const auto solution = take(optimization::solve(request, precision, context));
                CHECK(solution.stop == Stop::Converged && solution.state.size() == 1 && solution.residual);
                CHECK(solution.iterations > 1 && solution.function_evaluations > solution.iterations);
                CHECK(solution.state[0].precision() == precision && solution.residual->precision() == precision);
                CHECK(solution.objective.has_value() == (method == Method::LevenbergMarquardt));
                CHECK(solution.objective_evaluations == 0 && solution.gradient_evaluations == 0);
                CHECK(!solution.gradient_norm || method == Method::LevenbergMarquardt);
                CHECK(equal(request.initial_state[0], n("1", context), context));
                CHECK(request.initial_state[0].precision() == 0);
                // Re-evaluate the stored state with guard digits, independently of solver diagnostics.
                const auto x = take(round_result(solution.state[0], precision + 30, context));
                const auto residual = take(subtract(take(multiply(x, x, context)), n("2", context), context));
                const auto norm = take(apply(Function::Abs, residual, context));
                CHECK(near(norm, n("0", context), bound, context));
                CHECK(near(*solution.residual, norm, bound, context));
                if (method == Method::LevenbergMarquardt) {
                    CHECK(solution.gradient_norm);
                    const auto gradient = take(multiply(take(multiply(n("2", context), x, context)), norm, context));
                    CHECK(near(*solution.gradient_norm, gradient, precision == 15 ? "1e-11" : "1e-79", context));
                }
                if (supplied) CHECK(solution.jacobian_evaluations > 0);
                if (method == Method::Broyden)
                    CHECK(solution.function_evaluations == solution.iterations + 2);
            }
        }
    }
    return true;
}

bool coupled_systems() {
    for (const auto precision : {15, 100}) {
        Context context(budget());
        for (const auto method : {Method::Newton, Method::Broyden}) {
            auto request = root(method, context);
            request.initial_state = {n("0", context), n("0", context)};
            request.function = vector_function("vector(2*x+y-4,x+3*y-7)", context);
            request.controls.absolute_tolerance = n(precision == 15 ? "1e-12" : "1e-85", context);
            if (method == Method::Newton) request.jacobian = vector_function("vector(2,1,1,3)", context);
            const auto solution = take(optimization::solve(request, precision, context));
            CHECK(solution.stop == Stop::Converged && solution.residual);
            const char *bound = precision == 15 ? "1e-11" : "1e-84";
            CHECK(near(solution.state[0], n("1", context), bound, context));
            CHECK(near(solution.state[1], n("2", context), bound, context));
            auto x = take(round_result(solution.state[0], precision + 20, context));
            auto y = take(round_result(solution.state[1], precision + 20, context));
            auto first = take(subtract(take(add(take(multiply(n("2", context), x, context)), y, context)), n("4", context), context));
            auto second = take(subtract(take(add(x, take(multiply(n("3", context), y, context)), context)), n("7", context), context));
            CHECK(near(first, n("0", context), bound, context));
            CHECK(near(second, n("0", context), bound, context));
        }
        auto request = root(Method::Broyden, context);
        request.initial_state = {n("0.5", context), n("1.5", context)};
        request.function = vector_function("vector(x^2+y-3,x+y^2-5)", context);
        request.controls.absolute_tolerance = n(precision == 15 ? "1e-11" : "1e-80", context);
        const auto solution = take(optimization::solve(request, precision, context));
        CHECK(solution.stop == Stop::Converged && solution.iterations > 2);
        CHECK(solution.function_evaluations == solution.iterations + 3);
        const char *bound = precision == 15 ? "1e-10" : "1e-79";
        const auto x = take(round_result(solution.state[0], precision + 30, context));
        const auto y = take(round_result(solution.state[1], precision + 30, context));
        const auto first = take(subtract(take(add(take(multiply(x, x, context)), y, context)), n("3", context), context));
        const auto second = take(subtract(take(add(x, take(multiply(y, y, context)), context)), n("5", context), context));
        CHECK(near(first, n("0", context), bound, context));
        CHECK(near(second, n("0", context), bound, context));
        CHECK(near(solution.state[0], n("1", context), bound, context));
        CHECK(near(solution.state[1], n("2", context), bound, context));
    }
    return true;
}

bool minimizers() {
    for (const auto precision : {15, 100}) for (const auto method : {Method::LBFGS, Method::GradientDescent}) {
        NumericalPolicy policy;
        policy.precision = 3;
        Context context(budget(), policy);
        auto request = quadratic(method, context);
        request.initial_state = {n("0", context), n("0", context)};
        request.objective = scalar("(x-3)^2/4+(y+2)^2/2", context);
        request.gradient = vector_function("vector((x-3)/2,y+2)", context);
        request.controls.maximum_iterations = 1000;
        request.controls.absolute_tolerance = n(precision == 15 ? "1e-11" : "1e-80", context);
        const auto solution = take(optimization::solve(request, precision, context));
        CHECK(solution.stop == Stop::Converged && solution.iterations > 1);
        CHECK(solution.residual && solution.objective);
        CHECK(solution.function_evaluations == 0 && solution.jacobian_evaluations == 0);
        CHECK(solution.gradient_evaluations >= solution.iterations + 1);
        CHECK(solution.state[0].precision() == precision && solution.objective->precision() == precision);
        const char *bound = precision == 15 ? "1e-10" : "1e-79";
        CHECK(near(solution.state[0], n("3", context), bound, context));
        CHECK(near(solution.state[1], n("-2", context), bound, context));
        const auto dx = take(subtract(take(round_result(solution.state[0], precision + 30, context)), n("3", context), context));
        const auto dy = take(add(take(round_result(solution.state[1], precision + 30, context)), n("2", context), context));
        const auto xx = take(multiply(dx, dx, context)), yy = take(multiply(dy, dy, context));
        const auto objective = take(add(take(divide(xx, n("4", context), context)), take(divide(yy, n("2", context), context)), context));
        const auto norm = take(apply(Function::Sqrt, take(add(take(divide(xx, n("4", context), context)), yy, context)), context));
        CHECK(near(norm, n("0", context), bound, context));
        CHECK(near(*solution.residual, norm, bound, context));
        CHECK(near(*solution.objective, objective, precision == 15 ? "1e-20" : "1e-150", context));
    }
    return true;
}

bool rosenbrock() {
    for (const auto precision : {15, 100}) {
        Context context(budget());
        auto request = quadratic(Method::LBFGS, context);
        request.initial_state = {n("-1", context), n("-1", context)};
        request.objective = scalar("100*(y-x^2)^2+(1-x)^2", context);
        request.gradient = vector_function("vector(-400*x*(y-x^2)+2*(x-1),200*(y-x^2))", context);
        request.controls.maximum_iterations = 50000;
        request.controls.lbfgs_memory = 20;
        request.controls.absolute_tolerance = n(precision == 15 ? "1e-10" : "1e-75", context);
        const auto solution = take(optimization::solve(request, precision, context));
        CHECK(solution.stop == Stop::Converged && solution.iterations > 2);
        const char *bound = precision == 15 ? "1e-8" : "1e-73";
        CHECK(near(solution.state[0], n("1", context), bound, context));
        CHECK(near(solution.state[1], n("1", context), bound, context));
        const auto x = take(round_result(solution.state[0], precision + 30, context));
        const auto y = take(round_result(solution.state[1], precision + 30, context));
        const auto a = take(subtract(y, take(multiply(x, x, context)), context));
        const auto b = take(subtract(x, n("1", context), context));
        const auto gx = take(add(take(multiply(take(multiply(n("-400", context), x, context)), a, context)),
                                 take(multiply(n("2", context), b, context)), context));
        const auto gy = take(multiply(n("200", context), a, context));
        CHECK(near(gx, n("0", context), bound, context));
        CHECK(near(gy, n("0", context), bound, context));
        const auto value = take(add(take(multiply(n("100", context), take(multiply(a, a, context)), context)),
                                   take(multiply(b, b, context)), context));
        CHECK(solution.objective && near(*solution.objective, value, precision == 15 ? "1e-18" : "1e-140", context));
    }
    return true;
}

bool default_limits() {
    Context context;
    for (const auto method : {Method::LBFGS, Method::GradientDescent}) {
        auto request = quadratic(method, context);
        optimization::Controls controls{n("0", context), n("0", context)};
        controls.lbfgs_memory = 7;
        request.controls = controls;
        const auto solution = take(optimization::solve(request, 30, context));
        CHECK(solution.stop == Stop::Converged && solution.iterations == 1);
        CHECK(equal(solution.state[0], n("0", context), context));
        CHECK(solution.objective && equal(*solution.objective, n("0", context), context));
        request.controls.maximum_iterations = 0;
        const auto iterations = optimization::solve(request, 30, context);
        CHECK(!iterations && iterations.error().code == ErrorCode::InvalidArgument);
        request.controls = controls;
        request.controls.maximum_trials = 0;
        const auto trials = optimization::solve(request, 30, context);
        CHECK(!trials && trials.error().code == ErrorCode::InvalidArgument);
    }
    auto request = root(Method::LevenbergMarquardt, context);
    optimization::Controls controls{n("1e-12", context), n("0", context)};
    controls.initial_damping = n("0.01", context);
    request.controls = controls;
    request.jacobian = vector_function("vector(2*x)", context);
    const auto solution = take(optimization::solve(request, 30, context));
    CHECK(solution.stop == Stop::Converged && solution.iterations > 0);
    CHECK(near(solution.state[0], n("1.41421356237309504880168872421", context), "1e-12", context));
    request.controls.maximum_iterations = 0;
    const auto iterations = optimization::solve(request, 30, context);
    CHECK(!iterations && iterations.error().code == ErrorCode::InvalidArgument);
    request.controls = controls;
    request.controls.maximum_trials = 0;
    const auto trials = optimization::solve(request, 30, context);
    CHECK(!trials && trials.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool final_states() {
    Context context(budget());
    for (const auto method : {Method::Newton, Method::Broyden, Method::LBFGS, Method::GradientDescent}) {
        const bool minimize = method == Method::LBFGS || method == Method::GradientDescent;
        auto request = minimize ? quadratic(method, context) : root(method, context);
        request.function = vector_function("vector(x)", context);
        if (method == Method::Newton) request.jacobian = vector_function("vector(1)", context);
        request.controls.maximum_iterations = 1;
        request.controls.absolute_tolerance = n("0", context);
        for (const char *initial : {"0", "1"}) {
            request.initial_state[0] = n(initial, context);
            const auto solution = take(optimization::solve(request, 30, context));
            CHECK(solution.stop == Stop::Converged && solution.iterations == (initial[0] == '0' ? 0u : 1u));
            CHECK(equal(solution.state[0], n("0", context), context));
            CHECK(solution.residual && equal(*solution.residual, n("0", context), context));
            if (minimize) CHECK(solution.objective && equal(*solution.objective, n("0", context), context));
        }
    }
    auto request = root(Method::Newton, context);
    request.jacobian = vector_function("vector(2*x)", context);
    request.controls.maximum_iterations = 1;
    auto limited = take(optimization::solve(request, 30, context));
    CHECK(limited.stop == Stop::IterationLimit && limited.iterations == 1);
    CHECK(equal(limited.state[0], n("1.5", context), context));
    CHECK(limited.residual && equal(*limited.residual, n("0.25", context), context));
    request.controls.absolute_tolerance = n("0", context);
    request.controls.relative_tolerance = n("0.25", context);
    CHECK(take(optimization::solve(request, 30, context)).stop == Stop::Converged);

    for (const bool converged : {false, true}) {
        request = root(Method::LevenbergMarquardt, context);
        request.function = vector_function("vector(x)", context);
        request.jacobian = vector_function("vector(1)", context);
        request.controls.maximum_iterations = 1;
        request.controls.initial_damping = n("1", context);
        request.controls.absolute_tolerance = n(converged ? "0.5" : "0", context);
        const auto solution = take(optimization::solve(request, 30, context));
        CHECK(solution.stop == (converged ? Stop::Converged : Stop::IterationLimit));
        CHECK(solution.iterations == 1 && equal(solution.state[0], n("0.5", context), context));
        CHECK(solution.residual && equal(*solution.residual, n("0.5", context), context));
        CHECK(solution.gradient_norm && equal(*solution.gradient_norm, n("0.5", context), context));
    }
    for (const char *initial : {"0", "0.5"}) {
        request = root(Method::LevenbergMarquardt, context);
        request.initial_state[0] = n(initial, context);
        request.function = vector_function("vector(x^2+1)", context);
        request.jacobian = vector_function("vector(2*x)", context);
        request.controls.maximum_iterations = 1;
        request.controls.initial_damping = n("1.5", context);
        const auto solution = take(optimization::solve(request, 30, context));
        CHECK(solution.stop == Stop::Converged && solution.iterations == (initial[1] ? 1u : 0u));
        CHECK(equal(solution.state[0], n("0", context), context));
        CHECK(solution.residual && equal(*solution.residual, n("1", context), context));
        CHECK(solution.gradient_norm && equal(*solution.gradient_norm, n("0", context), context));
    }
    for (const auto method : {Method::LBFGS, Method::GradientDescent}) {
        auto minimum = quadratic(method, context);
        minimum.controls.maximum_trials = 1;
        const auto rejected = take(optimization::solve(minimum, 30, context));
        CHECK(rejected.stop == Stop::LineSearchFailed && rejected.iterations == 0);
        CHECK(equal(rejected.state[0], n("1", context), context));
        CHECK(rejected.objective && equal(*rejected.objective, n("1", context), context));
        CHECK(rejected.residual && equal(*rejected.residual, n("2", context), context));
        CHECK(rejected.objective_evaluations == 2);
        minimum.objective = scalar("x^2/4", context);
        minimum.gradient = vector_function("vector(x/2)", context);
        minimum.controls.maximum_iterations = 1;
        const auto final = take(optimization::solve(minimum, 30, context));
        CHECK(final.stop == Stop::IterationLimit && final.iterations == 1);
        CHECK(equal(final.state[0], n("0.5", context), context));
        CHECK(final.residual && equal(*final.residual, n("0.25", context), context));
        CHECK(final.objective && equal(*final.objective, n("0.0625", context), context));
        minimum.controls.relative_tolerance = n("0.5", context);
        CHECK(take(optimization::solve(minimum, 30, context)).stop == Stop::Converged);
    }
    request = root(Method::LevenbergMarquardt, context);
    request.function = vector_function("vector(x)", context);
    request.jacobian = vector_function("vector(-1)", context);
    request.controls.initial_damping = n("1", context);
    request.controls.maximum_trials = 1;
    const auto rejected_lm = take(optimization::solve(request, 30, context));
    CHECK(rejected_lm.stop == Stop::LineSearchFailed && rejected_lm.iterations == 0);
    CHECK(equal(rejected_lm.state[0], n("1", context), context));
    CHECK(rejected_lm.residual && equal(*rejected_lm.residual, n("1", context), context));
    CHECK(rejected_lm.gradient_norm && equal(*rejected_lm.gradient_norm, n("1", context), context));
    request.initial_state[0] = n("0.5", context);
    request.function = vector_function("vector(x^2+1)", context);
    request.jacobian = vector_function("vector(2*x)", context);
    request.controls.initial_damping = n("3.5", context);
    request.controls.maximum_iterations = 1;
    request.controls.absolute_tolerance = n("0", context);
    request.controls.relative_tolerance = n("0.5", context);
    const auto relative_lm = take(optimization::solve(request, 30, context));
    CHECK(relative_lm.stop == Stop::Converged && relative_lm.iterations == 1);
    CHECK(near(relative_lm.state[0], take(divide(n("2", context), n("9", context), context)), "1e-28", context));
    CHECK(relative_lm.residual && take(numeric_compare(*relative_lm.residual, n("0.625", context), context)) > 0);
    CHECK(relative_lm.gradient_norm && take(numeric_compare(*relative_lm.gradient_norm, n("0.625", context), context)) <= 0);
    request = root(Method::Newton, context);
    request.function = vector_function("vector(1)", context);
    request.jacobian = vector_function("vector(0)", context);
    const auto singular = take(optimization::solve(request, 30, context));
    CHECK(singular.stop == Stop::SingularJacobian && singular.iterations == 0);
    CHECK(singular.residual && equal(*singular.residual, n("1", context), context));
    request.initial_state[0] = n("1e8", context);
    request.jacobian = vector_function("vector(1)", context);
    const auto roundoff = take(optimization::solve(request, 2, context));
    CHECK(roundoff.stop == Stop::RoundoffLimit && equal(roundoff.state[0], request.initial_state[0], context));
    return true;
}

bool rectangular_fits() {
    Context context(budget());
    const auto zero = n("0", context), one = n("1", context), two = n("2", context);
    for (const bool supplied : {false, true}) {
        auto request = root(Method::LevenbergMarquardt, context);
        request.controls.absolute_tolerance = n("1e-24", context);
        request.initial_state = {zero, zero};
        request.function = vector_function("vector(x-1,x+y-2,x+2*y-4)", context);
        if (supplied) request.jacobian = vector_function("vector(1,0,1,1,1,2)", context);
        const auto fit = take(optimization::solve(request, 60, context));
        CHECK(fit.stop == Stop::Converged && fit.residual_count == 3 && fit.step_rank == 2);
        CHECK(near(fit.state[0], take(divide(n("5", context), n("6", context), context)), "1e-23", context));
        CHECK(near(fit.state[1], n("1.5", context), "1e-23", context));
        CHECK(fit.objective && near(*fit.objective, take(divide(one, n("12", context), context)), "1e-23", context));
        CHECK(fit.gradient_norm && near(*fit.gradient_norm, zero, "1e-23", context));

        // Both the wide and inconsistent rank-one models have minimum-norm
        // solution (1,2); a pivot-only solve can return a different minimizer.
        for (const bool wide : {false, true}) {
            request.function = vector_function(wide ? "vector(x+2*y-5)" : "vector(x+2*y-3,x+2*y-7)", context);
            if (supplied) request.jacobian = vector_function(wide ? "vector(1,2)" : "vector(1,2,1,2)", context);
            const auto deficient = take(optimization::solve(request, 60, context));
            CHECK(deficient.stop == Stop::Converged && deficient.step_rank == 1);
            CHECK(near(deficient.state[0], one, "1e-23", context));
            CHECK(near(deficient.state[1], two, "1e-23", context));
            CHECK(deficient.objective && near(*deficient.objective, n(wide ? "0" : "4", context), "1e-23", context));
        }
        request.initial_state = {one, zero};
        request.function = vector_function("vector(x+y-3,x-y-1)", context);
        if (supplied) request.jacobian = vector_function("vector(1,1,1,-1)", context);
        request.controls.lower_bounds = {zero, zero};
        request.controls.upper_bounds = {one, two};
        const auto bounded = take(optimization::solve(request, 60, context));
        CHECK(bounded.stop == Stop::Converged && bounded.step_rank == 1);
        CHECK(equal(bounded.state[0], one, context) && near(bounded.state[1], one, "1e-23", context));
        CHECK(bounded.objective && near(*bounded.objective, one, "1e-23", context));
        CHECK(bounded.gradient_norm && near(*bounded.gradient_norm, zero, "1e-23", context));
    }
    auto request = root(Method::LevenbergMarquardt, context);
    request.initial_state = {zero, zero};
    request.controls.absolute_tolerance = n("1e-38", context);
    request.function = vector_function("vector(x+y-3,x+y-3+1e-26*(y-1))", context);
    request.jacobian = vector_function("vector(1,1,1,1+1e-26)", context);
    const auto ill = take(optimization::solve(request, 45, context));
    CHECK(ill.stop == Stop::Converged && ill.step_rank == 2);
    CHECK(near(ill.state[0], two, "1e-15", context) && near(ill.state[1], one, "1e-15", context));
    request.function = vector_function("vector(1e-40*x-2,1e40*y-3)", context);
    request.jacobian = vector_function("vector(1e-40,0,0,1e40)", context);
    const auto scaled = take(optimization::solve(request, 60, context));
    CHECK(scaled.stop == Stop::Converged && scaled.step_rank == 2);
    CHECK(near(scaled.state[0], n("2e40", context), "1e-12", context));
    CHECK(near(scaled.state[1], n("3e-40", context), "1e-92", context));

    request.function = vector_function("vector(1e-40*x+1e40*y-3,1e-40*x+1e40*y-3+1e-26*(1e40*y-1))", context);
    request.jacobian = vector_function("vector(1e-40,1e40,1e-40,1e40+1e14)", context);
    const auto mixed = take(optimization::solve(request, 45, context));
    CHECK(mixed.stop == Stop::Converged && mixed.step_rank == 2);
    CHECK(near(mixed.state[0], n("2e40", context), "1e25", context));
    CHECK(near(mixed.state[1], n("1e-40", context), "1e-55", context));
    CHECK(mixed.residual && near(*mixed.residual, zero, "1e-38", context));
    return true;
}

bool least_squares_stops() {
    Context context(budget());
    auto request = root(Method::LevenbergMarquardt, context);
    const auto zero = n("0", context), one = n("1", context);
    std::size_t calls = 0;
    request.function = [&](const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        ++calls;
        return std::vector<Expression>{one, one};
    };
    request.jacobian = vector_function("vector(1,1)", context);
    request.controls.lower_bounds = {n("2", context)};
    const auto infeasible = optimization::solve(request, 30, context);
    CHECK(!infeasible && infeasible.error().code == ErrorCode::InvalidArgument && !calls);
    request.controls.lower_bounds.clear();
    request.initial_state = {n("1e50", context)};
    const auto stalled = take(optimization::solve(request, 30, context));
    CHECK(stalled.stop == Stop::RoundoffLimit && !stalled.iterations && stalled.function_evaluations == calls);
    CHECK(stalled.gradient_norm && equal(*stalled.gradient_norm, n("2", context), context));
    request.initial_state = {zero};
    request.controls.maximum_trials = 100;
    calls = 0;
    const auto flat = take(optimization::solve(request, 24, context));
    CHECK(flat.stop == Stop::Stagnation && !flat.iterations && flat.rejected_trials > 0);
    CHECK(flat.function_evaluations == calls && calls == flat.rejected_trials + 1);
    CHECK(flat.objective && equal(*flat.objective, one, context));
    request.jacobian = vector_function("vector(1)", context);
    const auto bad_matrix = optimization::solve(request, 30, context);
    CHECK(!bad_matrix && bad_matrix.error().reason == FailureReason::DimensionMismatch);
    request.jacobian = {};
    calls = 0;
    request.function = [&](const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        return std::vector<Expression>(++calls, one);
    };
    const auto changed = optimization::solve(request, 30, context);
    CHECK(!changed && changed.error().reason == FailureReason::DimensionMismatch && calls == 2);
    return true;
}

bool finite_scales() {
    for (const auto precision : {15, 100}) for (const char *scale : {"1e1000", "1e-1000"}) {
        Context context(budget());
        const auto target = n(scale, context);
        for (const auto method : {Method::Newton, Method::Broyden}) {
            auto request = root(method, context);
            request.initial_state[0] = take(multiply(n("2", context), target, context));
            request.controls.absolute_tolerance = n("0", context);
            request.function = [target](const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
                return std::vector<Expression>{take(subtract(state[0], target, owner))};
            };
            if (method == Method::Newton) request.jacobian = vector_function("vector(1)", context);
            const auto solution = take(optimization::solve(request, precision, context));
            CHECK(solution.stop == Stop::Converged && solution.iterations == 1);
            CHECK(equal(solution.state[0], target, context));
            CHECK(solution.residual && equal(*solution.residual, n("0", context), context));
            CHECK(equal(request.initial_state[0], take(multiply(n("2", context), target, context)), context));
        }
    }
    return true;
}

bool invalid_controls() {
    Context context(budget());
    std::size_t calls = 0;
    const optimization::VectorCallback function = [&](const std::vector<Expression> &state, Context &) -> Outcome<std::vector<Expression>> {
        ++calls;
        return state;
    };
    for (const auto method : {Method::Newton, Method::Broyden, Method::LBFGS,
                             Method::LevenbergMarquardt, Method::GradientDescent}) {
        const bool minimize = method == Method::LBFGS || method == Method::GradientDescent;
        auto request = minimize ? quadratic(method, context) : root(method, context);
        request.function = function;
        request.gradient = function;
        const auto valid = request;
        for (int invalid = 0; invalid < 6; ++invalid) {
            request = valid;
            if (invalid == 0) request.initial_state.clear();
            if (invalid == 1) request.controls.maximum_iterations = 0;
            if (invalid == 2) request.controls.absolute_tolerance = n("-1", context);
            if (invalid == 3) request.controls.relative_tolerance = n("-1", context);
            if (invalid == 4) request.controls.relative_tolerance = n("1", context);
            if (invalid == 5) {
                if (minimize) request.gradient = {};
                else request.function = {};
            }
            const auto result = optimization::solve(request, 30, context);
            CHECK(!result && result.error().code == ErrorCode::InvalidArgument && calls == 0);
        }
        if (minimize || method == Method::LevenbergMarquardt) {
            request = valid;
            request.controls.maximum_trials = 0;
            const auto result = optimization::solve(request, 30, context);
            CHECK(!result && result.error().code == ErrorCode::InvalidArgument && calls == 0);
        }
        request = valid;
        if (method == Method::LBFGS) request.controls.lbfgs_memory = 0;
        else if (method == Method::LevenbergMarquardt) request.controls.initial_damping.reset();
        else continue;
        const auto result = optimization::solve(request, 30, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument && calls == 0);
    }
    return true;
}

bool payload_and_lifetimes() {
    std::optional<optimization::Solution> retained;
    std::vector<Expression> frame;
    std::optional<Expression> payload;
    {
        Context context(budget());
        payload = take(import_binary64(0.1, context));
        auto request = root(Method::Newton, context);
        request.initial_state[0] = *payload;
        request.function = [&frame](const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
            frame = state;
            return std::vector<Expression>{n("0", owner)};
        };
        retained = take(optimization::solve(request, 3, context));
        CHECK(retained->stop == Stop::Converged && retained->iterations == 0);
        CHECK(retained->function_evaluations == 1 && retained->jacobian_evaluations == 0);
        CHECK(equal(request.initial_state[0], *payload, context));
        CHECK(request.initial_state[0].precision() == payload->precision());
    }
    Context later;
    CHECK(frame.size() == 1 && frame[0].precision() == 3 && retained->state[0].precision() == 3);
    CHECK(equal(frame[0], *payload, later) && equal(retained->state[0], *payload, later));
    CHECK(take(numeric_compare(frame[0], n("0.1", later), later)) > 0);
    CHECK(equal(take(add(frame[0], n("0", later), later)), n("0.1", later), later));
    CHECK(retained->residual && equal(*retained->residual, n("0", later), later));
    return true;
}

bool failures_and_recovery() {
    Context context(budget());
    const Failure original{ErrorCode::UnknownName, "original optimization callback failure", 37, 0x400};
    const optimization::VectorCallback failing = [original](const std::vector<Expression> &, Context &)
        -> Outcome<std::vector<Expression>> { return original; };
    const optimization::ScalarCallback failing_scalar = [original](const std::vector<Expression> &, Context &)
        -> Outcome<Expression> { return original; };
    for (int callback = 0; callback < 4; ++callback) {
        auto request = callback < 2 ? root(Method::Newton, context) : quadratic(Method::LBFGS, context);
        if (callback == 0) request.function = failing;
        if (callback == 1) request.jacobian = failing;
        if (callback == 2) request.gradient = failing;
        if (callback == 3) request.objective = failing_scalar;
        const auto result = optimization::solve(request, 30, context);
        CHECK(!result && result.error().code == original.code && result.error().message == original.message);
        CHECK(result.error().offset == original.offset && result.error().numeric_status == original.numeric_status);
    }
    for (const auto method : {Method::LBFGS, Method::GradientDescent, Method::LevenbergMarquardt}) {
        auto request = method == Method::LevenbergMarquardt ? root(method, context) : quadratic(method, context);
        std::size_t calls = 0;
        if (method == Method::LevenbergMarquardt) {
            request.jacobian = vector_function("vector(2*x)", context);
            const auto good = request.function;
            request.function = [&, good](const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
                if (++calls == 2) return original;
                return good(state, owner);
            };
        } else {
            const auto good = request.objective;
            request.objective = [&, good](const std::vector<Expression> &state, Context &owner) -> Outcome<Expression> {
                if (++calls == 2) return original;
                return good(state, owner);
            };
        }
        const auto failed_trial = optimization::solve(request, 30, context);
        CHECK(!failed_trial && failed_trial.error().code == original.code && failed_trial.error().offset == 37);
        CHECK(calls == 2);
    }
    for (int callback = 0; callback < 3; ++callback) {
        auto request = callback == 2 ? quadratic(Method::GradientDescent, context) : root(Method::Newton, context);
        const optimization::VectorCallback empty = [](const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
            return std::vector<Expression>{};
        };
        if (callback == 0) request.function = empty;
        if (callback == 1) request.jacobian = empty;
        if (callback == 2) request.gradient = empty;
        const auto result = optimization::solve(request, 30, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    for (int kind = 0; kind < 4; ++kind) {
        auto request = root(Method::Newton, context);
        request.function = [=](const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
            if (kind == 0) throw original;
            if (kind == 1) throw std::bad_alloc{};
            if (kind == 2) throw std::length_error("callback storage");
            throw std::runtime_error("callback exception");
        };
        const auto result = optimization::solve(request, 30, context);
        const ErrorCode expected[] = {original.code, ErrorCode::AllocationFailure, ErrorCode::ResourceLimit, ErrorCode::InternalInvariant};
        CHECK(!result && result.error().code == expected[kind]);
        if (!kind) CHECK(result.error().message == original.message && result.error().offset == 37);
    }
    auto request = root(Method::Newton, context);
    for (const char *text : {"vector(unresolved)", "vector(complex(0,1))"}) {
        request.function = vector_function(text, context);
        const auto result = optimization::solve(request, 30, context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    request = quadratic(Method::LBFGS, context);
    request.objective = [](const std::vector<Expression> &, Context &) -> Outcome<Expression> {
        throw std::runtime_error("objective exception");
    };
    auto result = optimization::solve(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::InternalInvariant);
    request.objective = scalar("vector(1)", context);
    result = optimization::solve(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    request = root(Method::Newton, context);
    for (const auto precision : {0, -1}) {
        result = optimization::solve(request, precision, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    for (auto bad : {take(symbol("unresolved", context)), take(complex(n("0", context), n("1", context), context)),
                     take(infinity(InfinitySign::Positive, context))}) {
        request.initial_state[0] = bad;
        result = optimization::solve(request, 30, context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    request = root(Method::Newton, context);
    request.controls.relative_tolerance = n("1", context);
    std::size_t calls = 0;
    const auto good = request.function;
    request.function = [&](const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
        ++calls;
        return good(state, owner);
    };
    result = optimization::solve(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument && calls == 0);
    request.controls.relative_tolerance = n("0", context);
    const auto recovered = take(optimization::solve(request, 30, context));
    CHECK(recovered.stop == Stop::Converged && calls > 0);
    CHECK(near(take(multiply(recovered.state[0], recovered.state[0], context)), n("2", context), "1e-11", context));
    // Method selection determines which callbacks and controls are evaluated.
    request.gradient = failing;
    request.objective = failing_scalar;
    request.controls.initial_damping = take(symbol("unused", context));
    request.controls.maximum_trials = 0;
    request.controls.lbfgs_memory = 0;
    CHECK(take(optimization::solve(request, 30, context)).stop == Stop::Converged);
    Context cancelled;
    cancelled.cancel();
    result = optimization::solve(request, 30, cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    request.function = [](const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
        owner.cancel();
        return state;
    };
    Context during;
    result = optimization::solve(request, 30, during);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    request.function = good;
    for (const bool nodes : {false, true}) {
        Budget limits;
        if (nodes) limits.max_output_nodes = 1;
        else limits.max_steps = 1;
        Context exhausted(limits);
        result = optimization::solve(request, 30, exhausted);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    Context fresh(budget());
    CHECK(take(optimization::solve(request, 30, fresh)).stop == Stop::Converged);
    return true;
}

bool simplex() {
    Context context(budget());
    const auto z = n("0", context), p = n("1", context), m = n("-1", context);
    const auto half = n("0.5", context);
    // Beale's cycling example has degenerate zero-length pivots.
    const auto cycle = take(optimization::maximize_linear(
        {n("10", context), n("-57", context), n("-9", context), n("-24", context)},
        {half, n("-5.5", context), n("-2.5", context), n("9", context),
         half, n("-1.5", context), n("-0.5", context), p,
         p, z, z, z, m, z, z, z, z, m, z, z, z, z, m, z, z, z, z, m},
        {z, z, p, z, z, z, z}, NumberDomain::Reals, context));
    CHECK(cycle && equal(cycle->value, p, context));

    // An unbounded feasible set can still have a finite optimum.
    const auto negative = take(optimization::maximize_linear(
        {p, z}, {n("3", context), z, n("3", context), z}, {m, m}, NumberDomain::Reals, context));
    CHECK(negative && equal(negative->value, take(divide(m, n("3", context), context)), context));
    CHECK(equal(negative->point[0], negative->value, context));
    CHECK(!take(optimization::maximize_linear({p}, {p, m}, {m, z}, NumberDomain::Reals, context)));
    const auto free = take(optimization::maximize_linear({m}, {}, {}, NumberDomain::Reals, context));
    CHECK(free && !free->value.number_properties()->finite && !free->value.number_properties()->signbit);

    auto wrong = optimization::maximize_linear({p, m}, {p}, {p}, NumberDomain::Reals, context);
    CHECK(!wrong && wrong.error().reason == FailureReason::DimensionMismatch);
    auto approx = optimization::maximize_linear({take(approximate(p, 10, context))}, {p}, {p},
                                                 NumberDomain::Reals, context);
    CHECK(!approx && approx.error().code == ErrorCode::InvalidArgument);
    Budget limited;
    limited.max_steps = 1;
    Context exhausted(limited);
    auto interrupted = optimization::maximize_linear({p}, {p}, {p}, NumberDomain::Reals, exhausted);
    CHECK(!interrupted && interrupted.error().code == ErrorCode::ResourceLimit);
    return true;
}

bool branch_and_bound() {
    Context context(budget());
    const auto z = n("0", context), p = n("1", context), m = n("-1", context);
    const std::vector<Expression> c{p, p, p}, a{p, p, z, p, z, p, z, p, p}, b{p, p, p};
    const auto lp = take(optimization::maximize_linear(c, a, b, NumberDomain::Reals, context));
    CHECK(lp && equal(lp->value, n("1.5", context), context));
    const auto ilp = take(optimization::maximize_linear(c, a, b, NumberDomain::Integers, context));
    CHECK(ilp && equal(ilp->value, p, context));
    const auto &x = ilp->point;
    for (const auto &v : x) CHECK(v.number_properties()->integer);
    for (std::size_t i = 0; i < 3; ++i)
        CHECK(take(numeric_compare(take(add(x[i], x[(i + 1) % 3], context)), p, context)) <= 0);
    CHECK(equal(take(add(x[0], take(add(x[1], x[2], context)), context)), p, context));

    // The LP has an improving ray in z, but x=y=1/2 is not integral.
    const std::vector<Expression> fixed{p, p, z, m, m, z, p, m, z, m, p, z};
    CHECK(!take(optimization::maximize_linear({z, z, p}, fixed, {p, m, z, z}, NumberDomain::Integers, context)));
    const auto ray = take(optimization::maximize_linear({z, z, p}, fixed, {p, m, p, p},
                                                       NumberDomain::Integers, context));
    CHECK(ray && !ray->value.number_properties()->finite);
    CHECK(equal(take(add(ray->point[0], ray->point[1], context)), p, context));
    const auto negative = take(optimization::maximize_linear(
        {p}, {n("0.5", context)}, {n("-0.75", context)}, NumberDomain::Integers, context));
    CHECK(negative && equal(negative->value, n("-2", context), context));
    return true;
}

bool linear_maxima() {
    Context context(budget());
    const auto zero = n("0", context), one = n("1", context), minus = n("-1", context);
    std::vector<optimization::HalfPlane> rows{{minus, zero, zero}, {zero, minus, zero},
        {one, one, n("2.5", context)}, {one, zero, n("2", context)}};
    const auto real = take(optimization::maximize_linear({one, one}, rows, NumberDomain::Reals, context));
    CHECK(real && real->points.size() == 2 && equal(real->value, n("2.5", context), context));
    const auto integral = take(optimization::maximize_linear({one, one}, rows, NumberDomain::Integers, context));
    CHECK(integral && integral->points.size() == 3 && equal(integral->value, n("2", context), context));
    for (const auto &point : integral->points)
        CHECK(equal(take(add(point[0], point[1], context)), integral->value, context));
    rows.push_back({minus, zero, n("-1.5", context)});
    const auto flat = take(optimization::maximize_linear({one, zero}, rows, NumberDomain::Integers, context));
    CHECK(flat && flat->points.size() == 1 && equal(flat->points.front()[1], zero, context));
    rows.push_back({one, zero, n("1.75", context)});
    CHECK(!take(optimization::maximize_linear({one, zero}, rows, NumberDomain::Integers, context)));
    const auto open = optimization::maximize_linear({minus, minus}, {{minus, zero, zero}, {zero, minus, zero}},
        NumberDomain::Reals, context);
    CHECK(!open && open.error().code == ErrorCode::Domain);

    // A wide box must not force a scan of every coordinate to find the maximum.
    const auto huge = n("1e30", context);
    rows = {{one, zero, huge}, {zero, one, huge}, {minus, zero, zero}, {zero, minus, zero}};
    const auto corner = take(optimization::maximize_linear({one, one}, rows, NumberDomain::Integers, context));
    CHECK(corner && corner->points.size() == 1 && equal(corner->value, n("2e30", context), context));
    rows.push_back({n("2", context), n("3", context), n("6", context)});
    const auto line = take(optimization::maximize_linear(
        {one, n("1.5", context)}, rows, NumberDomain::Integers, context));
    CHECK(line && line->points.size() == 2 && equal(line->value, n("3", context), context));

    // A horizontal segment with redundant bounds has two vertices but three lattice points.
    rows = {{one, zero, one}, {minus, zero, one}, {zero, one, minus}, {zero, minus, one},
            {zero, one, minus}};
    for (const auto domain : {NumberDomain::Reals, NumberDomain::Integers}) {
        const auto segment = take(optimization::maximize_linear({zero, minus}, rows, domain, context));
        CHECK(segment && equal(segment->value, one, context));
        CHECK(segment->points.size() == (domain == NumberDomain::Reals ? 2 : 3));
        bool left = false, right = false, middle = false;
        for (const auto &point : segment->points) {
            CHECK(equal(point[1], minus, context));
            left |= equal(point[0], minus, context);
            right |= equal(point[0], one, context);
            middle |= equal(point[0], zero, context);
        }
        CHECK(left && right && middle == (domain == NumberDomain::Integers));
    }
    return true;
}

bool callback_failure_status() {
    const auto rounded = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
    const Failure original{ErrorCode::UnknownName, "retained optimization callback flags", 37,
        LMMC_DECIMAL_DIVISION_BY_ZERO, FailureReason::DimensionMismatch};
    for (const bool history : {false, true}) {
        NumericalPolicy policy;
        policy.emin = -2;
        Context context(budget(), policy);
        const auto zero = n("0", context), one = n("1", context), three = n("3", context);
        if (history) {
            take(approximate(n("1e-3", context), 15, context));
            take(approximate(take(divide(one, three, context)), 15, context));
            CHECK(context.numeric_status() == (rounded | LMMC_DECIMAL_SUBNORMAL));
        }
        std::size_t calls = 0;
        optimization::Problem request{{one}, Method::Newton,
            {zero, zero, 5, 0, 0, std::nullopt},
            [&](const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
                if (++calls == 2) return original;
                return std::vector<Expression>{one};
            },
            [three](const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
                return std::vector<Expression>{three};
            }, {}, {}};
        const auto result = optimization::solve(request, 15, context);
        CHECK(!result && calls == 2);
        CHECK(result.error().code == original.code && result.error().message == original.message);
        CHECK(result.error().offset == original.offset && result.error().reason == original.reason);
        CHECK(result.error().numeric_status == (original.numeric_status | rounded));
        CHECK(context.numeric_status() == (rounded | (history ? LMMC_DECIMAL_SUBNORMAL : 0)));
    }
    return true;
}

} // namespace

int main() {
    try {
        return roots() && coupled_systems() && minimizers() && rosenbrock() && default_limits() && final_states() &&
            rectangular_fits() && least_squares_stops() && finite_scales() && invalid_controls() &&
            payload_and_lifetimes() && failures_and_recovery() &&
            simplex() && branch_and_bound() && linear_maxima() && callback_failure_status() ? 0 : 1;
    } catch (const Failure &error) {
        std::fprintf(stderr, "unexpected failure: %s\n", error.message);
        return 1;
    }
}
