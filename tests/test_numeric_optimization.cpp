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
                CHECK(!solution.objective && solution.objective_evaluations == 0 && solution.gradient_evaluations == 0);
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
            finite_scales() && invalid_controls() && payload_and_lifetimes() && failures_and_recovery() &&
            callback_failure_status() ? 0 : 1;
    } catch (const Failure &error) {
        std::fprintf(stderr, "unexpected failure: %s\n", error.message);
        return 1;
    }
}
