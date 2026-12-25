#include <lmcas/numeric_ode.hpp>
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
using ode::Method;
using ode::Stop;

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

ode::IVP exponential(Method method, Context &context) {
    auto zero = n("0", context), one = n("1", context), step = n("0.01", context);
    return {zero, {one}, {zero, n("0.25", context), n("0.5", context), n("0.75", context), one},
        method, {step, zero, n("1e-12", context), zero, 100000, 12, step, std::nullopt},
        [](const Expression &, const std::vector<Expression> &state, Context &) -> Outcome<std::vector<Expression>> {
            return state;
        }, {}, {}};
}

bool equal(const Expression &actual, const Expression &expected, Context &context) {
    return take(numeric_compare(actual, expected, context)) == 0;
}

bool near(const Expression &actual, const Expression &expected, const char *bound, Context &context) {
    const auto error = take(apply(Function::Abs, take(subtract(actual, expected, context)), context));
    return take(numeric_compare(error, n(bound, context), context)) < 0;
}

bool seven_methods() {
    const Method methods[] = {Method::Euler, Method::RK4, Method::CashKarp, Method::ImplicitEuler,
        Method::Trapezoidal, Method::SDIRK4, Method::GRK4T};
    const char *bounds[] = {"0.014", "3e-10", "1e-11", "0.03", "0.001", "1e-7", "1e-7"};
    const char *references[] = {"1", "1.284025416687741484073420568062436458336280865281463089217507",
        "1.648721270700128146848650787814163571653776100710148011575079",
        "2.117000016612674668545369819837095610134491584702403421779134",
        "2.718281828459045235360287471352662497757247093699959574966968"};
    for (const auto precision : {15, 50}) for (std::size_t m = 0; m < 7; ++m) {
        NumericalPolicy policy;
        policy.precision = 3;
        Context context(budget(), policy);
        auto request = exponential(methods[m], context);
        const auto solution = take(ode::solve_ivp(request, precision, context));
        CHECK(solution.stop == Stop::Complete && solution.samples.size() == 5);
        CHECK(solution.accepted_steps >= 100 && solution.rhs_evaluations > 0);
        for (std::size_t i = 0; i < solution.samples.size(); ++i) {
            const auto &sample = solution.samples[i];
            CHECK(sample.state.size() == 1);
            CHECK(equal(sample.time, request.times[i], context));
            CHECK(near(sample.state[0], n(references[i], context), bounds[m], context));
            CHECK(sample.time.precision() == precision && sample.state[0].precision() == precision);
        }
        CHECK(equal(solution.last.time, request.times.back(), context));
        CHECK(equal(solution.last.state[0], solution.samples.back().state[0], context));
        CHECK(equal(request.initial_state[0], n("1", context), context));
        CHECK(request.initial_state[0].precision() == 0);
    }
    return true;
}

bool rational_and_symbolic_callbacks() {
    Context context(budget());
    auto request = exponential(Method::CashKarp, context);
    request.initial_state[0] = n("3", context);
    const auto variable = take(symbol("y", context));
    const auto formula = take(negate(take(divide(take(multiply(variable, variable, context)), n("3", context), context)), context));
    std::optional<ode::Sample> retained;
    bool precision_matches = true;
    request.rhs = [&](const Expression &time, const std::vector<Expression> &state, Context &owner)
        -> Outcome<std::vector<Expression>> {
        precision_matches = precision_matches && time.precision() == 40 && state[0].precision() == 40;
        if (!retained) retained = ode::Sample{time, state};
        auto replacement = rule(variable, state[0], owner);
        if (!replacement) return replacement.error();
        auto result = substitute(formula, replacement.value(), owner);
        if (!result) return result.error();
        return std::vector<Expression>{std::move(result).value()};
    };
    const auto solution = take(ode::solve_ivp(request, 40, context));
    CHECK(solution.stop == Stop::Complete && precision_matches && retained);
    for (const auto &sample : solution.samples) {
        const auto reference = take(divide(n("3", context), take(add(n("1", context), sample.time, context)), context));
        CHECK(near(sample.state[0], reference, "1e-10", context));
    }
    CHECK(equal(retained->time, n("0", context), context));
    CHECK(equal(retained->state[0], n("3", context), context));
    CHECK(equal(take(multiply(retained->state[0], n("2", context), context)), n("6", context), context));

    auto constant = exponential(Method::RK4, context);
    const auto third = take(divide(n("1", context), n("3", context), context));
    constant.initial_state[0] = take(divide(n("1", context), n("7", context), context));
    constant.rhs = [third](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        return std::vector<Expression>{third};
    };
    const auto rational = take(ode::solve_ivp(constant, 40, context));
    CHECK(rational.stop == Stop::Complete);
    for (const auto &sample : rational.samples) {
        const auto reference = take(add(constant.initial_state[0], take(multiply(third, sample.time, context)), context));
        CHECK(near(sample.state[0], reference, "1e-36", context));
    }
    return true;
}

bool supplied_derivatives() {
    Context context(budget());
    auto request = exponential(Method::Trapezoidal, context);
    const auto zero = n("0", context), one = n("1", context), minus_one = n("-1", context);
    request.initial_state = {zero, one};
    request.times = {n("0.1", context)};
    request.rhs = [](const Expression &, const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
        auto negative = negate(state[0], owner);
        if (!negative) return negative.error();
        return std::vector<Expression>{state[1], std::move(negative).value()};
    };
    request.jacobian = [zero, one, minus_one](const Expression &, const std::vector<Expression> &, Context &)
        -> Outcome<std::vector<Expression>> { return std::vector<Expression>{zero, one, minus_one, zero}; };
    const auto oscillator = take(ode::solve_ivp(request, 35, context));
    CHECK(oscillator.stop == Stop::Complete && oscillator.jacobian_evaluations > 0);
    CHECK(near(oscillator.last.state[0], n("0.09983341664682815230681419841062202699", context), "1e-6", context));
    CHECK(near(oscillator.last.state[1], n("0.9950041652780257660955619878038702948", context), "1e-6", context));

    request = exponential(Method::GRK4T, context);
    const auto two = n("2", context);
    request.rhs = [two](const Expression &time, const std::vector<Expression> &, Context &owner) -> Outcome<std::vector<Expression>> {
        auto result = multiply(two, time, owner);
        if (!result) return result.error();
        return std::vector<Expression>{std::move(result).value()};
    };
    request.jacobian = [zero](const Expression &, const std::vector<Expression> &, Context &)
        -> Outcome<std::vector<Expression>> { return std::vector<Expression>{zero}; };
    request.time_derivative = [two](const Expression &, const std::vector<Expression> &, Context &)
        -> Outcome<std::vector<Expression>> { return std::vector<Expression>{two}; };
    const auto polynomial = take(ode::solve_ivp(request, 35, context));
    CHECK(polynomial.stop == Stop::Complete && polynomial.time_derivative_evaluations > 0);
    for (const auto &sample : polynomial.samples) {
        const auto reference = take(add(one, take(multiply(sample.time, sample.time, context)), context));
        CHECK(near(sample.state[0], reference, "1e-25", context));
    }
    return true;
}

bool payload_and_grids() {
    Context context(budget());
    auto request = exponential(Method::Euler, context);
    const auto payload = take(import_binary64(0.1, context));
    request.initial_time = payload;
    request.initial_state[0] = payload;
    request.times = {payload, payload};
    const auto solution = take(ode::solve_ivp(request, 3, context));
    CHECK(solution.stop == Stop::Complete && solution.samples.size() == 2 && solution.rhs_evaluations == 0);
    for (const auto &sample : solution.samples) {
        CHECK(equal(sample.time, payload, context) && equal(sample.state[0], payload, context));
        CHECK(sample.time.precision() == 3 && sample.state[0].precision() == 3);
        CHECK(take(numeric_compare(sample.state[0], n("0.1", context), context)) > 0);
    }
    CHECK(equal(solution.last.state[0], payload, context));
    CHECK(equal(take(add(solution.last.state[0], n("0", context), context)), n("0.1", context), context));
    request.initial_state[0] = n("1.23456789", context);
    request.times.clear();
    const auto empty = take(ode::solve_ivp(request, 3, context));
    CHECK(empty.stop == Stop::Complete && empty.samples.empty());
    CHECK(equal(empty.last.state[0], request.initial_state[0], context) && empty.last.state[0].precision() == 3);
    request.initial_state[0] = take(apply(Function::Sqrt, n("2", context), context));
    const auto closed = take(ode::solve_ivp(request, 30, context));
    CHECK(closed.stop == Stop::Complete && closed.last.state[0].precision() == 30);
    CHECK(near(closed.last.state[0], n("1.41421356237309504880168872421", context), "1e-28", context));

    request = exponential(Method::RK4, context);
    request.initial_time = n("1", context);
    request.initial_state[0] = n("2", context);
    request.times = {n("1", context), n("0.5", context), n("0.5", context), n("0", context)};
    const auto one = n("1", context);
    request.rhs = [one](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        return std::vector<Expression>{one};
    };
    const auto backward = take(ode::solve_ivp(request, 30, context));
    CHECK(backward.stop == Stop::Complete && backward.samples.size() == 4);
    for (const auto &sample : backward.samples)
        CHECK(near(sample.state[0], take(add(one, sample.time, context)), "1e-26", context));
    return true;
}

bool time_resolution() {
    Context context(budget());
    const auto zero = n("0", context), one = n("1", context), scale = n("1e25", context);
    const auto width = take(divide(one, scale, context));
    const auto end = take(add(one, width, context));
    const auto step = take(divide(width, n("10", context), context));
    ode::IVP request{one, {zero}, {one, end, end}, Method::RK4, {step, zero, zero, zero, 10},
        [scale](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
            return std::vector<Expression>{scale};
        }, {}, {}};
    for (const auto precision : {15, 30}) {
        const auto solution = take(ode::solve_ivp(request, precision, context));
        CHECK(solution.stop == Stop::Complete && solution.accepted_steps == 10 && solution.rhs_evaluations == 40);
        CHECK(solution.samples.size() == 3 && equal(solution.samples[0].state[0], zero, context));
        CHECK(equal(solution.last.time, end, context) && solution.last.time.precision() == precision);
        CHECK(equal(solution.last.state[0], one, context));
    }
    request.initial_time = end;
    request.times = {one};
    const auto backward = take(ode::solve_ivp(request, 15, context));
    CHECK(backward.stop == Stop::Complete && backward.accepted_steps == 10);
    CHECK(equal(backward.last.state[0], n("-1", context), context));
    request.times = {one, end};
    const auto reversed = ode::solve_ivp(request, 15, context);
    CHECK(!reversed && reversed.error().code == ErrorCode::InvalidArgument);

    const auto origin = n("1e14", context);
    request.initial_time = origin;
    request.times = {take(add(origin, n("10", context), context))};
    request.controls.initial_step = n("0.7", context);
    request.controls.maximum_steps = 15;
    request.rhs = [origin](const Expression &time, const std::vector<Expression> &, Context &owner)
        -> Outcome<std::vector<Expression>> {
        return std::vector<Expression>{take(subtract(time, origin, owner))};
    };
    const auto shifted = take(ode::solve_ivp(request, 15, context));
    CHECK(shifted.stop == Stop::Complete && shifted.accepted_steps == 15);
    CHECK(near(shifted.last.state[0], n("50", context), "1e-11", context));
    return true;
}

bool rational_steps() {
    Context context;
    const auto zero = n("0", context), one = n("1", context);
    const auto third = take(divide(one, n("3", context), context));
    ode::IVP request{zero, {zero}, {one}, Method::Euler, {third, zero, zero, zero, 3},
        [one](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
            return std::vector<Expression>{one};
        }, {}, {}};
    const auto delta = n("1e-50", context);
    for (const auto &step : {third, take(add(third, delta, context))}) {
        request.controls.initial_step = step;
        const auto solution = take(ode::solve_ivp(request, 15, context));
        CHECK(solution.stop == Stop::Complete && solution.accepted_steps == 3);
        CHECK(equal(solution.last.time, one, context) && near(solution.last.state[0], one, "1e-13", context));
    }
    request.controls.initial_step = take(subtract(third, delta, context));
    const auto short_step = take(ode::solve_ivp(request, 15, context));
    CHECK(short_step.stop == Stop::StepLimit && short_step.accepted_steps == 3 && short_step.samples.empty());
    CHECK(take(numeric_compare(short_step.last.time, one, context)) < 0);
    CHECK(near(short_step.last.time, take(subtract(one, n("3e-50", context), context)), "1e-51", context));

    const auto start = take(divide(one, n("7", context), context));
    const auto mid = take(add(start, one, context));
    request.initial_time = start;
    request.times = {mid, mid, take(add(mid, one, context))};
    request.controls.initial_step = one;
    request.controls.maximum_steps = 2;
    const auto shifted = take(ode::solve_ivp(request, 15, context));
    CHECK(shifted.stop == Stop::Complete && shifted.accepted_steps == 2 && shifted.samples.size() == 3);
    CHECK(equal(shifted.samples[1].state[0], one, context) && equal(shifted.last.state[0], n("2", context), context));
    return true;
}

bool component_updates() {
    Context context;
    const auto zero = n("0", context), one = n("1", context), large = n("1e8", context);
    for (const auto method : {Method::RK4, Method::CashKarp}) {
        auto offset = zero;
        ode::IVP request{zero, {large, zero}, {one}, method, {one, zero, n("0.001", context), zero, 1},
            [&](const Expression &time, const std::vector<Expression> &, Context &owner)
                -> Outcome<std::vector<Expression>> {
                auto square = take(multiply(time, time, owner));
                // 24t^2 - 8 integrates to zero and is exact at all stage times at six digits.
                auto slope = take(subtract(take(multiply(n("24", owner), square, owner)), n("8", owner), owner));
                return std::vector<Expression>{take(add(slope, offset, owner)), one};
            }, {}, {}};
        const auto turn = take(ode::solve_ivp(request, 6, context));
        CHECK(turn.stop == Stop::Complete && turn.accepted_steps == 1);
        CHECK(equal(turn.last.state[0], large, context) && equal(turn.last.state[1], one, context));
        offset = n("0.0001", context);
        const auto lost = take(ode::solve_ivp(request, 6, context));
        CHECK(lost.stop == Stop::RoundoffLimit && lost.accepted_steps == 0 && lost.samples.empty());
        CHECK(equal(lost.last.time, zero, context) && equal(lost.last.state[1], zero, context));
    }
    return true;
}

bool default_limits() {
    Context context;
    const auto zero = n("0", context), one = n("1", context);
    ode::Controls controls{n("0.1", context), zero, n("1e-20", context), zero};
    ode::IVP request{zero, {one}, {n("0.1", context)}, Method::ImplicitEuler, controls,
        [](const Expression &, const std::vector<Expression> &state, Context &) -> Outcome<std::vector<Expression>> {
            return state;
        },
        [one](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
            return std::vector<Expression>{one};
        }, {}};
    const auto solution = take(ode::solve_ivp(request, 30, context));
    CHECK(solution.stop == Stop::Complete && solution.accepted_steps > 0);
    CHECK(equal(solution.last.time, request.times[0], context));
    CHECK(near(solution.last.state[0], take(divide(n("10", context), n("9", context), context)), "1e-28", context));
    CHECK(solution.jacobian_evaluations > 0);
    request.controls.maximum_steps = 0;
    const auto steps = ode::solve_ivp(request, 30, context);
    CHECK(!steps && steps.error().code == ErrorCode::InvalidArgument);
    request.controls = controls;
    request.controls.maximum_newton_iterations = 0;
    const auto newton = ode::solve_ivp(request, 30, context);
    CHECK(!newton && newton.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool stops() {
    Context context(budget());
    for (const auto method : {Method::Euler, Method::RK4, Method::CashKarp, Method::ImplicitEuler,
                             Method::Trapezoidal, Method::SDIRK4, Method::GRK4T}) {
        auto request = exponential(method, context);
        const bool implicit = method == Method::ImplicitEuler || method == Method::Trapezoidal ||
            method == Method::SDIRK4 || method == Method::GRK4T;
        request.initial_state[0] = n(implicit ? "1000" : "1e8", context);
        request.times = {n("0", context), n("0.1", context)};
        const auto one = n("1", context);
        request.rhs = [one](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
            return std::vector<Expression>{one};
        };
        const auto solution = take(ode::solve_ivp(request, implicit ? 3 : 2, context));
        CHECK(solution.stop == Stop::RoundoffLimit && solution.accepted_steps == 0);
        CHECK(solution.samples.size() == 1 && equal(solution.last.time, n("0", context), context));
        CHECK(equal(solution.last.state[0], request.initial_state[0], context));
    }
    auto request = exponential(Method::Euler, context);
    request.controls.initial_step = n("0.1", context);
    request.controls.maximum_step = request.controls.initial_step;
    request.controls.maximum_steps = 1;
    request.times = {n("0", context), n("0.1", context), n("0.2", context)};
    const auto limited = take(ode::solve_ivp(request, 30, context));
    CHECK(limited.stop == Stop::StepLimit && limited.accepted_steps == 1 && limited.samples.size() == 2);
    CHECK(equal(limited.last.time, n("0.1", context), context));
    CHECK(equal(limited.last.state[0], n("1.1", context), context));

    request = exponential(Method::CashKarp, context);
    request.controls.initial_step = n("0.5", context);
    request.controls.minimum_step = n("0.5", context);
    request.controls.maximum_step = n("0.5", context);
    request.controls.absolute_tolerance = n("1e-25", context);
    request.times = {n("1", context)};
    const auto small = take(ode::solve_ivp(request, 40, context));
    CHECK(small.stop == Stop::StepSizeLimit && small.accepted_steps == 0);
    CHECK(equal(small.last.state[0], n("1", context), context));
    CHECK(small.local_error_norm && take(numeric_compare(*small.local_error_norm, n("1", context), context)) > 0);

    request = exponential(Method::ImplicitEuler, context);
    request.controls.initial_step = n("1", context);
    request.controls.maximum_step = request.controls.initial_step;
    request.times = {n("1", context)};
    const auto singular = take(ode::solve_ivp(request, 30, context));
    CHECK(singular.stop == Stop::SingularJacobian && !singular.accepted_steps && singular.rejected_steps == 1);
    CHECK(!singular.local_error_norm && equal(singular.last.time, n("0", context), context));

    request = exponential(Method::ImplicitEuler, context);
    request.controls.maximum_newton_iterations = 1;
    request.controls.absolute_tolerance = n("1e-30", context);
    request.rhs = [](const Expression &, const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
        auto square = multiply(state[0], state[0], owner);
        if (!square) return square.error();
        auto negative = negate(std::move(square).value(), owner);
        if (!negative) return negative.error();
        return std::vector<Expression>{std::move(negative).value()};
    };
    const auto newton = take(ode::solve_ivp(request, 50, context));
    CHECK(newton.stop == Stop::NewtonLimit && newton.accepted_steps == 0);
    CHECK(equal(newton.last.time, n("0", context), context));
    CHECK(equal(newton.last.state[0], n("1", context), context));
    return true;
}

bool failures_and_recovery() {
    Context context(budget());
    auto request = exponential(Method::GRK4T, context);
    const auto good_rhs = request.rhs;
    const Failure original{ErrorCode::UnknownName, "retained callback diagnostic", 37, 0x400};
    const ode::Callback failing = [original](const Expression &, const std::vector<Expression> &, Context &)
        -> Outcome<std::vector<Expression>> { return original; };
    for (int callback = 0; callback < 3; ++callback) {
        request.rhs = callback == 0 ? failing : good_rhs;
        request.jacobian = callback == 1 ? failing : ode::Callback{};
        request.time_derivative = callback == 2 ? failing : ode::Callback{};
        const auto result = ode::solve_ivp(request, 30, context);
        CHECK(!result && result.error().code == original.code && result.error().message == original.message);
        CHECK(result.error().offset == original.offset &&
            (result.error().numeric_status & original.numeric_status) == original.numeric_status);
    }
    request = exponential(Method::RK4, context);
    request.rhs = [](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        return std::vector<Expression>{};
    };
    auto result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    request.rhs = [](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        throw std::runtime_error("callback exception");
    };
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::InternalInvariant);
    request.rhs = [original](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        throw original;
    };
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == original.code && result.error().offset == 37);
    const auto unresolved = take(symbol("callback_symbol", context));
    request.rhs = [unresolved](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        return std::vector<Expression>{unresolved};
    };
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    const auto nonreal = take(complex(n("0", context), n("1", context), context));
    request.rhs = [nonreal](const Expression &, const std::vector<Expression> &, Context &) -> Outcome<std::vector<Expression>> {
        return std::vector<Expression>{nonreal};
    };
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    request.rhs = good_rhs;
    const auto recovered = take(ode::solve_ivp(request, 30, context));
    CHECK(recovered.stop == Stop::Complete);
    CHECK(near(recovered.last.state[0], n("2.71828182845904523536028747135", context), "3e-10", context));

    for (const auto precision : {0, -1}) {
        result = ode::solve_ivp(request, precision, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    const auto initial = request.initial_state[0];
    request.initial_state[0] = take(symbol("unresolved", context));
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    request.initial_state[0] = take(complex(n("1", context), n("1", context), context));
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    request.initial_state[0] = take(infinity(InfinitySign::Positive, context));
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::Domain);
    request.initial_state[0] = initial;
    request.times = {n("1", context), n("0.5", context)};
    result = ode::solve_ivp(request, 30, context);
    CHECK(!result && result.error().code == ErrorCode::InvalidArgument);

    request = exponential(Method::Euler, context);
    Context cancelled;
    cancelled.cancel();
    result = ode::solve_ivp(request, 30, cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    request.rhs = [](const Expression &, const std::vector<Expression> &state, Context &owner) -> Outcome<std::vector<Expression>> {
        owner.cancel();
        return state;
    };
    Context during;
    result = ode::solve_ivp(request, 30, during);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    request.rhs = good_rhs;
    Budget limits;
    limits.max_steps = 1;
    Context exhausted(limits);
    result = ode::solve_ivp(request, 30, exhausted);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    limits = Budget{};
    limits.max_output_nodes = 1;
    Context no_output(limits);
    result = ode::solve_ivp(request, 30, no_output);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    return true;
}

bool dense_events() {
    Context context(budget());
    auto request = exponential(Method::RK4, context);
    const auto zero = n("0", context), one = n("1", context), half = n("0.5", context);
    request.initial_time = one;
    request.times = {one, n("0.75", context), half, zero};
    request.controls = {one, zero, zero, zero, 1};
    request.dense_output = true;
    request.rhs = [](const Expression &t, const std::vector<Expression> &, Context &ctx)
        -> Outcome<std::vector<Expression>> { return std::vector<Expression>{take(add(t, t, ctx))}; };
    request.event = [half](const Expression &, const std::vector<Expression> &y, Context &ctx)
        -> Outcome<std::vector<Expression>> { return std::vector<Expression>{take(subtract(y[0], half, ctx))}; };
    request.event_direction = -1;
    request.terminal = true;
    auto result = take(ode::solve_ivp(request, 40, context));
    CHECK(result.stop == Stop::Event && result.samples.size() == 2 && result.events.size() == 1);
    CHECK(equal(result.samples.back().state[0], n("0.5625", context), context));
    CHECK(near(result.last.time, n("0.7071067811865475244008443621048490392848", context), "1e-37", context));
    CHECK(equal(result.last.time, result.events[0].time, context));
    CHECK(near(result.last.state[0], half, "1e-37", context));

    request.controls.initial_step = half;
    request.controls.maximum_steps = 2;
    request.terminal = false;
    request.event = [half](const Expression &t, const std::vector<Expression> &, Context &ctx)
        -> Outcome<std::vector<Expression>> { return std::vector<Expression>{take(subtract(t, half, ctx))}; };
    result = take(ode::solve_ivp(request, 40, context));
    CHECK(result.stop == Stop::Complete && result.events.size() == 1 && result.samples.size() == 4);
    CHECK(equal(result.events[0].time, half, context) && equal(result.events[0].state[0], n("0.25", context), context));
    CHECK(equal(result.last.time, zero, context));
    const auto linear = request.event;
    request.event = [half](const Expression &t, const std::vector<Expression> &, Context &ctx)
        -> Outcome<std::vector<Expression>> {
        const auto d = take(subtract(t, half, ctx));
        return std::vector<Expression>{take(multiply(d, d, ctx))};
    };
    result = take(ode::solve_ivp(request, 40, context));
    CHECK(result.stop == Stop::Complete && result.events.empty());
    request.event_direction = 0;
    result = take(ode::solve_ivp(request, 40, context));
    CHECK(result.events.size() == 1 && equal(result.events[0].time, half, context));
    request.event = linear;
    request.terminal = true;
    request.initial_time = half;
    request.times = {half, zero};
    result = take(ode::solve_ivp(request, 40, context));
    CHECK(result.stop == Stop::Event && result.samples.size() == 1 && result.rhs_evaluations == 0);
    CHECK(equal(result.last.time, half, context));
    request.event = [](const Expression &, const std::vector<Expression> &, Context &)
        -> Outcome<std::vector<Expression>> { return Failure{ErrorCode::UnknownName, "event failure"}; };
    auto failure = ode::solve_ivp(request, 40, context);
    CHECK(!failure && failure.error().code == ErrorCode::UnknownName);

    auto adaptive = exponential(Method::CashKarp, context);
    adaptive.controls.initial_step = one;
    adaptive.controls.maximum_step = one;
    adaptive.controls.maximum_steps = 1;
    adaptive.dense_output = true;
    adaptive.event = [half](const Expression &t, const std::vector<Expression> &, Context &ctx)
        -> Outcome<std::vector<Expression>> { return std::vector<Expression>{take(subtract(t, half, ctx))}; };
    result = take(ode::solve_ivp(adaptive, 30, context));
    CHECK(result.stop == Stop::StepLimit && result.rejected_steps == 1);
    CHECK(result.event_evaluations == 1 && result.events.empty() && result.samples.size() == 1);
    CHECK(equal(result.last.time, zero, context));
    return true;
}

bool callback_failure_status() {
    const auto rounded = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
    const Failure original{ErrorCode::UnknownName, "retained ODE callback flags", 37,
        LMMC_DECIMAL_DIVISION_BY_ZERO, FailureReason::DimensionMismatch};
    for (const bool history : {false, true}) {
        NumericalPolicy policy;
        policy.emin = -2;
        Context context(budget(), policy);
        const auto zero = n("0", context), one = n("1", context);
        if (history) {
            take(approximate(n("1e-3", context), 15, context));
            take(approximate(take(divide(one, n("3", context), context)), 15, context));
            CHECK(context.numeric_status() == (rounded | LMMC_DECIMAL_SUBNORMAL));
        }
        std::size_t calls = 0;
        ode::IVP request{zero, {one}, {one}, Method::RK4,
            {n("0.1", context), zero, zero, zero, 10, 0, std::nullopt, std::nullopt},
            [&](const Expression &, const std::vector<Expression> &state, Context &)
                -> Outcome<std::vector<Expression>> {
                if (++calls == 5) return original;
                return state;
            }, {}, {}};
        const auto result = ode::solve_ivp(request, 15, context);
        CHECK(!result && calls == 5);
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
        return seven_methods() && rational_and_symbolic_callbacks() && supplied_derivatives() &&
            payload_and_grids() && time_resolution() && rational_steps() && component_updates() &&
            default_limits() && stops() && failures_and_recovery() &&
            dense_events() && callback_failure_status() ? 0 : 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
}
