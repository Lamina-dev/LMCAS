#include <lmcas/numeric_quadrature.hpp>
#include <lmcas/numeric_root.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>
#include <lmmc/decimal_context.h>

#include <cstdio>
#include <stdexcept>
#include <string_view>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
Expression n(const char *value, Context &context) { return take(exact(value, context)); }
Expression expression(const char *value, Context &context) { return take(parse(value, context)); }
Budget budget() {
    Budget result;
    result.max_steps = 200'000'000;
    return result;
}
bool near(const Expression &actual, const Expression &expected, const char *bound, Context &context) {
    auto error = take(apply(Function::Abs, take(subtract(actual, expected, context)), context));
    return take(numeric_compare(error, n(bound, context), context)) < 0;
}
numeric::RootControls controls(Context &context, const char *tolerance = "1e-12") {
    const auto zero = n("0", context);
    return {n(tolerance, context), zero, zero, zero, n("1e-6", context), 512};
}

bool precision_and_callbacks() {
    std::optional<Expression> retained;
    for (const auto precision : {15, 100}) {
        NumericalPolicy policy;
        policy.precision = 3;
        Context context(budget(), policy);
        const auto variable = take(symbol("x", context));
        auto callback = take(numeric::scalar_function(expression("x^6", context), variable, context));
        bool correct_precision = true;
        numeric::QuadratureProblem problem{numeric::QuadratureMethod::Legendre,
            {0, 4, std::nullopt, std::nullopt, 0, 0, 4},
            [&](const Expression &point, Context &owner) -> Outcome<Expression> {
                correct_precision = correct_precision && point.precision() == precision;
                if (!retained) retained = point;
                return callback(point, owner);
            }, n("0", context), n("1", context)};
        const auto result = take(numeric::quadrature(problem, precision, context));
        CHECK(result.stop == numeric::QuadratureStop::Complete && result.value && !result.absolute_error);
        CHECK(result.evaluations == 4 && correct_precision && result.value->precision() == precision);
        const auto reference = take(divide(n("1", context), n("7", context), context));
        CHECK(near(*result.value, reference, precision == 15 ? "1e-13" : "1e-96", context));
        CHECK(result.numeric_status == context.numeric_status());
        problem.lower = n("1", context);
        problem.upper = n("0", context);
        const auto reversed = take(numeric::quadrature(problem, precision, context));
        CHECK(reversed.value && near(*reversed.value, take(negate(reference, context)),
            precision == 15 ? "1e-13" : "1e-96", context));
    }
    Context later;
    CHECK(retained && retained->precision() == 15);
    CHECK(take(numeric_compare(*retained, n("0", later), later)) > 0);
    CHECK(take(numeric_compare(*retained, n("1", later), later)) < 0);
    return true;
}

bool rational_coordinates() {
    Context context(budget());
    const auto a = expression("1/3", context), width = n("1e-40", context);
    const auto b = take(add(a, width, context));
    const auto scale = n("1e40", context);
    const numeric::Callback line = [&](const Expression &point, Context &owner) -> Outcome<Expression> {
        return multiply(take(subtract(point, a, owner)), scale, owner);
    };
    for (const auto method : {numeric::QuadratureMethod::Trapezoid, numeric::QuadratureMethod::Simpson,
            numeric::QuadratureMethod::Legendre, numeric::QuadratureMethod::AdaptiveSimpson,
            numeric::QuadratureMethod::Romberg, numeric::QuadratureMethod::TanhSinh}) {
        numeric::QuadratureProblem problem{method,
            {2, 2, n("1e-50", context), n("0", context), 8, 10, 512}, line, a, b};
        const auto forward = take(numeric::quadrature(problem, 15, context));
        CHECK(forward.stop == numeric::QuadratureStop::Complete && forward.evaluations && forward.value);
        CHECK(forward.value->precision() == 15 && near(*forward.value, n("5e-41", context), "1e-52", context));
        problem.lower = b;
        problem.upper = a;
        problem.controls.absolute_tolerance = n("1e-12", context);
        problem.function = [&](const Expression &, Context &) -> Outcome<Expression> { return scale; };
        const auto reverse = take(numeric::quadrature(problem, 15, context));
        CHECK(reverse.stop == numeric::QuadratureStop::Complete && reverse.value);
        CHECK(near(*reverse.value, n("-1", context), "1e-13", context));
    }
    const numeric::Callback shifted = [&](const Expression &point, Context &owner) -> Outcome<Expression> {
        return subtract(take(line(point, owner)), n("0.5", owner), owner);
    };
    numeric::RootProblem root{numeric::RootMethod::Bisection, controls(context), shifted, {},
        std::nullopt, std::nullopt, a, b};
    const auto result = take(numeric::root(root, 15, context));
    CHECK(result.stop == numeric::RootStop::ResidualTolerance && result.point && result.iterations == 1);
    CHECK(near(result.point->value, take(add(a, n("5e-41", context), context)), "1e-52", context));
    std::swap(root.lower, root.upper);
    const auto reversed = numeric::root(root, 15, context);
    CHECK(!reversed && reversed.error().code == ErrorCode::InvalidArgument);
    root.method = numeric::RootMethod::Secant;
    root.initial = b;
    root.second_initial = a;
    const auto secant = take(numeric::root(root, 15, context));
    CHECK(secant.stop == numeric::RootStop::ResidualTolerance && secant.point);
    CHECK(near(secant.point->value, result.point->value, "1e-52", context));
    root.method = numeric::RootMethod::Newton;
    root.lower = a;
    root.upper = b;
    root.initial = take(subtract(a, n("1e-70", context), context));
    const auto outside = numeric::root(root, 15, context);
    CHECK(!outside && outside.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool default_quadrature_limits() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto function = take(numeric::scalar_function(expression("x^4", context), x, context));
    for (const auto method : {numeric::QuadratureMethod::AdaptiveSimpson,
            numeric::QuadratureMethod::Romberg, numeric::QuadratureMethod::TanhSinh}) {
        numeric::QuadratureControls policy{};
        policy.absolute_tolerance = n("1e-8", context);
        policy.relative_tolerance = n("0", context);
        numeric::QuadratureProblem problem{method, policy, function, n("0", context), n("1", context)};
        const auto result = take(numeric::quadrature(problem, 30, context));
        CHECK(result.stop == numeric::QuadratureStop::Complete && result.value && result.evaluations > 0);
        CHECK(near(*result.value, n("0.2", context), "1e-8", context));
        problem.controls.maximum_evaluations = 0;
        const auto empty = take(numeric::quadrature(problem, 30, context));
        CHECK(empty.stop == numeric::QuadratureStop::EvaluationLimit && !empty.value && empty.evaluations == 0);
        problem.controls = policy;
        if (method == numeric::QuadratureMethod::AdaptiveSimpson) {
            problem.controls.maximum_depth = 0;
            const auto shallow = take(numeric::quadrature(problem, 30, context));
            CHECK(shallow.stop == numeric::QuadratureStop::DepthLimit);
        } else {
            problem.controls.maximum_levels = 0;
            const auto levels = numeric::quadrature(problem, 30, context);
            CHECK(!levels && levels.error().code == ErrorCode::InvalidArgument);
        }
    }
    const auto alias = take(numeric::scalar_function(
        expression("(x*(x-1)*(x-2)*(x-3)*(x-4)*(x-5)*(x-6)*(x-7)*(x-8))^2", context), x, context));
    numeric::QuadratureControls policy{};
    policy.absolute_tolerance = n("1e-6", context);
    policy.relative_tolerance = n("0", context);
    policy.maximum_depth = 1;
    const auto unresolved = take(numeric::quadrature({numeric::QuadratureMethod::AdaptiveSimpson,
        policy, alias, n("0", context), n("8", context)}, 30, context));
    CHECK(unresolved.stop == numeric::QuadratureStop::DepthLimit && unresolved.absolute_error);
    CHECK(take(numeric_compare(*unresolved.absolute_error, *policy.absolute_tolerance, context)) > 0);
    return true;
}

bool kronrod_panels() {
    Context context(budget());
    const auto x = take(symbol("x", context));
    const auto zero = n("0", context), one = n("1", context);
    numeric::QuadratureControls controls{0, 0, n("1e-10", context), zero, 20, 0, 2048};
    auto f = take(numeric::scalar_function(expression("1+x+exp(-1000000*(x-37/113)^2)", context), x, context));
    numeric::QuadratureProblem problem{numeric::QuadratureMethod::GaussKronrod, controls, f, zero, one};
    auto result = take(numeric::quadrature(problem, 40, context));
    CHECK(result.stop == numeric::QuadratureStop::Complete && result.value && result.absolute_error);
    CHECK(near(*result.value, n("1.50177245385090551602729816748334", context), "1e-10", context));
    CHECK(take(numeric_compare(*result.absolute_error, *controls.absolute_tolerance, context)) <= 0);
    problem.controls.maximum_evaluations = result.evaluations - 1;
    const auto stopped = take(numeric::quadrature(problem, 40, context));
    CHECK(stopped.stop == numeric::QuadratureStop::EvaluationLimit && stopped.value && stopped.absolute_error);
    CHECK(stopped.evaluations <= problem.controls.maximum_evaluations);
    problem.controls = controls;
    problem.controls.absolute_tolerance = n("1e-20", context);
    const auto rounded = take(numeric::quadrature(problem, 15, context));
    CHECK(rounded.stop == numeric::QuadratureStop::RoundoffLimit && rounded.value && rounded.absolute_error);
    CHECK(near(*rounded.value, n("1.501772453850905516", context), "1e-12", context));
    CHECK(take(numeric_compare(*rounded.absolute_error, *problem.controls.absolute_tolerance, context)) > 0);
    problem.controls.breakpoints = {n("-1", context)};
    const auto invalid = numeric::quadrature(problem, 40, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool kronrod_features() {
    for (const auto &[formula, integral] : {
             std::pair{"exp(-1000000*x)", "0.000001"},
             std::pair{"exp(-1000000*x)+exp(-1000000000*(x-19/47)^2)", "0.000057049912163979287"},
             std::pair{"1+exp(-200000*(1-x))", "1.000005"},
             std::pair{"1/sqrt(1-x)", "2"},
             std::pair{"2+exp(-1000000000*(x-1/2)^2)", "2.000056049912163979287"},
             std::pair{"1+exp(-10000000000*(x-65/128)^2)", "1.000017724538509055160"},
             std::pair{"(1-10000*abs(x-1/2)+abs(1-10000*abs(x-1/2)))/2", "0.0001"}}) {
        Context context(budget());
        const auto x = take(symbol("x", context));
        const auto zero = n("0", context);
        const numeric::QuadratureControls controls{0, 0, n("1e-10", context), zero, 30, 0, 20000};
        numeric::QuadratureProblem problem{numeric::QuadratureMethod::GaussKronrod, controls,
            take(numeric::scalar_function(expression(formula, context), x, context)), zero, n("1", context)};
        const auto estimate = take(numeric::quadrature(problem, 40, context));
        CHECK(estimate.stop == numeric::QuadratureStop::Complete && estimate.value && estimate.absolute_error);
        CHECK(near(*estimate.value, n(integral, context), "1e-10", context));
        CHECK(take(numeric_compare(*estimate.absolute_error, *controls.absolute_tolerance, context)) <= 0);
        problem.controls.maximum_depth = 0;
        const auto shallow = take(numeric::quadrature(problem, 40, context));
        CHECK(shallow.stop == numeric::QuadratureStop::DepthLimit && shallow.absolute_error);
        CHECK(take(numeric_compare(*shallow.absolute_error, *controls.absolute_tolerance, context)) > 0);
    }
    return true;
}

bool localized_integrals() {
    Context context(budget());
    const auto x = take(symbol("x", context));
    const auto tolerance = n("1e-10", context);
    const numeric::QuadratureControls policy{0, 0, tolerance, n("0", context), 20, 0, 2048};
    // Both discarded Gaussian tails are smaller than 10^-100.
    for (const auto &[formula, integral] : {
             std::pair{"exp(-1000000*(x-37/113)^2)", "0.00177245385090551602729816748334"},
             std::pair{"1+exp(-1000000*(x-37/113)^2)", "1.00177245385090551602729816748334"},
             std::pair{"x+exp(-1000000*(x-37/113)^2)", "0.50177245385090551602729816748334"},
             std::pair{"x+exp(-1000000*(x-3/8)^2)", "0.50177245385090551602729816748334"},
             std::pair{"exp(-3062500*(x-37/81)^2)", "0.00101283077194600915845609570477"},
             std::pair{"2-3*exp(-10000*(x-3/8)^2)", "1.94682638447283451918105497549977"}}) {
        numeric::QuadratureProblem problem{numeric::QuadratureMethod::AdaptiveSimpson, policy,
            take(numeric::scalar_function(expression(formula, context), x, context)), n("0", context), n("1", context)};
        const auto result = take(numeric::quadrature(problem, 40, context));
        CHECK(result.stop == numeric::QuadratureStop::Complete && result.value && result.absolute_error);
        CHECK(near(*result.value, n(integral, context), "1e-10", context));
        CHECK(take(numeric_compare(*result.absolute_error, tolerance, context)) <= 0);
        CHECK(result.evaluations <= policy.maximum_evaluations);
    }
    // In t = (x-2)/4 the bump is supported on (0.377, 0.385).
    // Its five closed samples agree with the background, but the open rule
    // sees it. Integral of (1-u^2)^4 on [-1,1] is 256/315.
    const auto compact = take(numeric::scalar_function(expression(
        "2-3*((1-((250*x-881)/4)^2+abs(1-((250*x-881)/4)^2))/2)^4", context), x, context));
    numeric::QuadratureProblem shifted{numeric::QuadratureMethod::AdaptiveSimpson, policy,
        compact, n("6", context), n("2", context)};
    const auto reverse = take(numeric::quadrature(shifted, 40, context));
    CHECK(reverse.stop == numeric::QuadratureStop::Complete && reverse.value && reverse.absolute_error);
    CHECK(near(*reverse.value, expression("-8+12*256/(250*315)", context), "1e-10", context));
    CHECK(take(numeric_compare(*reverse.absolute_error, tolerance, context)) <= 0);
    shifted.controls.maximum_depth = 1;
    const auto limited = take(numeric::quadrature(shifted, 40, context));
    CHECK(limited.stop == numeric::QuadratureStop::DepthLimit && limited.absolute_error);
    CHECK(take(numeric_compare(*limited.absolute_error, tolerance, context)) > 0);

    auto shallow = policy;
    shallow.maximum_depth = 3;
    const auto peak = take(numeric::scalar_function(expression("exp(-9000000*(x-31/79)^2)", context), x, context));
    const auto unresolved = take(numeric::quadrature({numeric::QuadratureMethod::AdaptiveSimpson,
        shallow, peak, n("0", context), n("1", context)}, 40, context));
    CHECK(unresolved.stop == numeric::QuadratureStop::DepthLimit);
    return true;
}

bool quadrature_estimates() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto function = take(numeric::scalar_function(expression("x^4", context), x, context));
    for (const auto method : {numeric::QuadratureMethod::Simpson, numeric::QuadratureMethod::Legendre}) {
        numeric::QuadratureControls policy{};
        policy.panels = 2;
        policy.order = 3;
        std::size_t calls = 0;
        numeric::QuadratureProblem problem{method, policy,
            [&](const Expression &point, Context &owner) -> Outcome<Expression> {
                ++calls;
                return function(point, owner);
            }, n("0", context), n("1", context)};
        const std::size_t expected = method == numeric::QuadratureMethod::Simpson ? 8 : 7;
        const auto result = take(numeric::quadrature_estimate(problem, 30, context));
        CHECK(result.stop == numeric::QuadratureStop::Complete && result.value && result.absolute_error);
        CHECK(result.evaluations == expected && calls == expected && result.refinements == 1);
        CHECK(near(*result.value, n("0.2", context), "1e-28", context));
        CHECK(near(*result.absolute_error, n(method == numeric::QuadratureMethod::Simpson ?
            "0.000520833333333333333333333333333333" : "0", context), "1e-28", context));
        problem.controls.maximum_evaluations = expected;
        calls = 0;
        const auto finite = take(numeric::quadrature_estimate(problem, 30, context));
        CHECK(finite.stop == numeric::QuadratureStop::Complete && finite.value);
        CHECK(finite.evaluations == expected && calls == expected);
        CHECK(near(*finite.value, *result.value, "1e-28", context));
        problem.controls.maximum_evaluations = expected - 1;
        calls = 0;
        const auto limited = take(numeric::quadrature_estimate(problem, 30, context));
        CHECK(limited.stop == numeric::QuadratureStop::EvaluationLimit && limited.value);
        CHECK(limited.evaluations == calls && calls <= expected - 1 && calls >= 3);
        CHECK(!limited.absolute_error);
        problem.controls.maximum_evaluations = 0;
        calls = 0;
        const auto empty = take(numeric::quadrature_estimate(problem, 30, context));
        CHECK(empty.stop == numeric::QuadratureStop::EvaluationLimit && !empty.value);
        CHECK(empty.evaluations == 0 && calls == 0);
    }
    return true;
}

bool local_roots() {
    for (const auto precision : {15, 100}) {
        Context context(budget());
        const auto variable = take(symbol("x", context));
        const auto function = take(numeric::scalar_function(expression("x^2-2", context), variable, context));
        const auto derivative = take(numeric::scalar_function(expression("2*x", context), variable, context));
        for (const auto method : {numeric::RootMethod::Bisection, numeric::RootMethod::Newton, numeric::RootMethod::Secant}) {
            numeric::RootProblem problem{method, controls(context, precision == 15 ? "1e-12" : "1e-85"),
                function, derivative, n("1", context), n("2", context), n("0", context), n("2", context)};
            const auto result = take(numeric::root(problem, precision, context));
            CHECK(result.stop == numeric::RootStop::ResidualTolerance && result.point);
            CHECK(result.point->value.precision() == precision);
            CHECK(result.point->function_value.precision() == precision);
            CHECK(result.point->absolute_residual.precision() == precision);
            CHECK(near(result.point->value,
                n("1.414213562373095048801688724209698078569671875376948073176679737990732478462107038850387534327641572735", context),
                precision == 15 ? "1e-11" : "1e-84", context));
            CHECK(take(numeric_compare(result.point->absolute_residual, problem.controls.residual_tolerance, context)) <= 0);
        }
        numeric::RootProblem limited{numeric::RootMethod::Newton, controls(context), function, derivative,
            n("1", context), std::nullopt, std::nullopt, std::nullopt};
        limited.controls.maximum_iterations = 0;
        const auto result = take(numeric::root(limited, precision, context));
        CHECK(result.stop == numeric::RootStop::IterationLimit && result.point && result.iterations == 0);
        CHECK(take(numeric_equal(result.point->value, n("1", context), context)));
        CHECK(take(numeric_equal(result.point->function_value, n("-1", context), context)));
        limited.controls.maximum_iterations = 1;
        limited.controls.absolute_step_tolerance = n("1", context);
        const auto stalled = take(numeric::root(limited, precision, context));
        CHECK(!stalled.converged() && stalled.stop == numeric::RootStop::StepTolerance);
        CHECK(stalled.point && take(numeric_equal(stalled.point->absolute_residual, n("0.25", context), context)));
    }
    return true;
}

bool scaled_brackets() {
    Context context;
    const auto x = take(symbol("x", context));
    numeric::RootProblem problem{numeric::RootMethod::Bisection, controls(context, "1e-8"),
        take(numeric::scalar_function(expression("-((x-7)^2+3)/10^35", context), x, context)),
        {}, std::nullopt, std::nullopt, n("5", context), n("9", context)};
    const auto invalid = numeric::root(problem, 30, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    problem.function = take(numeric::scalar_function(expression("(x-9)/10^40", context), x, context));
    const auto endpoint = take(numeric::root(problem, 30, context));
    CHECK(endpoint.stop == numeric::RootStop::ResidualTolerance && endpoint.point && endpoint.iterations == 0);
    CHECK(take(numeric_equal(endpoint.point->value, *problem.upper, context)));
    CHECK(take(numeric_equal(endpoint.point->absolute_residual, n("0", context), context)));

    problem.function = take(numeric::scalar_function(expression("10^12*x+3", context), x, context));
    problem.lower = n("-1", context);
    problem.upper = n("0", context);
    problem.controls = controls(context, "0");
    problem.controls.relative_step_tolerance = n("1e-6", context);
    problem.controls.maximum_iterations = 70;
    const auto negative = take(numeric::root(problem, 30, context));
    CHECK(negative.stop == numeric::RootStop::BracketTolerance && negative.point);
    CHECK(near(negative.point->value, n("-3e-12", context), "3e-18", context));
    CHECK(take(numeric_compare(negative.point->absolute_residual, n("0", context), context)) > 0);
    return true;
}

bool complete_and_local_search() {
    Context context(budget());
    const auto x = take(symbol("x", context));
    auto policy = controls(context);
    policy.derivative_step.reset();
    const auto polynomial = expression("(x^2-2)^2*(x-1)", context);
    const auto result = take(numeric::roots(polynomial, x, policy, std::nullopt, std::nullopt, 30, context));
    const auto *finite = std::get_if<numeric::FiniteRootApproximations>(&result);
    CHECK(finite && finite->complete && finite->roots.size() == 3);
    std::size_t total_multiplicity = 0;
    for (const auto &root : finite->roots) {
        total_multiplicity += root.multiplicity;
        CHECK(root.value.precision() == 30);
        const auto residual = take(take(numeric::scalar_function(polynomial, x, context))(root.value, context));
        CHECK(near(residual, n("0", context), "1e-27", context));
    }
    CHECK(total_multiplicity == 5);
    const auto limited = take(numeric::roots(polynomial, x, policy, std::nullopt, 1, 30, context));
    CHECK(std::holds_alternative<numeric::FiniteRootApproximations>(limited));
    CHECK(!std::get<numeric::FiniteRootApproximations>(limited).complete);
    CHECK(std::get<numeric::FiniteRootApproximations>(limited).roots.size() == 1);
    const auto empty = take(numeric::roots(expression("x^2+1", context), x, policy, std::nullopt, std::nullopt, 15, context));
    CHECK(std::get<numeric::FiniteRootApproximations>(empty).complete);
    CHECK(std::get<numeric::FiniteRootApproximations>(empty).roots.empty());
    const auto conditional = take(numeric::roots(expression("(a/a)*x-1", context), x, policy,
        std::nullopt, std::nullopt, 15, context));
    const auto &guarded = std::get<numeric::FiniteRootApproximations>(conditional);
    CHECK(guarded.complete && guarded.roots.size() == 1 && !guarded.conditions.empty());
    CHECK(take(numeric_equal(guarded.roots.front().value, n("1", context), context)));
    const auto all = take(numeric::roots(n("0", context), x, policy, std::nullopt, std::nullopt, 15, context));
    CHECK(std::holds_alternative<solve::AllPolynomialSolutions>(all));
    const auto local = take(numeric::roots(expression("sin(x)-1/2", context), x, policy, n("0.5", context),
        std::nullopt, 15, context));
    const auto *attempt = std::get_if<numeric::RootEstimate>(&local);
    CHECK(attempt && attempt->stop == numeric::RootStop::ResidualTolerance && attempt->point);
    CHECK(near(attempt->point->value, n("0.523598775598298873077107230546583814", context), "1e-11", context));
    return true;
}

bool stopping_and_failure() {
    Context context(budget());
    const auto x = take(symbol("x", context));
    numeric::QuadratureProblem problem{numeric::QuadratureMethod::Romberg,
        {0, 0, n("1e-12", context), n("0", context), 0, 1, 100},
        take(numeric::scalar_function(expression("x^2", context), x, context)), n("0", context), n("1", context)};
    const auto limited = take(numeric::quadrature(problem, 15, context));
    CHECK(limited.stop == numeric::QuadratureStop::LevelLimit && limited.value && !limited.absolute_error);
    CHECK(take(numeric_equal(*limited.value, n("0.5", context), context)));
    problem.controls.maximum_evaluations = 0;
    const auto empty = take(numeric::quadrature(problem, 15, context));
    CHECK(empty.stop == numeric::QuadratureStop::EvaluationLimit && !empty.value);
    problem.controls.maximum_evaluations = 100;
    problem.function = [](const Expression &, Context &) -> Outcome<Expression> {
        return Failure{ErrorCode::ConflictingRules, "preserved callback failure"};
    };
    auto failed = numeric::quadrature(problem, 15, context);
    CHECK(!failed && failed.error().code == ErrorCode::ConflictingRules);
    CHECK(std::string_view(failed.error().message) == "preserved callback failure");
    problem.function = [](const Expression &, Context &) -> Outcome<Expression> {
        throw std::runtime_error("callback exception");
    };
    failed = numeric::quadrature(problem, 15, context);
    CHECK(!failed && failed.error().code == ErrorCode::InternalInvariant);
    problem.function = take(numeric::scalar_function(expression("x+y", context), x, context));
    failed = numeric::quadrature(problem, 15, context);
    CHECK(!failed && failed.error().code == ErrorCode::Domain);
    problem.function = take(numeric::scalar_function(expression("x", context), x, context));
    problem.controls.maximum_levels = 3;
    const auto recovered = take(numeric::quadrature(problem, 15, context));
    CHECK(recovered.stop == numeric::QuadratureStop::Complete && recovered.value);
    CHECK(take(numeric_equal(*recovered.value, n("0.5", context), context)));
    CHECK(!numeric::quadrature(problem, 0, context));
    Budget tiny;
    tiny.max_steps = 0;
    Context exhausted(tiny);
    failed = numeric::quadrature(problem, 15, exhausted);
    CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    failed = numeric::quadrature(problem, 15, cancelled);
    CHECK(!failed && failed.error().code == ErrorCode::Cancelled);
    return true;
}

bool callback_failure_status() {
    const auto rounded = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
    const Failure original{ErrorCode::ConflictingRules, "retained numeric callback failure", 37,
        LMMC_DECIMAL_DIVISION_BY_ZERO, FailureReason::DimensionMismatch};
    for (const bool history : {false, true}) for (const bool root : {false, true}) {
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
        const numeric::Callback callback = [&](const Expression &, Context &) -> Outcome<Expression> {
            if (++calls == 2) return original;
            return one;
        };
        Failure failure = original;
        if (root) {
            numeric::RootProblem request{numeric::RootMethod::Newton,
                {zero, zero, zero, zero, std::nullopt, 5}, callback,
                [three](const Expression &, Context &) -> Outcome<Expression> { return three; },
                one, std::nullopt, std::nullopt, std::nullopt};
            const auto result = numeric::root(request, 15, context);
            CHECK(!result);
            failure = result.error();
        } else {
            numeric::QuadratureProblem request{numeric::QuadratureMethod::Trapezoid,
                {3, 0, std::nullopt, std::nullopt}, callback, zero, one};
            const auto result = numeric::quadrature(request, 15, context);
            CHECK(!result);
            failure = result.error();
        }
        CHECK(calls == 2);
        CHECK(failure.code == original.code && failure.message == original.message);
        CHECK(failure.offset == original.offset && failure.reason == original.reason);
        CHECK(failure.numeric_status == (original.numeric_status | rounded));
        CHECK(context.numeric_status() == (rounded | (history ? LMMC_DECIMAL_SUBNORMAL : 0)));
    }
    return true;
}

} // namespace

int main() try {
    return precision_and_callbacks() && rational_coordinates() && default_quadrature_limits() &&
        localized_integrals() && kronrod_panels() && kronrod_features() && quadrature_estimates() &&
        local_roots() && scaled_brackets() && complete_and_local_search() && stopping_and_failure() &&
        callback_failure_status() ? 0 : 1;
} catch (const lmcas::Failure &failure) {
    std::fprintf(stderr, "unexpected failure: %s\n", failure.message);
    return 1;
}
