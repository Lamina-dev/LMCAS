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
    }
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
    return precision_and_callbacks() && default_quadrature_limits() && quadrature_estimates() &&
        local_roots() && complete_and_local_search() && stopping_and_failure() && callback_failure_status() ? 0 : 1;
} catch (const lmcas::Failure &failure) {
    std::fprintf(stderr, "unexpected failure: %s\n", failure.message);
    return 1;
}
