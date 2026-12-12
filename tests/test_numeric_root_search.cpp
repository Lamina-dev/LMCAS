#include <lmcas/numeric_root.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstring>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
Expression n(const char *text, Context &context) { return take(exact(text, context)); }
Expression expr(const char *text, Context &context) { return take(parse(text, context)); }
Budget budget() { Budget result; result.max_steps = 200'000'000; return result; }
numeric::IsolationControls isolation(Context &context) { return {n("1e-5", context), 12, std::nullopt}; }
numeric::RootControls refinement(Context &context, const char *residual = "1e-22") {
    const auto zero = n("0", context);
    return {n(residual, context), zero, zero, zero, std::nullopt, 512};
}
bool near(Expression value, Expression reference, const char *error, Context &context) {
    const auto distance = take(apply(Function::Abs, take(subtract(value, reference, context)), context));
    return take(numeric_compare(distance, n(error, context), context)) < 0;
}
bool covers(const numeric::RootInterval &interval, Expression point, Context &context) {
    return take(numeric_compare(interval.lower, point, context)) <= 0 &&
           take(numeric_compare(point, interval.upper, context)) <= 0;
}
numeric::BoundedRoots search(const char *source, const char *lower, const char *upper, Context &context) {
    Context invocation(context.budget());
    return take(numeric::search_roots(expr(source, context), take(symbol("x", context)), n(lower, context), n(upper, context),
        isolation(context), refinement(context), std::nullopt, 40, invocation));
}
bool residuals(const numeric::BoundedRoots &result, const char *source, const char *bound, Context &context) {
    const auto function = take(numeric::scalar_function(expr(source, context), take(symbol("x", context)), context));
    for (const auto &point : result.roots) {
        auto independent = take(function(take(approximate(point.value, 60, context)), context));
        CHECK(near(independent, n("0", context), bound, context));
        CHECK(take(numeric_compare(point.absolute_residual, n(bound, context), context)) <= 0);
    }
    return true;
}

bool polynomials_and_endpoints() {
    Context context(budget());
    auto roots = search("(x^2-2)^2*(x-1)", "-2", "2", context);
    CHECK(roots.complete && roots.unresolved.empty() && roots.roots.size() == 3);
    CHECK(near(roots.roots[0].value, n("-1.41421356237309504880168872420969807857", context), "1e-35", context));
    CHECK(take(numeric_equal(roots.roots[1].value, n("1", context), context)));
    CHECK(near(roots.roots[2].value, n("1.41421356237309504880168872420969807857", context), "1e-35", context));
    CHECK(residuals(roots, "(x^2-2)^2*(x-1)", "1e-22", context));
    roots = search("(a/a)*x-1", "-2", "2", context);
    CHECK(roots.complete && roots.roots.size() == 1 && !roots.conditions.empty());
    CHECK(take(numeric_equal(roots.roots.front().value, n("1", context), context)));
    roots = search("x^3-2", "0", "2", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(near(roots.roots[0].value, n("1.25992104989487316476721060727822835057", context), "1e-35", context));
    CHECK(residuals(roots, "x^3-2", "1e-22", context));
    roots = search("(x^3-2)*exp(x)", "0", "2", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(residuals(roots, "(x^3-2)*exp(x)", "1e-22", context));
    roots = search("x*(x-1)*(x+1)", "-1", "1", context);
    CHECK(roots.complete && roots.roots.size() == 3);
    roots = search("sin(x)+x/10", "0", "0.001", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(take(numeric_equal(roots.roots[0].value, n("0", context), context)));
    roots = search("x-1", "1", "1", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    roots = search("0", "1", "1", context);
    CHECK(roots.complete && roots.roots.size() == 1 &&
          take(numeric_equal(roots.roots[0].value, n("1", context), context)));
    roots = search("x*(x-1e-30)", "-1", "1", context);
    CHECK(roots.complete && roots.roots.size() == 2);
    CHECK(take(numeric_compare(roots.roots[0].value, roots.roots[1].value, context)) < 0);
    roots = search("x-1.3e308", "1e308", "1.6e308", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(take(numeric_equal(roots.roots[0].value, n("1.3e308", context), context)));
    const auto pi = expr("2*atan(infinity(1))", context);
    roots = take(numeric::search_roots(expr("sin(x)", context), take(symbol("x", context)),
        take(negate(pi, context)), pi, isolation(context), refinement(context), std::nullopt, 40, context));
    CHECK(roots.complete && roots.roots.size() == 3);
    CHECK(residuals(roots, "sin(x)", "1e-21", context));
    return true;
}

bool trigonometric_and_mixed() {
    Context context(budget());
    const auto pi = n("3.1415926535897932384626433832795028841971693993751", context);
    auto roots = search("sin(x)", "-10", "10", context);
    CHECK(roots.complete && roots.roots.size() == 7);
    for (std::size_t i = 0; i < roots.roots.size(); ++i) {
        auto reference = take(multiply(take(integer(static_cast<std::int64_t>(i) - 3, context)), pi, context));
        CHECK(near(roots.roots[i].value, reference, "1e-20", context));
    }
    CHECK(residuals(roots, "sin(x)", "1e-21", context));
    roots = search("cos(x)", "-10", "10", context);
    CHECK(roots.complete && roots.roots.size() == 6);
    CHECK(residuals(roots, "cos(x)", "1e-21", context));
    roots = search("cos(x)-1/2", "0", "5", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(near(roots.roots[0].value, take(divide(pi, n("3", context), context)), "1e-20", context));
    roots = search("(sin(x)-1/2)*(x-3)", "0", "4", context);
    CHECK(roots.complete && roots.roots.size() == 3);
    CHECK(near(roots.roots[0].value, take(divide(pi, n("6", context), context)), "1e-20", context));
    CHECK(near(roots.roots[1].value, take(divide(take(multiply(n("5", context), pi, context)), n("6", context), context)), "1e-20", context));
    CHECK(near(roots.roots[2].value, n("3", context), "1e-20", context));
    CHECK(residuals(roots, "(sin(x)-1/2)*(x-3)", "1e-21", context));
    roots = search("sin(x)*cos(x)", "-10", "10", context);
    CHECK(roots.complete && roots.roots.size() == 13);
    CHECK(residuals(roots, "sin(x)*cos(x)", "1e-21", context));
    roots = search("sin(x)-x/2", "-3", "3", context);
    CHECK(roots.complete && roots.roots.size() == 3);
    CHECK(near(roots.roots[2].value, n("1.89549426703398094714403573809360169175", context), "1e-20", context));
    roots = search("exp(x)-x-2", "-5", "5", context);
    CHECK(roots.complete && roots.roots.size() == 2);
    CHECK(near(roots.roots[0].value, n("-1.84140566043696063784660465801248610605", context), "1e-20", context));
    CHECK(near(roots.roots[1].value, n("1.14619322062058258523706102852136825289", context), "1e-20", context));
    CHECK(residuals(roots, "exp(x)-x-2", "1e-21", context));
    roots = search("x*cos(x)-1", "4.5", "5", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(residuals(roots, "x*cos(x)-1", "1e-21", context));
    roots = search("(exp(x)-2)^2", "0", "2", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(near(roots.roots[0].value, n("0.693147180559945309417232121458176568", context), "1e-20", context));
    roots = search("sin(x)^2*cos(x)^4", "-4", "4", context);
    CHECK(roots.complete && roots.roots.size() == 5);
    CHECK(residuals(roots, "sin(x)^2*cos(x)^4", "1e-21", context));
    roots = search("x*exp(x)-1", "0", "1", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(near(roots.roots[0].value, n("0.56714329040978387299996866221035554975", context), "1e-20", context));
    return true;
}

bool domains_and_poles() {
    Context context(budget());
    auto roots = search("ln(x)+x", "0.01", "10", context);
    CHECK(roots.complete && roots.roots.size() == 1);
    CHECK(near(roots.roots[0].value, n("0.56714329040978387299996866221035554975", context), "1e-20", context));
    CHECK(residuals(roots, "ln(x)+x", "1e-21", context));
    auto shallow = isolation(context);
    shallow.maximum_depth = 6;
    roots = take(numeric::search_roots(expr("ln(x)+x", context), take(symbol("x", context)), n("-2", context), n("2", context),
        shallow, refinement(context), std::nullopt, 40, context));
    CHECK(!roots.complete && !roots.unresolved.empty() && roots.roots.size() == 1);
    CHECK(residuals(roots, "ln(x)+x", "1e-21", context));
    roots = search("1/x", "-1", "1", context);
    CHECK(!roots.complete && roots.roots.empty() && !roots.unresolved.empty());
    bool pole_retained = false;
    for (const auto &interval : roots.unresolved) pole_retained = pole_retained || covers(interval, n("0", context), context);
    CHECK(pole_retained);
    roots = search("tan(x)", "1", "2", context);
    CHECK(!roots.complete && roots.roots.empty() && !roots.unresolved.empty());
    roots = search("tan(x)-x", "-5", "5", context);
    CHECK(!roots.complete && roots.roots.size() >= 3);
    CHECK(residuals(roots, "tan(x)-x", "1e-21", context));
    bool negative = false, positive = false;
    for (const auto &point : roots.roots) {
        positive = positive || near(point.value, n("4.49340945790906417530788092728032208222", context), "1e-20", context);
        negative = negative || near(point.value, n("-4.49340945790906417530788092728032208222", context), "1e-20", context);
    }
    CHECK(negative && positive);
    roots = search("1/x+sin(x)", "-10", "10", context);
    CHECK(!roots.complete && !roots.roots.empty());
    CHECK(residuals(roots, "1/x+sin(x)", "1e-21", context));
    roots = search("(x-1)/(x-1)", "0", "2", context);
    CHECK(!roots.complete && roots.roots.empty());
    roots = search("floor(x)-1/2", "0", "1", context);
    CHECK(!roots.complete && roots.roots.empty());
    roots = search("sign(x)-1/2", "-1", "1", context);
    CHECK(!roots.complete && roots.roots.empty());
    return true;
}

bool subdivision_evidence() {
    Context context(budget());
    const auto x = take(symbol("x", context));
    auto policy = isolation(context);
    policy.maximum_depth = 8;
    const auto source = expr("sin(x)-x/100", context);
    const auto lower = n("-10", context), upper = n("10", context);
    const auto isolated = take(numeric::isolate_roots(source, x, lower, upper, policy, 30, context));
    CHECK(isolated.complete && isolated.intervals.size() == 7);
    for (const auto &interval : isolated.intervals) CHECK(interval.unique);
    CHECK(covers(isolated.intervals[3], n("0", context), context));

    policy.maximum_depth = 4;
    const auto partial = take(numeric::search_roots(expr("ln(x)+x", context), x,
        n("-2", context), n("2", context), policy, refinement(context, "1e-18"), std::nullopt, 30, context));
    CHECK(!partial.complete && partial.roots.size() == 1 && !partial.unresolved.empty());
    CHECK(near(partial.roots[0].value, n("0.56714329040978387299996866221", context), "1e-17", context));
    bool hole = false;
    for (const auto &interval : partial.unresolved)
        hole = hole || covers(interval, n("0", context), context);
    CHECK(hole);
    CHECK(residuals(partial, "ln(x)+x", "1e-17", context));

    const auto tangent = take(numeric::search_roots(expr("(exp(x)-2)^2", context), x,
        n("0", context), n("2", context), policy, refinement(context, "1e-18"), std::nullopt, 30, context));
    CHECK(tangent.complete && tangent.roots.size() == 1 && tangent.unresolved.empty());
    CHECK(near(tangent.roots[0].value, n("0.693147180559945309417232121458", context), "1e-17", context));
    CHECK(residuals(tangent, "(exp(x)-2)^2", "1e-17", context));

    policy.maximum_intervals = 3;
    const auto capped = take(numeric::isolate_roots(source, x, lower, upper, policy, 30, context));
    CHECK(!capped.complete && !capped.intervals.empty());
    Context cancelled;
    cancelled.cancel();
    const auto interrupted = numeric::isolate_roots(source, x, lower, upper, policy, 30, cancelled);
    CHECK(!interrupted && interrupted.error().code == ErrorCode::Cancelled);
    Budget tiny = budget(); tiny.max_steps = 0;
    Context exhausted(tiny);
    const auto limited = numeric::isolate_roots(source, x, lower, upper, policy, 30, exhausted);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    return true;
}

bool default_limits() {
    Context context;
    const auto x = take(symbol("x", context)), zero = n("0", context);
    numeric::RootControls controls{n("1e-22", context), zero, zero, zero, {}};
    numeric::RootProblem problem{numeric::RootMethod::Newton, controls,
        take(numeric::scalar_function(expr("x^2-2", context), x, context)),
        take(numeric::scalar_function(expr("2*x", context), x, context)),
        n("1", context), {}, {}, {}};
    const auto root = take(numeric::root(problem, 40, context));
    CHECK(root.stop == numeric::RootStop::ResidualTolerance && root.point && root.iterations > 0);
    CHECK(near(root.point->value, n("1.414213562373095048801688724209698", context), "1e-21", context));
    problem.controls.maximum_iterations = 0;
    const auto stopped = take(numeric::root(problem, 40, context));
    CHECK(stopped.stop == numeric::RootStop::IterationLimit && stopped.point && stopped.iterations == 0);
    CHECK(take(numeric_equal(stopped.point->value, n("1", context), context)));
    CHECK(take(numeric_equal(stopped.point->function_value, n("-1", context), context)));

    numeric::IsolationControls policy{n("1e-5", context)};
    const auto source = expr("sin(x)", context), lower = n("-4", context), upper = n("4", context);
    const auto roots = take(numeric::search_roots(source, x, lower, upper, policy, controls, {}, 40, context));
    CHECK(roots.complete && roots.roots.size() == 3 && roots.unresolved.empty());
    CHECK(near(roots.roots[0].value, n("-3.1415926535897932384626433832795", context), "1e-21", context));
    CHECK(near(roots.roots[1].value, zero, "1e-21", context));
    CHECK(near(roots.roots[2].value, n("3.1415926535897932384626433832795", context), "1e-21", context));
    CHECK(residuals(roots, "sin(x)", "1e-21", context));
    policy.maximum_depth = 0;
    const auto shallow = take(numeric::isolate_roots(source, x, lower, upper, policy, 40, context));
    CHECK(!shallow.complete && shallow.intervals.size() == 1 && !shallow.intervals[0].unique);
    CHECK(covers(shallow.intervals[0], lower, context) && covers(shallow.intervals[0], upper, context));
    return true;
}

bool certificates_and_caps() {
    Context context(budget());
    const auto x = take(symbol("x", context));
    for (const auto *source : {"x^2+1", "exp(x)+1", "-x^2-1", "sin(x)+5", "sin(3)+5", "42", "1e-100", "sin(x)^2+1e-100"}) {
        const auto result = search(source, "-10", "10", context);
        CHECK(result.complete && result.roots.empty() && result.unresolved.empty());
    }
    for (const auto *source : {"0", "x-x", "sin(x)-sin(x)"}) {
        auto policy = isolation(context);
        policy.maximum_depth = 0;
        const auto result = take(numeric::search_roots(expr(source, context), x, n("-1", context), n("1", context),
            policy, refinement(context), std::nullopt, 40, context));
        CHECK(!result.complete && result.roots.empty() && !result.unresolved.empty());
    }
    auto policy = isolation(context);
    policy.maximum_depth = 0;
    const auto unresolved = take(numeric::isolate_roots(expr("sin(100*x)", context), x,
        n("-1", context), n("1", context), policy, 40, context));
    CHECK(!unresolved.complete && unresolved.intervals.size() == 1 && !unresolved.intervals[0].unique);
    CHECK(covers(unresolved.intervals[0], n("0.03141592653589793238", context), context));
    policy = isolation(context);
    policy.maximum_intervals = 0;
    const auto capped = take(numeric::search_roots(expr("sin(x)", context), x, n("-10", context), n("10", context),
        policy, refinement(context), std::nullopt, 40, context));
    CHECK(!capped.complete && !capped.unresolved.empty());
    policy.maximum_intervals = 1;
    const auto one_cell = take(numeric::isolate_roots(expr("sin(x)", context), x,
        n("-10", context), n("10", context), policy, 40, context));
    CHECK(!one_cell.complete);
    bool left = false, right = false;
    for (const auto &interval : one_cell.intervals) {
        left = left || covers(interval, n("-10", context), context);
        right = right || covers(interval, n("10", context), context);
    }
    CHECK(left && right);
    const auto limited = take(numeric::search_roots(expr("(x-1)*(x-2)*(x-3)", context), x,
        n("0", context), n("4", context), isolation(context), refinement(context), 1, 40, context));
    CHECK(!limited.complete && limited.roots.size() == 1 && limited.unresolved.size() == 2);
    const auto none = take(numeric::search_roots(expr("sin(x)", context), x, n("-1", context), n("1", context),
        isolation(context), refinement(context), 0, 40, context));
    CHECK(!none.complete && none.roots.empty() && none.unresolved.size() == 1);
    auto no_iterations = refinement(context);
    no_iterations.maximum_iterations = 0;
    const auto stopped = take(numeric::search_roots(expr("exp(x)-2", context), x,
        n("0", context), n("1", context), isolation(context), no_iterations, std::nullopt, 40, context));
    CHECK(!stopped.complete && stopped.roots.empty() && !stopped.unresolved.empty());
    const auto counted = take(numeric::isolate_roots(expr("exp(x)*(x^3-x)", context), x,
        n("-2", context), n("2", context), isolation(context), 40, context));
    CHECK(counted.complete && counted.intervals.size() == 3);
    for (const auto &interval : counted.intervals) CHECK(interval.unique);
    return true;
}

bool precision_and_failures() {
    Context context(budget());
    const auto x = take(symbol("x", context)), lower = n("0", context), upper = n("1", context);
    auto controls = isolation(context);
    const auto source = expr("exp(x)-1e300", context);
    const auto extreme = take(numeric::search_roots(source, x, n("-100", context), n("1000", context), controls,
        refinement(context, "1e270"), std::nullopt, 80, context));
    CHECK(extreme.complete && extreme.roots.size() == 1);
    CHECK(near(extreme.roots[0].value, n("690.77552789821370520539743640530926228033044658863", context), "1e-28", context));
    CHECK(residuals(extreme, "exp(x)-1e300", "1e270", context));
    auto invalid = numeric::isolate_roots(source, x, upper, lower, controls, 40, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    invalid = numeric::isolate_roots(source, lower, lower, upper, controls, 40, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    invalid = numeric::isolate_roots(take(vector({lower, upper}, context)), x, lower, upper, controls, 40, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    invalid = numeric::isolate_roots(source, x, lower, upper, controls, 0, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    controls.minimum_width = n("0", context);
    invalid = numeric::isolate_roots(source, x, lower, upper, controls, 40, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    controls = isolation(context);
    invalid = numeric::isolate_roots(source, x, lower, take(infinity(InfinitySign::Positive, context)), controls, 40, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    auto bad_refinement = refinement(context);
    bad_refinement.residual_tolerance = n("-1", context);
    const auto bad = numeric::search_roots(n("1", context), x, lower, upper, controls, bad_refinement, 0, 40, context);
    CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
    Budget tiny = budget(); tiny.max_steps = 0;
    Context exhausted(tiny);
    invalid = numeric::isolate_roots(source, x, lower, upper, controls, 40, exhausted);
    CHECK(!invalid && invalid.error().code == ErrorCode::ResourceLimit);
    Budget small_output = budget(); small_output.max_output_nodes = 1;
    Context output_limited(small_output);
    invalid = numeric::isolate_roots(x, x, lower, upper, controls, 40, output_limited);
    CHECK(!invalid && invalid.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    invalid = numeric::isolate_roots(source, x, lower, upper, controls, 40, cancelled);
    CHECK(!invalid && invalid.error().code == ErrorCode::Cancelled);
    NumericalPolicy small_range; small_range.emax = 20; small_range.emin = -20;
    Context range_limited(budget(), small_range);
    invalid = numeric::isolate_roots(expr("exp(x)", context), x, n("100", context), n("101", context), controls, 40, range_limited);
    CHECK(!invalid && invalid.error().code == ErrorCode::NumericalRange);
    return true;
}
} // namespace

int main(int argc, char **argv) try {
    if (argc == 2)
        return std::strcmp(argv[1], "subdivision_evidence") == 0 ? (subdivision_evidence() ? 0 : 1) : 2;
    return polynomials_and_endpoints() && trigonometric_and_mixed() && domains_and_poles() &&
        subdivision_evidence() && default_limits() && certificates_and_caps() && precision_and_failures() ? 0 : 1;
} catch (const lmcas::Failure &failure) {
    std::fprintf(stderr, "unexpected failure: %s\n", failure.message);
    return 1;
}
