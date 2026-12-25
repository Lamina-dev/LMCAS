#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <string>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/equivalence.hpp"

using namespace lmcas;
using namespace lmcas::analysis;
using test::equal;
using test::expr;
using test::take;

static bool positive_infinity(const Expression &value) {
    const auto properties = value.number_properties();
    return properties && !properties->finite && !properties->signbit;
}

static int radii() {
    Context context;
    const auto n = expr("n", context), x = expr("x", context), one = expr("1", context);
    for (const auto &coefficients : std::vector<std::vector<Expression>>{
        {one}, {one, one, one}, {one, expr("2", context), expr("4", context)},
        {one, expr("1/2", context), expr("1/6", context)},
        {expr("a", context), expr("complex(1,2)", context)}}) {
        const auto result = take(convergence_radius(coefficients, x, context));
        CHECK(result && result->conditions.empty() && positive_infinity(result->value));
    }
    const char *coefficients[]{"0", "7", "n", "n^3", "n^(-2)", "2^n", "(-3)^n", "(1/2)^n"};
    const char *expected[]{nullptr, "1", "1", "1", "1", "1/2", "1/3", "2"};
    for (std::size_t i = 0; i < 8; ++i) {
        const auto result = take(convergence_radius(expr(coefficients[i], context), n, context));
        CHECK(result && result->conditions.empty());
        CHECK(expected[i] ? equal(result->value, expr(expected[i], context), context) : positive_infinity(result->value));
    }
    // Cauchy-Hadamard: |r^n|^(1/n) = |r| for every positive integer n.
    for (int ratio = -7; ratio <= 7; ++ratio) {
        if (!ratio) continue;
        const auto base = take(integer(ratio, context));
        const auto result = take(convergence_radius(take(power(base, n, context)), n, context));
        CHECK(result);
        CHECK(equal(result->value, take(rational(one, take(integer(ratio < 0 ? -ratio : ratio, context)), context)), context));
    }
    const auto parameter = take(convergence_radius(expr("q^n", context), n, context));
    CHECK(parameter && !parameter->conditions.empty());
    for (const auto &condition : parameter->conditions)
        CHECK(!same_structure(condition.subject, n));
    const auto complex_power = take(convergence_radius(expr("n^complex(2,3)", context), n, context));
    CHECK(complex_power && equal(complex_power->value, one, context));
    const auto complex_ratio = take(convergence_radius(expr("complex(3,4)^n", context), n, context));
    CHECK(complex_ratio && equal(complex_ratio->value, expr("1/5", context), context));
    for (const double zero : {0.0, -0.0}) {
        const auto result = take(convergence_radius(take(import_binary64(zero, context)), n, context));
        CHECK(result && positive_infinity(result->value));
    }
    for (const auto &sample : {std::pair{"(2*n/(n+3))^n", "1/2"}, std::pair{"n^n", "0"},
                               std::pair{"3^n*((n+2)/(5*n))^n", "5/3"},
                               std::pair{"((-n)/(2*n+1))^(3*n-1)", "8"}}) {
        const auto result = take(convergence_radius(expr(sample.first, context), n, context));
        CHECK(result && result->conditions.empty() && equal(result->value, expr(sample.second, context), context));
    }
    const auto entire = take(convergence_radius(expr("(1/n)^n", context), n, context));
    CHECK(entire && entire->conditions.empty() && positive_infinity(entire->value));
    CHECK(!take(convergence_radius(expr("sin(n)", context), n, context)));
    return 0;
}

static int convergence_families() {
    struct Sample { const char *term; bool converges; ConvergenceMethod method; };
    const Sample samples[]{
        {"(1/2)^n", true, ConvergenceMethod::Geometric},
        {"(-1/2)^n", true, ConvergenceMethod::Geometric},
        {"2^n", false, ConvergenceMethod::Geometric},
        {"(-1)^n", false, ConvergenceMethod::Geometric},
        {"complex(1/2,1/2)^n", true, ConvergenceMethod::Geometric},
        {"3/(-2)^n", true, ConvergenceMethod::Geometric},
        {"(-1)^n/n", true, ConvergenceMethod::Leibniz},
        {"(-1)^n/(n+2)", true, ConvergenceMethod::Leibniz},
        {"(-1)^(n+1)*n^(-1/2)", true, ConvergenceMethod::Leibniz},
        {"7/((-1)^(3*n-1)*n)", true, ConvergenceMethod::Leibniz},
        {"(-1)^(n^2)/(n-2)", true, ConvergenceMethod::Leibniz},
        {"(-1)^n/(n*ln(n))", true, ConvergenceMethod::Leibniz},
        {"1/(n*ln(n))", false, ConvergenceMethod::Power},
        {"1/(n*ln(n)^2)", true, ConvergenceMethod::Power},
        {"(3/4)^n/n", true, ConvergenceMethod::Ratio},
        {"(-1)^n*n/(n+1)", false, ConvergenceMethod::Term},
        {"(-1)^n*n^(1/2)", false, ConvergenceMethod::Term},
        {"(-1)^n*(-1)^n/n", false, ConvergenceMethod::Power},
        {"(-1)^(n^2+n)/n", false, ConvergenceMethod::Power},
        {"n^(-2)", true, ConvergenceMethod::Power},
        {"n^(-1)", false, ConvergenceMethod::Power},
        {"n^(-1/2)", false, ConvergenceMethod::Power},
        {"7*n^(-3)", true, ConvergenceMethod::Power},
        {"1/(3*n^2)", true, ConvergenceMethod::Power},
        {"(n^2)^(-1)", true, ConvergenceMethod::Power},
        {"n*n^(-3)", true, ConvergenceMethod::Power},
        {"complex(2,3)*n^(-2)", true, ConvergenceMethod::Power},
        {"0*n^(-1)", true, ConvergenceMethod::Term},
        {"0", true, ConvergenceMethod::Term},
        {"1", false, ConvergenceMethod::Power},
        {"(n/(2*n+1))^n", true, ConvergenceMethod::Root},
        {"((-n)/(2*n+1))^n", true, ConvergenceMethod::Root},
        {"((3*n+2)/(n+1))^n", false, ConvergenceMethod::Root},
        {"1/(n^2+3)", true, ConvergenceMethod::Raabe},
        {"1/sqrt(n+1)", false, ConvergenceMethod::Raabe},
        {"1/(n+2)", false, ConvergenceMethod::Comparison},
        {"1/(n*ln(n)*ln(ln(n)))", false, ConvergenceMethod::Comparison},
        {"1/(n*ln(n)*ln(ln(n))^2)", true, ConvergenceMethod::Comparison},
        {"exp(-n^2)", true, ConvergenceMethod::Ratio},
        {"exp(n^2)", false, ConvergenceMethod::Ratio}
    };
    for (const auto &sample : samples) {
        Context context;
        const auto result = take(convergence_test(expr(sample.term, context), expr("n", context), context));
        CHECK(result && result->conditions.empty());
        CHECK(result->verdict == (sample.converges ? ConvergenceVerdict::Convergent : ConvergenceVerdict::Divergent));
        CHECK(result->method == sample.method);
    }
    Context context;
    const auto n = expr("n", context);
    CHECK(!take(convergence_test(expr("sin(n)", context), n, context)));
    const auto p = expr("p", context);
    auto range = take(convergence_interval(expr("1/(n*ln(n)^(2*p))", context), n, p, context));
    CHECK(range && range->conditions.empty());
    CHECK(same_structure(range->interval, expr("interval(1/2,infinity(1),0,0)", context)));
    range = take(convergence_interval(expr("(1-p)^n/(n*2^n)", context), n, p, context));
    CHECK(range && range->conditions.empty());
    CHECK(same_structure(range->interval, expr("interval(-1,3,0,1)", context)));
    CHECK(same_structure(range->absolute, expr("interval(-1,3,0,0)", context)));
    // The amplitude tends to zero, but an uncancelled harmonic part remains.
    CHECK(!take(convergence_test(expr("(-1)^n*(1+(-1)^n)/n", context), n, context)));
    CHECK(!take(convergence_test(expr("(-1)^(n/2)/n", context), n, context)));
    const auto parameter = take(convergence_test(expr("a/n", context), n, context));
    CHECK(parameter && parameter->verdict == ConvergenceVerdict::Divergent);
    CHECK(!parameter->conditions.empty());
    for (const auto &condition : parameter->conditions)
        CHECK(!same_structure(condition.subject, n));
    return 0;
}

static int tail_estimates() {
    Context context;
    const auto n = expr("n", context), one = expr("1", context);
    struct Sample { const char *term; int first; std::size_t order; const char *sum; const char *error; };
    const Sample samples[]{
        {"1/n^2", 2, 0, "5/8", "1/48"},
        {"n^(-2)", 2, 2, "619/960", "1/5376"},
        {"-3/(2*n+1)^3", 1, 1, "-17/108", "2/729"},
        {"1/n^2-1/(n+1)^2", 1, 1, "49/48", "11/320"},
        {"exp(-n)", 0, 1, "19/12", "1/720"}
    };
    for (const auto &sample : samples) {
        const auto result = take(euler_maclaurin(expr(sample.term, context), n,
            take(integer(sample.first, context)), sample.order, context));
        CHECK(result && result->conditions.empty());
        CHECK(equal(result->value, expr(sample.sum, context), context));
        CHECK(equal(result->error, expr(sample.error, context), context));
    }
    const auto generic = take(euler_maclaurin(expr("n^(-p)", context), n, one, 0, context));
    CHECK(generic && !generic->conditions.empty());
    CHECK(!take(euler_maclaurin(expr("1/n", context), n, one, 1, context)));
    CHECK(!take(euler_maclaurin(expr("sin(n)/n", context), n, one, 1, context)));
    const auto pole = euler_maclaurin(expr("1/(n-1)^2", context), n, one, 1, context);
    CHECK(!pole && pole.error().code == ErrorCode::Domain);
    return 0;
}

static int exact_boundaries() {
    Context context;
    const auto n = expr("n", context), one = expr("1", context);
    const auto denominator = take(exact("1" + std::string(400, '0'), context));
    const auto epsilon = take(rational(one, denominator, context));
    const auto below = take(subtract(expr("-1", context), epsilon, context));
    const auto above = take(add(expr("-1", context), epsilon, context));
    for (const auto &exponent : {below, above}) {
        const auto result = take(convergence_test(take(power(n, exponent, context)), n, context));
        CHECK(result);
        CHECK(result->verdict == (same_structure(exponent, below) ? ConvergenceVerdict::Convergent : ConvergenceVerdict::Divergent));
    }
    for (const auto &exponent : {epsilon, take(negate(epsilon, context))}) {
        const auto term = take(multiply(expr("(-1)^n", context), take(power(n, exponent, context)), context));
        const auto result = take(convergence_test(term, n, context));
        CHECK(result && result->conditions.empty());
        CHECK(result->verdict == (same_structure(exponent, epsilon)
            ? ConvergenceVerdict::Divergent : ConvergenceVerdict::Convergent));
    }
    const auto inside = take(subtract(one, epsilon, context)), outside = take(add(one, epsilon, context));
    for (const auto &base : {inside, outside}) {
        const auto result = take(convergence_test(take(power(base, n, context)), n, context));
        CHECK(result);
        CHECK(result->verdict == (same_structure(base, inside) ? ConvergenceVerdict::Convergent : ConvergenceVerdict::Divergent));
    }
    for (const double base : {-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0}) {
        const auto result = take(convergence_test(take(power(take(import_binary64(base, context)), n, context)), n, context));
        CHECK(result);
        CHECK(result->verdict == (base > -1 && base < 1 ? ConvergenceVerdict::Convergent : ConvergenceVerdict::Divergent));
    }
    for (const double exponent : {-2.0, -1.0, -0.5}) {
        const auto result = take(convergence_test(take(power(n, take(import_binary64(exponent, context)), context)), n, context));
        CHECK(result);
        CHECK(result->verdict == (exponent < -1 ? ConvergenceVerdict::Convergent : ConvergenceVerdict::Divergent));
    }
    return 0;
}

static int contracts() {
    Context setup;
    const auto n = expr("n", setup), one = expr("1", setup), term = expr("n^(-2)", setup);
    Context context;
    const auto empty = convergence_radius(std::vector<Expression>{}, n, context);
    CHECK(!empty && empty.error().code == ErrorCode::InvalidArgument);
    const auto dependent = convergence_radius(std::vector<Expression>{one, n}, n, context);
    CHECK(!dependent && dependent.error().code == ErrorCode::InvalidArgument);
    const auto bad_variable = convergence_test(term, one, context);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    const auto infinite = convergence_radius(std::vector<Expression>{take(infinity(InfinitySign::Positive, setup))}, n, context);
    CHECK(!infinite && infinite.error().code == ErrorCode::Domain);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = convergence_test(term, n, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto radius_stopped = convergence_radius(term, n, cancelled);
    CHECK(!radius_stopped && radius_stopped.error().code == ErrorCode::Cancelled);
    Context limited(test::step_budget(1));
    const auto exhausted = convergence_test(term, n, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    const auto assumptions = take(Assumptions::create({{n, semantics::Property::Positive, false}}, setup));
    Context bound({}, {}, assumptions);
    const auto independent_tail = take(convergence_test(term, n, bound));
    CHECK(independent_tail && independent_tail->conditions.empty());
    CHECK(take(semantics::query(n, semantics::Property::Positive, bound)).verdict() == semantics::Verdict::Disproven);
    return 0;
}

int unit_test_series_convergence(int, char **) {
    try {
        CHECK(radii() == 0);
        CHECK(convergence_families() == 0);
        CHECK(tail_estimates() == 0);
        CHECK(exact_boundaries() == 0);
        CHECK(contracts() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
