#include <lmcas/ode.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static bool equal(const Expression &value, const char *expected, Context &context) {
    const auto proof = take(semantics::equivalent(value, expr(expected, context), context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}

static int euler_forcing() {
    Context setup;
    const auto x = expr("x", setup), one = expr("1", setup), minus = expr("-1", setup);
    const auto family = take(ode::euler_equation({one, minus, one}, x, x, setup));
    CHECK(family && family->basis.size() == 2);
    Context region({}, {}, take(Assumptions::create(family->conditions, setup)));
    CHECK(take(semantics::query(x, Property::Nonzero, region)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(x, Property::Positive, region)).verdict() == Verdict::Undetermined);
    CHECK(equal(family->particular, "x*ln(abs(x))^2/2", region));
    CHECK(equal(family->basis[0], "x", region));
    CHECK(equal(family->basis[1], "x*ln(abs(x))", region));

    const auto logarithmic = take(ode::linear_equation({expr("x^2", setup), expr("-x", setup), one},
        expr("x*ln(x)", setup), x, setup));
    CHECK(logarithmic);
    Context positive({}, {}, take(Assumptions::create(logarithmic->conditions, setup)));
    CHECK(take(semantics::query(x, Property::Positive, positive)).verdict() == Verdict::Proven);
    CHECK(equal(logarithmic->particular, "x*ln(x)^3/6", positive));

    const auto oscillatory = take(ode::euler_equation({one, one, one},
        expr("sin(ln(abs(x)))", setup), x, setup));
    CHECK(oscillatory);
    CHECK(equal(oscillatory->particular, "-ln(abs(x))*cos(ln(abs(x)))/2", region));
    const auto reciprocal = take(ode::euler_equation({one, expr("3", setup), one},
        expr("1/x", setup), x, setup));
    CHECK(reciprocal);
    CHECK(equal(reciprocal->particular, "ln(abs(x))^2/(2*x)", region));
    return 0;
}

static int weighted_equations() {
    Context setup;
    const auto x = expr("x", setup), two = expr("2", setup), zero = expr("0", setup);
    const auto family = take(ode::linear_equation({x, two, expr("-x", setup)}, expr("sin(x)", setup), x, setup));
    CHECK(family && family->basis.size() == 2);
    Context region({}, {}, take(Assumptions::create(family->conditions, setup)));
    CHECK(take(semantics::query(x, Property::Nonzero, region)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(x, Property::Positive, region)).verdict() == Verdict::Undetermined);
    CHECK(equal(family->particular, "-sin(x)/(2*x)", region));
    const auto first = equal(family->basis[0], "exp(x)/x", region) ? 0 : 1;
    CHECK(equal(family->basis[first], "exp(x)/x", region));
    CHECK(equal(family->basis[1-first], "exp(-x)/x", region));

    const auto shifted = take(ode::linear_equation({expr("x+1", setup), two, zero},
        expr("6*x", setup), x, setup));
    CHECK(shifted && shifted->basis.size() == 2);
    Context local({}, {}, take(Assumptions::create(shifted->conditions, setup)));
    CHECK(take(semantics::query(expr("x+1", setup), Property::Nonzero, local)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(x, Property::Nonzero, local)).verdict() == Verdict::Undetermined);
    CHECK(equal(shifted->particular, "x^3/(x+1)", local));
    CHECK(!take(ode::linear_equation({expr("1", setup), zero, x}, zero, x, setup)));
    return 0;
}

static int first_order_crossing() {
    Context setup;
    const auto x = expr("x", setup), a = expr("a", setup), one = expr("1", setup);
    const std::vector<Expression> coefficients{expr("x*ln(x)", setup), one};
    const auto forcing = expr("a*x*(ln(x)+1)", setup);
    const auto regular = take(ode::linear_equation(coefficients, forcing, x, setup));
    CHECK(regular && regular->basis.size() == 1);
    Context punctured({}, {}, take(Assumptions::create(regular->conditions, setup)));
    CHECK(take(semantics::query(expr("ln(x)", setup), Property::Nonzero, punctured)).verdict() == Verdict::Proven);
    CHECK(equal(regular->basis.front(), "1/ln(x)", punctured));
    CHECK(equal(regular->particular, "a*x", punctured));
    const auto crossing = take(ode::linear_equation(coefficients, forcing, x, setup, one));
    CHECK(crossing && crossing->basis.empty());
    Context local({}, {}, take(Assumptions::create(crossing->conditions, setup)));
    CHECK(take(semantics::query(x, Property::Positive, local)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(a, Property::Real, local)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(expr("ln(x)", setup), Property::Nonzero, local)).verdict() == Verdict::Undetermined);
    CHECK(equal(crossing->particular, "a*x", local));
    const auto fit = take(ode::fit_initial_conditions(*crossing, x, one, {a}, setup));
    CHECK(fit && std::holds_alternative<ode::LinearFamily>(*fit));
    const auto bad = take(ode::fit_initial_conditions(*crossing, x, one, {expr("a+1", setup)}, setup));
    CHECK(bad && std::holds_alternative<ode::InconsistentInitialData>(*bad));
    return 0;
}

int main() {
    try {
        CHECK(euler_forcing() == 0);
        CHECK(weighted_equations() == 0);
        CHECK(first_order_crossing() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
