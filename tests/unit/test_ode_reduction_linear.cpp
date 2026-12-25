#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/ode.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::take;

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

static int rational_normal_forms() {
    Context setup;
    const auto x = expr("x", setup), zero = expr("0", setup), one = expr("1", setup);
    // P has an ordinary zero at the initial point in the middle example.
    for (const auto &sample : {std::make_pair("-x^2-1", "exp(x^2/2)"),
                               std::make_pair("-x^2-3", "x*exp(x^2/2)"),
                               std::make_pair("-x^2-5", "(x^2+1/2)*exp(x^2/2)")}) {
        const auto q = expr(sample.first, setup);
        const auto solved = take(ode::linear_equation({one, zero, q}, zero, x, setup, zero));
        CHECK(solved && solved->basis.size() == 2);
        Context region({}, {}, take(Assumptions::create(solved->conditions, setup)));
        CHECK(equal(solved->basis.front(), sample.second, region));
        const auto at = take(rule(x, zero, region));
        const auto value = [&](const Expression &f) {
            return take(semantics::simplify(take(substitute(f, at, region)), region)).expression();
        };
        const auto &u = solved->basis[0], &v = solved->basis[1];
        const auto du = take(calculus::differentiate(u, x, region)).expression();
        const auto dv = take(calculus::differentiate(v, x, region)).expression();
        CHECK(equal(take(subtract(take(multiply(value(u), value(dv), region)),
            take(multiply(value(v), value(du), region)), region)), "1", region));
        const auto ddv = take(calculus::differentiate(dv, x, region)).expression();
        CHECK(equal(value(take(add(ddv, take(multiply(q, v, region)), region))), "0", region));
    }

    const auto gauged = take(ode::linear_equation({one, expr("2*x", setup), zero}, zero, x, setup));
    CHECK(gauged && gauged->basis.size() == 2);
    Context regular({}, {}, take(Assumptions::create(gauged->conditions, setup)));
    CHECK(equal(gauged->basis.front(), "1", regular));

    for (const auto *q : {"-1-2/(x-1)", "-2/(x-1)^2", "-1/(x-1)^4", "3/(x-1)^4-1/(x-1)^6"}) {
        const auto family = take(ode::linear_equation({one, zero, expr(q, setup)}, zero, x, setup));
        CHECK(family && family->basis.size() == 2);
        Context region({}, {}, take(Assumptions::create(family->conditions, setup)));
        CHECK(take(semantics::query(expr("x-1", setup), Property::Nonzero, region)).verdict() == Verdict::Proven);
        CHECK(take(semantics::query(expr("x-1", setup), Property::Positive, region)).verdict() == Verdict::Undetermined);
    }
    // A double pole at each conjugate root, with discriminant -9 modulo x^2+1.
    const auto pair = take(ode::linear_equation({one, zero, expr("(1-2*x^2)/(x^2+1)^2", setup)}, zero, x, setup));
    CHECK(pair && pair->basis.size() == 2);
    const auto hole = expr("x-1", setup);
    CHECK(!take(ode::linear_equation({hole, zero, expr("-(x-1)*(x^2+1)", setup)}, zero, x, setup, one)));
    for (const auto *q : {"1/(x-1)^3", "1/x", "-x^2-2", "-x^4-2*x-1"})
        CHECK(!take(ode::linear_equation({one, zero, expr(q, setup)}, zero, x, setup)));
    return 0;
}

static int quadratic_riccati() {
    Context setup;
    const auto x = expr("x", setup), zero = expr("0", setup), one = expr("1", setup);
    // v = sqrt(|x|) gives exp(+/- 2 sqrt(x)) on the right and a
    // circular pair on the left, both with amplitude |x|^(1/4).
    const auto q = expr("3/(16*x^2)-1/x", setup);
    const auto solved = take(ode::linear_equation({one, zero, q}, zero, x, setup));
    CHECK(solved && solved->basis.size() == 2);
    for (const auto &point : {one, take(integer(-1, setup))}) {
        const auto at = take(rule(x, point, setup));
        const auto conditions = take(semantics::specialize_conditions(solved->conditions, at, setup));
        Context region({}, {}, take(Assumptions::create(conditions, setup)));
        const auto value = [&](const Expression &f) {
            return take(semantics::simplify(take(substitute(f, at, region)), region)).expression();
        };
        const auto u = value(solved->basis[0]), v = value(solved->basis[1]);
        const bool negative = point.number_properties()->signbit;
        CHECK(equal(u, negative ? "cos(-2)" : "cosh(2)", region));
        CHECK(equal(v, negative ? "sin(-2)" : "sinh(2)", region));
    }
    CHECK(!take(ode::linear_equation({one, zero, q}, zero, x, setup, zero)));

    // v = (x-1)/sqrt(x) vanishes at the regular initial point.
    const auto crossing = take(ode::linear_equation({one, zero, expr("-5/(16*x^2)-1/(4*x)", setup)},
        zero, x, setup, one));
    CHECK(crossing && crossing->basis.size() == 2);
    const auto at = take(rule(x, one, setup));
    const auto local = semantics::specialize_conditions(crossing->conditions, at, setup);
    CHECK(local);
    for (const auto *coefficient : {"3/(16*x^2)-1/x^3", "-x-5/(16*x^2)", "1/(x-1)^4", "1/(x^2+1)^2"}) {
        const auto family = take(ode::linear_equation({one, zero, expr(coefficient, setup)}, zero, x, setup));
        CHECK(family && family->basis.size() == 2);
    }
    return 0;
}

static std::optional<Expression> orbit_root(const Expression &value) {
    if (value.function() == Function::RootOf) return value;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (auto root = orbit_root(take(value.child(i)))) return root;
    return std::nullopt;
}

static int finite_riccati() {
    Context setup;
    const auto x = expr("x", setup), zero = expr("0", setup), one = expr("1", setup), two = expr("2", setup);
    const auto at = take(rule(x, two, setup));
    // Schwarz triangles (2,3,m). Check the Riccati flow on the whole
    // returned orbit at x=2, without choosing a numerical ordering of roots.
    for (const auto &sample : {std::make_pair("3/(16*x^2)+2/(9*(x-1)^2)-3/(16*x*(x-1))", 4),
                               std::make_pair("3/(16*x^2)+2/(9*(x-1)^2)-101/(576*x*(x-1))", 6),
                               std::make_pair("3/(16*x^2)+2/(9*(x-1)^2)-611/(3600*x*(x-1))", 12)}) {
        const auto q = expr(sample.first, setup);
        const auto family = take(ode::linear_equation({one, zero, q}, zero, x, setup));
        CHECK(family && family->basis.size() == 2);
        const auto root = orbit_root(family->basis.front());
        const auto n = sample.second;
        CHECK(root && root->child_count() == static_cast<std::size_t>(n + 1));
        for (const auto &point : {zero, one}) {
            const auto invalid = semantics::specialize_conditions(family->conditions, take(rule(x, point, setup)), setup);
            CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
        }
        const auto value = [&](const Expression &f) {
            return take(semantics::simplify(take(substitute(f, at, setup)), setup)).expression();
        };
        const auto mul = [&](const Expression &u, const Expression &v) { return take(multiply(u, v, setup)); };
        const auto sum = [&](const Expression &u, const Expression &v) { return take(add(u, v, setup)); };
        // t=x(x-1)u'/u satisfies 2t'=3t-t^2-4q(2). Thus
        // 2Q_x+(3t-t^2-4q)Q_t = (3n+c[n-1]-nt)Q.
        std::vector<Expression> c, dc;
        for (int i = 1; i <= n; ++i) {
            const auto term = take(root->child(i));
            c.push_back(value(term));
            dc.push_back(value(take(calculus::differentiate(term, x, setup)).expression()));
        }
        c.push_back(one);
        const auto ar = mul(test::number(-4, setup), value(q));
        for (int i = 0; i < n; ++i) {
            auto lhs = sum(mul(two, dc[i]), mul(mul(ar, test::number(i + 1, setup)), c[i + 1]));
            if (i) lhs = sum(lhs, mul(test::number(n - i + 1, setup), c[i - 1]));
            const auto rhs = mul(sum(test::number(3 * (n - i), setup), c[n - 1]), c[i]);
            CHECK(equal(take(subtract(lhs, rhs, setup)), "0", setup));
        }
    }
    // Exponent difference 2/3 at infinity gives the factor P=x-3/4.
    const auto q = expr("3/(16*x^2)+2/(9*(x-1)^2)-13/(48*x*(x-1))", setup);
    const auto point = expr("3/4", setup);
    const auto crossing = take(ode::linear_equation({one, zero, q}, zero, x, setup, point));
    CHECK(crossing && crossing->basis.size() == 2);
    CHECK(semantics::specialize_conditions(crossing->conditions, take(rule(x, point, setup)), setup));
    // (2,3,7) is hyperbolic, not another finite triangle.
    CHECK(!take(ode::linear_equation({one, zero, expr("3/(16*x^2)+2/(9*(x-1)^2)-1163/(7056*x*(x-1))", setup)},
        zero, x, setup)));
    return 0;
}

static int boundary_data() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto b = expr("b", context);
    const auto family = take(ode::linear_equation({one, zero, expr("4", context)}, zero, x, context));
    CHECK(family);
    const auto left = take(ode::fit_initial_conditions(*family, x, zero, {one}, context));
    CHECK(left && std::holds_alternative<ode::LinearFamily>(*left));
    const auto &line = std::get<ode::LinearFamily>(*left);
    const auto end = expr("pi/2", context);
    const auto right = take(ode::fit_initial_conditions(line, x, end, {b}, context));
    CHECK(right && std::holds_alternative<ode::LinearFamily>(*right));
    const auto &free = std::get<ode::LinearFamily>(*right);
    CHECK(free.basis.size() == 1);
    const auto invalid = semantics::specialize_conditions(free.conditions, take(rule(b, zero, context)), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    const auto valid = take(semantics::specialize_conditions(free.conditions, take(rule(b, expr("-1", context), context)), context));
    Context region({}, {}, take(Assumptions::create(valid, context)));
    CHECK(equal(free.particular, "cos(2*x)", region));
    CHECK(equal(free.basis.front(), "sin(2*x)", region));
    const auto conflict = take(ode::fit_initial_conditions(line, x, end, {one}, context));
    CHECK(conflict && std::holds_alternative<ode::InconsistentInitialData>(*conflict));
    const auto fixed = take(ode::fit_initial_conditions(line, x, expr("pi/4", context), {one}, context));
    CHECK(fixed && std::holds_alternative<ode::LinearFamily>(*fixed));
    const auto &unique = std::get<ode::LinearFamily>(*fixed);
    CHECK(unique.basis.empty() && equal(unique.particular, "cos(2*x)+sin(2*x)", region));
    return 0;
}

static int resonant_initial_data() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context);
    const auto family = take(ode::linear_equation({expr("1", context), a}, expr("3", context), x, context));
    CHECK(family);
    const auto fit = take(ode::fit_initial_conditions(*family, x, expr("0", context), {expr("2", context)}, context));
    CHECK(fit && std::holds_alternative<ode::LinearFamily>(*fit));
    const auto &curve = std::get<ode::LinearFamily>(*fit);
    CHECK(curve.basis.empty());
    for (const auto &sample : {std::make_pair("0", "2+3*x"), std::make_pair("-1", "5*exp(x)-3")}) {
        const auto bind = take(rule(a, expr(sample.first, context), context));
        Context region({}, {}, take(Assumptions::create(
            take(semantics::specialize_conditions(curve.conditions, bind, context)), context)));
        const auto value = take(semantics::simplify(take(substitute(curve.particular, bind, region)), region));
        CHECK(equal(value.expression(), sample.second, region));
    }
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
    CHECK(regular->extensions.size() == 1);
    const auto &extension = regular->extensions.front();
    Context through({}, {}, take(Assumptions::create(extension.conditions, setup)));
    CHECK(equal(extension.value, "a*x", through));
    CHECK(take(semantics::query(expr("ln(x)", setup), Property::Nonzero, through)).verdict() == Verdict::Undetermined);
    const auto automatic = take(ode::fit_initial_conditions(*regular, x, one, {a}, setup));
    CHECK(automatic && std::holds_alternative<ode::LinearFamily>(*automatic));
    CHECK(std::get<ode::LinearFamily>(*automatic).basis.empty());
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

    const auto zero = expr("0", setup);
    for (const auto &point : {zero, one}) {
        const auto distance = take(subtract(x, point, setup));
        const auto family = take(ode::linear_equation({distance, expr("-1", setup)}, zero, x, setup, point));
        CHECK(family && family->basis.size() == 1);
        Context crossing_region({}, {}, take(Assumptions::create(family->conditions, setup)));
        CHECK(take(semantics::query(distance, Property::Nonzero, crossing_region)).verdict() == Verdict::Undetermined);
        const auto free = take(ode::fit_initial_conditions(*family, x, point, {zero}, setup));
        CHECK(free && std::holds_alternative<ode::LinearFamily>(*free));
        CHECK(std::get<ode::LinearFamily>(*free).basis.size() == 1);
        const auto fixed = take(ode::fit_initial_conditions(*family, x, point, {zero, expr("3", setup)}, setup));
        CHECK(fixed && std::holds_alternative<ode::LinearFamily>(*fixed));
        const auto &line = std::get<ode::LinearFamily>(*fixed);
        CHECK(line.basis.empty());
        CHECK(equal(line.particular, same_structure(point, zero) ? "3*x" : "3*(x-1)", crossing_region));
        const auto conflict = take(ode::fit_initial_conditions(*family, x, point, {one}, setup));
        CHECK(conflict && std::holds_alternative<ode::InconsistentInitialData>(*conflict));
    }
    const auto quadratic = take(ode::linear_equation({x, expr("-2", setup)}, zero, x, setup, zero));
    CHECK(quadratic);
    const auto jet = take(ode::fit_initial_conditions(*quadratic, x, zero, {zero, zero, expr("4", setup)}, setup));
    CHECK(jet && std::holds_alternative<ode::LinearFamily>(*jet));
    CHECK(equal(std::get<ode::LinearFamily>(*jet).particular, "2*x^2", setup));
    const auto two = expr("2", setup);
    const auto shifted = take(ode::linear_equation({expr("2*x-4", setup), expr("-4", setup)},
        zero, x, setup, two));
    CHECK(shifted && shifted->basis.size() == 1);
    const auto translated = take(ode::fit_initial_conditions(*shifted, x, two, {zero, zero, expr("4", setup)}, setup));
    CHECK(translated && std::holds_alternative<ode::LinearFamily>(*translated));
    const auto &parabola = std::get<ode::LinearFamily>(*translated);
    Context region({}, {}, take(Assumptions::create(parabola.conditions, setup)));
    CHECK(parabola.basis.empty() && equal(parabola.particular, "2*(x-2)^2", region));
    const auto impossible = take(ode::fit_initial_conditions(*shifted, x, two, {zero, one}, setup));
    CHECK(impossible && std::holds_alternative<ode::InconsistentInitialData>(*impossible));
    const auto forced = take(ode::linear_equation({x, expr("-1", setup)}, expr("x^2", setup), x, setup, zero));
    CHECK(forced && forced->basis.size() == 1);
    const auto forced_fit = take(ode::fit_initial_conditions(*forced, x, zero, {zero, one}, setup));
    CHECK(forced_fit && std::holds_alternative<ode::LinearFamily>(*forced_fit));
    CHECK(equal(std::get<ode::LinearFamily>(*forced_fit).particular, "x+x^2", setup));
    const auto euler = take(ode::linear_equation({expr("x^2", setup), expr("-2*x", setup), expr("2", setup)},
        zero, x, setup, zero));
    CHECK(euler && euler->basis.size() == 2);
    const auto partial = take(ode::fit_initial_conditions(*euler, x, zero, {zero, one}, setup));
    CHECK(partial && std::holds_alternative<ode::LinearFamily>(*partial));
    const auto &remaining = std::get<ode::LinearFamily>(*partial);
    CHECK(remaining.basis.size() == 1 && equal(remaining.basis.front(), "x^2", setup));
    CHECK(equal(remaining.particular, "x", setup));
    return 0;
}

int unit_test_ode_reduction_linear(int, char **) {
    try {
        CHECK(euler_forcing() == 0);
        CHECK(weighted_equations() == 0);
        CHECK(rational_normal_forms() == 0);
        CHECK(quadratic_riccati() == 0);
        CHECK(finite_riccati() == 0);
        CHECK(boundary_data() == 0);
        CHECK(resonant_initial_data() == 0);
        CHECK(first_order_crossing() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
