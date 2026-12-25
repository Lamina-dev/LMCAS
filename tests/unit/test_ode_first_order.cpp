#include <lmcas/ode_first_order.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/ode.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::ode::at;
using test::ode::equal;
using test::take;

static Budget budget() {
    Budget result;
    result.max_steps = 200'000'000;
    return result;
}
static Expression derivative(const Expression &value, const Expression &variable, Context &context) {
    auto result = take(calculus::differentiate(value, variable, context));
    if (result.kind() != semantics::ResultKind::Value || !result.conditions().empty())
        throw Failure{ErrorCode::InternalInvariant, "expected a derivative on the solution region"};
    return result.expression();
}
static int verify(const ode::FirstIntegral &family, const Expression &rhs,
                  const Expression &x, const Expression &y, const char *expected = nullptr) {
    Context setup;
    const auto assumptions = take(Assumptions::create(family.conditions, setup));
    Context context(budget(), {}, assumptions);
    const auto dx = derivative(family.value, x, context), dy = derivative(family.value, y, context);
    CHECK(equal(take(add(dx, take(multiply(rhs, dy, context)), context)), expr("0", context), context));
    CHECK(take(semantics::query(family.value, Property::Real, context)).verdict() == Verdict::Proven);
    if (expected) CHECK(equal(family.value, expr(expected, context), context));
    return 0;
}
static int verify_potential(const ode::FirstIntegral &family, const Expression &m, const Expression &n,
                            const Expression &x, const Expression &y, const char *expected) {
    Context setup;
    const auto assumptions = take(Assumptions::create(family.conditions, setup));
    Context context(budget(), {}, assumptions);
    CHECK(equal(derivative(family.value, x, context), m, context));
    CHECK(equal(derivative(family.value, y, context), n, context));
    CHECK(equal(family.value, expr(expected, context), context));
    return 0;
}

static int separable_families() {
    struct Sample { const char *rhs; const char *expected; };
    const Sample samples[] = {
        {"x/y", "(y^2-x^2)/2"},
        {"x*y", "ln(abs(y))-x^2/2"},
        {"y/x", "ln(abs(y))-ln(abs(x))"},
        {"0", "y"}, {"3", "y-3*x"}, {"x", "y-x^2/2"},
        {"y", "ln(abs(y))-x"}, {"y^(-2)", "y^3/3-x"},
        {"x^300", "y-x^301/301"}, {"y^(-257)", "y^258/258-x"}
    };
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), y = expr("y", context), rhs = expr(sample.rhs, context);
        auto family = take(ode::separable(rhs, x, y, context));
        if (!family) std::fprintf(stderr, "unsupported separable RHS: %s\n", sample.rhs);
        CHECK(family);
        CHECK(verify(*family, rhs, x, y, sample.expected) == 0);
    }
    return 0;
}

static int homogeneous_families() {
    const char *samples[] = {"y/x", "(x+y)/x", "(x^2+y^2)/(x*y)"};
    for (const auto *sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), y = expr("y", context), rhs = expr(sample, context);
        auto family = take(ode::homogeneous(rhs, x, y, context));
        CHECK(family);
        CHECK(verify(*family, rhs, x, y) == 0);
        if (sample == samples[0]) {
            Context setup;
            const auto assumptions = take(Assumptions::create(family->conditions, setup));
            Context proof(budget(), {}, assumptions);
            CHECK(equal(family->value, expr("y/x", proof), proof));
            // The degenerate v'=0 case must not divide by v' or exclude y=0.
            CHECK(equal(at(family->value, y, expr("0", proof), proof), expr("0", proof), proof));
        }
    }
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context), two = expr("2", context);
    const auto rhs = expr("(y/x)^2", context);
    const auto family = take(ode::homogeneous(rhs, x, y, context));
    CHECK(family && family->equilibria.size() == 2);
    for (const auto &initial : {zero, two}) {
        const auto fit = take(ode::fit_initial_conditions(*family, x, y, two, initial, context));
        CHECK(fit && fit->size() == 1 && fit->front().parameters.empty());
        Context local(budget(), {}, take(Assumptions::create(fit->front().conditions, context)));
        CHECK(take(semantics::query(x, Property::Nonzero, local)).verdict() == Verdict::Proven);
        CHECK(equal(take(fit->front().equation.child(0)), y, local));
        const auto graph = take(fit->front().equation.child(1));
        CHECK(equal(at(graph, x, two, local), initial, local));
        CHECK(equal(derivative(graph, x, local), at(rhs, y, graph, local), local));
    }
    CHECK(!take(ode::fit_initial_conditions(*family, x, y, zero, zero, context)));
    const auto scaled = take(ode::homogeneous(expr("2*y/x", context), x, y, context));
    CHECK(scaled && scaled->equilibria.size() == 1);
    CHECK(equal(scaled->equilibria.front().value, zero, context));
    const auto quadratic = take(ode::homogeneous(expr("2*(y/x)^2", context), x, y, context));
    CHECK(quadratic && quadratic->equilibria.size() == 2);
    const auto ray = take(ode::fit_initial_conditions(*quadratic, x, y,
        expr("-2", context), expr("-1", context), context));
    CHECK(ray && ray->size() == 1 && ray->front().parameters.empty());
    Context negative(budget(), {}, take(Assumptions::create(ray->front().conditions, context)));
    CHECK(equal(take(ray->front().equation.child(1)), expr("x/2", negative), negative));
    CHECK(take(semantics::query(x, Property::Nonzero, negative)).verdict() == Verdict::Proven);
    CHECK(!take(ode::fit_initial_conditions(*quadratic, x, y, zero, zero, context)));
    return 0;
}

static int linear_families() {
    struct Sample { const char *p; const char *q; };
    const Sample samples[] = {{"2", "0"}, {"x", "x"}, {"1/x", "x^2"}};
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), p = expr(sample.p, context), q = expr(sample.q, context);
        const auto family = take(ode::linear_first_order(p, q, x, context));
        CHECK(family && family->basis.size() == 1);
        Context setup;
        const auto assumptions = take(Assumptions::create(family->conditions, setup));
        Context proof(budget(), {}, assumptions);
        CHECK(equal(take(add(derivative(family->basis[0], x, proof),
            take(multiply(p, family->basis[0], proof)), proof)), expr("0", proof), proof));
        CHECK(equal(take(add(derivative(family->particular, x, proof),
            take(multiply(p, family->particular, proof)), proof)), q, proof));
        CHECK(take(semantics::query(family->basis[0], Property::Nonzero, proof)).verdict() == Verdict::Proven);
    }
    return 0;
}

static int fitted_families() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto family = take(ode::linear_first_order(zero, expr("1/(10-x)", context), x, context));
    CHECK(family);
    const auto fit = take(ode::fit_initial_conditions(*family, x, expr("9", context), {expr("12", context)}, context));
    CHECK(fit && std::holds_alternative<ode::LinearFamily>(*fit));
    const auto &curve = std::get<ode::LinearFamily>(*fit);
    CHECK(curve.basis.empty());
    Context proof(budget(), {}, take(Assumptions::create(curve.conditions, context)));
    CHECK(equal(at(curve.particular, x, expr("2", proof), proof), expr("12-ln(8)", proof), proof));
    CHECK(equal(derivative(curve.particular, x, proof), expr("1/(10-x)", proof), proof));
    const auto pole = ode::fit_initial_conditions(*family, x, expr("10", context), {one}, context);
    CHECK(!pole && pole.error().code == ErrorCode::Domain);

    const auto separated = take(ode::separable(y, x, y, context));
    CHECK(separated && separated->equilibria.size() == 1);
    CHECK(equal(separated->equilibria[0].value, zero, context));
    const auto through_zero = take(ode::fit_initial_conditions(*separated, x, y, one, zero, context));
    CHECK(through_zero && through_zero->size() == 1);
    CHECK(equal(take(through_zero->front().equation.child(0)), y, context));
    CHECK(equal(take(through_zero->front().equation.child(1)), zero, context));
    const auto shifted = take(ode::separable(expr("x*(y-2)", context), x, y, context));
    CHECK(shifted && shifted->equilibria.size() == 1);
    CHECK(equal(shifted->equilibria.front().value, expr("2", context), context));
    const auto pole_shift = take(ode::separable(expr("(y-2)/(x-1)", context), x, y, context));
    CHECK(pole_shift);
    const auto two = expr("2", context);
    CHECK(!take(ode::fit_initial_conditions(*pole_shift, x, y, one, two, context)));
    const auto stationary = take(ode::fit_initial_conditions(*pole_shift, x, y, zero, two, context));
    CHECK(stationary && stationary->size() == 1 && stationary->front().parameters.empty());
    CHECK(equal(take(stationary->front().equation.child(1)), two, context));
    Context valid(budget(), {}, take(Assumptions::create(stationary->front().conditions, context)));
    CHECK(take(semantics::query(expr("x-1", valid), Property::Nonzero, valid)).verdict() == Verdict::Proven);
    const auto invalid = ode::fit_initial_conditions(*pole_shift, x, y, x, two, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    const auto reciprocal = take(ode::separable(expr("x/y", context), x, y, context));
    CHECK(reciprocal && reciprocal->equilibria.empty());
    CHECK(!take(ode::fit_initial_conditions(*reciprocal, x, y, one, zero, context)));
    const auto quadratic = take(ode::separable(expr("-3*y^2", context), x, y, context));
    CHECK(quadratic && quadratic->equilibria.size() == 1);
    const auto through_two = take(ode::fit_initial_conditions(*quadratic, x, y, one, expr("2", context), context));
    CHECK(through_two && through_two->size() == 1);
    CHECK(equal(take(through_two->front().equation.child(1)), expr("-5/6", context), context));
    return 0;
}

static int bernoulli_families() {
    struct Sample { const char *p; const char *q; std::int64_t exponent; const char *rhs; };
    const Sample samples[] = {{"1", "1", 2, "y^2-y"}, {"1/x", "x", 2, "x*y^2-y/x"},
                              {"2", "1", 3, "y^3-2*y"}, {"x", "x^3", 3, "x^3*y^3-x*y"},
                              {"-2/x", "1", 3, "2*y/x+y^3"}};
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), y = expr("y", context);
        const auto family = take(ode::bernoulli(expr(sample.p, context), expr(sample.q, context),
                                               sample.exponent, x, y, context));
        CHECK(family);
        CHECK(verify(*family, expr(sample.rhs, context), x, y) == 0);
        CHECK(family->equilibria.size() == 1);
        const auto &constant = family->equilibria.front();
        Context proof(budget(), {}, take(Assumptions::create(constant.conditions, context)));
        CHECK(equal(constant.value, expr("0", proof), proof));
        CHECK(equal(at(expr(sample.rhs, proof), y, constant.value, proof), expr("0", proof), proof));
        CHECK(take(semantics::query(y, Property::Nonzero, proof)).verdict() != Verdict::Proven);
        if (sample.p == samples[4].p)
            CHECK(take(semantics::query(x, Property::Nonzero, proof)).verdict() == Verdict::Proven);
    }
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto reciprocal = take(ode::bernoulli(expr("0", context), expr("1", context), -1, x, y, context));
    CHECK(reciprocal && reciprocal->equilibria.empty());
    return 0;
}

static int variation_families() {
    struct Sample { const char *y1; const char *y2; const char *forcing; const char *q; };
    const Sample samples[] = {{"exp(x)", "exp(-x)", "exp(x)", "-1"},
                              {"cos(x)", "sin(x)", "sin(x)", "1"},
                              {"cos(x)", "sin(x)", "1/cos(x)", "1"}};
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), y1 = expr(sample.y1, context), y2 = expr(sample.y2, context);
        const auto forcing = expr(sample.forcing, context), q = expr(sample.q, context);
        const auto family = take(ode::variation_of_parameters(y1, y2, forcing, x, context));
        if (!family) std::fprintf(stderr, "unsupported variation: %s, %s, forcing=%s\n",
            sample.y1, sample.y2, sample.forcing);
        CHECK(family && family->basis.size() == 2);
        CHECK(same_structure(family->basis[0], y1) && same_structure(family->basis[1], y2));
        const auto assumptions = take(Assumptions::create(family->conditions, context));
        Context proof(budget(), {}, assumptions);
        const auto check = [&](const Expression &value, const Expression &rhs) {
            const auto second = derivative(derivative(value, x, proof), x, proof);
            return equal(take(add(second, take(multiply(q, value, proof)), proof)), rhs, proof);
        };
        CHECK(check(family->particular, forcing));
        CHECK(check(family->basis[0], expr("0", proof)));
        CHECK(check(family->basis[1], expr("0", proof)));
        if (sample.forcing == samples[2].forcing)
            CHECK(take(semantics::query(expr("cos(x)", proof), Property::Nonzero, proof)).verdict() == Verdict::Proven);
    }
    Context context(budget());
    const auto x = expr("x", context), one = expr("1", context), zero = expr("0", context);
    CHECK(!take(ode::variation_of_parameters(x, x, one, x, context)));
    CHECK(!take(ode::variation_of_parameters(one, x, expr("sin(x^2)", context), x, context)));
    // A symbolic Wronskian is a genuine local premise, not a floating guess.
    const auto family = take(ode::variation_of_parameters(one, expr("a*x", context), zero, x, context));
    CHECK(family);
    const auto assumptions = take(Assumptions::create(family->conditions, context));
    Context proof(budget(), {}, assumptions);
    CHECK(take(semantics::query(expr("a", proof), Property::Nonzero, proof)).verdict() == Verdict::Proven);
    CHECK(equal(family->particular, zero, proof));
    Context cancelled;
    cancelled.cancel();
    const auto failed = ode::variation_of_parameters(one, x, one, x, cancelled);
    CHECK(!failed && failed.error().code == ErrorCode::Cancelled);
    return 0;
}

static int exact_families() {
    struct Sample { const char *m; const char *n; const char *potential; const char *mu; };
    const Sample samples[] = {
        {"2*x+y", "x+2*y", "x^2+x*y+y^2", "1"},
        {"y*cos(x)+2*x*exp(y)", "sin(x)+x^2*exp(y)", "y*sin(x)+x^2*exp(y)", "1"},
        {"y", "x", "x*y", "1"},
        {"2*y", "x", "x^2*y", "x"},
        {"y", "2*x", "x*y^2", "y"}
    };
    for (const auto &sample : samples) {
        Context context(budget());
        const auto x = expr("x", context), y = expr("y", context);
        const auto m = expr(sample.m, context), n = expr(sample.n, context), mu = expr(sample.mu, context);
        const auto family = take(ode::exact_equation(m, n, x, y, context));
        CHECK(family);
        CHECK(verify_potential(*family, take(multiply(mu, m, context)), take(multiply(mu, n, context)),
                               x, y, sample.potential) == 0);
    }
    return 0;
}

static int integral_curves() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context), one = expr("1", context);
    for (const auto &scale : {one, expr("3", context)}) {
        const auto axes = take(ode::integral_curves(take(multiply(scale, y, context)), x,
            x, y, context, std::make_pair(zero, zero)));
        CHECK(axes && axes->size() == 2);
        bool horizontal = false, vertical = false;
        for (const auto &axis : *axes) {
            CHECK(axis.parameters.empty() && !axis.vertical_tangent);
            const auto coordinate = take(axis.equation.child(0));
            horizontal |= same_structure(coordinate, y);
            vertical |= same_structure(coordinate, x);
            CHECK(equal(take(axis.equation.child(1)), zero, context));
        }
        CHECK(horizontal && vertical);
    }
    const auto pencil = take(ode::integral_curves(y, expr("-x", context), x, y, context,
        std::make_pair(zero, zero)));
    CHECK(pencil && pencil->size() == 2);
    CHECK(pencil->front().parameters.size() + pencil->back().parameters.size() == 1);
    const auto translated = take(ode::integral_curves(expr("2*(y-2)", context), expr("2*(1-x)", context),
        x, y, context, std::make_pair(one, expr("2", context))));
    CHECK(translated && translated->size() == 2);
    bool has_pencil = false, has_axis = false;
    for (const auto &line : *translated) {
        CHECK(!line.vertical_tangent);
        const auto coordinate = take(line.equation.child(0)), graph = take(line.equation.child(1));
        if (line.parameters.empty()) {
            CHECK(same_structure(coordinate, x) && equal(graph, one, context));
            has_axis = true;
        } else {
            CHECK(same_structure(coordinate, y) && line.parameters.size() == 1);
            Context local(budget(), {}, take(Assumptions::create(line.conditions, context)));
            CHECK(equal(at(graph, x, one, local), expr("2", local), local));
            const auto slope = derivative(graph, x, local);
            CHECK(equal(take(multiply(expr("x-1", local), slope, local)),
                take(subtract(graph, expr("2", local), local)), local));
            CHECK(take(semantics::query(derivative(slope, line.parameters.front(), local),
                Property::Nonzero, local)).verdict() == Verdict::Proven);
            has_pencil = true;
        }
    }
    CHECK(has_pencil && has_axis);
    const auto shared = take(ode::integral_curves(y, y, x, y, context, std::make_pair(one, zero)));
    CHECK(shared && shared->size() == 2);
    bool axis = false, slanted = false;
    for (const auto &line : *shared) {
        CHECK(line.parameters.empty() && !line.vertical_tangent);
        CHECK(same_structure(take(line.equation.child(0)), y));
        const auto graph = take(line.equation.child(1));
        CHECK(equal(at(graph, x, one, context), zero, context));
        const auto at_zero = at(graph, x, zero, context);
        axis |= same_structure(at_zero, zero);
        slanted |= same_structure(at_zero, one);
    }
    CHECK(axis && slanted);
    const auto shifted = take(ode::integral_curves(expr("y-2", context), expr("x-1", context), x, y,
        context, std::make_pair(one, expr("2", context))));
    CHECK(shifted && shifted->size() == 2);
    for (const auto &line : *shifted) {
        const auto coordinate = take(line.equation.child(0));
        const auto offset = take(line.equation.child(1));
        CHECK((same_structure(coordinate, x) && equal(offset, one, context)) ||
              (same_structure(coordinate, y) && equal(offset, expr("2", context), context)));
    }
    const auto triple = take(ode::integral_curves(expr("2*x*y-y^2", context),
        expr("x^2-2*x*y", context), x, y, context, std::make_pair(zero, zero)));
    CHECK(triple && triple->size() == 3);
    bool diagonal = false;
    for (const auto &line : *triple) {
        const auto lhs = take(line.equation.child(0)), rhs = take(line.equation.child(1));
        diagonal |= take(semantics::equivalent(at(lhs, y, x, context), at(rhs, y, x, context), context))
            .verdict() == Verdict::Proven;
    }
    CHECK(diagonal);
    // The level x*y^2*(x-y)=0 still has just three distinct lines.
    const auto repeated = take(ode::integral_curves(expr("2*x*y^2-y^3", context),
        expr("2*x^2*y-3*x*y^2", context), x, y, context, std::make_pair(zero, zero)));
    CHECK(repeated && repeated->size() == 3);
    bool distinct_diagonal = false;
    for (const auto &line : *repeated) {
        const auto lhs = take(line.equation.child(0)), rhs = take(line.equation.child(1));
        if (same_structure(lhs, x) || same_structure(lhs, y)) continue;
        CHECK(equal(at(lhs, y, x, context), at(rhs, y, x, context), context));
        const auto residual = take(subtract(lhs, rhs, context));
        CHECK(take(semantics::query(at(at(residual, y, zero, context), x, one, context),
            Property::Nonzero, context)).verdict() == Verdict::Proven);
        distinct_diagonal = true;
    }
    CHECK(distinct_diagonal);
    const auto inverted = take(ode::integral_curves(expr("-y/(2*(ln(y)-x))", context),
        one, x, y, context));
    CHECK(inverted && inverted->size() == 1 && inverted->front().parameters.size() == 1);
    const auto &curve = inverted->front();
    Context region(budget(), {}, take(Assumptions::create(curve.conditions, context)));
    CHECK(take(semantics::query(y, Property::Positive, region)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(expr("ln(y)-x", region), Property::Nonzero, region)).verdict() == Verdict::Proven);
    CHECK(equal(take(curve.equation.child(0)), x, region));
    const auto graph = take(curve.equation.child(1));
    CHECK(equal(derivative(graph, y, region), at(expr("2*(ln(y)-x)/y", region), x, graph, region), region));

    const auto m = expr("x*y", context), n = expr("y^4-3*x^2", context);
    const auto branches = take(ode::integral_curves(m, n, x, y, context));
    CHECK(branches && branches->size() == 2);
    for (const auto &branch : *branches) {
        const auto left = take(branch.equation.child(0)), right = take(branch.equation.child(1));
        if (branch.parameters.empty()) {
            CHECK(equal(left, y, context) && equal(right, zero, context));
            CHECK(equal(at(m, y, right, context), zero, context));
        } else {
            Context arc(budget(), {}, take(Assumptions::create(branch.conditions, context)));
            CHECK(take(semantics::query(y, Property::Nonzero, arc)).verdict() == Verdict::Proven);
            CHECK(take(semantics::query(x, Property::Nonzero, arc)).verdict() == Verdict::Undetermined);
            CHECK(equal(left, expr("x^2", arc), arc));
            CHECK(equal(at(right, branch.parameters.front(), one, arc), expr("y^4+y^6", arc), arc));
        }
    }
    const auto turning = take(ode::integral_curves(m, n, x, y, context, std::make_pair(zero, one)));
    CHECK(turning && turning->size() == 1 && !turning->front().vertical_tangent);
    CHECK(equal(take(turning->front().equation.child(1)), expr("y^4-y^6", context), context));
    const auto singular = take(ode::integral_curves(m, n, x, y, context, std::make_pair(zero, zero)));
    CHECK(singular && singular->size() == 2);
    for (const auto &branch : *singular) {
        CHECK(!branch.vertical_tangent);
        const auto right = take(branch.equation.child(1));
        CHECK(equal(at(right, y, zero, context), zero, context));
    }

    const auto vertical = take(ode::integral_curves(expr("y^3", context), expr("2*(x^2-x*y^2)", context),
        x, y, context, std::make_pair(one, one)));
    CHECK(vertical && vertical->size() == 1 && vertical->front().vertical_tangent);
    const auto &fitted = vertical->front();
    CHECK(fitted.parameters.empty());
    Context local(budget(), {}, take(Assumptions::create(fitted.conditions, context)));
    CHECK(take(semantics::query(y, Property::Positive, local)).verdict() == Verdict::Proven);
    CHECK(equal(take(fitted.equation.child(0)), x, local));
    const auto fitted_x = take(fitted.equation.child(1));
    CHECK(equal(at(fitted_x, y, one, local), one, local));
    CHECK(equal(at(derivative(fitted_x, y, local), y, one, local), zero, local));
    return 0;
}

static int quadratic_curves() {
    Context setup;
    const auto x = expr("x", setup), y = expr("y", setup);
    Context context(budget(), {}, take(Assumptions::create({{x, Property::Real}, {y, Property::Real}}, setup)));
    const auto one = expr("1", context), zero = expr("0", context);
    const auto family = take(ode::integral_curves(expr("(y-1)*(y-4)", context), one, x, y, context));
    CHECK(family && family->size() == 3);
    bool lower = false, upper = false, moving = false;
    for (const auto &branch : *family) {
        const auto graph = take(branch.equation.child(1));
        if (branch.parameters.empty()) {
            lower |= same_structure(graph, one);
            upper |= same_structure(graph, expr("4", context));
        } else {
            const auto path = at(graph, branch.parameters.front(), one, context);
            CHECK(equal(at(path, x, zero, context), expr("5/2", context), context));
            CHECK(equal(at(derivative(path, x, context), x, zero, context), expr("9/4", context), context));
            moving = true;
        }
    }
    CHECK(lower && upper && moving);
    const auto curves = take(ode::integral_curves(expr("-2*(1+(y-1)^2)", context), one,
        x, y, context, std::make_pair(one, one)));
    CHECK(curves && curves->size() == 1);
    const auto &curve = curves->front();
    const auto graph = take(curve.equation.child(1));
    CHECK(equal(at(graph, x, one, context), one, context));
    const auto slope = take(calculus::differentiate(take(lmcas::derivative(
        graph, {x, one, BindingDomain::Real}, context)), context));
    CHECK(equal(slope.expression(), expr("2", context), context));
    const auto inside = take(rule(x, one, context)), outside = take(rule(x, expr("1+pi/2", context), context));
    CHECK(take(semantics::specialize_conditions(curve.conditions, inside, context)).empty());
    const auto excluded = semantics::specialize_conditions(curve.conditions, outside, context);
    CHECK(!excluded && excluded.error().code == ErrorCode::Domain);
    const auto repeated = take(ode::integral_curves(expr("-(y-1)^2", context), one, x, y, context,
        std::make_pair(zero, expr("2", context))));
    CHECK(repeated && repeated->size() == 1);
    const auto beyond = semantics::specialize_conditions(repeated->front().conditions,
        take(rule(x, expr("2", context), context)), context);
    CHECK(!beyond && beyond.error().code == ErrorCode::Domain);
    return 0;
}

static int radical_curves() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context), one = expr("1", context);
    // Bits in order: at rest, left only, right only, both sides.
    struct Departure { const char *form; const char *active; int expected; };
    const Departure departures[] = {{"-2*x*sqrt(y)", "1/4", 0b1111},
                                    {"-2*x^2*sqrt(y)", "1/9", 0b0101},
                                    {"2*x*sqrt(y)", "1/4", 0b0001}};
    const std::vector<Rule> point{take(rule(x, zero, context)), take(rule(y, zero, context))};
    for (const auto &[form, active, expected] : departures) {
        const auto curves = take(ode::integral_curves(expr(form, context), one, x, y, context,
            std::make_pair(zero, zero)));
        CHECK(curves);
        int seen = 0;
        for (const auto &curve : *curves) {
            CHECK(curve.parameters.empty() && !curve.vertical_tangent);
            CHECK(same_structure(take(curve.equation.child(0)), y));
            const auto graph = take(curve.equation.child(1));
            CHECK(equal(at(graph, x, zero, context), zero, context));
            CHECK(take(semantics::specialize_conditions(curve.conditions, point, context)).empty());
            int sides = 0;
            for (const int direction : {-1, 1}) {
                const auto value = at(graph, x, take(integer(direction, context)), context);
                if (test::equal(value, zero, context)) continue;
                CHECK(equal(value, expr(active, context), context));
                sides |= direction < 0 ? 1 : 2;
            }
            CHECK(!(seen & (1 << sides)));
            seen |= 1 << sides;
        }
        CHECK(seen == expected);
    }
    CHECK(!take(ode::integral_curves(expr("-2*a*x*sqrt(y)", context), one, x, y, context,
        std::make_pair(zero, zero))));
    const auto regular = take(ode::integral_curves(expr("-2*(x-1)*sqrt(y)", context), one, x, y, context,
        std::make_pair(one, one)));
    CHECK(regular && regular->size() == 1 && regular->front().parameters.empty());
    const auto graph = take(regular->front().equation.child(1));
    CHECK(equal(at(graph, x, one, context), one, context));
    CHECK(equal(at(graph, x, zero, context), expr("9/4", context), context));
    const auto delayed = take(ode::integral_curves(expr("y-2*sqrt(x*y)", context), x, x, y, context));
    CHECK(delayed && delayed->size() == 2);
    for (const auto &curve : *delayed) {
        const auto left = take(curve.equation.child(0)), right = take(curve.equation.child(1));
        if (curve.parameters.empty()) {
            CHECK(equal(left, y, context) && equal(right, zero, context));
        } else {
            CHECK(equal(left, expr("x*y", context), context));
            const auto arc = at(right, curve.parameters.front(), one, context);
            CHECK(equal(at(arc, x, zero, context), zero, context));
            CHECK(equal(at(arc, x, expr("3", context), context), expr("4", context), context));
        }
    }
    const auto ratio = take(ode::integral_curves(expr("-sqrt(y/x)-y/x", context), one, x, y, context,
        std::make_pair(one, zero)));
    CHECK(ratio && ratio->size() == 2);
    for (const auto &curve : *ratio) {
        if (curve.parameters.empty()) continue;
        Context branch(budget(), {}, take(Assumptions::create(curve.conditions, context)));
        CHECK(equal(take(curve.equation.child(0)), expr("y/x", branch), branch));
        const auto waiting = at(take(curve.equation.child(1)), curve.parameters.front(), one, branch);
        CHECK(equal(at(waiting, x, one, branch), zero, branch));
    }
    const auto joined = take(ode::integral_curves(expr("x-sqrt(x^2+y)", context), one, x, y, context,
        std::make_pair(zero, zero)));
    CHECK(joined && joined->size() == 1);
    const auto solution = take(joined->front().equation.child(1));
    CHECK(equal(at(solution, x, expr("-2", context), context), expr("-3", context), context));
    CHECK(equal(at(solution, x, one, context), zero, context));
    return 0;
}

static int real_regions() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto family = take(ode::separable(expr("y/x", context), x, y, context));
    CHECK(family);
    auto conditions = family->conditions;
    conditions.push_back({x, Property::Positive, false});
    conditions.push_back({y, Property::Positive, false});
    const auto assumptions = take(Assumptions::create(std::move(conditions), context));
    Context negative(budget(), {}, assumptions);
    CHECK(equal(derivative(family->value, x, negative), expr("-1/x", negative), negative));
    CHECK(equal(derivative(family->value, y, negative), expr("1/y", negative), negative));
    const auto value = at(at(family->value, x, expr("-2", negative), negative), y, expr("-2", negative), negative);
    CHECK(equal(value, expr("0", negative), negative));
    CHECK(take(semantics::query(x, Property::Nonzero, negative)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(y, Property::Nonzero, negative)).verdict() == Verdict::Proven);

    const auto linear = take(ode::linear_first_order(expr("1/x", context), expr("x^2", context), x, context));
    CHECK(linear);
    CHECK(equal(at(linear->basis[0], x, expr("-2", context), context), expr("-1/2", context), context));
    CHECK(equal(at(linear->particular, x, expr("-2", context), context), expr("-2", context), context));
    // Local transformations retain poles even when the first integral is polynomial.
    const auto reciprocal = take(ode::separable(expr("x/y", context), x, y, context));
    CHECK(reciprocal);
    const auto facts = take(Assumptions::create(reciprocal->conditions, context));
    Context region(budget(), {}, facts);
    CHECK(take(semantics::query(y, Property::Nonzero, region)).verdict() == Verdict::Proven);
    return 0;
}

static int complex_regions() {
    Context setup;
    const auto x = expr("x", setup), y = expr("y", setup), zero = expr("0", setup);
    const auto one = expr("1", setup), imaginary = expr("complex(0,1)", setup);
    const auto facts = take(Assumptions::create({{x, Property::Real, false}, {y, Property::Real, false}}, setup));
    Context context(budget(), {}, facts);
    const auto rejected = ode::separable(zero, x, y, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    const auto constant = take(ode::separable(zero, x, y, context, BindingDomain::Complex));
    CHECK(constant && equal(constant->value, y, context));
    const auto homogeneous = take(ode::homogeneous(expr("y/x", context), x, y, context, BindingDomain::Complex));
    CHECK(homogeneous);
    const auto exact = take(ode::exact_equation(zero, one, x, y, context, BindingDomain::Complex));
    CHECK(exact && equal(exact->value, y, context));
    auto conditions = constant->conditions;
    conditions.push_back({y, Property::Real, false});
    Context region(budget(), {}, take(Assumptions::create(std::move(conditions), setup)));
    CHECK(take(semantics::query(constant->value, Property::Real, region)).verdict() == Verdict::Disproven);
    const auto linear = take(ode::linear_first_order(zero, imaginary, x, context, BindingDomain::Complex));
    CHECK(linear && equal(linear->basis[0], one, context));
    CHECK(equal(linear->particular, take(multiply(imaginary, x, context)), context));
    CHECK(take(semantics::query(y, Property::Real, context)).verdict() == Verdict::Disproven);
    const auto family = take(ode::separable(zero, x, y, setup, BindingDomain::Complex));
    CHECK(family);
    Context unrestricted(budget(), {}, take(Assumptions::create(family->conditions, setup)));
    CHECK(take(semantics::query(x, Property::Real, unrestricted)).verdict() == Verdict::Undetermined);
    CHECK(take(semantics::query(y, Property::Real, unrestricted)).verdict() == Verdict::Undetermined);
    for (const auto &point : {one, imaginary})
        CHECK(equal(at(family->value, y, point, unrestricted), point, unrestricted));
    Context real_points(budget(), {}, take(Assumptions::create(
        {{x, Property::Real}, {y, Property::Real}}, setup)));
    CHECK(take(ode::separable(zero, x, y, real_points, BindingDomain::Complex)));
    CHECK(take(ode::variation_of_parameters(one, x, zero, x, context, BindingDomain::Complex)));
    CHECK(take(ode::bernoulli(zero, zero, 2, x, y, context, BindingDomain::Complex)));
    const auto parameter = expr("C", setup);
    CHECK(take(ode::bernoulli_solution(zero, zero, 2, x, parameter, context, BindingDomain::Complex)));
    for (const auto invalid : {BindingDomain::Integer, BindingDomain::Value}) {
        const auto a = ode::separable(zero, x, y, setup, invalid);
        const auto b = ode::homogeneous(zero, x, y, setup, invalid);
        const auto c = ode::bernoulli(zero, zero, 2, x, y, setup, invalid);
        const auto d = ode::exact_equation(zero, one, x, y, setup, invalid);
        const auto e = ode::linear_first_order(zero, one, x, setup, invalid);
        const auto f = ode::variation_of_parameters(one, x, zero, x, setup, invalid);
        const auto g = ode::bernoulli_solution(zero, zero, 2, x, parameter, setup, invalid);
        CHECK(!a && a.error().code == ErrorCode::InvalidArgument);
        CHECK(!b && b.error().code == ErrorCode::InvalidArgument);
        CHECK(!c && c.error().code == ErrorCode::InvalidArgument);
        CHECK(!d && d.error().code == ErrorCode::InvalidArgument);
        CHECK(!e && e.error().code == ErrorCode::InvalidArgument);
        CHECK(!f && f.error().code == ErrorCode::InvalidArgument);
        CHECK(!g && g.error().code == ErrorCode::InvalidArgument);
    }
    return 0;
}

static int unresolved_and_identity() {
    Context context(budget());
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context);
    CHECK(!take(ode::separable(expr("x+y", context), x, y, context)));
    CHECK(!take(ode::separable(expr("sin(x*y)", context), x, y, context)));
    CHECK(!take(ode::homogeneous(expr("x+y", context), x, y, context)));
    CHECK(!take(ode::linear_first_order(zero, expr("sin(x^2)", context), x, context)));
    CHECK(!take(ode::bernoulli(expr("sin(x^2)", context), expr("1", context), 2, x, y, context)));
    // This nonexact pair vanishes at all three former exactness sample points.
    // A valid integrating factor may solve it, but a sampled "exact" potential cannot.
    const auto m = expr("y*(x-1)*(x-2)*(2*x-1)", context);
    const auto family = take(ode::exact_equation(m, zero, x, y, context));
    if (family) {
        const auto assumptions = take(Assumptions::create(family->conditions, context));
        Context proof(budget(), {}, assumptions);
        const auto dx = derivative(family->value, x, proof), dy = derivative(family->value, y, proof);
        CHECK(equal(take(multiply(m, dy, proof)), zero, proof));
        CHECK(take(semantics::equivalent(dx, m, proof)).verdict() != Verdict::Proven ||
              take(semantics::equivalent(dy, zero, proof)).verdict() != Verdict::Proven);
        CHECK(take(semantics::equivalent(family->value, zero, proof)).verdict() != Verdict::Proven);
    }
    return 0;
}

static int failures_and_restoration() {
    Context setup(budget());
    const auto x = expr("x", setup), y = expr("y", setup), one = expr("1", setup), zero = expr("0", setup);
    const auto rhs = expr("y/x", setup);
    auto duplicate = ode::separable(rhs, x, x, setup);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);
    auto nonsymbol = ode::homogeneous(rhs, one, y, setup);
    CHECK(!nonsymbol && nonsymbol.error().code == ErrorCode::InvalidArgument);
    for (const auto exponent : {0, 1}) {
        auto result = ode::bernoulli(one, one, exponent, x, y, setup);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    const auto zero_point = take(Assumptions::create({{x, Property::Nonzero, false}}, setup));
    Context at_pole(budget(), {}, zero_point);
    auto undefined = ode::separable(rhs, x, y, at_pole);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    CHECK(take(semantics::query(x, Property::Real, setup)).verdict() == Verdict::Undetermined);
    CHECK(take(semantics::query(y, Property::Nonzero, setup)).verdict() == Verdict::Undetermined);

    Context cancelled;
    cancelled.cancel();
    auto a = ode::linear_first_order(one, zero, x, cancelled);
    auto b = ode::separable(rhs, x, y, cancelled);
    auto c = ode::homogeneous(rhs, x, y, cancelled);
    auto d = ode::bernoulli(one, one, 2, x, y, cancelled);
    auto e = ode::exact_equation(y, x, x, y, cancelled);
    CHECK(!a && a.error().code == ErrorCode::Cancelled);
    CHECK(!b && b.error().code == ErrorCode::Cancelled);
    CHECK(!c && c.error().code == ErrorCode::Cancelled);
    CHECK(!d && d.error().code == ErrorCode::Cancelled);
    CHECK(!e && e.error().code == ErrorCode::Cancelled);
    Context exhausted(test::step_budget(1));
    auto failed = ode::exact_equation(y, x, x, y, exhausted);
    CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);

    Budget shallow = budget();
    shallow.max_depth = 6;
    Context depth(shallow);
    auto deep = x;
    for (int i = 0; i < 20; ++i) deep = take(apply(Function::Sin, deep, setup));
    auto depth_failure = ode::separable(deep, x, y, depth);
    CHECK(!depth_failure && depth_failure.error().code == ErrorCode::ResourceLimit);
    CHECK(take(semantics::query(x, Property::Real, depth)).verdict() == Verdict::Undetermined);
    CHECK(take(numeric_equal(take(add(one, one, depth)), expr("2", setup), depth)));
    CHECK(take(semantics::query(y, Property::Real, depth)).verdict() == Verdict::Undetermined);
    return 0;
}

int unit_test_ode_first_order(int, char **) {
    try {
        CHECK(separable_families() == 0);
        CHECK(homogeneous_families() == 0);
        CHECK(linear_families() == 0);
        CHECK(fitted_families() == 0);
        CHECK(bernoulli_families() == 0);
        CHECK(variation_families() == 0);
        CHECK(exact_families() == 0);
        CHECK(integral_curves() == 0);
        CHECK(quadratic_curves() == 0);
        CHECK(radical_curves() == 0);
        CHECK(real_regions() == 0);
        CHECK(complex_regions() == 0);
        CHECK(unresolved_and_identity() == 0);
        CHECK(failures_and_restoration() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
