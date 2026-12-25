#include <lmcas/calculus.hpp>
#include <lmcas/complex_analysis.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/equivalence.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using test::equal;
using test::expr;
using test::take;

static semantics::Result derivative_at(const Expression &body, const Expression &x,
    const Expression &point, BindingDomain domain, Context &context) {
    return take(calculus::differentiate(take(derivative(body, {x, point, domain}, context)), context));
}

static int derivatives() {
    Context context;
    const auto x = expr("x", context);
    struct Example { Function function; const char *point; const char *expected; };
    const Example examples[] = {
        {Function::Erf, "1/2", "2*exp(-1/4)/sqrt(acos(-1))"},
        {Function::Erfc, "-1/2", "-2*exp(-1/4)/sqrt(acos(-1))"},
        {Function::Ei, "-2", "-exp(-2)/2"},
        {Function::E1, "2", "-exp(-2)/2"},
        {Function::Si, "0", "1"},
        {Function::Si, "3/2", "sin(3/2)/(3/2)"},
        {Function::Ci, "3/2", "cos(3/2)/(3/2)"},
        {Function::Li, "1/2", "1/ln(1/2)"},
        {Function::Gamma, "3/2", "gamma(3/2)*digamma(3/2)"},
        {Function::Gamma, "-1/2", "gamma(-1/2)*digamma(-1/2)"},
        {Function::LogGamma, "3/2", "digamma(3/2)"},
        {Function::Digamma, "3", "acos(-1)^2/6-5/4"},
        {Function::Digamma, "-3/2", "acos(-1)^2/2+40/9"},
        {Function::Digamma, "5/2", "acos(-1)^2/2-40/9"},
        {Function::Zeta, "0", "-ln(2*acos(-1))/2"},
        {Function::Zeta, "-2", "-zeta(3)/(4*acos(-1)^2)"},
        {Function::Zeta, "-4", "3*zeta(5)/(4*acos(-1)^4)"},
        {Function::LambertW, "0", "1"}
    };
    for (const auto &example : examples) {
        const auto body = take(apply(example.function, x, context));
        const auto result = derivative_at(body, x, expr(example.point, context), BindingDomain::Real, context);
        CHECK(result.kind() == ResultKind::Value);
        const bool matches = equal(result.expression(), expr(example.expected, context), context);
        if (!matches) std::fprintf(stderr, "derivative at %s: expected %s, got %s\n",
            example.point, example.expected, take(display(result.expression(), context)).c_str());
        CHECK(matches);
    }
    const auto bessel = expr("bessel_j(1,3*x)", context);
    const auto origin = derivative_at(bessel, x, expr("0", context), BindingDomain::Complex, context);
    CHECK(origin.kind() == ResultKind::Value && equal(origin.expression(), expr("3/2", context), context));
    const auto product = take(calculus::differentiate(expr("x^4*bessel_j(4,x)", context), x, context));
    CHECK(product.kind() == ResultKind::Value && equal(product.expression(), expr("x^4*bessel_j(3,x)", context), context));
    const auto chain_rule = take(calculus::differentiate(expr("bessel_j(0,x^2)", context), x, context));
    CHECK(chain_rule.kind() == ResultKind::Value &&
        equal(chain_rule.expression(), expr("-2*x*bessel_j(1,x^2)", context), context));
    const auto variable_order = take(calculus::differentiate(expr("bessel_j(x,2)", context), x, context));
    CHECK(variable_order.kind() == ResultKind::Unevaluated);
    const auto fixed = take(calculus::differentiate(expr("bessel_j(n,x)", context), x, context));
    CHECK(fixed.kind() == ResultKind::Conditional && fixed.conditions().size() == 1);
    CHECK(fixed.conditions()[0].property == Property::Integer && same_structure(fixed.conditions()[0].subject, expr("n", context)));
    const auto si_chain = take(apply(Function::Si, expr("2*x", context), context));
    const auto si_zero = derivative_at(si_chain, x, expr("0", context), BindingDomain::Complex, context);
    CHECK(si_zero.kind() == ResultKind::Value && equal(si_zero.expression(), expr("2", context), context));
    const auto erf_complex = derivative_at(take(apply(Function::Erf, x, context)), x,
        expr("complex(0,1)", context), BindingDomain::Complex, context);
    CHECK(erf_complex.kind() == ResultKind::Value);
    CHECK(equal(erf_complex.expression(), expr("2*exp(1)/sqrt(acos(-1))", context), context));
    const auto imaginary = expr("complex(0,1)", context);
    const auto gamma = derivative_at(take(apply(Function::Gamma, x, context)), x,
        imaginary, BindingDomain::Complex, context);
    CHECK(gamma.kind() == ResultKind::Value);
    CHECK(equal(gamma.expression(), expr("gamma(complex(0,1))*digamma(complex(0,1))", context), context));
    const auto chain = derivative_at(expr("digamma(3*x+1)", context), x, expr("0", context),
        BindingDomain::Complex, context);
    CHECK(chain.kind() == ResultKind::Value && equal(chain.expression(), expr("acos(-1)^2/2", context), context));
    const auto lower = derivative_at(expr("lambert_w_minus_one(x)", context), x, expr("1", context),
        BindingDomain::Complex, context);
    CHECK(lower.kind() == ResultKind::Value);
    CHECK(equal(lower.expression(), expr("exp(-lambert_w_minus_one(1))/(1+lambert_w_minus_one(1))", context), context));

    const auto atan = take(apply(Function::Atan2, {x, expr("2*x+1", context)}, context));
    const auto atan_result = derivative_at(atan, x, expr("1/2", context), BindingDomain::Real, context);
    CHECK(atan_result.kind() == ResultKind::Value);
    CHECK(equal(atan_result.expression(), expr("4/17", context), context));
    const auto log = take(apply(Function::Log, {expr("x^2", context), expr("x+1", context)}, context));
    const auto log_result = derivative_at(log, x, expr("2", context), BindingDomain::Real, context);
    CHECK(log_result.kind() == ResultKind::Value);
    CHECK(equal(log_result.expression(), expr("1/ln(3)-ln(4)/(3*ln(3)^2)", context), context));
    const auto beta = take(apply(Function::Beta, {x, expr("2*x", context)}, context));
    const auto beta_result = derivative_at(beta, x, expr("1", context), BindingDomain::Real, context);
    CHECK(beta_result.kind() == ResultKind::Value);
    CHECK(equal(beta_result.expression(), expr("beta(1,2)*(digamma(1)+2*digamma(2)-3*digamma(3))", context), context));
    return 0;
}

static int elliptic_and_jacobi_derivatives() {
    Context context;
    const auto x = expr("x", context);
    struct Example { const char *body; const char *point; const char *expected; };
    for (const auto &example : {
             Example{"elliptic_f(2*x,1/2)", "1/2", "2/sqrt(1-1/2*sin(1)^2)"},
             Example{"elliptic_e_inc(x^2,1/3)", "-1", "-2*sqrt(1-1/3*sin(1)^2)"},
             Example{"elliptic_pi(-1,3*x,1/2)", "1/3", "3/((1+sin(1)^2)*sqrt(1-1/2*sin(1)^2))"},
             Example{"elliptic_f(1+x,2*x)", "0", "1+(1-sin(1)*cos(1))/2"},
             Example{"elliptic_e_inc(1,x)", "0", "-(1/4*(1-sin(1)*cos(1)))"},
             Example{"elliptic_pi(2*x,1+x,x)", "0", "1+5*(1-sin(1)*cos(1))/4"},
             Example{"elliptic_pi(x,1,1/2)", "0", "2*(elliptic_f(1,1/2)-elliptic_e_inc(1,1/2))"},
             Example{"elliptic_pi(-1,1,x)", "1/2",
                 "(elliptic_pi(1/2,1,1/2)-elliptic_pi(-1,1,1/2))/3"},
             Example{"jacobi_p(3,1,2,x^2)", "-1", "-42"},
             Example{"jacobi_p(2,x,2*x,1)", "-1", "1/2"},
             Example{"jacobi_p(2,1,x,-1)", "0", "3/2"},
             Example{"jacobi_p(0,1,2,x)", "0", "0"}}) {
        const auto result = derivative_at(expr(example.body, context), x, expr(example.point, context),
            BindingDomain::Real, context);
        CHECK(result.kind() == ResultKind::Value);
        const auto expected = expr(example.expected, context);
        if (!same_structure(result.expression(), expected) && !equal(result.expression(), expected, context)) {
            std::fprintf(stderr, "derivative of %s at %s: expected %s\n",
                example.body, example.point, example.expected);
            return 1;
        }
    }
    const auto moving_degree = take(calculus::differentiate(expr("jacobi_p(x,0,0,x)", context), x, context));
    CHECK(moving_degree.kind() == ResultKind::Unevaluated);
    const auto complex = derivative_at(expr("elliptic_f(x,1/2)", context), x, expr("0", context),
        BindingDomain::Complex, context);
    CHECK(complex.kind() == ResultKind::Unevaluated);
    Context real({}, {}, take(Assumptions::create({{x, Property::Real}}, context)));
    for (const auto *source : {"elliptic_f(x,2)", "elliptic_e_inc(x,2)", "elliptic_pi(2,x,1/2)"}) {
        const auto result = take(calculus::differentiate(expr(source, real), x, real));
        CHECK(result.kind() == ResultKind::Conditional);
        CHECK(result.conditions().size() == 1 && result.conditions()[0].property == Property::Finite);
        CHECK(same_structure(result.conditions()[0].subject, expr(source, context)));
    }
    return 0;
}

static int branch_domains() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), negative = expr("-2", context);
    for (const auto function : {Function::Ei, Function::E1, Function::Ci}) {
        const auto body = take(apply(function, x, context));
        const auto input = take(derivative(body, {x, negative, BindingDomain::Complex}, context));
        const auto result = take(calculus::differentiate(input, context));
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), input));
    }
    const auto ci = take(apply(Function::Ci, x, context));
    CHECK(derivative_at(ci, x, negative, BindingDomain::Real, context).kind() == ResultKind::Unevaluated);
    const auto li = take(apply(Function::Li, x, context));
    CHECK(derivative_at(li, x, expr("1/2", context), BindingDomain::Complex, context).kind() == ResultKind::Unevaluated);
    const auto atan = take(apply(Function::Atan2, {x, negative}, context));
    CHECK(derivative_at(atan, x, zero, BindingDomain::Real, context).kind() == ResultKind::Unevaluated);
    CHECK(derivative_at(atan, x, expr("1", context), BindingDomain::Complex, context).kind() == ResultKind::Unevaluated);
    const auto w = take(apply(Function::LambertW, x, context));
    CHECK(derivative_at(w, x, expr("-exp(-1)", context), BindingDomain::Real, context).kind() == ResultKind::Unevaluated);
    CHECK(derivative_at(w, x, negative, BindingDomain::Complex, context).kind() == ResultKind::Unevaluated);

    const auto facts = take(Assumptions::create({{x, Property::Real},
        {expr("x+exp(-1)", context), Property::Positive},
        {expr("-x", context), Property::Positive}}, context));
    Context branch({}, {}, facts);
    const auto wm = take(apply(Function::LambertWMinusOne, x, branch));
    const auto slope = take(calculus::differentiate(wm, x, branch));
    CHECK(slope.kind() == ResultKind::Value);
    const auto expected = take(divide(take(apply(Function::Exp, take(negate(wm, branch)), branch)),
        take(add(expr("1", branch), wm, branch)), branch));
    CHECK(take(semantics::query(take(add(expr("1", branch), wm, branch)), Property::Nonzero, branch)).verdict() ==
        Verdict::Proven);
    const bool branch_matches = equal(slope.expression(), expected, branch);
    if (!branch_matches) std::fprintf(stderr, "Lambert branch derivative: got %s, expected %s\n",
        take(display(slope.expression(), branch)).c_str(), take(display(expected, branch)).c_str());
    CHECK(branch_matches);
    CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);

    for (const auto function : {Function::Digamma, Function::Floor, Function::Ceil, Function::Round, Function::Sign}) {
        const auto body = take(apply(function, expr("x+1/3", context), context));
        const auto input = take(derivative(body, {x, x, BindingDomain::Real}, context));
        const auto result = take(calculus::differentiate(input, context));
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), input));
    }
    for (const auto function : {Function::Max, Function::Min}) {
        const auto body = take(apply(function, {x, expr("y", context), expr("z", context)}, context));
        const auto input = take(derivative(body, {x, x, BindingDomain::Real}, context));
        const auto result = take(calculus::differentiate(input, context));
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), input));
        CHECK(take(result.expression().child(0)).child_count() == 3);
    }
    const auto logarithm = take(apply(Function::Log, {x, expr("y", context)}, context));
    const auto log_input = take(derivative(logarithm, {x, x, BindingDomain::Complex}, context));
    const auto log_result = take(calculus::differentiate(log_input, context));
    CHECK(log_result.kind() == ResultKind::Unevaluated && same_structure(log_result.expression(), log_input));
    CHECK(take(log_result.expression().child(0)).child_count() == 2);
    {
        const auto body = take(apply(Function::LogGamma, x, context));
        const auto input = take(derivative(body, {x, expr("-1/2", context), BindingDomain::Real}, context));
        const auto result = take(calculus::differentiate(input, context));
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), input));
    }
    const auto moving_base = take(apply(Function::Log, {expr("2", context), x}, context));
    CHECK(derivative_at(moving_base, x, expr("3", context), BindingDomain::Complex, context).kind() ==
        ResultKind::Unevaluated);
    return 0;
}

static int analytic_domains() {
    Context context;
    const auto z = expr("z", context);
    for (const auto *source : {"erf(si(z))", "erfc(z*z)", "si(z)"}) {
        const auto analytic = take(analysis::is_analytic(expr(source, context), z, context));
        CHECK(analytic.verdict() == Verdict::Proven && analytic.conditions().empty());
    }
    struct Example { const char *source, *regular, *excluded; };
    for (const auto &example : {Example{"gamma(z)", "-1/2", "-1"}, Example{"exp(digamma(z))", "1/3", "-2"},
             Example{"zeta(2*z)", "0", "1/2"}, Example{"ei(z)", "1", "-1"}, Example{"e1(z)", "1", "-1"},
             Example{"ci(z)", "1", "-1"}, Example{"li(z)", "2", "1/2"}, Example{"lambert_w(z)", "0", "-1"},
             Example{"lambert_w_minus_one(z)", "1", "-1/10"}, Example{"elliptic_k(z)", "0", "2"},
             Example{"elliptic_e(z)", "0", "1"}}) {
        const auto analytic = take(analysis::is_analytic(expr(example.source, context), z, context));
        CHECK(analytic.verdict() == Verdict::Proven);
        const auto admitted = [&](const char *source) {
            const auto replacement = take(rule(z, expr(source, context), context));
            for (const auto &condition : analytic.conditions()) {
                auto at = semantics::substitute(condition, replacement, context);
                if (!at) {
                    if (at.error().code != ErrorCode::Domain) throw at.error();
                    return Verdict::Disproven;
                }
                auto result = semantics::query(at.value(), context);
                if (!result && result.error().code == ErrorCode::Domain) return Verdict::Disproven;
                const auto proof = take(std::move(result));
                if (!proof.conditions().empty()) return Verdict::Undetermined;
                if (proof.verdict() != Verdict::Proven) return proof.verdict();
            }
            return Verdict::Proven;
        };
        CHECK(admitted(example.regular) == Verdict::Proven);
        CHECK(admitted(example.excluded) == Verdict::Disproven);
    }
    return 0;
}

static int primitives() {
    Context context;
    const auto x = expr("x", context);
    struct Example { const char *input; const char *expected; const char *point; };
    const Example examples[] = {
        {"exp(x^2)", "sqrt(acos(-1))*imag_part(erf(complex(0,x)))/2", "1/2"},
        {"exp(-x^2)", "sqrt(acos(-1))*erf(x)/2", "1/2"},
        {"exp(-2*x^2)", "sqrt(acos(-1))*erf(sqrt(2)*x)/(2*sqrt(2))", "-1/2"},
        {"3*exp(-x^2/4)", "3*sqrt(acos(-1))*erf(x/2)", "2"},
        {"exp(-(x+1)^2)", "sqrt(acos(-1))*erf(x+1)/2", "1/2"},
        {"exp(x)/x", "ei(x)", "-2"},
        {"sin(x)/x", "si(x)", "3/2"},
        {"cos(x)/x", "ci(abs(x))", "-3/2"},
        {"1/ln(x)", "li(x)", "1/2"},
        {"exp(x)*x^(-1)", "ei(x)", "2"},
        {"ln(x)^(-1)", "li(x)", "2"},
        {"2*exp(2*x)/(2*x)", "ei(2*x)", "1/2"},
        {"2*x*exp(x^2)/(x^2)", "ei(x^2)", "2"},
        {"2*x/ln(x^2+1)", "li(x^2+1)", "1"},
        {"ei(x)", "x*ei(x)-exp(x)", "-2"},
        {"e1(x)", "x*e1(x)-exp(-x)", "2"},
        {"ci(x)", "x*ci(x)-sin(x)", "2"},
        {"si(x)", "x*si(x)+cos(x)", "0"},
        {"li(x)", "x*li(x)-ei(2*ln(x))", "1/2"},
        {"erf(x)", "x*erf(x)+exp(-x^2)/sqrt(acos(-1))", "1/2"},
        {"erfc(x)", "x*erfc(x)-exp(-x^2)/sqrt(acos(-1))", "-1/2"},
        {"digamma(x)", "ln(abs(gamma(x)))", "-1/3"},
        {"2*x*digamma(x^2+1)", "ln(gamma(x^2+1))", "1"},
        {"x^2+1/x", "x^3/3+ln(abs(x))", "-2"}
    };
    for (const auto &example : examples) {
        const auto input = expr(example.input, context);
        const auto result = take(calculus::antiderivative(input, x, context));
        CHECK(result.kind() == ResultKind::Conditional);
        const auto facts = take(Assumptions::create(result.conditions(), context));
        Context local({}, {}, facts);
        CHECK(equal(result.expression(), expr(example.expected, local), local));
        const auto derivative = take(calculus::differentiate(result.expression(), x, local));
        CHECK(derivative.kind() == ResultKind::Value);
        CHECK(equal(derivative.expression(), input, local));
        const auto point = expr(example.point, context);
        const auto slope = derivative_at(result.expression(), x, point, BindingDomain::Real, context);
        CHECK(slope.kind() == ResultKind::Value);
        const auto expected = take(substitute(input, take(rule(x, point, context)), context));
        const bool point_matches = equal(slope.expression(), expected, context);
        if (!point_matches) std::fprintf(stderr, "primitive of %s differentiated at %s: got %s, expected %s\n",
            example.input, example.point, take(display(slope.expression(), context)).c_str(),
            take(display(expected, context)).c_str());
        CHECK(point_matches);
    }
    const auto closed = [](const auto &self, const Expression &value) -> bool {
        const auto kind = value.kind();
        if (kind == ExpressionKind::Primitive || kind == ExpressionKind::Derivative ||
            kind == ExpressionKind::Integral || kind == ExpressionKind::Limit) return false;
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (!self(self, take(value.child(i)))) return false;
        return true;
    };
    {
        Context real({}, {}, take(Assumptions::create({{x, Property::Real}}, context)));
        for (const auto *text : {"1000000000*x^999999999*exp(x^1000000000)",
                                "(2*x+1000000000*x^1000000001)*exp(x^1000000000)"}) {
            const auto input = expr(text, real);
            const auto result = take(calculus::antiderivative(input, x, real));
            CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
            CHECK(closed(closed, result.expression()));
            const auto derivative = take(calculus::differentiate(result.expression(), x, real));
            CHECK(derivative.kind() == ResultKind::Value && derivative.conditions().empty());
            CHECK(equal(derivative.expression(), input, real));
            const auto zero = expr("0", context);
            const auto slope = derivative_at(result.expression(), x, zero, BindingDomain::Real, context);
            CHECK(slope.kind() == ResultKind::Value);
            CHECK(equal(slope.expression(), zero, context));
            const auto endpoint = take(calculus::evaluate_real(take(primitive(input,
                {x, zero, BindingDomain::Real}, context)), context));
            CHECK(endpoint.kind() == ResultKind::Value && endpoint.conditions().empty());
            CHECK(closed(closed, endpoint.expression()));
        }
    }
    CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);
    Context regular_context({}, {}, take(Assumptions::create(
        {{x, Property::Real}, {x, Property::Positive}, {expr("ln(x)", context), Property::Positive}}, context)));
    for (const auto *source : {"exp(x)*x^(-999999999/1000000000)",
                               "ln(x)^(-1000000001/1000000000)", "exp(x^3)",
                               "exp(x^1000000000)", "sinh(x^1000000000)", "gamma(x)"}) {
        const auto input = expr(source, context);
        const auto result = take(calculus::antiderivative(input, x, context));
        CHECK(result.kind() == ResultKind::Unevaluated);
        CHECK(!closed(closed, result.expression()));
        const auto derivative = take(calculus::differentiate(result.expression(), x, regular_context));
        CHECK(derivative.kind() == ResultKind::Value);
        CHECK(equal(derivative.expression(), input, regular_context));
    }

    for (const auto &example : {Example{"lambert_w(x)", "exp(lambert_w(x))*(lambert_w(x)^2-lambert_w(x)+1)", "0"},
             Example{"lambert_w_minus_one(x)", "exp(lambert_w_minus_one(x))*(lambert_w_minus_one(x)^2-lambert_w_minus_one(x)+1)", "-1/10"},
             Example{"elliptic_k(x)", "2*(elliptic_e(x)-(1-x)*elliptic_k(x))", "0"},
             Example{"elliptic_e(x)", "2*((1+x)*elliptic_e(x)-(1-x)*elliptic_k(x))/3", "0"}}) {
        const auto input = expr(example.input, context);
        const auto result = take(calculus::antiderivative(input, x, context));
        CHECK(result.kind() == ResultKind::Conditional && closed(closed, result.expression()));
        Context local({}, {}, take(Assumptions::create(result.conditions(), context)));
        CHECK(equal(result.expression(), expr(example.expected, local), local));
        const auto restored = take(decode(take(encode(result.expression(), context)), context));
        const auto point = expr(example.point, context);
        const auto slope = derivative_at(restored, x, point, BindingDomain::Real, context);
        CHECK(slope.kind() == ResultKind::Value);
        CHECK(equal(slope.expression(), take(substitute(input, take(rule(x, point, context)), context)), context));
    }

    const auto real = take(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, real);
    const auto growing = take(calculus::antiderivative(expr("exp(x^2)", context), x, real_context));
    CHECK(growing.kind() == ResultKind::Value && growing.conditions().empty());
    CHECK(take(semantics::query(growing.expression(), Property::Real, real_context)).verdict() == Verdict::Proven);
    const auto at_one = take(substitute(growing.expression(), take(rule(x, expr("1", context), context)), context));
    CHECK(std::abs(take(export_binary64(take(approximate(at_one, 25, context)), context)) -
        1.4626517459071816) < 1e-14);
    const auto gaussian = take(calculus::antiderivative(expr("exp(-x^2)", context), x, real_context));
    CHECK(gaussian.kind() == ResultKind::Value && gaussian.conditions().empty());
    const auto negative = take(Assumptions::create({{x, Property::Real},
        {expr("-x", context), Property::Positive}}, context));
    Context negative_context({}, {}, negative);
    const auto cosine = take(calculus::antiderivative(expr("cos(x)/x", context), x, negative_context));
    CHECK(equal(cosine.expression(), expr("ci(-x)", context), negative_context));
    const auto outside_real_strategy = take(calculus::antiderivative(expr("1/ln(x)", context), x, negative_context));
    CHECK(outside_real_strategy.kind() == ResultKind::Unevaluated);
    const auto imaginary = take(calculus::antiderivative(expr("complex(0,1)", context), x, real_context));
    CHECK(equal(imaginary.expression(), expr("complex(0,1)*x", context), real_context));
    auto invalid = calculus::antiderivative(x, expr("1", context), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    invalid = calculus::antiderivative(take(vector({x}, context)), x, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    Context exhausted(test::step_budget(0));
    invalid = calculus::antiderivative(expr("exp(x)/x", context), x, exhausted);
    CHECK(!invalid && invalid.error().code == ErrorCode::ResourceLimit);
    return 0;
}

static int scopes() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context);
    const auto input = expr("a*exp(x)/x", context);
    const auto result = take(calculus::antiderivative(input, x, context));
    CHECK(result.kind() != ResultKind::Unevaluated);
    const auto facts = take(Assumptions::create(result.conditions(), context));
    Context local({}, {}, facts);
    CHECK(equal(result.expression(), expr("a*ei(x)", context), local));
    const auto specialized = take(substitute(result.expression(), take(rule(a, x, context)), local));
    CHECK(equal(specialized, expr("x*ei(x)", context), local));
    CHECK(!result.expression().binding_scope());

    const auto bound = take(integral(expr("exp(-x^2)", context),
        {x, expr("0", context), a}, context));
    const auto finite_bound = take(Assumptions::create({{bound, Property::Finite}}, context));
    Context finite_context({}, {}, finite_bound);
    CHECK(take(semantics::query(bound, Property::Finite, finite_context)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(a, Property::Real, finite_context)).verdict() == Verdict::Undetermined);
    const auto derivative = take(lmcas::derivative(expr("x^2", context),
        {x, a, BindingDomain::Real}, context));
    const auto real_derivative = take(Assumptions::create({{derivative, Property::Real}}, context));
    Context derivative_context({}, {}, real_derivative);
    CHECK(take(semantics::query(derivative, Property::Real, derivative_context)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(a, Property::Real, derivative_context)).verdict() == Verdict::Undetermined);
    const auto with_bound = take(calculus::antiderivative(bound, x, context));
    CHECK(with_bound.kind() != ResultKind::Unevaluated);
    const auto bound_facts = take(Assumptions::create(with_bound.conditions(), context));
    Context bound_context({}, {}, bound_facts);
    CHECK(equal(with_bound.expression(), take(multiply(bound, x, context)), bound_context));
    for (const auto &condition : with_bound.conditions())
        CHECK(!same_structure(condition.subject, expr("exp(-x^2)", context)));
    CHECK(take(semantics::query(a, Property::Real, context)).verdict() == Verdict::Undetermined);
    return 0;
}

int unit_test_special_function_calculus(int, char **) {
    try {
        if (derivatives() || elliptic_and_jacobi_derivatives() || branch_domains() ||
            analytic_domains() || primitives() || scopes()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
