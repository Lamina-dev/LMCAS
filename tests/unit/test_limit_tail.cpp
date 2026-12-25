#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using test::value;

Expression expression(const char *text, Context &context) {
    return value(parse(text, context));
}

bool equal(const Expression &a, const Expression &b, Context &context) {
    if (value(semantics::equivalent(a, b, context)).verdict() == semantics::Verdict::Proven) return true;
    const bool exponential = a.function() == Function::Exp && b.function() == Function::Exp;
    const auto difference = value(subtract(exponential ? value(a.child(0)) : a,
        exponential ? value(b.child(0)) : b, context));
    const auto reduced = value(algebra::cancel(difference, context));
    return reduced.kind() == semantics::ResultKind::Value && reduced.conditions().empty() &&
        value(semantics::equivalent(reduced.expression(), value(integer(0, context)), context)).verdict() ==
            semantics::Verdict::Proven;
}

bool tails() {
    struct Sample { const char *source; int tail; const char *expected; };
    const Sample samples[] = {
        {"x/x^2", 1, "0"}, {"(3*x^2+x)/(2*x^2+1)", 1, "3/2"},
        {"-2*x^2/x^2", 1, "-2"}, {"x^2/exp(x)", 1, "0"}, {"x^10/exp(x)", 1, "0"},
        {"ln(x)/x", 1, "0"}, {"exp(-x)", 1, "0"}, {"x^2/(x^2+1)", -1, "1"},
        {"exp(x)", -1, "0"}, {"1/x", -1, "0"},
        {"sin(1/x)", 1, "0"}, {"sin(1/x)", -1, "0"},
        {"(x+sin(x))/x", 1, "1"}, {"(x+sin(x))/x", -1, "1"},
        {"cos(1/x)", 1, "1"}, {"cos(1/x)", -1, "1"},
        {"x*exp(-ln(x))", 1, "1"}, {"x*exp(-x)", 1, "0"},
        {"exp(x)*(exp(1/x+exp(-x))-exp(1/x))", 1, "1"},
        {"exp(x)*(sin(1/x+exp(-x))-sin(1/x))", 1, "1"},
         {"exp(x)*(exp(1/x+exp(-sqrt(2)*x))-exp(1/x))", 1, "0"},
         {"exp(x)*(sin(1/x+exp(-pi*x))-sin(1/x))", 1, "0"},
         {"exp(x)*(exp(1/x+exp(-sqrt(2)*x)+exp(-x))-exp(1/x))", 1, "1"},
        {"exp(exp(x))*(exp(1/x+exp(-exp(x)))-exp(1/x))", 1, "1"},
        {"x^x*(exp(1/x+x^(-x))-exp(1/x))", 1, "1"},
        {"exp(-2*x)*(exp(1/x+exp(2*x))-exp(1/x))", -1, "1"},
        {"exp(2*x)*(exp(1/x+exp(-x))-exp(1/x)-exp(1/x-x))", 1, "1/2"},
        {"exp(2*x)*(exp(1/x+exp(-x))-exp(1/x)-exp(-x)*exp(1/x))", 1, "1/2"},
        {"exp(x)*(ln(1+1/x+exp(-x))-ln(1+1/x))", 1, "1"},
        {"x*(exp(1/ln(x)+1/x)-exp(1/ln(x)))", 1, "1"},
        {"x^2*(exp(1/ln(x)+1/x)-exp(1/ln(x))*(1+1/x))", 1, "1/2"},
        {"ln(x)*exp(x)*(ln(ln(x)+exp(-x))-ln(ln(x)))", 1, "1"},
        {"x^10*exp(-x)", 1, "0"}, {"x*exp(-sqrt(x))", 1, "0"},
        {"x-sqrt(x^2+x)", 1, "-1/2"}, {"sqrt(4*x^2+3*x)-2*x", 1, "3/4"},
        {"sqrt(x^2+3*x)-sqrt(x^2+x)", 1, "1"},
        {"(1+1/x)^x", 1, "exp(1)"}, {"x^(1/x)", 1, "1"},
        {"sin(x)/x", 1, "0"}, {"exp(x)/x^10", 1, "infinity(1)"},
         {"(sin(x)^2+cos(x^2))/x", 1, "0"}, {"exp(sin(x))*exp(-x)", 1, "0"},
         {"x*sin(x)/x^2", 1, "0"}, {"x^3*cos(x)*exp(-x)", 1, "0"},
         {"x*(2+sin(x))", 1, "infinity(1)"}, {"x*(2+sin(x))", -1, "infinity(-1)"},
         {"x/(3+cos(x))", 1, "infinity(1)"}, {"x*exp(cos(x))", -1, "infinity(-1)"},
         {"x+sin(x)*cos(x^2)", 1, "infinity(1)"},
         {"sin(x)^2+cos(x)^2", 1, "1"}, {"sin(x)/(2+cos(x))/x", -1, "0"},
        {"(2/pi*atan(x))^x", 1, "exp(-2/pi)"},
        {"(2/pi*atan(3*x))^(5*x)", 1, "exp(-10/(3*pi))"},
        {"(2/pi*atan(2*x+3))^(7*x)", 1, "exp(-7/pi)"},
        {"(-2/pi*atan(2*x))^x", -1, "exp(1/pi)"},
        {"x*(atan(3+1/x)-atan(3))", 1, "1/10"},
        {"atan(x)", -1, "-pi/2"},
        {"integral(t,0,x,atan(t)^2)/sqrt(x^2+1)", 1, "pi^2/4"},
        {"integral(t,0,x,atan(3*t)^2)/sqrt(9*x^2+5)", 1, "pi^2/12"},
        {"integral(t,-2,2*x,2+1/(1+t^2))/(3*x)", 1, "4/3"},
        {"integral(t,0,x,1/(1+t^2))/x", 1, "0"},
        {"integral(x,0,x,atan(x)^2)/sqrt(x^2+1)", 1, "pi^2/4"},
        {"x^3/x", 1, "infinity(1)"}, {"x^3", -1, "infinity(-1)"}
    };
    for (const auto &sample : samples) {
        Context context;
        auto request = value(lmcas::limit(expression(sample.source, context),
            {expression("x", context), value(infinity(sample.tail < 0 ? InfinitySign::Negative : InfinitySign::Positive, context)),
             BindingDomain::Real, LimitDirection::Both}, context));
        auto result = calculus::limit(request, context);
        if (!result) std::fprintf(stderr, "%s: %s (%zu steps)\n", sample.source, result.error().message, context.steps_used());
        CHECK(result);
        const auto *answer = std::get_if<semantics::Result>(&result.value());
        if (!answer || answer->kind() != semantics::ResultKind::Value || !answer->conditions().empty()) {
            std::fprintf(stderr, "unresolved: %s (%zu steps)\n", sample.source, context.steps_used());
            if (answer) std::fprintf(stderr, "actual=%s (%zu conditions)\n",
                value(display(answer->expression(), context)).c_str(), answer->conditions().size());
        }
        CHECK(answer && answer->kind() == semantics::ResultKind::Value);
        CHECK(answer->conditions().empty());
        const bool matches = equal(answer->expression(), expression(sample.expected, context), context);
        if (!matches) std::fprintf(stderr, "%s: actual=%s expected=%s\n", sample.source,
            value(display(answer->expression(), context)).c_str(), sample.expected);
        CHECK(matches);
    }
    Context setup;
    const auto k = expression("k", setup), m = expression("m", setup);
    const auto positive = value(Assumptions::create(
        {{k, semantics::Property::Positive}, {m, semantics::Property::Real}}, setup));
    Context parameters({}, {}, positive);
    const auto parameter_request = expression(
        "limit(\"real\",\"both\",x,infinity(1),(2/pi*atan(k*x))^(m*x))", parameters);
    const auto parameter_result = value(calculus::limit(parameter_request, parameters));
    const auto *parameter_answer = std::get_if<semantics::Result>(&parameter_result);
    CHECK(parameter_answer && parameter_answer->kind() == semantics::ResultKind::Value);
    CHECK(equal(parameter_answer->expression(), expression("exp(-2*m/(pi*k))", parameters), parameters));
    const auto a = expression("A", setup), b = expression("B", setup);
    const auto nonzero = value(Assumptions::create(
        {{k, semantics::Property::Real}, {k, semantics::Property::Nonzero},
         {a, semantics::Property::Positive}, {b, semantics::Property::Nonnegative}}, setup));
    Context average_parameters({}, {}, nonzero);
    const auto average_request = expression(
        "limit(\"real\",\"both\",x,infinity(1),integral(t,0,x,atan(k*t)^2)/sqrt(A*x^2+B))", average_parameters);
    const auto average_result = value(calculus::limit(average_request, average_parameters));
    const auto *average_answer = std::get_if<semantics::Result>(&average_result);
    CHECK(average_answer && average_answer->kind() == semantics::ResultKind::Value);
    CHECK(equal(average_answer->expression(), expression("pi^2/(4*sqrt(A))", average_parameters), average_parameters));
    return true;
}

bool oscillation() {
    for (int sign : {-1, 1}) {
         for (const auto *source : {"sin(x)", "cos(x)", "sin(x^3)", "2*sin(x)+1",
             "x*sin(x)", "x*(1+cos(x))", "sin(x)^2", "abs(cos(x))", "sin(x)*cos(x)",
             "sin(x)+cos(x)", "exp(sin(x))", "x^2*sin(x^3)^2", "tan(x)/x", "x*cot(x)"}) {
            Context context;
            auto request = value(lmcas::limit(expression(source, context),
                {expression("x", context), value(infinity(sign < 0 ? InfinitySign::Negative : InfinitySign::Positive, context)),
                 BindingDomain::Real, LimitDirection::Both}, context));
            auto result = value(calculus::limit(request, context));
            CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(result));
            CHECK(value(semantics::query(request, semantics::Property::Defined, context)).verdict() == semantics::Verdict::Disproven);
        }
    }
     for (const auto *source : {"sin(1/x)", "exp(1/x)", "cos(1/x)/x", "sin(1/x)^2"}) {
        Context context;
        auto request = value(lmcas::limit(expression(source, context),
            {expression("x", context), expression("0", context), BindingDomain::Real, LimitDirection::Both}, context));
        CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(value(calculus::limit(request, context))));
    }
    Context context;
    auto squeeze = value(lmcas::limit(expression("x*sin(1/x)", context),
        {expression("x", context), expression("0", context), BindingDomain::Real, LimitDirection::Both}, context));
    const auto result = value(calculus::limit(squeeze, context));
    const auto *answer = std::get_if<semantics::Result>(&result);
    CHECK(answer && answer->kind() == semantics::ResultKind::Value);
    CHECK(value(numeric_equal(answer->expression(), expression("0", context), context)));
    return true;
}

bool domains() {
    for (const auto *source : {"ln(-x)", "sqrt(-exp(-x))"}) {
        Context context;
        auto request = value(lmcas::limit(expression(source, context),
            {expression("x", context), value(infinity(InfinitySign::Positive, context)), BindingDomain::Real, LimitDirection::Both}, context));
        const auto result = calculus::limit(request, context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    Context context;
    auto request = value(lmcas::limit(expression("call(\"g\",1,x)", context),
        {expression("x", context), value(infinity(InfinitySign::Positive, context)), BindingDomain::Real, LimitDirection::Both}, context));
    const auto result = value(calculus::limit(request, context));
    const auto *answer = std::get_if<semantics::Result>(&result);
    CHECK(answer && answer->kind() == semantics::ResultKind::Unevaluated);
    CHECK(same_structure(answer->expression(), request));
    const auto singular = expression(
        "limit(\"real\",\"both\",x,infinity(1),integral(t,0,x,1/t)/x)", context);
    const auto singular_result = calculus::limit(singular, context);
    if (singular_result) {
        const auto *singular_answer = std::get_if<semantics::Result>(&singular_result.value());
        CHECK(singular_answer && singular_answer->kind() == semantics::ResultKind::Unevaluated);
        CHECK(same_structure(singular_answer->expression(), singular));
    } else {
        CHECK(singular_result.error().code == ErrorCode::Domain);
    }
    return true;
}
} // namespace
int unit_test_limit_tail(int, char **) { return tails() && oscillation() && domains() ? 0 : 1; }
