#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <string>
#include <string_view>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }

static bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto proof = take(semantics::equivalent(left, right, context));
    if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return true;
    std::fprintf(stderr, "unproved equality: %s == %s\n",
        take(display(left, context)).c_str(), take(display(right, context)).c_str());
    return false;
}

static bool contains(const Expression &value, ExpressionKind kind) {
    if (value.kind() == kind) return true;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (contains(take(value.child(i)), kind)) return true;
    return false;
}

static double sample(const Expression &value, const Expression &x, const Expression &point, Context &context) {
    const auto substituted = take(substitute(value, take(rule(x, point, context)), context));
    return take(export_binary64(take(approximate(substituted, 25, context)), context));
}

static bool close(double left, double right) {
    return std::abs(left - right) <= 5e-11 * std::max({1.0, std::abs(left), std::abs(right)});
}

struct Example {
    const char *input;
    const char *expected;
    const char *first;
    const char *second;
    const char *positive = nullptr;
    bool symbolic_increment = false;
};

static int certify(const Example &example) {
    Context context;
    const auto x = expr("x", context), input = expr(example.input, context);
    std::vector<semantics::Condition> source{{x, Property::Real}, {input, Property::Defined}, {input, Property::Real}};
    if (example.positive) source.push_back({expr(example.positive, context), Property::Positive});
    const auto facts = take(Assumptions::create(source, context));
    Context real({}, {}, facts);
    const auto result = take(calculus::antiderivative(input, x, real));
    if (contains(result.expression(), ExpressionKind::Primitive))
        std::fprintf(stderr, "unresolved primitive: %s\n", example.input);
    CHECK(result.kind() != ResultKind::Unevaluated);
    CHECK(!contains(result.expression(), ExpressionKind::Primitive));
    const auto conditions = take(Assumptions::create(result.conditions(), real));
    Context local({}, {}, conditions);
    auto derivative = take(calculus::differentiate(result.expression(), x, local));
    if (derivative.kind() == ResultKind::Unevaluated)
        derivative = take(calculus::evaluate_real(take(lmcas::derivative(
            result.expression(), {x, x, BindingDomain::Real}, local)), local));
    CHECK(derivative.kind() != ResultKind::Unevaluated);
    Context proof({}, {}, take(Assumptions::create(derivative.conditions(), local)));
    CHECK(equal(derivative.expression(), input, proof));
    const auto expected = expr(example.expected, context);
    auto expected_derivative = take(calculus::differentiate(expected, x, proof));
    if (expected_derivative.kind() == ResultKind::Unevaluated)
        expected_derivative = take(calculus::evaluate_real(take(lmcas::derivative(
            expected, {x, x, BindingDomain::Real}, proof)), proof));
    if (expected_derivative.kind() == ResultKind::Unevaluated)
        std::fprintf(stderr, "unresolved reference derivative: %s\n", example.expected);
    CHECK(expected_derivative.kind() != ResultKind::Unevaluated);
    Context reference({}, {}, take(Assumptions::create(expected_derivative.conditions(), proof)));
    CHECK(equal(expected_derivative.expression(), input, reference));
    const auto first = expr(example.first, context), second = expr(example.second, context);
    for (const auto &point : {first, second}) {
        for (const auto &condition : result.conditions()) {
            const auto subject = take(semantics::simplify(take(substitute(condition.subject,
                take(rule(x, point, context)), context)), context)).expression();
            const auto proof = take(semantics::query(condition.property == Property::Truth ? subject :
                take(approximate(subject, 30, context)), condition.property, context));
            CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
        }
        CHECK(close(sample(derivative.expression(), x, point, context), sample(input, x, point, context)));
    }
    // Compare increments so the arbitrary integration constant cancels.
    if (example.symbolic_increment) {
        const auto increment = [&](const Expression &value) {
            return take(subtract(
                take(substitute(value, take(rule(x, second, context)), context)),
                take(substitute(value, take(rule(x, first, context)), context)), context));
        };
        CHECK(equal(increment(result.expression()), increment(expected), context));
    } else {
        CHECK(close(sample(result.expression(), x, second, context) - sample(result.expression(), x, first, context),
            sample(expected, x, second, context) - sample(expected, x, first, context)));
    }
    return 0;
}

static int elementary_tables() {
    const Example examples[] = {
        {"x", "x^2/2", "-2", "3"},
        {"x^7", "x^8/8", "-2", "1"},
        {"x^(-3)", "-1/(2*x^2)", "-3", "-1"},
        {"x^(1/3)", "3*x^(4/3)/4", "1", "8", "x"},
        {"1/x", "ln(abs(x))", "-3", "-1"},
        {"abs(x)", "x*abs(x)/2", "-2", "3"},
        {"abs(x)", "x*abs(x)/2", "0", "2"},
        {"sqrt(x^2)", "x*abs(x)/2", "-2", "3"},
        {"abs(2*x+1)", "(2*x+1)*abs(2*x+1)/4", "-2", "1"},
        {"sqrt((3*x-1)^2)", "(3*x-1)*abs(3*x-1)/6", "-1", "1"},
        {"sqrt(x)", "2*x*sqrt(x)/3", "1", "4", "x"},
        {"sqrt(x)", "2*x*sqrt(x)/3", "1", "4"},
        {"sqrt(2*x+1)", "(2*x+1)*sqrt(2*x+1)/3", "0", "4"},
        {"exp(x)", "exp(x)", "-1", "1"},
        {"exp(3*x+2)", "exp(3*x+2)/3", "-1", "1"},
        {"2^x", "2^x/ln(2)", "-1", "2"},
        {"3^(2*x+1)", "3^(2*x+1)/(2*ln(3))", "-1", "1"},
        {"expm1(x)", "exp(x)-x", "-1", "1"},
        {"sin(x)", "-cos(x)", "-1", "1/2"},
        {"cos(x)", "sin(x)", "-1", "1/2"},
        {"sin(3*x+1)", "-cos(3*x+1)/3", "-1", "1/2"},
        {"cos(2*x-1)", "sin(2*x-1)/2", "-1", "1/2"},
        {"tan(x)", "-ln(abs(cos(x)))", "-1/2", "1/2"},
        {"cot(x)", "ln(abs(sin(x)))", "1/4", "1/2"},
        {"sec(x)", "ln(abs(sec(x)+tan(x)))", "-1/2", "1/2"},
        {"csc(x)", "-ln(abs(csc(x)+cot(x)))", "1/4", "1/2"},
        {"sin(x)/cos(x)", "-ln(abs(cos(x)))", "-1/2", "1/2"},
        {"cos(x)/sin(x)", "ln(abs(sin(x)))", "1/4", "1/2"},
        {"sec(x)^2", "tan(x)", "-1/2", "1/2"},
        {"csc(x)^2", "-cot(x)", "1/4", "1/2"},
        {"sec(x)*tan(x)", "sec(x)", "-1/2", "1/2"},
        {"csc(x)*cot(x)", "-csc(x)", "1/4", "1/2"},
        {"sin(x)^2", "x/2-sin(2*x)/4", "-1", "1/2"},
        {"cos(x)^2", "x/2+sin(2*x)/4", "-1", "1/2"},
        {"tan(x)^2", "tan(x)-x", "-1/2", "1/2"},
        {"ln(x)", "x*ln(x)-x", "1/2", "2", "x"},
        {"ln(x)/x", "ln(x)^2/2", "1/2", "2", "x"},
        {"log10(x)", "(x*ln(x)-x)/ln(10)", "1/2", "2", "x"},
        {"log(x,2)", "(x*ln(x)-x)/ln(2)", "1/2", "2", "x"},
        {"log1p(x)", "(1+x)*log1p(x)-x", "-1/2", "1", "1+x"},
        {"asin(x)", "x*asin(x)+sqrt(1-x^2)", "-1/2", "1/2", "1-x^2"},
        {"asin(2*x)", "x*asin(2*x)+sqrt(1-4*x^2)/2", "-1/4", "1/4"},
        {"acos(x)", "x*acos(x)-sqrt(1-x^2)", "-1/2", "1/2", "1-x^2"},
        {"atan(x)", "x*atan(x)-ln(1+x^2)/2", "-1", "2"},
        {"sinh(x)", "cosh(x)", "-1", "1"},
        {"cosh(x)", "sinh(x)", "-1", "1"},
        {"tanh(x)", "ln(cosh(x))", "-1", "1"},
        {"cosh(x)/sinh(x)", "ln(abs(sinh(x)))", "-2", "-1"},
        {"1/cosh(x)", "atan(sinh(x))", "-1", "1"},
        {"1/sinh(x)", "ln(abs(tanh(x/2)))", "-2", "-1"},
        {"1/cosh(x)^2", "tanh(x)", "-1", "1"},
        {"1/sinh(x)^2", "-cosh(x)/sinh(x)", "-2", "-1"},
        {"asinh(x)", "x*asinh(x)-sqrt(1+x^2)", "-1", "1"},
        {"acosh(x)", "x*acosh(x)-sqrt(x^2-1)", "2", "3", "x-1"},
        {"acosh(2*x+1)", "((2*x+1)*acosh(2*x+1)-sqrt((2*x+1)^2-1))/2", "1", "2"},
        {"atanh(x)", "x*atanh(x)+ln(1-x^2)/2", "-1/2", "1/2", "1-x^2"},
        {"atanh(2*x)", "x*atanh(2*x)+ln(1-4*x^2)/4", "-1/4", "1/4"},
        {"ln(x)^2", "x*(ln(x)^2-2*ln(x)+2)", "1/2", "2", "x"},
        {"atan(2*x+1)", "((2*x+1)*atan(2*x+1)-ln(1+(2*x+1)^2)/2)/2", "-1", "1"}
    };
    for (const auto &example : examples) {
        if (certify(example)) return 1;
    }
    return 0;
}

static int products_and_substitutions() {
    for (const auto *input : {"(ln(x)-1)/ln(x)^2", "1/ln(x)-1/ln(x)^2"}) {
        CHECK(certify({input, "x/ln(x)", "1/3", "1/2", "x"}) == 0);
        CHECK(certify({input, "x/ln(x)", "2", "3", "x"}) == 0);
    }
    for (const auto *input : {"exp(x)*(ln(x)+1/x)", "exp(x)*ln(x)+exp(x)/x"})
        CHECK(certify({input, "exp(x)*ln(x)", "1/2", "2", "x"}) == 0);
    CHECK(certify({"exp(x)*sin(x)", "exp(x)*(sin(x)-cos(x))/2", "0", "1"}) == 0);
    const Example examples[] = {
        {"x*exp(x)", "(x-1)*exp(x)", "-1", "2"},
        {"x^2*exp(x)", "(x^2-2*x+2)*exp(x)", "-1", "2"},
        {"x*cos(x)", "x*sin(x)+cos(x)", "-1", "2"},
        {"x*sin(x)", "-x*cos(x)+sin(x)", "-1", "2"},
        {"x*ln(x)", "x^2*ln(x)/2-x^2/4", "1/2", "2", "x"},
        {"x^2*ln(x)", "x^3*ln(x)/3-x^3/9", "1/2", "2", "x"},
        {"x*atan(x)", "(x^2+1)*atan(x)/2-x/2", "-1", "2"},
        {"x^3*acos(x)/sqrt(1-x^2)", "-(x^2+2)*sqrt(1-x^2)*acos(x)/3-2*x/3-x^3/9", "-1/2", "0", "1-x^2"},
        {"x^5*acos(x)/sqrt(1-x^2)", "(-sqrt(1-x^2)+2*(1-x^2)*sqrt(1-x^2)/3-(1-x^2)^2*sqrt(1-x^2)/5)*acos(x)-8*x/15-4*x^3/45-x^5/25", "0", "1/2", "1-x^2"},
        {"x*cos(x^2)", "sin(x^2)/2", "-1", "2"},
        {"2*x*sin(x^2)", "-cos(x^2)", "-1", "2"},
        {"3*x^2*exp(x^3)", "exp(x^3)", "-1", "1"},
        {"2*x*(1+x^2)^7", "(1+x^2)^8/8", "-1", "2"},
        {"(2*x+1)^13", "(2*x+1)^14/28", "-1/2", "1"},
        {"(2*x+1)^-1", "ln(abs(2*x+1))/2", "-2", "-1"},
        {"(2*x+1)^(-1/2)", "sqrt(2*x+1)", "0", "1"},
        {"2*x/(1+x^2)", "ln(1+x^2)", "-1", "2"},
        {"2*x*ln(1+x^2)/(1+x^2)", "ln(1+x^2)^2/2", "-1", "2"},
        {"2*x*sinh(x^2)", "cosh(x^2)", "-1", "2"},
        {"2*x*sec(x^2)^2", "tan(x^2)", "-1/2", "1/2"},
        {"2*x*sin(x^2)^2", "x^2/2-sin(2*x^2)/4", "-1/2", "1"},
        {"2*x/cosh(x^2)", "atan(sinh(x^2))", "-1", "2"},
        {"2*x*sqrt(1+x^2)", "2*(1+x^2)*sqrt(1+x^2)/3", "-1", "2"},
        {"x*cos(x^2)", "sin(x^2)/2", "0", "2"},
        {"x*exp(x^2)", "exp(x^2)/2", "0", "1"},
        {"(x+1)*cos(x^2+2*x)", "sin(x^2+2*x)/2", "-1", "1"},
        {"(x^2+1)*exp(3*x^3+9*x)", "exp(3*x^3+9*x)/9", "-1", "0"},
        {"x/(1+x^2)", "ln(1+x^2)/2", "0", "2"},
        {"x*ln(1+x^2)/(1+x^2)", "ln(1+x^2)^2/4", "0", "2"},
        {"x*sin(x^2)^2", "x^2/4-sin(2*x^2)/8", "0", "1"},
        {"x/cosh(x^2)", "atan(sinh(x^2))/2", "0", "1"},
        {"sin(x)*cos(cos(x))", "-sin(cos(x))", "0", "1"},
        {"3*sin(x)*cos(cos(x))", "-3*sin(cos(x))", "0", "1"},
        {"sin(x)*exp(2*cos(x))", "-exp(2*cos(x))/2", "0", "1"},
        {"cos(x)*exp(2*sin(x))", "exp(2*sin(x))/2", "0", "1"},
        {"3*sin(3*x)*cos(3*x)", "sin(3*x)^2/2", "0", "acos(-1)/6"},
        {"10*(x-2)*((x-2)^2+1)*cos(((x-2)^2+1)^2)",
            "5*sin(((x-2)^2+1)^2)/2", "2", "3"},
        {"6*sin(3*x)*cos(3*x)*exp(sin(3*x)^2)",
            "exp(sin(3*x)^2)", "0", "acos(-1)/6"},
        {"exp(x)*ln(x)", "exp(x)*ln(x)-ei(x)", "1/2", "2", "x", true},
        {"sin(x)*ln(x)", "-cos(x)*ln(x)+ci(x)", "1/2", "2", "x", true},
        {"cos(x)*ln(x)", "sin(x)*ln(x)-si(x)", "1/2", "2", "x", true},
        {"exp(x)*sin(x)", "exp(x)*(sin(x)-cos(x))/2", "-1", "1"},
        {"exp(2*x+1)*sin(3*x-1)", "exp(2*x+1)*(2*sin(3*x-1)-3*cos(3*x-1))/13", "-1", "1"},
        {"exp(2*x-1)*cos(3*x+1)", "exp(2*x-1)*(2*cos(3*x+1)+3*sin(3*x+1))/13", "-1", "1"},
        {"exp(-2*x)^(-1)*exp(-x)", "exp(x)", "-1", "1"},
        {"exp(2*x)/exp(2*x+1)", "x*exp(-1)", "-1", "1"},
        {"sin(x)^3", "-cos(x)+cos(x)^3/3", "-1", "1/2"},
        {"cos(x)^3", "sin(x)-sin(x)^3/3", "-1", "1/2"},
        {"sin(x)^2*cos(x)^2", "x/8-sin(4*x)/32", "-1", "1/2"},
        {"sin(x)^3*cos(x)^2", "-cos(x)^3/3+cos(x)^5/5", "-1", "1/2"},
        {"sin(x)^2*cos(x)^3", "sin(x)^3/3-sin(x)^5/5", "-1", "1/2"},
        {"sin(x)^4", "3*x/8-sin(2*x)/4+sin(4*x)/32", "-1", "1/2"},
        {"cos(x)^4", "3*x/8+sin(2*x)/4+sin(4*x)/32", "-1", "1/2"},
        {"sin(x)^4*cos(x)^4", "3*x/128-sin(4*x)/128+sin(8*x)/1024", "-1", "1/2"},
        {"tan(x)^3", "tan(x)^2/2+ln(abs(cos(x)))", "-1/2", "1/2"},
        {"tan(x)^4", "tan(x)^3/3-tan(x)+x", "-1/2", "1/2"},
        {"tan(x)^8", "tan(x)^7/7-tan(x)^5/5+tan(x)^3/3-tan(x)+x", "-1/2", "1/2"},
        {"sec(x)^4", "tan(x)+tan(x)^3/3", "-1/2", "1/2"},
        {"sec(x)^6", "tan(x)+2*tan(x)^3/3+tan(x)^5/5", "-1/2", "1/2"},
        {"sec(x)^8", "tan(x)+tan(x)^3+3*tan(x)^5/5+tan(x)^7/7", "-1/2", "1/2"},
        {"sin(2*x)*cos(3*x)", "cos(x)/2-cos(5*x)/10", "-1", "1/2"},
        {"cos(2*x)*cos(3*x)", "sin(x)/2+sin(5*x)/10", "-1", "1/2"},
        {"sin(2*x)*sin(3*x)", "sin(x)/2-sin(5*x)/10", "-1", "1/2"},
        {"sin(0*x+1)", "x*sin(1)", "-1", "2"},
        {"cos(0*x+1)", "x*cos(1)", "-1", "2"},
        {"exp(0*x+1)", "x*exp(1)", "-1", "2"},
        {"1^x", "x", "-1", "2"},
        {"exp(0*x+1)*sin(3*x)", "-exp(1)*cos(3*x)/3", "-1", "1/2"},
        {"exp(2*x)*cos(0*x+1)", "exp(2*x)*cos(1)/2", "-1", "1/2"}
    };
    for (const auto &example : examples) {
        if (certify(example)) return 1;
    }
    return 0;
}

static int parameters() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context), b = expr("b", context);
    const auto facts = take(Assumptions::create({{x, Property::Positive}, {a, Property::Positive},
        {b, Property::Real}, {expr("c", context), Property::Real}, {expr("d", context), Property::Real}}, context));
    const Example examples[] = {
        {"x^(a-1)", "x^a/a", "1", "2"},
        {"sin(a*x+1)", "-cos(a*x+1)/a", "1", "2"},
        {"exp(a*x+c)*sin(b*x+d)", "exp(a*x+c)*(a*sin(b*x+d)-b*cos(b*x+d))/(a^2+b^2)", "1", "2"},
        {"exp(a*x+c)*cos(b*x+d)", "exp(a*x+c)*(a*cos(b*x+d)+b*sin(b*x+d))/(a^2+b^2)", "1", "2"}
    };
    for (const auto &example : examples) {
        Context real({}, {}, facts);
        const auto input = expr(example.input, context);
        const auto result = take(calculus::antiderivative(input, x, real));
        CHECK(!contains(result.expression(), ExpressionKind::Primitive));
        const auto premises = take(Assumptions::create(result.conditions(), real));
        Context local({}, {}, premises);
        CHECK(equal(result.expression(), expr(example.expected, context), local));
        const auto slope = take(calculus::differentiate(result.expression(), x, local));
        CHECK(equal(slope.expression(), input, local));
    }
    const auto n = expr("n", context);
    const auto integer_facts = take(Assumptions::create({{x, Property::Real}, {x, Property::Nonzero},
        {n, Property::Integer}, {n, Property::Positive}}, context));
    for (const auto &example : {Example{"x^n", "x^(n+1)/(n+1)", "-2", "-1"},
        Example{"x^(-n-1)", "-x^(-n)/n", "-2", "-1"}}) {
        Context real({}, {}, integer_facts);
        const auto input = expr(example.input, context);
        const auto result = take(calculus::antiderivative(input, x, real));
        CHECK(!contains(result.expression(), ExpressionKind::Primitive));
        for (const auto &condition : result.conditions())
            CHECK(!(same_structure(condition.subject, x) && condition.property == Property::Positive));
        const auto premises = take(Assumptions::create(result.conditions(), real));
        Context local({}, {}, premises);
        CHECK(equal(result.expression(), expr(example.expected, context), local));
        CHECK(equal(take(calculus::differentiate(result.expression(), x, local)).expression(), input, local));
    }
    // Zero is a separate parameter case, not an inconsistent nonzero premise.
    const auto zero_facts = take(Assumptions::create({{x, Property::Real}, {a, Property::Real},
        {a, Property::Nonzero, false}}, context));
    for (const auto *source : {"sin(a*x+1)", "exp(a*x+1)", "cos(a*x+1)"}) {
        Context zero({}, {}, zero_facts);
        const auto input = expr(source, context);
        const auto result = take(calculus::antiderivative(input, x, zero));
        CHECK(!contains(result.expression(), ExpressionKind::Primitive));
        const auto premises = take(Assumptions::create(result.conditions(), zero));
        Context local({}, {}, premises);
        CHECK(equal(result.expression(), take(multiply(input, x, local)), local));
    }
    return 0;
}

static int chain_parameters() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context);
    const auto facts = take(Assumptions::create({{x, Property::Real}, {a, Property::Real}}, context));
    for (const auto &example : {
        Example{"a*x*cos(a*x^2)", "sin(a*x^2)/2", "0", "1"},
        Example{"a*sin(x)*cos(2*a*cos(x))", "-sin(2*a*cos(x))/2", "0", "1"},
        Example{"(a*x+1)*cos(a*x^2+2*x)", "sin(a*x^2+2*x)/2", "0", "1"}}) {
        Context real({}, {}, facts);
        const auto input = expr(example.input, context);
        const auto result = take(calculus::antiderivative(input, x, real));
        CHECK(!contains(result.expression(), ExpressionKind::Primitive));
        const auto premises = take(Assumptions::create(result.conditions(), real));
        Context local({}, {}, premises);
        CHECK(equal(result.expression(), expr(example.expected, context), local));
        CHECK(equal(take(calculus::differentiate(result.expression(), x, local)).expression(), input, local));
        for (const auto *parameter : {"0", "-2"}) {
            for (const auto *point : {"0", "1/2"}) {
                for (const auto &condition : result.conditions()) {
                    auto subject = take(substitute(condition.subject,
                        take(rule(a, expr(parameter, context), context)), context));
                    subject = take(substitute(subject, take(rule(x, expr(point, context), context)), context));
                    subject = take(semantics::simplify(subject, context)).expression();
                    const auto evaluated = condition.property == Property::Truth ? subject :
                        take(approximate(subject, 30, context));
                    const auto proof = take(semantics::query(evaluated, condition.property, context));
                    if (proof.verdict() != (condition.truth ? Verdict::Proven : Verdict::Disproven))
                        std::fprintf(stderr, "condition for %s, a=%s, x=%s: property=%d truth=%d subject=%s\n",
                            example.input, parameter, point, static_cast<int>(condition.property), condition.truth,
                            take(display(subject, context)).c_str());
                    CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
                }
            }
        }
    }
    const auto zero_facts = take(Assumptions::create({{x, Property::Real}, {a, Property::Real},
        {a, Property::Nonzero, false}}, context));
    Context zero({}, {}, zero_facts);
    const auto degenerate = take(calculus::antiderivative(expr("x*cos(a*x^2)", context), x, zero));
    CHECK(!contains(degenerate.expression(), ExpressionKind::Primitive));
    CHECK(equal(degenerate.expression(), expr("x^2/2", context), zero));

    for (const auto &coefficient : {take(import_binary64(0.30000000000000004, context)),
        take(approximate(expr("1.23456789012345678901234567890123456789", context), 40, context))}) {
        Context real({}, {}, facts);
        const auto argument = take(multiply(coefficient, expr("x^2", context), context));
        const auto input = take(multiply(take(multiply(coefficient, x, context)),
            take(apply(Function::Cos, argument, context)), context));
        const auto result = take(calculus::antiderivative(input, x, real));
        CHECK(!contains(result.expression(), ExpressionKind::Primitive));
        CHECK(result.expression().precision() == coefficient.precision());
        const auto retained = [&](const auto &self, const Expression &value) -> bool {
            if (same_structure(value, coefficient)) return true;
            for (std::size_t i = 0; i < value.child_count(); ++i)
                if (self(self, take(value.child(i)))) return true;
            return false;
        };
        CHECK(retained(retained, result.expression()));
        const auto expected = take(divide(take(apply(Function::Sin, argument, context)), expr("2", context), context));
        for (const auto *point : {"0", "1"})
            CHECK(close(sample(result.expression(), x, expr(point, context), context),
                sample(expected, x, expr(point, context), context)));
    }
    const auto unmatched = take(calculus::antiderivative(expr("(x^2+x)*sin(x^3)", context), x, context));
    CHECK(contains(unmatched.expression(), ExpressionKind::Primitive));
    return 0;
}

static int candidate_conditions() {
    Context context;
    const auto x = expr("x", context);
    const auto facts = take(Assumptions::create({{x, Property::Real}}, context));
    for (const auto *source : {"(x^2+x)*sin(x^3)", "exp(x^2)*sin(x)",
        "sin(x^2)*cos(x)", "ln(1+x^2)*exp(x^2)"}) {
        Context real({}, {}, facts);
        const auto result = take(calculus::antiderivative(expr(source, context), x, real));
        for (const auto &condition : result.conditions()) {
            const auto subject = take(semantics::simplify(take(substitute(condition.subject,
                take(rule(x, expr("0", context), context)), context)), context)).expression();
            const auto proof = take(semantics::query(subject, condition.property, context));
            CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
        }
        CHECK(take(semantics::query(x, Property::Nonzero, real)).verdict() == Verdict::Undetermined);
    }
    const auto hole = take(calculus::antiderivative(expr("x*cos(x)/x", context), x, context));
    bool retained = false;
    for (const auto &condition : hole.conditions()) {
        const auto subject = take(semantics::simplify(take(substitute(condition.subject,
            take(rule(x, expr("0", context), context)), context)), context)).expression();
        const auto proof = take(semantics::query(subject, condition.property, context));
        if (proof.verdict() == (condition.truth ? Verdict::Disproven : Verdict::Proven)) retained = true;
    }
    CHECK(retained);
    return 0;
}

static void symbols(const Expression &value, std::set<std::string> &names) {
    if (value.kind() == ExpressionKind::Symbol) names.emplace(value.symbol_name());
    for (std::size_t i = 0; i < value.child_count(); ++i) symbols(take(value.child(i)), names);
}

static int capture_and_large_powers() {
    Context context;
    const auto x = expr("x", context);
    const auto facts = take(Assumptions::create({{x, Property::Real},
        {expr("__lin_sub_u__", context), Property::Real}, {expr("INT_CYCLE_0", context), Property::Real},
        {expr("INT_CYCLE_1", context), Property::Nonzero, false},
        {expr("__lin_sub_u__1", context), Property::Positive}}, context));
    Context real({}, {}, facts);
    const auto input = expr("exp(2*x)*sin(3*x+__lin_sub_u__)+INT_CYCLE_0", context);
    const auto result = take(calculus::antiderivative(input, x, real));
    CHECK(!contains(result.expression(), ExpressionKind::Primitive));
    std::set<std::string> names;
    symbols(result.expression(), names);
    CHECK(names == (std::set<std::string>{"x", "__lin_sub_u__", "INT_CYCLE_0"}));
    const auto premises = take(Assumptions::create(result.conditions(), real));
    Context local({}, {}, premises);
    CHECK(equal(result.expression(), expr("exp(2*x)*(2*sin(3*x+__lin_sub_u__)-3*cos(3*x+__lin_sub_u__))/13+INT_CYCLE_0*x", context), local));
    CHECK(equal(take(calculus::differentiate(result.expression(), x, local)).expression(), input, local));

    Budget budget;
    budget.max_expansion_terms = 128;
    budget.max_integer_bits = 256;
    for (const auto &example : {Example{"x^9007199254740993", "x^9007199254740994/9007199254740994", "-1", "1"},
        Example{"(2*x+1)^9007199254740993", "(2*x+1)^9007199254740994/18014398509481988", "-1", "0"},
        Example{"x^(-9007199254740993)", "-x^(-9007199254740992)/9007199254740992", "-1", "1"}}) {
        Context bounded(budget, {}, facts);
        const auto source = expr(example.input, context);
        const auto primitive = take(calculus::antiderivative(source, x, bounded));
        CHECK(!contains(primitive.expression(), ExpressionKind::Primitive));
        const auto assumptions = take(Assumptions::create(primitive.conditions(), bounded));
        Context certificate(budget, {}, assumptions);
        CHECK(equal(primitive.expression(), expr(example.expected, context), certificate));
        CHECK(equal(take(calculus::differentiate(primitive.expression(), x, certificate)).expression(), source, certificate));
    }
    return 0;
}

static int exponential_coordinates() {
    for (const char *source : {"1/(exp(x)-exp(-x))", "exp(x)/(exp(2*x)-1)", "1/(2*sinh(x))"}) {
        for (bool bounded : {false, true}) {
            Budget budget;
            if (bounded) budget.max_steps = 10'000'000;
            Context context(budget);
            const auto x = expr("x", context), input = expr(source, context);
            const auto answer = take(calculus::antiderivative(input, x, context));
            if (answer.kind() == ResultKind::Unevaluated) std::fprintf(stderr, "unresolved exponential: %s\n", source);
            CHECK(answer.kind() != ResultKind::Unevaluated);
            CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
            Context base;
            auto facts = answer.conditions();
            facts.push_back({x, Property::Real});
            Context proof({}, {}, take(Assumptions::create(facts, base)));
            const auto derivative = take(calculus::differentiate(answer.expression(), x, proof));
            CHECK(derivative.kind() != ResultKind::Unevaluated);
            CHECK(equal(derivative.expression(), input, proof));
            for (const char *point_text : {"-2", "-1", "1", "2"}) {
                Context numeric;
                const auto point = expr(point_text, numeric);
                for (const auto &condition : answer.conditions()) {
                    const auto subject = take(substitute(condition.subject, take(rule(x, point, numeric)), numeric));
                    const auto known = take(semantics::query(condition.property == Property::Truth ? subject :
                        take(approximate(subject, 30, numeric)), condition.property, numeric));
                    CHECK(known.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
                }
                CHECK(close(sample(derivative.expression(), x, point, numeric), sample(input, x, point, numeric)));
            }
            const auto expected = expr("ln(abs(tanh(x/2)))/2", base);
            facts.push_back({expr("tanh(x/2)", base), Property::Nonzero});
            Context reference({}, {}, take(Assumptions::create(facts, base)));
            CHECK(equal(take(calculus::differentiate(expected, x, reference)).expression(), input, reference));
        }
    }
    for (const auto &example : {
        Example{"exp(x/2)/(exp(x)-1)", "ln(abs(exp(x/2)-1))-ln(1+exp(x/2))", "-2", "-1"},
        Example{"1/(1+exp(x/2+1))", "x-2*ln(1+exp(x/2+1))", "-1", "1"},
        Example{"(1+exp(-x))^(-2)", "ln(1+exp(x))+1/(1+exp(x))", "-1", "1"},
        Example{"exp(0*x+1)", "exp(1)*x", "-1", "1"}})
        CHECK(certify(example) == 0);
    for (const char *source : {"1/(exp(x^2)-exp(-x))", "1/(exp(a*x)-exp(x))", "x/(1+exp(x))"}) {
        Context context;
        const auto answer = take(calculus::antiderivative(expr(source, context), expr("x", context), context));
        CHECK(answer.kind() == ResultKind::Unevaluated);
        CHECK(contains(answer.expression(), ExpressionKind::Primitive));
    }
    return 0;
}

static int compound_coordinates() {
    struct Compound {
        const char *variable, *phase, *coefficient, *input, *expected;
        const char *phase_value, *coefficient_value, *zero, *stationary;
    };
    const Compound examples[] = {
        {"z", "b", "c", "3*sin(3*z+b)*cos(3*z+b)/(1+c*sin(3*z+b)^4)",
            "atan(sqrt(c)*sin(3*z+b)^2)/(2*sqrt(c))", "2", "7", "-2/3",
            "(acos(-1)/2-2)/3"},
        {"w", "_primitive_u", "d",
            "-5*cos(5*w+_primitive_u)*sin(5*w+_primitive_u)/(1+d*cos(5*w+_primitive_u)^4)",
            "atan(sqrt(d)*cos(5*w+_primitive_u)^2)/(2*sqrt(d))", "-1", "11",
            "(acos(-1)/2+1)/5", "1/5"}
    };
    for (const auto &example : examples) {
        Context base;
        const auto z = expr(example.variable, base), phase = expr(example.phase, base);
        const auto coefficient = expr(example.coefficient, base), input = expr(example.input, base);
        const auto facts = take(Assumptions::create({{z, Property::Real}, {phase, Property::Real},
            {coefficient, Property::Positive}}, base));
        Context context({}, {}, facts);
        const auto answer = take(calculus::antiderivative(input, z, context));
        CHECK(answer.kind() != ResultKind::Unevaluated);
        CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
        for (const auto &condition : answer.conditions()) {
            if (condition.scope) continue;
            const auto names = take(free_variables(condition.subject, base));
            if (std::any_of(names.begin(), names.end(), [&](const auto &name) { return same_structure(name, z); })) continue;
            const auto proof = take(semantics::query(condition, context));
            CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        }
        Context local({}, {}, take(Assumptions::create(answer.conditions(), context)));
        const auto derivative = take(calculus::differentiate(answer.expression(), z, local));
        CHECK(derivative.kind() != ResultKind::Unevaluated);
        CHECK(equal(derivative.expression(), input, local));
        const auto specialize = [&](Expression value) {
            value = take(substitute(value, take(rule(phase, expr(example.phase_value, base), base)), base));
            return take(substitute(value,
                take(rule(coefficient, expr(example.coefficient_value, base), base)), base));
        };
        const auto actual = specialize(answer.expression()), expected = specialize(expr(example.expected, base));
        const auto first = expr(example.zero, base), second = expr(example.stationary, base);
        for (const auto &point : {first, second}) {
            for (const auto &condition : answer.conditions()) {
                const auto subject = take(substitute(specialize(condition.subject), take(rule(z, point, base)), base));
                const auto proof = take(semantics::query(condition.property == Property::Truth ? subject :
                    take(approximate(subject, 30, base)), condition.property, base));
                CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
            }
            CHECK(close(sample(specialize(derivative.expression()), z, point, base),
                sample(specialize(input), z, point, base)));
        }
        CHECK(close(sample(actual, z, second, base) - sample(actual, z, first, base),
            sample(expected, z, second, base) - sample(expected, z, first, base)));
        CHECK(take(semantics::query(z, Property::Nonzero, context)).verdict() == Verdict::Undetermined);
    }

    Context base;
    const auto z = expr("z", base), zero = expr("0", base);
    Context context({}, {}, take(Assumptions::create({{z, Property::Real}}, base)));
    const auto input = expr("2*z*cos(z^2)*(1+sin(sin(z^2)^3))", base);
    const auto answer = take(calculus::antiderivative(input, z, context));
    CHECK(answer.kind() == ResultKind::Unevaluated);
    std::vector<Expression> leaves;
    const auto collect = [&](const auto &self, const Expression &value) -> void {
        if (value.kind() == ExpressionKind::Primitive) { leaves.push_back(value); return; }
        for (std::size_t i = 0; i < value.child_count(); ++i) self(self, take(value.child(i)));
    };
    collect(collect, answer.expression());
    CHECK(leaves.size() == 1);
    Context local({}, {}, take(Assumptions::create(answer.conditions(), context)));
    const auto solved = take(substitute(answer.expression(), take(rule(leaves[0], zero, local)), local));
    CHECK(equal(solved, expr("sin(z^2)", local), local));
    const auto residual = take(add(take(calculus::differentiate(solved, z, local)).expression(),
        take(leaves[0].child(0)), local));
    CHECK(equal(residual, input, local));

    const auto unsupported = expr("cos(z)*sin(sin(z)^3)", context);
    const auto held = take(calculus::antiderivative(unsupported, z, context));
    CHECK(held.kind() == ResultKind::Unevaluated);
    CHECK(held.expression().kind() == ExpressionKind::Primitive);
    CHECK(same_structure(take(held.expression().child(0)), unsupported));
    for (const auto &condition : held.conditions()) {
        for (const auto *point : {"0", "acos(-1)/2"}) {
            const auto subject = take(substitute(condition.subject, take(rule(z, expr(point, base), base)), base));
            const auto proof = take(semantics::query(condition.property == Property::Truth ? subject :
                take(approximate(subject, 30, base)), condition.property, base));
            CHECK(proof.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
        }
    }
    const auto holed = expr("z*cos(z)*sin(z)/(z*(1+sin(z)^4))", context);
    const auto hole = take(calculus::antiderivative(holed, z, context));
    CHECK(!contains(hole.expression(), ExpressionKind::Primitive));
    bool retained = false;
    for (const auto &condition : hole.conditions()) {
        const auto subject = take(semantics::simplify(take(substitute(condition.subject,
            take(rule(z, zero, base)), base)), base)).expression();
        const auto proof = take(semantics::query(subject, condition.property, base));
        if (proof.verdict() == (condition.truth ? Verdict::Disproven : Verdict::Proven)) retained = true;
    }
    CHECK(retained);
    return 0;
}

static int sampled_compositions() {
    struct Composition { const char *input; const char *points[2]; };
    const Composition examples[] = {
        {"sin(x)^9*cos(2*x)^2", {"-2/5", "3/5"}},
        {"sin(x)^11*cos(3*x)^2", {"-2/5", "3/5"}},
        {"(x^2+1)*sin(x)^3*cos(2*x)/3", {"-2/5", "3/5"}},
        {"sin(x)^10*cos(x)^3", {"-2/5", "3/5"}},
        {"sec(x)^10", {"-2/5", "3/5"}},
        {"tan(x)^12", {"-2/5", "3/5"}},
        {"exp(sin(x))*(x*cos(x)^3-sin(x))/cos(x)^2", {"-1/3", "2/5"}},
        {"exp(sin(x)+2)*(3*x^2+(x^3-2)*cos(x)-1-sin(x)/cos(x)^2)", {"-1/3", "2/5"}},
        {"exp(sin(x)-1)*(4*x^3+2*x+(x^4+x^2+3)*cos(x)-1-sin(x)/cos(x)^2)", {"-1/3", "2/5"}},
        {"x^2*ln(x)^3", {"1/2", "3/2"}},
        {"asinh(x)^2", {"0", "3/2"}},
        {"ln(x+sqrt(1+x^2))^2", {"0", "3/2"}},
        {"ln((x-2)+sqrt(1+(x-2)^2))^2", {"1/2", "5/4"}},
        {"ln(3*(x+1)+sqrt(4+9*(x+1)^2))^2", {"-2", "-1/2"}},
        {"asin(x)^3", {"0", "2/5"}},
        {"sqrt(1-x^2)*asin(x)", {"-1/2", "2/5"}},
        {"asinh(x)^3", {"-1/2", "3/2"}}
    };
    for (const auto &example : examples) {
        Context base;
        const auto x = expr("x", base), input = expr(example.input, base);
        Context context({}, {}, take(Assumptions::create({{x, Property::Real},
            {input, Property::Defined}, {input, Property::Real}}, base)));
        const auto answer = take(calculus::antiderivative(input, x, context));
        if (contains(answer.expression(), ExpressionKind::Primitive))
            std::fprintf(stderr, "unresolved composition: %s\n", example.input);
        CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
        Context local({}, {}, take(Assumptions::create(answer.conditions(), context)));
        auto derivative = take(calculus::differentiate(answer.expression(), x, local));
        if (derivative.kind() == ResultKind::Unevaluated)
            derivative = take(calculus::evaluate_real(take(lmcas::derivative(
                answer.expression(), {x, x, BindingDomain::Real}, local)), local));
        CHECK(derivative.kind() != ResultKind::Unevaluated);
        for (const auto *point_text : example.points) {
            const auto point = expr(point_text, base), h = expr("1/100000", base);
            for (const auto &condition : answer.conditions()) {
                auto subject = take(substitute(condition.subject, take(rule(x, point, base)), base));
                if (condition.property != Property::Truth) subject = take(approximate(subject, 30, base));
                CHECK(take(semantics::query(subject, condition.property, base)).verdict() ==
                    (condition.truth ? Verdict::Proven : Verdict::Disproven));
            }
            const auto expected = sample(input, x, point, base);
            CHECK(close(sample(derivative.expression(), x, point, base), expected));
            const auto above = take(add(point, h, base)), below = take(subtract(point, h, base));
            const auto difference = (sample(answer.expression(), x, above, base) -
                sample(answer.expression(), x, below, base)) / 2e-5;
            CHECK(std::abs(difference - expected) < 2e-7 * std::max(1.0, std::abs(expected)));
        }
    }
    return 0;
}

static int inverse_circular_parts() {
    struct Sample {
        const char *variable;
        const char *source;
        const char *points[3];
        const char *holes[2];
    };
    const Sample samples[] = {
        {"x", "x*acos(x)/sqrt(1-x^2)", {"-1/2", "0", "1/2"}, {"-1", "1"}},
        {"x", "x^3*acos(x)/sqrt(1-x^2)", {"-1/2", "0", "1/2"}, {"-1", "1"}},
        {"x", "(x^5+2*x^3)*acos(x)/sqrt(1-x^2)", {"-1/2", "0", "1/2"}, {"-1", "1"}},
        {"z", "(2*z-1)^3*asin(2*z-1)/sqrt(1-(2*z-1)^2)",
            {"1/4", "1/2", "3/4"}, {"0", "1"}}
    };
    for (const auto &example : samples) {
        Context setup;
        const auto x = expr(example.variable, setup);
        Context context({}, {}, take(Assumptions::create({{x, Property::Real}}, setup)));
        const auto input = expr(example.source, context);
        const auto answer = take(calculus::antiderivative(input, x, context));
        if (contains(answer.expression(), ExpressionKind::Primitive))
            std::fprintf(stderr, "unresolved inverse circular product: %s\n", example.source);
        CHECK(answer.kind() != ResultKind::Unevaluated);
        CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
        Context local({}, {}, take(Assumptions::create(answer.conditions(), context)));
        auto derivative = take(calculus::differentiate(answer.expression(), x, local));
        if (derivative.kind() == ResultKind::Unevaluated)
            derivative = take(calculus::evaluate_real(take(lmcas::derivative(
                answer.expression(), {x, x, BindingDomain::Real}, local)), local));
        CHECK(derivative.kind() != ResultKind::Unevaluated);
        Context proof({}, {}, take(Assumptions::create(derivative.conditions(), local)));
        CHECK(equal(derivative.expression(), input, proof));
        for (const auto *point_text : example.points) {
            const auto point = expr(point_text, setup), h = expr("1/100000", setup);
            for (const auto &condition : answer.conditions()) {
                auto subject = take(substitute(condition.subject, take(rule(x, point, setup)), setup));
                if (condition.property != Property::Truth) subject = take(approximate(subject, 30, setup));
                CHECK(take(semantics::query(subject, condition.property, setup)).verdict() ==
                    (condition.truth ? Verdict::Proven : Verdict::Disproven));
            }
            const auto expected = sample(input, x, point, setup);
            CHECK(close(sample(derivative.expression(), x, point, setup), expected));
            const auto above = take(add(point, h, setup)), below = take(subtract(point, h, setup));
            const auto difference = (sample(answer.expression(), x, above, setup) -
                sample(answer.expression(), x, below, setup)) / 2e-5;
            CHECK(std::abs(difference - expected) < 2e-7 * std::max(1.0, std::abs(expected)));
        }
        for (const auto *hole_text : example.holes) {
            const auto point = expr(hole_text, setup);
            bool excluded = false;
            for (const auto &condition : answer.conditions()) {
                const auto subject = substitute(condition.subject, take(rule(x, point, setup)), setup);
                if (!subject) {
                    CHECK(subject.error().code == ErrorCode::Domain);
                    excluded = true;
                    continue;
                }
                const auto verdict = take(semantics::query(subject.value(), condition.property, setup)).verdict();
                excluded |= verdict == (condition.truth ? Verdict::Disproven : Verdict::Proven);
            }
            CHECK(excluded);
            const auto request = take(primitive(input, {x, point, BindingDomain::Real}, setup));
            const auto invalid = calculus::evaluate_real(request, setup);
            CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
        }
    }
    return 0;
}

static int exponential_zero_strata() {
    struct Sample { const char *source; bool circular; };
    const Sample samples[] = {
        {"exp(a*x)", false},
        {"exp(a*x+1)", false},
        {"1/exp(a*x+1)", false},
        {"exp(a*x)*cos(b*x)", true},
        {"exp(a*x+1)*cos(b*x-2)", true},
        {"exp(a*x+1)*sin(b*x-2)", true},
        {"cos(b*x-2)/exp(a*x+1)", true}
    };
    for (const auto &sample_case : samples) {
        Context base;
        const auto x = expr("x", base), a = expr("a", base), b = expr("b", base);
        Context context({}, {}, take(Assumptions::create(
            {{x, Property::Real}, {a, Property::Real}, {b, Property::Real}}, base)));
        const auto source = expr(sample_case.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context));
        CHECK(answer.kind() != ResultKind::Unevaluated);
        CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
        const char *frequencies[] = {"0", "-2", "2"};
        for (const char *rate : {"-2", "0", "2"}) {
            for (std::size_t index = 0; index < (sample_case.circular ? 3u : 1u); ++index) {
                const std::vector<Rule> parameters{
                    take(rule(a, expr(rate, base), base)),
                    take(rule(b, expr(frequencies[index], base), base))};
                const auto specialize = [&](Expression value) {
                    for (const auto &replacement : parameters) value = take(substitute(value, replacement, base));
                    return value;
                };
                const auto actual = specialize(answer.expression()), expected = specialize(source);
                std::vector<semantics::Condition> facts;
                for (const auto &condition : answer.conditions())
                    facts.push_back(take(semantics::substitute(condition, parameters, base)));
                Context local({}, {}, take(Assumptions::create(std::move(facts), context)));
                auto derivative = take(calculus::differentiate(actual, x, local));
                if (derivative.kind() == ResultKind::Unevaluated)
                    derivative = take(calculus::evaluate_real(take(lmcas::derivative(
                        actual, {x, x, BindingDomain::Real}, local)), local));
                CHECK(derivative.kind() != ResultKind::Unevaluated);
                Context proof({}, {}, take(Assumptions::create(derivative.conditions(), local)));
                CHECK(equal(derivative.expression(), expected, proof));
                for (const char *point : {"-1/3", "2/5"}) {
                    const auto replacement = take(rule(x, expr(point, base), base));
                    for (const auto &condition : answer.conditions()) {
                        auto specialized = take(semantics::substitute(condition, parameters, base));
                        specialized = take(semantics::substitute(specialized, replacement, base));
                        const auto known = take(semantics::query(specialized, base));
                        CHECK(known.verdict() == Verdict::Proven && known.conditions().empty());
                    }
                }
            }
        }
    }
    Context base;
    const auto x = expr("x", base), a = expr("a", base), k = expr("k", base);
    Context context({}, {}, take(Assumptions::create(
        {{x, Property::Real}, {a, Property::Real}, {k, Property::Real}}, base)));
    const auto answer = take(calculus::antiderivative(expr("exp(a*x+1)/k", context), x, context));
    Context domain({}, {}, take(Assumptions::create(answer.conditions(), context)));
    const auto hole = take(semantics::query(k, Property::Nonzero, domain));
    CHECK(hole.verdict() == Verdict::Proven && hole.conditions().empty());
    return 0;
}

static int frequency_strata() {
    for (const char *source : {"exp(a*x)/(1+exp(3*a*x/2))", "(x^2+1)*sin(a*x)*cos(2*a*x)",
        "(x+1)*sin(a*x+1)*cos(b*x-2)", "(x^2-x+2)*sin(a*x+1)^2*cos(b*x-2)", "sin(a*x)^11"}) {
        Context base;
        const auto x = expr("x", base), a = expr("a", base), b = expr("b", base), input = expr(source, base);
        std::set<std::string> names;
        symbols(input, names);
        Context context({}, {}, take(Assumptions::create({{x, Property::Real}, {a, Property::Real},
            {b, Property::Real}}, base)));
        const auto answer = take(calculus::antiderivative(input, x, context));
        if (contains(answer.expression(), ExpressionKind::Primitive))
            std::fprintf(stderr, "unresolved parameter composition: %s\n", source);
        CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
        for (const auto *a_text : {"-2", "0", "2"}) {
            const char *frequencies[] = {"-2", "0", "2", "-4", "4"};
            for (std::size_t index = 0; index < (names.count("b") ? 5u : 3u); ++index) {
                const auto *b_text = frequencies[index];
                const auto specialize = [&](Expression value) {
                    value = take(substitute(value, take(rule(a, expr(a_text, base), base)), base));
                    return take(substitute(value, take(rule(b, expr(b_text, base), base)), base));
                };
                const auto actual = specialize(answer.expression()), expected = specialize(input);
                std::vector<semantics::Condition> facts;
                const std::vector<Rule> parameters{
                    take(rule(a, expr(a_text, base), base)), take(rule(b, expr(b_text, base), base))};
                for (const auto &condition : answer.conditions())
                    facts.push_back(take(semantics::substitute(condition, parameters, base)));
                Context local({}, {}, take(Assumptions::create(std::move(facts), context)));
                auto derivative = take(calculus::differentiate(actual, x, local));
                if (derivative.kind() == ResultKind::Unevaluated) {
                    const auto request = take(lmcas::derivative(
                        actual, {x, x, BindingDomain::Real}, local));
                    derivative = take(calculus::evaluate_real(request, local));
                }
                CHECK(derivative.kind() != ResultKind::Unevaluated);
                for (const auto *point_text : {"-1/3", "2/5"}) {
                    const auto point = expr(point_text, base), h = expr("1/100000", base);
                    for (const auto &condition : answer.conditions()) {
                        auto subject = take(substitute(specialize(condition.subject), take(rule(x, point, base)), base));
                        if (condition.property != Property::Truth) subject = take(approximate(subject, 30, base));
                        CHECK(take(semantics::query(subject, condition.property, base)).verdict() ==
                            (condition.truth ? Verdict::Proven : Verdict::Disproven));
                    }
                    const auto difference = (sample(actual, x, take(add(point, h, base)), base) -
                        sample(actual, x, take(subtract(point, h, base)), base)) / 2e-5;
                    const auto value = sample(expected, x, point, base);
                    CHECK(std::abs(difference - value) < 2e-7 * std::max(1.0, std::abs(value)));
                    for (const auto &condition : derivative.conditions()) {
                        auto subject = take(substitute(condition.subject, take(rule(x, point, base)), base));
                        if (condition.property != Property::Truth) subject = take(approximate(subject, 30, base));
                        CHECK(take(semantics::query(subject, condition.property, base)).verdict() ==
                            (condition.truth ? Verdict::Proven : Verdict::Disproven));
                    }
                    CHECK(close(sample(derivative.expression(), x, point, base), value));
                }
            }
        }
    }
    Context context;
    const auto x = expr("x", context);
    {
        const auto a = expr("a", context);
        Context zero({}, {}, take(Assumptions::create({{x, Property::Real}, {a, Property::Real},
            {a, Property::Zero}}, context)));
        const auto answer = take(calculus::antiderivative(expr("exp(a*x)/(1+exp(3*a*x/2))", context), x, zero));
        CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
        CHECK(equal(answer.expression(), expr("x/2", context), zero));
        for (const auto &condition : answer.conditions())
            CHECK(take(semantics::query(condition, zero)).verdict() == Verdict::Proven);
    }
    for (const char *source : {"exp(sin(x))", "2*exp(sin(x))", "exp(x^3+x)"}) {
        const auto input = expr(source, context);
        const auto answer = take(calculus::antiderivative(input, x, context));
        CHECK(answer.kind() == ResultKind::Unevaluated);
        CHECK(answer.expression().kind() == ExpressionKind::Primitive);
        CHECK(same_structure(take(answer.expression().child(0)), input));
    }
    const auto holed = expr("x*exp(sin(x))*(x*cos(x)^3-sin(x))/(x*cos(x)^2)", context);
    const auto answer = take(calculus::antiderivative(holed, x, context));
    CHECK(!contains(answer.expression(), ExpressionKind::Primitive));
    bool excluded = false;
    for (const auto &condition : answer.conditions()) {
        const auto subject = take(substitute(condition.subject, take(rule(x, expr("0", context), context)), context));
        const auto proof = take(semantics::query(subject, condition.property, context));
        excluded |= proof.verdict() == (condition.truth ? Verdict::Disproven : Verdict::Proven);
    }
    CHECK(excluded);
    return 0;
}

static int failures() {
    Context context;
    const auto x = expr("x", context), input = expr("exp(2*x)*sin(3*x)", context);
    Budget budget;
    budget.max_steps = 0;
    Context exhausted(budget);
    const auto steps = calculus::antiderivative(input, x, exhausted);
    CHECK(!steps && steps.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_depth = 1;
    Context shallow(budget);
    const auto depth = calculus::antiderivative(input, x, shallow);
    CHECK(!depth && depth.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_output_nodes = 1;
    Context small(budget);
    const auto output = calculus::antiderivative(input, x, small);
    CHECK(!output && output.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto cancellation = calculus::antiderivative(input, x, cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    const auto chain = expr("6*sin(3*x)*cos(3*x)*exp(sin(3*x)^2)", context);
    Budget finite_budget;
    finite_budget.max_steps = 1000000;
    Context finite(finite_budget);
    const auto compatible = take(calculus::antiderivative(chain, x, finite));
    CHECK(!contains(compatible.expression(), ExpressionKind::Primitive));
    Context limited_output(budget);
    const auto limited_chain = calculus::antiderivative(chain, x, limited_output);
    CHECK(!limited_chain && limited_chain.error().code == ErrorCode::ResourceLimit);
    const auto cancelled_chain = calculus::antiderivative(chain, x, cancelled);
    CHECK(!cancelled_chain && cancelled_chain.error().code == ErrorCode::Cancelled);
    const auto unresolved = take(calculus::antiderivative(expr("x^x", context), x, context));
    CHECK(contains(unresolved.expression(), ExpressionKind::Primitive));
    return 0;
}

int main(int argc, char **argv) {
    const struct { const char *name; int (*run)(); } cases[] = {
        {"elementary_tables", elementary_tables},
        {"products_and_substitutions", products_and_substitutions},
        {"parameters", parameters},
        {"exponential_zero_strata", exponential_zero_strata},
        {"chain_parameters", chain_parameters},
        {"candidate_conditions", candidate_conditions},
        {"capture_and_large_powers", capture_and_large_powers},
        {"exponential_coordinates", exponential_coordinates},
        {"compound_coordinates", compound_coordinates},
        {"sampled_compositions", sampled_compositions},
        {"inverse_circular_parts", inverse_circular_parts},
        {"frequency_strata", frequency_strata},
        {"failures", failures}
    };
    bool selected = argc == 1;
    try {
        for (const auto &test : cases) {
            if (argc != 1 && test.name != std::string_view(argv[1])) continue;
            selected = true;
            if (test.run()) return 1;
        }
        if (!selected) return 2;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
