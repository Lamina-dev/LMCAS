#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <string_view>
#include <thread>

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
static Expression expr(const char *text, Context &context) { return take(parse(text, context)); }
static bool equal(const Expression &a, const Expression &b, Context &context) {
    const auto proof = take(semantics::equivalent(a, b, context));
    const bool equal = proof.verdict() == Verdict::Proven && proof.conditions().empty();
    if (!equal)
        std::fprintf(stderr, "unproved equality: %s == %s\n",
            take(display(a, context)).c_str(), take(display(b, context)).c_str());
    return equal;
}
static Expression derivative_at(const char *body, const char *point, BindingDomain domain, Context &context) {
    return take(derivative(expr(body, context), {expr("x", context), expr(point, context), domain}, context));
}
static Expression limit_at(const char *body, const char *point, Context &context,
    LimitDirection direction = LimitDirection::Both, BindingDomain domain = BindingDomain::Real) {
    return take(lmcas::limit(expr(body, context), {expr("x", context), expr(point, context), domain, direction}, context));
}
static bool limit_equal(const Expression &input, const char *expected, Context &context) {
    const auto result = take(calculus::limit(input, context));
    const auto *answer = std::get_if<semantics::Result>(&result);
    return answer && answer->kind() == ResultKind::Value && answer->conditions().empty() &&
        equal(answer->expression(), expr(expected, context), context);
}

static int derivatives() {
    Context context;
    struct Sample { const char *body; const char *point; const char *expected; };
    const Sample samples[] = {
        {"tan(x)", "0", "1"}, {"sec(x)", "0", "0"},
        {"sinh(x)", "0", "1"}, {"cosh(x)", "0", "0"},
        {"tanh(x)", "0", "1"}, {"asinh(x)", "0", "1"},
        {"acosh(x)", "5/3", "3/4"}, {"atanh(x)", "1/2", "4/3"},
        {"expm1(3*x)", "0", "3"}, {"log1p(3*x)", "0", "3"}
    };
    for (const auto domain : {BindingDomain::Real, BindingDomain::Complex}) {
        for (const auto &sample : samples) {
            const auto result = take(calculus::differentiate(derivative_at(sample.body, sample.point, domain, context), context));
            CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
            CHECK(equal(result.expression(), expr(sample.expected, context), context));
        }
    }
    // Check quotient-rule residuals, rather than comparing with a second copy
    // of the derivative expression returned by the implementation.
    struct Residual { const char *body; const char *denominator; const char *numerator; };
    const Residual residuals[] = {
        {"tan(x)", "cos(x)^2", "1"}, {"cot(x)", "sin(x)^2", "-1"},
        {"sec(x)", "cos(x)^2", "sin(x)"}, {"csc(x)", "sin(x)^2", "-cos(x)"},
        {"tanh(x)", "cosh(x)^2", "1"}, {"asinh(x)", "sqrt(1+x^2)", "1"},
        {"acosh(x)", "sqrt(x-1)*sqrt(x+1)", "1"},
        {"atanh(x)", "1-x^2", "1"}, {"log1p(x)", "1+x", "1"}
    };
    for (const auto &sample : residuals) {
        std::vector<semantics::Condition> conditions;
        conditions.reserve(3);
        conditions.push_back({expr("x", context), Property::Real});
        if (std::string_view(sample.body) == "acosh(x)")
            conditions.push_back({expr("x-1", context), Property::Positive});
        else if (std::string_view(sample.body) == "atanh(x)") {
            conditions.push_back({expr("1-x", context), Property::Positive});
            conditions.push_back({expr("1+x", context), Property::Positive});
        } else if (std::string_view(sample.body) == "log1p(x)")
            conditions.push_back({expr("1+x", context), Property::Positive});
        else {
            conditions.push_back({expr("sin(x)", context), Property::Nonzero});
            conditions.push_back({expr("cos(x)", context), Property::Nonzero});
        }
        const auto facts = take(Assumptions::create(std::move(conditions), context));
        Context regular({}, {}, facts);
        const auto result = take(calculus::differentiate(expr(sample.body, context), expr("x", context), regular));
        CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
        const auto residual = take(subtract(take(multiply(result.expression(), expr(sample.denominator, context), regular)),
            expr(sample.numerator, context), regular));
        CHECK(equal(take(algebra::expand(residual, regular)).expression(), expr("0", context), regular));
    }
    const auto equation = expr("y-tan(x)", context);
    const auto conditional = take(calculus::implicit_differentiate(equation, expr("x", context), expr("y", context), context));
    CHECK(conditional && conditional->kind() == ResultKind::Conditional);
    bool pole_premise = false, equation_premise = false;
    for (const auto &condition : conditional->conditions()) {
        pole_premise |= condition.property == Property::Nonzero && condition.truth &&
            same_structure(condition.subject, expr("cos(x)", context));
        equation_premise |= condition.property == Property::Nonzero && !condition.truth &&
            same_structure(condition.subject, equation);
    }
    CHECK(pole_premise && equation_premise);
    const auto facts = take(Assumptions::create(conditional->conditions(), context));
    Context on_curve({}, {}, facts);
    CHECK(equal(take(multiply(conditional->expression(), expr("cos(x)^2", context), on_curve)), expr("1", context), on_curve));
    return 0;
}

static int real_trigonometric() {
    Context context;
    const auto z = expr("z", context), b = expr("b", context);
    const auto assumptions = take(Assumptions::create({{z, Property::Real}, {b, Property::Real}}, context));
    Context real({}, {}, assumptions);
    struct Sample { const char *body; const char *expected; const char *half; const char *whole; };
    const Sample samples[] = {
        {"ln(tan(z/2))-cos(z)*ln(tan(z))", "sin(z)*ln(tan(z))", "tan(z/2)", "tan(z)"},
        {"ln(tan((3*z+b)/2))-cos(3*z+b)*ln(tan(3*z+b))", "3*sin(3*z+b)*ln(tan(3*z+b))",
         "tan((3*z+b)/2)", "tan(3*z+b)"},
        {"ln(tan((b-2*z)/2))-cos(b-2*z)*ln(tan(b-2*z))", "-2*sin(b-2*z)*ln(tan(b-2*z))",
         "tan((b-2*z)/2)", "tan(b-2*z)"}
    };
    for (const auto &sample : samples) {
        const auto request = take(derivative(expr(sample.body, context), {z, z, BindingDomain::Real}, context));
        const auto result = take(calculus::evaluate_real(request, real));
        CHECK(result.kind() == ResultKind::Conditional);
        const auto facts = take(Assumptions::create(result.conditions(), real));
        Context regular({}, {}, facts);
        CHECK(equal(result.expression(), expr(sample.expected, context), regular));
        for (const auto *argument : {sample.half, sample.whole})
            CHECK(take(semantics::query(expr(argument, context), Property::Positive, regular)).verdict() == Verdict::Proven);
    }
    const auto body = expr(samples[0].body, context);
    const auto invalid = take(derivative(body, {z, expr("0", context), BindingDomain::Real}, context));
    const auto undefined = calculus::evaluate_real(invalid, context);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    const auto request = take(derivative(body, {z, expr("acos(-1)/4", context), BindingDomain::Real}, context));
    const auto result = take(calculus::evaluate_real(request, context));
    CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
    CHECK(equal(result.expression(), expr("0", context), context));
    return 0;
}

static int branches() {
    Context context;
    struct Sample { const char *body; const char *point; const char *expected; };
    const Sample samples[] = {
        {"log1p(x)", "-2", "-1"}, {"atanh(x)", "2", "-1/3"},
        {"acosh(x)", "0", "complex(0,-1)"}, {"acosh(x)", "-5/3", "-3/4"}
    };
    for (const auto &sample : samples) {
        const auto real = take(calculus::differentiate(derivative_at(sample.body, sample.point, BindingDomain::Real, context), context));
        CHECK(real.kind() == ResultKind::Value && equal(real.expression(), expr(sample.expected, context), context));
        const auto input = derivative_at(sample.body, sample.point, BindingDomain::Complex, context);
        const auto complex = take(calculus::differentiate(input, context));
        CHECK(complex.kind() == ResultKind::Unevaluated && same_structure(complex.expression(), input));
    }
    for (const auto *body : {"acosh(1+x^2)", "asinh(complex(0,1)+x^2)"}) {
        const auto input = derivative_at(body, "0", BindingDomain::Complex, context);
        const auto result = take(calculus::differentiate(input, context));
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), input));
    }
    for (const auto *body : {"cot(x)", "csc(x)", "log1p(x-1)", "atanh(x+1)"}) {
        const auto result = calculus::differentiate(derivative_at(body, "0", BindingDomain::Complex, context), context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    for (const auto &sample : {
        Sample{"asinh(x)", "complex(0,3/5)", "5/4"},
        Sample{"atanh(x)", "complex(0,1)", "1/2"},
        Sample{"log1p(x)", "complex(-1,1)", "complex(0,-1)"}}) {
        const auto result = take(calculus::differentiate(
            derivative_at(sample.body, sample.point, BindingDomain::Complex, context), context));
        CHECK(result.kind() == ResultKind::Value && equal(result.expression(), expr(sample.expected, context), context));
    }
    for (const auto *body : {"log1p(x)", "atanh(x)", "acosh(x)", "asinh(complex(0,1)*x)"}) {
        const char *point = std::string_view(body) == "log1p(x)" ? "-2" :
            std::string_view(body) == "acosh(x)" ? "0" : "2";
        const auto input = limit_at(body, point, context, LimitDirection::Both, BindingDomain::Complex);
        const auto result = take(calculus::limit(input, context));
        const auto *answer = std::get_if<semantics::Result>(&result);
        CHECK(answer && answer->kind() == ResultKind::Unevaluated && same_structure(answer->expression(), input));
    }
    const auto invalid = calculus::limit(limit_at("log1p(x)", "-2", context), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    return 0;
}

static int finite_limits() {
    Context context;
    struct Sample { const char *body; const char *expected; };
    const Sample samples[] = {
        {"expm1(x)/x", "1"}, {"log1p(x)/x", "1"},
        {"(expm1(x)-x)/x^2", "1/2"}, {"(log1p(x)-x)/x^2", "-1/2"},
        {"(expm1(x)-x-x^2/2)/x^3", "1/6"},
        {"(log1p(x)-x+x^2/2)/x^3", "1/3"},
        {"tan(x)/x", "1"}, {"x*cot(x)", "1"}, {"x*csc(x)", "1"},
        {"(sec(x)-1)/x^2", "1/2"}, {"sinh(x)/x", "1"},
        {"(cosh(x)-1)/x^2", "1/2"}, {"tanh(x)/x", "1"},
        {"asinh(x)/x", "1"}, {"atanh(x)/x", "1"}
    };
    for (const auto domain : {BindingDomain::Real, BindingDomain::Complex})
        for (const auto &sample : samples)
            CHECK(limit_equal(limit_at(sample.body, "0", context, LimitDirection::Both, domain), sample.expected, context));
    for (const auto *body : {"cot(x)", "csc(x)"}) {
        CHECK(limit_equal(limit_at(body, "0", context, LimitDirection::FromAbove), "infinity(1)", context));
        CHECK(limit_equal(limit_at(body, "0", context, LimitDirection::FromBelow), "infinity(-1)", context));
        CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(take(calculus::limit(limit_at(body, "0", context), context))));
    }
    for (const auto *body : {"tan(x)", "sec(x)"}) {
        const char *point = "atan(infinity(1))";
        CHECK(limit_equal(limit_at(body, point, context, LimitDirection::FromAbove), "infinity(-1)", context));
        CHECK(limit_equal(limit_at(body, point, context, LimitDirection::FromBelow), "infinity(1)", context));
        CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(
            take(calculus::limit(limit_at(body, point, context), context))));
        CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(
            take(calculus::limit(limit_at(body, point, context, LimitDirection::Both, BindingDomain::Complex), context))));
        const auto pole = calculus::differentiate(derivative_at(body, point, BindingDomain::Complex, context), context);
        CHECK(!pole && pole.error().code == ErrorCode::Domain);
    }
    CHECK(limit_equal(limit_at("cot(x)", "2*atan(infinity(1))", context, LimitDirection::FromAbove), "infinity(1)", context));
    CHECK(limit_equal(limit_at("csc(x)", "2*atan(infinity(1))", context, LimitDirection::FromAbove), "infinity(-1)", context));
    CHECK(limit_equal(limit_at("log1p(x)", "-1", context, LimitDirection::FromAbove), "infinity(-1)", context));
    CHECK(limit_equal(limit_at("atanh(x)", "1", context, LimitDirection::FromBelow), "infinity(1)", context));
    CHECK(limit_equal(limit_at("atanh(x)", "-1", context, LimitDirection::FromAbove), "infinity(-1)", context));
    CHECK(limit_equal(limit_at("acosh(x)", "1", context, LimitDirection::FromAbove), "0", context));
    return 0;
}

static int tails() {
    Context context;
    struct Sample { const char *body; const char *point; const char *expected; };
    const Sample samples[] = {
        {"expm1(x)", "infinity(-1)", "-1"}, {"expm1(x)", "infinity(1)", "infinity(1)"},
        {"sinh(x)", "infinity(-1)", "infinity(-1)"}, {"sinh(x)", "infinity(1)", "infinity(1)"},
        {"cosh(x)", "infinity(-1)", "infinity(1)"}, {"cosh(x)", "infinity(1)", "infinity(1)"},
        {"tanh(x)", "infinity(-1)", "-1"}, {"tanh(x)", "infinity(1)", "1"},
        {"asinh(x)", "infinity(-1)", "infinity(-1)"}, {"asinh(x)/x", "infinity(1)", "0"},
        {"acosh(x)", "infinity(1)", "infinity(1)"}, {"log1p(x)", "infinity(1)", "infinity(1)"},
        {"atanh(1/x)", "infinity(1)", "0"}, {"sinh(x)/cosh(x)", "infinity(1)", "1"},
        {"sinh(x)/cosh(x)", "infinity(-1)", "-1"}, {"cosh(x)/exp(x)", "infinity(1)", "1/2"},
        {"x^2/cosh(x)", "infinity(1)", "0"}, {"x^2/cosh(x)", "infinity(-1)", "0"}
    };
    for (const auto &sample : samples)
        CHECK(limit_equal(limit_at(sample.body, sample.point, context), sample.expected, context));
    for (const auto *body : {"tan(x)", "cot(x)", "sec(x)", "csc(x)"})
        CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(take(calculus::limit(limit_at(body, "infinity(1)", context), context))));
    const auto asymptotes = take(calculus::asymptotes(expr("tanh(x)", context), expr("x", context), context));
    CHECK(asymptotes && asymptotes->horizontal.size() == 2 && asymptotes->vertical.empty() && asymptotes->oblique.empty());
    bool positive = false, negative = false;
    for (const auto &height : asymptotes->horizontal) {
        positive |= equal(height, expr("1", context), context);
        negative |= equal(height, expr("-1", context), context);
    }
    CHECK(positive && negative);
    const auto exponential = take(calculus::asymptotes(expr("expm1(x)", context), expr("x", context), context));
    CHECK(exponential && exponential->horizontal.size() == 1 && exponential->vertical.empty() && exponential->oblique.empty());
    CHECK(equal(exponential->horizontal.front(), expr("-1", context), context));
    CHECK(!take(calculus::asymptotes(expr("cot(x)", context), expr("x", context), context)));
    return 0;
}

static int scope_and_resources() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    auto input = take(derivative(expr("expm1(x+y)", context), {x, expr("0", context), BindingDomain::Complex}, context));
    input = take(substitute(input, take(rule(y, x, context)), context));
    CHECK(input.binding_scope()->variable != "x");
    const auto result = take(calculus::differentiate(input, context));
    CHECK(result.kind() == ResultKind::Value && equal(result.expression(), expr("exp(x)", context), context));
    const auto node = limit_at("(log1p(x)-x)/x^2+y", "0", context);
    auto captured = take(substitute(node, take(rule(y, x, context)), context));
    CHECK(captured.binding_scope()->variable != "x");
    captured = take(substitute(captured, take(rule(x, expr("2", context), context)), context));
    CHECK(limit_equal(captured, "3/2", context));
    const auto request = limit_at("(expm1(x)-x-x^2/2)/x^3", "0", context);
    for (int policy = 0; policy < 3; ++policy) {
        Budget budget;
        if (policy == 0) budget.max_steps = 0;
        if (policy == 1) budget.max_depth = 1;
        if (policy == 2) budget.max_expansion_terms = 1;
        Context limited(budget);
        const auto failed = calculus::limit(request, limited);
        CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = calculus::differentiate(input, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto failed = calculus::limit(request, context);
        wrong_thread = !failed && failed.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    CHECK(limit_equal(request, "1/6", context));
    CHECK(limit_equal(request, "1/6", context));
    return 0;
}

int main() {
    try {
        CHECK(derivatives() == 0);
        CHECK(real_trigonometric() == 0);
        CHECK(branches() == 0);
        CHECK(finite_limits() == 0);
        CHECK(tails() == 0);
        CHECK(scope_and_resources() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
