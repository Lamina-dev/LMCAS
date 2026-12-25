#include <lmcas/calculus.hpp>
#include <lmcas/expansions.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <string>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using semantics::ResultKind;
using semantics::Verdict;

Expression expr(const char *source, Context &context) { return test::value(parse(source, context)); }
bool equal(const Expression &a, const Expression &b, Context &context) {
    const auto result = test::value(semantics::equivalent(a, b, context));
    return result.verdict() == Verdict::Proven && result.conditions().empty();
}
calculus::LimitResult limit_at(const char *source, const char *point, Context &context,
    LimitDirection direction = LimitDirection::Both, BindingDomain domain = BindingDomain::Real) {
    const auto request = test::value(lmcas::limit(expr(source, context),
        {expr("x", context), expr(point, context), domain, direction}, context));
    return test::value(calculus::limit(request, context));
}
bool limit_value(const calculus::LimitResult &result, const char *expected, Context &context) {
    const auto *value = std::get_if<semantics::Result>(&result);
    CHECK(value && value->kind() == ResultKind::Value && value->conditions().empty());
    CHECK(equal(value->expression(), expr(expected, context), context));
    return true;
}

bool finite_limits() {
    struct Example { const char *source; const char *point; const char *expected; };
    const Example examples[] = {
        {"beta(x,2*x)", "1", "beta(1,2)"},
        {"beta(x,2)", "-1/2", "beta(-1/2,2)"},
        {"log(x,x+1)", "2", "ln(2)/ln(3)"},
        {"atan2(x,2*x+1)", "1", "atan2(1,3)"},
        {"atan2(infinity(1),x)", "2", "acos(-1)/2"},
        {"atan2(x,infinity(1))", "2", "0"},
        {"max(x,2*x,3*x)", "1", "3"},
        {"min(x,2*x,-3*x)", "1", "-3"},
        {"max(x,infinity(1),3)", "1", "infinity(1)"},
        {"erf(x)", "0", "0"}, {"erfc(x)", "0", "1"}, {"si(x)", "0", "0"},
        {"ei(x)", "-1", "ei(-1)"}, {"ci(x)", "1", "ci(1)"},
        {"li(x)", "1/2", "li(1/2)"}, {"gamma(x)", "-1/2", "-2*sqrt(acos(-1))"},
        {"log_gamma(x)", "2", "log_gamma(2)"}, {"digamma(x)", "-1/2", "digamma(-1/2)"},
        {"lambert_w(x)", "0", "0"},
        {"lambert_w(-exp(-1)+x^2)", "0", "-1"},
        {"lambert_w_minus_one(-exp(-1)+x^2)", "0", "-1"},
        {"floor(x)", "1/4", "0"}, {"ceil(x)", "1/4", "1"},
        {"round(x)", "1/4", "0"}, {"round(x)", "2", "2"},
        {"sign(x)", "-1", "-1"}
    };
    for (const auto &example : examples) {
        Context context;
        const bool matches = limit_value(limit_at(example.source, example.point, context), example.expected, context);
        if (!matches) std::fprintf(stderr, "limit of %s at %s: expected %s\n",
            example.source, example.point, example.expected);
        CHECK(matches);
    }
    Context context;
    const auto log = test::value(apply(Function::Log, {expr("x", context), expr("x+1", context)}, context));
    const auto request = test::value(lmcas::limit(log,
        {expr("x", context), expr("2", context), BindingDomain::Real, LimitDirection::Both}, context));
    CHECK(limit_value(test::value(calculus::limit(request, context)), "log(2,3)", context));
    CHECK(limit_value(limit_at("erf(x)", "complex(0,1)", context,
        LimitDirection::Both, BindingDomain::Complex), "erf(complex(0,1))", context));
    return true;
}

bool cuts_and_jumps() {
    Context context;
    for (const auto *source : {"atan2(x,-1)", "floor(x)", "ceil(x)", "sign(x)"})
        CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(limit_at(source, "0", context)));
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(limit_at("round(x)", "1/2", context)));
    CHECK(limit_value(limit_at("atan2(x,-1)", "0", context, LimitDirection::FromAbove), "acos(-1)", context));
    CHECK(limit_value(limit_at("atan2(x,-1)", "0", context, LimitDirection::FromBelow), "-acos(-1)", context));
    CHECK(limit_value(limit_at("floor(x)", "2", context, LimitDirection::FromBelow), "1", context));
    CHECK(limit_value(limit_at("floor(x)", "2", context, LimitDirection::FromAbove), "2", context));
    CHECK(limit_value(limit_at("ceil(x)", "2", context, LimitDirection::FromBelow), "2", context));
    CHECK(limit_value(limit_at("ceil(x)", "2", context, LimitDirection::FromAbove), "3", context));
    CHECK(limit_value(limit_at("round(x)", "-1/2", context, LimitDirection::FromBelow), "-1", context));
    CHECK(limit_value(limit_at("round(x)", "-1/2", context, LimitDirection::FromAbove), "0", context));
    // The composed logarithm cannot substitute an illegal base or a cut value.
    for (const auto *source : {"log(x,1+x)", "atan2(x,x)", "beta(x,x-1)"}) {
        const auto request = test::value(lmcas::limit(expr(source, context),
            {expr("x", context), expr("0", context), BindingDomain::Real, LimitDirection::Both}, context));
        const auto result = calculus::limit(request, context);
        if (!result) {
            CHECK(result.error().code == ErrorCode::Domain);
            continue;
        }
        const auto *value = std::get_if<semantics::Result>(&result.value());
        CHECK(!value || value->kind() != ResultKind::Value);
        if (value) CHECK(same_structure(value->expression(), request));
    }
    const auto cut = test::value(lmcas::limit(expr("log(x,2)", context),
        {expr("x", context), expr("-1", context), BindingDomain::Complex, LimitDirection::Both}, context));
    const auto result = test::value(calculus::limit(cut, context));
    const auto *value = std::get_if<semantics::Result>(&result);
    CHECK(value && value->kind() == ResultKind::Unevaluated && same_structure(value->expression(), cut));
    return true;
}

bool endpoint_limits() {
    struct Example { const char *source; const char *point; const char *expected; };
    const Example above[] = {
        {"erf(x)", "infinity(1)", "1"}, {"erfc(x)", "infinity(1)", "0"},
        {"erfc(-x)", "infinity(1)", "2"}, {"si(x)", "infinity(1)", "acos(-1)/2"},
        {"ci(x)", "infinity(1)", "0"}, {"ei(-x)", "infinity(1)", "0"},
        {"gamma(x)", "infinity(1)", "infinity(1)"}, {"digamma(x)", "infinity(1)", "infinity(1)"},
        {"lambert_w(x)", "infinity(1)", "infinity(1)"},
        {"ei(x)", "0", "infinity(-1)"}, {"ei(-x)", "0", "infinity(-1)"},
        {"ci(x)", "0", "infinity(-1)"}, {"li(x)", "0", "0"},
        {"li(x)", "1", "infinity(-1)"}, {"gamma(x)", "0", "infinity(1)"},
        {"log_gamma(x)", "0", "infinity(1)"}, {"digamma(x)", "0", "infinity(-1)"},
        {"lambert_w_minus_one(-x)", "0", "infinity(-1)"},
        {"max(x,-x,3)", "infinity(1)", "infinity(1)"}, {"min(x,-x,3)", "infinity(1)", "infinity(-1)"}
    };
    for (const auto &example : above) {
        Context context;
        const bool matches = limit_value(limit_at(example.source, example.point, context,
            LimitDirection::FromAbove), example.expected, context);
        if (!matches) std::fprintf(stderr, "endpoint limit of %s at %s: expected %s\n",
            example.source, example.point, example.expected);
        CHECK(matches);
    }
    return true;
}

bool final_rounding() {
    struct Example { const char *source; const char *expected; };
    const Example examples[] = {
        {"erf(1)+1", "1.84270079294971486934122063508260925929606699796630"},
        {"erfc(1)+1", "1.15729920705028513065877936491739074070393300203370"},
        {"erf(sqrt(2))+1", "1.95449973610364158559943472566693312505644755259664"},
        {"gamma(1/2)+1", "2.77245385090551602729816748334114518279754945612239"},
        {"gamma(-1/2)+1", "-2.54490770181103205459633496668229036559509891224477"},
        {"gamma(-13/4)+1", "1.53625072791638543103085327463401705106652520942849"},
        {"gamma(-sqrt(2))", "2.59945990752457007353375684613413482325595343392170"},
        {"log_gamma(1/2)+1", "1.57236494292470008707171367567652935582364740645765"},
        {"digamma(1)+1", "0.42278433509846713939348790991759756895784066406008"},
        {"beta(1/2,2)+1", "2.33333333333333333333333333333333333333333333333333"},
        {"lambert_w(1)+1", "1.56714329040978387299996866221035554975381578718651"},
        {"lambert_w_minus_one(-1/10)+1", "-2.57715206395729721840939196351199488040179625779308"},
        {"log(2,3)+1", "1.63092975357145743709952711434276085429958564013188"},
        {"log(exp(1),10)", "0.43429448190325182765112891891660508229439700580367"},
        {"log(8,2)", "3"}, {"log(2,4)", "0.5"}, {"log(1/8,2)", "-3"},
        {"atan2(1,2)+1", "1.46364760900080611621425623146121440202853705428612"},
        {"atan2(sqrt(2),1)", "0.95531661812450927816385710251575775424341469501001"},
        {"max(1,exp(1),3)", "3"}, {"min(1,exp(1),-3)", "-3"},
        {"min(1,si(1),-3)", "-3"}, {"si(2)", "1.6054129768026948485767201481985889408485834223285"},
        {"max(1,ei(1),3)", "3"}, {"E1(1)+1", "1.2193839343955202736771637754601"},
        {"li(1/2)+1", "0.6213289569389120232727928153634"},
        {"Ci(2)+1", "1.4229808287748649956985651531983"},
        {"zeta(100)", "1.0000000000000000000000000000007888609052210118"},
        {"floor(exp(1))+1", "3"}, {"ceil(exp(1))+1", "4"}, {"round(exp(1))+1", "4"}
    };
    for (const auto mode : {Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling}) {
        NumericalPolicy policy;
        policy.rounding = mode;
        for (const auto &example : examples) {
            Context context({}, policy);
            const auto result = test::value(round_result(expr(example.source, context), 12, context));
            const auto expected = test::value(approximate(expr(example.expected, context), 12, context));
            CHECK(result.kind() == ExpressionKind::Number && result.precision() == 12);
            CHECK(test::value(numeric_equal(result, expected, context)));
        }
    }
    Context context;
    for (const auto *source : {"beta(-1/4,3/4)+1", "lambert_w(-1)+1", "lambert_w_minus_one(-1)+1",
                              "log(-2,3)",
                              "log(exp(2),exp(1))"}) {
        const auto input = expr(source, context);
        const auto result = test::value(round_result(input, 12, context));
        if (result.kind() != ExpressionKind::RoundResult)
            std::fprintf(stderr, "final rounding of %s: got %s\n", source, test::value(display(result, context)).c_str());
        CHECK(result.kind() == ExpressionKind::RoundResult);
        CHECK(same_structure(test::value(result.child(0)), input));
    }
    for (const auto *source : {"beta(2,x)", "log(2,x)", "atan2(2,x)", "max(1,2,x)", "min(1,2,x)"}) {
        const auto input = expr(source, context);
        const auto result = test::value(round_result(input, 12, context));
        CHECK(result.kind() == ExpressionKind::RoundResult);
        CHECK(same_structure(test::value(result.child(0)), input));
    }
    return true;
}

bool stored_extrema() {
    Context context;
    const auto frame = [](std::string_view field) {
        return std::to_string(field.size()) + ":" + std::string(field);
    };
    const auto number = [&](std::string_view payload) {
        return frame("N") + frame(std::string("N1A") + frame("1") + frame(payload));
    };
    for (const auto *name : {"max", "min"}) {
        const auto call = frame("F") + frame(name) + frame("3") + frame("0") + frame("1") + frame("2");
        const auto input = test::value(decode("LMCAS-GRAPH/1;" + frame("4") +
            frame(number("1.44")) + frame(number("1.46")) + frame(number("1.45")) + frame(call) + frame("3"), context));
        CHECK(input.function() == (std::string_view(name) == "max" ? Function::Max : Function::Min));
        CHECK(input.child_count() == 3);
        const auto result = test::value(round_result(input, 3, context));
        CHECK(result.kind() == ExpressionKind::Number && result.precision() == 3);
        CHECK(test::value(numeric_equal(result, expr(std::string_view(name) == "max" ? "1.46" : "1.44", context), context)));
    }
    return true;
}

bool asymptotes() {
    Context context;
    const auto x = expr("x", context);
    const auto answer = test::value(calculus::asymptotes(expr("erf(x)", context), x, context));
    CHECK(answer && answer->vertical.empty() && answer->oblique.empty() && answer->horizontal.size() == 2);
    bool positive = false, negative = false;
    for (const auto &height : answer->horizontal) {
        positive |= equal(height, expr("1", context), context);
        negative |= equal(height, expr("-1", context), context);
    }
    CHECK(positive && negative);
    CHECK(!test::value(calculus::asymptotes(expr("floor(x)", context), x, context)));
    return true;
}

bool existing_series() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto laurent = test::value(analysis::laurent_series(expr("sin(x)", context), x, zero, 0, 3, context));
    CHECK(laurent && laurent->singularity == analysis::LaurentSingularity::Regular);
    CHECK(equal(laurent->value, expr("x-x^3/6", context), context));
    const auto n = expr("n", context);
    const auto upper = test::value(analysis::lim_sup(expr("max(approximate((-1)^n,15),0,-2)", context), n, context));
    const auto lower = test::value(analysis::lim_inf(expr("max(approximate((-1)^n,15),0,-2)", context), n, context));
    CHECK(upper && lower && equal(upper->value, one, context) && equal(lower->value, zero, context));
    return true;
}
} // namespace

int regression_test_function_algorithm_consumers(int, char **) {
    return finite_limits() && cuts_and_jumps() && endpoint_limits() && final_rounding() &&
        stored_extrema() && asymptotes() && existing_series() ? 0 : 1;
}
