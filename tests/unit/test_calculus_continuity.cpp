#include <lmcas/calculus.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <thread>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using calculus::Continuity;
using semantics::Property;
using semantics::Verdict;

Expression expr(const char *source, Context &context) { return test::value(parse(source, context)); }
bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto proof = test::value(semantics::equivalent(left, right, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}

bool continuity_examples() {
    struct Example { const char *input; const char *point; Continuity expected; };
    for (const auto &example : {
        Example{"x^2", "1", Continuity::Continuous},
        Example{"1/x", "0", Continuity::Essential},
        Example{"(x^2-1)/(x-1)", "1", Continuity::Removable},
        Example{"1/(1+exp(1/x))", "0", Continuity::Jump},
        Example{"sin(1/x)", "0", Continuity::Essential},
        Example{"abs(x)/x", "0", Continuity::Jump},
        Example{"abs(x)", "0", Continuity::Continuous},
        Example{"1/(1/x)", "0", Continuity::Removable},
        Example{"(1/x)/(1/x)", "0", Continuity::Removable},
        Example{"x^0", "0", Continuity::Removable},
        Example{"sin(x)/x", "0", Continuity::Removable}}) {
        Context context;
        const auto answer = test::value(calculus::continuity_at(expr(example.input, context), expr("x", context),
            expr(example.point, context), context));
        CHECK(answer && *answer == example.expected);
    }
    return true;
}

bool parameters() {
    Context construction;
    const auto x = expr("x", construction), a = expr("a", construction), zero = expr("0", construction);
    const auto input = expr("a*abs(x)/x", construction);
    for (int nonzero = -1; nonzero <= 1; ++nonzero) {
        std::vector<semantics::Condition> facts{{a, Property::Real, true}};
        if (nonzero >= 0) facts.push_back({a, Property::Nonzero, nonzero != 0});
        Context context({}, {}, test::value(Assumptions::create(std::move(facts), construction)));
        const auto result = test::value(calculus::continuity_at(input, x, zero, context));
        if (nonzero < 0) CHECK(!result);
        else CHECK(result && *result == (nonzero ? Continuity::Jump : Continuity::Removable));
    }
    Context unknown;
    CHECK(!test::value(calculus::continuity_at(expr("a+x", unknown), x, zero, unknown)));
    Context real({}, {}, test::value(Assumptions::create({{a, Property::Real, true}}, construction)));
    const auto continuous = test::value(calculus::continuity_at(expr("a+x", real), x, zero, real));
    CHECK(continuous && *continuous == Continuity::Continuous);
    return true;
}

bool piecewise_contact() {
    Context setup;
    const auto x = expr("x", setup), a = expr("a", setup), b = expr("b", setup);
    const auto zero = expr("0", setup);
    Context context({}, {}, test::value(Assumptions::create({{a, Property::Real}, {b, Property::Real}}, setup)));
    const auto derivative_at_zero = [&](const char *source) {
        return test::value(derivative(expr(source, context), {x, zero, BindingDomain::Real}, context));
    };
    const auto oscillation = derivative_at_zero("piecewise(x*cos(ln(abs(x))),relation(\"ne\",x,0),0)");
    const auto defined = test::value(semantics::query(oscillation, Property::Defined, context));
    CHECK(defined.verdict() == Verdict::Disproven && defined.conditions().empty());

    const auto request = derivative_at_zero("piecewise(a*x+b,relation(\"le\",x,0),exp(x))");
    const auto slope = test::value(calculus::evaluate_real(request, context));
    CHECK(slope.kind() == semantics::ResultKind::Conditional);
    for (int m : {1, 2}) for (int n : {1, 2}) {
        const std::vector<Rule> rules{
            test::value(rule(a, test::value(integer(m, context)), context)),
            test::value(rule(b, test::value(integer(n, context)), context))};
        const auto specialized = semantics::specialize_conditions(slope.conditions(), rules, context);
        if (m == 1 && n == 1) {
            CHECK(specialized && specialized.value().empty());
            CHECK(equal(test::value(substitute(slope.expression(), rules, context)), expr("1", context), context));
        } else CHECK(!specialized && specialized.error().code == ErrorCode::Domain);
    }
    return true;
}

bool rational_examples() {
    struct Example {
        const char *input;
        const char *pole;
        const char *height;
        const char *slope;
        const char *intercept;
    };
    for (const auto &example : {
        Example{"1/x", "0", "0", nullptr, nullptr},
        Example{"(2*x+1)/(x-1)", "1", "2", nullptr, nullptr},
        Example{"(x^2+1)/(x-1)", "1", nullptr, "1", "1"},
        Example{"(x^2-1)/(x-1)", nullptr, nullptr, "1", "1"},
        Example{"1/(1/x)", nullptr, nullptr, "1", "0"},
        Example{"(1/x)/(1/x)", nullptr, "1", nullptr, nullptr},
        Example{"0/x", nullptr, "0", nullptr, nullptr},
        Example{"x^0", nullptr, "1", nullptr, nullptr},
        Example{"(x^2-1)/((x-1)*(x-2))", "2", "1", nullptr, nullptr},
        Example{"1/(x^2+1)", nullptr, "0", nullptr, nullptr},
        Example{"x^3", nullptr, nullptr, nullptr, nullptr}}) {
        Context context;
        const auto answer = test::value(calculus::asymptotes(expr(example.input, context), expr("x", context), context));
        CHECK(answer);
        CHECK(answer->vertical.size() == (example.pole ? 1U : 0U));
        CHECK(answer->horizontal.size() == (example.height ? 1U : 0U));
        CHECK(answer->oblique.size() == (example.slope ? 1U : 0U));
        if (example.pole) CHECK(equal(answer->vertical[0], expr(example.pole, context), context));
        if (example.height) CHECK(equal(answer->horizontal[0], expr(example.height, context), context));
        if (example.slope) {
            CHECK(equal(answer->oblique[0].slope, expr(example.slope, context), context));
            CHECK(equal(answer->oblique[0].intercept, expr(example.intercept, context), context));
        }
    }
    return true;
}

bool algebraic_poles() {
    Context context;
    const auto x = expr("x", context), two = expr("2", context), zero = expr("0", context);
    const auto result = test::value(calculus::asymptotes(expr("(x^2-2)/(x^2-2)^2", context), x, context));
    CHECK(result && result->vertical.size() == 2 && result->horizontal.size() == 1 && result->oblique.empty());
    CHECK(equal(result->horizontal[0], zero, context));
    bool negative = false, positive = false;
    for (const auto &pole : result->vertical) {
        CHECK(equal(test::value(power(pole, two, context)), two, context));
        const auto sign = test::value(numeric_compare(pole, zero, context));
        negative = negative || sign < 0;
        positive = positive || sign > 0;
    }
    CHECK(negative && positive);
    Context cubic_context;
    const auto cubic = test::value(calculus::asymptotes(expr("1/(x^3-2)", cubic_context), x, cubic_context));
    CHECK(cubic && cubic->vertical.size() == 1 && cubic->horizontal.size() == 1 && cubic->oblique.empty());
    CHECK(equal(test::value(power(cubic->vertical[0], expr("3", cubic_context), cubic_context)), two, cubic_context));
    Context holes_context;
    const auto holes = test::value(calculus::asymptotes(expr("(x^3-2)/(x^3-2)", holes_context), x, holes_context));
    CHECK(holes && holes->vertical.empty() && holes->horizontal.size() == 1 && holes->oblique.empty());
    CHECK(equal(holes->horizontal[0], expr("1", holes_context), holes_context));
    return true;
}

bool continuous_tails() {
    Context absolute_context;
    const auto x = expr("x", absolute_context);
    const auto absolute = test::value(calculus::asymptotes(expr("abs(x)+2", absolute_context), x, absolute_context));
    CHECK(absolute && absolute->vertical.empty() && absolute->horizontal.empty() && absolute->oblique.size() == 2);
    bool negative = false, positive = false;
    for (const auto &line : absolute->oblique) {
        CHECK(equal(line.intercept, expr("2", absolute_context), absolute_context));
        negative = negative || equal(line.slope, expr("-1", absolute_context), absolute_context);
        positive = positive || equal(line.slope, expr("1", absolute_context), absolute_context);
    }
    CHECK(negative && positive);
    Context radical_context;
    const auto radical = test::value(calculus::asymptotes(expr("sqrt(x^2+1)", radical_context), x, radical_context));
    CHECK(radical && radical->vertical.empty() && radical->horizontal.empty() && radical->oblique.size() == 2);
    negative = false;
    positive = false;
    for (const auto &line : radical->oblique) {
        CHECK(equal(line.intercept, expr("0", radical_context), radical_context));
        negative = negative || equal(line.slope, expr("-1", radical_context), radical_context);
        positive = positive || equal(line.slope, expr("1", radical_context), radical_context);
    }
    CHECK(negative && positive);
    Context logistic_context;
    const auto logistic = test::value(calculus::asymptotes(expr("1/(1+exp(x))", logistic_context), x, logistic_context));
    CHECK(logistic && logistic->vertical.empty() && logistic->horizontal.size() == 2 && logistic->oblique.empty());
    bool zero = false, one = false;
    for (const auto &height : logistic->horizontal) {
        zero = zero || equal(height, expr("0", logistic_context), logistic_context);
        one = one || equal(height, expr("1", logistic_context), logistic_context);
    }
    CHECK(zero && one);
    Context mixed_context;
    const auto mixed = test::value(calculus::asymptotes(expr("(x+abs(x))/2", mixed_context), x, mixed_context));
    CHECK(mixed && mixed->vertical.empty() && mixed->horizontal.size() == 1 && mixed->oblique.size() == 1);
    CHECK(equal(mixed->horizontal[0], expr("0", mixed_context), mixed_context));
    CHECK(equal(mixed->oblique[0].slope, expr("1", mixed_context), mixed_context));
    CHECK(equal(mixed->oblique[0].intercept, expr("0", mixed_context), mixed_context));
    for (const auto *input : {"sin(x)", "cos(x)", "x^2+sin(x)", "ln(x^2+1)"}) {
        Context context;
        const auto answer = test::value(calculus::asymptotes(expr(input, context), x, context));
        CHECK(answer && answer->vertical.empty() && answer->horizontal.empty() && answer->oblique.empty());
    }
    struct Punctured { const char *input; bool pole; const char *height; };
    for (const auto &example : {Punctured{"sin(x)/x", false, "0"},
            Punctured{"(x+sin(x))/x", false, "1"}, Punctured{"exp(x)/x", true, "0"},
            Punctured{"ln(x^2)", true, nullptr}}) {
        Context context;
        const auto answer = test::value(calculus::asymptotes(expr(example.input, context), x, context));
        CHECK(answer && answer->oblique.empty());
        CHECK(answer->vertical.size() == (example.pole ? 1U : 0U));
        if (example.pole) CHECK(equal(answer->vertical[0], expr("0", context), context));
        CHECK(answer->horizontal.size() == (example.height ? 1U : 0U));
        if (example.height) CHECK(equal(answer->horizontal[0], expr(example.height, context), context));
    }
    for (const auto *input : {"1/sin(x)", "ln(x)", "sqrt(x)"}) {
        Context context;
        CHECK(!test::value(calculus::asymptotes(expr(input, context), x, context)));
    }
    return true;
}

bool numerical_boundaries() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context);
    const auto stored = test::value(import_binary64(-0.0, context));
    const auto result = test::value(calculus::asymptotes(stored, x, context));
    CHECK(result && result->vertical.empty() && result->horizontal.size() == 1 && result->oblique.empty());
    CHECK(same_structure(result->horizontal[0], stored));
    const auto continuous = test::value(calculus::continuity_at(stored, x, zero, context));
    CHECK(continuous && *continuous == Continuity::Continuous);
    const auto rounded = test::value(approximate(expr("x^2", context), 3, context));
    CHECK(!test::value(calculus::asymptotes(rounded, x, context)));
    CHECK(!test::value(calculus::continuity_at(rounded, x, zero, context)));
    return true;
}

bool execution_contracts() {
    Context construction;
    const auto x = expr("x", construction), zero = expr("0", construction), input = expr("1/(x-1)", construction);
    for (int mode = 0; mode < 3; ++mode) {
        Budget budget;
        if (mode == 0) budget.max_steps = 0;
        if (mode == 1) budget.max_output_nodes = 1;
        if (mode == 2) budget.max_depth = 1;
        Context continuity_context(budget), asymptote_context(budget);
        const auto continuity = calculus::continuity_at(input, x, zero, continuity_context);
        CHECK(!continuity && continuity.error().code == ErrorCode::ResourceLimit);
        const auto asymptote = calculus::asymptotes(input, x, asymptote_context);
        CHECK(!asymptote && asymptote.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = calculus::continuity_at(input, x, zero, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto asymptote_stopped = calculus::asymptotes(input, x, cancelled);
    CHECK(!asymptote_stopped && asymptote_stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto a = calculus::continuity_at(input, x, zero, construction);
        const auto b = calculus::asymptotes(input, x, construction);
        wrong_thread = !a && a.error().code == ErrorCode::WrongThread && !b && b.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    const auto bad_variable = calculus::asymptotes(input, zero, construction);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    const auto bad_continuity_variable = calculus::continuity_at(input, zero, zero, construction);
    CHECK(!bad_continuity_variable && bad_continuity_variable.error().code == ErrorCode::InvalidArgument);
    const auto infinite_point = calculus::continuity_at(input, x,
        test::value(infinity(InfinitySign::Positive, construction)), construction);
    CHECK(!infinite_point && infinite_point.error().code == ErrorCode::Domain);
    const auto nonreal_point = calculus::continuity_at(input, x,
        test::value(complex(zero, expr("1", construction), construction)), construction);
    CHECK(!nonreal_point && nonreal_point.error().code == ErrorCode::Domain);
    const auto no_neighborhood = calculus::continuity_at(expr("sqrt(x)", construction), x, zero, construction);
    CHECK(!no_neighborhood && no_neighborhood.error().code == ErrorCode::Domain);
    const auto a = expr("a", construction), reciprocal = expr("1/a", construction);
    Context zero_parameter({}, {}, test::value(Assumptions::create({{a, Property::Nonzero, false}}, construction)));
    const auto everywhere_undefined = calculus::asymptotes(reciprocal, x, zero_parameter);
    CHECK(!everywhere_undefined && everywhere_undefined.error().code == ErrorCode::Domain);
    auto moved = x;
    const auto saved = std::move(moved);
    const auto invalid = calculus::asymptotes(moved, saved, construction);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool assumptions_and_lifetime() {
    std::optional<calculus::Asymptotes> result;
    {
        Context context;
        result = test::value(calculus::asymptotes(expr("1/(x^2-2)", context), expr("x", context), context));
    }
    CHECK(result && result->vertical.size() == 2);
    bool independent = false;
    std::thread worker([&] {
        Context context;
        independent = equal(test::value(power(result->vertical[0], expr("2", context), context)),
            expr("2", context), context);
        const auto own = test::value(calculus::asymptotes(expr("1/x", context), expr("x", context), context));
        independent = independent && own && own->vertical.size() == 1;
    });
    worker.join();
    CHECK(independent);
    Context construction;
    const auto x = expr("x", construction);
    Context context({}, {}, test::value(Assumptions::create({{x, Property::Positive, true}}, construction)));
    CHECK(!test::value(calculus::asymptotes(expr("ln(x)", context), x, context)));
    CHECK(test::value(semantics::query(x, Property::Positive, context)).verdict() == Verdict::Proven);
    const auto poles = test::value(calculus::asymptotes(expr("1/(x+1)", context), x, context));
    CHECK(poles && poles->vertical.size() == 1 && equal(poles->vertical[0], expr("-1", context), context));
    return true;
}
} // namespace

int unit_test_calculus_continuity(int, char **) {
    return continuity_examples() && parameters() && piecewise_contact() && rational_examples() && algebraic_poles() &&
        continuous_tails() && numerical_boundaries() && execution_contracts() && assumptions_and_lifetime() ? 0 : 1;
}
