#include <lmcas/transcendental.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/inequalities.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#include "support/check_status.hpp"
#include "support/equivalence.hpp"

using namespace lmcas;
using namespace lmcas::solve;
using semantics::Property;
using semantics::Verdict;
using test::equal;
using test::expr;
using test::take;

static RealSolutions solved(const char *text, Context &context) {
    return take(transcendental(expr(text, context), take(symbol("x", context)), context));
}
static int periodic() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto zero = take(integer(0, context));
    const auto cells = take(floor_partition(expr("floor(3*x)-3*floor(x)", context), x, context));
    CHECK(cells && cells->size() == 3);
    CHECK(equal((*cells)[1].lower, expr("1/3", context), context));
    CHECK(equal((*cells)[1].upper, expr("2/3", context), context));
    CHECK(equal((*cells)[1].value, expr("1", context), context));
    CHECK(!take(floor_partition(expr("floor(3*x)-2*floor(x)", context), x, context)));
    const auto jumps = solved("floor(x+1/3)-ceil(x+1/3)", context);
    const auto *lattice = std::get_if<RealSolutionFamilies>(&jumps);
    CHECK(lattice && lattice->values.size() == 1);
    const auto &branch = lattice->values.front();
    CHECK(branch.integer_parameters.size() == 1 && !branch.multiplicity && branch.conditions.empty());
    for (const auto k : {-2, 0, 3}) {
        const auto index = take(integer(k, context));
        const auto root = take(substitute(branch.value, take(rule(branch.integer_parameters[0], index, context)), context));
        CHECK(equal(root, take(add(index, expr("2/3", context), context)), context));
    }
    std::vector<semantics::Condition> premises;
    auto domain = take(real_domain(expr("sqrt(x+1)/(x^2-1)", context), x, premises, context));
    CHECK(domain && !domain->predicate && premises.empty());
    CHECK(take(sets::contains(domain->domain, zero, context)).verdict() == Verdict::Proven);
    for (auto point : {"-2", "-1", "1"})
        CHECK(take(sets::contains(domain->domain, expr(point, context), context)).verdict() == Verdict::Disproven);
    struct Case { const char *source; const char *offset; const char *period; std::size_t count; };
    for (const auto &test : {
        Case{"sin(x)", "0", "acos(-1)", 1},
        Case{"sin(2*x)", "0", "acos(-1)/2", 1},
        Case{"cos(2*x)", "acos(-1)/4", "acos(-1)/2", 1},
        Case{"tan(2*x)", "0", "acos(-1)/2", 1},
        Case{"sin(x)-1", "acos(-1)/2", "2*acos(-1)", 1},
        Case{"sin(x)+1", "-acos(-1)/2", "2*acos(-1)", 1},
        Case{"cos(x)+1", "acos(-1)", "2*acos(-1)", 1},
        Case{"cos(x)-1", "0", "2*acos(-1)", 1},
        Case{"sin(2*x)-1/2", "acos(-1)/12", "acos(-1)", 2},
        Case{"sin(2*x)+1/2", "-acos(-1)/12", "acos(-1)", 2},
        Case{"cos(3*x)-1/2", "acos(-1)/9", "2*acos(-1)/3", 2},
        Case{"cos(3*x)+1/2", "2*acos(-1)/9", "2*acos(-1)/3", 2},
        Case{"tan(2*x)-1", "acos(-1)/8", "acos(-1)/2", 1},
        Case{"tan(2*x)+1", "-acos(-1)/8", "acos(-1)/2", 1},
        Case{"sin(x)^2-1", "acos(-1)/2", "acos(-1)", 1},
        Case{"sin(2*x)^2-1", "acos(-1)/4", "acos(-1)/2", 1},
        Case{"sin(3*x)-sin(x)", "acos(-1)/4", "acos(-1)/2", 2},
        Case{"cos(3*x)+cos(x)", "acos(-1)/4", "acos(-1)/2", 2}}) {
        auto result = solved(test.source, context);
        const auto *families = std::get_if<RealSolutionFamilies>(&result);
        CHECK(families && families->values.size() == test.count);
        bool matching = false;
        for (const auto &family : families->values) {
            CHECK(family.integer_parameters.size() == 1 && family.conditions.empty());
            bool match = true;
            for (const auto k : {-2, 0, 1}) {
                const auto point = take(substitute(family.value,
                    take(rule(family.integer_parameters[0], take(integer(k, context)), context)), context));
                const auto residual = take(substitute(expr(test.source, context), take(rule(x, point, context)), context));
                CHECK(equal(residual, zero, context));
                const auto expected = take(add(expr(test.offset, context),
                    take(multiply(take(integer(k, context)), expr(test.period, context), context)), context));
                match = match && equal(point, expected, context);
            }
            matching = matching || match;
        }
        CHECK(matching);
    }
    CHECK(std::holds_alternative<NoRealSolutions>(solved("sin(x)-2", context)));
    auto quadratic = solved("sin(x^2)", context);
    const auto *branches = std::get_if<RealSolutionFamilies>(&quadratic);
    CHECK(branches && branches->values.size() == 2);
    for (const auto k : {-1, 0, 1, 3}) {
        int positive = 0, negative = 0, vertex = 0;
        for (const auto &branch : branches->values) {
            CHECK(branch.integer_parameters.size() == 1);
            const auto bind = take(rule(branch.integer_parameters[0], take(integer(k, context)), context));
            bool active = true;
            for (const auto &condition : branch.conditions) {
                auto proof = take(semantics::query(take(semantics::substitute(condition, bind, context)), context));
                CHECK(proof.conditions().empty() && proof.verdict() != Verdict::Undetermined);
                if (proof.verdict() == Verdict::Disproven) { active = false; break; }
            }
            if (!active) continue;
            const auto value = take(substitute(branch.value, bind, context));
            const auto square = take(power(value, expr("2", context), context));
            CHECK(equal(square, take(multiply(take(integer(k, context)), expr("acos(-1)", context), context)), context));
            if (equal(value, zero, context)) ++vertex;
            else if (take(semantics::query(value, Property::Positive, context)).verdict() == Verdict::Proven) ++positive;
            else if (take(semantics::query(value, Property::Negative, context)).verdict() == Verdict::Proven) ++negative;
            else CHECK(false);
        }
        CHECK(positive == (k > 0) && negative == (k > 0) && vertex == (k == 0));
    }
    return 0;
}
static int finite_and_domains() {
    Context context;
    struct Order { const char *expression, *point; std::size_t order; };
    for (const auto &test : {
            Order{"(x-1)^3/(x+2)", "1", 3}, Order{"(x-1)^3*(x+2)^2/(x-1)", "-2", 2},
            Order{"(exp(x)-1)^4", "0", 4}, Order{"(x-1)*ln(x)", "1", 2},
            Order{"(exp(x-1)-1)*((x-1)*ln(x))", "1", 3},
            Order{"(x+1)^3*ln(x+2)^2", "-1", 5},
            Order{"(x+2)*((x+1)*exp(x+1)+exp(-1))", "-2", 3},
            Order{"((2*x+1)*exp(2*x+1)+1/exp(1))^3", "-1", 6},
            Order{"(x-1)*exp(x)+1", "0", 2},
            Order{"(x*exp(x)+1/4)^2/(x-lambert_w(-1/4))", "lambert_w_minus_one(-1/4)", 2},
            Order{"sqrt(1-x)*(x-1)^2", "1", 0},
            Order{"x*exp(x)+exp(-1)", "-1", 2}, Order{"sqrt(x+2)-x", "2", 1},
            Order{"sqrt(x)", "0", 0}, Order{"floor(2*x-1)-floor(1-2*x)", "1/2", 0},
            Order{"ln(x+2)+ln(x-2)-ln(5)", "3", 1},
            Order{"ln(x+2)-ln(2*x+5)", "-3", 1},
            Order{"2*ln(x)-ln(x+2)", "2", 1},
            Order{"ln(x+1)/3+ln(x-1)/3", "sqrt(2)", 1},
            Order{"log(x+2,2)+log(x-2,2)-5", "6", 1},
            Order{"3^(4*x)-18*3^(2*x)+81", "1", 2},
            Order{"2^x+2^(-x)-2", "0", 2}, Order{"exp(x/2)+exp(-x/2)-2", "0", 2}}) {
        const auto solution = solved(test.expression, context);
        const auto *points = std::get_if<RealSolutionFamilies>(&solution);
        CHECK(points && points->values.size() == 1);
        CHECK(equal(points->values[0].value, expr(test.point, context), context));
        CHECK(points->values[0].multiplicity == test.order);
    }
    for (const auto &test : {std::pair{"exp(x)-2", "ln(2)"}, {"ln(2*x)", "1/2"},
                            {"ln(x)/x", "1"}, {"x+exp(x)", "-lambert_w(1)"},
                            {"2^x-8", "ln(8)/ln(2)"}, {"x*exp(x)-1", "lambert_w(1)"}}) {
        auto result = solved(test.first, context);
        const auto *families = std::get_if<RealSolutionFamilies>(&result);
        CHECK(families && families->values.size() == 1);
        CHECK(families->values[0].integer_parameters.empty());
        CHECK(families->values[0].multiplicity == 1);
        CHECK(families->values[0].conditions.empty());
        CHECK(equal(families->values[0].value, expr(test.second, context), context));
        const auto point = take(approximate(families->values[0].value, 40, context));
        const auto residual = take(substitute(expr(test.first, context),
            take(rule(expr("x", context), point, context)), context));
        const auto magnitude = take(apply(Function::Abs, take(approximate(residual, 40, context)), context));
        CHECK(take(numeric_compare(magnitude, expr("1e-30", context), context)) < 0);
    }
    for (const auto source : {"exp(2*x)", "exp(x)+1", "exp(2*x)+exp(x)+1", "ln(x)/(x-1)",
                              "(x+3)^4/(x+3)^2", "2^(2*x)+3*2^x+2",
                              "ln(x)+ln(-x)-ln(2)",
                              "x*exp(x)+exp(-1)+1e-25",
                              "x*exp(x)+1/2", "x*exp(x)+36787944117144232160/10^20",
                              "(x*exp(x)+1/4)^3/(x*exp(x)+1/4)",
                              "x^0", "x^x", "abs(x)+1", "sqrt(x)+1", "(sqrt(x+2)-x)/(x-2)"})
        CHECK(std::holds_alternative<NoRealSolutions>(solved(source, context)));
    CHECK(std::holds_alternative<AllRealSolutions>(solved("sin(x)-sin(x)", context)));
    for (const auto &test : {std::pair{"sqrt(x+2)-x", "2"}, {"2*x-sqrt(2*x+2)", "1"},
                             {"abs(x-1)-x", "1/2"}, {"abs(x-2)", "2"}}) {
        auto roots = solved(test.first, context);
        const auto *points = std::get_if<RealSolutionFamilies>(&roots);
        CHECK(points && points->values.size() == 1 && points->values[0].conditions.empty());
        CHECK(equal(points->values[0].value, expr(test.second, context), context));
    }
    auto absolute = solved("abs(2*x-3)-x", context);
    const auto *points = std::get_if<RealSolutionFamilies>(&absolute);
    CHECK(points && points->values.size() == 2);
    for (const auto &point : points->values)
        CHECK(point.conditions.empty() && (equal(point.value, expr("1", context), context) ||
                                           equal(point.value, expr("3", context), context)));
    const auto equality = take(relations::relation(RelationOp::Equal, expr("exp(x)", context), expr("2", context), context));
    CHECK(std::holds_alternative<RealSolutionFamilies>(take(transcendental(equality, expr("x", context), context))));
    auto logarithmic = solved("ln(x)^2-1", context);
    const auto *logarithmic_roots = std::get_if<RealSolutionFamilies>(&logarithmic);
    CHECK(logarithmic_roots && logarithmic_roots->values.size() == 2);
    for (const auto &root : logarithmic_roots->values)
        CHECK(equal(root.value, expr("exp(1)", context), context) ||
              equal(root.value, expr("exp(-1)", context), context));
    struct Branches { const char *source, *principal, *lower; std::size_t order; };
    for (const auto &test : {
            Branches{"x*exp(x)+1/10", "lambert_w(-1/10)", "lambert_w_minus_one(-1/10)", 1},
            Branches{"x*exp(x)+1/4", "lambert_w(-1/4)", "lambert_w_minus_one(-1/4)", 1},
            Branches{"(x+1)*exp(x+1)+1/4", "lambert_w(-1/4)-1", "lambert_w_minus_one(-1/4)-1", 1},
            Branches{"((x+1)*exp(x+1)+1/4)^2/(x+2)", "lambert_w(-1/4)-1", "lambert_w_minus_one(-1/4)-1", 2},
            Branches{"((2*x+2)*exp(x+1)+1/2)^3", "lambert_w(-1/4)-1", "lambert_w_minus_one(-1/4)-1", 3},
            Branches{"(x*exp(x)+1/4)^2/(x+1)", "lambert_w(-1/4)", "lambert_w_minus_one(-1/4)", 2}}) {
        const auto result = solved(test.source, context);
        const auto *roots = std::get_if<RealSolutionFamilies>(&result);
        CHECK(roots && roots->values.size() == 2);
        bool principal = false, lower = false;
        for (const auto &root : roots->values) {
            CHECK(root.multiplicity == test.order && root.value.precision() == 0);
            CHECK(root.conditions.empty() && root.integer_parameters.empty());
            principal = principal || equal(root.value, expr(test.principal, context), context);
            lower = lower || equal(root.value, expr(test.lower, context), context);
        }
        CHECK(principal && lower);
    }
    const auto near_edge = solved("x*exp(x)+36787944117144232159/10^20", context);
    const auto *inside = std::get_if<RealSolutionFamilies>(&near_edge);
    CHECK(inside && inside->values.size() == 2);
    for (const auto &root : inside->values) CHECK(root.conditions.empty() && root.multiplicity == 1);
    const auto offset = solved("x*exp(x)+exp(-1)-1e-25", context);
    const auto *shifted = std::get_if<RealSolutionFamilies>(&offset);
    CHECK(shifted && shifted->values.size() == 2);
    for (const auto &root : shifted->values) CHECK(root.multiplicity == 1);
    const auto product = solved("(x-lambert_w(-1/4))*(x*exp(x)+1/4)^2", context);
    const auto *overlap = std::get_if<RealSolutionFamilies>(&product);
    CHECK(overlap && overlap->values.size() == 2);
    for (const auto &root : overlap->values) {
        CHECK(root.conditions.empty());
        CHECK(root.multiplicity == (root.value.function() == Function::LambertW ? 3u : 2u));
    }
    auto punctured = solved("sin(x)/x", context);
    const auto *punctured_roots = std::get_if<RealSolutionFamilies>(&punctured);
    CHECK(punctured_roots && punctured_roots->values.size() == 1 &&
          !punctured_roots->values[0].conditions.empty());
    return 0;
}
static int intervals() {
    Context context;
    for (const auto source : {"x/infinity(1)", "(x^2+1)/infinity(-1)"})
        CHECK(std::holds_alternative<AllRealSolutions>(solved(source, context)));
    struct Case { const char *source; const char *included; };
    const char *samples[] = {"-2", "-1/2", "0", "1/2", "1", "2"};
    for (const auto &test : {
        Case{"x^infinity(1)", "001100"},
        Case{"x^infinity(-1)", "000001"},
        Case{"infinity(1)^x", "110000"},
        Case{"0^x", "000111"},
        Case{"(x^2)^infinity(1)", "011100"},
        Case{"x^infinity(1)/(2*x-1)", "001000"},
        Case{"((x^2-1)/(x-1))/infinity(-1)", "111101"},
        Case{"(x-1)/(x-1)-1", "111101"},
        Case{"ln(x^2)-2*ln(x)", "000111"},
        Case{"floor(3*x)-2*floor(x)-1", "000110"},
        Case{"ceil(1-2*x)", "000100"},
        Case{"floor(x^2)-1", "000010"},
        Case{"(x-1)/(x^infinity(1))", "000011"},
        Case{"abs(x)-x", "001111"}}) {
        auto result = solved(test.source, context);
        const auto *region = std::get_if<IntervalCase>(&result);
        CHECK(region && region->conditions.empty() && region->intervals.kind() == ExpressionKind::IntervalUnion);
        for (std::size_t i = 0; i < std::size(samples); ++i) {
            const auto proof = take(sets::contains(region->intervals, expr(samples[i], context), context));
            CHECK(proof.conditions().empty());
            CHECK(proof.verdict() == (test.included[i] == '1' ? Verdict::Proven : Verdict::Disproven));
        }
    }
    return 0;
}
static int parameters() {
    Context context;
    const auto a = take(symbol("a", context));
    auto result = solved("sin(x)-a", context);
    const auto *families = std::get_if<RealSolutionFamilies>(&result);
    CHECK(families && families->values.size() == 2);
    for (const auto &family : families->values) CHECK(!family.conditions.empty());
    auto exponential = solved("exp(x)-a", context);
    const auto *positive = std::get_if<RealSolutionFamilies>(&exponential);
    CHECK(positive && positive->values.size() == 1);
    bool positive_condition = false;
    for (const auto &condition : positive->values[0].conditions)
        positive_condition = positive_condition || (same_structure(condition.subject, a) &&
            condition.property == Property::Positive && condition.truth);
    CHECK(positive_condition);
    auto guarded = solved("(a/a)*x-1", context);
    const auto *root = std::get_if<RealSolutionFamilies>(&guarded);
    CHECK(root && root->values.size() == 1 && !root->values[0].conditions.empty());
    CHECK(equal(root->values[0].value, expr("1", context), context));
    auto empty = solved("(a/a)*x^2+1", context);
    CHECK(std::holds_alternative<NoRealSolutions>(empty) && !std::get<NoRealSolutions>(empty).conditions.empty());
    auto all = solved("(a/a)*x-x", context);
    CHECK(std::holds_alternative<AllRealSolutions>(all) && !std::get<AllRealSolutions>(all).conditions.empty());
    for (const auto text : {"sin(x^3)", "sin(a*x)", "a*sin(x)-1", "sin(x+a)"}) {
        auto unresolved = solved(text, context);
        const auto *preimage = std::get_if<RealPreimage>(&unresolved);
        CHECK(preimage && same_structure(preimage->variable, expr("x", context)));
        CHECK(same_structure(take(preimage->predicate.child(0)), expr(text, context)));
    }
    Context real({}, {}, take(Assumptions::create({{a, Property::Real}}, context)));
    const auto conditional = solved("x*exp(x)-a", real);
    const auto *branches = std::get_if<RealSolutionFamilies>(&conditional);
    CHECK(branches && branches->values.size() == 2);
    for (const auto &branch : branches->values)
        CHECK(!branch.conditions.empty() && branch.multiplicity == 0);
    Context known({}, {}, take(Assumptions::create({{a, Property::Positive}}, context)));
    CHECK(std::holds_alternative<RealSolutionFamilies>(solved("sin(a*x)", known)));
    Context vanished({}, {}, take(Assumptions::create({{a, Property::Nonzero, false}}, context)));
    auto undefined = parse("(a/a)*x-1", vanished);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    auto specialized = take(transcendental(expr("(a/a)*x-1", context), expr("x", context), vanished));
    CHECK(std::holds_alternative<NoRealSolutions>(specialized));
    CHECK(std::holds_alternative<AllRealSolutions>(solved("sin(a*x)", vanished)));
    CHECK(std::holds_alternative<NoRealSolutions>(solved("sin(a*x)-1", vanished)));
    const auto reserved = expr("k_local", context);
    Context captured({}, {}, take(Assumptions::create({{reserved, Property::Nonzero, false}}, context)));
    auto fresh = solved("sin(x)", captured);
    CHECK(!same_structure(std::get<RealSolutionFamilies>(fresh).values[0].integer_parameters[0], reserved));
    return 0;
}
static int failures() {
    Context context;
    const auto x = expr("x", context), source = expr("sin(x)", context);
    auto invalid = transcendental(source, expr("1", context), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    for (int limit = 0; limit < 3; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_depth = 1;
        if (limit == 2) budget.max_output_nodes = 1;
        Context limited(budget);
        auto result = transcendental(source, x, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    auto stopped = transcendental(source, x, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    bool rejected = false;
    std::thread wrong([&] {
        auto result = transcendental(source, x, context);
        rejected = !result && result.error().code == ErrorCode::WrongThread;
    });
    wrong.join();
    CHECK(rejected);
    return 0;
}
int unit_test_transcendental(int, char **) {
    try { return periodic() || finite_and_domains() || intervals() || parameters() || failures(); }
    catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
