#include <lmcas/transcendental.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::solve;
using semantics::Property;
using semantics::Verdict;
template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression parsed(const char *text, Context &context) { return take(parse(text, context)); }
static bool equal(const Expression &a, const Expression &b, Context &context) {
    const auto proof = take(semantics::equivalent(a, b, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
static RealSolutions solved(const char *text, Context &context) {
    return take(transcendental(parsed(text, context), take(symbol("x", context)), context));
}
static int periodic() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto zero = take(integer(0, context));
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
        Case{"sin(2*x)^2-1", "acos(-1)/4", "acos(-1)/2", 1}}) {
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
                const auto residual = take(substitute(parsed(test.source, context), take(rule(x, point, context)), context));
                CHECK(equal(residual, zero, context));
                const auto expected = take(add(parsed(test.offset, context),
                    take(multiply(take(integer(k, context)), parsed(test.period, context), context)), context));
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
            const auto square = take(power(value, parsed("2", context), context));
            CHECK(equal(square, take(multiply(take(integer(k, context)), parsed("acos(-1)", context), context)), context));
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
    for (const auto &test : {std::pair{"exp(x)-2", "ln(2)"}, {"ln(2*x)", "1/2"},
                            {"ln(x)/x", "1"}, {"x+exp(x)", "-lambert_w(1)"},
                            {"2^x-8", "ln(8)/ln(2)"}, {"x*exp(x)-1", "lambert_w(1)"}}) {
        auto result = solved(test.first, context);
        const auto *families = std::get_if<RealSolutionFamilies>(&result);
        CHECK(families && families->values.size() == 1);
        CHECK(families->values[0].integer_parameters.empty());
        CHECK(families->values[0].conditions.empty());
        CHECK(equal(families->values[0].value, parsed(test.second, context), context));
        const auto point = take(approximate(families->values[0].value, 40, context));
        const auto residual = take(substitute(parsed(test.first, context),
            take(rule(parsed("x", context), point, context)), context));
        const auto magnitude = take(apply(Function::Abs, take(approximate(residual, 40, context)), context));
        CHECK(take(numeric_compare(magnitude, parsed("1e-30", context), context)) < 0);
    }
    for (const auto source : {"exp(2*x)", "exp(x)+1", "exp(2*x)+exp(x)+1", "ln(x)/(x-1)",
                              "x^0", "x^x", "abs(x)+1", "sqrt(x)+1", "(sqrt(x+2)-x)/(x-2)"})
        CHECK(std::holds_alternative<NoRealSolutions>(solved(source, context)));
    CHECK(std::holds_alternative<AllRealSolutions>(solved("sin(x)-sin(x)", context)));
    for (const auto &test : {std::pair{"sqrt(x+2)-x", "2"}, {"2*x-sqrt(2*x+2)", "1"},
                             {"abs(x-1)-x", "1/2"}, {"abs(x-2)", "2"}}) {
        auto roots = solved(test.first, context);
        const auto *points = std::get_if<RealSolutionFamilies>(&roots);
        CHECK(points && points->values.size() == 1 && points->values[0].conditions.empty());
        CHECK(equal(points->values[0].value, parsed(test.second, context), context));
    }
    auto absolute = solved("abs(2*x-3)-x", context);
    const auto *points = std::get_if<RealSolutionFamilies>(&absolute);
    CHECK(points && points->values.size() == 2);
    for (const auto &point : points->values)
        CHECK(point.conditions.empty() && (equal(point.value, parsed("1", context), context) ||
                                           equal(point.value, parsed("3", context), context)));
    const auto equality = take(relations::relation(RelationOp::Equal, parsed("exp(x)", context), parsed("2", context), context));
    CHECK(std::holds_alternative<RealSolutionFamilies>(take(transcendental(equality, parsed("x", context), context))));
    auto logarithmic = solved("ln(x)^2-1", context);
    const auto *logarithmic_roots = std::get_if<RealSolutionFamilies>(&logarithmic);
    CHECK(logarithmic_roots && logarithmic_roots->values.size() == 2);
    for (const auto &root : logarithmic_roots->values)
        CHECK(equal(root.value, parsed("exp(1)", context), context) ||
              equal(root.value, parsed("exp(-1)", context), context));
    auto lambert = solved("x*exp(x)+1/10", context);
    const auto *lambert_roots = std::get_if<RealSolutionFamilies>(&lambert);
    CHECK(lambert_roots && lambert_roots->values.size() == 2);
    bool principal = false, lower = false;
    for (const auto &root : lambert_roots->values) {
        principal = principal || equal(root.value, parsed("lambert_w(-1/10)", context), context);
        lower = lower || equal(root.value, parsed("lambert_w_minus_one(-1/10)", context), context);
    }
    CHECK(principal && lower);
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
        Case{"(x-1)/(x^infinity(1))", "000011"},
        Case{"abs(x)-x", "001111"}}) {
        auto result = solved(test.source, context);
        const auto *region = std::get_if<IntervalCase>(&result);
        CHECK(region && region->conditions.empty() && region->intervals.kind() == ExpressionKind::IntervalUnion);
        for (std::size_t i = 0; i < std::size(samples); ++i) {
            const auto proof = take(sets::contains(region->intervals, parsed(samples[i], context), context));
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
    CHECK(equal(root->values[0].value, parsed("1", context), context));
    auto empty = solved("(a/a)*x^2+1", context);
    CHECK(std::holds_alternative<NoRealSolutions>(empty) && !std::get<NoRealSolutions>(empty).conditions.empty());
    auto all = solved("(a/a)*x-x", context);
    CHECK(std::holds_alternative<AllRealSolutions>(all) && !std::get<AllRealSolutions>(all).conditions.empty());
    for (const auto text : {"sin(x^3)", "sin(a*x)", "a*sin(x)-1", "sin(x+a)"}) {
        auto unresolved = solved(text, context);
        const auto *preimage = std::get_if<RealPreimage>(&unresolved);
        CHECK(preimage && same_structure(preimage->variable, parsed("x", context)));
        CHECK(same_structure(take(preimage->predicate.child(0)), parsed(text, context)));
    }
    Context known({}, {}, take(Assumptions::create({{a, Property::Positive}}, context)));
    CHECK(std::holds_alternative<RealSolutionFamilies>(solved("sin(a*x)", known)));
    Context vanished({}, {}, take(Assumptions::create({{a, Property::Nonzero, false}}, context)));
    auto undefined = parse("(a/a)*x-1", vanished);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    auto specialized = take(transcendental(parsed("(a/a)*x-1", context), parsed("x", context), vanished));
    CHECK(std::holds_alternative<NoRealSolutions>(specialized));
    CHECK(std::holds_alternative<AllRealSolutions>(solved("sin(a*x)", vanished)));
    CHECK(std::holds_alternative<NoRealSolutions>(solved("sin(a*x)-1", vanished)));
    const auto reserved = parsed("k_local", context);
    Context captured({}, {}, take(Assumptions::create({{reserved, Property::Nonzero, false}}, context)));
    auto fresh = solved("sin(x)", captured);
    CHECK(!same_structure(std::get<RealSolutionFamilies>(fresh).values[0].integer_parameters[0], reserved));
    return 0;
}
static int failures() {
    Context context;
    const auto x = parsed("x", context), source = parsed("sin(x)", context);
    auto invalid = transcendental(source, parsed("1", context), context);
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
int main() {
    try { return periodic() || finite_and_domains() || intervals() || parameters() || failures(); }
    catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
