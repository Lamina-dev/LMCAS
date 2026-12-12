#include <lmcas/inequalities.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using solve::InequalityRelation;
using semantics::Property;
using semantics::Verdict;
using Cases = std::vector<solve::IntervalCase>;

static constexpr InequalityRelation relations[] = {
    InequalityRelation::Greater, InequalityRelation::GreaterEqual,
    InequalityRelation::Less, InequalityRelation::LessEqual
};

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Budget aggregate_budget() {
    Budget budget;
    budget.max_steps = 200'000'000;
    return budget;
}
static Cases solved(const Expression &input, const Expression &variable,
                    const std::vector<Expression> &parameters, InequalityRelation relation, Context &context) {
    auto result = take(solve::parametric_inequality(input, variable, parameters, relation, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "parameter inequality was not recognized"};
    return std::move(*result);
}
static bool active(const solve::IntervalCase &branch, const std::vector<Rule> &values, Context &context) {
    for (const auto &condition : branch.conditions) {
        const auto subject = take(substitute(condition.subject, values, context));
        const auto simplified = take(semantics::simplify(subject, context));
        if (!simplified.conditions().empty())
            throw Failure{ErrorCode::InternalInvariant, "specialized premise retained conditions"};
        const auto proof = take(semantics::query(simplified.expression(), condition.property, context)).verdict();
        if (proof == Verdict::Undetermined)
            throw Failure{ErrorCode::InternalInvariant, "specialized premise was not decided"};
        if ((proof == Verdict::Proven) != condition.truth) return false;
    }
    return true;
}
static bool satisfies(int sign, InequalityRelation relation) {
    switch (relation) {
    case InequalityRelation::Greater: return sign > 0;
    case InequalityRelation::GreaterEqual: return sign >= 0;
    case InequalityRelation::Less: return sign < 0;
    case InequalityRelation::LessEqual: return sign <= 0;
    }
    return false;
}
static int compare_specialized(const Cases &cases, const Expression &input, const Expression &x,
                               const std::vector<Rule> &values, InequalityRelation relation, Context &context) {
    auto original = take(substitute(input, values, context));
    auto reference = take(solve::rational_inequality(original, x, relation, context));
    CHECK(reference && reference->conditions.empty());
    unsigned selected = 0;
    for (const auto &branch : cases) {
        if (!active(branch, values, context)) continue;
        ++selected;
        auto set = take(substitute(branch.intervals, values, context));
        const auto normalized = take(sets::normalize(set, context));
        CHECK(normalized && same_structure(set, *normalized));
        CHECK(take(sets::subset(set, reference->intervals, context)).verdict() == Verdict::Proven);
        CHECK(take(sets::subset(reference->intervals, set, context)).verdict() == Verdict::Proven);
        for (int i = -12; i <= 12; ++i) {
            const auto point = take(rational(take(integer(i, context)), expr("4", context), context));
            const auto expected = take(sets::contains(reference->intervals, point, context)).verdict();
            CHECK(expected != Verdict::Undetermined);
            CHECK(take(sets::contains(set, point, context)).verdict() == expected);
        }
    }
    CHECK(selected == 1);
    return 0;
}

static int symbolic_forms() {
    for (const char *source : {"a", "a+b", "a^2-b", "x+a", "-2*x+a/3", "(2/3)*x+a^2-b",
                              "a*x^2", "(a-b)*x^2", "(a^2-1)*x^2", "(a-a)*x^2+b"}) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), a = expr("a", context), b = expr("b", context);
        const auto input = expr(source, context);
        for (const auto relation : relations) {
            const auto cases = solved(input, x, {a, b, a}, relation, context);
            CHECK(!cases.empty());
            for (const char *av : {"-3/2", "0", "1", "7/3"}) {
                for (const char *bv : {"-1", "0", "2"}) {
                    const std::vector<Rule> values{
                        take(rule(a, expr(av, context), context)), take(rule(b, expr(bv, context), context))};
                    CHECK(compare_specialized(cases, input, x, values, relation, context) == 0);
                }
            }
        }
        CHECK(take(semantics::query(a, Property::Real, context)).verdict() == Verdict::Undetermined);
        CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);
        CHECK(context.numeric_status() == 0);
    }
    return 0;
}

static int independent_signs() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context);
    for (const auto relation : relations) {
        for (const bool quadratic : {false, true}) {
            const auto cases = solved(expr(quadratic ? "a*x^2" : "a", context), x, {a}, relation, context);
            CHECK(cases.size() == 3);
            for (const int coefficient : {-2, 0, 3}) {
                const std::vector<Rule> values{take(rule(a, take(integer(coefficient, context)), context))};
                unsigned selected = 0;
                for (const auto &branch : cases) {
                    if (!active(branch, values, context)) continue;
                    ++selected;
                    for (const int point : {-2, 0, 3}) {
                        const int value = quadratic ? coefficient * point * point : coefficient;
                        const auto expected = satisfies((value > 0) - (value < 0), relation);
                        CHECK(take(sets::contains(branch.intervals, take(integer(point, context)), context)).verdict() ==
                            (expected ? Verdict::Proven : Verdict::Disproven));
                    }
                }
                CHECK(selected == 1);
            }
        }
    }
    const auto affine = solved(expr("-2*x+a/3", context), x, {a}, InequalityRelation::GreaterEqual, context);
    CHECK(affine.size() == 1);
    auto set = take(substitute(affine.front().intervals, take(rule(a, expr("1", context), context)), context));
    for (const char *point : {"0", "1/6"})
        CHECK(take(sets::contains(set, expr(point, context), context)).verdict() == Verdict::Proven);
    CHECK(take(sets::contains(set, expr("1/5", context), context)).verdict() == Verdict::Disproven);
    return 0;
}

static int original_domains() {
    for (const char *source : {"x^2+1", "x^2-1", "x^2", "x^3-x", "x^4+1",
                              "(x^2-1)/(x-1)", "1/(1/x)",
                              "x^0", "(1/x)^-2", "a*x^0", "a*(x/x)", "a+0*(1/x)",
                              "a*(x-1)^0*x^2", "x+a^0", "(a/a)*x+a", "a^(-1)*x^2",
                              "(x+a)/(x+a)", "a+0/(x+a)", "(x+a)^0", "0/(a*x^2)",
                              "a^0", "a/a", "(a/a)*x^3", "(a/a)*(x^2-1)/(x-1)", "a^0*(x/x)"}) {
        Context context(aggregate_budget());
        const auto x = expr("x", context), a = expr("a", context), input = expr(source, context);
        for (const auto relation : relations) {
            const auto cases = solved(input, x, {a}, relation, context);
            for (const char *value : {"-1", "1/2", "2"}) {
                const std::vector<Rule> values{take(rule(a, expr(value, context), context))};
                CHECK(compare_specialized(cases, input, x, values, relation, context) == 0);
            }
        }
    }
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context);
    const std::vector<Rule> zero{take(rule(a, expr("0", context), context))};
    for (const char *source : {"a*x^0", "a*(x/x)", "a*(x-1)^0*x^2"}) {
        const auto input = expr(source, context);
        for (const auto relation : relations)
            CHECK(compare_specialized(solved(input, x, {a}, relation, context), input, x, zero, relation, context) == 0);
    }
    for (const char *source : {"x+a^0", "a^0", "a/a", "a^(-1)*x^2",
                              "(a/a)*x^3", "(a/a)*(x^2-1)/(x-1)", "a^0*(x/x)"}) {
        for (const auto relation : relations) {
            const auto cases = solved(expr(source, context), x, {a}, relation, context);
            CHECK(!cases.empty());
            for (const auto &branch : cases) CHECK(!active(branch, zero, context));
        }
    }
    for (const char *source : {"1/(a-a)", "(a-a)^0", "a+0^0", "a/(x-x)"}) {
        const auto parsed = parse(source, context);
        const auto result = parsed ? solve::parametric_inequality(parsed.value(), x, {a}, InequalityRelation::Greater, context) :
            Outcome<std::optional<Cases>>(parsed.error());
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    return 0;
}

static int assumptions() {
    Context setup;
    const auto x = expr("x", setup), a = expr("a", setup);
    const auto input = expr("a*x^2", setup);
    for (const auto property : {Property::Positive, Property::Real}) {
        auto facts = take(Assumptions::create({{a, property}}, setup));
        Context context({}, {}, std::move(facts));
        const auto cases = solved(input, x, {a}, InequalityRelation::Greater, context);
        CHECK(cases.size() == (property == Property::Positive ? 1U : 3U));
        for (const auto &branch : cases) {
            for (const auto &condition : branch.conditions)
                CHECK(condition.property != Property::Real || !same_structure(condition.subject, a));
        }
        if (property == Property::Positive) CHECK(cases.front().conditions.empty());
    }
    const auto cases = solved(expr("x+a", setup), x, {a}, InequalityRelation::Greater, setup);
    CHECK(cases.size() == 1 && !cases.front().conditions.empty());
    const std::vector<Rule> nonreal{take(rule(a, expr("complex(0,1)", setup), setup))};
    CHECK(!active(cases.front(), nonreal, setup));
    const auto rational = solved(expr("x^2+1", setup), x, {a}, InequalityRelation::Greater, setup);
    CHECK(rational.size() == 1 && rational.front().conditions.empty());
    return 0;
}

static int failures() {
    Context setup;
    const auto x = expr("x", setup), a = expr("a", setup), input = expr("x+a", setup);
    for (const char *source : {"x+b", "a*x+1", "x^2-a", "a*x^2+x+1", "x^3+a", "sin(x)", "x^(1/2)", "x^a"})
        CHECK(!take(solve::parametric_inequality(expr(source, setup), x, {a}, InequalityRelation::Greater, setup)));
    const auto approximate = take(add(x, take(import_binary64(0.5, setup)), setup));
    CHECK(!take(solve::parametric_inequality(approximate, x, {a}, InequalityRelation::Greater, setup)));
    const auto bad_relation = solve::parametric_inequality(input, x, {a}, static_cast<InequalityRelation>(-1), setup);
    CHECK(!bad_relation && bad_relation.error().code == ErrorCode::InvalidArgument);
    for (const auto &parameter : {x, expr("1", setup)}) {
        const auto result = solve::parametric_inequality(input, x, {parameter}, InequalityRelation::Greater, setup);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    auto moved = a;
    const auto saved = std::move(moved);
    CHECK(saved);
    for (int argument = 0; argument != 3; ++argument) {
        const auto result = solve::parametric_inequality(argument == 0 ? moved : input,
            argument == 1 ? moved : x, {argument == 2 ? moved : a}, InequalityRelation::Greater, setup);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    const auto invalid_variable = solve::parametric_inequality(input, expr("1", setup), {a}, InequalityRelation::Greater, setup);
    CHECK(!invalid_variable && invalid_variable.error().code == ErrorCode::InvalidArgument);
    for (int limit = 0; limit != 4; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_expansion_terms = 1;
        if (limit == 3) budget.max_depth = 1;
        Context limited(budget);
        const auto result = solve::parametric_inequality(input, x, {a}, InequalityRelation::Greater, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    const auto huge = expr("a*x^18446744073709551616", setup);
    Context limited;
    const auto overflow = solve::parametric_inequality(huge, x, {a}, InequalityRelation::Greater, limited);
    CHECK(!overflow && overflow.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = solve::parametric_inequality(input, x, {a}, InequalityRelation::Greater, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = solve::parametric_inequality(input, x, {a}, InequalityRelation::Greater, setup);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    const auto survived = [&] {
        Context producer;
        return solved(expr("x+a", producer), expr("x", producer), {expr("a", producer)}, InequalityRelation::Greater, producer);
    }();
    Context consumer(aggregate_budget());
    CHECK(compare_specialized(survived, input, x, {take(rule(a, expr("2/3", consumer), consumer))},
        InequalityRelation::Greater, consumer) == 0);
    CHECK(take(semantics::query(a, Property::Real, setup)).verdict() == Verdict::Undetermined);
    return 0;
}

int main() {
    try {
        if (symbolic_forms() || independent_signs() || original_domains() || assumptions() || failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "parametric inequality failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
