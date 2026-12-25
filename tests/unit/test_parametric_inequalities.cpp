#include <lmcas/inequalities.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>
#include <utility>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using solve::InequalityRelation;
using semantics::Property;
using semantics::Verdict;
using Cases = std::vector<solve::IntervalCase>;

static constexpr InequalityRelation comparisons[] = {
    InequalityRelation::Greater, InequalityRelation::GreaterEqual,
    InequalityRelation::Less, InequalityRelation::LessEqual
};
using test::aggregate_budget;
using test::expr;
using test::take;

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
        for (const auto relation : comparisons) {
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
    for (const auto relation : comparisons) {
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
        for (const auto relation : comparisons) {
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
        for (const auto relation : comparisons)
            CHECK(compare_specialized(solved(input, x, {a}, relation, context), input, x, zero, relation, context) == 0);
    }
    for (const char *source : {"x+a^0", "a^0", "a/a", "a^(-1)*x^2",
                              "(a/a)*x^3", "(a/a)*(x^2-1)/(x-1)", "a^0*(x/x)"}) {
        for (const auto relation : comparisons) {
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

static int projection() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context);
    const auto project = [&](const char *source, QuantifierType type, solve::Conditions guards = {}) {
        auto answer = take(solve::parameter_values(expr(source, context), x, a, type, context, std::move(guards)));
        if (!answer || !answer->conditions.empty())
            throw Failure{ErrorCode::InternalInvariant, "parameter projection was not decided"};
        return answer->intervals;
    };
    const auto contains = [&](const Expression &set, const char *point) {
        return take(sets::contains(set, expr(point, context), context)).verdict();
    };
    const auto exists = QuantifierType::Exists, all = QuantifierType::ForAll;
    auto open = project("logical_and(relation(\"lt\",x^2,a),relation(\"ge\",x,a))", exists);
    auto complement = project("logical_or(relation(\"ge\",x^2,a),relation(\"lt\",x,a))", all);
    for (auto point : {"-1", "0", "1", "2"}) {
        CHECK(contains(open, point) == Verdict::Disproven);
        CHECK(contains(complement, point) == Verdict::Proven);
    }
    CHECK(contains(open, "1/2") == Verdict::Proven);
    CHECK(contains(complement, "1/2") == Verdict::Disproven);
    auto overlap = project("logical_and(relation(\"le\",x^2,2),relation(\"le\",(x-a)^2,2))", exists);
    auto expected = take(solve::rational_inequality(expr("a^2-8", context), a, InequalityRelation::LessEqual, context));
    CHECK(expected);
    CHECK(take(sets::subset(overlap, expected->intervals, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::subset(expected->intervals, overlap, context)).verdict() == Verdict::Proven);

    auto strict = project("logical_and(relation(\"lt\",x^2,1),relation(\"lt\",(x-a)^2,1))", exists);
    auto cover = project("logical_or(relation(\"ge\",x^2,1),relation(\"ge\",(x-a)^2,1))", all);
    for (auto point : {"-2", "2", "3"}) {
        CHECK(contains(strict, point) == Verdict::Disproven);
        CHECK(contains(cover, point) == Verdict::Proven);
    }
    for (auto point : {"-3/2", "0", "3/2"}) {
        CHECK(contains(strict, point) == Verdict::Proven);
        CHECK(contains(cover, point) == Verdict::Disproven);
    }
    auto shared = project("logical_and(relation(\"eq\",a*x^2+x,0),relation(\"eq\",x^2-1,0))", exists);
    CHECK(contains(shared, "-1") == Verdict::Proven);
    CHECK(contains(shared, "1") == Verdict::Proven);
    CHECK(contains(shared, "0") == Verdict::Disproven);
    CHECK(contains(shared, "2") == Verdict::Disproven);

    auto family = take(solve::parameter_values(expr("relation(\"gt\",b*x^2+2*x+a,0)", context), x, a, all, context));
    const auto b = expr("b", context);
    CHECK(family && family->conditions.size() == 1 && family->conditions.front().property == Property::Real);
    CHECK(same_structure(family->conditions.front().subject, b));
    const auto specialize = [&](const char *coefficient) {
        return take(substitute(family->intervals, take(rule(b, expr(coefficient, context), context)), context));
    };
    auto upward = specialize("2");
    CHECK(contains(upward, "1/2") == Verdict::Disproven);
    CHECK(contains(upward, "3/4") == Verdict::Proven);
    CHECK(contains(specialize("0"), "3/4") == Verdict::Disproven);
    CHECK(contains(specialize("-1"), "3/4") == Verdict::Disproven);

    auto drop = project("relation(\"eq\",(a-1)*(x-a),0)", exists, {{expr("x-a", context), Property::Nonzero}});
    CHECK(contains(drop, "1") == Verdict::Proven);
    CHECK(contains(drop, "0") == Verdict::Disproven);
    CHECK(contains(drop, "2") == Verdict::Disproven);
    auto cubic = project("logical_and(relation(\"eq\",x^3,a),relation(\"ge\",x,0))", exists);
    CHECK(contains(cubic, "-1") == Verdict::Disproven);
    CHECK(contains(cubic, "0") == Verdict::Proven);
    CHECK(contains(cubic, "2") == Verdict::Proven);

    auto pole = project("relation(\"gt\",(a*x-1)^0,0)", all);
    CHECK(contains(pole, "0") == Verdict::Proven);
    CHECK(contains(pole, "-1") == Verdict::Disproven);
    auto reciprocal = project("logical_and(relation(\"ge\",1/(1/(x-a)),0),relation(\"le\",x,a))", exists);
    CHECK(take(sets::is_empty(reciprocal, context)).verdict() == Verdict::Proven);
    auto skipped = project("logical_or(relation(\"eq\",x,a),relation(\"gt\",1/(x-a)^2,0))", all);
    CHECK(take(sets::is_entire_line(skipped, context)).verdict() == Verdict::Proven);
    auto undefined = project("logical_or(relation(\"gt\",1/(x-a)^2,0),relation(\"eq\",x,a))", all);
    CHECK(take(sets::is_empty(undefined, context)).verdict() == Verdict::Proven);
    CHECK(!take(solve::parameter_values(expr("relation(\"lt\",sin(x),a)", context), x, a, exists, context)));

    auto fibers = take(solve::parametric_inequalities({
        {expr("x^2-a", context), InequalityRelation::LessEqual},
        {expr("x-a", context), InequalityRelation::GreaterEqual}}, x, {a}, context));
    CHECK(fibers);
    for (auto value : {"0", "1/4", "1", "4"}) {
        auto parameter = expr(value, context);
        const auto replace = take(rule(a, parameter, context));
        unsigned selected = 0;
        for (const auto &branch : *fibers) {
            if (!active(branch, {replace}, context)) continue;
            ++selected;
            auto set = take(substitute(branch.intervals, replace, context));
            auto reference = take(solve::inequalities({
                {take(subtract(expr("x^2", context), parameter, context)), InequalityRelation::LessEqual},
                {take(subtract(x, parameter, context)), InequalityRelation::GreaterEqual}}, x, context));
            CHECK(reference);
            CHECK(take(sets::subset(set, reference->intervals, context)).verdict() == Verdict::Proven);
            CHECK(take(sets::subset(reference->intervals, set, context)).verdict() == Verdict::Proven);
        }
        CHECK(selected == 1);
    }
    return 0;
}

static int moving_sections() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context), b = expr("b", context);
    using Relation = InequalityRelation;
    const auto affine = expr("a*x+b", context);
    const auto cases = solved(affine, x, {a, b}, Relation::GreaterEqual, context);
    for (auto slope : {"-1", "0", "2"}) {
        for (auto intercept : {"-1", "0", "1"}) {
            const std::vector<Rule> values{take(rule(a, expr(slope, context), context)),
                take(rule(b, expr(intercept, context), context))};
            CHECK(compare_specialized(cases, affine, x, values, Relation::GreaterEqual, context) == 0);
        }
    }

    const auto quotient = expr("(x-a)/(x-b)", context);
    const auto rational = take(solve::parametric_inequalities({{quotient, Relation::GreaterEqual}}, x, {a, b}, context));
    CHECK(rational);
    for (auto pole : {"-1", "0", "1"}) {
        const std::vector<Rule> values{take(rule(a, expr("0", context), context)),
            take(rule(b, expr(pole, context), context))};
        CHECK(compare_specialized(*rational, quotient, x, values, Relation::GreaterEqual, context) == 0);
    }

    const auto inputs = std::vector<solve::Inequality>{
        {expr("x^2-a", context), Relation::LessEqual}, {expr("x-b", context), Relation::Greater}};
    const auto fibers = take(solve::parametric_inequalities(inputs, x, {a, b}, context));
    CHECK(fibers);
    for (auto radius : {"-1", "0", "1", "4"}) {
        for (auto lower : {"-1", "0", "1"}) {
            const std::vector<Rule> values{take(rule(a, expr(radius, context), context)),
                take(rule(b, expr(lower, context), context))};
            auto expected = take(solve::inequalities({
                {take(substitute(inputs[0].expression, values, context)), Relation::LessEqual},
                {take(substitute(inputs[1].expression, values, context)), Relation::Greater}}, x, context));
            CHECK(expected);
            unsigned selected = 0;
            for (const auto &branch : *fibers) {
                if (!active(branch, values, context)) continue;
                ++selected;
                auto set = take(substitute(branch.intervals, values, context));
                CHECK(take(sets::subset(set, expected->intervals, context)).verdict() == Verdict::Proven);
                CHECK(take(sets::subset(expected->intervals, set, context)).verdict() == Verdict::Proven);
            }
            CHECK(selected == 1);
        }
    }

    solve::Conditions premises{{expr("x-b", context), Property::Nonzero}};
    const std::vector<Expression> parameters{a, b};
    auto region = take(solve::inequality_region({{expr("x-a", context), Relation::GreaterEqual}},
        x, &parameters, premises, context));
    CHECK(region.restrictions.empty());
    const std::vector<Rule> values{take(rule(a, expr("1", context), context)), take(rule(b, expr("2", context), context))};
    unsigned selected = 0;
    for (const auto &branch : region.branches) {
        if (!active(branch, values, context)) continue;
        ++selected;
        auto set = take(substitute(branch.intervals, values, context));
        CHECK(take(sets::contains(set, expr("1", context), context)).verdict() == Verdict::Proven);
        CHECK(take(sets::contains(set, expr("2", context), context)).verdict() == Verdict::Disproven);
        CHECK(take(sets::contains(set, expr("3", context), context)).verdict() == Verdict::Proven);
    }
    CHECK(selected == 1);
    return 0;
}

static int algebraic_sections() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context), b = expr("b", context);
    const auto ge = InequalityRelation::GreaterEqual;
    auto cubic = expr("x^3+a*x+b", context);
    auto cases = solved(cubic, x, {a, b}, ge, context);
    // A repeated left root precedes the simple root in real order but
    // follows it in the multiplicity ordering of the polynomial solver.
    for (const auto &pair : {std::pair{-3, -2}, {-3, 2}, {-3, 0}, {0, 0}, {1, 1}}) {
        const std::vector<Rule> values{take(rule(a, take(integer(pair.first, context)), context)),
            take(rule(b, take(integer(pair.second, context)), context))};
        CHECK(compare_specialized(cases, cubic, x, values, ge, context) == 0);
    }

    auto quartic = expr("a*x^4+x^2-b", context);
    auto fibers = take(solve::parametric_inequalities({{quartic, ge}}, x, {a, b}, context));
    CHECK(fibers);
    for (const auto &pair : {std::pair{0, 4}, {1, 0}, {-1, 0}, {1, 2}}) {
        const std::vector<Rule> values{take(rule(a, take(integer(pair.first, context)), context)),
            take(rule(b, take(integer(pair.second, context)), context))};
        CHECK(compare_specialized(*fibers, quartic, x, values, ge, context) == 0);
    }

    auto quotient = expr("(x^5-a)/(x-a)", context);
    auto poles = solved(quotient, x, {a}, ge, context);
    for (auto parameter : {"0", "1", "32"}) {
        CHECK(compare_specialized(poles, quotient, x,
            {take(rule(a, expr(parameter, context), context))}, ge, context) == 0);
    }
    return 0;
}

static int factored_sections() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context), b = expr("b", context);
    for (bool pole : {false, true}) {
        auto input = expr(pole ? "(a*x-b)^12*(x-1)^5/(a*x-b)^2" : "(a*x-b)^12*(x-1)^5", context);
        const auto fibers = take(solve::parametric_inequalities({
            {input, InequalityRelation::LessEqual}, {x, InequalityRelation::GreaterEqual}}, x, {a, b}, context));
        CHECK(fibers);
        for (const auto &pair : {std::pair{0, 0}, {0, 1}, {1, 0}, {2, 1}, {1, 1}, {-1, 1}, {1, 2}}) {
            const std::vector<Rule> values{take(rule(a, take(integer(pair.first, context)), context)),
                take(rule(b, take(integer(pair.second, context)), context))};
            unsigned selected = 0;
            for (const auto &branch : *fibers) {
                if (!active(branch, values, context)) continue;
                ++selected;
                const auto set = take(substitute(branch.intervals, values, context));
                for (int i = -1; i <= 9; ++i) {
                    const auto point = take(rational(take(integer(i, context)), expr("4", context), context));
                    const bool root = pair.first * i == 4 * pair.second;
                    const bool inside = i >= 0 && (root ? !pole : i <= 4);
                    CHECK(take(sets::contains(set, point, context)).verdict() ==
                        (inside ? Verdict::Proven : Verdict::Disproven));
                }
            }
            CHECK(selected == 1);
        }
    }
    return 0;
}

static int nested_projection() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), y = expr("y", context), a = expr("a", context);
    auto reals = take(sets::number_domain(NumberDomain::Reals, context));
    auto witness = take(quantifier(QuantifierType::Exists, y, reals,
        expr("relation(\"eq\",y^2,x^2+a)", context), context));
    auto result = take(solve::parameter_values(witness, x, a, QuantifierType::ForAll, context));
    CHECK(result && result->conditions.empty());
    CHECK(take(sets::contains(result->intervals, expr("-1", context), context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(result->intervals, expr("0", context), context)).verdict() == Verdict::Proven);
    CHECK(take(sets::contains(result->intervals, expr("1", context), context)).verdict() == Verdict::Proven);

    auto repeated = take(quantifier(QuantifierType::Exists, y, reals,
        expr("logical_or(relation(\"lt\",x,0),logical_and(relation(\"eq\",(a*y-x)^12,0),"
             "relation(\"le\",0,y)))", context), context));
    auto positive = take(solve::parameter_values(repeated, x, a, QuantifierType::ForAll, context));
    CHECK(positive && positive->conditions.empty());
    CHECK(take(sets::contains(positive->intervals, expr("-1", context), context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(positive->intervals, expr("0", context), context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(positive->intervals, expr("1", context), context)).verdict() == Verdict::Proven);

    auto partial = take(quantifier(QuantifierType::ForAll, y, reals,
        expr("relation(\"gt\",1/(y-x)^2,0)", context), context));
    auto real_witness = take(quantifier(QuantifierType::Exists, y, reals,
        expr("relation(\"eq\",y,x)", context), context));
    CHECK(take(relations::truth(real_witness, context)).verdict() == Verdict::Undetermined);
    auto real = take(Assumptions::create({{x, Property::Real}}, context));
    Context restricted(aggregate_budget(), {}, std::move(real));
    CHECK(take(relations::truth(real_witness, restricted)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(partial, Property::Defined, restricted)).verdict() == Verdict::Disproven);
    auto negation = take(solve::parameter_values(take(relations::logical_not(partial, context)), x, a,
        QuantifierType::Exists, context));
    CHECK(negation && take(sets::is_empty(negation->intervals, context)).verdict() == Verdict::Proven);

    auto span = take(sets::interval(expr("0", context), expr("1", context), true, false, context));
    auto bounded = take(quantifier(QuantifierType::ForAll, y, span,
        expr("relation(\"lt\",y,x)", context), context));
    auto predicate = take(relations::logical_and(bounded, expr("relation(\"le\",x,a)", context), context));
    auto minimum = take(solve::parameter_values(predicate, x, a, QuantifierType::Exists, context));
    CHECK(minimum && minimum->conditions.empty());
    CHECK(take(sets::contains(minimum->intervals, expr("1/2", context), context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(minimum->intervals, expr("1", context), context)).verdict() == Verdict::Proven);

    auto moving = take(sets::interval(x, a, true, false, context));
    auto interior = take(quantifier(QuantifierType::Exists, y, moving,
        expr("relation(\"eq\",y^3,8)", context), context));
    auto projected = take(solve::parameter_values(interior, x, a, QuantifierType::Exists, context));
    CHECK(projected && projected->conditions.empty());
    CHECK(take(sets::contains(projected->intervals, expr("2", context), context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(projected->intervals, expr("3", context), context)).verdict() == Verdict::Proven);
    return 0;
}

static int real_binders() {
    Context context(aggregate_budget());
    auto x = expr("x", context), y = expr("y", context);
    auto reals = take(sets::number_domain(NumberDomain::Reals, context));
    auto witness = take(quantifier(QuantifierType::Exists, y, reals,
        expr("relation(\"eq\",y^2,x)", context), context));
    auto all = take(quantifier(QuantifierType::ForAll, x, reals, witness, context));
    CHECK(take(relations::truth(all, context)).verdict() == Verdict::Disproven);
    auto nonnegative = take(sets::normalize(take(set_builder(x, reals, witness, context)), context));
    CHECK(nonnegative);
    CHECK(take(sets::contains(*nonnegative, expr("-1", context), context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(*nonnegative, expr("0", context), context)).verdict() == Verdict::Proven);
    CHECK(take(sets::contains(*nonnegative, expr("3", context), context)).verdict() == Verdict::Proven);

    solve::Conditions inherited{{witness, Property::Truth}};
    auto region = take(solve::inequality_region({{expr("x-1", context), InequalityRelation::Less}},
        x, nullptr, inherited, context));
    CHECK(!region.predicate && inherited.empty());
    CHECK(take(sets::contains(region.domain, expr("-1", context), context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(region.domain, expr("0", context), context)).verdict() == Verdict::Proven);
    CHECK(take(sets::contains(region.domain, expr("1", context), context)).verdict() == Verdict::Disproven);

    auto positive = take(sets::interval(expr("0", context), expr("1", context), false, true, context));
    auto reciprocal = expr("relation(\"gt\",1/x^2,0)", context);
    auto bounded = take(quantifier(QuantifierType::ForAll, x, positive, reciprocal, context));
    CHECK(take(relations::truth(bounded, context)).verdict() == Verdict::Proven);
    auto unbounded = take(quantifier(QuantifierType::ForAll, x, reals, reciprocal, context));
    CHECK(take(semantics::query(unbounded, Property::Defined, context)).verdict() == Verdict::Disproven);
    auto undefined = relations::truth(unbounded, context);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    Context cancelled;
    cancelled.cancel();
    auto stopped = relations::truth(all, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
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
    for (const char *source : {"x+b", "sin(x)", "x^(1/2)", "x^a"})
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

int unit_test_parametric_inequalities(int, char **) {
    try {
        if (symbolic_forms() || independent_signs() || original_domains() || projection() ||
            moving_sections() || algebraic_sections() || factored_sections() || nested_projection() ||
            real_binders() || assumptions() || failures())
            return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "parametric inequality failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
