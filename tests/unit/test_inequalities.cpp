#include <lmcas/inequalities.hpp>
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
using semantics::Verdict;

static constexpr InequalityRelation relations[] = {
    InequalityRelation::Greater, InequalityRelation::GreaterEqual,
    InequalityRelation::Less, InequalityRelation::LessEqual
};
using test::aggregate_budget;
using test::expr;
using test::take;

static Expression solved(const Expression &input, const Expression &variable,
                         InequalityRelation relation, Context &context) {
    auto result = take(solve::rational_inequality(input, variable, relation, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "rational inequality was not recognized"};
    return std::move(result->intervals);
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
static int membership(const Expression &set, const Expression &point, bool included, Context &context) {
    CHECK(take(sets::contains(set, point, context)).verdict() ==
        (included ? Verdict::Proven : Verdict::Disproven));
    return 0;
}
static int normalized(const Expression &set, Context &context) {
    CHECK(set.kind() == ExpressionKind::IntervalUnion);
    const auto again = take(sets::normalize(set, context));
    CHECK(again && same_structure(set, *again));
    for (std::size_t i = 0; i < set.child_count(); ++i)
        CHECK(take(set.child(i)).kind() == ExpressionKind::Interval);
    return 0;
}

static int signs_and_constants() {
    for (const char *source : {"2*x-3", "-2*x+4", "x^3-x", "x^2-4", "-(x^2-4)",
                              "(x^2-2)*(x-1)^2", "(x-1)^2*(x+2)^3", "(x+1)^4+1"}) {
        Context context(aggregate_budget());
        const auto x = expr("x", context);
        const auto input = expr(source, context);
        const auto zero = expr("0", context);
        for (const auto relation : relations) {
            const auto set = solved(input, x, relation, context);
            CHECK(normalized(set, context) == 0);
            for (int i = -12; i <= 12; ++i) {
                const auto point = take(rational(take(integer(i, context)), expr("4", context), context));
                const auto replaced = take(substitute(input, take(rule(x, point, context)), context));
                const auto value = take(semantics::simplify(replaced, context)).expression();
                const auto sign = take(numeric_compare(value, zero, context));
                CHECK(membership(set, point, satisfies(sign, relation), context) == 0);
            }
        }
        CHECK(context.numeric_status() == 0);
    }
    Context context;
    const auto x = expr("x", context);
    for (const char *source : {"0", "1/3", "-1/3", "1e400", "-1e400"}) {
        const auto value = expr(source, context);
        const auto sign = take(numeric_compare(value, expr("0", context), context));
        for (const auto relation : relations) {
            const auto set = solved(value, x, relation, context);
            CHECK(take(sets::is_entire_line(set, context)).verdict() ==
                (satisfies(sign, relation) ? Verdict::Proven : Verdict::Disproven));
            CHECK(take(sets::is_empty(set, context)).verdict() ==
                (satisfies(sign, relation) ? Verdict::Disproven : Verdict::Proven));
        }
    }
    const auto positive = expr("x^2+1", context);
    CHECK(take(sets::is_entire_line(solved(positive, x, InequalityRelation::Greater, context), context)).verdict() == Verdict::Proven);
    CHECK(take(sets::is_empty(solved(positive, x, InequalityRelation::LessEqual, context), context)).verdict() == Verdict::Proven);
    const auto point = solved(expr("(x-1)^2", context), x, InequalityRelation::LessEqual, context);
    CHECK(point.child_count() == 1);
    const auto interval = take(point.child(0));
    CHECK(interval.interval_closure()->lower_closed && interval.interval_closure()->upper_closed);
    CHECK(take(numeric_equal(take(interval.child(0)), expr("1", context), context)));
    CHECK(take(numeric_equal(take(interval.child(1)), expr("1", context), context)));
    return 0;
}

static int rational_domains() {
    struct Fixture { const char *input; const char *point; int sign; bool defined; };
    const Fixture fixtures[] = {
        {"(x-1)/(x+2)", "-3", 1, true},
        {"(x-1)/(x+2)", "-2", 0, false},
        {"(x-1)/(x+2)", "0", -1, true},
        {"(x-1)/(x+2)", "1", 0, true},
        {"(x-1)^2/(x+2)^2", "-3", 1, true},
        {"(x-1)^2/(x+2)^2", "-2", 0, false},
        {"(x-1)^2/(x+2)^2", "1", 0, true},
        {"(x-1)^3/(x+2)^3", "0", -1, true},
        {"(x-1)^3/(x+2)^3", "2", 1, true},
        {"(x-1)/(x-1)", "1", 0, false},
        {"(x-1)/(x-1)", "0", 1, true},
        {"(x^2-1)/(x-1)", "1", 0, false},
        {"(x^2-1)/(x-1)", "-1", 0, true},
        {"(x^2-1)/(x-1)", "-2", -1, true},
        {"1/(1/x)", "0", 0, false},
        {"1/(1/x)", "-1", -1, true},
        {"1/(1/x)", "1", 1, true},
        {"(1/(x-1))/((x-2)/(x-3))", "1", 0, false},
        {"(1/(x-1))/((x-2)/(x-3))", "2", 0, false},
        {"(1/(x-1))/((x-2)/(x-3))", "3", 0, false},
        {"(1/(x-1))/((x-2)/(x-3))", "0", -1, true},
        {"(1/(x-1))/((x-2)/(x-3))", "4", 1, true},
        {"1/(x/(x-1))", "1", 0, false},
        {"1/(x/(x-1))", "0", 0, false},
        {"(x-x)/x", "0", 0, false},
        {"(x-x)/x", "1", 0, true},
        {"1/x-1/x", "0", 0, false},
        {"1/x-1/x", "2", 0, true},
        {"0*(1/x)", "0", 0, false},
        {"0*(1/x)", "2", 0, true},
        {"(x-1)^0", "1", 0, false},
        {"(x-1)^0", "2", 1, true},
        {"(1/x)^0", "0", 0, false},
        {"(1/x)^0", "2", 1, true},
        {"(x/(x-1))^0", "0", 0, false},
        {"(x/(x-1))^0", "1", 0, false},
        {"(x/(x-1))^0", "2", 1, true},
        {"(1/x)^-2", "0", 0, false},
        {"(1/x)^-2", "-1", 1, true},
        {"(x-1)^-3", "0", -1, true},
        {"(x-1)^-3", "1", 0, false},
        {"(x-1)^-3", "2", 1, true},
        {"x/x+(x-1)/(x-1)", "0", 0, false},
        {"x/x+(x-1)/(x-1)", "1", 0, false},
        {"x/x+(x-1)/(x-1)", "2", 1, true}
    };
    for (const auto &fixture : fixtures) {
        Context context(aggregate_budget());
        const auto x = expr("x", context);
        const auto input = expr(fixture.input, context);
        const auto point = expr(fixture.point, context);
        for (const auto relation : relations) {
            const auto set = solved(input, x, relation, context);
            CHECK(normalized(set, context) == 0);
            CHECK(membership(set, point, fixture.defined && satisfies(fixture.sign, relation), context) == 0);
        }
        CHECK(context.numeric_status() == 0);
    }
    return 0;
}

static int exact_boundaries() {
    Context context(aggregate_budget());
    const auto x = expr("x", context);
    const auto narrow = solved(expr("x*(x-1e-200)", context), x, InequalityRelation::Less, context);
    CHECK(membership(narrow, expr("5e-201", context), true, context) == 0);
    CHECK(membership(narrow, expr("0", context), false, context) == 0);
    CHECK(membership(narrow, expr("1e-200", context), false, context) == 0);
    const auto large = solved(expr("(x-9007199254740992)*(x-9007199254740993)", context),
        x, InequalityRelation::LessEqual, context);
    CHECK(membership(large, expr("9007199254740992", context), true, context) == 0);
    CHECK(membership(large, expr("9007199254740992.5", context), true, context) == 0);
    CHECK(membership(large, expr("9007199254740993", context), true, context) == 0);
    CHECK(membership(large, expr("9007199254740994", context), false, context) == 0);
    const auto small_root = solved(expr("x^2+1e16*x+1", context), x, InequalityRelation::Greater, context);
    CHECK(membership(small_root, expr("0", context), true, context) == 0);
    CHECK(membership(small_root, expr("-5e-17", context), true, context) == 0);
    CHECK(membership(small_root, expr("-2e-16", context), false, context) == 0);

    for (const char *source : {"x^2-2", "x^3-2", "x^3-3*x+1", "x^4-5*x^2+4", "x^5-x-1", "(x^2-2)^2*(x^3-2)^3"}) {
        Context roots_context(aggregate_budget());
        const auto input = expr(source, roots_context);
        auto roots = take(solve::polynomial(input, x, solve::RootDomain::Real, roots_context));
        CHECK(roots && std::holds_alternative<solve::FinitePolynomialSolutions>(*roots));
        const auto closed = solved(input, x, InequalityRelation::GreaterEqual, roots_context);
        const auto strict = solved(input, x, InequalityRelation::Greater, roots_context);
        const auto reciprocal = solved(take(divide(expr("1", roots_context), input, roots_context)),
            x, InequalityRelation::GreaterEqual, roots_context);
        for (const auto &root : std::get<solve::FinitePolynomialSolutions>(*roots).roots) {
            CHECK(membership(closed, root.value, true, roots_context) == 0);
            CHECK(membership(strict, root.value, false, roots_context) == 0);
            CHECK(membership(reciprocal, root.value, false, roots_context) == 0);
            const auto replaced = take(substitute(input, take(rule(x, root.value, roots_context)), roots_context));
            CHECK(take(semantics::equivalent(replaced, expr("0", roots_context), roots_context)).verdict() == Verdict::Proven);
        }
        CHECK(normalized(closed, roots_context) == 0);
        CHECK(roots_context.numeric_status() == 0);
    }
    return 0;
}

static int conjunctions() {
    Context context(aggregate_budget());
    const auto x = expr("x", context);
    const auto all = take(solve::inequalities({}, x, context));
    CHECK(all && take(sets::is_entire_line(all->intervals, context)).verdict() == Verdict::Proven);
    CHECK(normalized(all->intervals, context) == 0);
    const auto guarded = take(solve::inequalities({
        {expr("(a/a)*x-1", context), InequalityRelation::Greater},
        {expr("(a/a)*(x-2)/(x-2)", context), InequalityRelation::Greater}}, x, context));
    CHECK(guarded && guarded->conditions.size() == 1);
    CHECK(guarded->conditions.front().property == semantics::Property::Nonzero);
    CHECK(same_structure(guarded->conditions.front().subject, expr("a", context)));
    CHECK(membership(guarded->intervals, expr("1", context), false, context) == 0);
    CHECK(membership(guarded->intervals, expr("2", context), false, context) == 0);
    CHECK(membership(guarded->intervals, expr("3", context), true, context) == 0);
    const auto product = take(multiply({expr("x+1", context), expr("x-1", context), x}, context));
    const auto region = solved(product, x, InequalityRelation::GreaterEqual, context);
    CHECK(same_structure(region, solved(expr("x^3-x", context), x, InequalityRelation::GreaterEqual, context)));
    const std::vector<solve::Inequality> bounded{
        {x, InequalityRelation::GreaterEqual}, {expr("x-2", context), InequalityRelation::Less}
    };
    const auto bounded_set = take(solve::inequalities(bounded, x, context));
    CHECK(bounded_set && bounded_set->intervals.child_count() == 1);
    CHECK(membership(bounded_set->intervals, expr("0", context), true, context) == 0);
    CHECK(membership(bounded_set->intervals, expr("1", context), true, context) == 0);
    CHECK(membership(bounded_set->intervals, expr("2", context), false, context) == 0);
    const auto mixed = take(solve::inequalities({
        {expr("x^2-2", context), InequalityRelation::Less},
        {x, InequalityRelation::Greater},
        {expr("(x-1)/(x-1)", context), InequalityRelation::GreaterEqual}}, x, context));
    CHECK(mixed && mixed->intervals.child_count() == 2);
    CHECK(membership(mixed->intervals, expr("0", context), false, context) == 0);
    CHECK(membership(mixed->intervals, expr("1/2", context), true, context) == 0);
    CHECK(membership(mixed->intervals, expr("1", context), false, context) == 0);
    CHECK(membership(mixed->intervals, expr("5/4", context), true, context) == 0);
    CHECK(membership(mixed->intervals, expr("3/2", context), false, context) == 0);
    const auto empty = take(solve::inequalities({{x, InequalityRelation::Less},
        {x, InequalityRelation::GreaterEqual}}, x, context));
    CHECK(empty && take(sets::is_empty(empty->intervals, context)).verdict() == Verdict::Proven);
    const auto unknown = take(solve::inequalities({{expr("0", context), InequalityRelation::Less},
        {expr("a*x", context), InequalityRelation::Greater}}, x, context));
    CHECK(!unknown);
    return 0;
}

static int elementary_sets() {
    Context context(aggregate_budget());
    const auto x = expr("x", context);
    using Relation = InequalityRelation;
    const auto absolute = take(solve::inequalities({
        {expr("abs(x+2)+abs(x-1)-3", context), Relation::LessEqual},
        {expr("abs((x+1)/(x+1))-1", context), Relation::LessEqual}}, x, context));
    CHECK(absolute && absolute->intervals.child_count() == 2);
    CHECK(membership(absolute->intervals, expr("-2", context), true, context) == 0);
    CHECK(membership(absolute->intervals, expr("-1", context), false, context) == 0);
    CHECK(membership(absolute->intervals, expr("1", context), true, context) == 0);
    const auto root = take(solve::inequalities({{expr("sqrt(1-x)-(x-2)", context), Relation::Greater}}, x, context));
    CHECK(root && membership(root->intervals, expr("-3", context), true, context) == 0);
    CHECK(membership(root->intervals, expr("1", context), true, context) == 0);
    CHECK(membership(root->intervals, expr("2", context), false, context) == 0);
    const auto log = take(solve::inequalities({{expr("log(2*x,1/2)+2", context), Relation::GreaterEqual}}, x, context));
    CHECK(log && membership(log->intervals, expr("0", context), false, context) == 0);
    CHECK(membership(log->intervals, expr("2", context), true, context) == 0);
    CHECK(membership(log->intervals, expr("3", context), false, context) == 0);
    const auto jumps = take(solve::inequalities({
        {expr("ceil(2*x)-floor(2*x)", context), Relation::LessEqual},
        {expr("x+1", context), Relation::Greater},
        {expr("x-1", context), Relation::LessEqual}}, x, context));
    CHECK(jumps && jumps->intervals.child_count() == 4);
    CHECK(membership(jumps->intervals, expr("-1", context), false, context) == 0);
    CHECK(membership(jumps->intervals, expr("-1/2", context), true, context) == 0);
    CHECK(membership(jumps->intervals, expr("1/4", context), false, context) == 0);
    CHECK(membership(jumps->intervals, expr("1", context), true, context) == 0);
    const auto falling = take(solve::inequalities({
        {expr("floor(2*x)-ceil(3*x)", context), Relation::Greater}}, x, context));
    CHECK(falling && membership(falling->intervals, expr("-1", context), true, context) == 0);
    CHECK(membership(falling->intervals, expr("-1/2", context), false, context) == 0);
    CHECK(membership(falling->intervals, expr("-2/3", context), false, context) == 0);
    CHECK(membership(falling->intervals, expr("-3/2", context), true, context) == 0);
    const auto tangent = take(solve::inequalities({
        {expr("tan(2*x)+1", context), Relation::LessEqual}, {x, Relation::GreaterEqual},
        {expr("x-pi/2", context), Relation::LessEqual}}, x, context));
    CHECK(tangent && tangent->intervals.child_count() == 1);
    CHECK(membership(tangent->intervals, expr("pi/4", context), false, context) == 0);
    CHECK(membership(tangent->intervals, expr("3*pi/8", context), true, context) == 0);
    const auto reflected = take(solve::inequalities({
        {expr("tan(-2*x)+1", context), Relation::LessEqual},
        {expr("x+pi/2", context), Relation::GreaterEqual},
        {expr("x-pi/2", context), Relation::LessEqual}}, x, context));
    CHECK(reflected && reflected->intervals.child_count() == 2);
    CHECK(normalized(reflected->intervals, context) == 0);
    CHECK(membership(take(reflected->intervals.child(0)), expr("-3*pi/8", context), true, context) == 0);
    CHECK(membership(take(reflected->intervals.child(1)), expr("pi/4", context), false, context) == 0);
    return 0;
}

static int projections() {
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context);
    using Relation = InequalityRelation;
    const auto positive = take(solve::parameter_values({expr("x^2+2*a*x+9", context), Relation::Greater},
        x, a, QuantifierType::ForAll, context));
    CHECK(positive && positive->conditions.empty());
    CHECK(membership(positive->intervals, expr("-3", context), false, context) == 0);
    CHECK(membership(positive->intervals, expr("2", context), true, context) == 0);
    CHECK(membership(positive->intervals, expr("3", context), false, context) == 0);
    const auto constant = take(solve::parameter_values({expr("(a+1)*(x-2)", context), Relation::LessEqual},
        x, a, QuantifierType::ForAll, context));
    CHECK(constant && membership(constant->intervals, expr("-1", context), true, context) == 0);
    CHECK(membership(constant->intervals, expr("0", context), false, context) == 0);
    const auto punctured = take(solve::parameter_values({expr("a*x^2+1", context), Relation::Greater},
        x, a, QuantifierType::ForAll, context, {{x, semantics::Property::Nonzero}}));
    CHECK(punctured && punctured->conditions.empty());
    CHECK(take(sets::is_empty(punctured->intervals, context)).verdict() == Verdict::Proven);
    const auto cells = take(solve::floor_partition(expr("floor(4*x)/2-floor(2*x)", context), x, context));
    CHECK(cells && cells->size() == 4);
    CHECK(take(numeric_equal((*cells)[1].value, expr("1/2", context), context)));
    CHECK(take(numeric_equal((*cells)[2].lower, expr("1/2", context), context)));
    CHECK(take(numeric_equal((*cells)[2].value, expr("0", context), context)));
    auto cancelled = take(solve::floor_partition(expr("floor(3*x)-floor(3*x)+1", context), x, context));
    CHECK(cancelled && cancelled->size() == 1);
    CHECK(take(numeric_equal(cancelled->front().upper, expr("1", context), context)));
    auto isolated = take(solve::floor_partition(expr("floor(x)+floor(-x)", context), x, context));
    CHECK(isolated && isolated->size() == 2);
    CHECK((*isolated)[0].lower_closed && (*isolated)[0].upper_closed);
    CHECK(take(numeric_equal((*isolated)[0].upper, expr("0", context), context)));
    CHECK(take(numeric_equal((*isolated)[0].value, expr("0", context), context)));
    CHECK(!(*isolated)[1].lower_closed && !(*isolated)[1].upper_closed);
    CHECK(take(numeric_equal((*isolated)[1].value, expr("-1", context), context)));
    auto shifted = take(solve::floor_partition(expr("floor((x+1)/2)+floor((1-x)/2)", context), x, context));
    CHECK(shifted && shifted->size() == 3);
    CHECK(shifted->front().lower_closed && !shifted->front().upper_closed);
    CHECK(take(numeric_equal((*shifted)[1].lower, expr("1", context), context)));
    CHECK(take(numeric_equal((*shifted)[1].upper, expr("1", context), context)));
    CHECK(take(numeric_equal((*shifted)[1].value, expr("1", context), context)));
    CHECK(!shifted->back().lower_closed && !shifted->back().upper_closed);
    CHECK(take(numeric_equal(shifted->back().upper, expr("2", context), context)));
    const auto clipped = take(solve::parametric_inequalities({
        {expr("x^2+a", context), Relation::LessEqual}, {expr("x-2", context), Relation::Greater}}, x, {a}, context));
    CHECK(clipped);
    for (int value : {-9, -4, 1}) {
        auto replace = take(rule(a, take(integer(value, context)), context));
        unsigned selected = 0;
        for (const auto &branch : *clipped) {
            solve::Conditions guards;
            for (auto condition : branch.conditions)
                guards.push_back(take(semantics::substitute(std::move(condition), replace, context)));
            if (take(semantics::check_conditions(guards, context)) != Verdict::Proven) continue;
            ++selected;
            auto set = take(substitute(branch.intervals, replace, context));
            CHECK(membership(set, expr("2", context), false, context) == 0);
            CHECK(membership(set, expr("3", context), value == -9, context) == 0);
            CHECK((set.child_count() == 0) == (value >= -4));
        }
        CHECK(selected == 1);
    }
    auto line = take(sets::number_domain(NumberDomain::Reals, context));
    const auto range = take(solve::rational_range(expr("1/x", context), x, line, context));
    CHECK(range && range->intervals.child_count() == 2);
    CHECK(membership(range->intervals, expr("0", context), false, context) == 0);
    auto left = take(sets::interval(take(infinity(InfinitySign::Negative, context)), expr("0", context),
        false, true, context));
    const auto inverse = take(solve::inverse_branch(expr("x^2", context), x, left, expr("4", context), context));
    CHECK(inverse && take(numeric_equal(inverse->expression(), expr("-2", context), context)));
    CHECK(take(semantics::check_conditions(inverse->conditions(), context)) == Verdict::Proven);
    return 0;
}

static int failures() {
    Context setup;
    const auto x = expr("x", setup);
    for (const char *source : {"a*x-1", "sin(x)", "exp(x)-2", "x^(1/2)", "x^x"})
        CHECK(!take(solve::rational_inequality(expr(source, setup), x, InequalityRelation::Greater, setup)));
    const auto approximate = take(add(x, take(import_binary64(0.5, setup)), setup));
    CHECK(!take(solve::rational_inequality(approximate, x, InequalityRelation::Greater, setup)));
    for (const char *source : {"1/(x-x)", "(x-x)^0", "(x-x)^-1", "1/(0/x)"}) {
        auto input = parse(source, setup);
        const auto result = input ? solve::rational_inequality(std::move(input).value(), x, InequalityRelation::GreaterEqual, setup) :
            Outcome<std::optional<solve::IntervalCase>>(input.error());
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    Budget cells_budget;
    cells_budget.max_expansion_terms = 4;
    Context few_cells(cells_budget);
    auto partition = solve::floor_partition(expr("floor(9*x)-9*floor(x)", setup), x, few_cells);
    CHECK(!partition && partition.error().code == ErrorCode::ResourceLimit);
    const auto invalid_relation = solve::rational_inequality(x, x, static_cast<InequalityRelation>(-1), setup);
    CHECK(!invalid_relation && invalid_relation.error().code == ErrorCode::InvalidArgument);
    const auto invalid_variable = solve::rational_inequality(x, expr("1", setup), InequalityRelation::Greater, setup);
    CHECK(!invalid_variable && invalid_variable.error().code == ErrorCode::InvalidArgument);
    const auto invalid_empty = solve::inequalities({}, expr("1", setup), setup);
    CHECK(!invalid_empty && invalid_empty.error().code == ErrorCode::InvalidArgument);
    auto moved = x;
    const auto kept = std::move(moved);
    CHECK(kept);
    const auto invalid_input = solve::rational_inequality(moved, x, InequalityRelation::Greater, setup);
    CHECK(!invalid_input && invalid_input.error().code == ErrorCode::InvalidArgument);
    const auto invalid_symbol = solve::rational_inequality(x, moved, InequalityRelation::Greater, setup);
    CHECK(!invalid_symbol && invalid_symbol.error().code == ErrorCode::InvalidArgument);
    const auto invalid_tail = solve::inequalities({{expr("0", setup), InequalityRelation::Less},
        {moved, InequalityRelation::Greater}}, x, setup);
    CHECK(!invalid_tail && invalid_tail.error().code == ErrorCode::InvalidArgument);

    const auto input = expr("(x-1)^2*(x^5-x-1)/(x+2)", setup);
    const std::vector<solve::Inequality> conditions{{input, InequalityRelation::GreaterEqual}};
    for (int limit = 0; limit < 5; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_expansion_terms = 1;
        if (limit == 3) budget.max_depth = 1;
        if (limit == 4) budget.max_integer_bits = 1;
        Context limited(budget);
        const auto result = solve::rational_inequality(input, x, InequalityRelation::GreaterEqual, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
        Context limited_conjunction(budget);
        const auto combined = solve::inequalities(conditions, x, limited_conjunction);
        CHECK(!combined && combined.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = solve::rational_inequality(input, x, InequalityRelation::GreaterEqual, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto stopped_conjunction = solve::inequalities({}, x, cancelled);
    CHECK(!stopped_conjunction && stopped_conjunction.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = solve::rational_inequality(input, x, InequalityRelation::GreaterEqual, setup);
        const auto combined = solve::inequalities(conditions, x, setup);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread &&
            !combined && combined.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    const auto saved = [&] {
        Context retry(aggregate_budget());
        return solved(input, x, InequalityRelation::GreaterEqual, retry);
    }();
    Context consumer(aggregate_budget());
    CHECK(normalized(saved, consumer) == 0);
    CHECK(membership(saved, expr("2", consumer), true, consumer) == 0);
    CHECK(membership(saved, expr("-2", consumer), false, consumer) == 0);
    CHECK(take(solve::inequalities(conditions, x, consumer)).has_value());
    return 0;
}

int unit_test_inequalities(int, char **) {
    try {
        if (signs_and_constants() || rational_domains() || exact_boundaries() || conjunctions() ||
            elementary_sets() || projections() || failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "inequality failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
