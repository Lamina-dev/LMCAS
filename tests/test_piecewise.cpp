#include <lmcas/piecewise.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>
#include <lmcas/quantity.hpp>

#include <cstdio>
#include <cstdlib>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
using semantics::Property;
using semantics::Verdict;

template<class T> T value(Outcome<T> result) {
    if (!result) { std::fprintf(stderr, "%s\n", result.error().message); std::exit(1); }
    return std::move(result).value();
}
template<class T> bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}
Expression expr(const char *text, Context &context) { return value(parse(text, context)); }
Expression predicate(RelationOp op, const Expression &a, const Expression &b, Context &context) {
    return value(relations::relation(op, a, b, context));
}
bool equal(const Expression &a, const Expression &b, Context &context) {
    const auto proof = value(semantics::equivalent(a, b, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
bool limit_equal(const calculus::LimitResult &result, const Expression &expected, Context &context) {
    const auto *answer = std::get_if<semantics::Result>(&result);
    return answer && answer->kind() == semantics::ResultKind::Value && answer->conditions().empty() &&
        equal(answer->expression(), expected, context);
}
calculus::LimitResult limit_at(const Expression &body, const Expression &x, const Expression &point,
    LimitDirection direction, Context &context) {
    return value(calculus::limit(value(lmcas::limit(body,
        {x, point, BindingDomain::Real, direction}, context)), context));
}

bool ordered_selection() {
    Context construction;
    const auto x = expr("x", construction), y = expr("y", construction);
    const auto zero = expr("0", construction), one = expr("1", construction), two = expr("2", construction);
    const auto yes = predicate(RelationOp::Equal, one, one, construction);
    const auto no = predicate(RelationOp::Equal, one, zero, construction);
    const auto unknown = predicate(RelationOp::Equal, y, zero, construction);
    const auto invalid = expr("1/x", construction);
    const auto invalid_condition = predicate(RelationOp::Equal, invalid, one, construction);
    const auto facts = value(Assumptions::create({{x, Property::Nonzero, false}}, construction));
    Context context({}, {}, facts);
    const auto first = value(piecewise({{one, yes}, {invalid, invalid_condition}}, invalid, context));
    CHECK(first.kind() == ExpressionKind::Piecewise && first.child_count() == 5);
    CHECK(first.shape() && first.shape()->kind == ShapeKind::Scalar);
    CHECK(equal(value(semantics::simplify(first, context)).expression(), one, context));
    CHECK(value(semantics::query(first, Property::Defined, context)).verdict() == Verdict::Proven);
    CHECK(value(numeric_equal(value(approximate(first, 20, context)), one, context)));
    const auto skipped = value(piecewise({{invalid, no}, {two, yes}}, std::nullopt, context));
    CHECK(equal(value(semantics::simplify(skipped, context)).expression(), two, context));
    const auto held = value(piecewise({{invalid, unknown}, {two, yes}}, one, context));
    const auto unresolved = value(semantics::simplify(held, context));
    CHECK(unresolved.kind() == semantics::ResultKind::Unevaluated && same_structure(unresolved.expression(), held));
    CHECK(value(semantics::query(held, Property::Defined, context)).verdict() == Verdict::Undetermined);
    const auto missing = value(piecewise({{one, no}}, std::nullopt, context));
    CHECK(fails(semantics::simplify(missing, context), ErrorCode::Domain));
    CHECK(value(semantics::query(missing, Property::Defined, context)).verdict() == Verdict::Disproven);
    CHECK(fails(approximate(missing, 15, context), ErrorCode::Domain));
    const auto bad_condition = value(piecewise({{one, zero}}, two, context));
    CHECK(fails(semantics::simplify(bad_condition, context), ErrorCode::Domain));
    const auto dead_condition = value(piecewise({{one, yes}, {two, zero}}, std::nullopt, context));
    CHECK(equal(value(semantics::simplify(dead_condition, context)).expression(), one, context));
    const auto selected_invalid = value(piecewise({{invalid, yes}}, one, context));
    CHECK(fails(semantics::simplify(selected_invalid, context), ErrorCode::Domain));
    CHECK(fails(piecewise({}, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(piecewise({}, std::nullopt, context), ErrorCode::InvalidArgument));
    return true;
}

bool shapes_and_conditions() {
    Context context;
    const auto x = expr("x", context), one = expr("1", context), zero = expr("0", context);
    const auto yes = predicate(RelationOp::Equal, one, one, context);
    const auto no = predicate(RelationOp::Equal, one, zero, context);
    const auto unknown = predicate(RelationOp::Equal, x, zero, context);
    const auto row = value(vector({one, zero}, context));
    const auto mixed = value(piecewise({{row, unknown}}, one, context));
    CHECK(!mixed.shape());
    CHECK(value(semantics::query(mixed, Property::Real, context)).verdict() == Verdict::Undetermined);
    CHECK(value(semantics::equivalent(mixed, one, context)).verdict() == Verdict::Undetermined);
    const auto real_facts = value(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, real_facts);
    CHECK(value(semantics::query(mixed, Property::Defined, real_context)).verdict() == Verdict::Proven);
    const auto held_sum = value(add(mixed, one, real_context));
    CHECK(!held_sum.shape());
    CHECK(value(semantics::query(held_sum, Property::Defined, real_context)).verdict() == Verdict::Undetermined);
    const auto selected = value(piecewise({{row, no}}, one, context));
    CHECK(!selected.shape());
    CHECK(value(semantics::query(selected, Property::Integer, context)).verdict() == Verdict::Proven);
    CHECK(equal(value(semantics::simplify(selected, context)).expression(), one, context));
    const auto selected_row = value(piecewise({{row, yes}}, one, context));
    CHECK(same_structure(value(semantics::simplify(selected_row, context)).expression(), row));
    const auto common = value(piecewise({{row, unknown}}, row, context));
    CHECK(common.shape() && common.shape()->kind == ShapeKind::Vector && common.shape()->rows == 2);
    const auto restored = value(decode(value(encode(mixed, context)), context));
    CHECK(same_structure(restored, mixed) && !restored.shape());
    CHECK(same_structure(value(parse(value(display(mixed, context)), context)), mixed));
    const auto conditioned = value(piecewise({{expr("x/x", context), yes}}, one, context));
    const auto formal = value(semantics::formal_simplify(conditioned, context));
    CHECK(formal.kind() == semantics::ResultKind::Conditional && !formal.conditions().empty());
    CHECK(equal(formal.expression(), one, context));
    const auto nested_condition = value(piecewise({{yes, yes}}, zero, context));
    CHECK(!nested_condition.shape());
    const auto nested = value(piecewise({{one, nested_condition}}, zero, context));
    CHECK(equal(value(semantics::simplify(nested, context)).expression(), one, context));
    return true;
}

bool finite_limits() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto above = predicate(RelationOp::Greater, x, zero, context);
    const auto below = predicate(RelationOp::Less, x, zero, context);
    const auto jump = value(piecewise({{expr("x+1", context), above}, {expr("x-1", context), below}}, std::nullopt, context));
    CHECK(limit_equal(limit_at(jump, x, zero, LimitDirection::FromAbove, context), one, context));
    CHECK(limit_equal(limit_at(jump, x, zero, LimitDirection::FromBelow, context), expr("-1", context), context));
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(limit_at(jump, x, zero, LimitDirection::Both, context)));
    CHECK(value(calculus::continuity_at(jump, x, zero, context)) == calculus::Continuity::Jump);
    const auto square = expr("x^2", context);
    const auto hole = value(piecewise({{square, above}, {square, below}}, std::nullopt, context));
    CHECK(limit_equal(limit_at(hole, x, zero, LimitDirection::Both, context), zero, context));
    CHECK(value(calculus::continuity_at(hole, x, zero, context)) == calculus::Continuity::Removable);
    const auto continuous = value(piecewise({{square, predicate(RelationOp::GreaterEqual, x, one, context)},
        {expr("2*x-1", context), predicate(RelationOp::Less, x, one, context)}}, std::nullopt, context));
    for (auto direction : {LimitDirection::FromAbove, LimitDirection::FromBelow, LimitDirection::Both})
        CHECK(limit_equal(limit_at(continuous, x, one, direction, context), one, context));
    CHECK(value(calculus::continuity_at(continuous, x, one, context)) == calculus::Continuity::Continuous);
    const auto smooth_quotient = value(divide(value(subtract(continuous, one, context)),
        value(subtract(x, one, context)), context));
    CHECK(limit_equal(limit_at(smooth_quotient, x, one, LimitDirection::Both, context), expr("2", context), context));
    const auto corner = value(piecewise({{x, above}}, value(negate(x, context)), context));
    const auto corner_quotient = value(divide(corner, x, context));
    CHECK(limit_equal(limit_at(corner_quotient, x, zero, LimitDirection::FromAbove, context), one, context));
    CHECK(limit_equal(limit_at(corner_quotient, x, zero, LimitDirection::FromBelow, context), expr("-1", context), context));
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(
        limit_at(corner_quotient, x, zero, LimitDirection::Both, context)));
    const auto boundary = expr("1e308", context);
    for (bool reversed : {false, true}) {
        const auto condition = reversed ? predicate(RelationOp::Less, boundary, x, context) :
            predicate(RelationOp::Greater, x, boundary, context);
        const auto body = value(piecewise({{one, condition}}, expr("-1", context), context));
        CHECK(limit_equal(limit_at(body, x, boundary, LimitDirection::FromAbove, context), one, context));
        CHECK(limit_equal(limit_at(body, x, boundary, LimitDirection::FromBelow, context), expr("-1", context), context));
    }
    const auto point_only = value(piecewise({{one, predicate(RelationOp::Equal, x, zero, context)}}, square, context));
    CHECK(limit_equal(limit_at(point_only, x, zero, LimitDirection::Both, context), zero, context));
    CHECK(value(calculus::continuity_at(point_only, x, zero, context)) == calculus::Continuity::Removable);
    const auto removable_quotient = value(divide(value(subtract(point_only, one, context)), x, context));
    CHECK(std::holds_alternative<calculus::LimitDoesNotExist>(
        limit_at(removable_quotient, x, zero, LimitDirection::Both, context)));
    const auto jump_quotient = value(divide(jump, x, context));
    CHECK(limit_equal(limit_at(jump_quotient, x, zero, LimitDirection::Both, context),
        value(infinity(InfinitySign::Positive, context)), context));
    const auto invalid = expr("ln(x)", context);
    const auto dead = value(piecewise({{one, above}}, invalid, context));
    CHECK(limit_equal(limit_at(dead, x, zero, LimitDirection::FromAbove, context), one, context));
    const auto mixed = value(piecewise({{one, above}}, value(vector({one}, context)), context));
    CHECK(limit_equal(limit_at(mixed, x, zero, LimitDirection::FromAbove, context), one, context));
    return true;
}

bool tails_and_uncertainty() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context);
    const auto one = expr("1", context), two = expr("2", context);
    const auto reciprocal = expr("1/x", context);
    const auto body = value(piecewise({{one, predicate(RelationOp::Equal, reciprocal, zero, context)}}, two, context));
    for (auto sign : {InfinitySign::Positive, InfinitySign::Negative}) {
        const auto endpoint = value(infinity(sign, context));
        CHECK(limit_equal(limit_at(body, x, endpoint, LimitDirection::Both, context), two, context));
        const auto nonzero = value(piecewise({{one, predicate(RelationOp::NotEqual, reciprocal, zero, context)}}, two, context));
        CHECK(limit_equal(limit_at(nonzero, x, endpoint, LimitDirection::Both, context), one, context));
    }
    const auto complex_condition = predicate(RelationOp::Equal, expr("x+complex(0,1)", context), zero, context);
    const auto complex_guard = value(piecewise({{one, complex_condition}}, two, context));
    CHECK(limit_equal(limit_at(complex_guard, x, zero, LimitDirection::Both, context), two, context));
    const auto endpoint = value(infinity(InfinitySign::Positive, context));
    const auto infinite_branch = value(piecewise({{endpoint, predicate(RelationOp::Greater, x, zero, context)}}, one, context));
    CHECK(limit_equal(limit_at(infinite_branch, x, zero, LimitDirection::FromAbove, context), endpoint, context));
    const auto unknown = predicate(RelationOp::Equal, y, zero, context);
    const auto held = value(piecewise({{one, unknown}, {two, predicate(RelationOp::Greater, x, zero, context)}}, zero, context));
    const auto call = value(lmcas::limit(held, {x, zero, BindingDomain::Real, LimitDirection::FromAbove}, context));
    const auto result = value(calculus::limit(call, context));
    const auto *unresolved = std::get_if<semantics::Result>(&result);
    CHECK(unresolved && unresolved->kind() == semantics::ResultKind::Unevaluated && same_structure(unresolved->expression(), call));
    CHECK(!value(calculus::continuity_at(held, x, zero, context)));
    const auto missing = value(piecewise({{one, predicate(RelationOp::Less, x, zero, context)}}, std::nullopt, context));
    CHECK(fails(calculus::limit(value(lmcas::limit(missing,
        {x, zero, BindingDomain::Real, LimitDirection::FromAbove}, context)), context), ErrorCode::Domain));
    return true;
}

bool resources() {
    Context construction;
    const auto x = expr("x", construction), one = expr("1", construction), zero = expr("0", construction);
    const auto condition = predicate(RelationOp::Greater, x, zero, construction);
    const auto body = value(piecewise({{one, condition}}, zero, construction));
    Budget budget;
    budget.max_output_nodes = 0;
    Context empty(budget);
    CHECK(fails(piecewise({{one, condition}}, zero, empty), ErrorCode::ResourceLimit));
    budget.max_output_nodes = 5;
    Context small(budget);
    CHECK(fails(semantics::simplify(body, small), ErrorCode::ResourceLimit));
    Budget stopped;
    stopped.max_steps = 0;
    Context no_steps(stopped);
    CHECK(fails(semantics::simplify(body, no_steps), ErrorCode::ResourceLimit));
    const auto call = value(lmcas::limit(body, {x, zero, BindingDomain::Real, LimitDirection::Both}, construction));
    Context no_limit_steps(stopped);
    CHECK(fails(calculus::limit(call, no_limit_steps), ErrorCode::ResourceLimit));
    Budget shallow;
    shallow.max_depth = 1;
    Context no_depth(shallow);
    CHECK(fails(semantics::query(body, Property::Defined, no_depth), ErrorCode::ResourceLimit));
    return true;
}
bool calculus_and_dimensions() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto lower = expr("-1", context);
    const auto smooth = expr("piecewise(x^2,relation(\"lt\",x,0),x^2)", context);
    const auto derivative = value(lmcas::derivative(smooth, {x, zero, BindingDomain::Real}, context));
    const auto differentiated = value(calculus::differentiate(derivative, context));
    CHECK(differentiated.kind() == semantics::ResultKind::Value && equal(differentiated.expression(), zero, context));
    const auto corner = expr("piecewise(-x,relation(\"lt\",x,0),x)", context);
    CHECK(fails(calculus::differentiate(value(lmcas::derivative(corner,
        {x, zero, BindingDomain::Real}, context)), context), ErrorCode::Domain));
    for (const bool reverse : {false, true}) {
        const auto body = expr("piecewise(x,relation(\"lt\",x,0),2*x)", context);
        const auto input = value(integral(body, {x, reverse ? one : lower, reverse ? lower : one}, context));
        const auto result = value(calculus::integrate(input, context));
        CHECK(result.kind() == semantics::ResultKind::Value);
        CHECK(equal(result.expression(), expr(reverse ? "-0.5" : "0.5", context), context));
    }
    const auto inactive = expr("piecewise(-1,relation(\"lt\",x,0),ln(x))", context);
    const auto active_integral = value(calculus::integrate(value(integral(inactive,
        {x, expr("-2", context), lower}, context)), context));
    CHECK(active_integral.kind() == semantics::ResultKind::Value && equal(active_integral.expression(), lower, context));
    const auto poles = expr("piecewise(1/x,relation(\"lt\",x,0),-1/x)", context);
    const auto divergent = value(calculus::integrate(value(integral(poles, {x, lower, one}, context)), context));
    CHECK(divergent.kind() == semantics::ResultKind::Value);
    CHECK(equal(divergent.expression(), expr("infinity(-1)", context), context));
    const auto missing = expr("piecewise(1,relation(\"lt\",x,0))", context);
    CHECK(fails(calculus::integrate(value(integral(missing, {x, lower, one}, context)), context), ErrorCode::Domain));
    const auto outer_facts = value(Assumptions::create({{x, Property::Positive}}, context));
    Context outer({}, {}, outer_facts);
    const auto scoped = expr("piecewise(x,relation(\"gt\",x,0),2*x)", context);
    const auto scoped_call = value(integral(scoped, {x, x, expr("x+1", context)}, context));
    const auto scoped_result = value(calculus::integrate(scoped_call, outer));
    CHECK(scoped_result.kind() == semantics::ResultKind::Value);
    CHECK(equal(scoped_result.expression(), expr("x+rational(1,2)", context), outer));
    const auto quadratic = expr("piecewise(1,relation(\"gt\",x^2,1),2)", context);
    const auto quadratic_result = value(calculus::integrate(value(integral(quadratic,
        {x, expr("-2", context), expr("2", context)}, context)), context));
    CHECK(quadratic_result.kind() == semantics::ResultKind::Value);
    CHECK(equal(quadratic_result.expression(), expr("6", context), context));
    const auto rational = expr("piecewise(1,relation(\"gt\",1/x,0),-1)", context);
    const auto rational_result = value(calculus::integrate(value(integral(rational,
        {x, lower, one}, context)), context));
    CHECK(rational_result.kind() == semantics::ResultKind::Value && equal(rational_result.expression(), zero, context));
    const auto mixed = expr("piecewise(quantity(1,\"m\"),relation(\"eq\",x,0),quantity(1,\"s\"))", context);
    CHECK(!value(units::dimension_of(mixed, context)));
    const auto common = expr("piecewise(quantity(1,\"m\"),relation(\"eq\",x,0),quantity(1,\"cm\"))", context);
    const auto dimension = value(units::dimension_of(common, context));
    CHECK(dimension && units::same_structure(*dimension, value(units::base_dimension("m", context))));
    const auto dead = expr("piecewise(quantity(1,\"m\")+quantity(1,\"s\"),relation(\"eq\",1,0),quantity(3,\"m\"))", context);
    const auto selected = value(semantics::simplify(dead, context));
    CHECK(selected.kind() == semantics::ResultKind::Value && selected.expression().quantity());
    CHECK(equal(value(units::strip_display(selected.expression(), context)), expr("3", context), context));
    const auto lazy = expr("piecewise(ln(0)+1/0,relation(\"eq\",1,0),rational(1,3))", context);
    CHECK(equal(value(semantics::simplify(lazy, context)).expression(), expr("rational(1,3)", context), context));
    CHECK(same_structure(value(parse(value(display(lazy, context)), context)), lazy));
    return true;
}

bool logical_integrals() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto two = expr("2", context), lower = expr("-1", context);
    const auto yes = predicate(RelationOp::Equal, one, one, context);
    const auto no = predicate(RelationOp::Equal, one, zero, context);
    const auto below = predicate(RelationOp::Less, x, zero, context);
    const auto held = [&](const char *text) { return value(expr(text, context).child(1)); };
    const auto invalid = held("piecewise(1,relation(\"eq\",1/(x-x),0),2)");
    const auto unsupported = predicate(RelationOp::Greater, expr("sin(x)", context), zero, context);
    const auto conditional_domain = value(relations::logical_or(below, invalid, context));
    CHECK(value(semantics::query(conditional_domain, Property::Defined, context)).verdict() == Verdict::Undetermined);
    CHECK(value(relations::truth(conditional_domain, context)).verdict() == Verdict::Undetermined);
    const auto call = [&](const Expression &condition, const Expression &a, const Expression &b) {
        return value(integral(value(piecewise({{one, condition}}, two, context)), {x, a, b}, context));
    };
    for (const auto &dead : {invalid, unsupported}) {
        const auto conjunction = value(relations::logical_and(no, dead, context));
        const auto disjunction = value(relations::logical_or(yes, dead, context));
        const auto implication = value(relations::logical_implies(no, dead, context));
        for (const auto &condition : {conjunction, disjunction, implication}) {
            const auto result = value(calculus::integrate(call(condition, lower, one), context));
            CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
            CHECK(equal(result.expression(), condition.kind() == ExpressionKind::LogicalAnd ?
                expr("4", context) : two, context));
        }
        const auto guarded = value(relations::logical_and(below,
            value(relations::logical_or(below, dead, context)), context));
        const auto implied = value(relations::logical_not(value(relations::logical_implies(below,
            value(relations::logical_and(value(relations::logical_not(below, context)), dead, context)), context)), context));
        for (const auto &condition : {guarded, implied}) {
            for (bool reverse : {false, true}) {
                const auto result = value(calculus::integrate(
                    call(condition, reverse ? one : lower, reverse ? lower : one), context));
                CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
                CHECK(equal(result.expression(), expr(reverse ? "-3" : "3", context), context));
            }
        }
    }
    const auto outside = predicate(RelationOp::Greater, expr("x^2", context), one, context);
    const auto minus_two = expr("-2", context);
    // Outer segments short-circuit; interior roots expose the reached domain.
    for (bool reverse : {false, true}) {
        const auto a = reverse ? two : minus_two, b = reverse ? minus_two : two;
        const auto reached = value(relations::logical_or(outside, invalid, context));
        CHECK(fails(calculus::integrate(call(reached, a, b), context), ErrorCode::Domain));
        const auto uncertain = value(relations::logical_or(outside, unsupported, context));
        const auto input = call(uncertain, a, b);
        const auto result = value(calculus::integrate(input, context));
        CHECK(result.kind() == semantics::ResultKind::Unevaluated && same_structure(result.expression(), input));
    }
    for (const auto &condition : {
             held("piecewise(1,logical_and(relation(\"eq\",1,1),relation(\"eq\",1/(x-x),0)),2)"),
             held("piecewise(1,logical_or(relation(\"eq\",1,0),relation(\"eq\",1/(x-x),0)),2)"),
             held("piecewise(1,logical_implies(relation(\"eq\",1,1),relation(\"eq\",1/(x-x),0)),2)"),
             held("piecewise(1,logical_not(relation(\"eq\",1/(x-x),0)),2)"),
             held("piecewise(1,logical_and(relation(\"eq\",1/(x-x),0),relation(\"eq\",1,0)),2)")})
        CHECK(fails(calculus::integrate(call(condition, lower, one), context), ErrorCode::Domain));
    const auto split = value(relations::logical_or(below,
        predicate(RelationOp::Greater, x, one, context), context));
    const auto split_result = value(calculus::integrate(call(split, minus_two, two), context));
    CHECK(split_result.kind() == semantics::ResultKind::Value &&
        equal(split_result.expression(), expr("5", context), context));
    const auto algebraic = predicate(RelationOp::Greater, expr("x^2", context), two, context);
    const auto algebraic_guard = value(relations::logical_and(algebraic,
        value(relations::logical_or(algebraic, invalid, context)), context));
    const auto algebraic_result = value(calculus::integrate(call(algebraic_guard, zero, two), context));
    CHECK(algebraic_result.kind() == semantics::ResultKind::Value);
    const auto algebraic_cut = value(subtract(algebraic_result.expression(), two, context));
    CHECK(value(relations::truth(predicate(RelationOp::Greater, algebraic_cut, zero, context),
        context)).verdict() == Verdict::Proven);
    CHECK(value(relations::truth(predicate(RelationOp::Equal, value(power(algebraic_cut, two, context)),
        two, context), context)).verdict() == Verdict::Proven);
    const auto original_hole = predicate(RelationOp::Greater, expr("1/(1/x)", context), zero, context);
    const auto hole_guard = value(relations::logical_and(original_hole,
        value(relations::logical_or(original_hole, invalid, context)), context));
    const auto hole_result = value(calculus::integrate(call(hole_guard, lower, one), context));
    CHECK(hole_result.kind() == semantics::ResultKind::Value &&
        equal(hole_result.expression(), expr("3", context), context));
    const auto missing = value(piecewise({{one, value(relations::logical_and(no, invalid, context))}},
        std::nullopt, context));
    CHECK(fails(calculus::integrate(value(integral(missing, {x, lower, one}, context)), context), ErrorCode::Domain));
    const auto outer_facts = value(Assumptions::create({{x, Property::Positive}}, context));
    Context outer({}, {}, outer_facts);
    const auto above = predicate(RelationOp::Greater, x, zero, context);
    const auto outer_guard = value(relations::logical_or(above, invalid, context));
    const auto scoped = value(calculus::integrate(call(outer_guard, x, expr("x+1", context)), outer));
    CHECK(scoped.kind() == semantics::ResultKind::Value && equal(scoped.expression(), one, outer));
    Budget stopped;
    stopped.max_steps = 0;
    Context no_steps(stopped);
    CHECK(fails(calculus::integrate(call(split, lower, one), no_steps), ErrorCode::ResourceLimit));
    Budget shallow;
    shallow.max_depth = 1;
    Context no_depth(shallow);
    CHECK(fails(calculus::integrate(call(split, lower, one), no_depth), ErrorCode::ResourceLimit));
    return true;
}

bool derivative_contacts() {
    Context setup;
    const auto x = expr("x", setup), c = expr("c", setup), y = expr("y", setup);
    const auto facts = value(Assumptions::create({{x, Property::Real}, {c, Property::Real},
        {y, Property::Real}, {c, Property::Nonzero}, {expr("x*c", setup), Property::Positive}}, setup));
    Budget budget;
    budget.max_steps = 20'000'000;
    Context context(budget, {}, facts);
    const auto body = expr("y-piecewise((x-c)^2/x,relation(\"gt\",x,c),0)", context);
    const auto answer = value(calculus::evaluate_real(value(derivative(
        body, {x, x, BindingDomain::Real}, context)), context));
    CHECK(answer.kind() != semantics::ResultKind::Unevaluated);
    struct Sample { int parameter, point; const char *slope; };
    for (const auto &sample : {Sample{2, 3, "-5/9"}, Sample{2, 2, "0"}, Sample{2, 1, "0"},
            Sample{-2, -1, "3"}, Sample{-2, -2, "0"}, Sample{-2, -3, "0"}}) {
        Context numeric;
        const std::vector<Rule> values{value(rule(c, value(integer(sample.parameter, numeric)), numeric)),
            value(rule(x, value(integer(sample.point, numeric)), numeric))};
        for (const auto &condition : answer.conditions()) {
            const auto proof = value(semantics::query(
                value(semantics::substitute(condition, values, numeric)), numeric));
            CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        }
        const auto slope = value(semantics::simplify(value(substitute(answer.expression(), values, numeric)), numeric));
        CHECK(slope.kind() == semantics::ResultKind::Value);
        CHECK(equal(slope.expression(), expr(sample.slope, numeric), numeric));
    }
    Context higher(budget, {}, facts);
    const auto second_at_contact = value(derivative(
        answer.expression(), {x, c, BindingDomain::Real}, higher));
    CHECK(fails(calculus::differentiate(second_at_contact, higher), ErrorCode::Domain));

    Context real({}, {}, value(Assumptions::create({{x, Property::Real}}, setup)));
    const auto glued = expr("piecewise(-x,relation(\"gt\",x,0),abs(x))", real);
    const auto glued_request = value(derivative(glued, {x, x, BindingDomain::Real}, real));
    const auto glued_derivative = value(calculus::evaluate_real(glued_request, real));
    CHECK(glued_derivative.kind() != semantics::ResultKind::Unevaluated);
    for (const char *point : {"-1", "0", "1"}) {
        Context numeric;
        const auto replacement = value(rule(x, expr(point, numeric), numeric));
        for (const auto &condition : glued_derivative.conditions())
            CHECK(value(semantics::query(value(semantics::substitute(
                condition, replacement, numeric)), numeric)).verdict() == Verdict::Proven);
        const auto slope = value(semantics::simplify(value(substitute(
            glued_derivative.expression(), replacement, numeric)), numeric));
        CHECK(slope.kind() == semantics::ResultKind::Value);
        CHECK(equal(slope.expression(), expr("-1", numeric), numeric));
    }
    const auto zero = expr("0", real);
    for (const auto &source : {glued, glued_derivative.expression()}) {
        const auto point_derivative = value(calculus::evaluate_real(
            value(derivative(source, {x, zero, BindingDomain::Real}, real)), real));
        CHECK(point_derivative.kind() == semantics::ResultKind::Value);
        CHECK(equal(point_derivative.expression(),
            expr(same_structure(source, glued) ? "-1" : "0", real), real));
    }
    Context contact({}, {}, value(Assumptions::create({{x, Property::Zero}}, setup)));
    const auto contact_derivative = value(calculus::evaluate_real(glued_request, contact));
    CHECK(contact_derivative.kind() == semantics::ResultKind::Value);
    CHECK(equal(contact_derivative.expression(), expr("-1", contact), contact));

    const auto hole = expr("piecewise((x^2-1)/(x-1),relation(\"gt\",x,0),0)", real);
    const auto request = value(derivative(hole, {x, x, BindingDomain::Real}, real));
    const auto differentiated = value(calculus::evaluate_real(request, real));
    CHECK(differentiated.kind() == semantics::ResultKind::Conditional);
    for (const char *point : {"0", "1"}) {
        bool excluded = false;
        Context numeric;
        const auto replacement = value(rule(x, expr(point, numeric), numeric));
        for (const auto &condition : differentiated.conditions()) {
            const auto specialized = semantics::substitute(condition, replacement, numeric);
            if (!specialized) {
                CHECK(specialized.error().code == ErrorCode::Domain);
                excluded = true;
                break;
            }
            const auto proof = semantics::query(specialized.value(), numeric);
            CHECK(proof);
            if (proof.value().verdict() == Verdict::Disproven) { excluded = true; break; }
        }
        CHECK(excluded);
    }
    CHECK(fails(calculus::evaluate_real(value(derivative(
        hole, {x, expr("1", real), BindingDomain::Real}, real)), real), ErrorCode::Domain));
    return true;
}

bool real_evaluation_branches() {
    Context context;
    const auto t = expr("t", context), a = expr("a", context), z = expr("z", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto invalid = value(derivative(expr("ln(t)", context),
        {t, expr("-1", context), BindingDomain::Real}, context));
    const auto yes = predicate(RelationOp::Equal, one, one, context);
    const auto selected = value(piecewise({{one, yes}, {invalid, yes}}, invalid, context));
    const auto answer = value(calculus::evaluate_real(selected, context));
    CHECK(answer.kind() == semantics::ResultKind::Value && answer.conditions().empty());
    CHECK(equal(answer.expression(), one, context));

    const auto guard = predicate(RelationOp::Greater, z, zero, context);
    const auto conditional = value(derivative(expr("ln(t)", context),
        {t, a, BindingDomain::Real}, context));
    const auto request = value(piecewise({{conditional, guard}}, zero, context));
    const auto result = value(calculus::evaluate_real(request, context));
    CHECK(result.kind() == semantics::ResultKind::Conditional);
    for (const char *point : {"-1", "1"}) {
        const std::vector<Rule> replacement{value(rule(a, expr("-1", context), context)),
            value(rule(z, expr(point, context), context))};
        bool excluded = false;
        for (const auto &condition : result.conditions()) {
            const auto proof = value(semantics::query(
                value(semantics::substitute(condition, replacement, context)), context));
            if (proof.verdict() == Verdict::Disproven) excluded = true;
            else CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        }
        CHECK(excluded == (point[0] != '-'));
        if (!excluded) {
            const auto inactive = value(semantics::simplify(
                value(substitute(result.expression(), replacement, context)), context));
            CHECK(equal(inactive.expression(), zero, context));
        }
    }

    const auto positive = predicate(RelationOp::Greater, a, zero, context);
    const auto scoped = value(piecewise({{conditional, positive}}, zero, context));
    const auto scoped_result = value(calculus::evaluate_real(scoped, context));
    CHECK(scoped_result.kind() != semantics::ResultKind::Unevaluated);
    const std::vector<Rule> replacement{value(rule(a, expr("-1", context), context))};
    for (const auto &condition : scoped_result.conditions()) {
        const auto proof = value(semantics::query(
            value(semantics::substitute(condition, replacement, context)), context));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    CHECK(equal(value(semantics::simplify(value(substitute(
        scoped_result.expression(), replacement, context)), context)).expression(), zero, context));
    return true;
}

bool real_evaluation_first_match() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto guard = predicate(RelationOp::Greater, x, zero, context);
    const auto yes = predicate(RelationOp::Equal, one, one, context);
    const auto invalid = value(derivative(expr("ln(t)", context),
        {expr("t", context), expr("-1", context), BindingDomain::Real}, context));
    const auto ordered = value(piecewise({{zero, guard}, {one, yes}, {invalid, yes}}, invalid, context));
    const auto answer = value(calculus::evaluate_real(ordered, context));
    CHECK(answer.kind() != semantics::ResultKind::Unevaluated);
    const auto replacement = value(rule(x, expr("-1", context), context));
    for (const auto &condition : answer.conditions()) {
        const auto proof = value(semantics::query(
            value(semantics::substitute(condition, replacement, context)), context));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    CHECK(equal(value(semantics::simplify(value(substitute(
        answer.expression(), replacement, context)), context)).expression(), one, context));
    const auto retained = value(piecewise({{invalid, guard}}, one, context));
    const auto unresolved = value(calculus::evaluate_real(retained, context));
    CHECK(unresolved.kind() == semantics::ResultKind::Unevaluated);
    CHECK(same_structure(value(unresolved.expression().child(0)), invalid));
    return true;
}

} // namespace

int main() {
    return ordered_selection() && shapes_and_conditions() && finite_limits() && tails_and_uncertainty() &&
        resources() && calculus_and_dimensions() && logical_integrals() && derivative_contacts() &&
        real_evaluation_branches() && real_evaluation_first_match() ? 0 : 1;
}
