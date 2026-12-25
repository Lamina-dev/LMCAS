#include <lmcas/relations.hpp>
#include <lmcas/algebraic.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <string>
#include <thread>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::fails;
using test::take;

static Expression predicate(RelationOp operation, Expression left, Expression right, Context &context) {
    return take(relations::relation(operation, std::move(left), std::move(right), context));
}
static Verdict truth(const Expression &value, Context &context) {
    const auto result = take(relations::truth(value, context));
    if (!result.conditions().empty()) throw Failure{ErrorCode::InternalInvariant, "unreported truth condition"};
    return result.verdict();
}
static Verdict equal(const Expression &left, const Expression &right, Context &context) {
    return truth(predicate(RelationOp::Equal, left, right, context), context);
}
static Verdict member(const Expression &value, const Expression &set, Context &context) {
    return truth(take(relations::membership(value, set, context)), context);
}

static int numeric_relations() {
    struct Pair { const char *left; const char *right; int order; };
    const Pair cases[] = {
        {"1/3+1/6", "1/2", 0}, {"9007199254740992", "9007199254740993", -1},
        {"sqrt(2)", "sqrt(3)", -1}, {"1/(1+sqrt(2))", "sqrt(2)-1", 0},
        {"ln(2)-1/2", "(ln(2)+-1/2)+0*(1/(2^2))", 0},
        {"asin(1)", "acos(-1)/2", 0}, {"asin(-1)", "-acos(-1)/2", 0},
        {"acos(0)", "acos(-1)/2", 0}, {"atan(1)", "acos(-1)/4", 0},
        {"atan(-1)", "-acos(-1)/4", 0},
        {"sqrt(2)^4098", "2^2049", 0}, {"cos(0)", "1", 0}, {"-2", "-3", 1}
    };
    for (const auto &item : cases) {
        Context context;
        const auto a = expr(item.left, context), b = expr(item.right, context);
        const bool answers[] = {item.order == 0, item.order != 0, item.order < 0,
            item.order <= 0, item.order > 0, item.order >= 0};
        for (int i = 0; i != 6; ++i) {
            const auto op = static_cast<RelationOp>(i);
            const auto relation = predicate(op, a, b, context);
            CHECK(relation.kind() == ExpressionKind::Relation && relation.shape().value().kind == ShapeKind::Proposition);
            CHECK(relation.relation_op() == op && relation.child_count() == 2);
            CHECK(same_structure(take(relation.child(0)), a));
            CHECK(same_structure(take(relation.child(1)), b));
            CHECK(truth(relation, context) == (answers[i] ? Verdict::Proven : Verdict::Disproven));
        }
        CHECK(context.numeric_status() == 0);
    }
    Context context;
    const auto third = expr("1/3", context), imported = take(import_binary64(1.0 / 3.0, context));
    CHECK(imported.precision() == 15);
    CHECK(equal(imported, expr("6004799503160661/18014398509481984", context), context) == Verdict::Proven);
    CHECK(equal(imported, third, context) == Verdict::Disproven);
    CHECK(truth(predicate(RelationOp::Less, imported, third, context), context) == Verdict::Proven);
    CHECK(equal(take(import_binary64(0.1, context)), expr("1/10", context), context) == Verdict::Disproven);
    const auto tenth = take(approximate(expr("1/10", context), 15, context));
    CHECK(equal(tenth, expr("1/10", context), context) == Verdict::Proven);
    const auto zero = expr("0", context), negative_zero = take(import_binary64(-0.0, context));
    CHECK(equal(zero, negative_zero, context) == Verdict::Proven);
    const auto stored_complex = take(complex(imported, negative_zero, context));
    CHECK(equal(stored_complex, imported, context) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, stored_complex, third, context), context) == Verdict::Proven);
    const auto rounded = take(round_result(imported, 3, context));
    CHECK(equal(rounded, expr("333/1000", context), context) == Verdict::Proven);
    CHECK(equal(rounded, imported, context) == Verdict::Disproven);
    const auto positive = take(infinity(InfinitySign::Positive, context));
    const auto negative = take(infinity(InfinitySign::Negative, context));
    CHECK(equal(positive, positive, context) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, negative, positive, context), context) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Greater, positive, third, context), context) == Verdict::Proven);
    const auto imaginary = expr("complex(0,1)", context);
    CHECK(equal(imaginary, zero, context) == Verdict::Disproven);
    CHECK(fails(relations::relation(RelationOp::Less, imaginary, zero, context), ErrorCode::Domain));
    const auto x = expr("x", context);
    const auto root = take(algebra::algebraic_root(expr("x^2-2", context), x, 1, context));
    const auto same_root = take(algebra::algebraic_root(expr("(x^2-2)*(x-3)", context), x, 1, context));
    CHECK(root && same_root);
    CHECK(equal(*root, *same_root, context) == Verdict::Proven);
    CHECK(equal(*root, expr("sqrt(2)", context), context) == Verdict::Proven);
    const auto roots = take(collections::finite_set({*root}, context));
    CHECK(member(*same_root, roots, context) == Verdict::Proven);
    CHECK(member(expr("sqrt(2)", context), roots, context) == Verdict::Proven);
    CHECK(member(expr("-sqrt(2)", context), roots, context) == Verdict::Disproven);
    CHECK(take(sets::contains(roots, *same_root, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::subset(take(collections::finite_set({*same_root}, context)), roots, context)).verdict() == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, *root, expr("3/2", context), context), context) == Verdict::Proven);
    const auto shifted = take(algebra::algebraic_root(expr("(x+2)^4-9", context), x, 0, context));
    CHECK(shifted);
    const auto lower = take(collections::finite_set({*shifted}, context));
    CHECK(member(expr("-2-sqrt(3)", context), lower, context) == Verdict::Proven);
    CHECK(member(expr("-2+sqrt(3)", context), lower, context) == Verdict::Disproven);
    const auto principal = expr("lambert_w(-1/4)", context);
    const auto lower_branch = expr("lambert_w_minus_one(-1/4)", context);
    const auto regular = take(collections::finite_set({lower_branch, principal}, context));
    CHECK(member(expr("-1", context), regular, context) == Verdict::Disproven);
    CHECK(member(expr("lambert_w(-2/8)", context), regular, context) == Verdict::Proven);
    CHECK(equal(principal, lower_branch, context) == Verdict::Disproven);
    CHECK(truth(predicate(RelationOp::Less, lower_branch, expr("-1", context), context), context) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, expr("-1", context), principal, context), context) == Verdict::Proven);
    for (const auto function : {Function::LambertW, Function::LambertWMinusOne}) {
        const auto outside = take(apply(function, expr("-1/2", context), context));
        CHECK(take(semantics::query(outside, Property::Real, context)).verdict() == Verdict::Disproven);
        CHECK(equal(take(apply(function, expr("-exp(-1)", context), context)), expr("-1", context), context)
            == Verdict::Proven);
    }
    const auto nonreal = take(algebra::algebraic_root(expr("x^2+1", context), x, 1, context));
    CHECK(nonreal && equal(*nonreal, imaginary, context) == Verdict::Proven);
    return 0;
}

static int logarithmic_relations() {
    struct Pair { const char *left; const char *right; };
    const Pair cases[] = {
        {"1/4", "1/exp((-(-2*ln(2))))"},
        {"exp(3*ln(3/2))", "27/8"},
        {"exp(ln(9/4)/2)", "3/2"},
        {"exp(-3/2*ln(4/9))", "27/8"},
        {"exp(2*(-ln(2)))", "1/4"},
        {"exp((ln(4)*3)/2)", "8"},
        {"exp(2*ln(-2))", "4"},
        {"exp(ln(-4)/2)", "complex(0,2)"},
        {"exp(2*ln(complex(0,1)))", "-1"},
        {"ln(1/2)+ln(2)", "0"},
        {"ln(2/3)+ln(3/2)", "0"},
        {"ln(7/11)+ln(11/7)", "0"},
        {"ln(13/5)+ln(5/13)", "0"},
        {"log10(3/7)+log10(7/3)", "0"},
        {"ln(abs(3/2-1))+ln(2)", "0"},
        {"ln(2)", "-ln(abs(3/2-1))"}
    };
    Budget budget;
    budget.max_steps = 20000;
    budget.max_integer_bits = 4096;
    for (const auto &item : cases) {
        Context setup;
        const auto relation = predicate(RelationOp::Equal, expr(item.left, setup), expr(item.right, setup), setup);
        Context context(budget);
        CHECK(truth(relation, context) == Verdict::Proven);
        CHECK(context.numeric_status() == 0);
    }
    for (const auto op : {RelationOp::Less, RelationOp::Greater}) {
        Context setup;
        const auto offset = op == RelationOp::Less ? "-1/10^80" : "+1/10^80";
        const auto source = std::string("1/exp((-(-2*ln(2))))") + offset;
        const auto relation = predicate(op, expr(source.c_str(), setup), expr("1/4", setup), setup);
        Context context(budget);
        CHECK(truth(relation, context) == Verdict::Proven);
    }
    Context context(budget);
    CHECK(equal(expr("exp(ln(-4)/2)", context), expr("2", context), context) == Verdict::Disproven);
    CHECK(equal(expr("exp(2*ln(approximate(2,3)))", context),
        expr("4", context), context) == Verdict::Disproven);
    const auto x = expr("x", context);
    const auto source = expr("exp(2*ln(x))", context);
    const auto formal = take(semantics::formal_simplify(source, context));
    bool nonzero = false;
    for (const auto &condition : formal.conditions())
        nonzero = nonzero || (same_structure(condition.subject, x) &&
            condition.property == Property::Nonzero && condition.truth);
    CHECK(nonzero);
    const auto zero = take(Assumptions::create({{x, Property::Zero}}, context));
    Context at_zero({}, {}, zero);
    CHECK(take(semantics::query(source, Property::Defined, at_zero)).verdict() == Verdict::Disproven);
    Context setup;
    const auto relation = predicate(RelationOp::Equal, expr("1/4", setup),
        expr("1/exp((-(-2*ln(2))))", setup), setup);
    Context limited(test::step_budget(0));
    CHECK(fails(relations::truth(relation, limited), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(relations::truth(relation, cancelled), ErrorCode::Cancelled));
    return 0;
}

static int symbolic_relations() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context);
    CHECK(equal(x, x, context) == Verdict::Proven);
    CHECK(equal(x, y, context) == Verdict::Undetermined);
    CHECK(equal(x, zero, context) == Verdict::Undetermined);
    CHECK(truth(predicate(RelationOp::NotEqual, x, zero, context), context) == Verdict::Undetermined);
    const auto ordered = predicate(RelationOp::LessEqual, x, x, context);
    CHECK(truth(ordered, context) == Verdict::Undetermined);
    CHECK(take(semantics::query(ordered, Property::Defined, context)).verdict() == Verdict::Undetermined);
    CHECK(equal(expr("x+y", context), expr("y+x", context), context) == Verdict::Proven);
    CHECK(equal(expr("(x+1)^2", context), expr("x^2+2*x+1", context), context) == Verdict::Proven);
    CHECK(equal(expr("x+1", context), x, context) == Verdict::Disproven);
    const auto real_facts = take(Assumptions::create({{x, Property::Real}}, context));
    Context real({}, {}, real_facts);
    CHECK(truth(ordered, real) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, x, x, real), real) == Verdict::Disproven);
    const auto positive_facts = take(Assumptions::create({{x, Property::Positive}}, context));
    Context positive({}, {}, positive_facts);
    CHECK(truth(predicate(RelationOp::Greater, x, zero, positive), positive) == Verdict::Proven);
    CHECK(equal(x, zero, positive) == Verdict::Disproven);
    const auto nonnegative_facts = take(Assumptions::create({{x, Property::Nonnegative}}, context));
    Context nonnegative({}, {}, nonnegative_facts);
    CHECK(truth(predicate(RelationOp::GreaterEqual, x, zero, nonnegative), nonnegative) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, x, zero, nonnegative), nonnegative) == Verdict::Disproven);
    CHECK(truth(predicate(RelationOp::Greater, x, zero, nonnegative), nonnegative) == Verdict::Undetermined);
    const auto reciprocal = expr("1/x", context);
    const auto reflexive = predicate(RelationOp::Equal, reciprocal, reciprocal, context);
    CHECK(truth(reflexive, context) == Verdict::Undetermined);
    const auto nonzero_facts = take(Assumptions::create({{x, Property::Nonzero}}, context));
    Context nonzero({}, {}, nonzero_facts);
    CHECK(truth(reflexive, nonzero) == Verdict::Proven);
    const auto zero_facts = take(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context at_zero({}, {}, zero_facts);
    CHECK(fails(relations::truth(reflexive, at_zero), ErrorCode::Domain));
    CHECK(take(semantics::query(reflexive, Property::Defined, at_zero)).verdict() == Verdict::Disproven);
    CHECK(fails(relations::relation(RelationOp::Equal, reciprocal, reciprocal, at_zero), ErrorCode::Domain));
    const auto rounded_x = take(approximate(x, 3, context));
    CHECK(equal(take(add(rounded_x, expr("1", context), context)), rounded_x, context) == Verdict::Undetermined);
    return 0;
}

static int assumed_relations() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const auto t = expr("t", context), wave = expr("sin(t)", context), zero = expr("0", context);
    const auto facts = take(Assumptions::create({
        {x, Property::Real}, {y, Property::Real}, {z, Property::Real}, {t, Property::Real},
        {predicate(RelationOp::LessEqual, x, wave, context), Property::Truth},
        {predicate(RelationOp::LessEqual, wave, y, context), Property::Truth},
        {predicate(RelationOp::LessEqual, y, z, context), Property::Truth}}, context));
    Context weak({}, {}, facts);
    CHECK(truth(predicate(RelationOp::LessEqual, x, z, weak), weak) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::GreaterEqual, z, x, weak), weak) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, z, x, weak), weak) == Verdict::Disproven);
    CHECK(truth(predicate(RelationOp::Less, x, z, weak), weak) == Verdict::Undetermined);
    CHECK(truth(predicate(RelationOp::LessEqual, x, zero, weak), weak) == Verdict::Undetermined);
    const auto strict_facts = take(facts->with_facts({
        {predicate(RelationOp::Less, x, y, context), Property::Truth}}, context));
    Context strict({}, {}, strict_facts);
    CHECK(truth(predicate(RelationOp::Less, x, z, strict), strict) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::LessEqual, z, x, strict), strict) == Verdict::Disproven);
    CHECK(truth(predicate(RelationOp::Less, x, z, weak), weak) == Verdict::Undetermined);
    CHECK(fails(strict_facts->with_facts({
        {predicate(RelationOp::LessEqual, z, x, context), Property::Truth}}, context),
        ErrorCode::ConflictingRules));
    const auto nonnegative_facts = take(Assumptions::create({
        {t, Property::Real}, {x, Property::Real},
        {predicate(RelationOp::GreaterEqual, x, expr("cos(t)^2", context), context), Property::Truth}},
        context));
    Context nonnegative({}, {}, nonnegative_facts);
    CHECK(truth(predicate(RelationOp::GreaterEqual, x, zero, nonnegative), nonnegative) == Verdict::Proven);
    CHECK(truth(predicate(RelationOp::Less, x, zero, nonnegative), nonnegative) == Verdict::Disproven);
    CHECK(truth(predicate(RelationOp::Greater, x, zero, nonnegative), nonnegative) == Verdict::Undetermined);
    return 0;
}

static int logical_relations() {
    Context context;
    const auto zero = expr("0", context), x = expr("x", context);
    const auto yes = predicate(RelationOp::Equal, zero, zero, context);
    const auto no = predicate(RelationOp::NotEqual, zero, zero, context);
    const auto unknown = predicate(RelationOp::Equal, x, zero, context);
    const Expression values[] = {yes, no, unknown};
    const Verdict and_table[3][3] = {
        {Verdict::Proven, Verdict::Disproven, Verdict::Undetermined},
        {Verdict::Disproven, Verdict::Disproven, Verdict::Disproven},
        {Verdict::Undetermined, Verdict::Disproven, Verdict::Undetermined}};
    const Verdict or_table[3][3] = {
        {Verdict::Proven, Verdict::Proven, Verdict::Proven},
        {Verdict::Proven, Verdict::Disproven, Verdict::Undetermined},
        {Verdict::Proven, Verdict::Undetermined, Verdict::Undetermined}};
    const Verdict implies_table[3][3] = {
        {Verdict::Proven, Verdict::Disproven, Verdict::Undetermined},
        {Verdict::Proven, Verdict::Proven, Verdict::Proven},
        {Verdict::Proven, Verdict::Undetermined, Verdict::Undetermined}};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        CHECK(truth(take(relations::logical_and(values[i], values[j], context)), context) == and_table[i][j]);
        CHECK(truth(take(relations::logical_or(values[i], values[j], context)), context) == or_table[i][j]);
        CHECK(truth(take(relations::logical_implies(values[i], values[j], context)), context) == implies_table[i][j]);
    }
    CHECK(truth(take(relations::logical_not(yes, context)), context) == Verdict::Disproven);
    CHECK(truth(take(relations::logical_not(no, context)), context) == Verdict::Proven);
    CHECK(truth(take(relations::logical_not(unknown, context)), context) == Verdict::Undetermined);
    const auto pole = predicate(RelationOp::Equal, expr("1/x", context), zero, context);
    const auto zero_facts = take(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context at_zero({}, {}, zero_facts);
    const auto false_and = take(relations::logical_and(no, pole, context));
    const auto true_or = take(relations::logical_or(yes, pole, context));
    const auto false_implies = take(relations::logical_implies(no, pole, context));
    for (const auto &value : {false_and, true_or, false_implies}) {
        CHECK(take(semantics::query(value, Property::Defined, at_zero)).verdict() == Verdict::Proven);
        CHECK(truth(value, at_zero) == (value.kind() == ExpressionKind::LogicalAnd ? Verdict::Disproven : Verdict::Proven));
        CHECK(take(semantics::simplify(value, at_zero)).kind() == semantics::ResultKind::Value);
    }
    CHECK(relations::logical_and(no, pole, at_zero));
    CHECK(relations::logical_or(yes, pole, at_zero));
    CHECK(relations::logical_implies(no, pole, at_zero));
    for (const auto &value : {take(relations::logical_and(yes, pole, context)),
             take(relations::logical_or(no, pole, context)), take(relations::logical_implies(yes, pole, context)),
             take(relations::logical_and(unknown, pole, context)), take(relations::logical_and(pole, no, context))}) {
        CHECK(fails(relations::truth(value, at_zero), ErrorCode::Domain));
        CHECK(take(semantics::query(value, Property::Defined, at_zero)).verdict() == Verdict::Disproven);
    }
    CHECK(truth(take(relations::logical_and(pole, no, context)), context) == Verdict::Undetermined);
    CHECK(truth(take(relations::logical_or(pole, yes, context)), context) == Verdict::Undetermined);
    return 0;
}

static int containers_and_membership() {
    Context context;
    const auto zero = expr("0", context), one = expr("1", context), x = expr("x", context), y = expr("y", context);
    const auto half = expr("1/2", context), stored_half = take(import_binary64(0.5, context));
    const auto a = take(matrix(1, 2, {stored_half, x}, context));
    CHECK(equal(a, take(matrix(1, 2, {half, x}, context)), context) == Verdict::Proven);
    CHECK(equal(a, take(matrix(1, 2, {half, zero}, context)), context) == Verdict::Undetermined);
    CHECK(equal(a, take(matrix(1, 2, {one, zero}, context)), context) == Verdict::Disproven);
    CHECK(equal(a, take(matrix(2, 1, {half, x}, context)), context) == Verdict::Disproven);
    CHECK(equal(take(vector({half}, context)), take(vector({half, x}, context)), context) == Verdict::Disproven);
    const auto v = take(vector({one, expr("2", context)}, context));
    const auto w = take(vector({expr("3", context), expr("4", context)}, context));
    CHECK(equal(take(add(v, w, context)), take(vector({expr("4", context), expr("6", context)}, context)), context) == Verdict::Proven);
    CHECK(equal(take(multiply(expr("2", context), v, context)), take(vector({expr("2", context), expr("4", context)}, context)), context) == Verdict::Proven);
    const auto m = take(matrix(2, 2, {one, expr("2", context), expr("3", context), expr("4", context)}, context));
    CHECK(equal(take(add(m, m, context)), take(matrix(2, 2, {expr("2", context), expr("4", context), expr("6", context), expr("8", context)}, context)), context) == Verdict::Proven);
    CHECK(equal(take(multiply(half, m, context)), take(matrix(2, 2, {half, one, expr("3/2", context), expr("2", context)}, context)), context) == Verdict::Proven);
    CHECK(equal(take(multiply(m, m, context)), take(matrix(2, 2, {expr("7", context), expr("10", context), expr("15", context), expr("22", context)}, context)), context) == Verdict::Proven);
    CHECK(equal(take(multiply(m, v, context)), take(vector({expr("5", context), expr("11", context)}, context)), context) == Verdict::Proven);
    const auto singleton = take(vector({one}, context));
    CHECK(equal(take(add(singleton, singleton, context)), take(vector({expr("2", context)}, context)), context) == Verdict::Proven);
    const auto yes = predicate(RelationOp::Equal, zero, zero, context);
    const auto no = predicate(RelationOp::NotEqual, zero, zero, context);
    CHECK(equal(take(vector({yes, half}, context)), take(vector({no, stored_half}, context)), context) == Verdict::Disproven);
    const auto finite = take(collections::finite_set({half, x}, context));
    const auto same_values = take(collections::finite_set({x, stored_half, half}, context));
    CHECK(equal(finite, same_values, context) == Verdict::Proven);
    CHECK(equal(take(collections::finite_set({x}, context)), take(collections::finite_set({y}, context)), context) == Verdict::Undetermined);
    CHECK(member(half, finite, context) == Verdict::Proven);
    CHECK(!take(collections::contains(finite, stored_half, context)));
    CHECK(member(stored_half, finite, context) == Verdict::Proven);
    CHECK(member(y, finite, context) == Verdict::Undetermined);
    CHECK(take(sets::contains(finite, y, context)).verdict() == Verdict::Undetermined);
    CHECK(take(sets::subset(take(collections::finite_set({y}, context)), finite, context)).verdict() == Verdict::Undetermined);
    CHECK(member(yes, take(collections::finite_set({yes}, context)), context) == Verdict::Proven);
    const auto empty = take(collections::finite_set({}, context));
    const auto backwards = take(sets::interval(one, zero, true, true, context));
    const auto open_point = take(sets::interval(zero, zero, false, true, context));
    CHECK(equal(backwards, open_point, context) == Verdict::Proven);
    CHECK(equal(empty, backwards, context) == Verdict::Proven);
    CHECK(equal(take(collections::finite_set({half}, context)), take(sets::interval(half, half, true, true, context)), context) == Verdict::Proven);
    const auto interval = take(sets::interval(zero, one, true, false, context));
    const auto real_facts = take(Assumptions::create({{y, Property::Real}}, context));
    Context real({}, {}, real_facts);
    const auto symbolic_interval = take(sets::interval(y, zero, true, true, real));
    CHECK(member(one, symbolic_interval, real) == Verdict::Disproven);
    const auto same_bounds = take(sets::interval(y, take(import_binary64(0.0, real)), true, true, real));
    CHECK(equal(symbolic_interval, same_bounds, real) == Verdict::Proven);
    CHECK(equal(finite, interval, context) == Verdict::Disproven);
    CHECK(member(zero, interval, context) == Verdict::Proven);
    CHECK(member(one, interval, context) == Verdict::Disproven);
    CHECK(member(x, interval, context) == Verdict::Undetermined);
    const auto union_set = take(sets::interval_union({open_point, interval}, context));
    CHECK(equal(union_set, interval, context) == Verdict::Proven);
    const auto integers = take(sets::number_domain(NumberDomain::Integers, context));
    const auto rationals = take(sets::number_domain(NumberDomain::Rationals, context));
    const auto reals = take(sets::number_domain(NumberDomain::Reals, context));
    const auto complexes = take(sets::number_domain(NumberDomain::Complexes, context));
    CHECK(member(one, integers, context) == Verdict::Proven);
    CHECK(member(half, integers, context) == Verdict::Disproven);
    CHECK(member(stored_half, rationals, context) == Verdict::Proven);
    CHECK(member(x, complexes, context) == Verdict::Proven);
    CHECK(member(x, reals, context) == Verdict::Undetermined);
    CHECK(member(expr("complex(0,1)", context), reals, context) == Verdict::Disproven);
    CHECK(equal(reals, complexes, context) == Verdict::Disproven);
    const auto zeros = take(set_builder(x, reals,
        predicate(RelationOp::Equal, expr("sin(x)", context), zero, context), context));
    CHECK(member(zero, zeros, context) == Verdict::Proven);
    CHECK(member(expr("acos(-1)/2", context), zeros, context) == Verdict::Disproven);
    CHECK(member(expr("complex(0,1)", context), zeros, context) == Verdict::Disproven);
    const auto line = take(sets::interval(take(infinity(InfinitySign::Negative, context)),
        take(infinity(InfinitySign::Positive, context)), false, false, context));
    CHECK(equal(line, reals, context) == Verdict::Proven);
    CHECK(member(take(infinity(InfinitySign::Positive, context)), line, context) == Verdict::Disproven);
    const auto reciprocal = expr("1/x", context);
    const auto keys = take(collections::finite_set({reciprocal}, context));
    const auto structural = take(relations::membership(reciprocal, keys, context));
    const auto expressions = take(sets::number_domain(NumberDomain::Expressions, context));
    const auto universal = take(relations::membership(reciprocal, expressions, context));
    const auto nonmember = take(relations::membership(take(vector({reciprocal}, context)), reals, context));
    const auto zero_facts = take(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context at_zero({}, {}, zero_facts);
    CHECK(truth(structural, at_zero) == Verdict::Proven);
    CHECK(take(semantics::query(structural, Property::Defined, at_zero)).verdict() == Verdict::Proven);
    CHECK(truth(take(relations::membership(reciprocal, keys, at_zero)), at_zero) == Verdict::Proven);
    CHECK(fails(relations::truth(predicate(RelationOp::Equal, keys, keys, context), at_zero), ErrorCode::Domain));
    CHECK(truth(universal, at_zero) == Verdict::Proven);
    CHECK(truth(nonmember, at_zero) == Verdict::Disproven);
    return 0;
}

static int graph_and_failures() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context), one = expr("1", context);
    std::vector<Expression> predicates;
    for (int i = 0; i != 6; ++i) predicates.push_back(predicate(static_cast<RelationOp>(i), x, y, context));
    predicates.push_back(take(relations::logical_and(predicates[0], predicates[1], context)));
    predicates.push_back(take(relations::logical_or(predicates[2], predicates[3], context)));
    predicates.push_back(take(relations::logical_not(predicates[4], context)));
    predicates.push_back(take(relations::logical_implies(predicates[0], predicates[1], context)));
    predicates.push_back(take(relations::membership(x, take(collections::finite_set({x, y}, context)), context)));
    for (const auto &value : predicates) {
        const auto restored = take(decode(take(encode(value, context)), context));
        CHECK(same_structure(value, restored));
        CHECK(structural_hash(value) == structural_hash(restored));
        CHECK(same_structure(value, take(parse(take(display(value, context)), context))));
        const auto replaced = take(substitute(value, take(rule(x, zero, context)), context));
        CHECK(replaced.kind() == value.kind() && replaced.relation_op() == value.relation_op());
    }
    const auto approximate_key = expr("membership(1/2,finite_set(approximate(0.5,15)))", context);
    const auto restored_key = take(decode(take(encode(approximate_key, context)), context));
    CHECK(same_structure(approximate_key, restored_key));
    CHECK(truth(restored_key, context) == Verdict::Proven);
    for (int i = 0; i != 6; ++i) for (int j = i + 1; j != 6; ++j) {
        CHECK(!same_structure(predicates[i], predicates[j]));
    }
    CHECK(!same_structure(predicates[0], predicate(RelationOp::Equal, y, x, context)));
    const auto bound = take(integral(take(add(x, y, context)), {x, zero, one}, context));
    const auto comparison = predicate(RelationOp::Equal, bound, y, context);
    const auto replaced = take(substitute(comparison, take(rule(y, x, context)), context));
    const auto binding = take(replaced.child(0)).binding_scope();
    CHECK(binding && binding->variable != "x");
    const auto free = take(free_variables(replaced, context));
    CHECK(free.size() == 1 && same_structure(free.front(), x));
    const auto yes = predicate(RelationOp::Equal, zero, zero, context);
    CHECK(fails(relations::truth(one, context), ErrorCode::InvalidArgument));
    CHECK(fails(relations::logical_and(yes, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(relations::logical_not(one, context), ErrorCode::InvalidArgument));
    CHECK(fails(relations::membership(one, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(relations::relation(static_cast<RelationOp>(99), one, one, context), ErrorCode::InvalidArgument));
    CHECK(fails(relations::relation(RelationOp::Equal, one, take(vector({one}, context)), context), ErrorCode::InvalidArgument));
    CHECK(fails(relations::relation(RelationOp::Less, take(vector({one}, context)), take(vector({one}, context)), context), ErrorCode::InvalidArgument));
    CHECK(fails(add(yes, one, context), ErrorCode::InvalidArgument));
    const auto f = take(symbolic_function("f", 1, context));
    CHECK(apply(f, {yes}, context));
    const auto predicate_rule = take(rule(predicates[0], predicates[1], context));
    CHECK(same_structure(take(substitute(predicates[0], predicate_rule, context)), predicates[1]));
    const auto captured = take(match_expr(predicates[0], x, {x}, context));
    CHECK(captured && captured->size() == 1 && same_structure(captured->front().value, predicates[0]));
    const auto wrapped = take(apply(f, {predicates[0]}, context));
    const auto unwrap = take(rule(take(apply(f, {x}, context)), x, context));
    CHECK(same_structure(take(rewrite(wrapped, unwrap, {x}, context)), predicates[0]));
    const auto propositions = take(vector({yes}, context));
    CHECK(fails(add(propositions, propositions, context), ErrorCode::InvalidArgument));
    CHECK(fails(apply(Function::Sin, yes, context), ErrorCode::InvalidArgument));
    CHECK(fails(semantics::query(yes, Property::Real, context), ErrorCode::InvalidArgument));
    auto moved = yes;
    const auto saved = std::move(moved);
    CHECK(fails(relations::truth(moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(relations::logical_and(saved, moved, context), ErrorCode::InvalidArgument));
    for (int mode = 0; mode != 3; ++mode) {
        Budget budget;
        if (mode == 0) budget.max_steps = 0;
        if (mode == 1) budget.max_output_nodes = 2;
        if (mode == 2) budget.max_depth = 1;
        Context limited(budget);
        CHECK(fails(relations::truth(yes, limited), ErrorCode::ResourceLimit));
        Context construction(budget);
        CHECK(fails(relations::relation(RelationOp::Equal, zero, zero, construction), ErrorCode::ResourceLimit));
    }
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(relations::truth(yes, cancelled), ErrorCode::Cancelled));
    CHECK(fails(relations::logical_not(yes, cancelled), ErrorCode::Cancelled));
    const auto empty = take(collections::finite_set({}, context));
    bool wrong_thread = false;
    std::thread worker([&] {
        wrong_thread = fails(relations::truth(yes, context), ErrorCode::WrongThread) &&
            fails(relations::membership(zero, empty, context), ErrorCode::WrongThread);
    });
    worker.join();
    CHECK(wrong_thread);
    const auto retained = [] {
        Context temporary;
        const auto a = expr("2", temporary), b = expr("3", temporary);
        return predicate(RelationOp::Less, a, b, temporary);
    }();
    Context independent;
    CHECK(truth(retained, independent) == Verdict::Proven);
    CHECK(take(retained.child(0)).number_properties()->integer);
    return 0;
}

int unit_test_relations(int, char **) {
    try {
        return numeric_relations() || logarithmic_relations() || symbolic_relations() || assumed_relations() ||
            logical_relations() || containers_and_membership() || graph_and_failures();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
