#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdlib>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
const char *current_test = "";
template<class T> T take_at(Outcome<T> result, const char *function, int line) {
    if (!result) {
        std::fprintf(stderr, "%s:%d (%s/%s): %s\n", __FILE__, line, current_test, function, result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}
#define take(result) take_at((result), __func__, __LINE__)
Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto proof = take(semantics::equivalent(left, right, context));
    if (proof.verdict() != Verdict::Proven)
        std::fprintf(stderr, "%s != %s\n", take(display(left, context)).c_str(), take(display(right, context)).c_str());
    return proof.verdict() == Verdict::Proven;
}
void primitives(const Expression &value, std::vector<Expression> &result) {
    if (value.kind() == ExpressionKind::Primitive) { result.push_back(value); return; }
    for (std::size_t i = 0; i < value.child_count(); ++i) primitives(take(value.child(i)), result);
}
bool exponent(const Expression &value, const Expression &expected, Context &context) {
    if (value.kind() == ExpressionKind::Power) {
        const auto power = take(value.child(1));
        if (power.kind() == ExpressionKind::Number && power.precision() == expected.precision() &&
            take(numeric_equal(power, expected, context))) return true;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (exponent(take(value.child(i)), expected, context)) return true;
    return false;
}
Expression at(const Expression &value, const Expression &variable, const Expression &point, Context &context) {
    return take(semantics::simplify(take(substitute(value, take(rule(variable, point, context)), context)), context)).expression();
}
bool identity(const semantics::Result &result, const Expression &source, const Expression &variable, Context &context) {
    const auto facts = take(Assumptions::create(result.conditions(), context));
    Context local({}, {}, facts);
    const auto derivative = take(calculus::differentiate(result.expression(), variable, local));
    CHECK(derivative.kind() != ResultKind::Unevaluated);
    CHECK(equal(derivative.expression(), source, local));
    return true;
}

bool partial_sums() {
    Context base;
    const auto x = expr("x", base);
    const auto facts = take(Assumptions::create({{x, Property::Real}}, base));
    Context context({}, {}, facts);
    for (const auto *source : {"x+sin(x^3)", "3*(x+sin(x^3))", "x-sin(x^3)"}) {
        const auto input = expr(source, context);
        const auto result = take(calculus::antiderivative(input, x, context));
        CHECK(result.kind() == ResultKind::Unevaluated);
        std::vector<Expression> leaves;
        primitives(result.expression(), leaves);
        CHECK(leaves.size() == 1);
        const auto solved = take(substitute(result.expression(), take(rule(leaves[0], expr("0", context), context)), context));
        CHECK(equal(solved, expr(source[0] == '3' ? "3*x^2/2" : "x^2/2", context), context));
        CHECK(identity(result, input, x, context));
        CHECK(same_structure(take(decode(take(encode(result.expression(), context)), context)), result.expression()));
    }
    const auto unknown = expr("sin(x^3)", context);
    const auto held = take(calculus::antiderivative(unknown, x, context));
    CHECK(same_structure(take(held.expression().child(0)), unknown));
    const auto cancelled = take(calculus::antiderivative(take(subtract(unknown, unknown, context)), x, context));
    CHECK(cancelled.kind() == ResultKind::Value && take(numeric_equal(cancelled.expression(), expr("0", context), context)));
    const auto nested = take(primitive(expr("x^2", context), {x, x, BindingDomain::Real}, context));
    CHECK(identity(take(calculus::antiderivative(nested, x, context)), nested, x, context));
    return true;
}

bool rational_combinations() {
    Context base;
    const auto x = expr("x", base);
    Context context({}, {}, take(Assumptions::create({{x, Property::Real}}, base)));
    for (const auto *source : {
        "2*((x^5+x^2+1)/(x^4+x+1)+sin(x^3))",
        "-((x^5+x^2+1)/(x^4+x+1)+sin(x^3))/3"}) {
        const auto input = expr(source, context);
        const auto result = take(calculus::antiderivative(input, x, context));
        CHECK(result.kind() == ResultKind::Unevaluated);
        std::vector<Expression> leaves;
        primitives(result.expression(), leaves);
        CHECK(leaves.size() == 1);
        Context local({}, {}, take(Assumptions::create(result.conditions(), context)));
        CHECK(result.expression().kind() == ExpressionKind::Add);
        const auto solved = take(result.expression().child(0));
        const auto rational = take(calculus::antiderivative(expr("(x^5+x^2+1)/(x^4+x+1)", context), x, context));
        CHECK(rational.kind() != ResultKind::Unevaluated);
        if (source[0] == '2') {
            CHECK(solved.kind() == ExpressionKind::Multiply);
            CHECK(equal(take(solved.child(0)), expr("2", local), local));
            CHECK(same_structure(take(solved.child(1)), rational.expression()));
        } else {
            CHECK(solved.kind() == ExpressionKind::Divide);
            CHECK(equal(take(solved.child(1)), expr("3", local), local));
            const auto negative = take(solved.child(0));
            CHECK(negative.kind() == ExpressionKind::Negate);
            CHECK(same_structure(take(negative.child(0)), rational.expression()));
        }
        const auto binding = leaves[0].binding_scope();
        CHECK(binding && binding->domain == BindingDomain::Real);
        const auto coordinate = take(symbol(binding->variable, local));
        const auto remainder = at(take(leaves[0].child(0)), coordinate, x, local);
        const auto expected = expr(source[0] == '2' ? "2*sin(x^3)" : "-sin(x^3)/3", local);
        CHECK(equal(remainder, expected, local));
        const auto derivative = expr(source[0] == '2' ?
            "2*(x^5+x^2+1)/(x^4+x+1)" : "-(x^5+x^2+1)/(3*(x^4+x+1))", local);
        CHECK(equal(take(add(derivative, remainder, local)), input, local));
    }
    const auto rational = expr("(x^5+x^2+1)/(x^4+x+1)", context);
    const auto left = take(add(rational, x, context));
    const auto right = take(add(rational, expr("sin(x^3)", context), context));
    const auto source = take(subtract(left, right, context));
    const auto result = take(calculus::antiderivative(source, x, context));
    std::vector<Expression> leaves;
    primitives(result.expression(), leaves);
    CHECK(leaves.size() == 1);
    CHECK(equal(take(leaves[0].child(0)), expr("-sin(x^3)", context), context));
    CHECK(equal(at(result.expression(), leaves[0], expr("0", context), context), expr("x^2/2", context), context));
    return true;
}

bool substitution_bindings() {
    Context base;
    const auto r = expr("r", base), u = expr("u", base), point = expr("p", base);
    const auto parameter = expr("_primitive_t_local", base);
    const auto facts = take(Assumptions::create({{r, Property::Zero}, {u, Property::Zero},
        {point, Property::Positive}, {parameter, Property::Positive}}, base));
    Context context({}, {}, facts);
    const auto input = expr("primitive(\"real\",r,p,sin(sqrt(r+_primitive_t_local)))", context);
    const auto result = take(calculus::evaluate_real(input, context));
    CHECK(result.kind() != ResultKind::Unevaluated);
    const auto free = take(free_variables(result.expression(), context));
    CHECK(free.size() == 2);
    for (const auto &value : free)
        CHECK(same_structure(value, point) || same_structure(value, parameter));
    Context local({}, {}, take(Assumptions::create(result.conditions(), context)));
    const auto slope = take(calculus::differentiate(result.expression(), point, local));
    CHECK(slope.kind() != ResultKind::Unevaluated);
    const auto expected = expr("sin(sqrt(p+_primitive_t_local))", local);
    CHECK(equal(slope.expression(), expected, local));
    const auto nested = expr(
        "derivative(\"real\",u,p,primitive(\"real\",r,u,sin(sqrt(r+_primitive_t_local))))", context);
    const auto differentiated = take(calculus::evaluate_real(nested, context));
    CHECK(differentiated.kind() != ResultKind::Unevaluated);
    CHECK(equal(differentiated.expression(), expected, context));
    CHECK(take(semantics::query(r, Property::Zero, context)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(u, Property::Zero, context)).verdict() == Verdict::Proven);
    return true;
}

bool source_domains() {
    Context base;
    const auto x = expr("x", base);
    Context context({}, {}, take(Assumptions::create({{x, Property::Real}}, base)));
    const auto input = expr("(x^2-1)/(x-1)+sin(x^3)", context);
    const auto result = take(calculus::antiderivative(input, x, context));
    CHECK(result.kind() == ResultKind::Unevaluated);
    bool hole = false;
    for (const auto &condition : result.conditions()) {
        const auto replacement = take(rule(x, expr("1", context), context));
        const auto at_hole = take(semantics::substitute(condition, replacement, context));
        if (take(semantics::query(at_hole, context)).verdict() == Verdict::Disproven) hole = true;
    }
    CHECK(hole);
    CHECK(identity(result, input, x, context));
    const auto unknown = expr("exp(x)/(exp(x)+x)", context);
    const auto retained = take(calculus::antiderivative(unknown, x, context));
    CHECK(retained.kind() == ResultKind::Unevaluated);
    CHECK(retained.expression().kind() == ExpressionKind::Primitive);
    CHECK(same_structure(take(retained.expression().child(0)), unknown));
    CHECK(retained.conditions().empty());
    return true;
}

bool recursive_rewrites() {
    for (const auto *source : {"exp(x)/(exp(x)+x)", "exp(x)*(1/(exp(x)+x))"}) {
        Budget budget;
        budget.max_steps = 10'000'000;
        Context context(budget);
        const auto x = expr("x", context), input = expr(source, context);
        const auto result = take(calculus::antiderivative(input, x, context));
        CHECK(result.kind() == ResultKind::Unevaluated);
        std::vector<Expression> leaves;
        primitives(result.expression(), leaves);
        CHECK(leaves.size() == 1);
        CHECK(same_structure(take(leaves[0].child(0)), input));
    }
    return true;
}

bool approximate_payloads() {
    Context base;
    const auto x = expr("x", base);
    const auto facts = take(Assumptions::create({{x, Property::Real}}, base));
    Context context({}, {}, facts);
    const auto coefficient = take(import_binary64(0.1, context));
    const auto raw = take(import_binary64(0.30000000000000004, context));
    const auto unsolved = take(apply(Function::Sin, take(multiply(raw, expr("x^3", context), context)), context));
    const auto input = take(add(take(multiply(coefficient, x, context)), unsolved, context));
    const auto result = take(calculus::antiderivative(input, x, context));
    std::vector<Expression> leaves;
    primitives(result.expression(), leaves);
    CHECK(leaves.size() == 1 && same_structure(take(leaves[0].child(0)), unsolved));
    const auto solved = take(substitute(result.expression(), take(rule(leaves[0], expr("0", context), context)), context));
    CHECK(solved.precision() == 15);
    const auto two = expr("2", context);
    CHECK(take(numeric_equal(at(solved, x, two, context), take(multiply(coefficient, two, context)), context)));
    CHECK(same_structure(take(decode(take(encode(result.expression(), context)), context)), result.expression()));
    const auto zero_payload = take(import_binary64(0.0, context));
    const auto zero_source = take(add(zero_payload, unsolved, context));
    const auto zero_result = take(calculus::antiderivative(zero_source, x, context));
    leaves.clear();
    primitives(zero_result.expression(), leaves);
    CHECK(zero_result.kind() == ResultKind::Unevaluated && zero_result.expression().precision() == 15);
    CHECK(leaves.size() == 1 && same_structure(take(leaves[0].child(0)), unsolved));
    const auto raw_input = take(multiply(coefficient, unsolved, context));
    const auto held = take(calculus::antiderivative(raw_input, x, context));
    CHECK(held.kind() == ResultKind::Unevaluated && held.expression().kind() == ExpressionKind::Primitive);
    CHECK(same_structure(take(held.expression().child(0)), raw_input));
    for (const auto n : {0.5, 1.0000000000000002, 0.3333333333333333}) {
        const auto degree = take(import_binary64(n, context));
        const auto source = take(power(x, degree, context));
        const auto primitive = take(calculus::antiderivative(source, x, context));
        CHECK(primitive.kind() != ResultKind::Unevaluated);
        const auto next = take(add(degree, expr("1", context), context));
        CHECK(exponent(primitive.expression(), next, context));
    }
    const auto huge = take(multiply(take(import_binary64(0.5, context)), expr("x^9007199254740992", context), context));
    const auto primitive = take(calculus::antiderivative(huge, x, context));
    CHECK(primitive.kind() != ResultKind::Unevaluated);
    CHECK(exponent(primitive.expression(), expr("9007199254740993", context), context));
    CHECK(take(numeric_compare(at(primitive.expression(), x, expr("-1", context), context), expr("0", context), context)) < 0);
    const auto square = take(power(take(apply(Function::Sin, x, context)), take(import_binary64(2.0, context)), context));
    const auto trig = take(calculus::antiderivative(square, x, context));
    CHECK(trig.kind() != ResultKind::Unevaluated && trig.expression().precision() == 15);
    const auto collision = expr("primitive_coefficient0*x+x^2", context);
    const auto mixed = take(add(collision, take(power(x, take(import_binary64(0.5, context)), context)), context));
    const auto occupied = take(calculus::antiderivative(mixed, x, context));
    CHECK(occupied.kind() != ResultKind::Unevaluated);
    const auto free = take(free_variables(occupied.expression(), context));
    bool original_parameter = false;
    for (const auto &symbol : free) if (symbol.symbol_name() == "primitive_coefficient0") original_parameter = true;
    CHECK(original_parameter);
    const char *partial_inputs[] = {
        "(x+approximate(1.2345,3)*sin(x^3))+(x+sin(x^5))",
        "3*((x+approximate(1.2345,3)*sin(x^3))+(x+sin(x^5)))",
        "-((x+approximate(1.2345,3)*sin(x^3))+(x+sin(x^5)))"};
    const char *partial_remainders[] = {
        "approximate(1.2345,3)*sin(x^3)+sin(x^5)",
        "3*(approximate(1.2345,3)*sin(x^3)+sin(x^5))",
        "-(approximate(1.2345,3)*sin(x^3)+sin(x^5))"};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto partial = take(calculus::antiderivative(expr(partial_inputs[i], context), x, context));
        leaves.clear();
        primitives(partial.expression(), leaves);
        CHECK(leaves.size() == 1);
        CHECK(same_structure(take(leaves[0].child(0)), expr(partial_remainders[i], context)));
    }
    return true;
}

bool numeric_hypotheses() {
    Context setup;
    const auto p = expr("p", setup), x = expr("x", setup);
    Context exact({}, {}, take(Assumptions::create({{p, Property::Real}, {x, Property::Real},
        {expr("p-2", setup), Property::Nonzero, false}}, setup)));
    CHECK(equal(expr("sin(x)^p", exact), expr("sin(x)^2", exact), exact));
    const auto scoped = take(primitive(p, {p, x, BindingDomain::Real}, exact));
    const auto constant = take(primitive(expr("2", exact), {p, x, BindingDomain::Real}, exact));
    CHECK(take(semantics::equivalent(scoped, constant, exact)).verdict() != Verdict::Proven);
    const auto rounded_difference = take(subtract(p, take(import_binary64(2.0, setup)), setup));
    Context rounded({}, {}, take(Assumptions::create({{p, Property::Real},
        {rounded_difference, Property::Nonzero, false}}, setup)));
    CHECK(take(semantics::equivalent(p, expr("2", rounded), rounded)).verdict() == Verdict::Undetermined);
    Context polynomial({}, {}, take(Assumptions::create(
        {{expr("1-(2*x)^2", setup), Property::Positive}}, exact)));
    CHECK(take(semantics::query(expr("1-4*x^2", polynomial), Property::Positive, polynomial)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(expr("1-5*x^2", polynomial), Property::Positive, polynomial)).verdict() == Verdict::Undetermined);
    const auto rounded_quadratic = take(subtract(expr("1", polynomial),
        take(multiply(take(import_binary64(4.0, polynomial)), expr("x^2", polynomial), polynomial)), polynomial));
    CHECK(take(semantics::query(rounded_quadratic, Property::Positive, polynomial)).verdict() == Verdict::Undetermined);
    const auto y = expr("y", setup);
    Context functions({}, {}, take(Assumptions::create({
        {x, Property::Real}, {y, Property::Real},
        {expr("sin(x+1)+y", setup), Property::Positive}}, setup)));
    CHECK(take(semantics::query(expr("y+sin(1+x)", functions),
        Property::Positive, functions)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(expr("y+sin(x+2)", functions),
        Property::Positive, functions)).verdict() == Verdict::Undetermined);
    CHECK(take(semantics::query(expr("y+sin(x+65522)", functions),
        Property::Positive, functions)).verdict() == Verdict::Undetermined);
    return true;
}

bool ordered_branches() {
    Context base;
    const auto x = expr("x", base), y = expr("y", base), zero = expr("0", base);
    const auto facts = take(Assumptions::create({{x, Property::Real}}, base));
    Context context({}, {}, facts);
    const auto predicate = take(relations::relation(RelationOp::Less, x, zero, context));
    const auto first = expr("x+sin(x^3)", context), fallback = expr("2*x", context);
    const auto source = take(piecewise({{first, predicate}}, fallback, context));
    const auto result = take(calculus::antiderivative(source, x, context));
    CHECK(result.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(result.expression(), take(primitive(source, {x, x, BindingDomain::Real}, context))));
    const auto positive = take(relations::relation(RelationOp::Greater, x, zero, context));
    const auto reciprocal = take(piecewise({{expr("1/x", context), positive}}, expr("1", context), context));
    const auto local = take(calculus::antiderivative(reciprocal, x, context));
    CHECK(local.kind() == ResultKind::Unevaluated);
    CHECK(same_structure(local.expression(), take(primitive(reciprocal, {x, x, BindingDomain::Real}, context))));
    const auto always = take(relations::relation(RelationOp::Equal, zero, zero, context));
    const auto dead = expr("1/y", base);
    const auto with_dead = take(piecewise({{x, always}}, dead, base));
    const auto y_zero = take(Assumptions::create({{y, Property::Nonzero, false}}, context));
    Context selected({}, {}, y_zero);
    const auto selected_result = take(calculus::antiderivative(with_dead, x, selected));
    CHECK(selected_result.kind() != ResultKind::Unevaluated);
    CHECK(equal(selected_result.expression(), expr("x^2/2", selected), selected));
    return true;
}

bool lexical_conditions() {
    Context base;
    const auto x = expr("x", base), y = expr("y", base);
    const auto facts = take(Assumptions::create({{x, Property::Positive}, {y, Property::Real}}, base));
    Context context({}, {}, facts);
    const auto input = take(primitive(expr("1/x", context), {x, y, BindingDomain::Real}, context));
    const auto result = take(calculus::antiderivative(input, context));
    CHECK(result.kind() == ResultKind::Conditional);
    bool nonzero_point = false;
    for (const auto &condition : result.conditions()) {
        if (condition.property == Property::Nonzero && same_structure(condition.subject, y)) nonzero_point = true;
        for (const auto &free : take(free_variables(condition.subject, context))) CHECK(!same_structure(free, x));
    }
    CHECK(nonzero_point);
    const auto imaginary = take(calculus::antiderivative(expr("complex(0,1)", context), y, context));
    CHECK(equal(imaginary.expression(), expr("complex(0,1)*y", context), context));
    const auto mixed = expr("primitive(\"real\",t,1,exp(t)+a)", context);
    const auto real = take(calculus::evaluate_real(mixed, context));
    CHECK(real.kind() == ResultKind::Conditional);
    Context restricted({}, {}, take(Assumptions::create(real.conditions(), context)));
    CHECK(take(semantics::query(real.expression(), Property::ExtendedReal, restricted)).verdict() == Verdict::Proven);
    const auto singular = take(primitive(expr("1/x", context), {x, expr("0", context), BindingDomain::Real}, context));
    const auto invalid = calculus::antiderivative(singular, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    Context nonreal({}, {}, take(Assumptions::create(
        {{x, Property::Finite}, {x, Property::Real, false}}, base)));
    const auto unresolved = take(primitive(expr("sin(x^3)", base), {x, x, BindingDomain::Real}, base));
    const auto invalid_point = calculus::antiderivative(unresolved, nonreal);
    CHECK(!invalid_point && invalid_point.error().code == ErrorCode::Domain);
    return true;
}
bool guarded_premises() {
    Context base;
    const auto x = expr("x", base), t = expr("t", base), y = expr("y", base);
    const auto zero = expr("0", base);
    const auto roots = take(Assumptions::create({{x, Property::Real}, {t, Property::Real}}, base));
    Context context({}, {}, roots);
    const auto positive = take(relations::relation(RelationOp::Greater, t, zero, context));
    for (const bool reversed : {false, true}) {
        const auto guard = reversed ? take(relations::logical_not(positive, context)) : positive;
        const auto source = take(piecewise({{expr("x/y", context), guard}}, x, context));
        const auto task = take(primitive(source, {x, x, BindingDomain::Real}, context));
        const auto result = take(calculus::antiderivative(task, context));
        CHECK(result.kind() == ResultKind::Conditional);
        CHECK(result.expression().shape() == Shape{});
        Context inactive({}, {}, take(Assumptions::create(
            {{t, reversed ? Property::Positive : Property::Negative}, {y, Property::Zero}}, context)));
        Context active({}, {}, take(Assumptions::create(
            {{t, reversed ? Property::Negative : Property::Positive}, {y, Property::Zero}}, context)));
        Context admissible({}, {}, take(Assumptions::create(
            {{t, reversed ? Property::Negative : Property::Positive}, {y, Property::Nonzero}}, context)));
        bool guarded_nonzero = false;
        for (const auto &condition : result.conditions()) {
            CHECK(condition.subject.shape() == Shape{});
            const auto decoded = take(decode(take(encode(condition.subject, context)), context));
            CHECK(decoded.shape() == condition.subject.shape());
            CHECK(same_structure(decoded, condition.subject));
            const auto off = take(semantics::query(decoded, condition.property, inactive));
            CHECK(off.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
            CHECK(off.conditions().empty());
            const auto valid = take(semantics::query(decoded, condition.property, admissible));
            CHECK(valid.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
            if (condition.property == Property::Nonzero && condition.subject.kind() == ExpressionKind::Piecewise) {
                guarded_nonzero = true;
                const auto invalid = take(semantics::query(decoded, condition.property, active));
                CHECK(invalid.verdict() == Verdict::Disproven && condition.truth);
            }
        }
        CHECK(guarded_nonzero);
        CHECK(equal(result.expression(), expr("x^2/2", inactive), inactive));
        CHECK(equal(result.expression(), expr("x^2/(2*y)", admissible), admissible));
        const auto rejected = calculus::antiderivative(task, active);
        CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
        const auto recovered = take(calculus::antiderivative(x, x, active));
        CHECK(equal(recovered.expression(), expr("x^2/2", active), active));
    }
    return true;
}

bool matrix_condition_shapes() {
    Context base;
    const auto t = expr("t", base), zero = expr("0", base), one = expr("1", base), minus_one = expr("-1", base);
    const auto roots = take(Assumptions::create({{t, Property::Real}}, base));
    Context context({}, {}, roots);
    Context inactive({}, {}, take(Assumptions::create({{t, Property::Negative}}, context)));
    Context active({}, {}, take(Assumptions::create({{t, Property::Positive}}, context)));
    const auto guard = take(relations::relation(RelationOp::Greater, t, zero, context));
    const auto positive = take(matrix(2, 2, {one, zero, zero, one}, context));
    const auto negative = take(matrix(2, 2, {minus_one, zero, zero, minus_one}, context));
    for (const auto property : {Property::PositiveDefinite, Property::PositiveSemidefinite}) {
        for (const bool truth : {false, true}) {
            const auto subject = take(piecewise({{truth ? negative : positive, guard}},
                truth ? positive : negative, context));
            const semantics::Condition condition{subject, property, truth};
            CHECK(subject.shape() == positive.shape());
            const auto decoded = take(decode(take(encode(subject, context)), context));
            CHECK(decoded.shape() == positive.shape());
            CHECK(same_structure(decoded, subject));
            const auto off = take(semantics::query(decoded, condition.property, inactive));
            const auto on = take(semantics::query(decoded, condition.property, active));
            CHECK(off.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
            CHECK(on.verdict() == (condition.truth ? Verdict::Disproven : Verdict::Proven));
            CHECK(off.conditions().empty() && on.conditions().empty());
            const auto snapshot = take(Assumptions::create({condition}, context));
            const auto restored = take(Assumptions::decode(take(snapshot->encode(context)), context));
            CHECK(same_structure(*snapshot, *restored));
            Context declared({}, {}, restored);
            const auto asserted = take(semantics::query(decoded, condition.property, declared));
            CHECK(asserted.verdict() == (condition.truth ? Verdict::Proven : Verdict::Disproven));
        }
    }
    return true;
}

bool polynomial_exponentials() {
    Context context;
    const auto x = expr("x", context);
    struct Sample { const char *source; const char *primitive; };
    for (const auto &sample : {
        Sample{"2*x^3*exp(x^2)", "(x^2-1)*exp(x^2)"},
        Sample{"(3*x^5+7*x^3+2*x+1)*exp(x^3+x)", "(x^3+2*x-1)*exp(x^3+x)"},
        Sample{"(4*x^5-2*x)*exp(x^4-2*x^2)", "(x^2+1)*exp(x^4-2*x^2)"}}) {
        const auto source = expr(sample.source, context);
        const auto answer = take(calculus::antiderivative(source, x, context));
        CHECK(answer.kind() != ResultKind::Unevaluated);
        CHECK(identity(answer, source, x, context));
        Context proof({}, {}, take(Assumptions::create(answer.conditions(), context)));
        CHECK(equal(answer.expression(), expr(sample.primitive, proof), proof));
    }
    const auto a = expr("a", context), b = expr("b", context), c = expr("c", context);
    Context parameters({}, {}, take(Assumptions::create(
        {{x, Property::Real}, {a, Property::Real}, {b, Property::Real}, {c, Property::Real}}, context)));
    const auto source = expr("(3*a*x^4+(3*a*c+b)*x^2+2*x+b*c)*exp(a*x^3+b*x)", parameters);
    const auto answer = take(calculus::antiderivative(source, x, parameters));
    CHECK(answer.kind() != ResultKind::Unevaluated);
    CHECK(identity(answer, source, x, parameters));
    Context proof({}, {}, take(Assumptions::create(answer.conditions(), parameters)));
    CHECK(equal(answer.expression(), expr("(x^2+c)*exp(a*x^3+b*x)", proof), proof));
    Context numeric;
    const std::vector<Rule> values{
        take(rule(a, expr("0", numeric), numeric)), take(rule(b, expr("1", numeric), numeric)),
        take(rule(c, expr("2", numeric), numeric)), take(rule(x, expr("1/2", numeric), numeric))};
    for (const auto &condition : answer.conditions()) {
        const auto specialized = take(semantics::substitute(condition, values, numeric));
        CHECK(take(semantics::query(specialized, numeric)).verdict() == Verdict::Proven);
    }
    const auto unsupported = expr("exp(x^3)", context);
    const auto held = take(calculus::antiderivative(unsupported, x, context));
    CHECK(held.kind() == ResultKind::Unevaluated);
    CHECK(held.expression().kind() == ExpressionKind::Primitive);
    CHECK(same_structure(take(held.expression().child(0)), unsupported));
    return true;
}

bool exponential_reduction() {
    Context base;
    const auto x = expr("x", base);
    Context context({}, {}, take(Assumptions::create({{x, Property::Real}}, base)));
    struct Sample { const char *source; const char *primitive; const char *excluded; };
    for (const auto &sample : {
        Sample{"(ln(x)-1)/ln(x)^2", "x/ln(x)", nullptr},
        Sample{"1/ln(x)-1/ln(x)^2", "x/ln(x)", nullptr},
        Sample{"exp(x)*(ln(x)+1/x)", "exp(x)*ln(x)", nullptr},
        Sample{"exp(x)*ln(x)+exp(x)/x", "exp(x)*ln(x)", nullptr},
        Sample{"2*x*ln(x)^2+2*x*ln(x)", "x^2*ln(x)^2", nullptr},
        Sample{"ln(x+1)/x+ln(x)/(x+1)", "ln(x)*ln(x+1)", "x"},
        Sample{"ln(ln(x))+1/ln(x)", "x*ln(ln(x))", "ln(x)"},
        Sample{"ln(x)^3/x+1/(1+x^2)", "ln(x)^4/4+atan(x)", "x"},
        Sample{"ln(x)+1/(x*(1+ln(x)^2))", "x*(ln(x)-1)+atan(ln(x))", "x"},
        Sample{"x+exp(x)/(1+exp(x)^2)", "x^2/2+atan(exp(x))", nullptr},
        Sample{"(2*ln(x)-1)*exp(1/ln(x))/x", "ln(x)^2*exp(1/ln(x))", "ln(x)"},
        Sample{"(2*exp(x)-1)*exp(1/exp(x))*exp(x)", "exp(x)^2*exp(1/exp(x))", nullptr},
        Sample{"1/(x*ln(x)*(1+ln(ln(x))^2))", "atan(ln(ln(x)))", "ln(x)"},
        Sample{"ln(ln(x))^2/(x*ln(x))+1/(1+x^2)", "ln(ln(x))^3/3+atan(x)", "ln(x)"},
        Sample{"exp(exp(x))*(1+x*exp(x))+1/(1+x^2)", "x*exp(exp(x))+atan(x)", nullptr},
        Sample{"(1/x-ln(x))/exp(x)+1/(1+x^2)", "ln(x)/exp(x)+atan(x)", "x"},
        Sample{"exp(exp(x))*(1+x*exp(x))", "x*exp(exp(x))", nullptr},
        Sample{"(1+exp(x))/(x+exp(x))", "ln(abs(x+exp(x)))", "x+exp(x)"},
        Sample{"(2*x*(x+exp(x))-2*x^2*(1+exp(x)))/(x+exp(x))^3",
            "x^2/(x+exp(x))^2", "x+exp(x)"},
        Sample{"(2*x-1)*exp(1/x)", "x^2*exp(1/x)", "x"},
        Sample{"-exp(1/x)/x^3", "(1/x-1)*exp(1/x)", "x"},
        Sample{"(4*x^3+2*x)*exp(1/(x^2+1))", "(x^2+1)^2*exp(1/(x^2+1))", nullptr},
        Sample{"exp(x)+2*x*exp(x^2)+3*x^2", "exp(x)+exp(x^2)+x^3", nullptr},
        Sample{"exp(x)-exp(-x)", "exp(x)+exp(-x)", nullptr},
        Sample{"2*x*exp(x^2)", "exp(x^2)", nullptr},
        Sample{"(2*x^2+2*x-1)*exp(x^2)/(x+1)^2", "exp(x^2)/(x+1)", "x+1"},
        Sample{"(x^2+1)*exp(x)/(x+1)^2", "(x-1)*exp(x)/(x+1)", "x+1"},
        Sample{"x^2*exp(x)/(x+1)^2+exp(x)/(x+1)^2", "(x-1)*exp(x)/(x+1)", "x+1"},
        Sample{"(x*exp(x)-exp(x))/(x+exp(x))^2", "-x/(x+exp(x))", "x+exp(x)"},
        Sample{"(3*x^2*(x-2)-2)*exp(x^3)/(x-2)^3", "exp(x^3)/(x-2)^2", "x-2"},
        Sample{"x*exp(x)/x", "exp(x)", "x"}}) {
        const auto input = expr(sample.source, context);
        const auto decision = take(calculus::elementary_integral(input, x, context));
        CHECK(decision && std::holds_alternative<semantics::Result>(*decision));
        const auto answer = take(calculus::antiderivative(input, x, context));
        for (const auto *result : {&answer, &std::get<semantics::Result>(*decision)}) {
            CHECK(result->kind() != ResultKind::Unevaluated);
            Context local({}, {}, take(Assumptions::create(result->conditions(), context)));
            CHECK(equal(result->expression(), expr(sample.primitive, local), local));
            CHECK(identity(*result, input, x, context));
            if (sample.excluded)
                CHECK(take(semantics::query(expr(sample.excluded, local), Property::Nonzero, local)).verdict()
                    == Verdict::Proven);
        }
    }

    const auto a = expr("a", context);
    Context parameters({}, {}, take(Assumptions::create({{x, Property::Real}, {a, Property::Real}}, base)));
    const auto parametric = expr("(a*x^2+2*x)*exp(a*x)", parameters);
    const auto integral = take(calculus::elementary_integral(parametric, x, parameters));
    CHECK(integral && std::holds_alternative<semantics::Result>(*integral));
    const auto &answer = std::get<semantics::Result>(*integral);
    CHECK(answer.conditions().empty());
    CHECK(equal(answer.expression(), expr("x^2*exp(a*x)", parameters), parameters));
    CHECK(identity(answer, parametric, x, parameters));

    const auto sum = take(add({expr("x^2*exp(x)/(x+1)^2", context),
        expr("exp(x)/(x+1)^2", context)}, context));
    const auto expanded = take(calculus::elementary_integral(sum, x, context));
    CHECK(expanded && std::holds_alternative<semantics::Result>(*expanded));
    CHECK(identity(std::get<semantics::Result>(*expanded), sum, x, context));

    const auto combined = take(calculus::elementary_integral(
        expr("exp(x)*exp(x^2)+2*x*exp(x^2+x)", context), x, context));
    CHECK(combined && std::holds_alternative<semantics::Result>(*combined));
    CHECK(equal(std::get<semantics::Result>(*combined).expression(), expr("exp(x^2+x)", context), context));

    const auto dependent = take(calculus::elementary_integral(expr("exp(x)/(1+exp(2*x))", context), x, context));
    CHECK(dependent && std::holds_alternative<semantics::Result>(*dependent));
    CHECK(equal(std::get<semantics::Result>(*dependent).expression(), expr("atan(exp(x))", context), context));

    struct Relation { const char *source; const char *primitive; bool positive; };
    for (const auto &sample : {
        Relation{"exp(2*x)/(exp(3*x)+exp(x))", "atan(exp(x))", false},
        Relation{"exp(x)/(exp(3*x/2)+exp(x/2))", "2*atan(exp((1/2)*x))", false},
        Relation{"exp(x)*exp(x^2)/(exp(x^2)+exp(x^2+2*x))", "atan(exp(x))", false},
        Relation{"exp(x+x^2)/(exp(x^2)*(1+exp(x)^2))", "atan(exp(x))", false},
        Relation{"1/(x*(1+(ln(x)-ln(x^2))^2))", "atan(ln(x))", true},
        Relation{"exp(x+ln(x))", "(x-1)*exp(x)", true},
        Relation{"exp(2*exp(x))*exp(x)/(exp(3*exp(x))+exp(exp(x)))", "atan(exp(exp(x)))", false}}) {
        const auto input = expr(sample.source, context);
        const auto result = take(calculus::elementary_integral(input, x, context));
        CHECK(result && std::holds_alternative<semantics::Result>(*result));
        const auto &value = std::get<semantics::Result>(*result);
        Context local({}, {}, take(Assumptions::create(value.conditions(), context)));
        CHECK(equal(value.expression(), expr(sample.primitive, local), local));
        if (sample.positive)
            CHECK(take(semantics::query(x, Property::Positive, local)).verdict() == Verdict::Proven);
    }
    for (const auto *text : {"(a^2+1)*ln(ln(x))^2/(x*ln(x))", "2*ln(x)^3*exp(a*ln(x)^2)/x"}) {
        const auto input = expr(text, parameters);
        const auto result = take(calculus::elementary_integral(input, x, parameters));
        CHECK(result && std::holds_alternative<semantics::Result>(*result));
        const auto &value = std::get<semantics::Result>(*result);
        CHECK(identity(value, input, x, parameters));
        Context local({}, {}, take(Assumptions::create(value.conditions(), parameters)));
        if (text[0] == '2') {
            CHECK(take(semantics::query(a, Property::Nonzero, local)).verdict() == Verdict::Undetermined);
            CHECK(equal(at(value.expression(), a, expr("0", local), local), expr("ln(x)^4/2", local), local));
            auto conditions = value.conditions();
            conditions.push_back({a, Property::Nonzero});
            Context regular({}, {}, take(Assumptions::create(conditions, parameters)));
            const auto branch = take(semantics::simplify(value.expression(), regular));
            CHECK(equal(branch.expression(), expr("(a*ln(x)^2-1)*exp(a*ln(x)^2)/a^2", regular), regular));
        } else {
            CHECK(equal(value.expression(), expr("(a^2+1)*ln(ln(x))^3/3", local), local));
        }
    }

    const auto weighted = expr("ln(x)^2/(x*(a+1))", parameters);
    const auto weighted_result = take(calculus::elementary_integral(weighted, x, parameters));
    CHECK(weighted_result && std::holds_alternative<semantics::Result>(*weighted_result));
    const auto &weighted_value = std::get<semantics::Result>(*weighted_result);
    Context regular({}, {}, take(Assumptions::create(weighted_value.conditions(), parameters)));
    CHECK(equal(weighted_value.expression(), expr("ln(x)^3/(3*(a+1))", regular), regular));
    CHECK(identity(weighted_value, weighted, x, parameters));

    struct Pullback { const char *input; const char *coordinate; const char *phase; const char *denominator; };
    for (const auto &sample : {
        Pullback{"1/ln(x)", "ln(x)", "x", "x"},
        Pullback{"1/(x*ln(ln(x)))", "ln(ln(x))", "x", "x"},
        Pullback{"exp(exp(x))", "exp(x)", "x", "x"},
        Pullback{"exp(ln(ln(x))^2)/(x*ln(x))", "ln(ln(x))", "x^2", "1"},
        Pullback{"(2*x+1)*exp(ln(x^2+x)^2)/(x^2+x)", "ln(x^2+x)", "x^2", "1"}}) {
        const auto result = take(calculus::elementary_integral(expr(sample.input, context), x, context));
        CHECK(result && std::holds_alternative<calculus::ExponentialObstruction>(*result));
        const auto &proof = std::get<calculus::ExponentialObstruction>(*result);
        CHECK(proof.coordinate && equal(*proof.coordinate, expr(sample.coordinate, context), context));
        CHECK(equal(proof.exponent, expr(sample.phase, context), context));
        CHECK(equal(take(multiply(proof.residual, expr(sample.denominator, context), context)),
            proof.denominator, context));
        CHECK(equal(proof.candidate, expr("0", context), context));
    }
    CHECK(!take(calculus::elementary_integral(expr("a*exp(ln(x)^2)/x", parameters), x, parameters)));
    CHECK(!take(calculus::elementary_integral(
        expr("(1+exp(x))*exp(ln(x+exp(x))^2)/(x+exp(x))", context), x, context)));

    const auto bounded = take(calculus::elementary_integral(
        expr("(x+1)*exp(1/x)/x^2", context), x, context));
    CHECK(bounded && std::holds_alternative<calculus::ExponentialObstruction>(*bounded));
    const auto &exceptional = std::get<calculus::ExponentialObstruction>(*bounded);
    Context punctured({}, {}, take(Assumptions::create(exceptional.conditions, context)));
    CHECK(take(semantics::query(x, Property::Nonzero, punctured)).verdict() == Verdict::Proven);
    CHECK(equal(exceptional.exponent, expr("1/x", punctured), punctured));
    CHECK(equal(exceptional.candidate, expr("-1", punctured), punctured));
    CHECK(equal(exceptional.divisor, expr("1", punctured), punctured));
    CHECK(equal(exceptional.residual, x, punctured));

    const auto sum_proof = take(calculus::elementary_integral(expr("exp(x)+exp(x^2)", context), x, context));
    CHECK(sum_proof && std::holds_alternative<calculus::ExponentialObstruction>(*sum_proof));
    const auto &component = std::get<calculus::ExponentialObstruction>(*sum_proof);
    CHECK(equal(component.exponent, expr("x^2", context), context));
    CHECK(equal(component.residual, expr("1", context), context));
    CHECK(!take(calculus::elementary_integral(expr("exp(x^2)-exp(x^2+1)", context), x, context)));
    CHECK(!take(calculus::elementary_integral(expr("ln(x)/(x+1)", context), x, context)));

    const auto gaussian = take(calculus::elementary_integral(expr("exp(x^2)", context), x, context));
    CHECK(gaussian && std::holds_alternative<calculus::ExponentialObstruction>(*gaussian));
    const auto &proof = std::get<calculus::ExponentialObstruction>(*gaussian);
    CHECK(proof.conditions.empty());
    CHECK(!proof.coordinate);
    CHECK(equal(proof.exponent, expr("x^2", context), context));
    CHECK(equal(proof.numerator, expr("1", context), context));
    CHECK(equal(proof.denominator, expr("1", context), context));
    CHECK(equal(proof.divisor, expr("1", context), context));
    CHECK(equal(proof.candidate, expr("0", context), context));
    CHECK(equal(proof.residual, expr("1", context), context));

    const auto growing = expr("(2*x+1)*exp(x^2)", context);
    const auto reduction = take(calculus::elementary_integral(growing, x, context));
    CHECK(reduction && std::holds_alternative<calculus::ExponentialObstruction>(*reduction));
    const auto &tail = std::get<calculus::ExponentialObstruction>(*reduction);
    CHECK(equal(tail.candidate, expr("1", context), context));
    CHECK(equal(tail.residual, expr("1", context), context));
    const auto special = take(calculus::antiderivative(growing, x, context));
    CHECK(special.kind() == ResultKind::Value);
    CHECK(equal(special.expression(),
        expr("exp(x^2)+sqrt(acos(-1))*imag_part(erf(complex(0,x)))/2", context), context));

    const auto input = expr("(2*x^3+2*x^2-1)*exp(x^2)/(x+1)^2", context);
    const auto decision = take(calculus::elementary_integral(input, x, context));
    CHECK(decision && std::holds_alternative<calculus::ExponentialObstruction>(*decision));
    const auto &pole = std::get<calculus::ExponentialObstruction>(*decision);
    Context local({}, {}, take(Assumptions::create(pole.conditions, context)));
    CHECK(take(semantics::query(expr("x+1", local), Property::Nonzero, local)).verdict() == Verdict::Proven);
    CHECK(equal(pole.exponent, expr("x^2", local), local));
    CHECK(equal(pole.numerator, expr("2*x^3+2*x^2-1", local), local));
    CHECK(equal(pole.denominator, expr("(x+1)^2", local), local));
    CHECK(equal(pole.divisor, expr("x+1", local), local));
    CHECK(equal(pole.candidate, x, local));
    CHECK(equal(pole.residual, expr("-2", local), local));
    const auto partial = take(calculus::antiderivative(input, x, context));
    CHECK(partial.kind() == ResultKind::Unevaluated);
    Context chart({}, {}, take(Assumptions::create(partial.conditions(), context)));
    CHECK(take(semantics::query(expr("x+1", chart), Property::Nonzero, chart)).verdict() == Verdict::Proven);
    std::vector<Expression> leaves;
    primitives(partial.expression(), leaves);
    CHECK(leaves.size() == 1);
    const auto solved = at(partial.expression(), leaves.front(), expr("0", local), local);
    CHECK(equal(solved, expr("x*exp(x^2)/(x+1)", local), local));
    CHECK(equal(take(calculus::differentiate(solved, x, local)).expression(),
        expr("(2*x^3+2*x^2+1)*exp(x^2)/(x+1)^2", local), local));
    const auto coordinate = take(symbol(leaves.front().binding_scope()->variable, local));
    const auto remaining = at(take(leaves.front().child(0)), coordinate, x, local);
    CHECK(equal(remaining, expr("-2*exp(x^2)/(x+1)^2", local), local));
    const auto derivative = take(calculus::differentiate(solved, x, chart));
    CHECK(equal(take(add(derivative.expression(), remaining, chart)), input, chart));
    CHECK(equal(at(derivative.expression(), x, expr("0", chart), chart), expr("1", chart), chart));
    CHECK(equal(at(input, x, expr("0", chart), chart), expr("-1", chart), chart));

    CHECK(!take(calculus::elementary_integral(expr("exp(sin(x))", context), x, context)));
    CHECK(!take(calculus::elementary_integral(expr("a*exp(x^2)", context), x, context)));
    Budget budget;
    budget.max_steps = 0;
    Context exhausted(budget);
    const auto limited = calculus::elementary_integral(input, x, exhausted);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = calculus::elementary_integral(input, x, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return true;
}

bool retained_integrals() {
    Context context;
    for (const auto *source : {"integral(x,0,1,sin(x^3))",
                              "integral(x,0,1,x+sin(x^3))",
                              "integral(x,0,1,primitive(\"real\",t,x,sin(t^3)))"}) {
        const auto request = expr(source, context);
        const auto direct = take(calculus::integrate(request, context));
        const auto evaluated = take(calculus::evaluate_real(request, context));
        CHECK(direct.kind() == ResultKind::Unevaluated && evaluated.kind() == ResultKind::Unevaluated);
        CHECK(same_structure(evaluated.expression(), direct.expression()));
        CHECK(same_structure(evaluated.expression(), request));
        CHECK(direct.conditions().empty() && evaluated.conditions().empty());
    }
    const auto nested = expr("integral(x,0,1,derivative(\"real\",t,x,t^2))", context);
    const auto answer = take(calculus::evaluate_real(nested, context));
    CHECK(answer.kind() == ResultKind::Value && answer.conditions().empty());
    CHECK(equal(answer.expression(), expr("1", context), context));
    return true;
}

bool sibling_premises() {
    Context context;
    const auto a = expr("a", context);
    struct Sample { const char *request; const char *expected; };
    for (const auto &sample : {
        Sample{"derivative(\"real\",t,a,ln(t))+integral(x,0,1,1/(a+x))",
            "1/a+ln(a+1)-ln(a)"},
        Sample{"derivative(\"real\",t,a,ln(t))+limit(\"real\",\"both\",x,0,(ln(a+x)-ln(a))/x)",
            "2/a"}}) {
        const auto answer = take(calculus::evaluate_real(expr(sample.request, context), context));
        CHECK(answer.kind() == ResultKind::Conditional);
        Context regular({}, {}, take(Assumptions::create(answer.conditions(), context)));
        const auto positive = take(semantics::query(a, Property::Positive, regular));
        CHECK(positive.verdict() == Verdict::Proven && positive.conditions().empty());
        CHECK(equal(answer.expression(), expr(sample.expected, regular), regular));
    }
    CHECK(take(semantics::query(a, Property::Positive, context)).verdict() == Verdict::Undetermined);
    return true;
}

} // namespace

int main() {
    const auto run = [](const char *name, bool (*test)()) {
        current_test = name;
        return test();
    };
    const bool sums = run("partial_sums", partial_sums);
    const bool combinations = run("rational_combinations", rational_combinations);
    const bool bindings = run("substitution_bindings", substitution_bindings);
    const bool domains = run("source_domains", source_domains);
    const bool rewrites = run("recursive_rewrites", recursive_rewrites);
    const bool polynomial_exponential = run("polynomial_exponentials", polynomial_exponentials);
    const bool reduction = run("exponential_reduction", exponential_reduction);
    const bool integrals = run("retained_integrals", retained_integrals);
    const bool siblings = run("sibling_premises", sibling_premises);
    const bool payloads = run("approximate_payloads", approximate_payloads);
    const bool hypotheses = run("numeric_hypotheses", numeric_hypotheses);
    const bool branches = run("ordered_branches", ordered_branches);
    const bool lexical = run("lexical_conditions", lexical_conditions);
    const bool guarded = run("guarded_premises", guarded_premises);
    const bool shapes = run("matrix_condition_shapes", matrix_condition_shapes);
    return sums && combinations && bindings && domains && rewrites && polynomial_exponential && reduction &&
        payloads && hypotheses && branches && lexical && guarded && shapes && integrals && siblings ? 0 : 1;
}
