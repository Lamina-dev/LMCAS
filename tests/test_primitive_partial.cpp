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
        const auto solved = at(result.expression(), leaves[0], expr("0", local), local);
        CHECK(equal(solved, expr(source[0] == '2' ? "x^2" : "-x^2/6", local), local));
        const auto binding = leaves[0].binding_scope();
        CHECK(binding && binding->domain == BindingDomain::Real);
        const auto coordinate = take(symbol(binding->variable, local));
        const auto remainder = at(take(leaves[0].child(0)), coordinate, x, local);
        const auto expected = expr(source[0] == '2' ?
            "2*((1-x)/(x^4+x+1)+sin(x^3))" :
            "-((1-x)/(x^4+x+1)+sin(x^3))/3", local);
        CHECK(equal(remainder, expected, local));
        const auto derivative = take(calculus::differentiate(solved, x, local));
        CHECK(derivative.kind() != ResultKind::Unevaluated);
        CHECK(equal(take(add(derivative.expression(), remainder, local)), input, local));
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

bool exponential_remainders() {
    Context context;
    const auto x = expr("x", context);
    const auto input = expr("(exp(6*x)+exp(3*x)+exp(x))/(exp(4*x)+exp(x)+1)+_primitive_t", context);
    const auto answer = take(calculus::antiderivative(input, x, context));
    CHECK(answer.kind() == ResultKind::Unevaluated);
    std::vector<Expression> leaves;
    primitives(answer.expression(), leaves);
    CHECK(leaves.size() == 1);
    Context base;
    auto facts = answer.conditions();
    facts.push_back({x, Property::Real});
    Context proof({}, {}, take(Assumptions::create(facts, base)));
    const auto solved = at(answer.expression(), leaves[0], expr("0", proof), proof);
    CHECK(equal(take(calculus::differentiate(solved, x, proof)).expression(),
        expr("exp(2*x)+_primitive_t", proof), proof));
    CHECK(equal(take(leaves[0].child(0)),
        expr("exp(x)*(1-exp(x))/(exp(4*x)+exp(x)+1)", proof), proof));
    const auto names = [&](const auto &self, const Expression &value) -> bool {
        if (value.kind() == ExpressionKind::Symbol)
            return value.symbol_name() == "x" || value.symbol_name() == "_primitive_t";
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (!self(self, take(value.child(i)))) return false;
        return true;
    };
    CHECK(names(names, answer.expression()));
    for (const auto &condition : answer.conditions()) CHECK(names(names, condition.subject));
    CHECK(identity(answer, input, x, context));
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
    const auto unsupported = expr("exp(x^2)", context);
    const auto held = take(calculus::antiderivative(unsupported, x, context));
    CHECK(held.kind() == ResultKind::Unevaluated);
    CHECK(held.expression().kind() == ExpressionKind::Primitive);
    CHECK(same_structure(take(held.expression().child(0)), unsupported));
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
    const bool exponentials = run("exponential_remainders", exponential_remainders);
    const bool polynomial_exponential = run("polynomial_exponentials", polynomial_exponentials);
    const bool integrals = run("retained_integrals", retained_integrals);
    const bool siblings = run("sibling_premises", sibling_premises);
    const bool payloads = run("approximate_payloads", approximate_payloads);
    const bool hypotheses = run("numeric_hypotheses", numeric_hypotheses);
    const bool branches = run("ordered_branches", ordered_branches);
    const bool lexical = run("lexical_conditions", lexical_conditions);
    const bool guarded = run("guarded_premises", guarded_premises);
    const bool shapes = run("matrix_condition_shapes", matrix_condition_shapes);
    return sums && combinations && bindings && domains && rewrites && exponentials && polynomial_exponential &&
        payloads && hypotheses && branches && lexical && guarded && shapes && integrals && siblings ? 0 : 1;
}
