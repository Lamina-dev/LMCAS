#include <lmcas/collections.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>
#include <lmcas/transforms.hpp>

#include <string>

#include "support/check.hpp"
#include "support/context.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using semantics::Property;
using semantics::Verdict;
using test::value;

Expression expr(const char *text, Context &context) { return value(parse(text, context)); }
bool roundtrip(const Expression &node, Context &context) {
    const auto decoded = value(decode(value(encode(node, context)), context));
    const auto parsed = value(parse(value(display(node, context)), context));
    CHECK(same_structure(node, decoded) && same_structure(node, parsed));
    CHECK(structural_hash(node) == structural_hash(decoded));
    return true;
}
bool has(const std::vector<Expression> &variables, const Expression &variable) {
    for (const auto &item : variables) if (same_structure(item, variable)) return true;
    return false;
}

bool construction() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const auto domain = value(collections::finite_set({expr("1", context), expr("2", context)}, context));
    const auto predicate = value(relations::relation(RelationOp::Greater, x, expr("0", context), context));
    const auto universal = value(quantifier(QuantifierType::ForAll, x, domain, predicate, context));
    const auto existential = value(quantifier(QuantifierType::Exists, x, domain, predicate, context));
    const auto builder = value(set_builder(x, domain, predicate, context));
    CHECK(universal.kind() == ExpressionKind::Quantifier && universal.shape()->kind == ShapeKind::Proposition);
    CHECK(builder.kind() == ExpressionKind::SetBuilder && builder.shape()->kind == ShapeKind::Set);
    CHECK(universal.binding_scope()->domain == BindingDomain::Value && universal.binding_scope()->body_child == 0);
    CHECK(!same_structure(universal, existential));
    CHECK(roundtrip(universal, context) && roundtrip(existential, context) && roundtrip(builder, context));
    CHECK(value(free_variables(universal, context)).empty());
    CHECK(!quantifier(static_cast<QuantifierType>(9), x, domain, predicate, context));
    CHECK(!set_builder(expr("1", context), domain, predicate, context));
    CHECK(!set_builder(x, expr("1", context), predicate, context));
    CHECK(!set_builder(x, domain, expr("2", context), context));
    for (const auto type : {TransformType::Laplace, TransformType::InverseLaplace, TransformType::Fourier,
                           TransformType::InverseFourier, TransformType::ZTransform}) {
        const auto node = value(transform(type, x, y, x, context));
        CHECK(node.kind() == ExpressionKind::Transform && node.shape() == Shape{});
        CHECK(node.transform_type() == type && node.child_count() == 2);
        CHECK(roundtrip(node, context));
        const auto free = value(free_variables(node, context));
        CHECK(free.size() == 1 && has(free, y));
    }
    const auto matrix = expr("matrix(1,2,x,y)", context);
    const auto matrix_transform = value(transform(TransformType::Laplace, x, y, matrix, context));
    CHECK(matrix_transform.shape() == matrix.shape() && roundtrip(matrix_transform, context));
    CHECK(!value(analysis::evaluate_transform(matrix_transform, context)));
    CHECK(!transform(static_cast<TransformType>(9), x, y, x, context));
    return true;
}

bool general_values() {
    Context context;
    const auto x = value(symbol("x", SymbolDomain::Value, context));
    const auto scalar = value(symbol("x", context));
    CHECK(!x.shape() && scalar.shape() == Shape{} && !same_structure(x, scalar));
    CHECK(value(semantics::query(x, Property::Defined, context)).verdict() == Verdict::Proven);
    CHECK(value(semantics::query(x, Property::Finite, context)).verdict() == Verdict::Undetermined);
    CHECK(value(semantics::query(x, Property::Complex, context)).verdict() == Verdict::Undetermined);
    const auto vector = expr("vector(1,2)", context);
    const auto nested = value(collections::finite_set({expr("3", context)}, context));
    const auto domain = value(collections::finite_set({vector, nested}, context));
    const auto predicate = value(relations::membership(x, domain, context));
    const auto all = value(quantifier(QuantifierType::ForAll, x, domain, predicate, context));
    CHECK(value(relations::truth(all, context)).verdict() == Verdict::Proven);
    const auto builder = value(set_builder(x, domain, value(relations::relation(RelationOp::Equal, x, vector, context)), context));
    const auto normalized = value(sets::normalize(builder, context));
    CHECK(normalized && normalized->child_count() == 1 && value(collections::contains(*normalized, vector, context)));
    CHECK(value(sets::contains(builder, vector, context)).verdict() == Verdict::Proven);
    CHECK(value(sets::contains(builder, nested, context)).verdict() == Verdict::Disproven);
    CHECK(roundtrip(builder, context));
    const auto general_domain = value(sets::number_domain(NumberDomain::Expressions, context));
    const auto tautology = value(relations::relation(RelationOp::Equal, x, x, context));
    const auto universal = value(quantifier(QuantifierType::ForAll, x, general_domain, tautology, context));
    CHECK(value(relations::truth(universal, context)).verdict() == Verdict::Proven);
    CHECK(roundtrip(universal, context));
    const auto symbolic_domain = value(symbol("S", SymbolDomain::Value, context));
    const auto constant = value(quantifier(QuantifierType::ForAll, x, symbolic_domain, expr("1", context), context));
    CHECK(value(relations::truth(constant, context)).verdict() == Verdict::Proven);
    CHECK(roundtrip(constant, context));
    return true;
}

bool general_predicates() {
    Context context;
    const auto x = value(symbol("x", SymbolDomain::Value, context));
    const auto declaration = value(symbolic_function("predicate", 1, SymbolDomain::Value, context));
    const auto scalar_declaration = value(symbolic_function("predicate", 1, context));
    CHECK(declaration.result_domain() == SymbolDomain::Value);
    CHECK(!same_structure(declaration, scalar_declaration));
    const auto predicate = value(apply(declaration, {x}, context));
    CHECK(!predicate.shape() && roundtrip(predicate, context));
    const auto vector = expr("vector(1,2)", context);
    const auto applied = value(apply(declaration, {vector}, context));
    CHECK(!applied.shape() && roundtrip(applied, context));
    CHECK(!apply(scalar_declaration, {vector}, context));
    const auto domain = value(collections::finite_set({vector}, context));
    const auto quantified = value(quantifier(QuantifierType::ForAll, x, domain, predicate, context));
    const auto builder = value(set_builder(x, domain, predicate, context));
    CHECK(roundtrip(quantified, context) && roundtrip(builder, context));
    CHECK(value(relations::truth(quantified, context)).verdict() == Verdict::Undetermined);
    CHECK(!value(sets::normalize(builder, context)));
    const auto negated = value(relations::logical_not(predicate, context));
    CHECK(value(relations::truth(negated, context)).verdict() == Verdict::Undetermined);
    CHECK(roundtrip(negated, context));
    const auto assumptions = value(Assumptions::create({{applied, Property::Truth, true}}, context));
    Context assumed({}, {}, assumptions);
    CHECK(value(relations::truth(applied, assumed)).verdict() == Verdict::Proven);
    CHECK(value(relations::truth(quantified, assumed)).verdict() == Verdict::Proven);
    return true;
}

bool scalar_predicates() {
    Context context;
    const auto x = expr("x", context);
    const auto domain = value(collections::finite_set({expr("0", context), expr("1", context)}, context));
    const auto declaration = value(symbolic_function("P", 1, context));
    const auto predicate = value(apply(declaration, {x}, context));
    const auto quantified = value(quantifier(QuantifierType::ForAll, x, domain, predicate, context));
    CHECK(value(quantified.child(0)).symbolic_function()->result_domain() == SymbolDomain::Complex);
    CHECK(value(relations::truth(quantified, context)).verdict() == Verdict::Undetermined);
    CHECK(roundtrip(quantified, context));
    CHECK(!relations::truth(predicate, context));
    const auto constant_call = value(apply(declaration, {expr("1", context)}, context));
    const auto independent = value(quantifier(QuantifierType::ForAll, x, domain, constant_call, context));
    CHECK(value(relations::truth(independent, context)).verdict() == Verdict::Undetermined);
    CHECK(roundtrip(independent, context));
    const auto numeric_predicate = expr("1-x", context);
    const auto all = value(quantifier(QuantifierType::ForAll, x, domain, numeric_predicate, context));
    const auto some = value(quantifier(QuantifierType::Exists, x, domain, numeric_predicate, context));
    CHECK(value(relations::truth(all, context)).verdict() == Verdict::Disproven);
    CHECK(value(relations::truth(some, context)).verdict() == Verdict::Proven);
    return true;
}

bool scope_and_capture() {
    Context context;
    const auto x = value(symbol("x", SymbolDomain::Value, context));
    const auto y = value(symbol("y", SymbolDomain::Value, context));
    const auto domain = value(collections::finite_set({x}, context));
    const auto predicate = value(relations::relation(RelationOp::Equal, x, y, context));
    for (const auto &node : {value(set_builder(x, domain, predicate, context)),
                            value(quantifier(QuantifierType::Exists, x, domain, predicate, context))}) {
        const auto free = value(free_variables(node, context));
        CHECK(free.size() == 2 && has(free, x) && has(free, y));
        const auto changed = value(substitute(node, value(rule(y, x, context)), context));
        CHECK(changed.binding_scope()->variable != "x");
        CHECK(changed.binding_scope()->domain == BindingDomain::Value);
        const auto remaining = value(free_variables(changed, context));
        CHECK(remaining.size() == 1 && has(remaining, x));
        CHECK(roundtrip(changed, context));
        const auto replaced = value(substitute(changed, value(rule(x, expr("vector(1,2)", context), context)), context));
        CHECK(value(free_variables(replaced, context)).empty());
    }
    const auto scalar_x = expr("x", context);
    const auto mixed = value(relations::relation(RelationOp::Equal, scalar_x, x, context));
    const auto promoted = value(quantifier(QuantifierType::ForAll, scalar_x,
        value(collections::finite_set({expr("1", context)}, context)), mixed, context));
    CHECK(promoted.binding_scope()->variable != "x");
    const auto promoted_free = value(free_variables(promoted, context));
    CHECK(promoted_free.size() == 1 && has(promoted_free, x));
    CHECK(roundtrip(promoted, context));
    const auto t = expr("t", context), s = expr("s", context);
    const auto held = value(transform(TransformType::Laplace, t, t, value(add(t, s, context)), context));
    const auto free = value(free_variables(held, context));
    CHECK(free.size() == 2 && has(free, t) && has(free, s));
    const auto changed = value(substitute(held, value(rule(s, t, context)), context));
    CHECK(changed.binding_scope()->variable != "t");
    CHECK(same_structure(value(changed.child(1)), t) && roundtrip(changed, context));
    return true;
}

bool scoped_assumptions() {
    Context construction;
    const auto x = value(symbol("x", SymbolDomain::Value, construction));
    const auto zero = expr("0", construction);
    const auto predicate = value(relations::relation(RelationOp::NotEqual, x, zero, construction));
    const auto assumptions = value(Assumptions::create({{predicate, Property::Truth, true}}, construction));
    Context context({}, {}, assumptions);
    CHECK(value(relations::truth(predicate, context)).verdict() == Verdict::Proven);
    const auto complex_domain = value(sets::number_domain(NumberDomain::Complexes, context));
    const auto all = value(quantifier(QuantifierType::ForAll, x, complex_domain, predicate, context));
    CHECK(value(relations::truth(all, context)).verdict() == Verdict::Undetermined);
    const auto singleton = value(collections::finite_set({zero}, context));
    const auto finite = value(quantifier(QuantifierType::ForAll, x, singleton, predicate, context));
    CHECK(value(relations::truth(finite, context)).verdict() == Verdict::Disproven);
    CHECK(value(relations::truth(predicate, context)).verdict() == Verdict::Proven);
    return true;
}

bool finite_evaluation() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto domain = value(collections::finite_set({zero, one, expr("2", context)}, context));
    const auto positive = value(relations::relation(RelationOp::Greater, x, zero, context));
    const auto all = value(quantifier(QuantifierType::ForAll, x, domain, positive, context));
    const auto any = value(quantifier(QuantifierType::Exists, x, domain, positive, context));
    CHECK(value(relations::truth(all, context)).verdict() == Verdict::Disproven);
    CHECK(value(relations::truth(any, context)).verdict() == Verdict::Proven);
    CHECK(value(relations::truth(value(relations::logical_not(all, context)), context)).verdict() == Verdict::Proven);
    CHECK(value(numeric_equal(value(semantics::simplify(all, context)).expression(), zero, context)));
    CHECK(value(numeric_equal(value(semantics::simplify(any, context)).expression(), one, context)));
    const auto filtered = value(set_builder(x, domain, positive, context));
    const auto simplified = value(semantics::simplify(filtered, context));
    CHECK(simplified.expression().kind() == ExpressionKind::FiniteSet && simplified.expression().child_count() == 2);
    const auto empty = value(collections::finite_set({}, context));
    CHECK(value(relations::truth(value(quantifier(QuantifierType::ForAll, x, empty, zero, context)), context)).verdict() == Verdict::Proven);
    CHECK(value(relations::truth(value(quantifier(QuantifierType::Exists, x, empty, one, context)), context)).verdict() == Verdict::Disproven);
    const auto unknown = value(relations::relation(RelationOp::Greater, x, expr("a", context), context));
    CHECK(value(relations::truth(value(quantifier(QuantifierType::ForAll, x, domain, unknown, context)), context)).verdict() == Verdict::Undetermined);
    CHECK(!value(sets::normalize(value(set_builder(x, domain, unknown, context)), context)));
    Context limited(test::step_budget(1));
    const auto exhausted = relations::truth(all, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return true;
}

bool transforms() {
    Context context(test::aggregate_budget());
    const auto t = expr("t", context), s = expr("s", context), zero = expr("0", context);
    for (const auto type : {TransformType::Laplace, TransformType::InverseLaplace, TransformType::Fourier,
                           TransformType::InverseFourier, TransformType::ZTransform}) {
        const auto result = value(analysis::evaluate_transform(value(transform(type, t, s, zero, context)), context));
        CHECK(result && value(numeric_equal(result->value, zero, context)));
    }
    const auto held = value(transform(TransformType::Laplace, t, s, t, context));
    const auto result = value(analysis::evaluate_transform(held, context));
    CHECK(result && !result->region.empty());
    CHECK(value(semantics::simplify(held, context)).expression().kind() == ExpressionKind::Transform);
    const auto conditional = value(semantics::formal_simplify(held, context));
    CHECK(conditional.kind() == semantics::ResultKind::Conditional && !conditional.conditions().empty());
    const auto specialized = value(transform(TransformType::Laplace, t, expr("2", context), t, context));
    const auto computed = value(semantics::simplify(specialized, context));
    CHECK(computed.kind() == semantics::ResultKind::Value);
    const auto equivalent = value(semantics::equivalent(computed.expression(), expr("1/4", context), context));
    CHECK(equivalent.verdict() == Verdict::Proven && equivalent.conditions().empty());
    CHECK(roundtrip(specialized, context));
    const auto inverse = value(transform(TransformType::InverseLaplace, s, t, expr("1/s", context), context));
    const auto time = value(semantics::formal_simplify(inverse, context));
    CHECK(time.kind() == semantics::ResultKind::Conditional);
    CHECK(value(numeric_equal(time.expression(), expr("1", context), context)));
    bool causal = false;
    for (const auto &condition : time.conditions()) {
        CHECK(!has(value(free_variables(condition.subject, context)), s));
        if (condition.property == Property::Nonnegative && condition.truth && same_structure(condition.subject, t))
            causal = true;
    }
    CHECK(causal);
    return true;
}

bool binary_names() {
    Context context;
    const std::string name("x\0\"\\\n\xFF", 6);
    for (const auto domain : {SymbolDomain::Complex, SymbolDomain::Value}) {
        const auto variable = value(symbol(name, domain, context));
        CHECK(variable.symbol_name() == std::string_view(name));
        CHECK(roundtrip(variable, context));
    }
    const auto variable = value(symbol(name, context));
    const auto target = value(symbol("a b", context));
    CHECK(roundtrip(value(transform(TransformType::Laplace, variable, target, variable, context)), context));
    const auto domain = value(collections::finite_set({expr("1", context)}, context));
    const auto predicate = value(relations::relation(RelationOp::Equal, variable, variable, context));
    CHECK(roundtrip(value(set_builder(variable, domain, predicate, context)), context));
    CHECK(roundtrip(value(quantifier(QuantifierType::ForAll, variable, domain, predicate, context)), context));
    return true;
}
} // namespace
int unit_test_binding_graph(int, char **) {
    return construction() && general_values() && general_predicates() && scalar_predicates() &&
        scope_and_capture() && scoped_assumptions() && finite_evaluation() && transforms() && binary_names() ? 0 : 1;
}
