#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/sets.hpp>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using namespace lmcas::semantics;
using test::value;

Verdict property(const Expression &expression, Property requested, Context &context) {
    return value(query(expression, requested, context)).verdict();
}

bool scalar_properties() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto two = value(integer(2, context));
    CHECK(property(two, Property::Even, context) == Verdict::Proven);
    CHECK(property(two, Property::Odd, context) == Verdict::Disproven);
    CHECK(property(value(integer(-3, context)), Property::Odd, context) == Verdict::Proven);
    CHECK(property(value(import_binary64(1234567890123455.0, context)), Property::Odd, context) == Verdict::Proven);
    CHECK(property(value(divide(one, two, context)), Property::Even, context) == Verdict::Disproven);
    CHECK(property(x, Property::Bounded, context) == Verdict::Undetermined);
    CHECK(property(x, Property::Unbounded, context) == Verdict::Undetermined);
    CHECK(property(one, Property::Bounded, context) == Verdict::Proven);
    const auto finite = value(Assumptions::create({{x, Property::Finite}}, context));
    Context pointwise({}, {}, finite);
    CHECK(property(x, Property::Finite, pointwise) == Verdict::Proven);
    CHECK(property(x, Property::Bounded, pointwise) == Verdict::Undetermined);
    const auto finite_roundtrip = value(Assumptions::decode(value(finite->encode(context)), context));
    Context decoded_finite({}, {}, finite_roundtrip);
    CHECK(property(x, Property::Bounded, decoded_finite) == Verdict::Undetermined);
    const auto finite_unbounded = value(finite->with_facts({{x, Property::Unbounded}}, context));
    Context no_uniform_bound({}, {}, finite_unbounded);
    CHECK(property(x, Property::Finite, no_uniform_bound) == Verdict::Proven);
    CHECK(property(x, Property::Unbounded, no_uniform_bound) == Verdict::Proven);
    const auto self_interval = value(sets::interval(x, x, true, true, context));
    const auto self_membership = value(relations::membership(x, self_interval, context));
    const auto tautology = value(Assumptions::create({{self_membership, Property::Truth}}, context));
    Context self_bound({}, {}, tautology);
    CHECK(property(x, Property::Bounded, self_bound) == Verdict::Undetermined);
    const auto root = value(Assumptions::create({{x, Property::Even}, {x, Property::Bounded}}, context));
    Context even({}, {}, root);
    CHECK(property(x, Property::Integer, even) == Verdict::Proven);
    CHECK(property(x, Property::Odd, even) == Verdict::Disproven);
    CHECK(property(value(add(x, one, context)), Property::Odd, even) == Verdict::Proven);
    CHECK(property(value(multiply(x, two, context)), Property::Even, even) == Verdict::Proven);
    CHECK(property(x, Property::Unbounded, even) == Verdict::Disproven);
    const auto conflict = root->with_facts({{x, Property::Odd}}, context);
    CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
    const auto unbounded = root->with_facts({{x, Property::Unbounded}}, context);
    CHECK(!unbounded && unbounded.error().code == ErrorCode::ConflictingRules);
    auto child = value(root->push_scope(context));
    child = value(child->with_facts({{x, Property::Odd}, {x, Property::Unbounded}}, even));
    Context odd({}, {}, child);
    CHECK(property(x, Property::Odd, odd) == Verdict::Proven);
    CHECK(property(x, Property::Even, odd) == Verdict::Disproven);
    CHECK(property(x, Property::Bounded, odd) == Verdict::Disproven);
    CHECK(same_structure(*value(child->pop_scope(odd)), *root));
    const auto encoded = value(child->encode(context));
    CHECK(encoded.find("LMCAS-ASSUMPTIONS/2;") == 0);
    const auto restored = value(Assumptions::decode(encoded, even));
    CHECK(same_structure(*child, *restored));
    CHECK(structural_hash(*child) == structural_hash(*restored));
    CHECK(same_structure(*value(restored->pop_scope(context)), *root));
    auto old = encoded;
    old[18] = '1';
    CHECK(!Assumptions::decode(old, context));
    const auto isolated = value(Assumptions::empty(even));
    CHECK(isolated->facts().empty());
    const auto interval = value(sets::interval(zero, two, true, true, context));
    const auto member = value(relations::membership(x, interval, context));
    const auto bounded = value(Assumptions::create({{member, Property::Truth}}, context));
    Context range({}, {}, bounded);
    CHECK(property(x, Property::Bounded, range) == Verdict::Proven);
    CHECK(property(x, Property::Nonnegative, range) == Verdict::Proven);
    const auto separate = value(sets::interval(value(integer(3, context)), value(integer(4, context)), true, true, context));
    const auto outside = value(relations::membership(x, separate, context));
    const auto disjoint = bounded->with_facts({{outside, Property::Truth}}, context);
    CHECK(!disjoint && disjoint.error().code == ErrorCode::ConflictingRules);
    return true;
}

bool matrix_properties() {
    Context context;
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto minus = value(integer(-1, context));
    const auto negative = value(matrix(2, 2, {minus, zero, zero, minus}, context));
    const auto indefinite = value(matrix(2, 2, {minus, zero, zero, one}, context));
    const auto null = value(matrix(2, 2, {zero, zero, zero, zero}, context));
    CHECK(property(negative, Property::NegativeDefinite, context) == Verdict::Proven);
    CHECK(property(negative, Property::NegativeSemidefinite, context) == Verdict::Proven);
    CHECK(property(negative, Property::PositiveDefinite, context) == Verdict::Disproven);
    CHECK(property(indefinite, Property::Indefinite, context) == Verdict::Proven);
    CHECK(property(indefinite, Property::NegativeSemidefinite, context) == Verdict::Disproven);
    CHECK(property(null, Property::PositiveSemidefinite, context) == Verdict::Proven);
    CHECK(property(null, Property::NegativeSemidefinite, context) == Verdict::Proven);
    const auto a = value(symbol("a", context));
    const auto b = value(symbol("b", context));
    const auto matrix = value(lmcas::matrix(2, 2, {a, zero, zero, b}, context));
    for (const auto requested : {Property::NegativeDefinite, Property::NegativeSemidefinite, Property::Indefinite}) {
        const auto root = value(Assumptions::create({{matrix, requested}}, context));
        Context declared({}, {}, root);
        CHECK(property(matrix, requested, declared) == Verdict::Proven);
        const auto conflict = root->with_facts({{matrix, requested, false}}, context);
        CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
        auto child = value(root->push_scope(context));
        child = value(child->with_facts({{matrix, requested, false}}, context));
        Context denied({}, {}, child);
        CHECK(property(matrix, requested, denied) == Verdict::Disproven);
        CHECK(same_structure(*value(Assumptions::decode(value(child->encode(context)), context)), *child));
        CHECK(same_structure(*value(child->pop_scope(context)), *root));
    }
    const auto imaginary = value(complex(zero, one, context));
    const auto negative_imaginary = value(complex(zero, minus, context));
    const auto hermitian = value(lmcas::matrix(2, 2, {minus, imaginary, negative_imaginary, minus}, context));
    CHECK(property(hermitian, Property::NegativeSemidefinite, context) == Verdict::Proven);
    CHECK(property(hermitian, Property::NegativeDefinite, context) == Verdict::Disproven);
    return true;
}

bool functional_properties() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto y = value(symbol("y", context));
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto domain = value(sets::interval(zero, two, true, true, context));
    const auto smaller = value(sets::interval(zero, one, true, true, context));
    const auto positive = value(sets::interval(zero, two, false, true, context));
    const auto entire = value(sets::interval(value(infinity(InfinitySign::Negative, context)),
        value(infinity(InfinitySign::Positive, context)), false, false, context));
    const auto function = value(symbolic_function("f", 1, context));
    const auto fx = value(apply(function, {x}, context));
    const auto fy = value(apply(function, {y}, context));
    const auto scoped = [&](Expression body, Property requested, Expression interval) {
        return Condition{std::move(body), requested, true, FunctionalScope{x, std::move(interval)}};
    };
    CHECK(!query(fx, Property::Continuous, context));
    CHECK(value(query(scoped(x, Property::Continuous, entire), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(x, Property::Increasing, entire), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(x, Property::Bounded, domain), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(x, Property::Unbounded, entire), context)).verdict() == Verdict::Proven);
    const auto exp = value(apply(Function::Exp, x, context));
    const auto ln = value(apply(Function::Ln, x, context));
    const auto atan = value(apply(Function::Atan, x, context));
    CHECK(value(query(scoped(exp, Property::Differentiable, entire), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(exp, Property::Increasing, entire), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(atan, Property::Increasing, entire), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(ln, Property::Increasing, positive), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(ln, Property::Increasing, domain), context)).verdict() == Verdict::Undetermined);
    const auto arc = value(apply(Function::Asin, x, context));
    const auto radical = value(apply(Function::Sqrt, value(subtract(one, x, context)), context));
    const auto open = value(sets::interval(zero, one, false, false, context));
    for (const auto &body : {arc, radical}) {
        CHECK(value(query(scoped(body, Property::Continuous, smaller), context)).verdict() == Verdict::Proven);
        CHECK(value(query(scoped(body, Property::Differentiable, open), context)).verdict() == Verdict::Proven);
        CHECK(value(query(scoped(body, Property::Differentiable, smaller), context)).verdict() != Verdict::Proven);
    }
    CHECK(value(query(scoped(value(negate(exp, context)), Property::Decreasing, entire), context)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(one, Property::Increasing, domain), context)).verdict() == Verdict::Disproven);
    CHECK(value(query(scoped(one, Property::Nondecreasing, domain), context)).verdict() == Verdict::Proven);
    for (const auto requested : {Property::Continuous, Property::Differentiable, Property::Increasing,
         Property::Decreasing, Property::Nondecreasing, Property::Nonincreasing, Property::Bounded, Property::Unbounded}) {
        const auto condition = scoped(fx, requested, domain);
        const auto root = value(Assumptions::create({condition}, context));
        Context declared({}, {}, root);
        CHECK(value(query(condition, declared)).verdict() == Verdict::Proven);
        const auto alpha = Condition{fy, requested, true, FunctionalScope{y, domain}};
        CHECK(value(query(alpha, declared)).verdict() == Verdict::Proven);
        auto denied = condition;
        denied.truth = false;
        const auto conflict = root->with_facts({denied}, context);
        CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
        auto child = value(root->push_scope(context));
        child = value(child->with_facts({denied}, declared));
        Context inner({}, {}, child);
        CHECK(value(query(condition, inner)).verdict() == Verdict::Disproven);
        const auto restored = value(Assumptions::decode(value(child->encode(context)), declared));
        CHECK(same_structure(*restored, *child));
        CHECK(structural_hash(*restored) == structural_hash(*child));
        CHECK(same_structure(*value(restored->pop_scope(context)), *root));
    }
    const auto differentiable = scoped(fx, Property::Differentiable, domain);
    const auto narrower = scoped(fx, Property::Differentiable, smaller);
    CHECK(!same_structure(differentiable, narrower));
    CHECK(structural_hash(differentiable) != structural_hash(narrower));
    const auto rounded = value(multiply(value(import_binary64(2.0, context)), x, context));
    CHECK(value(query(scoped(rounded, Property::Continuous, domain), context)).verdict() == Verdict::Undetermined);
    const auto root = value(Assumptions::create({differentiable}, context));
    Context declared({}, {}, root);
    CHECK(value(query(scoped(fx, Property::Continuous, smaller), declared)).verdict() == Verdict::Proven);
    const auto increasing = value(Assumptions::create({scoped(fx, Property::Increasing, domain)}, context));
    Context monotone({}, {}, increasing);
    CHECK(value(query(scoped(fx, Property::Nondecreasing, smaller), monotone)).verdict() == Verdict::Proven);
    CHECK(value(query(scoped(fx, Property::Nonincreasing, domain), monotone)).verdict() == Verdict::Disproven);
    const auto clash = increasing->with_facts({scoped(fx, Property::Decreasing, domain)}, context);
    CHECK(!clash && clash.error().code == ErrorCode::ConflictingRules);
    const auto overlap = value(sets::interval(one, value(integer(3, context)), true, true, context));
    const auto overlap_clash = increasing->with_facts({scoped(fx, Property::Decreasing, overlap)}, context);
    CHECK(!overlap_clash && overlap_clash.error().code == ErrorCode::ConflictingRules);
    const auto singleton = value(sets::interval(one, one, true, true, context));
    CHECK(value(query(scoped(one, Property::Increasing, singleton), context)).verdict() == Verdict::Proven);
    const auto imaginary = value(complex(zero, one, context));
    CHECK(value(query(scoped(imaginary, Property::Nondecreasing, domain), context)).verdict() == Verdict::Disproven);
    const auto outer_interval = value(sets::interval(zero, x, true, true, context));
    const auto same_name = scoped(fx, Property::Differentiable, outer_interval);
    const auto outer_facts = value(Assumptions::create({same_name}, context));
    Context outer({}, {}, outer_facts);
    CHECK(value(query(same_name, outer)).verdict() == Verdict::Proven);
    const auto outer_roundtrip = value(Assumptions::decode(value(outer_facts->encode(context)), context));
    CHECK(same_structure(*outer_roundtrip, *outer_facts));
    const auto bound_identity = value(query(scoped(x, Property::Bounded, outer_interval), context));
    CHECK(bound_identity.verdict() == Verdict::Proven);
    CHECK(bound_identity.conditions().size() == 1);
    CHECK(bound_identity.conditions()[0].property == Property::Real);
    CHECK(same_structure(bound_identity.conditions()[0].subject, x));
    const auto invalid = Condition{fx, Property::Even, true, FunctionalScope{x, domain}};
    CHECK(!query(invalid, context));
    Budget budget;
    budget.max_output_nodes = 2;
    Context limited(budget);
    const auto query_exhausted = query(differentiable, limited);
    CHECK(!query_exhausted && query_exhausted.error().code == ErrorCode::ResourceLimit);
    const auto exhausted = Assumptions::create({differentiable}, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = query(differentiable, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return true;
}

bool square_content() {
    Context setup;
    const auto z = value(symbol("z", setup));
    const auto zero = value(integer(0, setup)), one = value(integer(1, setup));
    const auto minus_one = value(integer(-1, setup)), two = value(integer(2, setup));
    const auto facts = value(Assumptions::create({{z, Property::Finite}}, setup));
    for (const int n : {2, 3}) {
        const auto scale = value(integer(n, setup)), negative_scale = value(integer(-n, setup));
        struct Sample { Expression input, expected; };
        const Sample samples[] = {
            {zero, zero}, {one, value(complex(zero, scale, setup))}, {minus_one, scale},
            {value(complex(zero, two, setup)), value(complex(scale, negative_scale, setup))},
            {value(complex(zero, value(integer(-2, setup)), setup)), value(complex(scale, scale, setup))}
        };
        for (const bool outside : {false, true}) {
            Context context({}, {}, facts);
            const auto radicand = outside ?
                value(negate(value(multiply(value(integer(n * n, setup)), z, setup)), setup)) :
                value(multiply(value(integer(-n * n, setup)), z, setup));
            const auto source = value(apply(Function::Sqrt, radicand, setup));
            const auto reduced = value(simplify(source, context));
            CHECK(reduced.conditions().empty());
            const auto graph = value(multiply(value(divide(minus_one, scale, setup)), reduced.expression(), setup));
            const auto relation = value(add(value(power(graph, two, setup)), z, setup));
            const auto identity = value(equivalent(relation, zero, context));
            CHECK(identity.verdict() == Verdict::Proven && identity.conditions().empty());
            for (const auto &sample : samples) {
                const auto actual = value(substitute(reduced.expression(),
                    value(rule(z, sample.input, context)), context));
                const auto proof = value(equivalent(actual, sample.expected, context));
                CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
            }
        }
    }
    return true;
}

bool bound_enclosures() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto number = [&](std::int64_t n) { return value(integer(n, context)); };
    const auto ix = value(sets::interval(number(-2), number(3), true, true, context));
    const auto iy = value(sets::interval(number(4), number(5), true, true, context));
    const auto assumptions = value(Assumptions::create({
        {value(relations::membership(x, ix, context)), Property::Truth},
        {value(relations::membership(y, iy, context)), Property::Truth}}, context));
    Context ranged({}, {}, assumptions);
    const auto check = [&](const Expression &expression, const Expression &lower, const Expression &upper) {
        const auto enclosure = value(bounds(expression, ranged));
        return enclosure && enclosure->kind() == ExpressionKind::Interval &&
            value(numeric_compare(value(enclosure->child(0)), lower, context)) == 0 &&
            value(numeric_compare(value(enclosure->child(1)), upper, context)) == 0;
    };
    CHECK(check(x, number(-2), number(3)));
    CHECK(check(value(add(x, y, context)), number(2), number(8)));
    CHECK(check(value(multiply(x, y, context)), number(-10), number(15)));
    CHECK(check(value(divide(x, y, context)), value(divide(number(-1), number(2), context)),
        value(divide(number(3), number(4), context))));
    CHECK(check(value(power(x, number(2), context)), number(0), number(9)));
    CHECK(check(value(power(x, number(3), context)), number(-8), number(27)));
    CHECK(check(value(power(y, number(-1), context)), value(divide(number(1), number(5), context)),
        value(divide(number(1), number(4), context))));
    CHECK(check(value(apply(Function::Sin, x, context)), number(-1), number(1)));
    CHECK(check(value(apply(Function::Cos, x, context)), number(-1), number(1)));
    const auto atan = value(bounds(value(apply(Function::Atan, x, context)), ranged));
    CHECK(atan);
    CHECK(same_structure(value(atan->child(0)), value(apply(Function::Atan, number(-2), context))));
    CHECK(same_structure(value(atan->child(1)), value(apply(Function::Atan, number(3), context))));
    const auto unqualified = value(Assumptions::create({{x, Property::Real}, {x, Property::Bounded}}, context));
    Context declared({}, {}, unqualified);
    CHECK(!value(bounds(x, declared)));
    CHECK(!value(bounds(value(divide(number(1), x, context)), ranged)));
    return true;
}


bool ordered_domains() {
    Context setup;
    const auto a = value(symbol("a", setup)), y = value(symbol("y", setup));
    const auto zero = value(integer(0, setup));
    for (const auto &x : {a, value(add(a, value(integer(1, setup)), setup))}) {
        const auto ratio = value(divide(x, x, setup));
        const auto below_zero = value(relations::relation(RelationOp::LessEqual, y, zero, setup));
        const auto ordered = [&](RelationOp order) {
            return value(Assumptions::create({{a, Property::Real}, {y, Property::Real},
                {value(relations::relation(order, x, y, setup)), Property::Truth},
                {below_zero, Property::Truth}}, setup));
        };
        Context negative({}, {}, ordered(RelationOp::Less));
        for (const auto requested : {Property::Defined, Property::Finite, Property::Real}) {
            const auto proof = value(query(ratio, requested, negative));
            CHECK(proof.verdict() == Verdict::Proven);
            CHECK(proof.conditions().empty());
        }
        const auto weak = ordered(RelationOp::LessEqual);
        Context nonpositive({}, {}, weak);
        for (const auto requested : {Property::Defined, Property::Finite})
            CHECK(property(ratio, requested, nonpositive) == Verdict::Undetermined);
        const auto squeezed = value(weak->with_facts(
            {{value(relations::relation(RelationOp::GreaterEqual, x, zero, setup)), Property::Truth}}, setup));
        Context at_zero({}, {}, squeezed);
        CHECK(property(ratio, Property::Defined, at_zero) == Verdict::Disproven);
        const auto finite = query(ratio, Property::Finite, at_zero);
        CHECK(!finite && finite.error().code == ErrorCode::Domain);
        const auto normalized = simplify(ratio, at_zero);
        CHECK(!normalized && normalized.error().code == ErrorCode::Domain);
    }
    const auto shifted = value(add(value(integer(9, setup)), a, setup));
    const auto scaled = value(add(value(multiply(value(integer(2, setup)), a, setup)),
        value(integer(18, setup)), setup));
    for (const auto sign : {Property::Positive, Property::Nonnegative, Property::Negative, Property::Nonpositive}) {
        const auto facts = value(Assumptions::create({{a, Property::Real}, {scaled, sign}}, setup));
        Context context({}, {}, facts);
        CHECK(property(shifted, sign, context) == Verdict::Proven);
        if (sign == Property::Nonnegative || sign == Property::Nonpositive)
            CHECK(property(shifted, Property::Nonzero, context) == Verdict::Undetermined);
    }
    const auto reversed = value(multiply(value(integer(-1, setup)), scaled, setup));
    const auto facts = value(Assumptions::create({{a, Property::Real}, {reversed, Property::Nonnegative}}, setup));
    Context nonpositive({}, {}, facts);
    CHECK(property(shifted, Property::Nonpositive, nonpositive) == Verdict::Proven);
    CHECK(property(shifted, Property::Nonzero, nonpositive) == Verdict::Undetermined);
    const auto forward = value(subtract(a, y, setup)), backward = value(subtract(y, a, setup));
    for (const auto sign : {Property::Positive, Property::Nonnegative}) {
        const auto ordered = value(Assumptions::create(
            {{a, Property::Real}, {y, Property::Real}, {forward, sign}}, setup));
        Context context({}, {}, ordered);
        CHECK(property(backward, sign == Property::Positive ? Property::Negative : Property::Nonpositive,
            context) == Verdict::Proven);
        if (sign == Property::Nonnegative)
            CHECK(property(backward, Property::Nonzero, context) == Verdict::Undetermined);
    }
    const auto square = value(multiply(forward, forward, setup));
    const auto radicand = value(subtract(square, a, setup));
    const auto scaled_radicand = value(negate(value(multiply(value(integer(4, setup)),
        value(subtract(a, square, setup)), setup)), setup));
    const auto root_facts = value(Assumptions::create(
        {{a, Property::Real}, {y, Property::Real}, {scaled_radicand, Property::Nonnegative}}, setup));
    Context root_context({}, {}, root_facts);
    CHECK(property(radicand, Property::Nonnegative, root_context) == Verdict::Proven);
    const auto nested = value(add(value(negate(value(subtract(a, square, setup)), setup)), a, setup));
    Context axes({}, {}, value(Assumptions::create({{a, Property::Real}, {y, Property::Real}}, setup)));
    const auto reduced = value(semantics::simplify(value(apply(Function::Sqrt, nested, setup)), axes));
    CHECK(reduced.conditions().empty());
    CHECK(property(reduced.expression(), Property::Real, axes) == Verdict::Proven);
    return true;
}

bool relational_domains() {
    Context setup;
    const auto x = value(symbol("x", setup)), y = value(symbol("y", setup));
    const auto zero = value(integer(0, setup));
    const auto logarithm = value(apply(Function::Ln, x, setup));
    const auto squeezed = value(Assumptions::create({{x, Property::Nonpositive}, {y, Property::Zero},
        {value(relations::relation(RelationOp::GreaterEqual, x, y, setup)), Property::Truth}}, setup));
    Context at_zero({}, {}, squeezed);
    CHECK(property(logarithm, Property::Defined, at_zero) == Verdict::Disproven);
    for (const auto requested : {Property::Real, Property::Finite, Property::Nonzero}) {
        const auto proof = query(logarithm, requested, at_zero);
        CHECK(!proof && proof.error().code == ErrorCode::Domain);
    }
    const auto invalid = simplify(logarithm, at_zero);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);

    const auto endpoint = value(infinity(InfinitySign::Positive, setup));
    const auto product = value(multiply(endpoint, x, setup));
    const auto ordered = value(Assumptions::create({{x, Property::Real}, {x, Property::Nonzero},
        {value(relations::relation(RelationOp::Greater, product, zero, setup)), Property::Truth}}, setup));
    Context positive({}, {}, ordered);
    const auto answer = value(simplify(product, positive));
    CHECK(answer.kind() == ResultKind::Value && answer.conditions().empty());
    CHECK(answer.expression().number_properties());
    CHECK(value(numeric_compare(answer.expression(), endpoint, positive)) == 0);
    return true;
}

bool conditioned_proofs() {
    Context setup;
    const auto x = value(symbol("x", setup)), a = value(symbol("a", setup));
    const auto zero = value(integer(0, setup)), one = value(integer(1, setup));
    const auto ratio = value(formal_simplify(value(divide(a, a, setup)), setup));
    CHECK(ratio.conditions().size() == 1 && same_structure(ratio.expression(), one));
    const auto positive = value(query(ratio.expression(), Property::Positive, setup));
    const auto negative = value(query(ratio.expression(), Property::Negative, setup));
    CHECK(value(conditioned(positive, ratio.conditions(), setup)).verdict() == Verdict::Undetermined);
    CHECK(value(conditioned(negative, ratio.conditions(), setup)).verdict() == Verdict::Undetermined);

    const auto nonzero = value(Assumptions::create({{a, Property::Positive}}, setup));
    const auto shadow = value(value(nonzero->push_scope(setup))->with_facts({{a, Property::Zero}}, setup));
    const auto saved = value(Assumptions::decode(value(shadow->encode(setup)), setup));
    Context excluded({}, {}, saved);
    CHECK(value(check_conditions(ratio.conditions(), excluded)) == Verdict::Disproven);
    CHECK(value(conditioned(positive, ratio.conditions(), excluded)).verdict() == Verdict::Undetermined);
    Context restored({}, {}, value(saved->pop_scope(setup)));
    CHECK(value(conditioned(positive, ratio.conditions(), restored)).verdict() == Verdict::Proven);
    CHECK(value(conditioned(negative, ratio.conditions(), restored)).verdict() == Verdict::Disproven);

    const auto interval = value(sets::interval(zero, a, true, true, setup));
    const Condition bounded{x, Property::Bounded, true, FunctionalScope{x, interval}};
    const auto proof = value(query(bounded, setup));
    CHECK(proof.verdict() == Verdict::Proven && !proof.conditions().empty());
    CHECK(value(resolve(proof, setup)) == Verdict::Undetermined);
    CHECK(value(resolve(proof, restored)) == Verdict::Proven);
    CHECK(value(conditioned(positive, {bounded}, setup)).verdict() == Verdict::Undetermined);
    CHECK(value(conditioned(positive, {bounded}, restored)).verdict() == Verdict::Proven);
    const auto guarded = value(conditioned(proof, {{one, Property::Positive}}, setup));
    CHECK(guarded.verdict() == Verdict::Proven && value(resolve(guarded, setup)) == Verdict::Undetermined);

    Budget budget;
    budget.max_depth = 0;
    Context limited(budget);
    CHECK(test::fails(resolve(proof, limited), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(test::fails(conditioned(positive, ratio.conditions(), cancelled), ErrorCode::Cancelled));
    CHECK(test::fails(resolve(negative, cancelled), ErrorCode::Cancelled));
    return true;
}

bool incremental_assumptions() {
    Context setup;
    const auto x = value(symbol("x", setup)), y = value(symbol("y", setup));
    const auto zero = value(integer(0, setup));
    const auto premise = value(relations::relation(RelationOp::Greater, x, zero, setup));
    const auto conclusion = value(relations::relation(RelationOp::Greater, y, zero, setup));
    const auto implication = value(relations::logical_implies(premise, conclusion, setup));
    const auto root = value(Assumptions::create(
        {{x, Property::Real}, {y, Property::Real}, {implication, Property::Truth}}, setup));
    const auto child = value(root->with_facts({{x, Property::Positive}}, setup));
    Context positive({}, {}, child);
    CHECK(property(y, Property::Positive, positive) == Verdict::Proven);
    const auto conflict = child->with_facts({{y, Property::Nonpositive}}, setup);
    CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
    const auto shadow = value(value(child->push_scope(setup))->with_facts({{x, Property::Negative}}, setup));
    Context negative({}, {}, shadow);
    CHECK(property(y, Property::Positive, negative) == Verdict::Undetermined);
    Context restored({}, {}, value(shadow->pop_scope(setup)));
    CHECK(property(y, Property::Positive, restored) == Verdict::Proven);
    Context original({}, {}, root);
    CHECK(property(y, Property::Positive, original) == Verdict::Undetermined);

    const auto equality = value(relations::relation(RelationOp::Equal, x, y, setup));
    const auto equal = value(Assumptions::create({{equality, Property::Truth}}, setup));
    const auto odd = value(equal->with_facts({{y, Property::Odd}}, setup));
    Context constrained({}, {}, odd);
    CHECK(property(x, Property::Odd, constrained) == Verdict::Proven);
    const auto incompatible = Assumptions::create({{x, Property::Even}}, constrained);
    CHECK(!incompatible && incompatible.error().code == ErrorCode::ConflictingRules);
    const auto invalid = value(Assumptions::create({{x, Property::Rational, false}}, setup))
        ->with_facts({{x, Property::Integer}}, setup);
    CHECK(!invalid && invalid.error().code == ErrorCode::ConflictingRules);
    return true;
}

bool scoped_relations() {
    Context setup;
    const auto x = value(symbol("x", setup)), y = value(symbol("y", setup));
    const auto a = value(symbol("a", setup)), zero = value(integer(0, setup));
    const auto one = value(integer(1, setup)), two = value(integer(2, setup));
    const auto relation = [&](RelationOp op, Expression left, Expression right) {
        return Condition{value(relations::relation(op, left, right, setup)), Property::Truth};
    };
    const auto positive = relation(RelationOp::Greater, x, zero);
    const auto base = value(Assumptions::create({positive}, setup));
    const auto pushed = value(base->push_scope(setup));
    for (const auto &order : {relation(RelationOp::Greater, x, y), relation(RelationOp::Less, y, x)}) {
        const auto child = value(pushed->with_facts({order}, setup));
        const auto saved = value(Assumptions::decode(value(child->encode(setup)), setup));
        Context local({}, {}, saved);
        CHECK(property(x, Property::Positive, local) == Verdict::Proven);
        CHECK(property(value(subtract(x, y, setup)), Property::Positive, local) == Verdict::Proven);
        CHECK(same_structure(*value(saved->pop_scope(setup)), *base));
        const auto nested = value(saved->push_scope(setup));
        CHECK(test::fails(nested->with_facts({relation(RelationOp::LessEqual, x, y)}, setup),
            ErrorCode::ConflictingRules));
    }
    CHECK(test::fails(pushed->with_facts({{x, Property::Negative}}, setup), ErrorCode::ConflictingRules));
    CHECK(test::fails(pushed->with_facts({relation(RelationOp::GreaterEqual, zero, x)}, setup),
        ErrorCode::ConflictingRules));
    const auto sign = value(Assumptions::create({{x, Property::Positive}}, setup));
    Context inherited({}, {}, value(sign->push_scope(setup)));
    CHECK(test::fails(Assumptions::create({{x, Property::Negative}}, inherited), ErrorCode::ConflictingRules));

    const auto implication = value(relations::logical_implies(positive.subject,
        relation(RelationOp::Greater, y, zero).subject, setup));
    const auto chain = value(Assumptions::create({positive, {implication, Property::Truth},
        {a, Property::Positive}}, setup));
    Context implied({}, {}, chain);
    const auto magnitude = value(apply(Function::Abs, y, setup));
    const auto reduced = value(retain_assumptions(magnitude, value(calculus::evaluate_real(magnitude, implied)), implied));
    CHECK(same_structure(reduced.expression(), y) && reduced.conditions().size() == 2);
    CHECK(same_structure(reduced.conditions()[0], positive));
    CHECK(same_structure(reduced.conditions()[1].subject, implication));
    const auto outside = value(rule(x, zero, setup));
    CHECK(test::fails(specialize_conditions(reduced.conditions(), outside, setup), ErrorCode::Domain));

    const auto difference = value(subtract(x, a, setup));
    const auto radical = value(apply(Function::Sqrt, value(power(difference, two, setup)), setup));
    const auto inside = value(rule(x, two, setup));
    const auto shift = value(rule(a, one, setup));
    for (const auto &order : {relation(RelationOp::Greater, x, a), relation(RelationOp::Less, a, x)}) {
        const auto facts = value(Assumptions::create({order, {y, Property::Negative}}, setup));
        Context local({}, {}, facts);
        const auto answer = value(retain_assumptions(radical, value(calculus::evaluate_real(radical, local)), local));
        CHECK(answer.kind() == ResultKind::Conditional);
        CHECK(answer.conditions().size() == 1 && same_structure(answer.conditions()[0], order));
        CHECK(value(equivalent(answer.expression(), difference, setup)).verdict() == Verdict::Proven);
        CHECK(test::fails(specialize_conditions(answer.conditions(), {outside, shift}, setup), ErrorCode::Domain));
        CHECK(value(specialize_conditions(answer.conditions(), {inside, shift}, setup)).empty());
        const auto partial = value(specialize_conditions(answer.conditions(), shift, setup));
        CHECK(partial.size() == 1 && test::fails(specialize_conditions(partial, outside, setup), ErrorCode::Domain));
        const auto request = value(integral(x, {x, zero, one}, setup));
        const auto area = value(retain_assumptions(request, value(calculus::evaluate_real(request, local)), local));
        CHECK(area.kind() == ResultKind::Value && area.conditions().empty());
        CHECK(value(numeric_compare(area.expression(), value(divide(one, two, setup)), setup)) == 0);
    }
    return true;
}

bool product_factors() {
    Context setup;
    const auto x = value(symbol("x", setup)), y = value(symbol("y", setup));
    const auto product = value(multiply(x, y, setup));
    for (const auto requested : {Property::Positive, Property::Negative, Property::Nonzero,
            Property::Nonnegative, Property::Nonpositive, Property::Zero}) {
        const auto facts = value(Assumptions::create(
            {{x, Property::Real}, {y, Property::Real}, {product, requested}}, setup));
        Context context({}, {}, facts);
        const auto expected = requested == Property::Positive || requested == Property::Negative ||
            requested == Property::Nonzero ? Verdict::Proven : Verdict::Undetermined;
        for (const auto *factor : {&x, &y}) {
            const auto proof = value(query(*factor, Property::Nonzero, context));
            CHECK(proof.verdict() == expected);
            if (expected == Verdict::Proven) CHECK(proof.conditions().empty());
        }
    }
    return true;
}

bool names() {
    for (int index = static_cast<int>(Property::Defined); index <= static_cast<int>(Property::Indefinite); ++index) {
        const auto property = static_cast<Property>(index);
        CHECK(!property_name(property).empty());
        CHECK(property_from_name(property_name(property)) == property);
    }
    CHECK(property_name(Property::PositiveDefinite) == "PositiveDefinite");
    CHECK(property_from_name("positive_definite") == Property::PositiveDefinite);
    CHECK(property_from_name("NonDecreasing") == Property::Nondecreasing);
    CHECK(property_from_name("positive_int") == Property::PositiveInteger);
    CHECK(!property_from_name("unknown"));
    CHECK(property_name(static_cast<Property>(-1)).empty());
    return true;
}
}

int properties_test_assumption_properties(int, char **) {
    return scalar_properties() && matrix_properties() && functional_properties() &&
        square_content() && bound_enclosures() && ordered_domains() && relational_domains() &&
        conditioned_proofs() && incremental_assumptions() && scoped_relations() && product_factors() && names() ? 0 : 1;
}
