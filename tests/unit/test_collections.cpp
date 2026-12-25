#include <lmcas/collections.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <string>

#include "support/check_status.hpp"
#include "support/outcome.hpp"

int unit_test_collections(int, char **) {
    using namespace lmcas;
    namespace sets = collections;
    Context context;
    const auto one = test::value(integer(1, context)), two = test::value(integer(2, context)), three = test::value(integer(3, context));
    const auto empty = test::value(sets::finite_set({}, context));
    const auto a = test::value(sets::finite_set({two, one, two}, context));
    const auto b = test::value(sets::finite_set({three, two}, context));
    const auto reordered = test::value(sets::finite_set({one, two}, context));
    CHECK(a.kind() == ExpressionKind::FiniteSet && a.shape().value().kind == ShapeKind::Set);
    CHECK(a.child_count() == 2 && empty.child_count() == 0);
    CHECK(same_structure(a, reordered) && structural_hash(a) == structural_hash(reordered));
    CHECK(test::value(sets::contains(a, one, context)) && !test::value(sets::contains(a, three, context)));
    CHECK(test::value(sets::subset(empty, a, context)) && !test::value(sets::subset(a, b, context)));
    const auto united = test::value(sets::unite(a, b, context));
    CHECK(same_structure(united, test::value(sets::finite_set({one, two, three}, context))));
    CHECK(same_structure(test::value(sets::intersect(a, b, context)), test::value(sets::finite_set({two}, context))));
    CHECK(same_structure(test::value(sets::difference(a, b, context)), test::value(sets::finite_set({one}, context))));
    CHECK(same_structure(test::value(sets::symmetric_difference(a, b, context)), test::value(sets::finite_set({one, three}, context))));
    CHECK(same_structure(test::value(sets::unite(a, empty, context)), a));
    CHECK(same_structure(test::value(sets::unite(empty, a, context)), a));
    CHECK(same_structure(test::value(sets::intersect(a, empty, context)), empty));
    CHECK(same_structure(test::value(sets::difference(a, empty, context)), a));
    CHECK(same_structure(test::value(sets::difference(a, a, context)), empty));
    CHECK(same_structure(test::value(sets::symmetric_difference(a, a, context)), empty));
    CHECK(test::value(sets::subset(a, united, context)));

    const auto half = test::value(parse("1/2", context));
    const auto near_half = test::value(approximate(half, 15, context));
    const auto mixed = test::value(sets::finite_set({half, near_half, half}, context));
    CHECK(mixed.child_count() == 2);
    CHECK(test::value(numeric_equal(half, near_half, context)));
    const auto remaining = test::value(sets::difference(mixed, test::value(sets::finite_set({half}, context)), context));
    CHECK(remaining.child_count() == 1 && same_structure(test::value(remaining.child(0)), near_half));
    const auto exact_zero = test::value(integer(0, context));
    const auto positive_zero = test::value(import_binary64(0.0, context));
    const auto negative_zero = test::value(import_binary64(-0.0, context));
    const auto short_zero = test::value(approximate(exact_zero, 5, context));
    const auto zeros = test::value(sets::finite_set({exact_zero, positive_zero, negative_zero, short_zero, positive_zero}, context));
    CHECK(zeros.child_count() == 4);
    CHECK(test::value(sets::contains(zeros, negative_zero, context)));
    CHECK(test::value(sets::finite_set({one, test::value(exact("1.00", context))}, context)).child_count() == 1);

    // These distinct identifiers also exercise equal-hash keys with the current graph hash.
    const auto ay = test::value(symbol("Ay", context)), da = test::value(symbol("DA", context));
    const auto collision = test::value(sets::finite_set({ay, da, ay}, context));
    const auto reverse = test::value(sets::finite_set({da, ay}, context));
    CHECK(collision.child_count() == 2 && same_structure(collision, reverse));
    CHECK(test::value(sets::contains(collision, ay, context)) && test::value(sets::contains(collision, da, context)));
    CHECK(same_structure(test::value(sets::difference(collision, test::value(sets::finite_set({ay}, context)), context)),
                         test::value(sets::finite_set({da}, context))));
    const auto fa = test::value(parse("sin(Ay)", context)), fb = test::value(parse("sin(DA)", context));
    CHECK(same_structure(test::value(sets::finite_set({fa, fb}, context)), test::value(sets::finite_set({fb, fa}, context))));

    const auto x = test::value(symbol("x", context)), y = test::value(symbol("y", context));
    const auto symbolic = test::value(sets::finite_set({x, y}, context));
    const auto replaced = test::value(substitute(symbolic, test::value(rule(x, y, context)), context));
    CHECK(replaced.kind() == ExpressionKind::FiniteSet && replaced.child_count() == 1);
    CHECK(test::value(sets::contains(replaced, y, context)));
    const auto reduced = test::value(semantics::simplify(test::value(parse("finite_set(x+0,x)", context)), context));
    CHECK(same_structure(reduced.expression(), test::value(sets::finite_set({x}, context))));
    CHECK(test::value(free_variables(symbolic, context)).size() == 2);
    const auto nested = test::value(sets::finite_set({symbolic, empty, test::value(parse("matrix(1,2,1,2)", context))}, context));
    CHECK(nested.child_count() == 3 && test::value(sets::contains(nested, symbolic, context)));
    auto copy = test::value(nested.child(0));
    copy = three;
    CHECK(test::value(sets::contains(nested, symbolic, context)));
    CHECK(test::value(semantics::query(nested, semantics::Property::Defined, context)).verdict() == semantics::Verdict::Proven);
    auto scalar_property = semantics::query(a, semantics::Property::Integer, context);
    CHECK(!scalar_property && scalar_property.error().code == ErrorCode::InvalidArgument);
    CHECK(!add(a, b, context) && !subtract(a, b, context) && !multiply(one, a, context));
    CHECK(!divide(a, two, context) && !power(a, two, context) && !negate(a, context));
    CHECK(!parse("sin(finite_set(1))", context));

    const auto close = test::value(parse("finite_set(1.11,1.12)", context));
    const auto rounded = test::value(approximate(close, 1, context));
    CHECK(rounded.kind() == ExpressionKind::FiniteSet && rounded.child_count() == 1);
    CHECK(same_structure(test::value(rounded.child(0)), test::value(approximate(one, 1, context))));
    CHECK(same_structure(test::value(parse("round_result(finite_set(1.11,1.12),1)", context)), rounded));
    for (const auto &value : {empty, a, zeros, collision, nested, rounded}) {
        const auto encoded = test::value(encode(value, context));
        const auto decoded = test::value(decode(encoded, context));
        CHECK(decoded.kind() == ExpressionKind::FiniteSet && same_structure(value, decoded));
        (void)test::value(display(value, context));
        CHECK(test::value(encode(value, context)) == encoded);
    }
    for (const auto &value : {empty, a, collision, nested}) {
        const auto parsed = test::value(parse(test::value(display(value, context)), context));
        CHECK(same_structure(value, parsed));
    }

    Budget nodes;
    nodes.max_output_nodes = 2;
    Context small(nodes);
    CHECK(test::value(sets::finite_set({one, one, one}, small)).child_count() == 1);
    auto too_wide = sets::finite_set({one, two}, small);
    CHECK(!too_wide && too_wide.error().code == ErrorCode::ResourceLimit);
    Budget depth;
    depth.max_depth = 1;
    Context shallow(depth);
    CHECK(sets::finite_set({}, shallow));
    auto too_deep = sets::finite_set({one}, shallow);
    CHECK(!too_deep && too_deep.error().code == ErrorCode::ResourceLimit);
    Budget work;
    work.max_steps = 0;
    Context exhausted(work);
    auto limited = sets::contains(empty, one, exhausted);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto stopped = sets::subset(empty, a, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const std::string large_digits(1000, '7');
    const auto large_a = test::value(exact(large_digits, context)), large_b = test::value(exact(large_digits, context));
    work.max_steps = 100;
    Context bounded(work);
    auto scanning = sets::finite_set({large_a, large_b}, bounded);
    CHECK(!scanning && scanning.error().code == ErrorCode::ResourceLimit);
    CHECK(test::value(sets::finite_set({large_a, large_b}, context)).child_count() == 1);
    auto moved = one;
    const auto saved = std::move(moved);
    auto invalid = sets::finite_set({saved, moved}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(!sets::contains(a, moved, context) && !sets::subset(one, a, context));
    CHECK(test::value(sets::contains(a, saved, context)));
    return 0;
}
