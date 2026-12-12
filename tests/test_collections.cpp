#include <lmcas/collections.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdlib>
#include <string>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

namespace {
template<class T> T take(lmcas::Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}
}

int main() {
    using namespace lmcas;
    namespace sets = collections;
    Context context;
    const auto one = take(integer(1, context)), two = take(integer(2, context)), three = take(integer(3, context));
    const auto empty = take(sets::finite_set({}, context));
    const auto a = take(sets::finite_set({two, one, two}, context));
    const auto b = take(sets::finite_set({three, two}, context));
    const auto reordered = take(sets::finite_set({one, two}, context));
    CHECK(a.kind() == ExpressionKind::FiniteSet && a.shape().value().kind == ShapeKind::Set);
    CHECK(a.child_count() == 2 && empty.child_count() == 0);
    CHECK(same_structure(a, reordered) && structural_hash(a) == structural_hash(reordered));
    CHECK(take(sets::contains(a, one, context)) && !take(sets::contains(a, three, context)));
    CHECK(take(sets::subset(empty, a, context)) && !take(sets::subset(a, b, context)));
    const auto united = take(sets::unite(a, b, context));
    CHECK(same_structure(united, take(sets::finite_set({one, two, three}, context))));
    CHECK(same_structure(take(sets::intersect(a, b, context)), take(sets::finite_set({two}, context))));
    CHECK(same_structure(take(sets::difference(a, b, context)), take(sets::finite_set({one}, context))));
    CHECK(same_structure(take(sets::symmetric_difference(a, b, context)), take(sets::finite_set({one, three}, context))));
    CHECK(same_structure(take(sets::unite(a, empty, context)), a));
    CHECK(same_structure(take(sets::unite(empty, a, context)), a));
    CHECK(same_structure(take(sets::intersect(a, empty, context)), empty));
    CHECK(same_structure(take(sets::difference(a, empty, context)), a));
    CHECK(same_structure(take(sets::difference(a, a, context)), empty));
    CHECK(same_structure(take(sets::symmetric_difference(a, a, context)), empty));
    CHECK(take(sets::subset(a, united, context)));

    const auto half = take(parse("1/2", context));
    const auto near_half = take(approximate(half, 15, context));
    const auto mixed = take(sets::finite_set({half, near_half, half}, context));
    CHECK(mixed.child_count() == 2);
    CHECK(take(numeric_equal(half, near_half, context)));
    const auto remaining = take(sets::difference(mixed, take(sets::finite_set({half}, context)), context));
    CHECK(remaining.child_count() == 1 && same_structure(take(remaining.child(0)), near_half));
    const auto exact_zero = take(integer(0, context));
    const auto positive_zero = take(import_binary64(0.0, context));
    const auto negative_zero = take(import_binary64(-0.0, context));
    const auto short_zero = take(approximate(exact_zero, 5, context));
    const auto zeros = take(sets::finite_set({exact_zero, positive_zero, negative_zero, short_zero, positive_zero}, context));
    CHECK(zeros.child_count() == 4);
    CHECK(take(sets::contains(zeros, negative_zero, context)));
    CHECK(take(sets::finite_set({one, take(exact("1.00", context))}, context)).child_count() == 1);

    // These distinct identifiers also exercise equal-hash keys with the current graph hash.
    const auto ay = take(symbol("Ay", context)), da = take(symbol("DA", context));
    const auto collision = take(sets::finite_set({ay, da, ay}, context));
    const auto reverse = take(sets::finite_set({da, ay}, context));
    CHECK(collision.child_count() == 2 && same_structure(collision, reverse));
    CHECK(take(sets::contains(collision, ay, context)) && take(sets::contains(collision, da, context)));
    CHECK(same_structure(take(sets::difference(collision, take(sets::finite_set({ay}, context)), context)),
                         take(sets::finite_set({da}, context))));
    const auto fa = take(parse("sin(Ay)", context)), fb = take(parse("sin(DA)", context));
    CHECK(same_structure(take(sets::finite_set({fa, fb}, context)), take(sets::finite_set({fb, fa}, context))));

    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const auto symbolic = take(sets::finite_set({x, y}, context));
    const auto replaced = take(substitute(symbolic, take(rule(x, y, context)), context));
    CHECK(replaced.kind() == ExpressionKind::FiniteSet && replaced.child_count() == 1);
    CHECK(take(sets::contains(replaced, y, context)));
    const auto reduced = take(semantics::simplify(take(parse("finite_set(x+0,x)", context)), context));
    CHECK(same_structure(reduced.expression(), take(sets::finite_set({x}, context))));
    CHECK(take(free_variables(symbolic, context)).size() == 2);
    const auto nested = take(sets::finite_set({symbolic, empty, take(parse("matrix(1,2,1,2)", context))}, context));
    CHECK(nested.child_count() == 3 && take(sets::contains(nested, symbolic, context)));
    auto copy = take(nested.child(0));
    copy = three;
    CHECK(take(sets::contains(nested, symbolic, context)));
    CHECK(take(semantics::query(nested, semantics::Property::Defined, context)).verdict() == semantics::Verdict::Proven);
    auto scalar_property = semantics::query(a, semantics::Property::Integer, context);
    CHECK(!scalar_property && scalar_property.error().code == ErrorCode::InvalidArgument);
    CHECK(!add(a, b, context) && !subtract(a, b, context) && !multiply(one, a, context));
    CHECK(!divide(a, two, context) && !power(a, two, context) && !negate(a, context));
    CHECK(!parse("sin(finite_set(1))", context));

    const auto close = take(parse("finite_set(1.11,1.12)", context));
    const auto rounded = take(approximate(close, 1, context));
    CHECK(rounded.kind() == ExpressionKind::FiniteSet && rounded.child_count() == 1);
    CHECK(same_structure(take(rounded.child(0)), take(approximate(one, 1, context))));
    CHECK(same_structure(take(parse("round_result(finite_set(1.11,1.12),1)", context)), rounded));
    for (const auto &value : {empty, a, zeros, collision, nested, rounded}) {
        const auto encoded = take(encode(value, context));
        const auto decoded = take(decode(encoded, context));
        CHECK(decoded.kind() == ExpressionKind::FiniteSet && same_structure(value, decoded));
        (void)take(display(value, context));
        CHECK(take(encode(value, context)) == encoded);
    }
    for (const auto &value : {empty, a, collision, nested}) {
        const auto parsed = take(parse(take(display(value, context)), context));
        CHECK(same_structure(value, parsed));
    }

    Budget nodes;
    nodes.max_output_nodes = 2;
    Context small(nodes);
    CHECK(take(sets::finite_set({one, one, one}, small)).child_count() == 1);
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
    const auto large_a = take(exact(large_digits, context)), large_b = take(exact(large_digits, context));
    work.max_steps = 100;
    Context bounded(work);
    auto scanning = sets::finite_set({large_a, large_b}, bounded);
    CHECK(!scanning && scanning.error().code == ErrorCode::ResourceLimit);
    CHECK(take(sets::finite_set({large_a, large_b}, context)).child_count() == 1);
    auto moved = one;
    const auto saved = std::move(moved);
    auto invalid = sets::finite_set({saved, moved}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(!sets::contains(a, moved, context) && !sets::subset(one, a, context));
    CHECK(take(sets::contains(a, saved, context)));
    return 0;
}
