#include <lmcas/sets.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Expression resolved(Outcome<std::optional<Expression>> result) {
    auto value = take(std::move(result));
    if (!value) throw Failure{ErrorCode::InternalInvariant, "exact interval operation was undecided"};
    return std::move(*value);
}
static bool member(const Expression &set, const Expression &point, Context &context) {
    const auto proof = take(sets::contains(set, point, context)).verdict();
    if (proof == Verdict::Undetermined)
        throw Failure{ErrorCode::InternalInvariant, "exact interval membership was undecided"};
    return proof == Verdict::Proven;
}

struct Bounds {
    int lower, upper;
    bool lower_closed, upper_closed;
    bool contains(int twice_point) const {
        return (twice_point > 2 * lower || (twice_point == 2 * lower && lower_closed)) &&
               (twice_point < 2 * upper || (twice_point == 2 * upper && upper_closed));
    }
    Expression expression(Context &context) const {
        return take(sets::interval(take(integer(lower, context)), take(integer(upper, context)),
            lower_closed, upper_closed, context));
    }
};

static int endpoint_grid() {
    std::vector<Bounds> fixtures;
    for (int lower = -1; lower <= 1; ++lower)
        for (int upper = -1; upper <= 1; ++upper)
            for (int flags = 0; flags < 4; ++flags)
                fixtures.push_back({lower, upper, (flags & 1) != 0, (flags & 2) != 0});
    for (const auto &a : fixtures) for (const auto &b : fixtures) {
        Context context;
        const auto left = a.expression(context), right = b.expression(context);
        const auto united = resolved(sets::unite(left, right, context));
        const auto intersected = resolved(sets::intersect(left, right, context));
        const auto difference = resolved(sets::difference(left, right, context));
        const auto symmetric = resolved(sets::symmetric_difference(left, right, context));
        const auto complement = resolved(sets::complement(left, context));
        bool subset = true, empty = true;
        for (int i = -4; i <= 4; ++i) {
            const auto point = take(rational(take(integer(i, context)), take(integer(2, context)), context));
            const bool x = a.contains(i), y = b.contains(i);
            CHECK(member(united, point, context) == (x || y));
            CHECK(member(intersected, point, context) == (x && y));
            CHECK(member(difference, point, context) == (x && !y));
            CHECK(member(symmetric, point, context) == (x != y));
            CHECK(member(complement, point, context) == !x);
            subset = subset && (!x || y);
            empty = empty && !x;
        }
        CHECK(take(sets::subset(left, right, context)).verdict() == (subset ? Verdict::Proven : Verdict::Disproven));
        CHECK(take(sets::is_empty(left, context)).verdict() == (empty ? Verdict::Proven : Verdict::Disproven));
        CHECK(same_structure(united, resolved(sets::normalize(united, context))));
        CHECK(same_structure(resolved(sets::normalize(left, context)), resolved(sets::complement(complement, context))));
    }
    return 0;
}

static int normalization() {
    Context context;
    const auto zero = expr("0", context), one = expr("1", context);
    const auto closed = expr("interval(0,1,1,1)", context);
    const auto open = expr("interval(0,1,0,0)", context);
    const auto endpoints = resolved(sets::difference(closed, open, context));
    CHECK(endpoints.child_count() == 2 && member(endpoints, zero, context) && member(endpoints, one, context));
    CHECK(!member(endpoints, expr("1/2", context), context));
    const auto empty = take(sets::interval_union({}, context));
    const auto line = resolved(sets::complement(empty, context));
    CHECK(take(sets::is_empty(empty, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::is_entire_line(line, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::is_empty(resolved(sets::complement(line, context)), context)).verdict() == Verdict::Proven);
    CHECK(take(sets::subset(empty, closed, context)).verdict() == Verdict::Proven);
    const auto negative = take(infinity(InfinitySign::Negative, context));
    const auto positive = take(infinity(InfinitySign::Positive, context));
    CHECK(!member(line, negative, context) && !member(line, positive, context));
    for (bool lower : {false, true}) {
        const auto invalid = sets::interval(negative, positive, lower, !lower, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    }
    const auto shuffled = expr("interval_union(interval(2,3,0,1),interval(1,2,1,1),interval(0,1,0,0),interval(3,2,1,1))", context);
    const auto normalized = resolved(sets::normalize(shuffled, context));
    CHECK(same_structure(normalized, expr("interval_union(interval(0,3,0,1))", context)));
    const auto hole = resolved(sets::normalize(expr("interval_union(interval(0,1,0,0),interval(1,2,0,0))", context), context));
    CHECK(hole.child_count() == 2 && !member(hole, one, context));
    CHECK(same_structure(resolved(sets::unite(hole, endpoints, context)), expr("interval_union(interval(0,2,1,0))", context)));
    const auto nested = take(sets::interval_union({empty, closed, take(sets::interval_union({open}, context))}, context));
    CHECK(nested.child_count() == 2);
    const auto invalid = sets::interval_union({closed, zero}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    const auto nonset = sets::normalize(zero, context);
    CHECK(!nonset && nonset.error().code == ErrorCode::InvalidArgument);
    return 0;
}

static int graph_operations() {
    Context context;
    const auto x = expr("x", context), one = expr("1", context);
    std::vector<Expression> closures;
    for (int flags = 0; flags < 4; ++flags) {
        const auto original = take(sets::interval(x, one, (flags & 1) != 0, (flags & 2) != 0, context));
        closures.push_back(original);
        CHECK(original.shape().value().kind == ShapeKind::Set && original.interval_closure());
        const auto restored = take(decode(take(encode(original, context)), context));
        CHECK(same_structure(original, restored));
        CHECK(same_structure(original, expr(take(display(original, context)).c_str(), context)));
        const auto replaced = take(substitute(restored, take(rule(x, expr("0", context), context)), context));
        CHECK(replaced.interval_closure() == original.interval_closure());
        CHECK(member(replaced, expr("0", context), context) == ((flags & 1) != 0));
        CHECK(member(replaced, one, context) == ((flags & 2) != 0));
        const auto simplified = take(semantics::simplify(replaced, context));
        CHECK(simplified.expression().interval_closure() == original.interval_closure());
        const auto free = take(free_variables(original, context));
        CHECK(free.size() == 1 && same_structure(free.front(), x));
    }
    const auto collection = take(collections::finite_set(closures, context));
    CHECK(collection.child_count() == 4);
    const auto open = expr("interval(1.11,1.12,0,0)", context);
    const auto rounded = take(approximate(open, 1, context));
    CHECK(rounded.interval_closure() == open.interval_closure());
    CHECK(take(sets::is_empty(rounded, context)).verdict() == Verdict::Proven);
    const auto stored = take(sets::interval(take(import_binary64(-0.0, context)),
        take(import_binary64(1.0 / 3.0, context)), true, false, context));
    const auto bytes = take(encode(stored, context));
    const auto restored = take(decode(bytes, context));
    CHECK(same_structure(stored, restored) && bytes == take(encode(restored, context)));
    const auto zero_properties = take(restored.child(0)).number_properties();
    CHECK(restored.precision() == 15 && zero_properties && zero_properties->zero && zero_properties->signbit);
    const auto symbolic = expr("interval(x,1,1,0)", context);
    CHECK(!take(sets::normalize(symbolic, context)));
    CHECK(take(sets::is_empty(symbolic, context)).verdict() == Verdict::Undetermined);
    const auto nonreal = take(rule(x, expr("complex(0,1)", context), context));
    const auto invalid = substitute(symbolic, nonreal, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    for (const char *text : {"interval(0,1,2,0)", "interval(0,1,1/2,0)", "interval(0,1,0)",
                             "interval_union(1)", "interval(vector(0),1,0,0)"}) {
        const auto result = parse(text, context);
        CHECK(!result && result.error().code == ErrorCode::InvalidArgument);
    }
    return 0;
}

static int symbolic_membership() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    const auto lower_unknown = take(sets::interval(x, zero, true, true, context));
    const auto upper_unknown = take(sets::interval(one, x, true, true, context));
    CHECK(take(sets::contains(lower_unknown, one, context)).verdict() == Verdict::Undetermined);
    const auto real_facts = take(Assumptions::create({{x, semantics::Property::Real}}, context));
    Context real({}, {}, real_facts);
    CHECK(take(sets::contains(lower_unknown, one, real)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(upper_unknown, zero, real)).verdict() == Verdict::Disproven);
    const auto union_set = take(sets::interval_union({lower_unknown,
        take(sets::interval(one, one, true, true, real))}, real));
    CHECK(take(sets::contains(union_set, one, real)).verdict() == Verdict::Proven);
    const auto positive_infinity = take(infinity(InfinitySign::Positive, context));
    const auto closed_ray = take(sets::interval(zero, positive_infinity, true, false, context));
    const auto open_ray = take(sets::interval(zero, positive_infinity, false, false, context));
    const auto nonnegative_facts = take(Assumptions::create({{x, semantics::Property::Nonnegative}}, context));
    Context nonnegative({}, {}, nonnegative_facts);
    CHECK(take(sets::contains(closed_ray, x, nonnegative)).verdict() == Verdict::Proven);
    CHECK(take(sets::contains(open_ray, x, nonnegative)).verdict() == Verdict::Undetermined);
    const auto nonreal_facts = take(Assumptions::create({{x, semantics::Property::Real, false}}, context));
    Context nonreal({}, {}, nonreal_facts);
    const auto invalid = sets::contains(lower_unknown, one, nonreal);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    return 0;
}

int main() {
    try {
        return endpoint_grid() || normalization() || graph_operations() || symbolic_membership();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
