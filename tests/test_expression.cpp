#include <lmcas/expression.hpp>
#include <lmcas/text.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/geometry.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>

#include <cmath>
#include <cstdio>
#include <limits>
#include <thread>
#include <type_traits>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
static_assert(!std::is_default_constructible_v<Expression>);
static_assert(std::is_nothrow_copy_constructible_v<Expression>);
static_assert(noexcept(same_structure(std::declval<const Expression &>(), std::declval<const Expression &>())));
static_assert(std::is_same_v<decltype(std::declval<const Expression &>().shape()), std::optional<Shape>>);

int main() {
    Context context;
    auto one = integer(1, context), zero = integer(0, context);
    auto cohort = exact("1.00", context), fraction = parse("2/2", context);
    CHECK(one && zero && cohort && fraction);
    CHECK(same_structure(one.value(), cohort.value()));
    CHECK(same_structure(cohort.value(), fraction.value()));
    CHECK(structural_hash(one.value()) == structural_hash(cohort.value()));
    auto a = parse("x+1.00", context), b = parse("x+2/2", context);
    CHECK(a && b && same_structure(a.value(), b.value()));
    CHECK(structural_hash(a.value()) == structural_hash(b.value()));
    auto half = parse("1/2", context), sum = parse("1/3+1/6", context);
    CHECK(half && sum && same_structure(half.value(), sum.value()));

    auto source = import_binary64(0.1, context), exact_tenth = exact("0.1", context);
    CHECK(source && exact_tenth);
    auto comparison = numeric_compare(source.value(), exact_tenth.value(), context);
    CHECK(comparison && comparison.value() > 0);
    auto rounded = approximate(source.value(), 15, context);
    CHECK(rounded);
    comparison = numeric_compare(rounded.value(), exact_tenth.value(), context);
    CHECK(comparison && comparison.value() == 0);
    CHECK(!same_structure(source.value(), rounded.value()));
    auto plus_zero = import_binary64(0.0, context), negative = import_binary64(-0.0, context);
    CHECK(plus_zero && negative);
    CHECK(!same_structure(plus_zero.value(), negative.value()));
    comparison = numeric_compare(plus_zero.value(), negative.value(), context);
    CHECK(comparison && comparison.value() == 0);
    auto exported = export_binary64(negative.value(), context);
    CHECK(exported && std::signbit(exported.value()));
    auto p3 = approximate(exact_tenth.value(), 3, context);
    auto p15 = approximate(exact_tenth.value(), 15, context);
    CHECK(p3 && p15 && !same_structure(p3.value(), p15.value()));
    CHECK(p3.value().precision() == 3 && p15.value().precision() == 15);
    CHECK(one.value().precision() == 0);

    auto x = symbol("x", context);
    CHECK(x);
    CHECK(x.value().kind() == ExpressionKind::Symbol && x.value().symbol_name() == "x");
    CHECK(x.value().child_count() == 0 && !x.value().child(0));
    const Expression saved = x.value();
    auto quotient = divide(x.value(), x.value(), context);
    CHECK(quotient && !same_structure(quotient.value(), one.value()));
    CHECK(quotient.value().kind() == ExpressionKind::Divide);
    CHECK(quotient.value().child_count() == 2);
    auto first_child = quotient.value().child(0);
    CHECK(first_child && same_structure(first_child.value(), x.value()));
    auto text = display(quotient.value(), context);
    CHECK(text && text.value() == "(x/x)");
    CHECK(same_structure(saved, x.value()));
    auto undefined = divide(x.value(), zero.value(), context);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    auto root = parse("(x^2)^(1/2)", context);
    CHECK(root && !same_structure(root.value(), x.value()));
    auto reciprocal = parse("2^-3", context), eighth = exact("0.125", context);
    CHECK(reciprocal && eighth && same_structure(reciprocal.value(), eighth.value()));
    auto invalid = rational(x.value(), one.value(), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);

    auto column = vector({one.value(), x.value()}, context);
    auto square = matrix(2, 2, {one.value(), x.value(), x.value(), one.value()}, context);
    CHECK(column && square);
    CHECK((column.value().shape() == Shape{ShapeKind::Vector, 2, 1}));
    CHECK((square.value().shape() == Shape{ShapeKind::Matrix, 2, 2}));
    CHECK(multiply(square.value(), column.value(), context));
    CHECK(!add(square.value(), column.value(), context));
    CHECK(!complex(column.value(), one.value(), context));
    CHECK(!matrix(2, 3, {one.value()}, context));
    CHECK(!matrix(std::numeric_limits<std::size_t>::max(), 2, {}, context));
    auto empty_columns = matrix(3, 0, {}, context);
    auto empty_rows = matrix(0, 3, {}, context);
    auto empty_square = matrix(0, 0, {}, context);
    CHECK(empty_columns && empty_rows && empty_square);
    CHECK((empty_columns.value().shape() == Shape{ShapeKind::Matrix, 3, 0}));
    CHECK((empty_rows.value().shape() == Shape{ShapeKind::Matrix, 0, 3}));
    CHECK(!same_structure(empty_columns.value(), empty_rows.value()));
    CHECK(!matrix(0, 3, {one.value()}, context));
    auto empty_product = multiply(empty_columns.value(), empty_rows.value(), context);
    CHECK(empty_product && (empty_product.value().shape() == Shape{ShapeKind::Matrix, 3, 3}));
    auto result = approximate(square.value(), 5, context);
    auto expected = parse("matrix(2,2,approximate(1,5),approximate(x,5),approximate(x,5),approximate(1,5))", context);
    CHECK(result && expected && same_structure(result.value(), expected.value()));
    CHECK(!approximate(x.value(), 0, context));

    {
        CHECK(one.value().shape() == Shape{} && x.value().shape() == Shape{});
        const auto predicate = relations::relation(RelationOp::Equal, x.value(), zero.value(), context);
        CHECK(predicate);
        const auto mixed = piecewise({{x.value(), predicate.value()}}, column.value(), context);
        const auto common = piecewise({{column.value(), predicate.value()}}, column.value(), context);
        const auto mixed_matrix = piecewise({{column.value(), predicate.value()}}, square.value(), context);
        CHECK(mixed && common && mixed_matrix);
        CHECK(!mixed.value().shape() && !mixed_matrix.value().shape());
        CHECK(common.value().shape() == column.value().shape());
        CHECK(negate(common.value(), context));
        CHECK(add(common.value(), column.value(), context));
        const auto common_matrix = piecewise({{square.value(), predicate.value()}}, square.value(), context);
        CHECK(common_matrix && common_matrix.value().shape() == square.value().shape());
        const auto scaled = multiply(common_matrix.value(), one.value(), context);
        CHECK(scaled && scaled.value().shape() == square.value().shape());
        for (const auto &held : {
                negate(mixed.value(), context),
                add(mixed.value(), one.value(), context),
                multiply(one.value(), mixed.value(), context),
                divide(mixed.value(), one.value(), context),
                power(mixed.value(), one.value(), context)}) {
            CHECK(held && !held.value().shape());
        }
        const auto wrong_power = power(mixed.value(), column.value(), context);
        CHECK(!wrong_power && wrong_power.error().code == ErrorCode::InvalidArgument);
        const auto wrong_sum = add(common.value(), square.value(), context);
        CHECK(!wrong_sum && wrong_sum.error().code == ErrorCode::InvalidArgument);
        const auto copied = piecewise({{x.value(), predicate.value()}}, column.value(), context);
        CHECK(copied && same_structure(mixed.value(), copied.value()));
        CHECK(structural_hash(mixed.value()) == structural_hash(copied.value()));
        const auto reversed = piecewise({{column.value(), predicate.value()}}, x.value(), context);
        CHECK(reversed && !same_structure(mixed.value(), reversed.value()));
        const auto replacement = rule(x.value(), one.value(), context);
        CHECK(replacement);
        const auto rebuilt = substitute(mixed.value(), replacement.value(), context);
        CHECK(rebuilt && rebuilt.value().kind() == ExpressionKind::Piecewise && !rebuilt.value().shape());
        const auto selected_value = rebuilt.value().child(0);
        CHECK(selected_value && same_structure(selected_value.value(), one.value()));
        const auto rank = linear_algebra::rank(mixed_matrix.value(), context);
        const auto trace = linear_algebra::trace(mixed_matrix.value(), context);
        const auto dot = geometry::dot(mixed.value(), column.value(), context);
        CHECK(rank && !rank.value() && trace && !trace.value() && dot && !dot.value());
        const auto wrong_dot = geometry::dot(mixed.value(), one.value(), context);
        const auto wrong_cross = geometry::cross(mixed.value(), column.value(), context);
        CHECK(!wrong_dot && wrong_dot.error().code == ErrorCode::InvalidArgument);
        CHECK(!wrong_cross && wrong_cross.error().code == ErrorCode::InvalidArgument);
        const auto roots = calculus::preimages(mixed.value(), x.value(), zero.value(), solve::RootDomain::Real, context);
        CHECK(roots && !roots.value());
        const auto reals = sets::number_domain(NumberDomain::Reals, context);
        CHECK(reals);
        const auto membership = sets::contains(reals.value(), mixed.value(), context);
        CHECK(membership && membership.value().verdict() == semantics::Verdict::Undetermined);
        const auto equality = relations::relation(RelationOp::Equal, mixed.value(), one.value(), context);
        CHECK(equality);
        const auto truth = relations::truth(equality.value(), context);
        CHECK(truth && truth.value().verdict() == semantics::Verdict::Undetermined);
        const auto interval = sets::interval(zero.value(), one.value(), true, true, context);
        CHECK(interval);
        const auto mixed_set = piecewise({{interval.value(), predicate.value()}}, one.value(), context);
        CHECK(mixed_set);
        const auto normalized = sets::normalize(mixed_set.value(), context);
        CHECK(normalized && !normalized.value());
        const auto yes = relations::relation(RelationOp::Equal, one.value(), one.value(), context);
        CHECK(yes);
        const auto chosen_predicate = piecewise({{yes.value(), yes.value()}}, one.value(), context);
        CHECK(chosen_predicate && !chosen_predicate.value().shape());
        const auto chosen_truth = relations::truth(chosen_predicate.value(), context);
        CHECK(chosen_truth && chosen_truth.value().verdict() == semantics::Verdict::Proven);
    }

    auto pair = add(x.value(), x.value(), context);
    CHECK(pair);
    Budget budget;
    budget.max_output_nodes = 6;
    Context limited(budget);
    auto too_large = add(pair.value(), pair.value(), limited);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    budget.max_output_nodes = 7;
    Context enough(budget);
    auto shared = add(pair.value(), pair.value(), enough);
    auto separate = parse("(x+x)+(x+x)", context);
    CHECK(shared && separate);
    enough.cancel();
    CHECK(same_structure(shared.value(), separate.value()));
    CHECK(structural_hash(shared.value()) == structural_hash(separate.value()));
    {
        Context unlimited;
        auto graph = x.value();
        for (int i = 0; i < 20; ++i) {
            const auto doubled = add(graph, graph, unlimited);
            CHECK(doubled && doubled.value().kind() == ExpressionKind::Add);
            CHECK(doubled.value().child_count() == 2);
            CHECK(same_structure(doubled.value().child(0).value(), graph));
            CHECK(same_structure(doubled.value().child(1).value(), graph));
            graph = doubled.value();
        }
        // Twenty shared additions represent 2^21 - 1 subtree occurrences.
        Budget small;
        small.max_output_nodes = 100000;
        Context finite(small);
        const auto rejected = add(graph, x.value(), finite);
        CHECK(!rejected && rejected.error().code == ErrorCode::ResourceLimit);
    }
    {
        Budget identity_budget;
        identity_budget.max_depth = 1024;
        Context identity(identity_budget);
        auto first = symbol("x", identity), second = symbol("x", identity);
        CHECK(first && second);
        for (std::size_t i = 0; i < 512; ++i) {
            first = i % 2 ? add(first.value(), x.value(), identity) : add(x.value(), first.value(), identity);
            second = i % 2 ? add(second.value(), x.value(), identity) : add(x.value(), second.value(), identity);
            CHECK(first && second);
        }
        CHECK(same_structure(first.value(), second.value()));
        std::vector<Expression> left(10000, first.value()), right(10000, second.value());
        identity_budget.max_output_nodes = 20'000'000;
        Context wide(identity_budget);
        auto wide_left = vector(std::move(left), wide), wide_right = vector(std::move(right), wide);
        CHECK(wide_left && wide_right && same_structure(wide_left.value(), wide_right.value()));
    }
    {
        auto first = symbol("x", context), second = symbol("x", context);
        CHECK(first && second);
        for (int i = 0; i < 3; ++i) {
            first = add(first.value(), x.value(), context);
            second = add(second.value(), x.value(), context);
            CHECK(first && second);
        }
        const auto capture = symbol("capture", context);
        CHECK(capture);
        const auto pattern = add(capture.value(), capture.value(), context);
        const auto independent = add(first.value(), second.value(), context);
        const auto identical = add(first.value(), first.value(), context);
        const auto first_child = first.value().child(0), second_child = second.value().child(0);
        CHECK(pattern && independent && identical && first_child && second_child);
        const auto smaller = add(first_child.value(), second_child.value(), context);
        CHECK(smaller);
        Budget depth_budget;
        depth_budget.max_depth = 5;
        Context bounded(depth_budget);
        const auto exhausted = match_expr(independent.value(), pattern.value(), {capture.value()}, bounded);
        CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
        const auto recovered = match_expr(smaller.value(), pattern.value(), {capture.value()}, bounded);
        CHECK(recovered && recovered.value());
        const auto pointer_match = match_expr(identical.value(), pattern.value(), {capture.value()}, bounded);
        CHECK(pointer_match && pointer_match.value());
        depth_budget.max_depth = 6;
        Context sufficient(depth_budget);
        const auto complete = match_expr(independent.value(), pattern.value(), {capture.value()}, sufficient);
        CHECK(complete && complete.value());
    }
    budget.max_depth = 1;
    Context shallow(budget);
    auto deep = add(x.value(), x.value(), shallow);
    CHECK(!deep && deep.error().code == ErrorCode::ResourceLimit);
    budget.max_output_nodes = 1;
    Context one_node(budget);
    CHECK(integer(1, one_node));
    CHECK(integer(2, one_node));

    bool same = false;
    std::thread worker([&] {
        Context local;
        auto other = parse("x+1", local);
        same = other && same_structure(a.value(), other.value());
    });
    worker.join();
    CHECK(same);
    Context cancelled;
    cancelled.cancel();
    result = add(a.value(), a.value(), cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    budget.max_steps = 0;
    Context no_steps(budget);
    result = negate(x.value(), no_steps);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    return 0;
}
