#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>
#include <lmcas/quantity.hpp>
#include <lmcas/tensor.hpp>

#include <cstdio>
#include <cstdlib>
#include <vector>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;

template<class T>
T take(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}

Expression simplified(const Expression &value, Context &context) {
    return take(semantics::simplify(value, context)).expression();
}

bool stored_order() {
    Context context;
    const auto million = take(import_binary64(1'000'000, 3, context));
    const auto low_one = take(import_binary64(1, 3, context));
    const auto high_one = take(import_binary64(1, 15, context));
    const auto flat = take(add({million, low_one, high_one}, context));
    CHECK(flat.kind() == ExpressionKind::NaryAdd && flat.child_count() == 3);
    CHECK(same_structure(take(flat.child(0)), million));
    CHECK(same_structure(take(flat.child(1)), low_one));
    CHECK(same_structure(take(flat.child(2)), high_one));
    CHECK(take(export_binary64(flat, context)) == 1'000'002.0);
    const auto result = simplified(flat, context);
    CHECK(result.precision() == 15);
    CHECK(take(numeric_equal(result, take(integer(1'000'002, context)), context)));

    const auto inner = take(add({million, low_one}, context));
    const auto nested = take(add({inner, high_one}, context));
    const auto nested_result = simplified(nested, context);
    CHECK(nested_result.precision() == 15);
    CHECK(take(numeric_equal(nested_result, take(integer(1'000'001, context)), context)));
    CHECK(!take(numeric_equal(result, nested_result, context)));
    CHECK(take(export_binary64(nested, context)) == 1'000'001.0);

    const auto negative = take(import_binary64(-1'000'000, 3, context));
    const auto sequential = simplified(take(add({million, low_one, negative}, context)), context);
    CHECK(sequential.precision() == 3);
    CHECK(take(numeric_equal(sequential, take(integer(0, context)), context)));
    const auto reordered = simplified(take(add({million, negative, low_one}, context)), context);
    CHECK(take(numeric_equal(reordered, take(integer(1, context)), context)));

    const auto factor = take(import_binary64(1.25, 1, context));
    const auto product = take(multiply({factor, factor, low_one}, context));
    const auto multiplied = simplified(product, context);
    CHECK(multiplied.precision() == 3);
    CHECK(take(numeric_equal(multiplied, take(exact("1.56", context)), context)));
    const auto first_product = take(multiply({factor, factor}, context));
    const auto nested_product = simplified(take(multiply({first_product, low_one}, context)), context);
    CHECK(take(numeric_equal(nested_product, take(integer(2, context)), context)));
    CHECK(take(export_binary64(product, context)) == 1.56);
    CHECK(take(export_binary64(first_product, context)) == 2.0);

    const auto p2 = take(import_binary64(1.25, 2, context));
    const auto last = take(import_binary64(1.1, 2, context));
    const auto ordered_product = simplified(take(multiply({p2, p2, last}, context)), context);
    CHECK(take(numeric_equal(ordered_product, take(exact("1.8", context)), context)));
    const auto explicit_round = take(approximate(flat, 3, context));
    CHECK(explicit_round.precision() == 3);
    CHECK(take(numeric_equal(explicit_round, take(integer(1'000'000, context)), context)));
    return true;
}

bool graph_boundaries() {
    Context context;
    const auto payload = take(import_binary64(0.1, 1, context));
    const auto x = take(symbol("x", context));
    for (const auto &expression : {
            take(add({payload}, context)), take(multiply({payload}, context)),
            take(add({payload, x, payload}, context)), take(multiply({payload, x, payload}, context))}) {
        CHECK(expression.kind() == ExpressionKind::NaryAdd || expression.kind() == ExpressionKind::NaryMultiply);
        CHECK(expression.precision() == 1);
        const auto encoded = take(encode(expression, context));
        const auto decoded = take(decode(encoded, context));
        CHECK(same_structure(decoded, expression));
        CHECK(structural_hash(decoded) == structural_hash(expression));
        CHECK(take(encode(decoded, context)) == encoded);
        const auto text = take(display(expression, context));
        CHECK(text.find(expression.kind() == ExpressionKind::NaryAdd ? "nary_add(" : "nary_multiply(") == 0);
        const auto result = simplified(expression, context);
        if (expression.child_count() == 1) {
            CHECK(same_structure(result, payload));
            CHECK(!same_structure(expression, payload));
            const auto actual = take(exact("0.1000000000000000055511151231257827021181583404541015625", context));
            CHECK(take(numeric_equal(result, actual, context)));
            CHECK(take(export_binary64(expression, context)) == 0.1);
        } else {
            CHECK(same_structure(result, expression));
        }
    }
    const auto symbolic = take(add({x, x, x}, context));
    CHECK(same_structure(take(parse(take(display(symbolic, context)), context)), symbolic));
    const auto zero = take(add(std::vector<Expression>{}, context));
    const auto one = take(multiply(std::vector<Expression>{}, context));
    CHECK(zero.precision() == 0 && one.precision() == 0);
    CHECK(take(numeric_equal(zero, take(integer(0, context)), context)));
    CHECK(take(numeric_equal(one, take(integer(1, context)), context)));
    return true;
}

bool exact_and_complex() {
    Context context;
    const auto third = take(parse("1/3", context));
    const auto sum = simplified(take(add({third, third, third}, context)), context);
    CHECK(sum.precision() == 0 && take(numeric_equal(sum, take(integer(1, context)), context)));
    const auto huge = take(exact("100000000000000000000000000000000000000000000000000", context));
    const auto cancel = simplified(take(add({huge, take(integer(1, context)), take(negate(huge, context))}, context)), context);
    CHECK(cancel.precision() == 0 && take(numeric_equal(cancel, take(integer(1, context)), context)));
    const auto product = simplified(take(multiply({third, huge, take(integer(3, context))}, context)), context);
    CHECK(product.precision() == 0 && take(numeric_equal(product, huge, context)));

    const auto zero = take(integer(0, context));
    const auto million = take(import_binary64(1'000'000, 3, context));
    const auto low_one = take(import_binary64(1, 3, context));
    const auto high_one = take(import_binary64(1, 15, context));
    const auto a = take(complex(million, million, context));
    const auto b = take(complex(low_one, low_one, context));
    const auto c = take(complex(high_one, zero, context));
    const auto value = simplified(take(add({a, b, c}, context)), context);
    const auto expected = take(complex(take(integer(1'000'002, context)), take(integer(1'000'001, context)), context));
    CHECK(value.precision() == 15 && take(numeric_equal(value, expected, context)));
    const auto unit = take(complex(take(import_binary64(1.25, 1, context)), zero, context));
    const auto multiplied = simplified(take(multiply({unit, unit, take(import_binary64(1, 3, context))}, context)), context);
    CHECK(multiplied.precision() == 3);
    CHECK(take(numeric_equal(multiplied, take(exact("1.56", context)), context)));
    return true;
}

bool aggregates_and_quantities() {
    Context context;
    const auto million = take(import_binary64(1'000'000, 3, context));
    const auto one = take(import_binary64(1, 3, context));
    const auto high = take(import_binary64(1, 15, context));
    const auto exact_one = take(integer(1, context));
    for (int shape = 0; shape != 3; ++shape) {
        const auto aggregate = [&](std::vector<Expression> entries) {
            if (shape == 0) return take(vector(std::move(entries), context));
            if (shape == 1) return take(matrix(1, 2, std::move(entries), context));
            return take(tensor::from_flat(std::move(entries), {1, 1, 2}, context));
        };
        const auto a = aggregate({million, exact_one});
        const auto b = aggregate({one, exact_one});
        const auto c = aggregate({one, high});
        const auto result = simplified(take(add({a, b, c}, context)), context);
        CHECK(result.shape() == a.shape() && result.kind() == a.kind());
        CHECK(take(result.child(0)).precision() == 15);
        CHECK(take(result.child(1)).precision() == 15);
        CHECK(take(numeric_equal(take(result.child(0)), take(integer(1'000'002, context)), context)));
        CHECK(take(numeric_equal(take(result.child(1)), take(integer(3, context)), context)));
        const auto quantity = simplified(take(add({
            take(units::quantity(a, "m", context)), take(units::quantity(b, "m", context)),
            take(units::quantity(c, "m", context))}, context)), context);
        CHECK(quantity.quantity() && quantity.shape() == a.shape());
        const auto coefficient = take(units::strip_display(quantity, context));
        CHECK(take(numeric_equal(take(coefficient.child(0)), take(integer(1'000'002, context)), context)));
        const auto scaled = simplified(take(multiply({a, one, high}, context)), context);
        CHECK(scaled.kind() == a.kind() && scaled.shape() == a.shape());
        CHECK(take(scaled.child(0)).precision() == 15);
        CHECK(take(numeric_equal(take(scaled.child(0)), take(integer(1'000'000, context)), context)));
    }
    const auto factor = take(import_binary64(1.25, 1, context));
    const auto a = take(matrix(1, 1, {factor}, context));
    const auto b = take(matrix(1, 1, {factor}, context));
    const auto c = take(matrix(1, 1, {one}, context));
    const auto product = simplified(take(multiply({a, b, c}, context)), context);
    CHECK(product.kind() == ExpressionKind::Matrix && product.precision() == 3);
    CHECK(take(numeric_equal(take(product.child(0)), take(exact("1.56", context)), context)));
    const auto p2 = take(import_binary64(1.25, 2, context));
    const auto row = take(matrix(1, 2, {p2, p2}, context));
    const auto column = take(matrix(2, 1, {p2, take(import_binary64(-1, 2, context))}, context));
    const auto dot = simplified(take(multiply({row, column}, context)), context);
    CHECK(dot.precision() == 2);
    CHECK(take(numeric_equal(take(dot.child(0)), take(exact("0.31", context)), context)));
    const auto exact_matrix = take(matrix(1, 1, {take(integer(2, context))}, context));
    const auto cube = simplified(take(multiply({exact_matrix, exact_matrix, exact_matrix}, context)), context);
    CHECK(cube.precision() == 0);
    CHECK(take(numeric_equal(take(cube.child(0)), take(integer(8, context)), context)));

    const auto metres = take(units::quantity(million, "m", context));
    const auto metre = take(units::quantity(one, "m", context));
    const auto centimetres = take(units::quantity(take(import_binary64(100, 15, context)), "cm", context));
    const auto sum = simplified(take(add({metres, metre, centimetres}, context)), context);
    CHECK(sum.quantity() && sum.precision() == 15 && sum.quantity()->display_unit == "m");
    CHECK(take(numeric_equal(take(units::strip_display(sum, context)), take(integer(1'000'002, context)), context)));
    const auto squared = simplified(take(multiply({
        take(units::quantity(factor, "m", context)), take(units::quantity(factor, "m", context)), one}, context)), context);
    CHECK(squared.quantity() && squared.precision() == 3);
    CHECK(take(numeric_equal(take(units::strip_display(squared, context)), take(exact("1.56", context)), context)));
    const auto incompatible = take(add({metres, take(units::quantity(one, "s", context)), centimetres}, context));
    const auto rejected = semantics::simplify(incompatible, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    return true;
}

bool budgets() {
    Context context;
    const auto one = take(integer(1, context));
    const auto expression = take(add({one, one, one}, context));
    for (int limit = 0; limit != 2; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_output_nodes = 3;
        else budget.max_expansion_terms = 2;
        Context limited(budget);
        const auto result = add({one, one, one}, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto result = semantics::simplify(expression, cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    CHECK(cancelled.numeric_status() == 0);
    return true;
}
} // namespace

int main() {
    return stored_order() && graph_boundaries() && exact_and_complex() &&
        aggregates_and_quantities() && budgets() ? 0 : 1;
}
