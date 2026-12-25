#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>
#include <lmcas/quantity.hpp>
#include <lmcas/tensor.hpp>

#include <utility>
#include <vector>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;

Expression simplified(const Expression &value, Context &context) {
    return test::value(semantics::simplify(value, context)).expression();
}

bool stored_order() {
    Context context;
    const auto million = test::value(import_binary64(1'000'000, 3, context));
    const auto low_one = test::value(import_binary64(1, 3, context));
    const auto high_one = test::value(import_binary64(1, 15, context));
    const auto flat = test::value(add({million, low_one, high_one}, context));
    CHECK(flat.kind() == ExpressionKind::NaryAdd && flat.child_count() == 3);
    CHECK(same_structure(test::value(flat.child(0)), million));
    CHECK(same_structure(test::value(flat.child(1)), low_one));
    CHECK(same_structure(test::value(flat.child(2)), high_one));
    CHECK(test::value(export_binary64(flat, context)) == 1'000'002.0);
    const auto result = simplified(flat, context);
    CHECK(result.precision() == 15);
    CHECK(test::value(numeric_equal(result, test::value(integer(1'000'002, context)), context)));

    const auto inner = test::value(add({million, low_one}, context));
    const auto nested = test::value(add({inner, high_one}, context));
    const auto nested_result = simplified(nested, context);
    CHECK(nested_result.precision() == 15);
    CHECK(test::value(numeric_equal(nested_result, test::value(integer(1'000'001, context)), context)));
    CHECK(!test::value(numeric_equal(result, nested_result, context)));
    CHECK(test::value(export_binary64(nested, context)) == 1'000'001.0);

    const auto negative = test::value(import_binary64(-1'000'000, 3, context));
    const auto sequential = simplified(test::value(add({million, low_one, negative}, context)), context);
    CHECK(sequential.precision() == 3);
    CHECK(test::value(numeric_equal(sequential, test::value(integer(0, context)), context)));
    const auto reordered = simplified(test::value(add({million, negative, low_one}, context)), context);
    CHECK(test::value(numeric_equal(reordered, test::value(integer(1, context)), context)));

    const auto factor = test::value(import_binary64(1.25, 1, context));
    const auto product = test::value(multiply({factor, factor, low_one}, context));
    const auto multiplied = simplified(product, context);
    CHECK(multiplied.precision() == 3);
    CHECK(test::value(numeric_equal(multiplied, test::value(exact("1.56", context)), context)));
    const auto first_product = test::value(multiply({factor, factor}, context));
    const auto nested_product = simplified(test::value(multiply({first_product, low_one}, context)), context);
    CHECK(test::value(numeric_equal(nested_product, test::value(integer(2, context)), context)));
    CHECK(test::value(export_binary64(product, context)) == 1.56);
    CHECK(test::value(export_binary64(first_product, context)) == 2.0);

    const auto p2 = test::value(import_binary64(1.25, 2, context));
    const auto last = test::value(import_binary64(1.1, 2, context));
    const auto ordered_product = simplified(test::value(multiply({p2, p2, last}, context)), context);
    CHECK(test::value(numeric_equal(ordered_product, test::value(exact("1.8", context)), context)));
    const auto explicit_round = test::value(approximate(flat, 3, context));
    CHECK(explicit_round.precision() == 3);
    CHECK(test::value(numeric_equal(explicit_round, test::value(integer(1'000'000, context)), context)));
    return true;
}

bool graph_boundaries() {
    Context context;
    const auto payload = test::value(import_binary64(0.1, 1, context));
    const auto x = test::value(symbol("x", context));
    for (const auto &expression : {
            test::value(add({payload}, context)), test::value(multiply({payload}, context)),
            test::value(add({payload, x, payload}, context)), test::value(multiply({payload, x, payload}, context))}) {
        CHECK(expression.kind() == ExpressionKind::NaryAdd || expression.kind() == ExpressionKind::NaryMultiply);
        CHECK(expression.precision() == 1);
        const auto encoded = test::value(encode(expression, context));
        const auto decoded = test::value(decode(encoded, context));
        CHECK(same_structure(decoded, expression));
        CHECK(structural_hash(decoded) == structural_hash(expression));
        CHECK(test::value(encode(decoded, context)) == encoded);
        const auto text = test::value(display(expression, context));
        CHECK(text.find(expression.kind() == ExpressionKind::NaryAdd ? "nary_add(" : "nary_multiply(") == 0);
        const auto result = simplified(expression, context);
        if (expression.child_count() == 1) {
            CHECK(same_structure(result, payload));
            CHECK(!same_structure(expression, payload));
            const auto actual = test::value(exact("0.1000000000000000055511151231257827021181583404541015625", context));
            CHECK(test::value(numeric_equal(result, actual, context)));
            CHECK(test::value(export_binary64(expression, context)) == 0.1);
        } else {
            CHECK(same_structure(test::value(semantics::normalize(expression, context)), expression));
            CHECK(same_structure(result, expression));
        }
    }
    const auto symbolic = test::value(add({x, x, x}, context));
    CHECK(same_structure(test::value(parse(test::value(display(symbolic, context)), context)), symbolic));
    for (const auto &example : std::vector<std::pair<const char *, const char *>>{
             {"nary_add(x,x,x)", "3*x"}, {"nary_multiply(x,x,x)", "x^3"},
             {"nary_multiply(1,x,1)", "x"}, {"nary_add(x,0,0)", "x"},
             {"nary_add(1/3,1/6)", "1/2"}, {"nary_multiply(1/3,3/2)", "1/2"},
             {"nary_add(x+x,nary_add(x,2*x),-x)", "4*x"},
             {"nary_multiply(x^2,nary_multiply(x,x))", "x^4"}}) {
        const auto input = test::value(parse(example.first, context));
        const auto expected = test::value(parse(example.second, context));
        CHECK(same_structure(test::value(semantics::normalize(input, context)), expected));
        const auto result = test::value(semantics::simplify(input, context));
        CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
        CHECK(same_structure(result.expression(), expected));
    }
    const auto zero = test::value(add(std::vector<Expression>{}, context));
    const auto one = test::value(multiply(std::vector<Expression>{}, context));
    CHECK(zero.precision() == 0 && one.precision() == 0);
    CHECK(test::value(numeric_equal(zero, test::value(integer(0, context)), context)));
    CHECK(test::value(numeric_equal(one, test::value(integer(1, context)), context)));
    return true;
}

bool exact_and_complex() {
    Context context;
    const auto third = test::value(parse("1/3", context));
    const auto sum = simplified(test::value(add({third, third, third}, context)), context);
    CHECK(sum.precision() == 0 && test::value(numeric_equal(sum, test::value(integer(1, context)), context)));
    const auto huge = test::value(exact("100000000000000000000000000000000000000000000000000", context));
    const auto cancel = simplified(test::value(add({huge, test::value(integer(1, context)), test::value(negate(huge, context))}, context)), context);
    CHECK(cancel.precision() == 0 && test::value(numeric_equal(cancel, test::value(integer(1, context)), context)));
    const auto product = simplified(test::value(multiply({third, huge, test::value(integer(3, context))}, context)), context);
    CHECK(product.precision() == 0 && test::value(numeric_equal(product, huge, context)));

    const auto zero = test::value(integer(0, context));
    const auto million = test::value(import_binary64(1'000'000, 3, context));
    const auto low_one = test::value(import_binary64(1, 3, context));
    const auto high_one = test::value(import_binary64(1, 15, context));
    const auto a = test::value(complex(million, million, context));
    const auto b = test::value(complex(low_one, low_one, context));
    const auto c = test::value(complex(high_one, zero, context));
    const auto value = simplified(test::value(add({a, b, c}, context)), context);
    const auto expected = test::value(complex(test::value(integer(1'000'002, context)), test::value(integer(1'000'001, context)), context));
    CHECK(value.precision() == 15 && test::value(numeric_equal(value, expected, context)));
    const auto unit = test::value(complex(test::value(import_binary64(1.25, 1, context)), zero, context));
    const auto multiplied = simplified(test::value(multiply({unit, unit, test::value(import_binary64(1, 3, context))}, context)), context);
    CHECK(multiplied.precision() == 3);
    CHECK(test::value(numeric_equal(multiplied, test::value(exact("1.56", context)), context)));
    return true;
}

bool aggregates_and_quantities() {
    Context context;
    const auto million = test::value(import_binary64(1'000'000, 3, context));
    const auto one = test::value(import_binary64(1, 3, context));
    const auto high = test::value(import_binary64(1, 15, context));
    const auto exact_one = test::value(integer(1, context));
    for (int shape = 0; shape != 3; ++shape) {
        const auto aggregate = [&](std::vector<Expression> entries) {
            if (shape == 0) return test::value(vector(std::move(entries), context));
            if (shape == 1) return test::value(matrix(1, 2, std::move(entries), context));
            return test::value(tensor::from_flat(std::move(entries), {1, 1, 2}, context));
        };
        const auto a = aggregate({million, exact_one});
        const auto b = aggregate({one, exact_one});
        const auto c = aggregate({one, high});
        const auto result = simplified(test::value(add({a, b, c}, context)), context);
        CHECK(result.shape() == a.shape() && result.kind() == a.kind());
        CHECK(test::value(result.child(0)).precision() == 15);
        CHECK(test::value(result.child(1)).precision() == 15);
        CHECK(test::value(numeric_equal(test::value(result.child(0)), test::value(integer(1'000'002, context)), context)));
        CHECK(test::value(numeric_equal(test::value(result.child(1)), test::value(integer(3, context)), context)));
        const auto quantity = simplified(test::value(add({
            test::value(units::quantity(a, "m", context)), test::value(units::quantity(b, "m", context)),
            test::value(units::quantity(c, "m", context))}, context)), context);
        CHECK(quantity.quantity() && quantity.shape() == a.shape());
        const auto coefficient = test::value(units::strip_display(quantity, context));
        CHECK(test::value(numeric_equal(test::value(coefficient.child(0)), test::value(integer(1'000'002, context)), context)));
        const auto scaled = simplified(test::value(multiply({a, one, high}, context)), context);
        CHECK(scaled.kind() == a.kind() && scaled.shape() == a.shape());
        CHECK(test::value(scaled.child(0)).precision() == 15);
        CHECK(test::value(numeric_equal(test::value(scaled.child(0)), test::value(integer(1'000'000, context)), context)));
    }
    const auto factor = test::value(import_binary64(1.25, 1, context));
    const auto a = test::value(matrix(1, 1, {factor}, context));
    const auto b = test::value(matrix(1, 1, {factor}, context));
    const auto c = test::value(matrix(1, 1, {one}, context));
    const auto product = simplified(test::value(multiply({a, b, c}, context)), context);
    CHECK(product.kind() == ExpressionKind::Matrix && product.precision() == 3);
    CHECK(test::value(numeric_equal(test::value(product.child(0)), test::value(exact("1.56", context)), context)));
    const auto p2 = test::value(import_binary64(1.25, 2, context));
    const auto row = test::value(matrix(1, 2, {p2, p2}, context));
    const auto column = test::value(matrix(2, 1, {p2, test::value(import_binary64(-1, 2, context))}, context));
    const auto dot = simplified(test::value(multiply({row, column}, context)), context);
    CHECK(dot.precision() == 2);
    CHECK(test::value(numeric_equal(test::value(dot.child(0)), test::value(exact("0.31", context)), context)));
    const auto exact_matrix = test::value(matrix(1, 1, {test::value(integer(2, context))}, context));
    const auto cube = simplified(test::value(multiply({exact_matrix, exact_matrix, exact_matrix}, context)), context);
    CHECK(cube.precision() == 0);
    CHECK(test::value(numeric_equal(test::value(cube.child(0)), test::value(integer(8, context)), context)));

    const auto metres = test::value(units::quantity(million, "m", context));
    const auto metre = test::value(units::quantity(one, "m", context));
    const auto centimetres = test::value(units::quantity(test::value(import_binary64(100, 15, context)), "cm", context));
    const auto sum = simplified(test::value(add({metres, metre, centimetres}, context)), context);
    CHECK(sum.quantity() && sum.precision() == 15 && sum.quantity()->display_unit == "m");
    CHECK(test::value(numeric_equal(test::value(units::strip_display(sum, context)), test::value(integer(1'000'002, context)), context)));
    const auto squared = simplified(test::value(multiply({
        test::value(units::quantity(factor, "m", context)), test::value(units::quantity(factor, "m", context)), one}, context)), context);
    CHECK(squared.quantity() && squared.precision() == 3);
    CHECK(test::value(numeric_equal(test::value(units::strip_display(squared, context)), test::value(exact("1.56", context)), context)));
    const auto incompatible = test::value(add({metres, test::value(units::quantity(one, "s", context)), centimetres}, context));
    const auto rejected = semantics::simplify(incompatible, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    return true;
}

bool budgets() {
    Context context;
    const auto one = test::value(integer(1, context));
    const auto expression = test::value(add({one, one, one}, context));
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
    const auto normalized = semantics::normalize(expression, cancelled);
    CHECK(!normalized && normalized.error().code == ErrorCode::Cancelled);
    const auto x = test::value(symbol("x", context));
    const auto long_sum = test::value(add(std::vector<Expression>(64, x), context));
    Budget shallow;
    shallow.max_depth = 16;
    Context limited(shallow);
    const auto expected = test::value(parse("64*x", context));
    CHECK(same_structure(test::value(semantics::normalize(long_sum, limited)), expected));
    CHECK(same_structure(simplified(long_sum, limited), expected));
    CHECK(cancelled.numeric_status() == 0);
    return true;
}
} // namespace

int robustness_test_nary_arithmetic(int, char **) {
    return stored_order() && graph_boundaries() && exact_and_complex() &&
        aggregates_and_quantities() && budgets() ? 0 : 1;
}
