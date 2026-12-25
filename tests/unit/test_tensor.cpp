#include <lmcas/tensor.hpp>
#include <lmcas/text.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>

#include <cstdio>
#include <cstdlib>
#include <limits>
#include <thread>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
namespace t = lmcas::tensor;
template<class T> T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::abort();
    }
    return std::move(result).value();
}
Expression decided(Outcome<std::optional<Expression>> result) {
    auto output = value(std::move(result));
    if (!output) { std::fprintf(stderr, "unexpected undecided tensor result\n"); std::abort(); }
    return std::move(*output);
}
using test::fails;

Expression number(std::int64_t n, Context &context) { return value(integer(n, context)); }
Expression tensor(std::vector<std::size_t> dimensions, std::initializer_list<std::int64_t> input, Context &context) {
    std::vector<Expression> entries;
    for (auto n : input) entries.push_back(number(n, context));
    return value(t::from_flat(std::move(entries), std::move(dimensions), context));
}
bool scalar(const Expression &input, std::int64_t expected, Context &context) {
    return value(numeric_equal(input, number(expected, context), context));
}
bool entries(const Expression &input, std::initializer_list<std::int64_t> expected, Context &context) {
    CHECK(input.child_count() == expected.size());
    std::size_t i = 0;
    for (auto n : expected) CHECK(scalar(value(input.child(i++)), n, context));
    return true;
}
bool dimensions(const Expression &input, std::initializer_list<std::size_t> expected) {
    CHECK(input.kind() == ExpressionKind::Tensor);
    CHECK(input.shape()->kind == ShapeKind::Tensor);
    CHECK(*input.shape()->dimensions == std::vector<std::size_t>(expected));
    return true;
}

bool construction_and_views() {
    Context context;
    const auto cube = tensor({2, 2, 2}, {1, 2, 3, 4, 5, 6, 7, 8}, context);
    CHECK(dimensions(cube, {2, 2, 2}));
    CHECK(scalar(value(t::element_at(cube, {1, 1, 1}, context)), 8, context));
    const auto flat = value(t::elements(cube, context));
    CHECK(flat.kind() == ExpressionKind::Vector);
    CHECK(entries(flat, {1, 2, 3, 4, 5, 6, 7, 8}, context));
    CHECK(same_structure(value(t::from_flat(flat, {2, 2, 2}, context)), cube));
    CHECK(dimensions(value(t::reshape(cube, {4, 2}, context)), {4, 2}));
    const auto permutation = value(t::permute(cube, {2, 0, 1}, context));
    CHECK(entries(permutation, {1, 3, 5, 7, 2, 4, 6, 8}, context));
    CHECK(entries(value(t::reshape(permutation, {8}, context)), {1, 3, 5, 7, 2, 4, 6, 8}, context));
    const auto retained = [] {
        Context temporary;
        const auto source = tensor({2, 2, 2}, {1, 2, 3, 4, 5, 6, 7, 8}, temporary);
        const auto selected = value(t::slice(source, {1, 0, 0}, {2, 2, 2}, temporary));
        return value(t::reshape(selected, {2, 2}, temporary));
    }();
    CHECK(entries(retained, {5, 6, 7, 8}, context));
    const auto strided = value(t::slice(cube, {0, 0, 1}, {2, 2, 2}, context));
    CHECK(entries(strided, {2, 4, 6, 8}, context));
    CHECK(fails(t::reshape(strided, {4}, context), ErrorCode::InvalidArgument));
    const auto materialized = tensor({2, 2, 1}, {2, 4, 6, 8}, context);
    CHECK(same_structure(strided, materialized));
    CHECK(same_structure(value(decode(value(encode(strided, context)), context)), strided));
    CHECK(structural_hash(strided) == structural_hash(materialized));
    CHECK(entries(value(t::from_flat(value(t::elements(strided, context)), {4}, context)), {2, 4, 6, 8}, context));
    const auto survivor = [] {
        Context temporary;
        return value(t::elements(value(t::slice(tensor({2, 2}, {1, 2, 3, 4}, temporary),
            {0, 1}, {2, 2}, temporary)), temporary));
    }();
    CHECK(entries(survivor, {2, 4}, context));
    const auto high_rank = value(t::from_flat(std::vector<Expression>{number(9, context)}, std::vector<std::size_t>(20, 1), context));
    CHECK(high_rank.shape()->dimensions->size() == 20);
    CHECK(scalar(value(t::element_at(high_rank, std::vector<std::size_t>(20, 0), context)), 9, context));
    return true;
}

bool products_and_reductions() {
    Context context;
    const auto cube = tensor({2, 2, 2}, {1, 2, 3, 4, 5, 6, 7, 8}, context);
    const auto contracted = decided(t::contract(cube, cube, {0}, {0}, context));
    CHECK(dimensions(contracted, {2, 2, 2, 2}));
    CHECK(scalar(value(t::element_at(contracted, {0, 0, 0, 0}, context)), 26, context));
    const auto full = decided(t::contract(cube, cube, {2, 0, 1}, {2, 0, 1}, context));
    CHECK(dimensions(full, {1}));
    CHECK(entries(full, {204}, context));
    const auto a = tensor({2}, {2, 3}, context), b = tensor({2}, {4, 5}, context);
    const auto outer = decided(t::contract(a, b, {}, {}, context));
    CHECK(dimensions(outer, {2, 2}));
    CHECK(entries(outer, {8, 10, 12, 15}, context));
    const auto coefficients = value(matrix(1, 2, {number(1, context), number(2, context)}, context));
    CHECK(entries(decided(t::mode_product(cube, coefficients, 0, context)), {11, 14, 17, 20}, context));
    CHECK(entries(decided(t::mode_product(cube, coefficients, 1, context)), {7, 10, 19, 22}, context));
    CHECK(entries(decided(t::mode_product(cube, coefficients, 2, context)), {5, 11, 17, 23}, context));
    CHECK(scalar(decided(t::sum(cube, context)), 36, context));
    CHECK(scalar(decided(t::minimum(cube, context)), 1, context));
    CHECK(scalar(decided(t::maximum(cube, context)), 8, context));
    CHECK(scalar(decided(t::norm(tensor({2}, {3, 4}, context), context)), 5, context));
    const auto root = decided(t::norm(tensor({2}, {1, 1}, context), context));
    CHECK(root.precision() == 0);
    CHECK(value(semantics::equivalent(value(power(root, number(2, context), context)), number(2, context), context)).verdict() == semantics::Verdict::Proven);
    const auto axis0 = decided(t::sum_axis(cube, 0, context));
    CHECK(axis0.kind() == ExpressionKind::Matrix && axis0.shape()->rows == 2 && axis0.shape()->cols == 2);
    CHECK(entries(axis0, {6, 8, 10, 12}, context));
    CHECK(entries(decided(t::sum_axis(cube, 1, context)), {4, 6, 12, 14}, context));
    CHECK(entries(decided(t::sum_axis(cube, 2, context)), {3, 7, 11, 15}, context));
    CHECK(scalar(decided(t::sum_axis(a, 0, context)), 5, context));
    const auto retained = decided(t::sum_axis(a, {0}, true, context));
    CHECK(dimensions(retained, {1}) && entries(retained, {5}, context));
    CHECK(entries(decided(t::elementwise(a, b, t::Elementwise::Add, context)), {6, 8}, context));
    CHECK(entries(decided(t::elementwise(a, b, t::Elementwise::Subtract, context)), {-2, -2}, context));
    CHECK(entries(decided(t::elementwise(a, b, t::Elementwise::Multiply, context)), {8, 15}, context));
    CHECK(entries(decided(t::elementwise(b, a, t::Elementwise::Power, context)), {16, 125}, context));
    const auto quotient = decided(t::elementwise(a, b, t::Elementwise::Divide, context));
    CHECK(value(numeric_equal(value(quotient.child(0)), value(parse("1/2", context)), context)));
    CHECK(value(numeric_equal(value(quotient.child(1)), value(parse("3/5", context)), context)));
    CHECK(entries(decided(t::scale(a, number(-2, context), context)), {-4, -6}, context));
    const auto selected = value(t::slice(cube, {0, 0, 1}, {2, 2, 2}, context));
    CHECK(scalar(decided(t::sum(selected, context)), 20, context));
    CHECK(entries(decided(t::contract(selected, selected, {0, 1, 2}, {0, 1, 2}, context)), {120}, context));
    return true;
}

bool axis_reductions() {
    Context context;
    const auto a = tensor({2, 2, 1, 3}, {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}, context);
    const auto rows = decided(t::sum_axis(a, 3, context));
    CHECK(dimensions(rows, {2, 2, 1}) && entries(rows, {6, 15, 24, 33}, context));
    const auto columns = decided(t::sum_axis(a, {2, 0}, false, context));
    CHECK(columns.kind() == ExpressionKind::Matrix && columns.shape()->rows == 2 && columns.shape()->cols == 3);
    CHECK(entries(columns, {8, 10, 12, 14, 16, 18}, context));
    const auto line = decided(t::sum_axis(columns, 1, context));
    CHECK(dimensions(line, {2}) && entries(line, {30, 48}, context));
    CHECK(scalar(decided(t::sum_axis(line, 0, context)), 78, context));
    const auto retained = decided(t::sum_axis(a, {3, 0}, true, context));
    CHECK(dimensions(retained, {1, 2, 1, 1}) && entries(retained, {30, 48}, context));
    CHECK(entries(decided(t::elementwise(a, retained, t::Elementwise::Subtract, context)),
        {-29, -28, -27, -44, -43, -42, -23, -22, -21, -38, -37, -36}, context));
    CHECK(same_structure(a, decided(t::sum_axis(a, {}, false, context))));
    CHECK(scalar(decided(t::sum_axis(a, {3, 0, 2, 1}, false, context)), 78, context));
    const auto all = decided(t::sum_axis(a, {0, 1, 2, 3}, true, context));
    CHECK(dimensions(all, {1, 1, 1, 1}) && entries(all, {78}, context));
    const auto strided = value(t::slice(a, {0, 0, 0, 1}, {2, 2, 1, 3}, context));
    CHECK(entries(decided(t::sum_axis(strided, {0, 3}, false, context)), {22, 34}, context));
    CHECK(entries(decided(t::reduce(strided, t::Reduction::Minimum, {3, 0}, false, context)), {2, 5}, context));
    CHECK(entries(decided(t::reduce(strided, t::Reduction::Maximum, {0, 3}, true, context)), {9, 12}, context));
    const auto lengths = tensor({2, 1, 2}, {3, 4, 5, 12}, context);
    CHECK(entries(decided(t::reduce(lengths, t::Reduction::Norm, {1, 2}, false, context)), {5, 13}, context));
    const auto rank = std::vector<std::size_t>(24, 1);
    const auto high = tensor(rank, {17}, context);
    CHECK(*decided(t::sum_axis(high, 22, context)).shape()->dimensions == std::vector<std::size_t>(23, 1));
    CHECK(fails(t::sum_axis(a, {2, 2}, true, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::sum_axis(a, {0, 4}, false, context), ErrorCode::InvalidArgument));
    return true;
}

bool empty_dimensions_and_broadcast() {
    Context context;
    const auto empty = tensor({2, 0, 3}, {}, context);
    CHECK(value(display(empty, context)) == "tensor(vector(2,0,3))");
    CHECK(same_structure(empty, value(parse(value(display(empty, context)), context))));
    CHECK(same_structure(empty, value(decode(value(encode(empty, context)), context))));
    CHECK(dimensions(value(t::reshape(empty, {0, 6}, context)), {0, 6}));
    CHECK(dimensions(value(t::permute(empty, {2, 0, 1}, context)), {3, 2, 0}));
    CHECK(fails(t::element_at(empty, {0, 0, 0}, context), ErrorCode::InvalidArgument));
    CHECK(scalar(decided(t::sum(empty, context)), 0, context));
    CHECK(scalar(decided(t::norm(empty, context)), 0, context));
    CHECK(fails(t::minimum(empty, context), ErrorCode::Domain));
    CHECK(fails(t::maximum(empty, context), ErrorCode::Domain));
    const auto zeros = decided(t::sum_axis(empty, 1, context));
    CHECK(zeros.shape()->rows == 2 && zeros.shape()->cols == 3 && entries(zeros, {0, 0, 0, 0, 0, 0}, context));
    CHECK(dimensions(decided(t::sum_axis(empty, {0, 2}, false, context)), {0}));
    CHECK(dimensions(decided(t::sum_axis(empty, {0}, true, context)), {1, 0, 3}));
    CHECK(entries(decided(t::sum_axis(empty, {2, 1}, false, context)), {0, 0}, context));
    CHECK(scalar(decided(t::sum_axis(empty, {1, 0, 2}, false, context)), 0, context));
    CHECK(dimensions(decided(t::reduce(empty, t::Reduction::Minimum, {0}, true, context)), {1, 0, 3}));
    CHECK(fails(t::reduce(empty, t::Reduction::Minimum, {1}, true, context), ErrorCode::Domain));
    CHECK(entries(decided(t::contract(tensor({2, 0}, {}, context), tensor({0, 3}, {}, context),
        {1}, {0}, context)), {0, 0, 0, 0, 0, 0}, context));
    const auto mode = decided(t::mode_product(empty, value(matrix(1, 0, {}, context)), 1, context));
    CHECK(dimensions(mode, {2, 1, 3}) && entries(mode, {0, 0, 0, 0, 0, 0}, context));
    const auto a = tensor({2, 1, 2}, {10, 20, 30, 40}, context), b = tensor({3, 1}, {1, 2, 3}, context);
    const auto difference = decided(t::elementwise(a, b, t::Elementwise::Subtract, context));
    CHECK(dimensions(difference, {2, 3, 2}));
    CHECK(entries(difference, {9, 19, 8, 18, 7, 17, 29, 39, 28, 38, 27, 37}, context));
    CHECK(entries(decided(t::elementwise(number(4, context), b, t::Elementwise::Subtract, context)), {3, 2, 1}, context));
    CHECK(entries(decided(t::elementwise(a, number(2, context), t::Elementwise::Divide, context)), {5, 10, 15, 20}, context));
    const auto row = tensor({1, 3}, {1, 2, 3}, context);
    CHECK(dimensions(decided(t::elementwise(row, empty, t::Elementwise::Multiply, context)), {2, 0, 3}));
    CHECK(fails(t::elementwise(empty, b, t::Elementwise::Add, context), ErrorCode::InvalidArgument));
    const auto selected = value(t::slice(a, {0, 0, 1}, {2, 1, 1}, context));
    CHECK(dimensions(selected, {2, 1, 0}) && dimensions(value(t::reshape(selected, {0}, context)), {0}));
    return true;
}

bool precision_codec_and_scope() {
    Context context;
    const auto big = value(import_binary64(10000000000000000.0, context));
    const auto negative = value(import_binary64(-10000000000000000.0, context));
    const auto input = value(t::from_flat(std::vector<Expression>{big, number(1, context), negative}, {3}, context));
    const auto ones = tensor({3}, {1, 1, 1}, context);
    const auto contracted = decided(t::contract(input, ones, {0}, {0}, context));
    CHECK(entries(contracted, {1}, context));
    CHECK(contracted.precision() == 15 && value(contracted.child(0)).precision() == 15);
    CHECK(scalar(decided(t::sum(input, context)), 1, context));
    const auto cancellation = value(t::from_flat(std::vector<Expression>{big, number(1, context),
        negative, number(0, context)}, {2, 1, 2}, context));
    const auto multi = decided(t::sum_axis(cancellation, {2, 0}, false, context));
    CHECK(dimensions(multi, {1}) && entries(multi, {1}, context) && multi.precision() == 15);
    const auto coefficient = value(matrix(1, 3, {number(1, context), number(1, context), number(1, context)}, context));
    CHECK(entries(decided(t::mode_product(input, coefficient, 0, context)), {1}, context));
    const auto rational = value(t::from_flat(std::vector<Expression>{value(parse("1/3", context)), value(parse("2/3", context))}, {2}, context));
    CHECK(scalar(decided(t::sum(rational, context)), 1, context));
    CHECK(decided(t::sum(rational, context)).precision() == 0);
    const auto low = value(approximate(value(exact("1.2345", context)), 3, context));
    const auto mixed = value(t::from_flat(std::vector<Expression>{low, big, value(import_binary64(-0.0, context)), value(exact("1.2300", context))}, {2, 2}, context));
    const auto encoded = value(encode(mixed, context));
    CHECK(same_structure(value(decode(encoded, context)), mixed));
    const auto presented = value(parse(value(display(mixed, context)), context));
    CHECK(dimensions(presented, {2, 2}));
    CHECK(presented.precision() == 0);
    for (std::size_t i = 0; i < mixed.child_count(); ++i)
        CHECK(value(numeric_equal(value(presented.child(i)), value(mixed.child(i)), context)));
    const auto rounded = value(approximate(mixed, 2, context));
    CHECK(dimensions(rounded, {2, 2}));
    CHECK(rounded.precision() == 2);
    CHECK(value(rounded.child(2)).number_properties()->signbit);
    CHECK(same_structure(value(decode(value(encode(rounded, context)), context)), rounded));
    CHECK(dimensions(value(parse("tensor(vector(floor(2.9),approximate(2,15)),1,2,3,4)", context)), {2, 2}));
    const auto coarse = value(t::from_flat(std::vector<Expression>{low, number(2, context)}, {2}, context));
    const auto fine = value(approximate(tensor({2}, {3, 4}, context), 15, context));
    const auto product = decided(t::elementwise(coarse, fine, t::Elementwise::Multiply, context));
    CHECK(value(product.child(0)).precision() == 15 && value(product.child(1)).precision() == 15);
    CHECK(value(numeric_equal(value(product.child(0)), value(exact("3.69", context)), context)));
    const auto scaled = decided(t::scale(coarse, value(approximate(number(1, context), 20, context)), context));
    CHECK(value(scaled.child(0)).precision() == 20 && value(scaled.child(1)).precision() == 20);
    CHECK(decided(t::minimum(coarse, context)).precision() == 3);
    CHECK(decided(t::maximum(mixed, context)).precision() == 15);
    const auto axis_sum = decided(t::sum_axis(value(t::reshape(input, {3, 1, 1}, context)), 0, context));
    CHECK(axis_sum.kind() == ExpressionKind::Matrix && entries(axis_sum, {1}, context));
    CHECK(value(axis_sum.child(0)).precision() == 15);
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto symbols = value(t::from_flat(std::vector<Expression>{x, y, number(1, context), number(2, context)}, {2, 2}, context));
    const auto selected = value(t::slice(symbols, {0, 1}, {2, 2}, context));
    const auto free = value(free_variables(selected, context));
    CHECK(free.size() == 1 && same_structure(free[0], y));
    const auto replaced = value(substitute(selected, value(rule(y, number(7, context), context)), context));
    CHECK(dimensions(replaced, {2, 1}));
    CHECK(entries(replaced, {7, 2}, context));
    const auto simplified = value(semantics::simplify(value(parse("tensor(vector(2),y-y,2)", context)), context));
    CHECK(entries(simplified.expression(), {0, 2}, context));
    CHECK(value(semantics::query(selected, semantics::Property::Defined, context)).verdict() == semantics::Verdict::Proven);
    const auto uncertain = value(t::minimum(value(t::from_flat(std::vector<Expression>{x}, {1}, context)), context));
    CHECK(!uncertain);
    return true;
}

bool invalid_and_budgeted() {
    Context context;
    const auto a = tensor({2, 2}, {1, 2, 3, 4}, context);
    const auto one = number(1, context);
    CHECK(fails(t::from_flat(std::vector<Expression>{one}, {}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::from_flat(std::vector<Expression>{one}, {0}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::from_flat(std::vector<Expression>{one}, {2}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::from_flat(std::vector<Expression>{one}, {std::numeric_limits<std::size_t>::max(), 2}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::from_flat(one, {1}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::element_at(a, {2, 0}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::element_at(a, {0}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::permute(a, {0, 0}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::permute(a, {0, 2}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::slice(a, {0, 2}, {2, 1}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::slice(a, {0, 0}, {2, 3}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::reshape(a, {3}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::contract(a, a, {0, 0}, {0, 1}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::contract(a, a, {2}, {0}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::contract(a, a, {0}, {}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::contract(a, tensor({3}, {1, 2, 3}, context), {0}, {0}, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::sum_axis(a, 2, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::mode_product(a, value(matrix(1, 1, {one}, context)), 0, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::elementwise(a, tensor({4}, {1, 2, 3, 4}, context), t::Elementwise::Add, context), ErrorCode::InvalidArgument));
    CHECK(fails(t::elementwise(tensor({1}, {1}, context), tensor({1}, {0}, context), t::Elementwise::Divide, context), ErrorCode::Domain));
    CHECK(fails(t::elementwise(tensor({1}, {0}, context), tensor({1}, {0}, context), t::Elementwise::Power, context), ErrorCode::Domain));
    const auto half = value(t::from_flat(std::vector<Expression>{value(parse("1/2", context))}, {1}, context));
    CHECK(fails(t::elementwise(tensor({1}, {-1}, context), half, t::Elementwise::Power, context), ErrorCode::Domain));
    const auto inf = value(infinity(InfinitySign::Positive, context));
    CHECK(fails(t::minimum(value(t::from_flat(std::vector<Expression>{inf}, {1}, context)), context), ErrorCode::Domain));
    CHECK(!parse("tensor(vector(-1),1)", context));
    CHECK(!parse("tensor(vector(1/2),1)", context));
    CHECK(!parse("tensor(vector(9223372036854775808),1)", context));
    auto moved = a;
    const auto retained = std::move(moved);
    CHECK(fails(t::sum(moved, context), ErrorCode::InvalidArgument));
    CHECK(entries(retained, {1, 2, 3, 4}, context));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(t::reshape(a, {4}, cancelled), ErrorCode::Cancelled));
    CHECK(fails(t::contract(a, a, {1}, {0}, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_steps = 2;
    Context steps(budget);
    CHECK(fails(t::sum(a, steps), ErrorCode::ResourceLimit));
    budget = Budget{}; budget.max_expansion_terms = 3;
    Context terms(budget);
    CHECK(fails(t::contract(a, a, {}, {}, terms), ErrorCode::ResourceLimit));
    const auto empty = tensor({0, 4}, {}, context);
    CHECK(fails(t::sum_axis(empty, 0, terms), ErrorCode::ResourceLimit));
    CHECK(fails(t::elementwise(tensor({2, 1}, {1, 2}, context), tensor({2}, {1, 2}, context),
        t::Elementwise::Add, terms), ErrorCode::ResourceLimit));
    budget = Budget{}; budget.max_output_nodes = 3;
    Context nodes(budget);
    CHECK(fails(t::from_flat(std::vector<Expression>{one, one, one}, {3}, nodes), ErrorCode::ResourceLimit));
    const auto huge = value(exact("1180591620717411303424", context));
    const auto large = value(t::from_flat(std::vector<Expression>{huge}, {1}, context));
    budget = Budget{}; budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(fails(t::contract(large, large, {0}, {0}, bits), ErrorCode::ResourceLimit));
    bool wrong_thread = false;
    std::thread other([&] { wrong_thread = fails(t::sum(a, context), ErrorCode::WrongThread); });
    other.join();
    CHECK(wrong_thread);
    return true;
}
} // namespace

int unit_test_tensor(int, char **) {
    return construction_and_views() && products_and_reductions() && axis_reductions() &&
        empty_dimensions_and_broadcast() && precision_codec_and_scope() && invalid_and_budgeted() ? 0 : 1;
}
