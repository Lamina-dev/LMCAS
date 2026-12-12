#include <lmcas/sparse.hpp>
#include <lmcas/text.hpp>
#include <lmcas/semantics.hpp>

#include <cstdio>
#include <cstdlib>
#include <limits>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
namespace s = lmcas::sparse;
template<class T> T value(Outcome<T> result) {
    if (!result) { std::fprintf(stderr, "unexpected failure: %s\n", result.error().message); std::abort(); }
    return std::move(result).value();
}
template<class T> T decided(Outcome<std::optional<T>> result) {
    auto output = value(std::move(result));
    if (!output) { std::fprintf(stderr, "unexpected undecided sparse result\n"); std::abort(); }
    return std::move(*output);
}
template<class T> bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}
Expression number(std::int64_t n, Context &context) { return value(integer(n, context)); }
Expression dense(std::size_t rows, std::size_t columns, std::initializer_list<std::int64_t> entries, Context &context) {
    std::vector<Expression> values;
    for (auto n : entries) values.push_back(number(n, context));
    return value(matrix(rows, columns, std::move(values), context));
}
Expression rhs(std::initializer_list<std::int64_t> entries, Context &context) {
    std::vector<Expression> values;
    for (auto n : entries) values.push_back(number(n, context));
    return value(vector(std::move(values), context));
}
s::Matrix sparse(const Expression &input, Context &context) {
    return decided(s::from_dense(input, number(0, context), context));
}
bool equal(const Expression &a, const Expression &b, Context &context) { return value(numeric_equal(a, b, context)); }
bool entries(const Expression &input, std::initializer_list<std::int64_t> expected, Context &context) {
    CHECK(input.child_count() == expected.size());
    std::size_t i = 0;
    for (auto n : expected) CHECK(equal(value(input.child(i++)), number(n, context), context));
    return true;
}
/* This certificate uses only scalar operations and the original dense input,
 * not sparse multiplication or a second factorization of the implementation. */
bool residual(const Expression &a, const Expression &x, const Expression &b, Context &context) {
    CHECK(a.shape()->cols == x.child_count());
    for (std::size_t row = 0; row < a.shape()->rows; ++row) {
        auto total = number(0, context);
        for (std::size_t col = 0; col < a.shape()->cols; ++col)
            total = value(add(total, value(multiply(value(a.child(row * a.shape()->cols + col)), value(x.child(col)), context)), context));
        CHECK(equal(total, value(b.child(row)), context));
    }
    return true;
}

bool storage_and_lifetime() {
    Context context;
    auto a = decided(s::from_triplets(3, 4, {{2, 3, number(7, context)}, {0, 1, number(3, context)},
        {0, 1, number(-3, context)}, {1, 2, number(4, context)}, {0, 0, number(0, context)}}, context));
    CHECK(a.rows() == 3 && a.columns() == 4 && a.stored_entries() == 4 && a.precision() == 0);
    const auto list = value(s::triplets(a, context));
    CHECK(list.size() == 4 && list[0].row == 0 && list[0].column == 0 && list[1].column == 1);
    CHECK(equal(list[1].value, number(0, context), context));
    CHECK(s::same_structure(a, decided(s::from_triplets(3, 4, list, context))));
    const auto transposed = value(s::transpose(a, context));
    CHECK(transposed.rows() == 4 && transposed.columns() == 3 && transposed.stored_entries() == 4);
    CHECK(s::same_structure(a, value(s::transpose(transposed, context))));
    CHECK(s::structural_hash(a) == s::structural_hash(value(s::transpose(transposed, context))));
    CHECK(entries(value(s::to_dense(a, context)), {0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 7}, context));
    CHECK(entries(value(s::diagonal(a, context)), {0, 0, 0}, context));
    CHECK(equal(value(s::element_at(a, 2, 3, context)), number(7, context), context));
    CHECK(equal(value(s::element_at(a, 2, 2, context)), number(0, context), context));
    const auto no_zeros = sparse(value(s::to_dense(a, context)), context);
    CHECK(no_zeros.stored_entries() == 2 && !s::same_structure(a, no_zeros));
    const auto survivor = [] {
        Context temporary;
        return decided(s::from_triplets(2, 2, {{1, 0, value(parse("3/7", temporary))}}, temporary));
    }();
    CHECK(equal(value(s::element_at(survivor, 1, 0, context)), value(parse("3/7", context)), context));
    const auto boundary = decided(s::from_dense(dense(2, 3, {-3, -2, -1, 0, 2, 3}, context), number(2, context), context));
    CHECK(boundary.stored_entries() == 2);
    CHECK(entries(value(s::to_dense(boundary, context)), {-3, 0, 0, 0, 0, 3}, context));
    const auto empty = decided(s::from_triplets(2, 3, {}, context));
    CHECK(empty.stored_entries() == 0 && entries(value(s::to_dense(empty, context)), {0, 0, 0, 0, 0, 0}, context));
    return true;
}

bool arithmetic_and_precision() {
    Context context;
    const auto ad = dense(2, 3, {1, 0, 2, 0, -1, 3}, context), bd = dense(3, 2, {2, 1, 4, 0, -1, 2}, context);
    const auto a = sparse(ad, context), b = sparse(bd, context);
    const auto c = decided(s::multiply(a, b, context));
    CHECK(entries(value(s::to_dense(c, context)), {0, 5, -7, 6}, context));
    const auto product = value(s::to_dense(c, context));
    for (std::size_t row = 0; row < 2; ++row)
        for (std::size_t col = 0; col < 2; ++col) {
            auto total = number(0, context);
            for (std::size_t k = 0; k < 3; ++k)
                total = value(add(total, value(multiply(value(ad.child(row * 3 + k)), value(bd.child(k * 2 + col)), context)), context));
            CHECK(equal(total, value(product.child(row * 2 + col)), context));
        }
    CHECK(entries(decided(s::multiply(a, bd, context)), {0, 5, -7, 6}, context));
    CHECK(entries(decided(s::multiply(a, rhs({2, 3, 4}, context), context)), {10, 9}, context));
    CHECK(entries(value(s::to_dense(decided(s::add(a, a, context)), context)), {2, 0, 4, 0, -2, 6}, context));
    const auto zero = decided(s::subtract(a, a, context));
    CHECK(zero.stored_entries() == a.stored_entries());
    CHECK(entries(value(s::to_dense(zero, context)), {0, 0, 0, 0, 0, 0}, context));
    CHECK(entries(value(s::to_dense(decided(s::scale(a, number(-2, context), context)), context)), {-2, 0, -4, 0, 2, -6}, context));
    CHECK(equal(decided(s::norm(sparse(dense(1, 2, {3, 4}, context), context), context)), number(5, context), context));
    auto p3 = [&](std::int64_t n) { return value(approximate(number(n, context), 3, context)); };
    const auto cancelled = decided(s::from_triplets(1, 1, {{0, 0, p3(1000000)}, {0, 0, p3(1)}, {0, 0, p3(-1000000)}}, context));
    CHECK(cancelled.precision() == 3);
    CHECK(equal(value(s::element_at(cancelled, 0, 0, context)), number(1, context), context));
    const auto imported = value(import_binary64(1e16, context));
    const auto imported_negative = value(import_binary64(-1e16, context));
    const auto ffi = decided(s::from_triplets(1, 1, {{0, 0, imported}, {0, 0, number(1, context)}, {0, 0, imported_negative}}, context));
    CHECK(equal(value(s::element_at(ffi, 0, 0, context)), number(1, context), context));
    const auto row = decided(s::from_triplets(1, 3, {{0, 0, p3(1000000)}, {0, 1, p3(1)}, {0, 2, p3(-1000000)}}, context));
    const auto column = decided(s::from_triplets(3, 1, {{0, 0, number(1, context)}, {1, 0, number(1, context)},
        {2, 0, value(approximate(number(1, context), 15, context))}}, context));
    const auto once = decided(s::multiply(row, column, context));
    CHECK(once.precision() == 15 && equal(value(s::element_at(once, 0, 0, context)), number(1, context), context));
    const auto globally_rounded = decided(s::add(row, row, context));
    CHECK(globally_rounded.precision() == 3);
    const auto retained = decided(s::from_triplets(1, 1, {{0, 0, imported}}, context));
    CHECK(lmcas::same_structure(imported, value(s::element_at(value(s::transpose(retained, context)), 0, 0, context))));
    CHECK(entries(decided(s::multiply(row, rhs({1, 1, 1}, context), context)), {1}, context));
    const auto exact_high = decided(s::from_triplets(1, 1, {{0, 0, value(exact("123456789012345678901234567890", context))}}, context));
    CHECK(decided(s::scale(exact_high, number(2, context), context)).precision() == 0);
    return true;
}

bool direct_solves() {
    Context context;
    const auto pivoted = dense(3, 3, {0, 2, 1, 1, 1, 0, 2, 0, 3}, context), b = rhs({3, 2, 5}, context);
    auto x = decided(s::solve(sparse(pivoted, context), b, s::DirectMethod::LU, context));
    CHECK(entries(x, {1, 1, 1}, context) && residual(pivoted, x, b, context));
    const auto spd = dense(4, 4, {4, 1, 0, 1, 1, 4, 1, 0, 0, 1, 4, 1, 1, 0, 1, 4}, context);
    const auto sb = rhs({1, 2, 3, 4}, context);
    for (auto method : {s::DirectMethod::LU, s::DirectMethod::Cholesky}) {
        x = decided(s::solve(sparse(spd, context), sb, method, context));
        CHECK(x.precision() == 0 && residual(spd, x, sb, context));
    }
    const auto tiny = value(exact("1e-60", context));
    const auto td = value(matrix(2, 2, {tiny, number(0, context), number(0, context), number(2, context)}, context));
    const auto tb = value(vector({tiny, number(4, context)}, context));
    for (auto method : {s::DirectMethod::LU, s::DirectMethod::Cholesky}) {
        x = decided(s::solve(sparse(td, context), tb, method, context));
        CHECK(entries(x, {1, 2}, context) && residual(td, x, tb, context));
        CHECK(fails(s::solve(sparse(dense(2, 2, {1, 2, 2, 4}, context), context), rhs({1, 2}, context), method, context), ErrorCode::Domain));
    }
    CHECK(fails(s::solve(sparse(pivoted, context), b, s::DirectMethod::Cholesky, context), ErrorCode::Domain));
    CHECK(fails(s::solve(sparse(dense(2, 2, {1, 0, 0, -1}, context), context), rhs({1, 1}, context), s::DirectMethod::Cholesky, context), ErrorCode::Domain));
    const auto pd = value(matrix(2, 2, {value(approximate(number(2, context), 3, context)), number(0, context),
        number(0, context), value(approximate(number(4, context), 15, context))}, context));
    for (auto method : {s::DirectMethod::LU, s::DirectMethod::Cholesky}) {
        x = decided(s::solve(sparse(pd, context), rhs({2, 8}, context), method, context));
        CHECK(x.precision() == 15 && entries(x, {1, 2}, context));
    }
    return true;
}

bool low_fill_budget() {
    Context context;
    constexpr std::size_t n = 192;
    const auto two = number(2, context), negative = number(-1, context), one = number(1, context), zero = number(0, context);
    std::vector<s::Triplet> input;
    std::vector<Expression> right(n, zero);
    right.front() = right.back() = one;
    for (std::size_t i = 0; i < n; ++i) {
        input.push_back({i, i, two});
        if (i) input.push_back({i, i - 1, negative});
        if (i + 1 < n) input.push_back({i, i + 1, negative});
    }
    const auto a = decided(s::from_triplets(n, n, std::move(input), context));
    const auto b = value(vector(std::move(right), context));
    Budget budget;
    budget.max_expansion_terms = 1400;
    budget.max_output_nodes = 1400;
    for (auto method : {s::DirectMethod::LU, s::DirectMethod::Cholesky}) {
        Context limited(budget);
        const auto x = decided(s::solve(a, b, method, limited));
        CHECK(x.child_count() == n);
        for (std::size_t i = 0; i < n; ++i) {
            CHECK(equal(value(x.child(i)), one, context));
            auto total = value(multiply(two, value(x.child(i)), context));
            if (i) total = value(subtract(total, value(x.child(i - 1)), context));
            if (i + 1 < n) total = value(subtract(total, value(x.child(i + 1)), context));
            CHECK(equal(total, value(b.child(i)), context));
        }
    }
    Context limited(budget);
    CHECK(fails(s::to_dense(a, limited), ErrorCode::ResourceLimit));
    const auto empty = decided(s::from_triplets(n, 1, {}, context));
    const auto row = value(matrix(1, n, std::vector<Expression>(n, one), context));
    budget = Budget{};
    budget.max_steps = 4096;
    budget.max_output_nodes = n * n * 3;
    budget.max_expansion_terms = n * n * 3;
    Context dense_output(budget);
    CHECK(fails(s::multiply(empty, row, dense_output), ErrorCode::ResourceLimit));
    return true;
}

bool symbolic_and_failures() {
    Context context;
    const auto one = number(1, context), x = value(symbol("x", context));
    const auto symbolic = decided(s::from_triplets(1, 1, {{0, 0, x}}, context));
    CHECK(lmcas::same_structure(value(s::element_at(symbolic, 0, 0, context)), x));
    CHECK(!value(s::scale(symbolic, one, context)));
    CHECK(!value(s::solve(symbolic, rhs({1}, context), s::DirectMethod::LU, context)));
    CHECK(!value(s::from_dense(dense(1, 1, {1}, context), x, context)));
    const auto rounded_x = value(approximate(x, 3, context));
    const auto retained_x = decided(s::from_triplets(1, 1, {{0, 0, rounded_x}}, context));
    CHECK(lmcas::same_structure(value(s::element_at(retained_x, 0, 0, context)), rounded_x));
    CHECK(!value(s::from_triplets(1, 1, {{0, 0, rounded_x}, {0, 0, one}}, context)));
    const auto assumptions = value(Assumptions::create({{x, semantics::Property::Real}, {x, semantics::Property::Positive}}, context));
    Context declared({}, {}, assumptions);
    CHECK(value(s::scale(symbolic, one, declared)).has_value());
    CHECK(value(s::solve(symbolic, rhs({1}, context), s::DirectMethod::Cholesky, declared)).has_value());
    const auto a = sparse(dense(2, 2, {2, 0, 0, 3}, context), context);
    CHECK(fails(s::from_triplets(0, 1, {}, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::from_triplets(1, 0, {}, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::from_triplets(1, 1, {{1, 0, one}}, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::from_triplets(1, 1, {{0, 1, one}}, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::from_triplets(1, 1, {{0, 0, rhs({1}, context)}}, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::from_triplets(std::numeric_limits<std::size_t>::max(), 1, {}, context), ErrorCode::ResourceLimit));
    CHECK(fails(s::element_at(a, 2, 0, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::from_dense(dense(1, 1, {1}, context), number(-1, context), context), ErrorCode::Domain));
    CHECK(fails(s::from_dense(dense(1, 1, {1}, context), value(infinity(InfinitySign::Positive, context)), context), ErrorCode::Domain));
    CHECK(fails(s::add(a, symbolic, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::multiply(a, symbolic, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::solve(a, rhs({1}, context), s::DirectMethod::LU, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::solve(a, rhs({1, 1}, context), static_cast<s::DirectMethod>(100), context), ErrorCode::InvalidArgument));
    auto moved = a;
    const auto retained = std::move(moved);
    CHECK(fails(s::transpose(moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::scale(moved, one, context), ErrorCode::InvalidArgument));
    CHECK(retained.rows() == 2);
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(s::from_triplets(1, 1, {{0, 0, one}}, cancelled), ErrorCode::Cancelled));
    CHECK(fails(s::solve(a, rhs({1, 1}, context), s::DirectMethod::LU, cancelled), ErrorCode::Cancelled));
    bool wrong = false;
    std::thread other([&] { wrong = fails(s::to_dense(a, context), ErrorCode::WrongThread); });
    other.join();
    CHECK(wrong);
    Budget budget;
    budget.max_steps = 2;
    Context steps(budget);
    CHECK(fails(s::transpose(a, steps), ErrorCode::ResourceLimit));
    budget = Budget{}; budget.max_output_nodes = 2;
    Context nodes(budget);
    CHECK(fails(s::from_triplets(1, 1, {{0, 0, one}}, nodes), ErrorCode::ResourceLimit));
    const auto tall = sparse(dense(4, 1, {1, 1, 1, 1}, context), context);
    const auto wide = sparse(dense(1, 4, {1, 1, 1, 1}, context), context);
    budget = Budget{}; budget.max_expansion_terms = 20;
    Context fill(budget);
    CHECK(fails(s::multiply(tall, wide, fill), ErrorCode::ResourceLimit));
    budget = Budget{}; budget.max_expansion_terms = 2;
    Context terms(budget);
    CHECK(fails(s::multiply(a, a, terms), ErrorCode::ResourceLimit));
    const auto huge = decided(s::from_triplets(1, 1, {{0, 0, value(exact("1180591620717411303424", context))}}, context));
    budget = Budget{}; budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(fails(s::multiply(huge, huge, bits), ErrorCode::ResourceLimit));
    Context recovered;
    CHECK(entries(decided(s::solve(a, rhs({2, 3}, context), s::DirectMethod::LU, recovered)), {1, 1}, context));
    return true;
}
} // namespace

int main() {
    return storage_and_lifetime() && arithmetic_and_precision() && direct_solves() && low_fill_budget() && symbolic_and_failures() ? 0 : 1;
}
