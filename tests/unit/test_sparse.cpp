#include <lmcas/sparse.hpp>
#include <lmcas/text.hpp>
#include <lmcas/semantics.hpp>

#include <cstdio>
#include <cstdlib>
#include <limits>
#include <thread>

#include "support/check.hpp"
#include "support/outcome.hpp"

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
using test::fails;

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
    CHECK(decided(s::nonzero_count(a, context)) == 2);
    const auto list = value(s::triplets(a, context));
    CHECK(list.size() == 4 && list[0].row == 0 && list[0].column == 0 && list[1].column == 1);
    CHECK(equal(list[1].value, number(0, context), context));
    CHECK(s::same_structure(a, decided(s::from_triplets(3, 4, list, context))));
    const auto transposed = value(s::transpose(a, context));
    CHECK(transposed.rows() == 4 && transposed.columns() == 3 && transposed.stored_entries() == 4);
    CHECK(decided(s::nonzero_count(transposed, context)) == 2);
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
    CHECK(c.stored_entries() == 4 && decided(s::nonzero_count(c, context)) == 3);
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
    const auto negative_zero = value(import_binary64(-0.0, 17, context));
    const auto tiny = value(exact("1e-400", context));
    const auto mixed = decided(s::from_triplets(1, 3, {{0, 0, negative_zero}, {0, 1, p3(1)},
        {0, 1, number(-1, context)}, {0, 2, tiny}}, context));
    const auto stored = value(s::triplets(mixed, context));
    CHECK(stored.size() == 3 && lmcas::same_structure(stored[0].value, negative_zero));
    CHECK(stored[1].value.precision() == 3 && equal(stored[1].value, number(0, context), context));
    CHECK(decided(s::nonzero_count(mixed, context)) == 1);
    const auto compact = sparse(value(s::to_dense(mixed, context)), context);
    CHECK(compact.stored_entries() == 1 && equal(value(s::element_at(compact, 0, 2, context)), tiny, context));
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
    const auto wide = decided(s::from_triplets(2, 1000000000, {{0, 999999999, number(2, context)},
        {1, 7, number(0, context)}, {1, 999999999, number(-2, context)}, {1, 2, number(3, context)}}, context));
    const auto scatter = decided(s::multiply(sparse(dense(1, 2, {1, 1}, context), context), wide, context));
    const auto list = value(s::triplets(scatter, context));
    CHECK(list.size() == 3 && list[0].column == 2 && list[1].column == 7 && list[2].column == 999999999);
    CHECK(equal(list[0].value, number(3, context), context) && decided(s::nonzero_count(scatter, context)) == 1);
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

bool factorizations() {
    Context context;
    const auto a = sparse(dense(3, 3, {2, 1, 1, 4, 2, 5, 2, 3, 2}, context), context);
    const auto lu = decided(s::lu(a, context));
    CHECK(entries(value(s::to_dense(lu.permutation, context)), {1, 0, 0, 0, 0, 1, 0, 1, 0}, context));
    CHECK(entries(value(s::to_dense(lu.lower, context)), {1, 0, 0, 1, 1, 0, 2, 0, 1}, context));
    CHECK(entries(value(s::to_dense(lu.upper, context)), {2, 1, 1, 0, 2, 1, 0, 0, 3}, context));
    const auto b = dense(3, 2, {2, 1, 4, 5, 2, 2}, context);
    CHECK(entries(decided(s::lu_solve(lu, b, context)), {1, 0, 0, 0, 0, 1}, context));
    CHECK(entries(decided(s::solve(a, b, s::DirectMethod::LU, context)), {1, 0, 0, 0, 0, 1}, context));
    const auto spd = dense(2, 2, {4, 1, 1, 3}, context);
    CHECK(entries(decided(s::solve(sparse(spd, context), spd, s::DirectMethod::Cholesky, context)), {1, 0, 0, 1}, context));
    const auto singular = sparse(dense(2, 2, {0, 1, 0, 2}, context), context);
    const auto partial = decided(s::lu(singular, context));
    CHECK(entries(value(s::to_dense(partial.upper, context)), {0, 1, 0, 2}, context));
    CHECK(fails(s::lu_solve(partial, rhs({1, 2}, context), context), ErrorCode::Domain));

    // A^T (16,-12,15) = 0. The first RHS is inconsistent; the second is exact.
    const auto tall = sparse(dense(3, 2, {3, 0, 4, 5, 0, 4}, context), context);
    const auto qr = decided(s::qr(tall, context));
    CHECK(qr.orthogonal.rows() == 3 && qr.orthogonal.columns() == 2 && qr.orthogonal.stored_entries() == 5);
    const auto scaled = decided(s::scale(qr.orthogonal, number(25, context), context));
    CHECK(entries(value(s::to_dense(scaled, context)), {15, -12, 20, 9, 0, 20}, context));
    CHECK(entries(value(s::to_dense(qr.upper, context)), {5, 4, 0, 5}, context));
    const auto right = dense(3, 2, {22, 9, -9, 22, 11, 8}, context);
    CHECK(entries(decided(s::qr_solve(qr, right, context)), {2, 3, -1, 2}, context));
    const auto solution = decided(s::solve(tall, right, s::DirectMethod::QR, context));
    CHECK(solution.kind() == ExpressionKind::Matrix && solution.shape()->rows == 2 && solution.shape()->cols == 2);
    CHECK(entries(solution, {2, 3, -1, 2}, context));
    const auto wide = value(s::transpose(tall, context));
    const auto minimum = decided(s::solve(wide, rhs({30, -1}, context), s::DirectMethod::QR, context));
    CHECK(entries(minimum, {6, 3, -4}, context));
    const auto wide_qr = decided(s::qr(wide, context));
    CHECK(wide_qr.orthogonal.columns() == 2 && wide_qr.upper.columns() == 3);
    CHECK(entries(value(s::to_dense(decided(s::multiply(wide_qr.orthogonal, wide_qr.upper, context)), context)),
        {3, 4, 0, 0, 5, 4}, context));
    CHECK(entries(decided(s::qr_solve(wide_qr, rhs({30, -1}, context), context)), {6, 3, -4}, context));
    CHECK(fails(s::lu(tall, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::qr_solve({qr.orthogonal, lu.upper}, right, context), ErrorCode::InvalidArgument));
    const auto dependent = sparse(dense(3, 2, {1, 2, 0, 0, 3, 6}, context), context);
    CHECK(decided(s::rank(dependent, context)) == 1);
    CHECK(entries(decided(s::solve(dependent, rhs({8, 7, 14}, context), s::DirectMethod::QR, context)), {1, 2}, context));
    CHECK(entries(decided(s::solve(value(s::transpose(dependent, context)), rhs({12, 19}, context),
        s::DirectMethod::QR, context)), {1, 0, 3}, context));

    const auto tiny = value(exact("1e-60", context)), one = number(1, context), two = number(2, context);
    const auto close = value(matrix(2, 2, {one, one, one, value(add(one, tiny, context))}, context));
    const auto target = value(vector({two, value(add(two, tiny, context))}, context));
    const auto exact_solution = decided(s::solve(sparse(close, context), target, s::DirectMethod::QR, context));
    CHECK(exact_solution.precision() == 0 && entries(exact_solution, {1, 1}, context));
    CHECK(decided(s::rank(sparse(close, context), context)) == 2);
    const auto approximate_rhs = value(vector({value(approximate(number(22, context), 35, context)),
        number(-9, context), number(11, context)}, context));
    const auto rounded = decided(s::solve(tall, approximate_rhs, s::DirectMethod::QR, context));
    CHECK(rounded.precision() == 35 && entries(rounded, {2, -1}, context));
    for (const auto rounding : {Rounding::Floor, Rounding::Ceiling}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context directed({}, policy);
        const auto column = decided(s::from_triplets(2, 1, {{0, 0, value(approximate(number(-1, directed), 15, directed))},
            {1, 0, one}}, directed));
        const auto factors = decided(s::qr(column, directed));
        CHECK(factors.orthogonal.precision() == 15 && factors.upper.precision() == 15);
        const auto negative = value(exact(rounding == Rounding::Floor ? "-0.707106781186548" : "-0.707106781186547", directed));
        const auto positive = value(exact(rounding == Rounding::Floor ? "0.707106781186547" : "0.707106781186548", directed));
        CHECK(equal(value(s::element_at(factors.orthogonal, 0, 0, directed)), negative, directed));
        CHECK(equal(value(s::element_at(factors.orthogonal, 1, 0, directed)), positive, directed));
    }
    return true;
}

bool deficient_qr() {
    Context context;
    const auto a = sparse(dense(3, 4, {0, 1, 2, 1, 0, 0, 0, 1, 0, 0, 0, 0}, context), context);
    const auto b = dense(3, 2, {8, -5, 3, 0, 27, 10}, context);
    const auto factor = decided(s::qr(a, context));
    CHECK(decided(s::rank(a, context)) == 2);
    CHECK(entries(value(s::to_dense(factor.upper, context)), {0, 1, 2, 1, 0, 0, 0, 1}, context));
    const auto reconstructed = decided(s::multiply(factor.orthogonal, factor.upper, context));
    CHECK(entries(value(s::to_dense(reconstructed, context)), {0, 1, 2, 1, 0, 0, 0, 1, 0, 0, 0, 0}, context));
    // The residual is supported on the zero row, x0 = 0 and 2*x1 - x2 = 0.
    for (const auto &x : {decided(s::solve(a, b, s::DirectMethod::QR, context)), decided(s::qr_solve(factor, b, context))}) {
        CHECK(x.shape()->rows == 4 && x.shape()->cols == 2);
        CHECK(entries(x, {0, 0, 1, -1, 2, -2, 3, 0}, context));
    }
    auto restored = [&](const s::Matrix &input) {
        auto triplets = value(s::triplets(input, context));
        for (auto &entry : triplets) entry.value = value(decode(value(encode(entry.value, context)), context));
        return decided(s::from_triplets(input.rows(), input.columns(), std::move(triplets), context));
    };
    const auto square = sparse(dense(2, 2, {3, 6, 4, 8}, context), context);
    const auto qr = decided(s::qr(square, context));
    CHECK(entries(decided(s::qr_solve({restored(qr.orthogonal), restored(qr.upper)}, rhs({19, 17}, context), context)), {1, 2}, context));
    const auto zero = decided(s::from_triplets(2, 3, {{0, 2, number(0, context)}}, context));
    CHECK(decided(s::rank(zero, context)) == 0 && zero.stored_entries() == 1);
    const auto empty = decided(s::qr(zero, context));
    CHECK(empty.orthogonal.stored_entries() == 1 && empty.upper.stored_entries() == 0);
    CHECK(entries(decided(s::qr_solve(empty, rhs({1, 2}, context), context)), {0, 0, 0}, context));
    CHECK(entries(decided(s::solve(value(s::transpose(zero, context)), b, s::DirectMethod::QR, context)), {0, 0, 0, 0}, context));
    const auto explicit_zero = decided(s::from_triplets(1, 3, {{0, 1, number(0, context)}}, context));
    CHECK(entries(decided(s::qr_solve({empty.orthogonal, explicit_zero}, rhs({2, 1}, context), context)), {0, 0, 0}, context));
    return true;
}

bool numerical_decomposition() {
    Context context;
    const auto zero = number(0, context), one = number(1, context);
    const auto tall = sparse(dense(3, 2, {4, 1, 1, 4, 0, 0}, context), context);
    const auto deficient = sparse(dense(2, 2, {1, 2, 2, 4}, context), context);
    const auto identity = sparse(dense(2, 2, {1, 0, 0, 1}, context), context);
    const auto empty = decided(s::from_triplets(2, 3, {}, context));
    for (const auto precision : {15, 80}) {
        const auto epsilon = value(exact(precision == 15 ? "1e-12" : "1e-77", context));
        auto close = [&](const s::Matrix &actual, const s::Matrix &expected) {
            const auto error = decided(s::norm(decided(s::subtract(actual, expected, context)), context));
            return value(numeric_compare(error, epsilon, context)) < 0;
        };
        struct Example { s::Matrix input; std::int64_t first, second; };
        for (const auto &[a, first, second] : {Example{tall, 5, 3}, Example{value(s::transpose(tall, context)), 5, 3},
                 Example{deficient, 5, 0}, Example{empty, 0, 0}}) {
            auto result = value(s::svd(a, 50, precision, context));
            CHECK(result.singular_values.precision() == precision);
            CHECK(result.left.rows() == a.rows() && result.left.columns() == 2);
            CHECK(result.right_transpose.rows() == 2 && result.right_transpose.columns() == a.columns());
            const auto sigma = value(decode(value(encode(result.singular_values, context)), context));
            CHECK(entries(sigma, {first, second}, context));
            const auto diagonal = decided(s::from_triplets(2, 2,
                {{0, 0, value(sigma.child(0))}, {1, 1, value(sigma.child(1))}}, context));
            const auto &u = result.left, &vt = result.right_transpose;
            const auto scaled = decided(s::multiply(u, diagonal, context));
            CHECK(close(decided(s::multiply(scaled, vt, context)), a));
            CHECK(close(decided(s::multiply(value(s::transpose(u, context)), u, context)), identity));
            CHECK(close(decided(s::multiply(vt, value(s::transpose(vt, context)), context)), identity));
        }
    }
    const auto tiny = value(exact("1e-40", context));
    const auto scaled = decided(s::from_triplets(2, 2, {{0, 0, tiny}, {1, 1, one}}, context));
    const auto small = value(s::diagnostics(scaled, zero, 5, 15, context));
    CHECK(small.effective_rank == 1 && equal(small.cutoff, value(exact("2e-14", context)), context));
    CHECK(equal(small.condition_number, value(infinity(InfinitySign::Positive, context)), context));
    const auto high = value(s::diagnostics(scaled, zero, 5, 80, context));
    CHECK(high.effective_rank == 2 && equal(high.condition_number, value(exact("1e40", context)), context));
    CHECK(value(s::diagnostics(scaled, tiny, 5, 80, context)).effective_rank == 1);
    CHECK(value(s::diagnostics(empty, zero, 5, 30, context)).effective_rank == 0);
    CHECK(value(s::diagnostics(deficient, zero, 5, 30, context)).effective_rank == 1);
    const auto coupled = sparse(dense(3, 3, {1, 2, 0, 0, 3, 4, 0, 0, 5}, context), context);
    CHECK(fails(s::svd(coupled, 1, 30, context), ErrorCode::Nonconvergence));
    CHECK(value(s::diagnostics(coupled, zero, 50, 30, context)).effective_rank == 3);
    CHECK(fails(s::svd(tall, 0, 30, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::svd(tall, 1, 0, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::diagnostics(tall, value(infinity(InfinitySign::Positive, context)), 10, 30, context), ErrorCode::Domain));
    const auto complex = decided(s::from_triplets(1, 1, {{0, 0, value(parse("I", context))}}, context));
    CHECK(fails(s::svd(complex, 5, 30, context), ErrorCode::Domain));
    return true;
}

bool partial_spectrum() {
    Context context;
    using s::Spectrum;
    const auto a = sparse(dense(5, 5, {4, 1, 0, 0, 0, 1, 4, 0, 0, 0, 0, 0, 4, 1, 0,
        0, 0, 1, 4, 0, 0, 0, 0, 0, -7}, context), context);
    const auto top = value(s::eigsh(a, 2, Spectrum::LargestAlgebraic, 20, 50, context));
    CHECK(entries(top.values, {5, 5}, context));
    CHECK(top.vectors.shape()->rows == 5 && top.vectors.shape()->cols == 2);
    const auto q = sparse(top.vectors, context);
    const auto tolerance = value(exact("1e-47", context));
    const auto gram = decided(s::multiply(value(s::transpose(q, context)), q, context));
    const auto id = sparse(dense(2, 2, {1, 0, 0, 1}, context), context);
    const auto orthogonality = decided(s::norm(decided(s::subtract(gram, id, context)), context));
    CHECK(value(numeric_compare(orthogonality, tolerance, context)) < 0);
    const auto aq = decided(s::multiply(a, q, context));
    const auto scaled = decided(s::scale(q, number(5, context), context));
    const auto error = decided(s::norm(decided(s::subtract(aq, scaled, context)), context));
    CHECK(value(numeric_compare(error, tolerance, context)) < 0);
    CHECK(entries(value(s::eigsh(a, 2, Spectrum::SmallestAlgebraic, 20, 25, context)).values, {-7, 3}, context));
    CHECK(entries(value(s::eigsh(a, 2, Spectrum::LargestMagnitude, 20, 25, context)).values, {-7, 5}, context));
    const auto interior = value(s::eigsh(a, 3, number(3, context), 20, 50, context));
    CHECK(entries(interior.values, {3, 3, 5}, context));
    const auto v = sparse(interior.vectors, context);
    const auto diagonal_values = sparse(dense(3, 3, {3, 0, 0, 0, 3, 0, 0, 0, 5}, context), context);
    const auto av = decided(s::multiply(a, v, context));
    const auto vd = decided(s::multiply(v, diagonal_values, context));
    CHECK(value(numeric_compare(decided(s::norm(decided(s::subtract(av, vd, context)), context)), tolerance, context)) < 0);
    CHECK(entries(value(s::eigsh(a, 2, value(parse("7/2", context)), 20, 25, context)).values, {3, 3}, context));
    CHECK(entries(value(s::eigsh(a, 3, number(4, context), 20, 25, context)).values, {5, 5, 3}, context));
    CHECK(fails(s::eigsh(a, 1, value(parse("I", context)), 20, 25, context), ErrorCode::Domain));
    CHECK(fails(s::eigsh(a, 1, number(4, context), 1, 25, context), ErrorCode::Nonconvergence));
    const auto b = sparse(dense(2, 2, {1, 1, 1, -1}, context), context);
    const auto pair = value(s::eigsh(b, 1, Spectrum::LargestAlgebraic, 4, 8, context));
    CHECK(equal(value(pair.values.child(0)), value(exact("1.4142136", context)), context));
    // The residual of the eight-digit pair is not that of the internal Ritz vector.
    CHECK(equal(value(pair.residual_norms.child(0)), value(exact("3.7785843e-8", context)), context));
    const auto asymmetric = sparse(dense(2, 2, {1, 0, 1, 1}, context), context);
    CHECK(fails(s::eigsh(asymmetric, 1, Spectrum::LargestAlgebraic, 5, 20, context), ErrorCode::Domain));
    CHECK(fails(s::eigsh(a, 1, Spectrum::LargestAlgebraic, 1, 20, context), ErrorCode::Nonconvergence));
    CHECK(fails(s::eigsh(a, 5, Spectrum::LargestAlgebraic, 10, 20, context), ErrorCode::InvalidArgument));
    CHECK(fails(s::eigsh(a, 0, Spectrum::LargestAlgebraic, 10, 20, context), ErrorCode::InvalidArgument));

    const auto one = number(1, context), zero = number(0, context);
    const auto path = sparse(dense(5, 5, {1, 2, 0, 0, 0, 2, 0, 1, 0, 0, 0, 1, 0, 1, 0,
        0, 0, 1, 0, 2, 0, 0, 0, 2, -1}, context), context);
    Budget narrow;
    narrow.max_expansion_terms = 18;
    Context restarted(narrow);
    const auto extreme = value(s::eigsh(path, 1, Spectrum::LargestAlgebraic, 250, 16, restarted));
    CHECK(equal(value(extreme.values.child(0)), value(exact("2.749827778754304", context)), context));
    const auto band = decided(s::from_triplets(80, 80, {{0, 1, one}, {1, 0, one}, {2, 3, one}, {3, 2, one},
        {70, 12, zero}}, context));
    Budget budget;
    budget.max_expansion_terms = 640;
    budget.max_output_nodes = 640;
    Context limited(budget);
    CHECK(entries(value(s::eigsh(band, 2, Spectrum::LargestAlgebraic, 10, 20, limited)).values, {1, 1}, context));
    CHECK(entries(value(s::eigsh(band, 2, zero, 10, 20, limited)).values, {0, 0}, context));
    CHECK(entries(value(s::eigsh(band, 2, value(parse("3/4", context)), 10, 20, limited)).values, {1, 1}, context));
    const auto diagonal = decided(s::from_triplets(80, 80, {{10, 10, number(-2, context)}}, context));
    CHECK(entries(value(s::eigsh(diagonal, 3, Spectrum::SmallestAlgebraic, 1, 20, limited)).values,
        {-2, 0, 0}, context));
    CHECK(entries(value(s::eigsh(diagonal, 2, number(-1, context), 1, 20, limited)).values, {0, 0}, context));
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
    std::vector<s::Triplet> columns;
    const auto three = number(3, context), four = number(4, context);
    for (std::size_t i = 0; i < n; ++i) {
        columns.push_back({i, i, three});
        columns.push_back({n + i, i, four});
    }
    const auto tall = decided(s::from_triplets(2 * n, n, std::move(columns), context));
    const auto factor = decided(s::qr(tall, limited));
    CHECK(factor.orthogonal.stored_entries() == 2 * n && factor.upper.stored_entries() == n);
    const auto solution = decided(s::solve(tall, value(vector(std::vector<Expression>(2 * n, one), context)),
        s::DirectMethod::QR, limited));
    const auto expected = value(parse("7/25", context));
    for (std::size_t i = 0; i < n; ++i) CHECK(equal(value(solution.child(i)), expected, context));
    const auto svd = value(s::svd(tall, 1, 30, limited));
    CHECK(svd.iterations == 0 && svd.left.stored_entries() == 2 * n && svd.right_transpose.stored_entries() == n);
    CHECK(equal(value(svd.singular_values.child(n - 1)), number(5, context), context));
    const auto wide = decided(s::from_triplets(2, 1000000000, {{0, 999999999, three}, {1, 17, four}}, context));
    CHECK(decided(s::rank(wide, limited)) == 2);
    const auto qr = decided(s::qr(wide, limited));
    CHECK(equal(value(s::element_at(qr.upper, 1, 999999999, context)), three, context));
    const auto wide_svd = value(s::svd(wide, 1, 30, limited));
    CHECK(entries(wide_svd.singular_values, {4, 3}, context));
    CHECK(equal(value(s::element_at(wide_svd.right_transpose, 0, 17, context)), one, context));
    constexpr std::size_t size = 2048;
    std::vector<s::Triplet> diagonal;
    diagonal.reserve(size);
    for (std::size_t i = 0; i < size; ++i) diagonal.push_back({i, i, i % 2 ? two : three});
    const auto large = decided(s::from_triplets(size, size, std::move(diagonal), context));
    budget.max_output_nodes = budget.max_expansion_terms = 4 * size;
    Context linear(budget);
    CHECK(decided(s::rank(large, linear)) == size);
    const auto factors = value(s::svd(large, 1, 20, linear));
    CHECK(factors.left.stored_entries() == size && factors.right_transpose.stored_entries() == size);
    CHECK(equal(value(factors.singular_values.child(size - 1)), two, context));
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
    CHECK(!value(s::nonzero_count(symbolic, context)));
    CHECK(!value(s::qr(symbolic, context)) && !value(s::lu(symbolic, context)));
    CHECK(!value(s::rank(symbolic, context)));
    CHECK(!value(s::scale(symbolic, one, context)));
    CHECK(!value(s::solve(symbolic, rhs({1}, context), s::DirectMethod::LU, context)));
    CHECK(!value(s::from_dense(dense(1, 1, {1}, context), x, context)));
    const auto rounded_x = value(approximate(x, 3, context));
    const auto retained_x = decided(s::from_triplets(1, 1, {{0, 0, rounded_x}}, context));
    CHECK(lmcas::same_structure(value(s::element_at(retained_x, 0, 0, context)), rounded_x));
    CHECK(!value(s::from_triplets(1, 1, {{0, 0, rounded_x}, {0, 0, one}}, context)));
    const auto assumptions = value(Assumptions::create({{x, semantics::Property::Real}, {x, semantics::Property::Positive}}, context));
    Context declared({}, {}, assumptions);
    CHECK(decided(s::nonzero_count(symbolic, declared)) == 1);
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
    CHECK(fails(s::qr(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(s::rank(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(s::solve(a, rhs({1, 1}, context), s::DirectMethod::QR, cancelled), ErrorCode::Cancelled));
    CHECK(fails(s::svd(a, 10, 30, cancelled), ErrorCode::Cancelled));
    CHECK(fails(s::diagnostics(a, one, 10, 30, cancelled), ErrorCode::Cancelled));
    CHECK(fails(s::nonzero_count(a, cancelled), ErrorCode::Cancelled));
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
    CHECK(fails(s::svd(a, 10, 30, terms), ErrorCode::ResourceLimit));
    CHECK(fails(s::diagnostics(a, one, 10, 30, terms), ErrorCode::ResourceLimit));
    const auto huge = decided(s::from_triplets(1, 1, {{0, 0, value(exact("1180591620717411303424", context))}}, context));
    budget = Budget{}; budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(fails(s::multiply(huge, huge, bits), ErrorCode::ResourceLimit));
    Context recovered;
    CHECK(entries(decided(s::solve(a, rhs({2, 3}, context), s::DirectMethod::LU, recovered)), {1, 1}, context));
    return true;
}
} // namespace

int unit_test_sparse(int, char **) {
    return storage_and_lifetime() && arithmetic_and_precision() && direct_solves() && factorizations() &&
        deficient_qr() && numerical_decomposition() && partial_spectrum() && low_fill_budget() && symbolic_and_failures() ? 0 : 1;
}
