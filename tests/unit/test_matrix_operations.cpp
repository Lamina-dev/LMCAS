#include <lmcas/linear_algebra.hpp>
#include <lmcas/text.hpp>

#include <limits>

#include "support/check.hpp"
#include "support/context.hpp"
#include "support/matrix.hpp"

namespace {
using namespace lmcas;
namespace la = lmcas::linear_algebra;
using test::decided;
using test::fails;
using test::matrix::equal;
using test::matrix::expression;
using test::value;

bool precision(const Expression &array, std::int64_t digits) {
    for (std::size_t i = 0; i < array.child_count(); ++i)
        if (value(array.child(i)).precision() != digits) return false;
    return true;
}
bool product_is(const Expression &a, const Expression &b, const Expression &expected, Context &context) {
    return decided(la::check_product(a, b, expected, context)).zero_residual.verdict() == semantics::Verdict::Proven;
}

bool constructors_and_adjoint() {
    Context context;
    CHECK(equal(value(la::identity(3, context)), expression("matrix(3,3,1,0,0,0,1,0,0,0,1)", context), context));
    CHECK(equal(value(la::identity(0, context)), expression("matrix(0,0)", context), context));
    const auto entries = expression("vector(approximate(1/3,15),complex(2,3),x)", context);
    const auto diagonal = value(la::diagonal(entries, context));
    for (std::size_t i = 0; i < 3; ++i)
        CHECK(same_structure(value(diagonal.child(i * 4)), value(entries.child(i))));
    CHECK(equal(value(la::diagonal(expression("vector()", context), context)), value(la::identity(0, context)), context));
    CHECK(fails(la::diagonal(expression("matrix(1,1,1)", context), context), ErrorCode::InvalidArgument));
    const auto input = expression("matrix(2,3,complex(1,2),3,complex(0,-4),5,complex(6,7),8)", context);
    const auto result = decided(la::adjoint(input, context));
    CHECK(equal(result, expression("matrix(3,2,complex(1,-2),5,3,complex(6,-7),complex(0,4),8)", context), context));
    CHECK(equal(decided(la::adjoint(result, context)), input, context));
    const auto real = expression("matrix(2,3,1,2,3,4,5,6)", context);
    CHECK(equal(decided(la::adjoint(real, context)), value(la::transpose(real, context)), context));
    const auto mixed = expression("matrix(1,2,complex(approximate(2,15),3),approximate(4,20))", context);
    const auto rounded = decided(la::adjoint(mixed, context));
    CHECK(precision(rounded, 20));
    CHECK(equal(rounded, expression("matrix(2,1,complex(2,-3),4)", context), context));
    CHECK(equal(decided(la::adjoint(expression("matrix(0,3)", context), context)),
                expression("matrix(3,0)", context), context));
    CHECK(fails(la::adjoint(entries, context), ErrorCode::InvalidArgument));
    return true;
}

bool integer_powers() {
    Context context;
    const auto input = expression("matrix(2,2,1,2,0,1)", context);
    CHECK(equal(decided(la::integer_power(input, 0, context)), value(la::identity(2, context)), context));
    CHECK(equal(decided(la::integer_power(input, 1, context)), input, context));
    CHECK(equal(decided(la::integer_power(input, 7, context)), expression("matrix(2,2,1,14,0,1)", context), context));
    CHECK(equal(decided(la::integer_power(input, -3, context)), expression("matrix(2,2,1,-6,0,1)", context), context));
    const auto inverse = decided(la::integer_power(input, -1, context));
    CHECK(product_is(input, inverse, value(la::identity(2, context)), context));
    const auto swap = expression("matrix(2,2,0,1,1,0)", context);
    CHECK(equal(decided(la::integer_power(swap, std::numeric_limits<std::int64_t>::min(), context)),
                value(la::identity(2, context)), context));
    CHECK(equal(decided(la::integer_power(swap, std::numeric_limits<std::int64_t>::max(), context)), swap, context));
    CHECK(equal(decided(la::integer_power(input, std::numeric_limits<std::int64_t>::min(), context)),
                expression("matrix(2,2,1,-18446744073709551616,0,1)", context), context));
    const auto order_three = expression(
        "matrix(2,2,approximate(1000000000000000,15),1,-1000000000000001000000000000001,-1000000000000001)", context);
    const auto cubed = decided(la::integer_power(order_three, 3, context));
    CHECK(equal(cubed, value(la::identity(2, context)), context));
    CHECK(precision(cubed, 15));
    const auto ignored = value(matrix(1, 1, {value(infinity(InfinitySign::Positive, context))}, context));
    CHECK(equal(decided(la::integer_power(ignored, 0, context)), value(la::identity(1, context)), context));
    CHECK(fails(la::integer_power(ignored, 1, context), ErrorCode::Domain));
    CHECK(fails(la::integer_power(expression("matrix(2,2,1,2,2,4)", context), -1, context), ErrorCode::Domain));
    CHECK(fails(la::integer_power(expression("matrix(1,2,1,2)", context), 0, context), ErrorCode::InvalidArgument));
    CHECK(equal(decided(la::integer_power(value(la::identity(0, context)), -1, context)),
                value(la::identity(0, context)), context));
    return true;
}

bool pivot_columns() {
    Context context;
    const auto input = expression("matrix(2,4,0,0,0,3,0,2,4,1)", context);
    const auto reduction = decided(la::rref_with_pivots(input, context));
    CHECK(reduction.pivot_columns == std::vector<std::size_t>({1, 3}));
    CHECK(equal(reduction.matrix, expression("matrix(2,4,0,1,2,0,0,0,0,1)", context), context));
    return true;
}

bool triangular_systems() {
    Context context;
    const auto ignored = value(infinity(InfinitySign::Positive, context));
    const auto unknown = expression("1/x", context);
    const auto one = expression("1", context), two = expression("2", context), three = expression("3", context);
    const auto upper = value(matrix(2, 2, {two, three, ignored, one}, context));
    CHECK(equal(decided(la::solve_triangular(upper, expression("vector(8,2)", context), true, false, context)),
                expression("vector(1,2)", context), context));
    const auto lower = value(matrix(2, 2, {two, unknown, three, one}, context));
    CHECK(equal(decided(la::solve_triangular(lower, expression("matrix(2,2,2,4,5,7)", context), false, false, context)),
                expression("matrix(2,2,1,2,2,1)", context), context));
    const auto unit = value(matrix(2, 2, {ignored, three, unknown, ignored}, context));
    CHECK(equal(decided(la::solve_triangular(unit, expression("vector(7,2)", context), true, true, context)),
                expression("vector(1,2)", context), context));
    const auto unit_lower = value(matrix(2, 2, {unknown, ignored, three, ignored}, context));
    CHECK(equal(decided(la::solve_triangular(unit_lower, expression("vector(1,5)", context), false, true, context)),
                expression("vector(1,2)", context), context));
    const auto tiny = expression("matrix(1,1,1e-1000)", context);
    CHECK(equal(decided(la::solve_triangular(tiny, expression("vector(1)", context), true, false, context)),
                expression("vector(1e1000)", context), context));
    const auto stored = value(import_binary64(1.0000000000000002, context));
    const auto unused_precision = expression("approximate(2,100)", context);
    const auto cancellation = value(matrix(2, 2, {unused_precision, one, ignored, ignored}, context));
    const auto answer = decided(la::solve_triangular(cancellation, value(vector({stored, one}, context)), true, true, context));
    CHECK(precision(answer, 15));
    CHECK(equal(value(answer.child(0)), value(approximate(expression("1/4503599627370496", context), 15, context)), context));
    CHECK(fails(la::solve_triangular(unit, expression("vector(7,2)", context), true, false, context), ErrorCode::Domain));
    CHECK(fails(la::solve_triangular(expression("matrix(1,1,0)", context), expression("vector(1)", context),
                                     false, false, context), ErrorCode::Domain));
    CHECK(!value(la::solve_triangular(expression("matrix(1,1,x)", context), expression("vector(1)", context),
                                      false, false, context)));
    CHECK(fails(la::solve_triangular(upper, expression("vector(1)", context), true, false, context), ErrorCode::InvalidArgument));
    return true;
}

bool least_squares_residuals() {
    Context context;
    const auto a = expression("matrix(4,2,1/3,2/7,-5/11,3/2,4/9,-1/5,2,3)", context);
    const auto b = expression("matrix(4,2,1,2,3,4,5,6,7,8)", context);
    const auto x = decided(la::least_squares(a, b, context));
    const auto ax = decided(la::multiply(a, x, context));
    const auto residual = decided(la::elementwise(ax, b, la::Elementwise::Subtract, context));
    CHECK(product_is(value(la::transpose(a, context)), residual, expression("matrix(2,2,0,0,0,0)", context), context));
    CHECK(precision(x, 0));
    const auto simple = expression("matrix(3,2,1,0,0,1,1,1)", context);
    CHECK(equal(decided(la::least_squares(simple, expression("vector(1,2,4)", context), context)),
                expression("vector(4/3,7/3)", context), context));
    const auto complex = expression("matrix(2,1,complex(1,1),complex(1,-1))", context);
    CHECK(equal(decided(la::least_squares(complex, expression("vector(2,0)", context), context)),
                expression("vector(complex(1/2,-1/2))", context), context));
    const auto rounded_input = expression("matrix(3,2,1,1000000000000000,0,1,1,1000000000000000)", context);
    const auto stored = value(import_binary64(1000000000000001.0, context));
    const auto rounded_rhs = value(vector({stored, expression("1", context), expression("1000000000000001", context)}, context));
    const auto rounded = decided(la::least_squares(rounded_input, rounded_rhs, context));
    CHECK(equal(rounded, expression("vector(1,1)", context), context));
    CHECK(precision(rounded, 15));
    CHECK(equal(decided(la::least_squares(expression("matrix(3,2,1,2,2,4,3,6)", context),
                                           expression("vector(1,2,3)", context), context)),
                expression("vector(1/5,2/5)", context), context));
    CHECK(equal(decided(la::least_squares(expression("matrix(1,2,1,2)", context), expression("vector(1)", context), context)),
                expression("vector(1/5,2/5)", context), context));
    CHECK(equal(decided(la::least_squares(expression("matrix(1,2,1,1)", context), expression("vector(6)", context), context)),
                expression("vector(3,3)", context), context));
    const auto third = expression("matrix(1,2,approximate(3,3),0)", context);
    const auto fit = decided(la::least_squares(third, expression("vector(3)", context), context));
    CHECK(precision(fit, 3) && equal(fit, expression("vector(1,0)", context), context));
    const auto tiny = expression("matrix(2,3,1,0,0,0,1e-40,0)", context);
    CHECK(equal(decided(la::least_squares(tiny, expression("vector(1,1)", context), context)),
                expression("vector(1,1e40,0)", context), context));
    CHECK(!value(la::least_squares(expression("matrix(1,2,x,0)", context), expression("vector(1)", context), context)));
    const auto infinite = value(vector({value(infinity(InfinitySign::Positive, context))}, context));
    CHECK(fails(la::least_squares(expression("matrix(1,2,0,0)", context), infinite, context), ErrorCode::Domain));
    CHECK(fails(la::least_squares(simple, expression("vector(1)", context), context), ErrorCode::InvalidArgument));
    CHECK(equal(decided(la::least_squares(expression("matrix(2,0)", context), expression("vector(1,2)", context), context)),
                expression("vector()", context), context));
    CHECK(equal(decided(la::least_squares(expression("matrix(0,3)", context), expression("vector()", context), context)),
                expression("vector(0,0,0)", context), context));
    CHECK(equal(decided(la::least_squares(simple, expression("matrix(3,0)", context), context)),
                expression("matrix(2,0)", context), context));
    CHECK(equal(decided(la::least_squares(expression("matrix(2,2,0,0,0,0)", context),
                                           expression("matrix(2,1,1,2)", context), context)),
                expression("matrix(2,1,0,0)", context), context));
    return true;
}

bool minimum_norm() {
    Context context;
    const auto a = expression("matrix(4,3,1,0,1,0,1,1,1,1,2,0,0,0)", context);
    const auto b = expression("matrix(4,2,1,1,1,2,2,0,5,3)", context);
    const auto x = decided(la::least_squares(a, b, context));
    CHECK(precision(x, 0));
    CHECK(equal(x, expression("matrix(3,2,1/3,-1/3,1/3,2/3,2/3,1/3)", context), context));
    const auto residual = decided(la::elementwise(decided(la::multiply(a, x, context)), b, la::Elementwise::Subtract, context));
    CHECK(product_is(decided(la::adjoint(a, context)), residual, expression("matrix(3,2,0,0,0,0,0,0)", context), context));
    CHECK(product_is(expression("matrix(1,3,-1,-1,1)", context), x, expression("matrix(1,2,0,0)", context), context));

    const auto dependent = expression("matrix(3,3,1,1,1,2,2,2,0,0,0)", context);
    const auto target = expression("matrix(3,1,3,6,1)", context);
    const auto solution = decided(la::least_squares(dependent, target, context));
    CHECK(equal(solution, expression("matrix(3,1,1,1,1)", context), context));
    CHECK(product_is(dependent, solution, expression("matrix(3,1,3,6,0)", context), context));
    CHECK(product_is(expression("matrix(2,3,1,-1,0,1,0,-1)", context), solution, expression("matrix(2,1,0,0)", context), context));

    const auto complex = expression("matrix(2,2,1,complex(0,1),complex(0,1),-1)", context);
    const auto rhs = expression("matrix(2,1,complex(2,1),1)", context);
    const auto fit = decided(la::least_squares(complex, rhs, context));
    CHECK(precision(fit, 0));
    CHECK(equal(fit, expression("matrix(2,1,1/2,complex(0,-1/2))", context), context));
    const auto error = decided(la::elementwise(decided(la::multiply(complex, fit, context)), rhs,
                                               la::Elementwise::Subtract, context));
    CHECK(product_is(decided(la::adjoint(complex, context)), error, expression("matrix(2,1,0,0)", context), context));
    CHECK(product_is(expression("matrix(1,2,complex(0,1),1)", context), fit, expression("matrix(1,1,0)", context), context));
    return true;
}

bool factor_solves() {
    Context context;
    const auto a = expression("matrix(3,3,0,2,1,1,1,0,2,0,3)", context);
    const auto b = expression("matrix(3,2,1,2,3,4,5,6)", context);
    const auto factors = decided(la::lu(a, context));
    CHECK(product_is(a, decided(la::lu_solve(factors, b, context)), b, context));
    CHECK(product_is(factors.lower, factors.upper, decided(la::multiply(factors.permutation, a, context)), context));
    const auto tall = expression("matrix(3,2,3,6/5,4,8/5,0,3)", context);
    const auto q = decided(la::qr(tall, context));
    const auto rhs = expression("matrix(3,1,27/5,36/5,6)", context);
    CHECK(equal(decided(la::qr_solve(q, rhs, context)), expression("matrix(2,1,1,2)", context), context));
    CHECK(product_is(q.orthogonal, q.upper, tall, context));
    const auto spd = expression("matrix(2,2,4,2,2,10)", context);
    const auto l = decided(la::cholesky(spd, context));
    CHECK(product_is(spd, decided(la::cholesky_solve(l, expression("matrix(2,2,1,2,3,4)", context), context)),
                     expression("matrix(2,2,1,2,3,4)", context), context));
    const auto ignored = value(infinity(InfinitySign::Positive, context));
    const auto one = expression("1", context), large = expression("1000000000000000", context);
    const auto stored = value(import_binary64(1000000000000001.0, context));
    const auto lower = value(matrix(2, 2, {ignored, ignored, one, ignored}, context));
    const auto upper = value(matrix(2, 2, {one, large, ignored, one}, context));
    const la::LUFactorization lu{value(la::identity(2, context)), lower, upper};
    const auto lu_answer = decided(la::lu_solve(lu, value(vector({stored, expression("1000000000000002", context)}, context)), context));
    CHECK(equal(lu_answer, expression("vector(1,1)", context), context));
    CHECK(precision(lu_answer, 15));
    const la::QRFactorization qr{value(la::identity(2, context)), upper};
    const auto qr_answer = decided(la::qr_solve(qr, value(vector({stored, one}, context)), context));
    CHECK(equal(qr_answer, expression("vector(1,1)", context), context));
    CHECK(precision(qr_answer, 15));
    const auto cholesky = value(matrix(2, 2, {one, ignored, one, one}, context));
    const auto chol_answer = decided(la::cholesky_solve(cholesky,
        value(vector({stored, expression("2000000000000001", context)}, context)), context));
    CHECK(equal(chol_answer, expression("vector(1,1000000000000000)", context), context));
    CHECK(precision(chol_answer, 15));
    const la::LUFactorization wrong_lu{value(la::identity(1, context)), lower, upper};
    CHECK(fails(la::lu_solve(wrong_lu, expression("vector(1,2)", context), context), ErrorCode::InvalidArgument));
    const la::QRFactorization wrong_qr{expression("matrix(1,2,1,2)", context), upper};
    CHECK(fails(la::qr_solve(wrong_qr, expression("vector(1)", context), context), ErrorCode::InvalidArgument));
    CHECK(fails(la::cholesky_solve(expression("matrix(2,2,1,0,0,0)", context), expression("vector(1,2)", context), context),
                ErrorCode::Domain));
    return true;
}

bool elementwise_operations() {
    Context context;
    const auto a = expression("vector(2,3)", context), b = expression("vector(3,2)", context);
    const auto two = expression("2", context);
    const la::Elementwise operations[] = {la::Elementwise::Add, la::Elementwise::Subtract, la::Elementwise::Multiply,
                                         la::Elementwise::Divide, la::Elementwise::Power};
    const char *pairs[] = {"vector(5,5)", "vector(-1,1)", "vector(6,6)", "vector(2/3,3/2)", "vector(8,9)"};
    const char *right[] = {"vector(4,5)", "vector(0,1)", "vector(4,6)", "vector(1,3/2)", "vector(4,9)"};
    const char *left[] = {"vector(4,5)", "vector(0,-1)", "vector(4,6)", "vector(1,2/3)", "vector(4,8)"};
    for (std::size_t i = 0; i < 5; ++i) {
        CHECK(equal(decided(la::elementwise(a, b, operations[i], context)), expression(pairs[i], context), context));
        CHECK(equal(decided(la::elementwise(a, two, operations[i], context)), expression(right[i], context), context));
        CHECK(equal(decided(la::elementwise(two, a, operations[i], context)), expression(left[i], context), context));
        const auto ma = expression("matrix(1,2,2,3)", context), mb = expression("matrix(1,2,3,2)", context);
        const auto expected = expression(pairs[i], context);
        const auto result = decided(la::elementwise(ma, mb, operations[i], context));
        CHECK((result.shape() == Shape{ShapeKind::Matrix, 1, 2}));
        for (std::size_t j = 0; j < 2; ++j) CHECK(equal(value(result.child(j)), value(expected.child(j)), context));
        CHECK(equal(value(decided(la::elementwise(ma, two, operations[i], context)).child(1)),
                    value(expression(right[i], context).child(1)), context));
        CHECK(equal(value(decided(la::elementwise(two, ma, operations[i], context)).child(1)),
                    value(expression(left[i], context).child(1)), context));
    }
    const auto roots = decided(la::elementwise(expression("vector(4,9)", context), expression("1/2", context),
                                              la::Elementwise::Power, context));
    CHECK(equal(roots, a, context));
    const auto complex = decided(la::elementwise(expression("vector(complex(1,1))", context), two,
                                                la::Elementwise::Power, context));
    CHECK(equal(complex, expression("vector(complex(0,2))", context), context));
    const auto stored = value(import_binary64(1.0000000000000002, context));
    const auto mixed = value(vector({stored, expression("approximate(2,20)", context)}, context));
    const auto difference = decided(la::elementwise(mixed, expression("1", context), la::Elementwise::Subtract, context));
    CHECK(precision(difference, 20));
    CHECK(equal(value(difference.child(0)), value(approximate(expression("1/4503599627370496", context), 20, context)), context));
    CHECK(fails(la::elementwise(a, expression("vector(1,0)", context), la::Elementwise::Divide, context), ErrorCode::Domain));
    CHECK(fails(la::elementwise(expression("vector(0)", context), expression("-1", context),
                               la::Elementwise::Power, context), ErrorCode::Domain));
    CHECK(fails(la::elementwise(a, expression("matrix(2,1,2,3)", context), la::Elementwise::Add, context),
                ErrorCode::InvalidArgument));
    CHECK(fails(la::elementwise(a, b, static_cast<la::Elementwise>(99), context), ErrorCode::InvalidArgument));
    CHECK(equal(decided(la::elementwise(expression("matrix(0,7)", context), two, la::Elementwise::Multiply, context)),
                expression("matrix(0,7)", context), context));
    return true;
}

bool resource_limits() {
    Context source;
    const auto a = expression("matrix(2,2,1,0,0,1)", source), b = expression("vector(1,2)", source);
    const auto factors = decided(la::lu(a, source));
    const auto qr = decided(la::qr(a, source));
    Context stopped(test::step_budget(0));
    CHECK(fails(la::identity(2, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::diagonal(b, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::adjoint(a, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::integer_power(a, 0, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::solve_triangular(a, b, true, false, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::least_squares(a, b, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::lu_solve(factors, b, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::qr_solve(qr, b, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::cholesky_solve(a, b, stopped), ErrorCode::ResourceLimit));
    CHECK(fails(la::elementwise(a, a, la::Elementwise::Multiply, stopped), ErrorCode::ResourceLimit));
    Budget nodes;
    nodes.max_output_nodes = 4;
    Context small(nodes);
    CHECK(fails(la::identity(2, small), ErrorCode::ResourceLimit));
    CHECK(fails(la::identity(std::numeric_limits<std::size_t>::max(), source), ErrorCode::ResourceLimit));
    Budget bits;
    bits.max_integer_bits = 64;
    Context exact_work(bits);
    CHECK(fails(la::integer_power(expression("matrix(1,1,2)", source), std::numeric_limits<std::int64_t>::min(), exact_work),
                ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(la::least_squares(a, b, cancelled), ErrorCode::Cancelled));
    return true;
}
} // namespace

int unit_test_matrix_operations(int, char **) {
    return constructors_and_adjoint() && integer_powers() && pivot_columns() && triangular_systems() &&
           least_squares_residuals() && minimum_norm() && factor_solves() && elementwise_operations() &&
           resource_limits() ? 0 : 1;
}
