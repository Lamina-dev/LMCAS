#include <lmcas/linear_algebra.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <limits>
#include <thread>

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

bool trace_and_kronecker() {
    Context context;
    const auto a = expression("matrix(3,3,1,2,3,4,5,6,7,8,9)", context);
    CHECK(equal(decided(la::trace(a, context)), expression("15", context), context));
    const auto cancellation = expression("matrix(3,3,approximate(1000000,3),0,0,0,1,0,0,0,-1000000)", context);
    const auto trace = decided(la::trace(cancellation, context));
    CHECK(trace.precision() == 3 && equal(trace, expression("1", context), context));
    const auto k = decided(la::kronecker(expression("matrix(2,2,1,2,3,4)", context),
                                        expression("matrix(2,2,0,1,1,0)", context), context));
    CHECK(equal(k, expression("matrix(4,4,0,1,0,2,1,0,2,0,0,3,0,4,3,0,4,0)", context), context));
    const auto mixed = decided(la::kronecker(expression("matrix(1,2,approximate(1/3,15),2)", context),
                                            expression("matrix(2,1,approximate(3,20),4)", context), context));
    CHECK(equal(mixed, expression("matrix(2,2,0.999999999999999,6,1.333333333333332,8)", context), context));
    for (std::size_t i = 0; i < mixed.child_count(); ++i) CHECK(value(mixed.child(i)).precision() == 20);
    const auto empty = value(matrix(0, 0, {}, context));
    CHECK(equal(decided(la::trace(empty, context)), expression("0", context), context));
    const auto wide_empty = value(matrix(std::numeric_limits<std::size_t>::max(), 0, {}, context));
    const auto result = decided(la::kronecker(wide_empty, expression("matrix(1,2,1,2)", context), context));
    CHECK(result.shape().value().rows == std::numeric_limits<std::size_t>::max() && result.shape().value().cols == 0);
    CHECK(fails(la::trace(expression("matrix(1,2,1,2)", context), context), ErrorCode::InvalidArgument));
    const auto overflow = value(matrix(0, std::numeric_limits<std::size_t>::max(), {}, context));
    CHECK(fails(la::kronecker(overflow, expression("matrix(1,2,1,2)", context), context), ErrorCode::ResourceLimit));
    return true;
}

bool norms() {
    Context context;
    const auto a = expression("matrix(2,2,1,2,3,4)", context);
    CHECK(equal(decided(la::norm(a, la::Norm::One, context)), expression("6", context), context));
    CHECK(equal(decided(la::norm(a, la::Norm::Infinity, context)), expression("7", context), context));
    CHECK(equal(decided(la::norm(expression("matrix(2,2,3,0,0,4)", context), la::Norm::Frobenius, context)),
                expression("5", context), context));
    const auto complex = expression("matrix(1,2,complex(3,4),complex(0,12))", context);
    CHECK(equal(decided(la::norm(complex, la::Norm::Frobenius, context)), expression("13", context), context));
    CHECK(equal(decided(la::norm(complex, la::Norm::One, context)), expression("12", context), context));
    CHECK(equal(decided(la::norm(complex, la::Norm::Infinity, context)), expression("17", context), context));
    CHECK(equal(decided(la::norm(expression("matrix(1,1,complex(3/7,4/7))", context), la::Norm::Frobenius, context)),
                expression("5/7", context), context));
    const auto big = expression("matrix(2,2,9007199254740992,9007199254740993,0,0)", context);
    CHECK(equal(decided(la::norm(big, la::Norm::One, context)), expression("9007199254740993", context), context));
    const auto x = value(symbol("x", context));
    for (const auto kind : {la::Norm::One, la::Norm::Infinity}) {
        const auto symbolic = decided(la::norm(expression("matrix(2,2,1,0,0,x)", context), kind, context));
        for (const auto point : {0, -2}) {
            const auto supplied = value(substitute(symbolic, value(rule(x, value(integer(point, context)), context)), context));
            CHECK(equal(value(semantics::simplify(supplied, context)).expression(),
                        value(integer(point == 0 ? 1 : 2, context)), context));
        }
        const auto radical = decided(la::norm(expression("matrix(2,2,sqrt(2),1,1,0)", context), kind, context));
        CHECK(equal(value(approximate(radical, 15, context)), expression("2.4142135623731", context), context));
        CHECK(equal(decided(la::norm(value(matrix(0, 7, {}, context)), kind, context)), expression("0", context), context));
    }
    const auto rounded = decided(la::norm(expression("matrix(1,2,approximate(1,15),1)", context),
                                           la::Norm::Frobenius, context));
    CHECK(rounded.precision() == 15 && equal(rounded, expression("1.4142135623731", context), context));
    return true;
}

bool lu_factorization() {
    Context context;
    for (const auto source : {"matrix(2,2,4,3,6,3)", "matrix(2,2,0,2,3,4)",
                              "matrix(3,3,1,2,3,2,4,7,3,8,9)", "matrix(2,2,1,2,2,4)",
                              "matrix(3,3,0,1,3,0,0,5,0,2,4)", "matrix(0,0)",
                              "matrix(2,2,x,1,0,y)"}) {
        const auto input = expression(source, context);
        const auto factors = decided(la::lu(input, context));
        const auto pa = decided(la::multiply(factors.permutation, input, context));
        CHECK(decided(la::check_product(factors.lower, factors.upper, pa, context)).zero_residual.verdict() ==
              semantics::Verdict::Proven);
        const auto n = input.shape().value().rows;
        for (std::size_t row = 0; row < n; ++row) {
            CHECK(equal(value(factors.lower.child(row * n + row)), expression("1", context), context));
            for (std::size_t col = 0; col < n; ++col) {
                if (row < col) CHECK(equal(value(factors.lower.child(row * n + col)), expression("0", context), context));
                if (row > col) CHECK(equal(value(factors.upper.child(row * n + col)), expression("0", context), context));
            }
        }
    }
    CHECK(!value(la::lu(expression("matrix(2,2,x,1,y,2)", context), context)));
    CHECK(fails(la::lu(expression("matrix(1,2,1,2)", context), context), ErrorCode::InvalidArgument));
    for (const auto rounding : {Rounding::Floor, Rounding::Ceiling}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context directed({}, policy);
        const auto factors = decided(la::lu(expression("matrix(2,2,approximate(3,15),1,1,0)", directed), directed));
        for (const auto *part : {&factors.permutation, &factors.lower, &factors.upper})
            for (std::size_t i = 0; i < part->child_count(); ++i) CHECK(value(part->child(i)).precision() == 15);
        CHECK(equal(value(factors.lower.child(2)), expression(rounding == Rounding::Floor ?
            "0.333333333333333" : "0.333333333333334", directed), directed));
        CHECK(equal(value(factors.upper.child(3)), expression(rounding == Rounding::Floor ?
            "-0.333333333333334" : "-0.333333333333333", directed), directed));
    }
    return true;
}

Expression identity(std::size_t size, Context &context) {
    std::vector<Expression> entries(size * size, value(integer(0, context)));
    for (std::size_t i = 0; i < size; ++i) entries[i * size + i] = value(integer(1, context));
    return value(matrix(size, size, std::move(entries), context));
}
bool product_is(const Expression &a, const Expression &b, const Expression &expected, Context &context) {
    return decided(la::check_product(a, b, expected, context)).zero_residual.verdict() == semantics::Verdict::Proven;
}
bool smith_form() {
    Context context;
    for (const auto &[source, expected] : {
        std::pair{"matrix(3,3,6,0,0,0,10,0,0,0,-15)", "matrix(3,3,1,0,0,0,30,0,0,0,30)"},
        std::pair{"matrix(2,3,0,6,12,0,-10,-20)", "matrix(2,3,2,0,0,0,0,0)"},
        std::pair{"matrix(3,2,0,0,0,-6,10,15)", "matrix(3,2,1,0,0,60,0,0)"},
        std::pair{"matrix(2,2,18446744073709551616,0,0,2)", "matrix(2,2,2,0,0,18446744073709551616)"},
        std::pair{"matrix(2,2,0,0,0,0)", "matrix(2,2,0,0,0,0)"},
        std::pair{"matrix(0,3)", "matrix(0,3)"}, std::pair{"matrix(3,0)", "matrix(3,0)"}}) {
        const auto a = expression(source, context);
        const auto form = decided(la::smith(a, context));
        CHECK(equal(form.diagonal, expression(expected, context), context));
        CHECK(product_is(decided(la::multiply(form.left, a, context)), form.right, form.diagonal, context));
        for (const auto *factor : {&form.left, &form.right}) {
            for (std::size_t i = 0; i < factor->child_count(); ++i)
                CHECK(value(factor->child(i)).number_properties()->integer);
            const auto det = decided(la::determinant(*factor, context));
            CHECK(equal(det, expression("1", context), context) || equal(det, expression("-1", context), context));
        }
    }
    for (const auto &[source, expected] : {
        std::pair{"matrix(2,3,0,-6,-7,0,4,3)", "matrix(2,3,0,2,4,0,0,5)"},
        std::pair{"matrix(3,2,6,9,-4,-6,0,0)", "matrix(3,2,2,3,0,0,0,0)"},
        std::pair{"matrix(2,2,1,-9,0,4)", "matrix(2,2,1,3,0,4)"},
        std::pair{"matrix(2,0)", "matrix(2,0)"}}) {
        const auto a = expression(source, context);
        const auto form = decided(la::hermite(a, context));
        CHECK(equal(form.echelon, expression(expected, context), context));
        CHECK(product_is(form.left, a, form.echelon, context));
        const auto det = decided(la::determinant(form.left, context));
        CHECK(equal(det, expression("1", context), context) || equal(det, expression("-1", context), context));
    }
    const auto stored = decided(la::smith(expression("matrix(1,1,approximate(-7,15))", context), context));
    CHECK(same_structure(stored.diagonal, expression("matrix(1,1,7)", context)));
    CHECK(fails(la::smith(expression("matrix(1,1,1/2)", context), context), ErrorCode::Domain));
    CHECK(!value(la::smith(expression("matrix(1,1,x)", context), context)));
    return true;
}
bool structural_transpose() {
    Context context;
    const auto input = expression(
        "matrix(2,3,approximate(1/3,15),approximate(-0,100),1/x,complex(2,3),sqrt(2),7)", context);
    const auto result = value(la::transpose(input, context));
    CHECK((result.shape() == Shape{ShapeKind::Matrix, 3, 2}));
    for (std::size_t row = 0; row < 2; ++row)
        for (std::size_t col = 0; col < 3; ++col) {
            const auto before = value(input.child(row * 3 + col));
            const auto after = value(result.child(col * 2 + row));
            CHECK(same_structure(before, after));
            CHECK(before.precision() == after.precision());
        }
    CHECK(same_structure(input, value(la::transpose(result, context))));
    const auto nonfinite = value(matrix(1, 1, {value(infinity(InfinitySign::Positive, context))}, context));
    CHECK(same_structure(nonfinite, value(la::transpose(nonfinite, context))));
    for (const auto rows : {std::size_t{0}, std::numeric_limits<std::size_t>::max()}) {
        const auto empty = value(matrix(rows, 0, {}, context));
        const auto transposed = value(la::transpose(empty, context));
        CHECK(transposed.shape().value().rows == 0 && transposed.shape().value().cols == rows);
        CHECK(same_structure(empty, value(la::transpose(transposed, context))));
    }
    CHECK(fails(la::transpose(expression("1", context), context), ErrorCode::InvalidArgument));
    return true;
}
bool orthogonal_factorizations() {
    Context context;
    for (const auto source : {"matrix(2,2,1,0,0,1)", "matrix(3,2,1,1,1,0,0,1)",
                              "matrix(3,2,1/3,2/7,-5/11,3/2,4/9,-1/5)",
                              "matrix(2,2,9007199254740992,9007199254740993,1,1)",
                              "matrix(0,0)", "matrix(3,0)"}) {
        const auto input = expression(source, context);
        const auto factors = decided(la::qr(input, context));
        CHECK(factors.orthogonal.shape() == input.shape());
        CHECK(factors.upper.shape().value().rows == input.shape().value().cols && factors.upper.shape().value().cols == input.shape().value().cols);
        CHECK(product_is(factors.orthogonal, factors.upper, input, context));
        CHECK(product_is(value(la::transpose(factors.orthogonal, context)), factors.orthogonal,
                         identity(input.shape().value().cols, context), context));
        for (std::size_t i = 0; i < factors.upper.child_count(); ++i) {
            const auto entry = value(factors.upper.child(i));
            CHECK(entry.precision() == 0);
            if (i / input.shape().value().cols > i % input.shape().value().cols)
                CHECK(equal(entry, expression("0", context), context));
        }
    }
    for (const auto source : {"matrix(2,2,4,0,0,9)", "matrix(2,2,2,-1,-1,2)",
                              "matrix(3,3,4,12,-16,12,37,-43,-16,-43,98)",
                              "matrix(2,2,1/3,1/7,1/7,2/3)",
                              "matrix(2,2,1,1,1,1.000000000000000000000000000001)", "matrix(0,0)"}) {
        const auto input = expression(source, context);
        const auto lower = decided(la::cholesky(input, context));
        CHECK(product_is(lower, value(la::transpose(lower, context)), input, context));
        for (std::size_t row = 0; row < lower.shape().value().rows; ++row) {
            CHECK(value(semantics::query(value(lower.child(row * lower.shape().value().cols + row)),
                                        semantics::Property::Positive, context)).verdict() == semantics::Verdict::Proven);
            for (std::size_t col = row + 1; col < lower.shape().value().cols; ++col)
                CHECK(equal(value(lower.child(row * lower.shape().value().cols + col)), expression("0", context), context));
        }
    }
    for (const auto source : {"matrix(2,3,1,0,0,0,1,0)", "matrix(2,2,1,2,2,4)",
                              "matrix(1,1,x)", "matrix(0,4)"})
        CHECK(!value(la::qr(expression(source, context), context)));
    CHECK(!value(la::cholesky(expression("matrix(1,1,x)", context), context)));
    for (const auto source : {"matrix(2,2,1,2,0,1)", "matrix(2,2,-1,0,0,1)",
                              "matrix(2,2,1,0,0,0)", "matrix(2,2,1,2,2,1)"})
        CHECK(fails(la::cholesky(expression(source, context), context), ErrorCode::Domain));
    CHECK(fails(la::cholesky(expression("matrix(1,2,1,2)", context), context), ErrorCode::InvalidArgument));
    CHECK(fails(la::qr(expression("1", context), context), ErrorCode::InvalidArgument));
    CHECK(fails(la::qr(expression("matrix(1,1,complex(0,1))", context), context), ErrorCode::Domain));
    const auto empty = value(matrix(std::numeric_limits<std::size_t>::max(), 0, {}, context));
    CHECK(decided(la::qr(empty, context)).orthogonal.shape() == empty.shape());
    return true;
}
bool orthogonal_rounding() {
    for (const auto precision : {15, 100}) {
        Context context;
        const auto high = value(approximate(expression("-1", context), precision, context));
        const auto low = value(approximate(expression("1", context), 15, context));
        const auto factors = decided(la::qr(value(matrix(2, 1, {high, low}, context)), context));
        CHECK(equal(value(factors.orthogonal.child(0)),
                    value(approximate(expression("-sqrt(1/2)", context), precision, context)), context));
        CHECK(equal(value(factors.orthogonal.child(1)),
                    value(approximate(expression("sqrt(1/2)", context), precision, context)), context));
        for (const auto *part : {&factors.orthogonal, &factors.upper})
            for (std::size_t i = 0; i < part->child_count(); ++i)
                CHECK(value(part->child(i)).precision() == precision);
        const auto two = value(approximate(expression("2", context), precision, context));
        const auto minus_one = expression("-1", context);
        const auto lower = decided(la::cholesky(value(matrix(2, 2, {two, minus_one, minus_one, two}, context)), context));
        CHECK(equal(value(lower.child(2)),
                    value(approximate(expression("-sqrt(1/2)", context), precision, context)), context));
        CHECK(equal(value(lower.child(3)),
                    value(approximate(expression("sqrt(3/2)", context), precision, context)), context));
        for (std::size_t i = 0; i < lower.child_count(); ++i) CHECK(value(lower.child(i)).precision() == precision);
        const auto basis = decided(la::gram_schmidt(value(matrix(2, 1, {high, low}, context)), true, context));
        CHECK(equal(basis.expression(), factors.orthogonal, context));
    }
    for (const auto rounding : {Rounding::Floor, Rounding::Ceiling}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context context({}, policy);
        const auto factors = decided(la::qr(expression("matrix(2,1,approximate(-1,15),1)", context), context));
        CHECK(equal(value(factors.orthogonal.child(0)), expression(rounding == Rounding::Floor ?
            "-0.707106781186548" : "-0.707106781186547", context), context));
        CHECK(equal(value(factors.orthogonal.child(1)), expression(rounding == Rounding::Floor ?
            "0.707106781186547" : "0.707106781186548", context), context));
        const auto lower = decided(la::cholesky(expression("matrix(2,2,approximate(2,15),-1,-1,2)", context), context));
        CHECK(equal(value(lower.child(2)), expression(rounding == Rounding::Floor ?
            "-0.707106781186548" : "-0.707106781186547", context), context));
    }
    return true;
}
bool gram_schmidt() {
    Context context;
    const auto input = expression("matrix(3,3,1,2,1,1,2,0,0,0,1)", context);
    const auto orthogonal = decided(la::gram_schmidt(input, false, context));
    CHECK(orthogonal.kind() == semantics::ResultKind::Value);
    CHECK(equal(orthogonal.expression(), expression("matrix(3,2,1,1/2,1,-1/2,0,1)", context), context));
    const auto gram = decided(la::multiply(value(la::transpose(orthogonal.expression(), context)),
                                          orthogonal.expression(), context));
    CHECK(equal(gram, expression("matrix(2,2,2,0,0,3/2)", context), context));
    CHECK(product_is(orthogonal.expression(), expression("matrix(2,3,1,2,1/2,0,0,1)", context), input, context));
    const auto normalized = decided(la::gram_schmidt(input, true, context));
    CHECK(product_is(value(la::transpose(normalized.expression(), context)), normalized.expression(),
                     identity(2, context), context));
    const auto symbolic = decided(la::gram_schmidt(expression("matrix(2,3,x,2*x,0,0,0,1)", context), true, context));
    CHECK(symbolic.kind() == semantics::ResultKind::Conditional);
    CHECK(symbolic.expression().shape().value().cols == 2);
    const auto x = expression("x", context);
    for (const auto point : {-2, 0, 3}) {
        const auto replacement = value(rule(x, value(integer(point, context)), context));
        bool admitted = true;
        for (const auto &condition : symbolic.conditions()) {
            const auto subject = value(substitute(condition.subject, replacement, context));
            const auto proof = value(semantics::query(subject, condition.property, context)).verdict();
            CHECK(proof != semantics::Verdict::Undetermined);
            admitted = admitted && ((proof == semantics::Verdict::Proven) == condition.truth);
        }
        CHECK(admitted == (point != 0));
        if (admitted) {
            const auto basis = value(substitute(symbolic.expression(), replacement, context));
            CHECK(product_is(value(la::transpose(basis, context)), basis, identity(2, context), context));
        }
    }
    const auto hole = decided(la::gram_schmidt(expression("matrix(1,1,1/x)", context), false, context));
    CHECK(hole.kind() == semantics::ResultKind::Conditional && !hole.conditions().empty());
    const auto zero_rule = value(rule(x, expression("0", context), context));
    bool excluded = false;
    for (const auto &condition : hole.conditions()) {
        const auto subject = substitute(condition.subject, zero_rule, context);
        if (!subject) {
            CHECK(fails(subject, ErrorCode::Domain));
            excluded = true;
            continue;
        }
        const auto proof = semantics::query(subject.value(), condition.property, context);
        excluded = excluded || fails(proof, ErrorCode::Domain) ||
            (proof && proof.value().verdict() != semantics::Verdict::Undetermined &&
             ((proof.value().verdict() == semantics::Verdict::Proven) != condition.truth));
    }
    CHECK(excluded);
    CHECK(fails(la::gram_schmidt(expression("matrix(1,1,complex(0,1))", context), true, context), ErrorCode::Domain));
    CHECK(decided(la::gram_schmidt(expression("matrix(2,2,0,0,0,0)", context), true, context)).expression().shape().value().cols == 0);
    CHECK(decided(la::gram_schmidt(value(matrix(0, std::numeric_limits<std::size_t>::max(), {}, context)),
                                   true, context)).expression().shape().value().cols == 0);
    return true;
}
bool quadratic_forms() {
    Context context;
    const auto x = expression("x", context), y = expression("y", context);
    const std::vector<Expression> variables{x, y};
    for (const auto source : {"x^2+2*x*y+3*y^2", "(x+y)^2", "a*x^2+b*x*y+c*y^2",
                              "(a+1)*x^2+sin(b)*x*y", "0"}) {
        const auto input = expression(source, context);
        const auto result = decided(la::quadratic_form_matrix(input, variables, context));
        CHECK(result.kind() == semantics::ResultKind::Value);
        const auto column = value(matrix(2, 1, variables, context));
        const auto product = decided(la::multiply(result.expression(), column, context));
        const auto reconstructed = decided(la::multiply(value(la::transpose(column, context)), product, context));
        CHECK(equal(value(reconstructed.child(0)), input, context));
    }
    CHECK(equal(decided(la::quadratic_form_matrix(expression("x^2+3*x*y+2*y^2", context), variables, context)).expression(),
                expression("matrix(2,2,1,3/2,3/2,2)", context), context));
    const auto conditional = decided(la::quadratic_form_matrix(expression("x^2/a", context), variables, context));
    CHECK(conditional.kind() == semantics::ResultKind::Conditional && !conditional.conditions().empty());
    const auto a = expression("a", context);
    const auto supplied = value(substitute(conditional.expression(), value(rule(a, expression("2", context), context)), context));
    CHECK(equal(supplied, expression("matrix(2,2,1/2,0,0,0)", context), context));
    bool excluded = false;
    for (const auto &condition : conditional.conditions()) {
        const auto subject = substitute(condition.subject, value(rule(a, expression("0", context), context)), context);
        if (!subject) {
            CHECK(fails(subject, ErrorCode::Domain));
            excluded = true;
            continue;
        }
        const auto proof = semantics::query(subject.value(), condition.property, context);
        excluded = excluded || fails(proof, ErrorCode::Domain) ||
            (proof && proof.value().verdict() != semantics::Verdict::Undetermined &&
             ((proof.value().verdict() == semantics::Verdict::Proven) != condition.truth));
    }
    CHECK(excluded);
    CHECK(decided(la::quadratic_form_matrix(expression("0", context), {}, context)).expression().child_count() == 0);
    for (const auto source : {"1", "x", "x^3", "x^2+y", "sin(x)", "x^2*y", "x*y^2",
                              "x^2+1", "approximate(2,15)*x^2"})
        CHECK(!value(la::quadratic_form_matrix(expression(source, context), variables, context)));
    CHECK(!value(la::quadratic_form_matrix(expression("1", context), {}, context)));
    CHECK(fails(la::quadratic_form_matrix(expression("x^2", context), {x, x}, context), ErrorCode::InvalidArgument));
    CHECK(fails(la::quadratic_form_matrix(expression("x^2", context), {expression("1", context)}, context),
                ErrorCode::InvalidArgument));
    const auto byte_name = value(symbol(std::string_view("x\0y", 3), context));
    const auto byte_form = value(power(byte_name, expression("2", context), context));
    CHECK(equal(decided(la::quadratic_form_matrix(byte_form, {byte_name, x}, context)).expression(),
                expression("matrix(2,2,1,0,0,0)", context), context));
    return true;
}

bool execution_contracts() {
    Context source;
    const auto a = expression("matrix(2,2,1,2,3,4)", source);
    const auto infinity = value(lmcas::infinity(InfinitySign::Positive, source));
    const auto nonfinite = value(matrix(1, 1, {infinity}, source));
    CHECK(equal(decided(la::norm(nonfinite, la::Norm::One, source)), infinity, source));
    CHECK(equal(decided(la::trace(nonfinite, source)), infinity, source));
    CHECK(fails(la::lu(nonfinite, source), ErrorCode::Domain));
    CHECK(fails(la::qr(nonfinite, source), ErrorCode::Domain));
    CHECK(fails(la::cholesky(nonfinite, source), ErrorCode::Domain));
    CHECK(fails(la::gram_schmidt(nonfinite, true, source), ErrorCode::Domain));
    CHECK(fails(la::gram_schmidt(expression("1", source), true, source), ErrorCode::InvalidArgument));
    CHECK(fails(la::cholesky(expression("1", source), source), ErrorCode::InvalidArgument));
    const auto uncertain = expression("matrix(1,1,1/x)", source);
    CHECK(!value(la::norm(uncertain, la::Norm::Frobenius, source)));
    CHECK(!value(la::trace(uncertain, source)));
    Context exhausted(test::step_budget(0));
    CHECK(fails(la::trace(a, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::kronecker(a, a, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::norm(a, la::Norm::One, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::lu(a, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::smith(a, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::transpose(a, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::qr(a, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::cholesky(a, exhausted), ErrorCode::ResourceLimit));
    CHECK(fails(la::gram_schmidt(a, true, exhausted), ErrorCode::ResourceLimit));
    const auto x = expression("x", source);
    const auto quadratic = expression("x^2", source);
    CHECK(fails(la::quadratic_form_matrix(quadratic, {x}, exhausted), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(la::lu(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(la::smith(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(la::transpose(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(la::qr(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(la::cholesky(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(la::gram_schmidt(a, false, cancelled), ErrorCode::Cancelled));
    CHECK(fails(la::quadratic_form_matrix(quadratic, {x}, cancelled), ErrorCode::Cancelled));
    bool wrong_thread = false;
    std::thread worker([&] {
        wrong_thread = fails(la::norm(a, la::Norm::Infinity, source), ErrorCode::WrongThread) &&
            fails(la::transpose(a, source), ErrorCode::WrongThread) &&
            fails(la::qr(a, source), ErrorCode::WrongThread) &&
            fails(la::cholesky(a, source), ErrorCode::WrongThread) &&
            fails(la::gram_schmidt(a, true, source), ErrorCode::WrongThread) &&
            fails(la::quadratic_form_matrix(quadratic, {x}, source), ErrorCode::WrongThread);
    });
    worker.join();
    CHECK(wrong_thread);
    auto moved = a;
    const auto retained = std::move(moved);
    CHECK(fails(la::transpose(moved, source), ErrorCode::InvalidArgument));
    CHECK(fails(la::qr(moved, source), ErrorCode::InvalidArgument));
    CHECK(fails(la::cholesky(moved, source), ErrorCode::InvalidArgument));
    CHECK(fails(la::gram_schmidt(moved, false, source), ErrorCode::InvalidArgument));
    CHECK(fails(la::quadratic_form_matrix(moved, {x}, source), ErrorCode::InvalidArgument));
    CHECK(same_structure(retained, a));
    return true;
}
} // namespace

int properties_test_matrix_decomposition(int, char **) {
    return trace_and_kronecker() && norms() && lu_factorization() && smith_form() && structural_transpose() &&
        orthogonal_factorizations() && orthogonal_rounding() && gram_schmidt() && quadratic_forms() &&
        execution_contracts() ? 0 : 1;
}
