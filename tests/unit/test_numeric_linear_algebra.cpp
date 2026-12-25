#include <lmcas/numeric_linear_algebra.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#include "support/check.hpp"
#include "support/context.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using test::take;

Expression value(const char *text, Context &context) { return take(parse(text, context)); }
Expression stored(const Expression &input, Context &context) {
    return take(parse(take(display(input, context)), context));
}
Expression product(Expression a, Expression b, Context &context) {
    auto result = take(linear_algebra::multiply(std::move(a), std::move(b), context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "closed test product was undecided"};
    return std::move(*result);
}
bool near(const Expression &actual, const Expression &expected, std::int64_t precision, Context &context) {
    const auto epsilon = value(precision == 15 ? "1e-12" : "1e-97", context);
    const auto negative = take(negate(epsilon, context));
    auto difference = take(subtract(stored(actual, context), stored(expected, context), context));
    return take(numeric_compare(difference, epsilon, context)) < 0 &&
        take(numeric_compare(difference, negative, context)) > 0;
}
bool matrix_near(const Expression &actual, const Expression &expected, std::int64_t precision, Context &context) {
    if (!(actual.shape() == expected.shape())) return false;
    for (std::size_t i = 0; i < actual.child_count(); ++i)
        if (!near(take(actual.child(i)), take(expected.child(i)), precision, context)) return false;
    return true;
}

bool svd_and_projections() {
    for (const auto precision : {15, 100}) {
        Context context;
        // Rational orthogonal factors with singular values 5 and 2.
        const auto input = value("matrix(3,2,171/65,28/13,28/65,54/13,0,0)", context);
        const auto before = take(encode(input, context));
        auto result = take(decomposition::svd(input, 100, precision, context));
        CHECK(near(take(result.singular_values.child(0)), value("5", context), precision, context));
        CHECK(near(take(result.singular_values.child(1)), value("2", context), precision, context));
        CHECK(take(result.singular_values.child(0)).precision() == precision);
        const auto u = stored(result.left, context), vt = stored(result.right_transpose, context);
        const auto sigma = value("matrix(3,2,5,0,0,2,0,0)", context);
        CHECK(matrix_near(product(product(u, sigma, context), vt, context), input, precision, context));
        CHECK(matrix_near(product(take(linear_algebra::transpose(u, context)), u, context),
            value("matrix(3,3,1,0,0,0,1,0,0,0,1)", context), precision, context));
        CHECK(matrix_near(product(vt, take(linear_algebra::transpose(vt, context)), context),
            value("matrix(2,2,1,0,0,1)", context), precision, context));
        CHECK(take(encode(input, context)) == before);
        auto inverse = take(decomposition::pseudoinverse(value("matrix(2,2,1,2,2,4)", context),
            value("0", context), 100, precision, context));
        CHECK(matrix_near(inverse, value("matrix(2,2,1/25,2/25,2/25,4/25)", context), precision, context));
        const auto wide = take(decomposition::pseudoinverse(value("matrix(1,2,1,1)", context),
            value("0", context), 100, precision, context));
        CHECK(matrix_near(wide, value("matrix(2,1,1/2,1/2)", context), precision, context));
        CHECK(matrix_near(product(wide, value("matrix(1,1,6)", context), context),
            value("matrix(2,1,3,3)", context), precision, context));
    }
    Context context;
    const auto tiny = value("matrix(2,2,1,0,0,1e-40)", context);
    CHECK(take(decomposition::effective_rank(tiny, value("0", context), 100, 15, context)) == 1);
    CHECK(take(decomposition::effective_rank(tiny, value("1e-50", context), 100, 15, context)) == 2);
    auto exact_rank = take(linear_algebra::rank(tiny, context));
    CHECK(exact_rank && *exact_rank == 2);
    // Both cutoffs and the singular value round to 0.667 at three digits.
    const auto ratio = value("matrix(1,1,2/3)", context);
    CHECK(take(decomposition::effective_rank(ratio, value("6666/10000", context), 10, 3, context)) == 1);
    CHECK(take(decomposition::effective_rank(ratio, value("6667/10000", context), 10, 3, context)) == 0);
    return true;
}

bool eigenvalues_and_vectors() {
    for (const auto precision : {15, 100}) {
        Context context;
        const auto input = value("matrix(2,2,2,1,1,2)", context);
        auto result = take(decomposition::eigen(input, decomposition::EigenKind::Symmetric,
            true, 100, precision, context));
        CHECK(result.vectors);
        CHECK(near(take(result.values.child(0)), value("1", context), precision, context));
        CHECK(near(take(result.values.child(1)), value("3", context), precision, context));
        const auto vectors = stored(*result.vectors, context);
        CHECK(matrix_near(product(input, vectors, context),
            product(vectors, value("matrix(2,2,1,0,0,3)", context), context), precision, context));
        CHECK(matrix_near(product(take(linear_algebra::transpose(vectors, context)), vectors, context),
            value("matrix(2,2,1,0,0,1)", context), precision, context));
        auto values_only = take(decomposition::eigen(input, decomposition::EigenKind::Symmetric,
            false, 100, precision, context));
        CHECK(!values_only.vectors && take(encode(values_only.values, context)) == take(encode(result.values, context)));
        const auto rotation = value("matrix(2,2,0,-1,1,0)", context);
        auto general = take(decomposition::eigen(rotation, decomposition::EigenKind::General,
            true, 100, precision, context));
        CHECK(general.vectors);
        CHECK(take(numeric_equal(take(general.values.child(0)), value("complex(0,1)", context), context)));
        CHECK(take(numeric_equal(take(general.values.child(1)), value("complex(0,-1)", context), context)));
        const auto columns = stored(*general.vectors, context);
        const auto residual_left = product(rotation, columns, context);
        const auto residual_right = product(columns,
            value("matrix(2,2,complex(0,1),0,0,complex(0,-1))", context), context);
        for (std::size_t i = 0; i < residual_left.child_count(); ++i)
            CHECK(take(numeric_equal(take(residual_left.child(i)), take(residual_right.child(i)), context)));
    }
    return true;
}

bool matrix_exponentials() {
    for (const auto precision : {15, 100}) {
        Context context;
        // A = I + N with N^2 = 0, but no triangular structure.
        const auto input = value("matrix(2,2,2,1,-1,0)", context);
        const auto before = take(encode(input, context));
        const auto e = take(approximate(value("exp(1)", context), precision, context));
        const auto result = take(decomposition::expm(input, precision, context));
        CHECK(matrix_near(result, take(matrix(2, 2, {take(add(e, e, context)), e,
            take(negate(e, context)), value("0", context)}, context)), precision, context));
        CHECK(take(result.child(0)).precision() == precision);
        CHECK(take(encode(input, context)) == before);

        const auto rotation = value("matrix(2,2,0,-1e25,1e25,0)", context);
        const auto cosine = take(approximate(value("cos(1e25)", context), precision, context));
        const auto sine = take(approximate(value("sin(1e25)", context), precision, context));
        CHECK(matrix_near(take(decomposition::expm(rotation, precision, context)),
            take(matrix(2, 2, {cosine, take(negate(sine, context)), sine, cosine}, context)), precision, context));
        const auto imaginary = take(decomposition::expm(value("matrix(1,1,complex(0,1))", context),
            precision, context));
        const auto phase = take(imaginary.child(0));
        CHECK(near(take(phase.child(0)), take(approximate(value("cos(1)", context), precision, context)), precision, context));
        CHECK(near(take(phase.child(1)), take(approximate(value("sin(1)", context), precision, context)), precision, context));
    }
    Context context;
    CHECK(matrix_near(take(decomposition::expm(value("matrix(2,2,0,0,0,0)", context), 15, context)),
        value("matrix(2,2,1,0,0,1)", context), 15, context));
    auto rectangle = decomposition::expm(value("matrix(1,2,1,2)", context), 15, context);
    CHECK(!rectangle && rectangle.error().code == ErrorCode::InvalidArgument);
    auto invalid = decomposition::expm(value("matrix(1,1,1)", context), 0, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    return true;
}

bool payloads_and_failures() {
    Context setup;
    auto imported = take(import_binary64(0.1, setup));
    const auto input = take(matrix(1, 1, {imported}, setup));
    const auto before = take(encode(input, setup));
    auto result = take(decomposition::svd(input, 10, 100, setup));
    CHECK(take(numeric_equal(take(result.singular_values.child(0)),
        value("0.1000000000000000055511151231257827021181583404541015625", setup), setup)));
    CHECK(take(encode(input, setup)) == before);
    auto no_precision = decomposition::svd(input, 10, 0, setup);
    CHECK(!no_precision && no_precision.error().code == ErrorCode::InvalidArgument);
    auto no_iterations = decomposition::svd(input, 0, 15, setup);
    CHECK(!no_iterations && no_iterations.error().code == ErrorCode::InvalidArgument);
    auto asymmetric = decomposition::eigen(value("matrix(2,2,1,1,0,2)", setup),
        decomposition::EigenKind::Symmetric, true, 100, 15, setup);
    CHECK(!asymmetric && asymmetric.error().code == ErrorCode::Domain);
    Context cancelled;
    cancelled.cancel();
    auto stopped = decomposition::svd(input, 10, 100, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Context limited(test::step_budget(2));
    auto exhausted = decomposition::svd(input, 10, 100, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    CHECK(take(encode(input, setup)) == before);
    return true;
}
}

int unit_test_numeric_linear_algebra(int, char **) {
    try { return svd_and_projections() && eigenvalues_and_vectors() && matrix_exponentials() && payloads_and_failures() ? 0 : 1; }
    catch (const lmcas::Failure &error) { std::fprintf(stderr, "%s\n", error.message); return 1; }
}
