#include <lmcas/numeric_linear_algebra.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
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
    }
    Context context;
    const auto tiny = value("matrix(2,2,1,0,0,1e-40)", context);
    CHECK(take(decomposition::effective_rank(tiny, value("0", context), 100, 15, context)) == 1);
    CHECK(take(decomposition::effective_rank(tiny, value("1e-50", context), 100, 15, context)) == 2);
    auto exact_rank = take(linear_algebra::rank(tiny, context));
    CHECK(exact_rank && *exact_rank == 2);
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
    Budget budget;
    budget.max_steps = 2;
    Context limited(budget);
    auto exhausted = decomposition::svd(input, 10, 100, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    CHECK(take(encode(input, setup)) == before);
    return true;
}
}

int main() {
    try { return svd_and_projections() && eigenvalues_and_vectors() && payloads_and_failures() ? 0 : 1; }
    catch (const lmcas::Failure &error) { std::fprintf(stderr, "%s\n", error.message); return 1; }
}
