#include <lmcas/linear_algebra.hpp>
#include <lmcas/text.hpp>

#include "support/check.hpp"
#include "support/matrix.hpp"

namespace {
using namespace lmcas;
namespace la = lmcas::linear_algebra;
using semantics::Verdict;
using test::decided;
using test::fails;
using test::matrix::expression;
using test::value;

bool equal(const Expression &left, const Expression &right, Context &context) {
    return value(semantics::equivalent(left, right, context)).verdict() == Verdict::Proven;
}


bool deficient_rank() {
    Context context;
    for (const auto source : {"matrix(2,2,1,0,0,0)", "matrix(2,2,1,2,2,4)",
                              "matrix(2,3,1,2,3,2,4,6)", "matrix(3,2,1,2,2,4,3,6)",
                              "matrix(1,1,0)", "matrix(2,3,0,0,0,0,0,0)"}) {
        const auto input = expression(source, context);
        CHECK(decided(la::rank(input, context)) < (input.shape().value().rows < input.shape().value().cols ?
                                                input.shape().value().rows : input.shape().value().cols));
        if (input.shape().value().rows == input.shape().value().cols)
            CHECK(fails(la::inverse(input, context), ErrorCode::Domain));
    }
    return true;
}

bool tiny_nonzero() {
    Context context;
    const auto input = expression("matrix(2,2,1,0,0,approximate(1e-200,15))", context);
    CHECK(decided(la::rank(input, context)) == 2);
    const auto inverse = decided(la::inverse(input, context));
    CHECK(equal(value(inverse.child(3)), expression("1e200", context), context));
    CHECK(decided(la::check_product(input, inverse, expression("matrix(2,2,1,0,0,1)", context),
                                   context)).zero_residual.verdict() == Verdict::Proven);
    // Scaling does not make genuine stored nonzero entries zero.
    const auto scaled = expression("matrix(2,2,approximate(2e-200,15),approximate(1e-200,15),"
                                   "approximate(1e-200,15),approximate(2e-200,15))", context);
    CHECK(decided(la::rank(scaled, context)) == 2);
    const auto nearby = expression("matrix(2,2,1,1,1,approximate(1.00000000000000000001,100))", context);
    CHECK(decided(la::rank(nearby, context)) == 2);
    const auto nearby_inverse = decided(la::inverse(nearby, context));
    CHECK(equal(value(nearby_inverse.child(0)), expression("100000000000000000001", context), context));
    CHECK(equal(value(nearby_inverse.child(1)), expression("-100000000000000000000", context), context));
    CHECK(decided(la::check_product(nearby, nearby_inverse, expression("matrix(2,2,1,0,0,1)", context),
                                   context)).zero_residual.verdict() == Verdict::Proven);
    return true;
}

} // namespace

int robustness_test_matrix_condition(int, char **) {
    return deficient_rank() && tiny_nonzero() ? 0 : 1;
}
