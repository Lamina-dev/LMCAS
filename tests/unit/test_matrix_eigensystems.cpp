#include <lmcas/linear_algebra.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <string>
#include <thread>

#include "support/check.hpp"
#include "support/context.hpp"
#include "support/matrix.hpp"

namespace {
using namespace lmcas;
namespace la = lmcas::linear_algebra;
using semantics::Property;
using semantics::Verdict;
using test::decided;
using test::fails;
using test::matrix::equal;
using test::matrix::expression;
using test::value;

bool spectra() {
    Context context;
    for (const auto source : {"matrix(3,3,3,1,2,0,1,4,0,0,3)", "matrix(3,3,3,0,0,1,1,0,2,4,3)"})
        CHECK(equal(decided(la::eigenvalues(expression(source, context), context)),
                    expression("vector(3,1,3)", context), context));
    const auto repeated = expression("matrix(3,3,1,1,0,0,2,0,0,1,1)", context);
    CHECK(equal(decided(la::eigenvalues(repeated, context)), expression("vector(2,1,1)", context), context));
    CHECK(equal(decided(la::eigenvalues(expression("matrix(2,2,0,-1,1,0)", context), context)),
                expression("vector(complex(0,-1),complex(0,1))", context), context));
    CHECK(equal(decided(la::eigenvalues(expression("matrix(0,0)", context), context)),
                expression("vector()", context), context));
    const auto x = expression("lambda", context);
    const auto companion = expression("matrix(3,3,0,0,2,1,0,0,0,1,0)", context);
    Context roots(test::aggregate_budget());
    const auto spectrum = decided(la::eigenvalues(companion, roots));
    CHECK(spectrum.child_count() == 3);
    const auto polynomial = decided(la::characteristic_polynomial(companion, x, roots));
    for (std::size_t i = 0; i < spectrum.child_count(); ++i) {
        const auto lambda = value(spectrum.child(i));
        CHECK(lambda.precision() == 0);
        CHECK(equal(value(substitute(polynomial, value(rule(x, lambda, roots)), roots)), expression("0", roots), roots));
        for (std::size_t j = 0; j < i; ++j)
            CHECK(value(semantics::query(value(subtract(lambda, value(spectrum.child(j)), roots)),
                                        Property::Nonzero, roots)).verdict() == Verdict::Proven);
    }
    return true;
}


bool symbolic_spectra() {
    Context source;
    const auto x = expression("x", source);
    const auto finite = value(Assumptions::create({{x, Property::Finite}}, source));
    Context context({}, {}, finite);
    const auto collision = expression("matrix(2,2,__matrix_eigenvalue,1,0,lambda)", source);
    CHECK(equal(decided(la::eigenvalues(collision, context)), expression("vector(__matrix_eigenvalue,lambda)", source), context));
    const auto shifted = decided(la::eigenvalues(expression("matrix(2,2,x,1,1,0)", source), context));
    const auto specialize = [&](const Expression &values, const char *at) {
        return value(substitute(values, value(rule(x, expression(at, context), context)), context));
    };
    CHECK(equal(specialize(shifted, "3/2"), expression("vector(-1/2,2)", context), context));
    const auto companion = expression("matrix(2,2,0,1,x,0)", source);
    const auto values = decided(la::eigenvalues(companion, context));
    CHECK(equal(values, expression("vector(-sqrt(x),sqrt(x))", context), context));
    CHECK(equal(specialize(values, "0"), expression("vector(0,0)", context), context));
    const auto complex_input = expression("matrix(2,2,0,1,complex(0,1),0)", source);
    const auto pair = decided(la::eigenvalues(complex_input, context));
    CHECK(equal(pair, expression("vector(-sqrt(complex(0,1)),sqrt(complex(0,1)))", context), context));
    const auto hole = expression("matrix(1,1,1/x)", source);
    CHECK(!value(la::eigenvalues(hole, context)));
    CHECK(!value(la::eigenspaces(hole, context)));
    CHECK(!value(la::jordan(hole, context)));
    CHECK(!value(la::jordan(companion, context)));
    CHECK(!value(la::jordan(expression("matrix(2,2,2,x,0,2)", context), context)));
    const auto branches = decided(la::eigenspaces(companion, context));
    for (const auto point : {"0", "-1", "4"}) {
        std::size_t count = 0;
        const auto replacement = value(rule(x, expression(point, context), context));
        for (const auto &space : branches) {
            CHECK(space.conditions.size() == 1);
            const auto active = value(semantics::substitute(space.conditions[0], replacement, context));
            if (value(semantics::query(active, context)).verdict() != Verdict::Proven) continue;
            CHECK(space.basis.shape()->cols == 1);
            CHECK(space.algebraic_multiplicity == (point[0] == '0' ? 2u : 1u));
            count += space.algebraic_multiplicity;
        }
        CHECK(count == 2);
    }
    return true;
}

bool exact_vectors() {
    Context context;
    const auto input = expression("matrix(2,2,3,4,1,3)", context);
    const auto spaces = decided(la::eigenspaces(input, context));
    CHECK(spaces.size() == 2);
    for (std::size_t i = 0; i < spaces.size(); ++i) {
        const auto &space = spaces[i];
        CHECK(space.algebraic_multiplicity == 1);
        CHECK(equal(space.eigenvalue, expression(i ? "5" : "1", context), context));
        CHECK(space.basis.shape()->rows == 2 && space.basis.shape()->cols == 1);
        CHECK(space.basis.precision() == 0);
        const auto image = decided(la::multiply(space.basis, value(matrix(1, 1, {space.eigenvalue}, context)), context));
        CHECK(decided(la::check_product(input, space.basis, image, context)).zero_residual.verdict() == Verdict::Proven);
        CHECK(equal(decided(la::norm(space.basis, la::Norm::Frobenius, context)), expression("1", context), context));
    }
    const auto defective = decided(la::eigenspaces(expression("matrix(2,2,2,-3/2,0,2)", context), context));
    CHECK(defective.size() == 1 && defective.front().algebraic_multiplicity == 2);
    CHECK(equal(defective.front().basis, expression("matrix(2,1,1,0)", context), context));
    const auto repeated = decided(la::eigenspaces(expression("matrix(3,3,4,0,0,0,2,0,0,0,4)", context), context));
    CHECK(repeated.size() == 2 && repeated.front().algebraic_multiplicity == 2);
    CHECK(equal(repeated.front().basis, expression("matrix(3,2,1,0,0,0,0,1)", context), context));
    const auto rotation = expression("matrix(2,2,0,-1,1,0)", context);
    const auto complex_spaces = decided(la::eigenspaces(rotation, context));
    CHECK(complex_spaces.size() == 2);
    for (const auto &space : complex_spaces) {
        const auto image = decided(la::multiply(space.basis, value(matrix(1, 1, {space.eigenvalue}, context)), context));
        CHECK(decided(la::check_product(rotation, space.basis, image, context)).zero_residual.verdict() == Verdict::Proven);
    }
    CHECK(decided(la::eigenspaces(expression("matrix(0,0)", context), context)).empty());
    return true;
}

bool matrix_functions() {
    Context source;
    const auto n = expression("n", source), t = expression("t", source);
    const auto facts = value(Assumptions::create({{n, Property::Natural}, {t, Property::Real}}, source));
    Context context({}, {}, facts);
    const auto mixed = expression("matrix(3,3,2,1,0,0,2,1,0,0,3)", context);
    CHECK(!value(la::natural_power(mixed, n, source)));
    const auto powers = decided(la::natural_power(mixed, n, context));
    const auto nilpotent = expression("matrix(2,2,0,-3,0,0)", context);
    const auto nilpowers = decided(la::natural_power(nilpotent, n, context));
    for (int k : {0, 1, 2, 5}) {
        const auto at = value(rule(n, value(integer(k, context)), context));
        const auto evaluate = [&](const Expression &power) {
            return value(semantics::simplify(value(substitute(power, at, context)), context)).expression();
        };
        CHECK(equal(evaluate(powers), decided(la::integer_power(mixed, k, context)), context));
        CHECK(equal(evaluate(nilpowers), decided(la::integer_power(nilpotent, k, context)), context));
    }
    CHECK(equal(decided(la::exponential(nilpotent, t, context)), expression("matrix(2,2,1,-3*t,0,1)", context), context));
    const auto skew = expression("matrix(2,2,0,3,-3,0)", context);
    CHECK(equal(decided(la::exponential(skew, t, context)),
                expression("matrix(2,2,cos(3*t),sin(3*t),-sin(3*t),cos(3*t))", context), context));
    const auto spiral = expression("matrix(2,2,2,-4,1,2)", context);
    CHECK(equal(decided(la::exponential(spiral, t, context)),
                expression("matrix(2,2,exp(2*t)*cos(2*t),-2*(exp(2*t)*sin(2*t)),"
                           "1/2*(exp(2*t)*sin(2*t)),exp(2*t)*cos(2*t))", context), context));
    return true;
}

bool annihilators() {
    Context context;
    const auto x = expression("x", context);
    const auto split = expression("matrix(3,3,4,0,0,0,4,0,0,0,4)", context);
    const auto defective = expression("matrix(3,3,4,1,0,0,4,0,0,0,4)", context);
    CHECK(equal(decided(la::minimal_polynomial(split, x, context)), expression("x-4", context), context));
    CHECK(equal(decided(la::minimal_polynomial(defective, x, context)), expression("x*(x-8)+16", context), context));
    CHECK(decided(la::diagonalizable(split, context)));
    CHECK(!decided(la::diagonalizable(defective, context)));
    CHECK(!value(la::diagonalizable(expression("matrix(2,2,1,x,0,1)", context), context)));
    CHECK(fails(la::minimal_polynomial(expression("matrix(1,1,x)", context), x, context), ErrorCode::InvalidArgument));
    return true;
}

bool covariance_and_regions() {
    Context context;
    const auto a = expression("a", context);
    const auto input = expression("matrix(3,3,1,a,0,a,9,0,0,0,1)", context);
    const auto regions = decided(la::positive_definiteness_regions(input, a, context));
    CHECK(regions.conditions.empty());
    for (int k : {-4, -3, -2, 0, 2, 3, 4}) {
        const auto point = value(integer(k, context));
        CHECK(value(sets::contains(regions.definite, point, context)).verdict() ==
              ((k > -3 && k < 3) ? Verdict::Proven : Verdict::Disproven));
        CHECK(value(sets::contains(regions.singular_semidefinite, point, context)).verdict() ==
              ((k == -3 || k == 3) ? Verdict::Proven : Verdict::Disproven));
    }
    const auto tie = expression("matrix(3,3,1,0,0,0,3,0,0,0,3)", context);
    const auto pc = decided(la::leading_principal_component(tie, context));
    CHECK(equal(pc.variance_ratio, expression("3/7", context), context));
    const auto transpose = value(la::transpose(pc.directions, context));
    CHECK(equal(decided(la::multiply(transpose, pc.directions, context)), value(la::identity(2, context)), context));
    CHECK(equal(decided(la::multiply(tie, pc.directions, context)),
                decided(la::elementwise(pc.directions, expression("3", context), la::Elementwise::Multiply, context)), context));
    CHECK(fails(la::leading_principal_component(expression("matrix(2,2,1,2,2,1)", context), context), ErrorCode::Domain));
    return true;
}

bool jordan_forms() {
    Context context;
    struct Case {
        const char *input;
        const char *form;
        std::size_t chains;
    };
    const Case cases[]{
        {"matrix(3,3,4,1,-2,1,2,-1,2,1,0)", "matrix(3,3,2,1,0,0,2,1,0,0,2)", 1},
        {"matrix(5,5,2,0,-3/2,0,0, 0,5,0,0,0, 0,0,2,0,2, 0,0,0,2,0, 0,0,0,0,2)",
         "matrix(5,5,2,1,0,0,0, 0,2,1,0,0, 0,0,2,0,0, 0,0,0,2,0, 0,0,0,0,5)", 3},
        {"matrix(4,4,2,0,0,0, 0,2,0,0, 1,1,2,0, 1,-1,0,2)",
         "matrix(4,4,2,1,0,0, 0,2,0,0, 0,0,2,1, 0,0,0,2)", 2},
        // N e6 = e4 + e5: only one of e4 and e5 can start a separate two-chain.
        {"matrix(6,6,0,0,0,0,1,0, 0,0,0,1,0,0, 0,0,0,0,0,0, 0,0,0,0,0,1, 0,0,0,0,0,1, 0,0,0,0,0,0)",
         "matrix(6,6,0,1,0,0,0,0, 0,0,1,0,0,0, 0,0,0,0,0,0, 0,0,0,0,1,0, 0,0,0,0,0,0, 0,0,0,0,0,0)", 3},
        {"matrix(2,2,0,-1,1,0)", "matrix(2,2,complex(0,-1),0,0,complex(0,1))", 2},
        {"matrix(2,2,3,0,0,3)", "matrix(2,2,3,0,0,3)", 2},
        {"matrix(0,0)", "matrix(0,0)", 0}
    };
    for (const auto &item : cases) {
        const auto input = expression(item.input, context);
        const auto result = decided(la::jordan(input, context));
        const auto n = input.shape()->rows;
        CHECK(equal(result.form, expression(item.form, context), context));
        CHECK(result.basis.shape() == input.shape());
        CHECK(result.basis.precision() == 0);
        CHECK(decided(la::rank(result.basis, context)) == n);
        const auto image = decided(la::multiply(result.basis, result.form, context));
        CHECK(decided(la::check_product(input, result.basis, image, context)).zero_residual.verdict() == Verdict::Proven);
        auto chains = n;
        for (std::size_t j = 1; j < n; ++j)
            if (equal(value(result.form.child((j - 1) * n + j)), expression("1", context), context)) --chains;
        CHECK(chains == item.chains);
    }
    return true;
}

bool rounded_components(const Expression &actual, const Expression &exact, std::int64_t precision, Context &context) {
    CHECK(actual.shape() == exact.shape());
    for (std::size_t i = 0; i < actual.child_count(); ++i) {
        const auto entry = value(actual.child(i));
        CHECK(entry.precision() == precision);
        const auto text = "round_result(" + value(display(value(exact.child(i)), context)) + "," + std::to_string(precision) + ")";
        CHECK(value(numeric_equal(entry, value(parse(text, context)), context)));
    }
    return true;
}
bool final_rounding() {
    for (const auto precision : {15, 100}) {
        Context context;
        const auto exact = expression("matrix(2,2,1,1/3,0,2)", context);
        const auto zero = value(approximate(expression("0", context), precision, context));
        const auto input = value(matrix(2, 2, {expression("1", context), expression("1/3", context), zero, expression("2", context)}, context));
        CHECK(rounded_components(decided(la::eigenvalues(input, context)), decided(la::eigenvalues(exact, context)), precision, context));
        const auto rounded = decided(la::jordan(input, context)), expected = decided(la::jordan(exact, context));
        CHECK(rounded_components(rounded.basis, expected.basis, precision, context));
        CHECK(rounded_components(rounded.form, expected.form, precision, context));
        const auto imported = value(import_binary64(1.0000000000000002, context));
        const auto distinct = value(matrix(2, 2, {imported, expression("0", context), zero, expression("1", context)}, context));
        CHECK(rounded_components(decided(la::eigenvalues(distinct, context)),
            expression("vector(4503599627370497/4503599627370496,1)", context), precision, context));
    }
    Context context;
    const auto signed_zero = value(import_binary64(-0.0, context));
    const auto zero = value(matrix(1, 1, {signed_zero}, context));
    CHECK(value(decided(la::eigenvalues(zero, context)).child(0)).precision() == 15);
    return true;
}

bool all_fail(const Expression &input, Context &context, ErrorCode code) {
    CHECK(fails(la::eigenvalues(input, context), code));
    CHECK(fails(la::eigenspaces(input, context), code));
    CHECK(fails(la::jordan(input, context), code));
    return true;
}

template<class F>
bool step_budget(F task, const Expression &input) {
    Context measured;
    decided(task(input, measured));
    CHECK(measured.steps_used() > 1);
    Budget budget;
    budget.max_steps = measured.steps_used() - 1;
    Context limited(budget);
    CHECK(fails(task(input, limited), ErrorCode::ResourceLimit));
    return true;
}
bool domains_and_execution() {
    Context source;
    const auto input = expression("matrix(2,2,1,1,0,2)", source);
    CHECK(step_budget(la::eigenvalues, input));
    CHECK(step_budget(la::eigenspaces, input));
    CHECK(step_budget(la::jordan, input));
    for (const auto text : {"1", "matrix(1,2,1,2)", "matrix(0,2)"})
        CHECK(all_fail(expression(text, source), source, ErrorCode::InvalidArgument));
    for (const auto sign : {InfinitySign::Positive, InfinitySign::Negative})
        CHECK(all_fail(value(matrix(1, 1, {value(infinity(sign, source))}, source)), source, ErrorCode::Domain));
    for (int kind = 0; kind < 4; ++kind) {
        Budget budget;
        if (kind == 0) budget.max_steps = 0;
        if (kind == 1) budget.max_depth = 0;
        if (kind == 2) budget.max_output_nodes = 3;
        if (kind == 3) budget.max_expansion_terms = 3;
        Context limited(budget);
        CHECK(all_fail(input, limited, ErrorCode::ResourceLimit));
    }
    Budget budget;
    budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(all_fail(expression("matrix(1,1,approximate(1e100,15))", source), bits, ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(all_fail(input, cancelled, ErrorCode::Cancelled));
    bool wrong_thread = false;
    std::thread worker([&] { wrong_thread = all_fail(input, source, ErrorCode::WrongThread); });
    worker.join();
    CHECK(wrong_thread);
    auto moved = input;
    const auto retained = std::move(moved);
    CHECK(all_fail(moved, source, ErrorCode::InvalidArgument));
    CHECK(same_structure(retained, input));
    const auto survivor = [] {
        Context temporary;
        return decided(la::eigenvalues(expression("matrix(2,2,2,-3/2,0,2)", temporary), temporary));
    }();
    CHECK(equal(survivor, expression("vector(2,2)", source), source));
    return true;
}
} // namespace

int unit_test_matrix_eigensystems(int, char **) {
    return spectra() && symbolic_spectra() && exact_vectors() && jordan_forms() &&
        matrix_functions() && annihilators() && covariance_and_regions() &&
        final_rounding() && domains_and_execution() ? 0 : 1;
}
