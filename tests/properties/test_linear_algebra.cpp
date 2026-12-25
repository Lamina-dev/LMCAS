#include <lmcas/linear_algebra.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>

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
using test::value;

Expression number(std::int64_t n, Context &context) { return value(integer(n, context)); }
Expression mat(std::size_t rows, std::size_t cols, std::initializer_list<std::int64_t> values, Context &context) {
    std::vector<Expression> entries;
    for (const auto n : values) entries.push_back(number(n, context));
    return value(matrix(rows, cols, std::move(entries), context));
}
Expression vec(std::initializer_list<std::int64_t> values, Context &context) {
    std::vector<Expression> entries;
    for (const auto n : values) entries.push_back(number(n, context));
    return value(vector(std::move(entries), context));
}
Expression column(const Expression &values, Context &context) {
    std::vector<Expression> entries;
    for (std::size_t i = 0; i < values.child_count(); ++i) entries.push_back(value(values.child(i)));
    const auto rows = entries.size();
    return value(matrix(rows, 1, std::move(entries), context));
}
bool zero_matrix(const Expression &matrix, Context &context) {
    const auto zero = number(0, context);
    for (std::size_t i = 0; i < matrix.child_count(); ++i)
        if (!equal(value(matrix.child(i)), zero, context)) return false;
    return true;
}

bool products_and_determinants() {
    Context context;
    const auto a = mat(2, 3, {1, 2, 3, 4, 5, 6}, context);
    const auto b = mat(3, 2, {7, 8, 9, 10, 11, 12}, context);
    CHECK(equal(decided(la::multiply(a, b, context)), mat(2, 2, {58, 64, 139, 154}, context), context));
    CHECK(equal(decided(la::determinant(mat(2, 2, {1, 2, 3, 4}, context), context)), number(-2, context), context));
    const auto square = mat(3, 3, {2, 1, 0, 1, 2, 1, 0, 1, 2}, context);
    CHECK(equal(decided(la::determinant(square, context)), number(4, context), context));
    const auto inv = decided(la::inverse(square, context));
    const auto identity = mat(3, 3, {1, 0, 0, 0, 1, 0, 0, 0, 1}, context);
    CHECK(equal(decided(la::multiply(square, inv, context)), identity, context));
    CHECK(equal(decided(la::multiply(inv, square, context)), identity, context));
    const auto swap = mat(2, 2, {0, 2, 3, 4}, context);
    CHECK(equal(decided(la::determinant(swap, context)), number(-6, context), context));
    CHECK(equal(decided(la::multiply(swap, decided(la::inverse(swap, context)), context)),
                mat(2, 2, {1, 0, 0, 1}, context), context));
    CHECK(fails(la::inverse(mat(2, 2, {1, 2, 2, 4}, context), context), ErrorCode::Domain));
    const auto complex_entry = value(complex(number(1, context), number(1, context), context));
    const auto complex_matrix = value(matrix(1, 1, {complex_entry}, context));
    CHECK(equal(decided(la::multiply(complex_matrix, decided(la::inverse(complex_matrix, context)), context)),
                mat(1, 1, {1}, context), context));
    return true;
}

bool elimination_and_nullspaces() {
    Context context;
    const auto a = mat(3, 4, {0, 2, 4, 6, 1, 2, 3, 4, 2, 4, 6, 8}, context);
    const auto reduced = mat(3, 4, {1, 0, -1, -2, 0, 1, 2, 3, 0, 0, 0, 0}, context);
    CHECK(decided(la::rank(a, context)) == 2);
    CHECK(equal(decided(la::rref(a, context)), reduced, context));
    const auto basis = decided(la::nullspace(a, context));
    CHECK((basis.shape() == Shape{ShapeKind::Matrix, 4, 2}));
    CHECK(equal(basis, mat(4, 2, {1, 2, -2, -3, 1, 0, 0, 1}, context), context));
    CHECK(zero_matrix(decided(la::multiply(a, basis, context)), context));
    CHECK(decided(la::rank(basis, context)) == 2);
    const auto full = mat(3, 2, {1, 0, 0, 1, 1, 1}, context);
    const auto empty = decided(la::nullspace(full, context));
    CHECK((empty.shape() == Shape{ShapeKind::Matrix, 2, 0}) && empty.child_count() == 0);
    const auto zero = mat(2, 3, {0, 0, 0, 0, 0, 0}, context);
    CHECK(decided(la::rank(zero, context)) == 0);
    CHECK(equal(decided(la::nullspace(zero, context)), mat(3, 3, {1, 0, 0, 0, 1, 0, 0, 0, 1}, context), context));
    return true;
}

bool parameter_ranks() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = number(0, context), one = number(1, context);
    const auto input = value(matrix(2, 2, {one, one, one, x}, context));
    const auto cases = decided(la::rank_cases(input, context));
    CHECK(cases.size() == 2);
    const auto selected = [&](const std::vector<la::RankCase> &branches, std::int64_t a, std::int64_t b,
                              std::size_t expected) {
        const std::vector<Rule> rules{value(rule(x, number(a, context), context)), value(rule(y, number(b, context), context))};
        std::size_t matches = 0;
        for (const auto &branch : branches) {
            bool active = true;
            for (const auto &condition : branch.conditions) {
                const auto specialized = value(semantics::substitute(condition, rules, context));
                const auto verdict = value(semantics::query(specialized, context)).verdict();
                CHECK(verdict != semantics::Verdict::Undetermined);
                if (verdict == semantics::Verdict::Disproven) { active = false; break; }
            }
            if (active) {
                CHECK(branch.rank == expected);
                ++matches;
            }
        }
        CHECK(matches == 1);
        return true;
    };
    CHECK(selected(cases, 1, 0, 1));
    CHECK(selected(cases, -2, 0, 2));
    for (const auto &multiple : {value(multiply(number(2, context), x, context)),
                                 value(power(x, number(2, context), context))}) {
        for (const auto rows : {1U, 2U}) {
            const auto branches = decided(la::rank_cases(value(matrix(rows, 2 / rows, {multiple, x}, context)), context));
            CHECK(branches.size() == 2);
            CHECK(selected(branches, 0, 0, 0) && selected(branches, -1, 0, 1));
        }
    }
    const auto product = decided(la::rank_cases(value(matrix(3, 2, {
        value(multiply(x, y, context)), zero, x, zero, zero, y}, context)), context));
    for (auto a : {0, 2})
        for (auto b : {0, -3})
            CHECK(selected(product, a, b, (a != 0) + (b != 0)));
    const auto rectangular = value(matrix(2, 3, {zero, x, zero, zero, zero, y}, context));
    const auto strata = decided(la::rank_cases(rectangular, context));
    for (auto a : {0, 2})
        for (auto b : {0, -3})
            CHECK(selected(strata, a, b, (a != 0) + (b != 0)));
    const auto assumed = value(Assumptions::create({{x, semantics::Property::Nonzero}}, context));
    Context known({}, {}, assumed);
    const auto fixed = decided(la::rank_cases(value(matrix(1, 1, {x}, known)), known));
    CHECK(fixed.size() == 1 && fixed[0].rank == 1 && fixed[0].conditions.empty());
    const auto pole = value(divide(one, x, context));
    const auto restricted = decided(la::rank_cases(value(matrix(1, 2, {one, pole}, context)), context));
    CHECK(restricted.size() == 1 && !restricted.front().conditions.empty());
    CHECK(selected(restricted, 3, 0, 1));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(la::rank_cases(input, cancelled), ErrorCode::Cancelled));
    return true;
}

bool linear_systems() {
    Context context;
    const auto a = mat(3, 2, {1, 2, 3, 4, 4, 6}, context);
    const auto b = vec({5, 11, 16}, context);
    const auto unique = decided(la::solve(a, b, context));
    CHECK(std::holds_alternative<la::UniqueSolution>(unique));
    const auto &values = std::get<la::UniqueSolution>(unique).values;
    CHECK(equal(values, vec({1, 2}, context), context));
    CHECK(equal(decided(la::multiply(a, column(values, context), context)), column(b, context), context));
    const auto coefficients = mat(2, 4, {0, 2, 4, 6, 1, 2, 3, 4}, context);
    const auto rhs = vec({8, 10}, context);
    const auto solution = decided(la::solve(coefficients, column(rhs, context), context));
    CHECK(std::holds_alternative<la::ParametricSolution>(solution));
    const auto &parametric = std::get<la::ParametricSolution>(solution);
    CHECK(parametric.free_columns == std::vector<std::size_t>({2, 3}));
    CHECK(equal(decided(la::multiply(coefficients, column(parametric.particular, context), context)),
                column(rhs, context), context));
    CHECK(zero_matrix(decided(la::multiply(coefficients, parametric.basis, context)), context));
    CHECK(decided(la::rank(parametric.basis, context)) == 2);
    CHECK(std::holds_alternative<la::InconsistentSolution>(decided(la::solve(a, vec({5, 11, 17}, context), context))));
    const auto x = value(symbol("x", context));
    const auto zero = mat(1, 1, {0}, context);
    CHECK(!value(la::solve(zero, value(vector({x}, context)), context)));
    const auto uncertain = value(matrix(2, 2, {x, number(0, context), number(0, context), number(0, context)}, context));
    CHECK(std::holds_alternative<la::InconsistentSolution>(decided(la::solve(uncertain, vec({0, 1}, context), context))));
    return true;
}

bool symbolic_coefficients() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = number(0, context), one = number(1, context);
    const auto a = value(matrix(2, 2, {x, one, one, y}, context));
    const auto expected = value(subtract(value(multiply(x, y, context)), one, context));
    CHECK(equal(decided(la::determinant(a, context)), expected, context));
    CHECK(!value(la::inverse(value(matrix(1, 1, {x}, context)), context)));
    CHECK(!value(la::rank(value(matrix(1, 1, {x}, context)), context)));
    CHECK(!value(la::rref(value(matrix(1, 1, {x}, context)), context)));
    CHECK(!value(la::nullspace(value(matrix(1, 1, {x}, context)), context)));
    CHECK(!value(la::solve(value(matrix(1, 1, {x}, context)), vec({1}, context), context)));
    CHECK(fails(la::inverse(value(matrix(2, 2, {x, zero, zero, zero}, context)), context), ErrorCode::Domain));
    const auto swappable = value(matrix(2, 2, {x, one, one, zero}, context));
    CHECK(equal(decided(la::multiply(swappable, decided(la::inverse(swappable, context)), context)),
                mat(2, 2, {1, 0, 0, 1}, context), context));
    auto assumptions = value(Assumptions::create({{x, semantics::Property::Nonzero}}, context));
    Context known({}, {}, std::move(assumptions));
    const auto scalar = value(matrix(1, 1, {x}, known));
    CHECK(decided(la::rank(scalar, known)) == 1);
    CHECK(equal(decided(la::multiply(scalar, decided(la::inverse(scalar, known)), known)), mat(1, 1, {1}, known), known));
    const auto conditional = value(divide(one, x, context));
    CHECK(!value(la::determinant(value(matrix(1, 1, {conditional}, context)), context)));
    const auto z = value(symbol("z", context)), w = value(symbol("w", context));
    const auto generic = value(matrix(2, 2, {x, y, z, w}, context));
    const auto determinant = decided(la::determinant(generic, context));
    auto invertible = value(Assumptions::create({{determinant, semantics::Property::Nonzero}}, context));
    Context certified({}, {}, std::move(invertible));
    const auto identity = mat(2, 2, {1, 0, 0, 1}, certified);
    const auto inverse_result = la::inverse(generic, certified);
    CHECK(inverse_result && inverse_result.value());
    const auto inverse = *inverse_result.value();
    const auto left_identity = la::multiply(generic, inverse, certified);
    CHECK(left_identity && left_identity.value());
    CHECK(equal(*left_identity.value(), identity, certified));
    const auto right_identity = la::multiply(inverse, generic, certified);
    CHECK(right_identity && right_identity.value());
    CHECK(equal(*right_identity.value(), identity, certified));
    const auto rhs = mat(2, 1, {2, 3}, certified);
    const auto left_solution = la::solve_left(generic, rhs, certified);
    CHECK(left_solution && left_solution.value());
    CHECK(equal(decided(la::multiply(generic, *left_solution.value(), certified)), rhs, certified));
    const auto row = mat(1, 2, {2, 3}, certified);
    const auto right_solution = la::solve_right(row, generic, certified);
    CHECK(right_solution && right_solution.value());
    CHECK(equal(decided(la::multiply(*right_solution.value(), generic, certified)), row, certified));
    const auto guarded = decided(la::solve_square(generic, std::nullopt, false, context));
    const auto guarded_left = decided(la::solve_square(generic, rhs, false, context));
    const auto guarded_right = decided(la::solve_square(generic, row, true, context));
    for (const auto *result : {&guarded, &guarded_left, &guarded_right}) {
        CHECK(result->kind() == semantics::ResultKind::Conditional);
        CHECK(result->conditions().size() == 1);
        CHECK(semantics::same_structure(result->conditions().front(), {determinant, semantics::Property::Nonzero}));
    }
    CHECK(equal(decided(la::multiply(generic, guarded.expression(), certified)), identity, certified));
    CHECK(equal(decided(la::multiply(generic, guarded_left.expression(), certified)), rhs, certified));
    CHECK(equal(decided(la::multiply(guarded_right.expression(), generic, certified)), row, certified));
    CHECK(fails(la::solve_square(mat(2, 2, {1, 2, 2, 4}, context), rhs, false, context), ErrorCode::Domain));
    return true;
}

Expression evaluate(const Expression &polynomial, const Expression &variable, std::int64_t at, Context &context) {
    const auto replacement = value(rule(variable, number(at, context), context));
    return value(substitute(polynomial, replacement, context));
}
bool characteristic_polynomials() {
    Context context;
    const auto t = value(symbol("t", context));
    const auto a = mat(2, 2, {1, 2, 3, 4}, context);
    const auto p = decided(la::characteristic_polynomial(a, t, context));
    CHECK(equal(evaluate(p, t, 0, context), number(-2, context), context));
    CHECK(equal(evaluate(p, t, 2, context), number(-8, context), context));
    CHECK(equal(evaluate(p, t, 6, context), number(4, context), context));
    // A^2 - 5 A - 2 I = 0 for this matrix.
    const auto square = decided(la::multiply(a, a, context));
    for (std::size_t i = 0; i < 4; ++i) {
        const auto residual = value(subtract(value(subtract(value(square.child(i)),
            value(multiply(number(5, context), value(a.child(i)), context)), context)),
            number(i == 0 || i == 3 ? 2 : 0, context), context));
        CHECK(equal(residual, number(0, context), context));
    }
    const auto cubic = decided(la::characteristic_polynomial(mat(3, 3, {1, 0, 0, 0, 2, 0, 0, 0, 3}, context), t, context));
    for (const auto root : {1, 2, 3}) CHECK(equal(evaluate(cubic, t, root, context), number(0, context), context));
    CHECK(equal(evaluate(cubic, t, 0, context), number(6, context), context));
    CHECK(equal(evaluate(cubic, t, 4, context), number(-6, context), context));
    const auto linear = decided(la::characteristic_polynomial(mat(1, 1, {7}, context), t, context));
    CHECK(equal(evaluate(linear, t, 2, context), number(5, context), context));
    return true;
}

bool transforms_and_approximation() {
    Context context;
    const auto zero = number(0, context);
    CHECK(equal(decided(la::rotation(zero, context)), mat(2, 2, {1, 0, 0, 1}, context), context));
    CHECK(equal(decided(la::reflection(zero, context)), mat(2, 2, {1, 0, 0, -1}, context), context));
    CHECK(equal(decided(la::scaling(number(2, context), number(-3, context), context)), mat(2, 2, {2, 0, 0, -3}, context), context));
    const auto angle = value(symbol("angle", context));
    auto assumptions = value(Assumptions::create({{angle, semantics::Property::Real}}, context));
    Context real({}, {}, std::move(assumptions));
    const auto rotation = decided(la::rotation(angle, real));
    CHECK(equal(value(rotation.child(0)), value(apply(Function::Cos, angle, real)), real));
    CHECK(equal(value(rotation.child(2)), value(apply(Function::Sin, angle, real)), real));
    CHECK(!value(la::rotation(angle, context)));
    const auto decimal = value(approximate(value(exact("1.2345", context)), 3, context));
    const auto a = value(matrix(1, 1, {decimal}, context));
    const auto product = decided(la::multiply(a, mat(1, 1, {2}, context), context));
    CHECK(value(product.child(0)).precision() == 3);
    CHECK(value(numeric_equal(value(product.child(0)), value(exact("2.46", context)), context)));
    const auto high = value(approximate(value(exact("1.0000000000000000000000001", context)), 26, context));
    const auto one = value(approximate(number(1, context), 26, context));
    const auto close = value(matrix(2, 2, {one, one, one, high}, context));
    CHECK(decided(la::rank(close, context)) == 2);
    const auto three = value(approximate(number(3, context), 1, context));
    const auto third = value(approximate(value(exact("0.3", context)), 1, context));
    const auto low_precision = value(matrix(2, 2, {three, number(1, context), number(1, context), third}, context));
    // Rounded elimination would replace 1/3 by 0.3 and incorrectly lose this pivot.
    CHECK(decided(la::rank(low_precision, context)) == 2);
    CHECK(equal(decided(la::determinant(low_precision, context)), value(exact("-0.1", context)), context));
    const auto dependent = value(matrix(2, 2, {decimal, decimal, decimal, decimal}, context));
    CHECK(decided(la::rank(dependent, context)) == 1);
    CHECK(fails(la::inverse(dependent, context), ErrorCode::Domain));
    return true;
}

bool final_rounding() {
    Context context;
    const auto three = value(approximate(number(3, context), 15, context));
    const auto row = value(matrix(1, 2, {three, number(1, context)}, context));
    const auto reduced = decided(la::rref(row, context));
    CHECK(value(reduced.child(0)).precision() == 15 && value(reduced.child(1)).precision() == 15);
    CHECK(value(numeric_equal(value(reduced.child(0)), number(1, context), context)));
    CHECK(value(numeric_equal(value(reduced.child(1)), value(exact("0.333333333333333", context)), context)));
    const auto exact_reduced = decided(la::rref(mat(1, 2, {3, 1}, context), context));
    CHECK(value(exact_reduced.child(0)).precision() == 0 && value(exact_reduced.child(1)).precision() == 0);
    CHECK(equal(value(exact_reduced.child(1)), value(divide(number(1, context), number(3, context), context)), context));
    CHECK(decided(la::rank(row, context)) == 1);
    const auto basis = decided(la::nullspace(row, context));
    CHECK(value(basis.child(0)).precision() == 15 && value(basis.child(1)).precision() == 15);
    // This is a rounded basis, not a certificate for the exact stored-value row.
    const auto residual = decided(la::multiply(row, basis, context));
    CHECK(value(numeric_equal(value(residual.child(0)), value(exact("0.000000000000001", context)), context)));
    const auto scalar = value(matrix(1, 1, {three}, context));
    const auto inverse = decided(la::inverse(scalar, context));
    CHECK(value(inverse.child(0)).precision() == 15);
    CHECK(value(numeric_equal(value(inverse.child(0)), value(reduced.child(1)), context)));
    const auto rhs = value(vector({value(approximate(number(1, context), 20, context))}, context));
    const auto solution = decided(la::solve(scalar, rhs, context));
    CHECK(std::holds_alternative<la::UniqueSolution>(solution));
    const auto result = value(std::get<la::UniqueSolution>(solution).values.child(0));
    CHECK(result.precision() == 20);
    CHECK(value(numeric_equal(result, value(exact("0.33333333333333333333", context)), context)));
    const auto large = value(approximate(number(1000000, context), 3, context));
    const auto cancellation = value(matrix(1, 3, {large, number(1, context), number(-1000000, context)}, context));
    const auto product = decided(la::multiply(cancellation, mat(3, 1, {1, 1, 1}, context), context));
    CHECK(value(product.child(0)).precision() == 3);
    CHECK(value(numeric_equal(value(product.child(0)), number(1, context), context)));
    const auto determinant = decided(la::determinant(value(matrix(2, 2,
        {number(1001, context), number(1000, context), number(1000, context),
         value(approximate(number(999, context), 3, context))}, context)), context));
    CHECK(determinant.precision() == 3);
    CHECK(value(numeric_equal(determinant, number(-1, context), context)));
    const auto rounded_angle = value(approximate(number(0, context), 15, context));
    const auto rotation = decided(la::rotation(rounded_angle, context));
    const auto reflection = decided(la::reflection(rounded_angle, context));
    const auto scales = decided(la::scaling(three, number(2, context), context));
    for (std::size_t i = 0; i < 4; ++i) {
        CHECK(value(rotation.child(i)).precision() == 15);
        CHECK(value(reflection.child(i)).precision() == 15);
        CHECK(value(scales.child(i)).precision() == 15);
    }
    CHECK(equal(rotation, mat(2, 2, {1, 0, 0, 1}, context), context));
    CHECK(equal(reflection, mat(2, 2, {1, 0, 0, -1}, context), context));
    const auto x = value(symbol("x", context));
    const auto symbolic_row = value(matrix(1, 2, {three, x}, context));
    const auto symbolic_reduced = decided(la::rref(symbolic_row, context));
    CHECK(value(symbolic_reduced.child(1)).kind() == ExpressionKind::RoundResult);
    const auto bound = value(substitute(value(symbolic_reduced.child(1)), value(rule(x, number(1, context), context)), context));
    const auto evaluated = value(semantics::simplify(bound, context));
    CHECK(evaluated.kind() == semantics::ResultKind::Value);
    CHECK(evaluated.expression().precision() == 15);
    CHECK(value(numeric_equal(evaluated.expression(), value(exact("0.333333333333333", context)), context)));
    const auto bound_matrix = value(substitute(symbolic_reduced, value(rule(x, number(1, context), context)), context));
    const auto evaluated_matrix = value(semantics::simplify(bound_matrix, context));
    CHECK(value(numeric_equal(value(evaluated_matrix.expression().child(1)),
                              value(exact("0.333333333333333", context)), context)));
    const auto rounded_sum = value(add(value(approximate(number(1, context), 2, context)), x, context));
    const auto deferred_input = value(matrix(1, 1, {rounded_sum}, context));
    CHECK(!value(la::inverse(deferred_input, context)));
    const auto third = value(divide(number(1, context), number(3, context), context));
    const auto supplied = value(substitute(deferred_input, value(rule(x, third, context)), context));
    const auto inverse_stored = decided(la::inverse(supplied, context));
    CHECK(value(numeric_equal(value(inverse_stored.child(0)), value(exact("0.77", context)), context)));
    CHECK(equal(scales, mat(2, 2, {3, 0, 0, 2}, context), context));
    const auto variable = value(symbol("t", context));
    const auto polynomial = decided(la::characteristic_polynomial(scalar, variable, context));
    CHECK(polynomial.kind() == ExpressionKind::Add);
    CHECK(value(polynomial.child(1)).precision() == 15);
    CHECK(equal(evaluate(polynomial, variable, 0, context), number(3, context), context));
    return true;
}

bool stored_value_elimination() {
    Context context;
    const auto rounded = value(approximate(number(999, context), 3, context));
    const auto input = value(matrix(2, 2,
        {number(1001, context), number(1000, context), number(1000, context), rounded}, context));
    // The exact stored determinant is -1; rounding elimination intermediates loses the pivot.
    CHECK(decided(la::rank(input, context)) == 2);
    const auto inverse = decided(la::inverse(input, context));
    const auto reduced = decided(la::rref(input, context));
    CHECK(equal(inverse, mat(2, 2, {-999, 1000, 1000, -1000}, context), context));
    CHECK(equal(reduced, mat(2, 2, {1, 0, 0, 1}, context), context));
    for (std::size_t i = 0; i < 4; ++i) {
        CHECK(value(inverse.child(i)).precision() == 3);
        CHECK(value(reduced.child(i)).precision() == 3);
    }
    const auto empty = decided(la::nullspace(input, context));
    CHECK((empty.shape() == Shape{ShapeKind::Matrix, 2, 0}));
    const auto rhs = mat(2, 1, {0, 1}, context);
    const auto left = decided(la::solve_left(input, rhs, context));
    const auto right = decided(la::solve_right(mat(1, 2, {0, 1}, context), input, context));
    CHECK(equal(left, mat(2, 1, {1000, -1000}, context), context));
    CHECK(equal(right, mat(1, 2, {1000, -1000}, context), context));
    for (std::size_t i = 0; i < 2; ++i) {
        CHECK(value(left.child(i)).precision() == 3);
        CHECK(value(right.child(i)).precision() == 3);
    }
    const auto exact_input = mat(2, 2, {1001, 1000, 1000, 999}, context);
    const auto exact_inverse = decided(la::inverse(exact_input, context));
    CHECK(equal(exact_inverse, mat(2, 2, {-999, 1000, 1000, -1001}, context), context));
    for (std::size_t i = 0; i < 4; ++i) CHECK(value(exact_inverse.child(i)).precision() == 0);

    const auto neighbor = value(approximate(value(exact("1.00000000000001", context)), 15, context));
    const auto close = value(matrix(2, 2,
        {number(1, context), number(1, context), number(1, context), neighbor}, context));
    CHECK(decided(la::rank(close, context)) == 2);
    CHECK((decided(la::nullspace(close, context)).shape() == Shape{ShapeKind::Matrix, 2, 0}));
    CHECK(equal(decided(la::rref(close, context)), mat(2, 2, {1, 0, 0, 1}, context), context));
    const auto consistent = decided(la::solve(close, vec({1, 1}, context), context));
    CHECK(std::holds_alternative<la::UniqueSolution>(consistent));
    CHECK(equal(std::get<la::UniqueSolution>(consistent).values, vec({1, 0}, context), context));

    Budget budget;
    budget.max_steps = 3;
    Context inverse_budget(budget), rref_budget(budget), rank_budget(budget),
        left_budget(budget), right_budget(budget), nullspace_budget(budget);
    CHECK(fails(la::inverse(input, inverse_budget), ErrorCode::ResourceLimit));
    CHECK(fails(la::rref(input, rref_budget), ErrorCode::ResourceLimit));
    CHECK(fails(la::rank(input, rank_budget), ErrorCode::ResourceLimit));
    CHECK(fails(la::solve_left(input, rhs, left_budget), ErrorCode::ResourceLimit));
    CHECK(fails(la::solve_right(mat(1, 2, {0, 1}, context), input, right_budget), ErrorCode::ResourceLimit));
    CHECK(fails(la::nullspace(input, nullspace_budget), ErrorCode::ResourceLimit));
    return true;
}

bool residual_certificates() {
    using semantics::Verdict;
    Context context;
    const auto zero = mat(1, 1, {0}, context), one = mat(1, 1, {1}, context);
    const auto row = value(matrix(1, 2, {value(approximate(number(3, context), 15, context)),
                                       number(1, context)}, context));
    const auto rounded_basis = decided(la::nullspace(row, context));
    const auto basis_check = decided(la::check_product(row, rounded_basis, zero, context));
    CHECK(basis_check.zero_residual.verdict() == Verdict::Disproven);
    CHECK(basis_check.exact_residual.precision() == 0);
    CHECK(equal(value(basis_check.exact_residual.child(0)), value(exact("1e-15", context)), context));
    const auto exact_basis = decided(la::nullspace(mat(1, 2, {3, 1}, context), context));
    CHECK(decided(la::check_product(row, exact_basis, zero, context)).zero_residual.verdict() == Verdict::Proven);
    const auto coefficient = value(matrix(1, 1, {value(row.child(0))}, context));
    const auto inverse = decided(la::inverse(coefficient, context));
    const auto inverse_check = decided(la::check_product(coefficient, inverse, one, context));
    CHECK(inverse_check.zero_residual.verdict() == Verdict::Disproven);
    CHECK(equal(value(inverse_check.exact_residual.child(0)), value(exact("-1e-15", context)), context));
    const auto a = mat(2, 2, {2, 1, 1, 1}, context), b = mat(2, 2, {1, 2, 3, 4}, context);
    CHECK(decided(la::check_product(a, decided(la::solve_left(a, b, context)), b, context)).
          zero_residual.verdict() == Verdict::Proven);
    CHECK(decided(la::check_product(decided(la::solve_right(b, a, context)), a, b, context)).
          zero_residual.verdict() == Verdict::Proven);
    const auto x = value(symbol("x", context));
    const auto symbolic = value(matrix(1, 1, {x}, context));
    CHECK(decided(la::check_product(one, symbolic, zero, context)).zero_residual.verdict() == Verdict::Undetermined);
    CHECK(decided(la::check_product(one, symbolic, symbolic, context)).zero_residual.verdict() == Verdict::Proven);
    const auto assumptions = value(Assumptions::create({{x, semantics::Property::Nonzero}}, context));
    Context nonzero({}, {}, assumptions);
    CHECK(decided(la::check_product(one, symbolic, zero, nonzero)).zero_residual.verdict() == Verdict::Disproven);
    const auto reciprocal = value(matrix(1, 1, {value(divide(number(1, context), x, context))}, context));
    CHECK(!value(la::check_product(one, reciprocal, zero, context)));
    const auto empty = value(matrix(2, 0, {}, context));
    CHECK(decided(la::check_product(a, empty, empty, context)).zero_residual.verdict() == Verdict::Proven);
    CHECK(fails(la::check_product(a, one, b, context), ErrorCode::InvalidArgument));
    const auto infinite = value(matrix(1, 1, {value(infinity(InfinitySign::Positive, context))}, context));
    CHECK(fails(la::check_product(infinite, one, one, context), ErrorCode::Domain));
    Context exhausted(test::step_budget(0));
    CHECK(fails(la::check_product(a, a, b, exhausted), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(la::check_product(a, a, b, cancelled), ErrorCode::Cancelled));
    bool wrong_thread = false;
    std::thread other([&] { wrong_thread = fails(la::check_product(a, a, b, context), ErrorCode::WrongThread); });
    other.join();
    CHECK(wrong_thread);
    return true;
}

bool multiple_right_hand_sides() {
    Context context;
    const auto a = mat(2, 2, {2, 1, 1, 1}, context);
    const auto b = mat(2, 2, {1, 2, 3, 4}, context);
    const auto left = decided(la::solve_left(a, b, context));
    const auto right = decided(la::solve_right(b, a, context));
    CHECK(equal(left, mat(2, 2, {-2, -2, 5, 6}, context), context));
    CHECK(equal(right, mat(2, 2, {-1, 3, -1, 5}, context), context));
    CHECK(equal(decided(la::multiply(a, left, context)), b, context));
    CHECK(equal(decided(la::multiply(right, a, context)), b, context));
    const auto rectangular = mat(2, 3, {1, 2, 3, 4, 5, 6}, context);
    CHECK(equal(decided(la::multiply(a, decided(la::solve_left(a, rectangular, context)), context)), rectangular, context));
    const auto wide = mat(3, 2, {1, 2, 3, 4, 5, 6}, context);
    CHECK(equal(decided(la::multiply(decided(la::solve_right(wide, a, context)), a, context)), wide, context));
    const auto coefficient = value(matrix(1, 1, {value(approximate(number(3, context), 15, context))}, context));
    const auto precise = value(approximate(number(1, context), 20, context));
    const auto rhs = value(matrix(1, 2, {precise, number(2, context)}, context));
    const auto rounded_left = decided(la::solve_left(coefficient, rhs, context));
    const auto rounded_right = decided(la::solve_right(value(matrix(2, 1, {precise, number(2, context)}, context)), coefficient, context));
    for (std::size_t i = 0; i < 2; ++i) {
        CHECK(value(rounded_left.child(i)).precision() == 20);
        CHECK(value(rounded_right.child(i)).precision() == 20);
        CHECK(value(numeric_equal(value(rounded_left.child(i)), value(rounded_right.child(i)), context)));
    }
    CHECK(value(numeric_equal(value(rounded_left.child(0)), value(exact("0.33333333333333333333", context)), context)));
    CHECK(value(numeric_equal(value(rounded_left.child(1)), value(exact("0.66666666666666666667", context)), context)));
    const auto singular = mat(2, 2, {1, 2, 2, 4}, context);
    CHECK(fails(la::solve_left(singular, b, context), ErrorCode::Domain));
    CHECK(fails(la::solve_right(b, singular, context), ErrorCode::Domain));
    CHECK(fails(la::solve_left(a, wide, context), ErrorCode::InvalidArgument));
    CHECK(fails(la::solve_right(rectangular, a, context), ErrorCode::InvalidArgument));
    CHECK(fails(la::solve_left(rectangular, b, context), ErrorCode::InvalidArgument));
    const auto x = value(symbol("x", context));
    const auto unknown = value(matrix(1, 1, {x}, context));
    CHECK(!value(la::solve_left(unknown, mat(1, 1, {1}, context), context)));
    CHECK(!value(la::solve_right(mat(1, 1, {1}, context), unknown, context)));
    CHECK(equal(decided(la::solve_left(mat(0, 0, {}, context), mat(0, 3, {}, context), context)), mat(0, 3, {}, context), context));
    CHECK(equal(decided(la::solve_right(mat(3, 0, {}, context), mat(0, 0, {}, context), context)), mat(3, 0, {}, context), context));
    return true;
}

bool directed_transforms() {
    for (const auto rounding : {Rounding::Floor, Rounding::Ceiling}) {
        NumericalPolicy policy;
        policy.rounding = rounding;
        Context context({}, policy);
        const auto angle = value(approximate(number(1, context), 3, context));
        const auto rotation = decided(la::rotation(angle, context));
        const auto reflection = decided(la::reflection(angle, context));
        const bool floor = rounding == Rounding::Floor;
        CHECK(value(numeric_equal(value(rotation.child(0)), value(exact(floor ? "0.540" : "0.541", context)), context)));
        CHECK(value(numeric_equal(value(rotation.child(1)), value(exact(floor ? "-0.842" : "-0.841", context)), context)));
        CHECK(value(numeric_equal(value(rotation.child(2)), value(exact(floor ? "0.841" : "0.842", context)), context)));
        CHECK(value(numeric_equal(value(reflection.child(3)), value(exact(floor ? "0.416" : "0.417", context)), context)));
        for (std::size_t i = 0; i < 4; ++i) {
            CHECK(value(rotation.child(i)).precision() == 3);
            CHECK(value(reflection.child(i)).precision() == 3);
        }
    }
    return true;
}

bool empty_shapes() {
    Context context;
    const auto empty = mat(0, 0, {}, context);
    CHECK(equal(decided(la::determinant(empty, context)), number(1, context), context));
    CHECK(equal(decided(la::inverse(empty, context)), empty, context));
    CHECK(decided(la::rank(empty, context)) == 0);
    CHECK(equal(decided(la::rref(empty, context)), empty, context));
    const auto product = decided(la::multiply(mat(2, 0, {}, context), mat(0, 3, {}, context), context));
    CHECK(equal(product, mat(2, 3, {0, 0, 0, 0, 0, 0}, context), context));
    const auto zero_rows = decided(la::multiply(mat(0, 2, {}, context), mat(2, 3, {1, 2, 3, 4, 5, 6}, context), context));
    CHECK((zero_rows.shape() == Shape{ShapeKind::Matrix, 0, 3}));
    const auto free = decided(la::solve(mat(0, 2, {}, context), vec({}, context), context));
    CHECK(std::holds_alternative<la::ParametricSolution>(free));
    CHECK(equal(std::get<la::ParametricSolution>(free).basis, mat(2, 2, {1, 0, 0, 1}, context), context));
    const auto unique = decided(la::solve(mat(2, 0, {}, context), vec({0, 0}, context), context));
    CHECK(std::holds_alternative<la::UniqueSolution>(unique));
    CHECK(std::get<la::UniqueSolution>(unique).values.child_count() == 0);
    CHECK(std::holds_alternative<la::InconsistentSolution>(decided(la::solve(mat(2, 0, {}, context), vec({0, 1}, context), context))));
    return true;
}

bool failures_and_ownership() {
    Context context;
    const auto a = mat(2, 2, {1, 2, 3, 4}, context);
    CHECK(fails(la::multiply(a, mat(3, 1, {1, 2, 3}, context), context), ErrorCode::InvalidArgument));
    CHECK(fails(la::determinant(mat(2, 1, {1, 2}, context), context), ErrorCode::InvalidArgument));
    CHECK(fails(la::rank(number(1, context), context), ErrorCode::InvalidArgument));
    CHECK(fails(la::solve(a, vec({1}, context), context), ErrorCode::InvalidArgument));
    CHECK(fails(la::characteristic_polynomial(a, number(1, context), context), ErrorCode::InvalidArgument));
    const auto inf = value(infinity(InfinitySign::Positive, context));
    CHECK(fails(la::determinant(value(matrix(1, 1, {inf}, context)), context), ErrorCode::Domain));
    CHECK(fails(la::rotation(inf, context), ErrorCode::Domain));
    CHECK(fails(la::scaling(value(complex(number(1, context), number(1, context), context)), number(1, context), context), ErrorCode::Domain));
    auto moved = a;
    const auto retained = std::move(moved);
    CHECK(fails(la::rref(moved, context), ErrorCode::InvalidArgument));
    CHECK(fails(la::solve(a, moved, context), ErrorCode::InvalidArgument));
    CHECK(equal(retained, a, context));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(la::inverse(a, cancelled), ErrorCode::Cancelled));
    Budget budget;
    budget.max_steps = 3;
    Context tiny(budget);
    CHECK(fails(la::rank(a, tiny), ErrorCode::ResourceLimit));
    budget = Budget{};
    budget.max_expansion_terms = 3;
    Context terms(budget);
    CHECK(fails(la::multiply(a, a, terms), ErrorCode::ResourceLimit));
    const auto large = value(exact("1180591620717411303424", context));
    const auto zero = number(0, context);
    const auto exact_work = value(matrix(3, 3, {large, zero, zero, zero, large, zero, zero, zero, large}, context));
    budget = Budget{};
    budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(fails(la::determinant(exact_work, bits), ErrorCode::ResourceLimit));
    bool wrong_thread = false;
    std::thread other([&] { wrong_thread = fails(la::determinant(a, context), ErrorCode::WrongThread); });
    other.join();
    CHECK(wrong_thread);
    const auto survivor = [] {
        Context temporary;
        return decided(la::inverse(mat(2, 2, {1, 2, 3, 4}, temporary), temporary));
    }();
    CHECK(equal(decided(la::multiply(a, survivor, context)), mat(2, 2, {1, 0, 0, 1}, context), context));
    const auto huge = value(matrix(0, std::numeric_limits<std::size_t>::max(), {}, context));
    CHECK(fails(la::nullspace(huge, context), ErrorCode::ResourceLimit));
    return true;
}
} // namespace

int properties_test_linear_algebra(int, char **) {
    return products_and_determinants() && elimination_and_nullspaces() && parameter_ranks() && linear_systems() &&
        symbolic_coefficients() && characteristic_polynomials() && transforms_and_approximation() &&
        final_rounding() && stored_value_elimination() && residual_certificates() && multiple_right_hand_sides() && directed_transforms() &&
        empty_shapes() && failures_and_ownership() ? 0 : 1;
}
