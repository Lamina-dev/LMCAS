#include <lmcas/ideals.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <cstdio>
#include <map>
#include <numeric>
#include <string>
#include <thread>
#include <type_traits>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/expression.hpp"

namespace {
using namespace lmcas;
using namespace lmcas::algebra;
using semantics::Verdict;

static_assert(!std::is_default_constructible_v<GroebnerBasis>);
static_assert(!std::is_aggregate_v<GroebnerBasis>);
using test::expr;
using test::take;

static bool equal(Expression a, Expression b, Context &context) {
    auto difference = take(subtract(std::move(a), std::move(b), context));
    auto expanded = take(expand(difference, context));
    auto simplified = take(semantics::formal_simplify(expanded.expression(), context));
    return take(semantics::query(simplified.expression(), semantics::Property::Nonzero, context)).verdict() == Verdict::Disproven;
}
static bool remainder_zero(Expression value, const GroebnerBasis &basis, Context &context) {
    auto result = take(normal_form(std::move(value), basis, context));
    return result && result->number_properties() && result->number_properties()->zero;
}
static bool dimension_is(const GroebnerBasis &basis, const char *expected, Context &context) {
    auto dimension = take(quotient_dimension(basis, context));
    const auto *finite = std::get_if<FiniteQuotientDimension>(&dimension);
    return finite && take(numeric_equal(finite->value, take(exact(expected, context)), context));
}

// Extract coefficients through the univariate polynomial interface, independently
// of the ideal implementation's sparse parser and leading-term representation.
using Powers = std::vector<std::size_t>;
struct Greater {
    MonomialOrder order;
    bool operator()(const Powers &a, const Powers &b) const {
        if (order != MonomialOrder::Lex) {
            const auto da = std::accumulate(a.begin(), a.end(), std::size_t{0});
            const auto db = std::accumulate(b.begin(), b.end(), std::size_t{0});
            if (da != db) return da > db;
        }
        if (order == MonomialOrder::GradedReverseLex)
            return std::lexicographical_compare(a.rbegin(), a.rend(), b.rbegin(), b.rend());
        return a > b;
    }
};
using TestPolynomial = std::map<Powers, Expression, Greater>;
using TestBasis = std::vector<TestPolynomial>;

static void terms(Expression value, const std::vector<Expression> &variables,
                  Powers &powers, std::size_t index, TestPolynomial &result, Context &context) {
    if (index == variables.size()) {
        const auto number = value.number_properties();
        if (!number || !number->finite || value.precision() != 0)
            throw Failure{ErrorCode::InternalInvariant, "expected an exact rational coefficient"};
        if (!number->zero) result.emplace(powers, std::move(value));
        return;
    }
    const auto domain = index + 1 == variables.size() ? CoefficientDomain::Rational : CoefficientDomain::Symbolic;
    auto projection = take(coefficients(value, variables[index], domain, context));
    if (!projection || !projection->conditions.empty())
        throw Failure{ErrorCode::InternalInvariant, "test polynomial projection failed"};
    for (std::size_t i = 0; i < projection->coefficients.size(); ++i) {
        powers[index] = i;
        terms(projection->coefficients[i], variables, powers, index + 1, result, context);
    }
}

static bool divides(const Powers &a, const Powers &b) {
    for (std::size_t i = 0; i < a.size(); ++i)
        if (a[i] > b[i]) return false;
    return true;
}
static void subtract_multiple(TestPolynomial &value, const TestPolynomial &divisor,
                              const Powers &shift, const Expression &scale, Context &context) {
    for (const auto &[powers, coefficient] : divisor) {
        auto key = powers;
        for (std::size_t i = 0; i < key.size(); ++i) key[i] += shift[i];
        auto product = take(multiply(scale, coefficient, context));
        auto pos = value.find(key);
        if (pos == value.end()) {
            value.emplace(std::move(key), take(negate(std::move(product), context)));
        } else {
            pos->second = take(subtract(pos->second, std::move(product), context));
            if (pos->second.number_properties()->zero) value.erase(pos);
        }
    }
}
static bool reduces_to_zero(TestPolynomial value, const TestBasis &basis, Context &context) {
    while (!value.empty()) {
        const auto &term = *value.begin();
        const auto divisor = std::find_if(basis.begin(), basis.end(), [&](const auto &p) {
            return !p.empty() && divides(p.begin()->first, term.first);
        });
        // An irreducible leading term survives in the remainder.
        if (divisor == basis.end()) return false;
        const auto &[lead, lc] = *divisor->begin();
        auto shift = term.first;
        for (std::size_t i = 0; i < shift.size(); ++i) shift[i] -= lead[i];
        subtract_multiple(value, *divisor, shift, take(divide(term.second, lc, context)), context);
    }
    return true;
}
static bool all_pairs_zero(const TestBasis &basis, Context &context) {
    for (std::size_t i = 0; i < basis.size(); ++i) {
        const auto &[a, ca] = *basis[i].begin();
        for (std::size_t j = i + 1; j < basis.size(); ++j) {
            const auto &[b, cb] = *basis[j].begin();
            Powers left(a.size()), right(a.size());
            for (std::size_t k = 0; k < a.size(); ++k) {
                const auto common = std::max(a[k], b[k]);
                left[k] = common - a[k]; right[k] = common - b[k];
            }
            TestPolynomial pair(basis[i].key_comp());
            subtract_multiple(pair, basis[i], left, cb, context);
            subtract_multiple(pair, basis[j], right, take(negate(ca, context)), context);
            if (!reduces_to_zero(std::move(pair), basis, context)) return false;
        }
    }
    return true;
}

enum class Defect { None, ZeroElement, NonzeroPair, MissingGenerator, OutsideIdeal };

struct TestIdeal {
    std::vector<Expression> variables;
    Context &context;
    MonomialOrder certificate_order;
    std::size_t generator_count;
    TestBasis divisors;

    TestIdeal(const std::vector<Expression> &generators, std::vector<Expression> vars,
              Context &ctx, MonomialOrder order = MonomialOrder::Lex)
        : variables(std::move(vars)), context(ctx), certificate_order(order), generator_count(generators.size()) {
        for (const auto &g : generators) divisors.push_back(project(g, order));
    }
    TestPolynomial project(Expression value, MonomialOrder order) const {
        TestPolynomial result(Greater{order});
        Powers powers(variables.size());
        terms(std::move(value), variables, powers, 0, result, context);
        return result;
    }
    // Additional divisors are explicit combinations of the input, never
    // obtained from the candidate. Each successful division then gives a
    // representation in the original generators, even for a non-reduced basis.
    void combination(std::initializer_list<const char *> factors) {
        if (factors.size() != generator_count)
            throw Failure{ErrorCode::InternalInvariant, "wrong number of certificate multipliers"};
        TestPolynomial result(Greater{certificate_order});
        std::size_t i = 0;
        for (const auto factor : factors) {
            for (const auto &[powers, coefficient] : project(expr(factor, context), certificate_order))
                subtract_multiple(result, divisors[i], powers, take(negate(coefficient, context)), context);
            ++i;
        }
        divisors.push_back(std::move(result));
    }
    Defect inspect(const TestBasis &basis, MonomialOrder order) const {
        for (const auto &p : basis) if (p.empty()) return Defect::ZeroElement;
        if (!all_pairs_zero(basis, context)) return Defect::NonzeroPair;
        for (std::size_t i = 0; i < generator_count; ++i) {
            const auto &g = divisors[i];
            if (!reduces_to_zero(TestPolynomial(g.begin(), g.end(), Greater{order}), basis, context))
                return Defect::MissingGenerator;
        }
        for (const auto &p : basis) {
            if (!reduces_to_zero(TestPolynomial(p.begin(), p.end(), Greater{certificate_order}), divisors, context))
                return Defect::OutsideIdeal;
        }
        return Defect::None;
    }
    int check(const GroebnerBasis &basis, MonomialOrder order,
              std::initializer_list<const char *> reduced = {}) const {
        CHECK(basis.order() == order);
        CHECK(variables.size() == basis.variables().size());
        for (std::size_t i = 0; i < variables.size(); ++i) CHECK(same_structure(variables[i], basis.variables()[i]));
        TestBasis candidate;
        candidate.reserve(basis.polynomials().size());
        for (const auto &p : basis.polynomials()) candidate.push_back(project(p, order));
        const auto defect = inspect(candidate, order);
        CHECK(defect != Defect::ZeroElement);
        CHECK(defect != Defect::NonzeroPair);
        CHECK(defect != Defect::MissingGenerator);
        CHECK(defect != Defect::OutsideIdeal);
        if (!reduced.size()) return 0;
        CHECK(candidate.size() == reduced.size());
        const auto one = take(integer(1, context));
        for (const auto &p : candidate) {
            CHECK(take(numeric_equal(p.begin()->second, one, context)));
            for (const auto &q : candidate) {
                if (&p == &q) continue;
                for (const auto &term : p) CHECK(!divides(q.begin()->first, term.first));
            }
        }
        for (const auto source : reduced) {
            const auto expected = project(expr(source, context), order);
            CHECK(std::any_of(candidate.begin(), candidate.end(), [&](const auto &p) {
                return std::equal(p.begin(), p.end(), expected.begin(), expected.end(), [&](const auto &a, const auto &b) {
                    return a.first == b.first && take(numeric_equal(a.second, b.second, context));
                });
            }));
        }
        return 0;
    }
};

static bool membership_is(Expression value, const GroebnerBasis &basis, Verdict expected, Context &context) {
    const TestIdeal reference(basis.polynomials(), basis.variables(), context, basis.order());
    const bool zero = reduces_to_zero(reference.project(value, basis.order()), reference.divisors, context);
    if (zero != (expected == Verdict::Proven)) return false;
    const auto proof = take(ideal_membership(std::move(value), basis, context));
    return proof && proof->verdict() == expected && proof->conditions().empty();
}

static int check_normal_forms(const GroebnerBasis &a, const GroebnerBasis &b, Context &context) {
    for (const auto &polynomial : a.polynomials()) CHECK(remainder_zero(polynomial, b, context));
    for (const auto &polynomial : b.polynomials()) CHECK(remainder_zero(polynomial, a, context));
    return 0;
}

static int monomials() {
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context)), z = take(symbol("z", context));
    const auto one = take(integer(1, context));
    const std::vector<Expression> variables{x, y, z};
    CHECK(*take(monomial_compare(x, expr("y^2", context), variables, MonomialOrder::Lex, context)) == 1);
    CHECK(*take(monomial_compare(x, expr("y^2", context), variables, MonomialOrder::GradedLex, context)) == -1);
    CHECK(*take(monomial_compare(expr("x*z", context), expr("y^2", context), variables, MonomialOrder::GradedLex, context)) == 1);
    CHECK(*take(monomial_compare(expr("x*z", context), expr("y^2", context), variables, MonomialOrder::GradedReverseLex, context)) == -1);
    CHECK(*take(monomial_compare(expr("y^2", context), expr("x*z", context), variables, MonomialOrder::GradedReverseLex, context)) == 1);
    for (auto order : {MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex}) {
        CHECK(*take(monomial_compare(x, y, {y, x}, order, context)) == -1);
        CHECK(*take(monomial_compare(one, one, {}, order, context)) == 0);
    }
    CHECK(take(numeric_equal(*take(monomial_degree(expr("x^3*y^4*z^2", context), variables, context)), take(integer(9, context)), context)));
    CHECK(take(numeric_equal(*take(monomial_degree(one, {}, context)), take(integer(0, context)), context)));
    CHECK(equal(*take(monomial_lcm(expr("x^3*y", context), expr("x*y^4", context), variables, context)), expr("x^3*y^4", context), context));
    CHECK(*take(monomial_divides(expr("x^3*y", context), expr("x^3*y^4", context), variables, context)));
    CHECK(!*take(monomial_divides(expr("x^3*y", context), expr("x^2*y^4", context), variables, context)));
    CHECK(*take(monomial_divides(one, one, {}, context)));
    const auto product = expr("(x^2*y^65535*z)*(x*y*z^3)", context);
    const auto promoted = expr("x^3*y^65536*z^4", context);
    for (auto order : {MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex})
        CHECK(*take(monomial_compare(product, promoted, variables, order, context)) == 0);
    Budget narrow;
    narrow.max_integer_bits = 16;
    Context limited_product(narrow);
    auto too_large = monomial_degree(product, variables, limited_product);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    auto many = variables;
    for (int i = 0; i < 20; ++i) many.push_back(take(symbol("v" + std::to_string(i), context)));
    CHECK(*take(monomial_compare(expr("x*v19^2", context), expr("x*v18^2", context), many,
                                 MonomialOrder::GradedReverseLex, context)) == -1);
    const auto huge = expr("x^18446744073709551616*y^3", context);
    CHECK(take(numeric_equal(*take(monomial_degree(huge, {x, y}, context)), take(exact("18446744073709551619", context)), context)));
    CHECK(*take(monomial_divides(expr("x^18446744073709551615", context), huge, {x, y}, context)));
    const auto overflow = expr("x^9223372036854775807*y^9223372036854775807*z^2", context);
    const auto smaller = expr("x^18446744073709551615", context);
    CHECK(*take(monomial_compare(overflow, smaller, variables, MonomialOrder::Lex, context)) == -1);
    const auto a = expr("x^9*y^8*z^5", context), b = expr("x^8*y^6*z^8", context);
    Budget budget;
    budget.max_integer_bits = 4;
    Context lex(budget);
    CHECK(*take(monomial_compare(a, b, variables, MonomialOrder::Lex, lex)) == 1);
    for (auto order : {MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex}) {
        CHECK(*take(monomial_compare(overflow, smaller, variables, order, context)) == 1);
        CHECK(*take(monomial_compare(huge, expr("x^4", context), {y, x}, order, context)) == 1);
        Context measured;
        CHECK(*take(monomial_compare(a, b, variables, order, measured)) == 1);
        Context short_budget(test::step_budget(measured.steps_used() - 1));
        auto exhausted = monomial_compare(a, b, variables, order, short_budget);
        CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
        Context limited(budget);
        auto too_wide = monomial_compare(a, b, variables, order, limited);
        CHECK(!too_wide && too_wide.error().code == ErrorCode::ResourceLimit);
        CHECK(*take(monomial_compare(a, expr("x^9*y^7*z^6", context), variables, order, limited)) == 1);
    }
    for (const auto source : {"0", "2*x", "x+y", "x^0", "x^-1", "x^(1/2)", "x^approximate(2,15)", "approximate(1,15)*x", "sin(x)"})
        CHECK(!take(monomial_degree(expr(source, context), variables, context)));
    return 0;
}

static int bases(GroebnerAlgorithm algorithm) {
    for (auto order : {MonomialOrder::Lex, MonomialOrder::GradedReverseLex, MonomialOrder::GradedLex}) {
        Context context;
        const auto x = take(symbol("x", context)), y = take(symbol("y", context));
        const std::vector<Expression> generators{expr("x*y-1", context), expr("y^2-x", context)};
        TestIdeal ideal(generators, {x, y}, context);
        ideal.combination({"1", "y"}); // y^3-1
        auto basis = take(groebner_basis(generators, {x, y}, order, context, algorithm));
        CHECK(basis && ideal.check(*basis, order) == 0);
        for (const auto &generator : generators) CHECK(remainder_zero(generator, *basis, context));
        CHECK(membership_is(expr("y^3-1", context), *basis, Verdict::Proven, context));
        CHECK(membership_is(expr("y+1", context), *basis, Verdict::Disproven, context));
        auto reduced = take(reduce_basis(*basis, context));
        if (order == MonomialOrder::Lex)
            CHECK(ideal.check(reduced, order, {"x-y^2", "y^3-1"}) == 0);
        else
            CHECK(ideal.check(reduced, order, {"x^2-y", "x*y-1", "y^2-x"}) == 0);
        CHECK(check_normal_forms(*basis, reduced, context) == 0);
        auto again = take(reduce_basis(reduced, context));
        CHECK(again.polynomials().size() == reduced.polynomials().size());
        for (std::size_t i = 0; i < again.polynomials().size(); ++i)
            CHECK(equal(again.polynomials()[i], reduced.polynomials()[i], context));
        const std::vector<Expression> equations{expr("x^2+y^2-1", context), expr("x-y", context)};
        TestIdeal intersection(equations, {x, y}, context);
        intersection.combination({"1", "-x-y"}); // 2*y^2-1
        auto circle = take(groebner_basis(equations, {x, y}, order, context, algorithm));
        CHECK(circle && intersection.check(*circle, order) == 0);
        reduced = take(reduce_basis(*circle, context));
        CHECK(intersection.check(reduced, order, {"x-y", "y^2-1/2"}) == 0);
        CHECK(membership_is(expr("2*y^2-1", context), reduced, Verdict::Proven, context));
        auto eliminated = take(eliminate(*circle, 1, context));
        TestIdeal projection({expr("2*y^2-1", context)}, {y}, context);
        CHECK(projection.check(eliminated, MonomialOrder::Lex) == 0);
        CHECK(projection.check(take(reduce_basis(eliminated, context)), MonomialOrder::Lex, {"y^2-1/2"}) == 0);
        CHECK(membership_is(expr("2*y^2-1", context), eliminated, Verdict::Proven, context));
        CHECK(membership_is(y, eliminated, Verdict::Disproven, context));
        CHECK(dimension_is(eliminated, "2", context));
        auto all = take(eliminate(*circle, 2, context));
        CHECK(all.variables().empty() && all.polynomials().empty());
        auto none = take(eliminate(*circle, 0, context));
        CHECK(intersection.check(none, MonomialOrder::Lex) == 0);
        CHECK(check_normal_forms(*circle, none, context) == 0);
    }
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const std::vector<Expression> rational{expr("123456789012345678901234567890*x/7+y/100000000000000000003", context), y};
    const TestIdeal origin(rational, {x, y}, context);
    auto rational_basis = take(groebner_basis(rational, {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(rational_basis && origin.check(*rational_basis, MonomialOrder::Lex) == 0);
    CHECK(membership_is(x, *rational_basis, Verdict::Proven, context));
    CHECK(membership_is(y, *rational_basis, Verdict::Proven, context));
    const std::vector<Expression> homogeneous{expr("x+y", context), expr("x-y", context)};
    TestIdeal system(homogeneous, {x, y}, context);
    system.combination({"1", "-1"});
    auto linear = take(groebner_basis(homogeneous, {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(linear && system.check(*linear, MonomialOrder::Lex) == 0);
    CHECK(membership_is(expr("x+1", context), *linear, Verdict::Disproven, context));
    const std::vector<Expression> generators{expr("x+y-1", context), expr("x-y", context)};
    TestIdeal ideal(generators, {x, y}, context);
    ideal.combination({"1", "-1"});
    const auto affine = take(groebner_basis(generators, {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(affine && ideal.check(*affine, MonomialOrder::Lex) == 0);
    for (const auto &generator : generators) CHECK(remainder_zero(generator, *affine, context));
    const auto point = take(groebner_basis({expr("x-1/2", context), expr("y-1/2", context)},
        {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(point && ideal.check(*point, MonomialOrder::Lex) == 0);
    CHECK(check_normal_forms(*affine, *point, context) == 0);
    const auto reduced = take(reduce_basis(*affine, context));
    CHECK(ideal.check(reduced, MonomialOrder::Lex, {"x-1/2", "y-1/2"}) == 0);
    CHECK(check_normal_forms(*affine, reduced, context) == 0);
    return 0;
}

static int dimensions_and_conversion(GroebnerAlgorithm algorithm) {
    for (auto source : {MonomialOrder::Lex, MonomialOrder::GradedReverseLex, MonomialOrder::GradedLex}) {
        for (auto target : {MonomialOrder::Lex, MonomialOrder::GradedReverseLex, MonomialOrder::GradedLex}) {
            Context context;
            const auto x = take(symbol("x", context)), y = take(symbol("y", context));
            const std::vector<Expression> equations{expr("x^2-1", context), expr("y-x", context)};
            TestIdeal ideal(equations, {x, y}, context);
            ideal.combination({"1", "x+y"});
            auto basis = take(groebner_basis(equations, {x, y}, source, context, algorithm));
            CHECK(basis && ideal.check(*basis, source) == 0 && dimension_is(*basis, "2", context));
            auto converted = take(fglm_convert(*basis, target, context));
            CHECK(ideal.check(converted, target, {"x-y", "y^2-1"}) == 0 && dimension_is(converted, "2", context));
            CHECK(check_normal_forms(*basis, converted, context) == 0);
            auto back = take(fglm_convert(converted, source, context));
            CHECK(ideal.check(back, source, {"x-y", "y^2-1"}) == 0);
            CHECK(check_normal_forms(*basis, back, context) == 0);
        }
    }
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const std::vector<Expression> equations{expr("x^2-y", context), expr("y^2-1", context)};
    const TestIdeal ideal(equations, {x, y}, context);
    auto source = take(groebner_basis(equations, {x, y}, MonomialOrder::GradedReverseLex, context, algorithm));
    CHECK(source && ideal.check(*source, MonomialOrder::GradedReverseLex) == 0 && dimension_is(*source, "4", context));
    auto target = take(fglm_convert(*source, MonomialOrder::Lex, context));
    CHECK(ideal.check(target, MonomialOrder::Lex, {"x^2-y", "y^2-1"}) == 0);
    CHECK(check_normal_forms(*source, target, context) == 0);
    CHECK(membership_is(expr("x^4-1", context), target, Verdict::Proven, context));
    // Dependencies here have several nonzero quotient coordinates, not just a repeated unit column.
    const std::vector<Expression> coupled{expr("x^2-y-1", context), expr("y^2-x-y", context)};
    const TestIdeal system(coupled, {x, y}, context, MonomialOrder::GradedReverseLex);
    auto mixed = take(groebner_basis(coupled, {x, y}, MonomialOrder::GradedReverseLex, context, algorithm));
    CHECK(mixed && system.check(*mixed, MonomialOrder::GradedReverseLex) == 0 && dimension_is(*mixed, "4", context));
    auto converted = take(fglm_convert(*mixed, MonomialOrder::Lex, context));
    CHECK(system.check(converted, MonomialOrder::Lex, {"x-y^2+y", "y^4-2*y^3+y^2-y-1"}) == 0);
    CHECK(check_normal_forms(*mixed, converted, context) == 0);
    CHECK(membership_is(expr("y^4-2*y^3+y^2-y-1", context), converted, Verdict::Proven, context));
    const std::vector<Expression> scaled{expr("x^2-y-1", context), expr("2*y^2-3*x-y", context)};
    const TestIdeal nonunit(scaled, {x, y}, context, MonomialOrder::GradedReverseLex);
    auto rational = take(groebner_basis(scaled, {x, y}, MonomialOrder::GradedReverseLex, context, algorithm));
    CHECK(rational);
    auto lex = take(fglm_convert(*rational, MonomialOrder::Lex, context));
    CHECK(nonunit.check(lex, MonomialOrder::Lex,
        {"x-2*y^2/3+y/3", "y^4-y^3+y^2/4-9*y/4-9/4"}) == 0);
    CHECK(check_normal_forms(*rational, lex, context) == 0);
    const std::vector<Expression> axes{expr("x*y", context)};
    const TestIdeal crossing(axes, {x, y}, context);
    auto positive = take(groebner_basis(axes, {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(positive && crossing.check(*positive, MonomialOrder::Lex, {"x*y"}) == 0);
    CHECK(std::holds_alternative<InfiniteQuotientDimension>(take(quotient_dimension(*positive, context))));
    const auto projection = take(eliminate(*positive, 1, context));
    CHECK(projection.polynomials().empty() && projection.variables().size() == 1 && same_structure(projection.variables()[0], y));
    CHECK(std::holds_alternative<InfiniteQuotientDimension>(take(quotient_dimension(projection, context))));
    auto invalid = fglm_convert(*positive, MonomialOrder::GradedLex, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    invalid = fglm_convert(*positive, MonomialOrder::Lex, {y, x}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    auto surface = take(groebner_basis({expr("x-y^2", context)}, {x, y, expr("z", context)},
        MonomialOrder::GradedReverseLex, context, algorithm));
    CHECK(surface);
    const auto plane = take(eliminate(*surface, {y, x}, context));
    TestIdeal curve({expr("y^2-x", context)}, {y, x}, context);
    CHECK(curve.check(plane, MonomialOrder::Lex, {"y^2-x"}) == 0);
    auto huge = take(groebner_basis({expr("x^18446744073709551616", context), expr("y^3", context), expr("x^2*y", context)}, {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(huge && dimension_is(*huge, "18446744073709551620", context));
    const std::vector<Expression> powers{expr("x^2", context), expr("y^2", context)};
    const TestIdeal fat_point(powers, {x, y}, context);
    auto square = take(groebner_basis(powers, {x, y}, MonomialOrder::GradedReverseLex, context, algorithm));
    CHECK(square && fat_point.check(*square, MonomialOrder::GradedReverseLex, {"x^2", "y^2"}) == 0);
    CHECK(dimension_is(*square, "4", context));
    CHECK(remainder_zero(expr("x^3", context), *square, context));
    CHECK(equal(*take(normal_form(expr("x*y", context), *square, context)), expr("x*y", context), context));
    return 0;
}

static int order_sensitive(GroebnerAlgorithm algorithm) {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const std::vector<Expression> generators{expr("x*z-y^2", context), expr("y*z", context), expr("z^2-x", context)};
    TestIdeal ideal(generators, {x, y, z}, context);
    ideal.combination({"-1", "0", "-z"}); // y^2-z^3
    ideal.combination({"z", "y", "z^2"}); // z^4
    const auto check = [&](const GroebnerBasis &basis, MonomialOrder order) {
        if (order == MonomialOrder::Lex)
            return ideal.check(basis, order, {"x-z^2", "y^2-z^3", "y*z", "z^4"});
        if (order == MonomialOrder::GradedLex)
            return ideal.check(basis, order, {"x^2", "x*y", "x*z-y^2", "y*z", "z^2-x", "y^3"});
        return ideal.check(basis, order, {"x^2", "x*y", "y^2-x*z", "y*z", "z^2-x"});
    };
    const std::vector<Expression> rotated{y, z, x};
    const auto rotated_lex = take(groebner_basis(generators, rotated, MonomialOrder::Lex, context, algorithm));
    CHECK(rotated_lex);
    const auto direct = take(reduce_basis(*rotated_lex, context));
    // In y,z,x priority, y^2 = x*z, y*z = 0, z^2 = x; hence x*y = x^2 = 0.
    const TestIdeal rotated_ideal({expr("y^2-x*z", context), expr("y*z", context), expr("z^2-x", context),
                                   expr("x*y", context), expr("x^2", context)}, rotated, context);
    CHECK(rotated_ideal.check(direct, MonomialOrder::Lex, {"y^2-x*z", "y*z", "z^2-x", "x*y", "x^2"}) == 0);
    // Lex standard monomials: 1, y, z, z^2, z^3.
    for (auto source : {MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex}) {
        auto basis = take(groebner_basis(generators, ideal.variables, source, context, algorithm));
        CHECK(basis && ideal.check(*basis, source) == 0 && dimension_is(*basis, "5", context));
        CHECK(check(take(reduce_basis(*basis, context)), source) == 0);
        for (auto target : {MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex}) {
            const auto converted = take(fglm_convert(*basis, target, context));
            CHECK(check(converted, target) == 0 && dimension_is(converted, "5", context));
            const auto permuted = take(fglm_convert(*basis, target, rotated, context));
            CHECK(rotated_ideal.check(permuted, target, {"y^2-x*z", "y*z", "z^2-x", "x*y", "x^2"}) == 0);
            CHECK(check_normal_forms(permuted, direct, context) == 0);
            CHECK(check(take(fglm_convert(permuted, source, ideal.variables, context)), source) == 0);
        }
        const auto projection = take(eliminate(*basis, 2, context));
        const TestIdeal axis({expr("z^4", context)}, {z}, context);
        CHECK(axis.check(projection, MonomialOrder::Lex) == 0 && dimension_is(projection, "4", context));
        CHECK(membership_is(expr("z^3", context), projection, Verdict::Disproven, context));
        const auto x_axis = take(eliminate(*basis, {x}, context));
        const TestIdeal x_projection({expr("x^2", context)}, {x}, context);
        CHECK(x_projection.check(x_axis, MonomialOrder::Lex, {"x^2"}) == 0);
        CHECK(ideal.check(*basis, source) == 0);
    }
    return 0;
}

static int repeated_roots(GroebnerAlgorithm algorithm) {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const std::vector<Expression> equations{expr("(x-1)^2*(x+2)", context), expr("y-2*x-1", context)};
    const auto original = take(groebner_basis(equations, {x, y}, MonomialOrder::GradedReverseLex, context, algorithm));
    CHECK(original);
    for (bool swap : {false, true}) {
        const auto first = swap ? y : x, last = swap ? x : y;
        TestIdeal ideal(equations, {first, last}, context);
        // p(y) - 8*p0(x) = (y-2*x-1) * (y^2+y*(2*x+1)+(2*x+1)^2-3*(y+2*x+1)-9).
        if (!swap) ideal.combination({"8", "y^2+y*(2*x+1)+(2*x+1)^2-3*(y+2*x+1)-9"});
        const auto linear = swap ? "y-2*x-1" : "x-y/2+1/2";
        const auto cubic = swap ? "x^3-3*x+2" : "y^3-3*y^2-9*y+27";
        const auto radical = swap ? "(x-1)*(x+2)" : "(y-3)*(y+3)";
        const auto source = swap ? take(groebner_basis(equations, ideal.variables, MonomialOrder::GradedReverseLex, context, algorithm)) : original;
        CHECK(source && ideal.check(*source, MonomialOrder::GradedReverseLex) == 0 && dimension_is(*source, "3", context));
        const auto lex = take(fglm_convert(*original, MonomialOrder::Lex, ideal.variables, context));
        CHECK(ideal.check(lex, MonomialOrder::Lex, {linear, cubic}) == 0 && dimension_is(lex, "3", context));
        const auto axis = take(eliminate(lex, 1, context));
        const TestIdeal projection({expr(cubic, context)}, {last}, context);
        CHECK(projection.check(axis, MonomialOrder::Lex, {cubic}) == 0 && dimension_is(axis, "3", context));
        CHECK(projection.check(take(eliminate(*original, {last}, context)), MonomialOrder::Lex, {cubic}) == 0);
        CHECK(membership_is(expr(radical, context), axis, Verdict::Disproven, context));
        const auto roots = take(solve::polynomial(axis.polynomials().front(), last, solve::RootDomain::Complex, context));
        CHECK(roots);
        const auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*roots);
        CHECK(finite && finite->conditions.empty() && finite->roots.size() == 2);
        CHECK(finite->roots[0].multiplicity == 1 && finite->roots[1].multiplicity == 2);
        CHECK(take(numeric_equal(finite->roots[0].value, take(integer(swap ? -2 : -3, context)), context)));
        CHECK(take(numeric_equal(finite->roots[1].value, take(integer(swap ? 1 : 3, context)), context)));
    }
    return 0;
}

static int negative_controls(GroebnerAlgorithm algorithm) {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const auto lex = MonomialOrder::Lex;
    const TestIdeal ideal({expr("x-y", context), expr("y^2-1", context)}, {x, y}, context);
    auto basis = ideal.divisors;
    CHECK(ideal.inspect(basis, lex) == Defect::None);
    basis.push_back(ideal.project(expr("y-1", context), lex));
    CHECK(ideal.inspect(basis, lex) == Defect::OutsideIdeal);
    basis.pop_back();
    basis.pop_back();
    CHECK(ideal.inspect(basis, lex) == Defect::MissingGenerator);
    const TestIdeal incomplete({expr("x*y-1", context), expr("y^2-x", context)}, {x, y}, context);
    CHECK(incomplete.inspect(incomplete.divisors, lex) == Defect::NonzeroPair);

    // A three-cycle and its inverse differ. Interpret the rows in the
    // requested y,z,x coordinates, not the inverse z,x,y coordinates.
    const std::vector<Expression> point{expr("x-1", context), expr("y-2", context), expr("z-3", context)};
    const TestIdeal rotated(point, {y, z, x}, context);
    const auto direct = take(groebner_basis(point, rotated.variables, lex, context, algorithm));
    CHECK(direct && rotated.check(take(reduce_basis(*direct, context)), lex, {"y-2", "z-3", "x-1"}) == 0);
    const auto source = take(groebner_basis(point, {x, y, z}, MonomialOrder::GradedReverseLex, context, algorithm));
    CHECK(source);
    CHECK(rotated.check(take(fglm_convert(*source, lex, rotated.variables, context)), lex, {"y-2", "z-3", "x-1"}) == 0);
    for (const auto &invalid : std::vector<std::vector<Expression>>{{x, y}, {x, y, x}, {x, y, expr("w", context)},
                                                                   {x, y, expr("1", context)}, {x, y, z, x}}) {
        const auto bad = fglm_convert(*source, lex, invalid, context);
        CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
    }
    for (const auto &invalid : std::vector<std::vector<Expression>>{{x, x}, {expr("w", context)}}) {
        const auto bad = eliminate(*source, invalid, context);
        CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
    }
    TestBasis inverse;
    for (const auto row : {"y-3", "z-1", "x-2"}) inverse.push_back(rotated.project(expr(row, context), lex));
    CHECK(rotated.inspect(inverse, lex) == Defect::MissingGenerator);
    return 0;
}

static int historical_bounds(GroebnerAlgorithm algorithm) {
    Context context(test::step_budget(100'000'000));
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    const std::vector<Expression> generators{expr("x^51", context), y};
    const TestIdeal ideal(generators, {x, y}, context);
    auto high = take(groebner_basis(generators, {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(high && ideal.check(*high, MonomialOrder::Lex) == 0 && dimension_is(*high, "51", context));
    auto converted = take(fglm_convert(*high, MonomialOrder::GradedReverseLex, context));
    CHECK(ideal.check(converted, MonomialOrder::GradedReverseLex, {"x^51", "y"}) == 0);
    CHECK(dimension_is(converted, "51", context));
    for (const auto &p : high->polynomials()) CHECK(remainder_zero(p, converted, context));
    for (const auto &p : converted.polynomials()) CHECK(remainder_zero(p, *high, context));
    auto linear = take(groebner_basis({expr("x-1", context)}, {x}, MonomialOrder::Lex, context, algorithm));
    CHECK(linear);
    auto remainder = take(normal_form(expr("x^10001", context), *linear, context));
    CHECK(remainder && take(numeric_equal(*remainder, take(integer(1, context)), context)));
    return 0;
}

static int empty_and_unit(GroebnerAlgorithm algorithm) {
    Context context;
    const auto x = take(symbol("x", context)), one = take(integer(1, context)), zero = take(integer(0, context));
    for (const auto &variables : {std::vector<Expression>{}, std::vector<Expression>{x}}) {
        auto empty = take(groebner_basis({}, variables, MonomialOrder::Lex, context, algorithm));
        auto zeros = take(groebner_basis({zero, zero}, variables, MonomialOrder::Lex, context, algorithm));
        CHECK(empty && zeros && empty->polynomials().empty() && zeros->polynomials().empty());
        CHECK(take(reduce_basis(*empty, context)).polynomials().empty());
        CHECK(membership_is(zero, *empty, Verdict::Proven, context));
        CHECK(membership_is(one, *empty, Verdict::Disproven, context));
        if (variables.empty()) {
            CHECK(dimension_is(*empty, "1", context));
            CHECK(take(fglm_convert(*empty, MonomialOrder::GradedLex, context)).polynomials().empty());
        } else {
            CHECK(std::holds_alternative<InfiniteQuotientDimension>(take(quotient_dimension(*empty, context))));
            CHECK(equal(*take(normal_form(expr("x^2+1", context), *empty, context)), expr("x^2+1", context), context));
        }
        const std::vector<Expression> generators{take(integer(7, context)), zero};
        const TestIdeal ideal(generators, variables, context);
        auto unit = take(groebner_basis(generators, variables, MonomialOrder::GradedReverseLex, context, algorithm));
        CHECK(unit && ideal.check(*unit, MonomialOrder::GradedReverseLex) == 0 && dimension_is(*unit, "0", context));
        CHECK(membership_is(one, *unit, Verdict::Proven, context));
        CHECK(take(reduce_basis(*unit, context)).polynomials().size() == 1);
        auto converted = take(fglm_convert(*unit, MonomialOrder::Lex, context));
        CHECK(ideal.check(converted, MonomialOrder::Lex, {"1"}) == 0 && dimension_is(converted, "0", context));
        CHECK(take(numeric_equal(converted.polynomials().front(), one, context)));
        auto eliminated = take(eliminate(*unit, variables.size(), context));
        CHECK(eliminated.variables().empty() && eliminated.polynomials().size() == 1 && dimension_is(eliminated, "0", context));
    }
    const auto y = expr("y", context);
    const auto full = take(groebner_basis({one}, {x, y}, MonomialOrder::Lex, context, algorithm));
    CHECK(full);
    const TestIdeal swapped({one}, {y, x}, context);
    CHECK(swapped.check(take(fglm_convert(*full, MonomialOrder::GradedLex, {y, x}, context)),
                        MonomialOrder::GradedLex, {"1"}) == 0);
    const std::vector<Expression> inconsistent{expr("x-1", context), expr("x-2", context)};
    TestIdeal ideal(inconsistent, {x}, context);
    ideal.combination({"1", "-1"});
    auto unit = take(groebner_basis(inconsistent, {x}, MonomialOrder::Lex, context, algorithm));
    CHECK(unit && ideal.check(*unit, MonomialOrder::Lex) == 0 && dimension_is(*unit, "0", context));
    CHECK(membership_is(x, *unit, Verdict::Proven, context));
    return 0;
}

static int failures(GroebnerAlgorithm algorithm) {
    Context setup;
    const auto x = take(symbol("x", setup)), one = take(integer(1, setup));
    auto duplicate = groebner_basis({}, {x, x}, MonomialOrder::Lex, setup, algorithm);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);
    auto invalid_variable = groebner_basis({}, {one}, MonomialOrder::Lex, setup, algorithm);
    CHECK(!invalid_variable && invalid_variable.error().code == ErrorCode::InvalidArgument);
    auto invalid_order = groebner_basis({}, {x}, static_cast<MonomialOrder>(77), setup, algorithm);
    CHECK(!invalid_order && invalid_order.error().code == ErrorCode::InvalidArgument);
    for (const auto source : {"x+a", "sin(x)", "x^0", "x^-1", "x^(1/2)", "sqrt(2)+x", "approximate(0,15)", "approximate(1,15)*x", "x^approximate(2,15)"})
        CHECK(!take(groebner_basis({expr(source, setup)}, {x}, MonomialOrder::Lex, setup, algorithm)));
    auto zero_power = parse("(x-x)^0", setup);
    CHECK(!zero_power && zero_power.error().code == ErrorCode::Domain);
    CHECK(!take(groebner_basis({one, expr("sin(x)", setup)}, {x}, MonomialOrder::Lex, setup, algorithm)));
    CHECK(!take(groebner_basis({x}, {}, MonomialOrder::Lex, setup, algorithm)));
    CHECK(!take(groebner_basis({take(infinity(InfinitySign::Positive, setup))}, {x}, MonomialOrder::Lex, setup, algorithm)));
    CHECK(!take(groebner_basis({take(complex(one, one, setup))}, {x}, MonomialOrder::Lex, setup, algorithm)));
    auto basis = take(groebner_basis({expr("x^2-1", setup)}, {x}, MonomialOrder::Lex, setup, algorithm));
    CHECK(basis);
    CHECK(!take(normal_form(expr("sin(x)", setup), *basis, setup)));
    CHECK(!take(ideal_membership(expr("x+a", setup), *basis, setup)));
    auto invalid_count = eliminate(*basis, 2, setup);
    CHECK(!invalid_count && invalid_count.error().code == ErrorCode::InvalidArgument);
    auto invalid_target = fglm_convert(*basis, static_cast<MonomialOrder>(77), setup);
    CHECK(!invalid_target && invalid_target.error().code == ErrorCode::InvalidArgument);
    auto moved = std::move(*basis);
    auto invalid_basis = reduce_basis(*basis, setup);
    CHECK(!invalid_basis && invalid_basis.error().code == ErrorCode::InvalidArgument);
    CHECK(!normal_form(one, *basis, setup));
    CHECK(!ideal_membership(one, *basis, setup));
    CHECK(!eliminate(*basis, 0, setup));
    CHECK(!quotient_dimension(*basis, setup));
    CHECK(!fglm_convert(*basis, MonomialOrder::Lex, setup));
    CHECK(!fglm_convert(*basis, MonomialOrder::Lex, {x}, setup));
    auto moved_expression = take(symbol("z", setup));
    const auto retained = std::move(moved_expression);
    auto invalid_expression = normal_form(moved_expression, moved, setup);
    CHECK(!invalid_expression && invalid_expression.error().code == ErrorCode::InvalidArgument);
    CHECK(retained.kind() == ExpressionKind::Symbol);
    Budget budget;
    budget.max_steps = 0;
    Context no_steps(budget);
    auto exhausted = groebner_basis({}, {}, MonomialOrder::Lex, no_steps, algorithm);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_expansion_terms = 4;
    Context no_terms(budget);
    exhausted = groebner_basis({expr("(x+1)^10", setup)}, {x}, MonomialOrder::Lex, no_terms, algorithm);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_integer_bits = 8;
    Context small_integers(budget);
    exhausted = groebner_basis({expr("(100*x+1)^4", setup)}, {x}, MonomialOrder::Lex, small_integers, algorithm);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_output_nodes = 4;
    Context no_nodes(budget);
    auto node_failure = reduce_basis(moved, no_nodes);
    CHECK(!node_failure && node_failure.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_depth = 2;
    Context shallow(budget);
    exhausted = groebner_basis({expr("(x+1)^10", setup)}, {x}, MonomialOrder::Lex, shallow, algorithm);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    const auto y = expr("y", setup);
    auto large = take(groebner_basis({expr("x^2-y", setup), expr("y^50", setup)}, {x, y}, MonomialOrder::GradedLex, setup, algorithm));
    CHECK(large);
    budget = {}; budget.max_expansion_terms = 8;
    Context small_quotient(budget);
    auto conversion_limit = fglm_convert(*large, MonomialOrder::Lex, {y, x}, small_quotient);
    CHECK(!conversion_limit && conversion_limit.error().code == ErrorCode::ResourceLimit);
    bool shared_quotient = false;
    std::thread convert([&] {
        Context local;
        auto projection = eliminate(*large, {x}, local);
        shared_quotient = projection && dimension_is(projection.value(), "100", local);
    });
    auto reordered = fglm_convert(*large, MonomialOrder::Lex, {y, x}, setup);
    convert.join();
    CHECK(shared_quotient && reordered && dimension_is(reordered.value(), "100", setup));
    conversion_limit = fglm_convert(*large, MonomialOrder::Lex, {y, x}, small_quotient);
    CHECK(!conversion_limit && conversion_limit.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto cancellation = quotient_dimension(moved, cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    auto cancelled_conversion = fglm_convert(moved, MonomialOrder::Lex, cancelled);
    CHECK(!cancelled_conversion && cancelled_conversion.error().code == ErrorCode::Cancelled);
    Context owned;
    bool wrong_thread = false, shared_value = false;
    std::thread worker([&] {
        auto result = normal_form(one, moved, owned);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
        Context local;
        shared_value = dimension_is(moved, "2", local);
    });
    worker.join();
    CHECK(wrong_thread && shared_value);
    return 0;
}

static int dependent_rows(GroebnerAlgorithm algorithm) {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    for (auto order : {MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex}) {
        const std::vector<Expression> rows{expr("x*y-1", context), expr("x*z-1", context), expr("y*z-1", context)};
        TestIdeal rank(rows, {x, y, z}, context);
        rank.combination({"0", "y", "-x"}); // x-y
        rank.combination({"z", "0", "-x"}); // x-z
        rank.combination({"z", "-y", "0"}); // y-z
        rank.combination({"-z^2", "y*z", "1"}); // z^2-1
        const auto batch = take(groebner_basis(rows, {x, y, z}, order, context, algorithm));
        CHECK(batch && rank.check(*batch, order) == 0);
        CHECK(rank.check(take(reduce_basis(*batch, context)), order, {"x-z", "y-z", "z^2-1"}) == 0);
        const std::vector<Expression> minors{expr("x^2-y*z", context), expr("x*y-z^2", context),
            expr("y^2-x*z", context)};
        TestIdeal signatures(minors, {x, y, z}, context);
        signatures.combination({"0", "z", "y"});
        for (const auto &system : {minors, std::vector<Expression>{minors[2], minors[1], minors[1],
                                                                  expr("0", context), minors[0]}}) {
            const auto result = take(groebner_basis(system, {x, y, z}, order, context, algorithm));
            CHECK(result && signatures.check(*result, order) == 0);
        }
    }
    return 0;
}

static int unlucky_images() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const auto lex = MonomialOrder::Lex;
    const auto check = [&](std::vector<Expression> inputs, std::initializer_list<const char *> expected,
                           std::initializer_list<const char *> combination = {}) {
        TestIdeal ideal(inputs, {x, y}, context);
        if (combination.size()) ideal.combination(combination);
        const auto basis = take(groebner_basis(inputs, {x, y}, lex, context, GroebnerAlgorithm::Modular));
        return basis && ideal.check(take(reduce_basis(*basis, context)), lex, expected) == 0;
    };
    CHECK(check({expr("x/65537+y", context)}, {"x+65537*y"}));
    CHECK(check({expr("65537*x+y", context)}, {"x+y/65537"}));
    CHECK(check({expr("x+182", context)}, {"x+182"}));
    CHECK(check({expr("x+65538", context)}, {"x+65538"}));
    CHECK(check({x, expr("x+65537*y+1", context)}, {"x", "y+1/65537"}, {"-1", "1"}));
    CHECK(check({expr("x^4+1", context), expr("x*y-16*y", context)}, {"x^4+1", "y"},
        {"y", "-x^3-16*x^2-256*x-4096"}));
    return 0;
}

} // namespace

int properties_test_ideals(int, char **) {
    try {
        if (monomials() || unlucky_images()) return 1;
        for (auto algorithm : {GroebnerAlgorithm::Buchberger, GroebnerAlgorithm::F5,
                               GroebnerAlgorithm::F4, GroebnerAlgorithm::Modular}) {
            if (bases(algorithm) || dimensions_and_conversion(algorithm) || order_sensitive(algorithm) ||
                repeated_roots(algorithm) || negative_controls(algorithm) || historical_bounds(algorithm) ||
                empty_and_unit(algorithm) || dependent_rows(algorithm) || failures(algorithm)) return 1;
        }
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
