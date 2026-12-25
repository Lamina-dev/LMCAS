#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <cstdio>
#include <limits>
#include <random>

#include "support/check_status.hpp"
#include "support/equivalence.hpp"

using namespace lmcas;
using namespace lmcas::analysis;
using Coefficients = std::vector<Expression>;
using test::equal;
using test::expr;
using test::take;

static int cauchy_properties() {
    std::mt19937 random(0x53455249u);
    std::uniform_int_distribution<int> coefficient(-4, 4);
    for (std::size_t length = 0; length <= 7; ++length) {
        Context context;
        std::vector<int> left(length), right(8 - length);
        Coefficients a, b;
        for (auto &value : left) { value = coefficient(random); a.push_back(take(integer(value, context))); }
        for (auto &value : right) { value = coefficient(random); b.push_back(take(integer(value, context))); }
        const auto sum = take(add_series(a, b, context));
        CHECK(sum.size() == std::max(a.size(), b.size()));
        for (std::size_t k = 0; k < sum.size(); ++k) {
            const int expected = (k < left.size() ? left[k] : 0) + (k < right.size() ? right[k] : 0);
            CHECK(take(numeric_equal(sum[k], take(integer(expected, context)), context)));
        }
        for (std::size_t order = 1; order <= 10; ++order) {
            const auto product = take(multiply_series(a, b, order, context));
            CHECK(product.size() == order);
            for (std::size_t k = 0; k < order; ++k) {
                int expected = 0;
                for (std::size_t j = 0; j < left.size(); ++j)
                    if (k >= j && k - j < right.size()) expected += left[j] * right[k - j];
                CHECK(take(numeric_equal(product[k], take(integer(expected, context)), context)));
            }
        }
    }
    return 0;
}

static int composition_and_complex() {
    Context context;
    const auto zero = expr("0", context), one = expr("1", context), two = expr("2", context);
    const Coefficients f{one, one, expr("1/2", context), expr("1/6", context)};
    const auto composed = take(compose_series(f, {zero, two}, 5, context));
    const char *expected[]{"1", "2", "2", "4/3", "0"};
    for (std::size_t i = 0; i < composed.size(); ++i) CHECK(equal(composed[i], expr(expected[i], context), context));

    // (1 + (x+x^2))^3 = 1+3x+6x^2+7x^3+6x^4+3x^5+x^6.
    const auto cubic = take(compose_series({one, expr("3", context), expr("3", context), one},
        {zero, one, one}, 7, context));
    const int cubic_expected[]{1, 3, 6, 7, 6, 3, 1};
    for (std::size_t i = 0; i < cubic.size(); ++i)
        CHECK(take(numeric_equal(cubic[i], take(integer(cubic_expected[i], context)), context)));
    const auto imaginary = expr("complex(0,1)", context);
    const auto product = take(multiply_series({one, imaginary}, {one, imaginary}, 3, context));
    CHECK(equal(product[0], one, context));
    CHECK(equal(product[1], expr("complex(0,2)", context), context));
    CHECK(equal(product[2], expr("-1", context), context));
    const auto complex_composition = take(compose_series({one, one, one}, {zero, imaginary}, 3, context));
    CHECK(equal(complex_composition[1], imaginary, context));
    Coefficients outer(12, zero), inner(10, zero);
    outer[1] = one;
    outer[2] = two;
    inner[1] = expr("3", context);
    inner[2] = expr("4", context);
    const auto prefix = take(compose_series(outer, inner, context));
    CHECK(prefix.size() == 10);
    const int terms[]{0, 3, 22, 48, 32};
    for (std::size_t i = 0; i < prefix.size(); ++i)
        CHECK(equal(prefix[i], take(integer(i < 5 ? terms[i] : 0, context)), context));
    // O(x^4) in g first affects g^2 at degree 6, not degree 4.
    const auto square = take(compose_series({zero, zero, one, zero}, {zero, zero, one, two}, context));
    CHECK(square.size() == 6 && equal(square[4], one, context) && equal(square[5], expr("4", context), context));
    const auto short_outer = take(compose_series({one, one}, {zero, zero, one, two, one}, context));
    CHECK(short_outer.size() == 4 && equal(short_outer[3], two, context));
    CHECK(take(compose_series({one, zero, zero}, {zero, zero}, context)).size() == 6);
    const auto known = take(multiply_series({zero, zero, one, two}, {zero, two, one, one}, context));
    CHECK(known.size() == 5 && equal(known[3], two, context) && equal(known[4], expr("5", context), context));
    CHECK(take(multiply_series({zero, zero}, {zero, one}, context)).size() == 3);
    CHECK(equal(complex_composition[2], expr("-1", context), context));
    const auto a = expr("a", context), b = expr("b", context);
    const auto symbolic = take(multiply_series({a, one}, {b, one}, 3, context));
    CHECK(equal(symbolic[0], expr("a*b", context), context));
    CHECK(equal(symbolic[1], expr("a+b", context), context));
    CHECK(equal(symbolic[2], one, context));
    CHECK(take(add_series({}, {}, context)).empty());
    const auto empty = take(compose_series({}, {}, 4, context));
    for (const auto &value : empty) CHECK(equal(value, zero, context));
    const auto constant = take(compose_series(f, {}, 4, context));
    CHECK(equal(constant[0], one, context));
    for (std::size_t i = 1; i < constant.size(); ++i) CHECK(equal(constant[i], zero, context));
    return 0;
}

static int stored_precision() {
    Context context;
    const auto a = take(approximate(expr("1.2345", context), 3, context));
    const auto b = take(import_binary64(0.1, context));
    const auto two = expr("2", context);
    const auto product = take(multiply_series({a, b}, {two}, 2, context));
    const auto first = take(multiply(a, two, context)), second = take(multiply(b, two, context));
    CHECK(same_structure(product[0], first));
    CHECK(same_structure(product[1], second));
    CHECK(product[0].precision() == 3 && product[1].precision() == b.precision());
    CHECK(same_structure(take(add_series({}, {b}, context))[0], b));
    const auto zero = take(import_binary64(-0.0, context));
    const auto composition = take(compose_series({a, b}, {zero, two}, 2, context));
    CHECK(composition[0].precision() > 0 && composition[1].precision() == b.precision());
    CHECK(take(numeric_equal(composition[1], second, context)));
    return 0;
}

static int reversion() {
    Context context;
    const auto zero = expr("0", context), one = expr("1", context), two = expr("2", context);
    const auto inverse = take(revert_series({zero, one, one}, 33, context));
    CHECK(inverse.conditions.empty() && inverse.coefficients.size() == 33);
    CHECK(equal(inverse.coefficients[32], expr("-14544636039226909", context), context));
    const auto sparse = take(revert_series({zero, one, zero, one}, 10, context));
    CHECK(equal(sparse.coefficients[7], expr("-12", context), context));
    CHECK(equal(sparse.coefficients[8], zero, context));
    CHECK(equal(sparse.coefficients[9], expr("55", context), context));
    const Coefficients f{zero, two, one, expr("-1/3", context), zero, one};
    const auto prefix = take(revert_series(f, context));
    CHECK(prefix.coefficients.size() == f.size());
    const auto g = take(revert_series(f, 13, context)).coefficients;
    for (std::size_t i = 0; i < f.size(); ++i) CHECK(equal(g[i], prefix.coefficients[i], context));
    for (const auto &identity : {take(compose_series(f, g, g.size(), context)),
                                 take(compose_series(g, f, g.size(), context))})
        for (std::size_t i = 0; i < identity.size(); ++i)
            CHECK(equal(identity[i], i == 1 ? one : zero, context));
    const auto a = expr("a", context);
    const auto generic = take(revert_series({zero, a, one}, 4, context));
    CHECK(generic.conditions.size() == 1 && generic.conditions.front().truth);
    CHECK(generic.conditions.front().property == semantics::Property::Nonzero);
    CHECK(same_structure(generic.conditions.front().subject, a));
    const auto at_two = take(rule(a, two, context));
    CHECK(equal(take(substitute(generic.coefficients[3], at_two, context)), expr("1/16", context), context));
    const auto approximate_two = take(approximate(two, 45, context));
    const auto approximate_inverse = take(revert_series({zero, approximate_two, one}, 5, context));
    CHECK(approximate_inverse.coefficients[4].precision() == 45);
    CHECK(take(numeric_equal(approximate_inverse.coefficients[4], expr("-5/128", context), context)));
    CHECK(revert_series({one, one}, 4, context).error().code == ErrorCode::Domain);
    CHECK(revert_series({zero, zero, one}, 4, context).error().code == ErrorCode::Domain);
    CHECK(revert_series({zero, one}, 0, context).error().code == ErrorCode::InvalidArgument);
    CHECK(revert_series({zero, expr("infinity(1)", context)}, context).error().code == ErrorCode::Domain);
    return 0;
}

static int algebraic_branches() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto at_one = take(rule(x, one, context));
    const auto branches = [&](const char *curve, std::size_t order) {
        return take(puiseux(expr(curve, context), x, y, zero, order, context));
    };
    const auto cusp = branches("y^2-x-x^2", 3);
    CHECK(cusp && cusp->size() == 2);
    for (std::size_t i = 0; i < cusp->size(); ++i) {
        const auto &branch = (*cusp)[i];
        CHECK(branch.conditions.empty());
        CHECK(equal(take(substitute(branch.value, at_one, context)), expr(i ? "11/8" : "-11/8", context), context));
        CHECK(same_structure(branch.remainder, expr("x^(7/2)", context)));
    }
    // Even a shared prefix needs a fractional remainder at the first split.
    const auto tangent = branches("(y-x)^2-x^3", 1);
    CHECK(tangent && tangent->size() == 2);
    for (const auto &branch : *tangent) {
        CHECK(equal(branch.value, x, context));
        CHECK(same_structure(branch.remainder, expr("x^(3/2)", context)));
    }
    const auto shifted = take(puiseux(expr("y^2-x+3", context), x, y, expr("3", context), 1, context));
    CHECK(shifted && shifted->size() == 2);
    const auto at_four = take(rule(x, expr("4", context), context));
    CHECK(equal(take(substitute(shifted->front().value, at_four, context)), expr("-1", context), context));
    CHECK(equal(take(substitute(shifted->back().remainder, at_four, context)), one, context));
    const auto complex_pair = branches("y^2+x", 1);
    CHECK(complex_pair && complex_pair->size() == 2);
    CHECK(equal(take(substitute(complex_pair->front().value, at_one, context)), expr("complex(0,-1)", context), context));
    CHECK(equal(take(substitute(complex_pair->back().value, at_one, context)), expr("complex(0,1)", context), context));
    const auto irrational = branches("y^2-2*x", 1);
    CHECK(irrational && irrational->size() == 2);
    for (const auto &branch : *irrational) {
        const auto root = take(substitute(branch.value, at_one, context));
        CHECK(equal(take(multiply(root, root, context)), expr("2", context), context));
    }
    const auto mixed = branches("y^2*(x*y-1)*(y-x^2)", 2);
    CHECK(mixed && mixed->size() == 4);
    const auto at_two = take(rule(x, expr("2", context), context));
    const char *expected[]{"0", "0", "4", "1/2"};
    for (std::size_t i = 0; i < mixed->size(); ++i)
        CHECK(equal(take(substitute((*mixed)[i].value, at_two, context)), expr(expected[i], context), context));
    const auto ramified = branches("(y-1)^2-x", 1);
    CHECK(ramified && ramified->size() == 2);
    for (const auto &branch : *ramified) {
        const auto request = take(lmcas::limit(branch.value,
            {x, zero, BindingDomain::Real, LimitDirection::FromAbove}, context));
        const auto result = take(calculus::limit(request, context));
        const auto *value = std::get_if<semantics::Result>(&result);
        CHECK(value && value->kind() == semantics::ResultKind::Value && equal(value->expression(), one, context));
    }
    const auto parameter = branches("a*y-x-x^2", 2);
    CHECK(parameter && parameter->size() == 1);
    const auto &guards = parameter->front().conditions;
    CHECK(std::any_of(guards.begin(), guards.end(), [&](const auto &condition) {
        return condition.property == semantics::Property::Nonzero && condition.truth &&
            same_structure(condition.subject, expr("a", context));
    }));
    CHECK(!branches("sin(y)-x", 3));
    CHECK(puiseux(y, x, x, zero, 2, context).error().code == ErrorCode::InvalidArgument);
    CHECK(puiseux(y, x, y, y, 2, context).error().code == ErrorCode::InvalidArgument);
    return 0;
}

// Substitute x=t^q before extracting ordinary polynomial coefficients.
static bool vanishes(const Expression &curve, const Expression &value, int p, int q,
                     std::size_t order, Context &context) {
    const auto x = expr("x", context), y = expr("y", context), t = expr("t", context);
    const auto n = take(integer(q, context)), m = take(integer(p, context));
    const auto distance = take(power(x, take(rational(m, n, context)), context));
    const auto parameter = take(power(t, n, context));
    std::vector<Rule> rules{take(rule(distance, take(power(t, m, context)), context)),
                            take(rule(x, parameter, context))};
    if (q == 2) rules.push_back(take(rule(expr("sqrt(x)", context), t, context)));
    const auto lifted = take(substitute(value, rules, context));
    rules.push_back(take(rule(y, lifted, context)));
    const auto residual = take(substitute(curve, rules, context));
    const auto terms = take(algebra::coefficients(residual, t, algebra::CoefficientDomain::Symbolic, context));
    if (!terms || !terms->conditions.empty()) return false;
    const auto zero = expr("0", context);
    for (std::size_t i = 0; i < order && i < terms->coefficients.size(); ++i)
        if (!equal(terms->coefficients[i], zero, context)) return false;
    return true;
}

static int unit_branches() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), zero = expr("0", context);
    const auto one = expr("1", context), pi = expr("pi", context);
    const auto check = [&](const char *equation, const char *shift, int p, int order,
                           const char *factor, const char *tail, const std::vector<int> &turns) {
        const auto curve = expr(equation, context), center = expr(shift, context);
        const auto amplitude = expr(factor, context), remainder = expr(tail, context);
        const auto branches = take(puiseux(curve, x, y, zero, order, context));
        CHECK(branches && branches->size() == turns.size());
        const int n = static_cast<int>(turns.size());
        for (std::size_t i = 0; i < turns.size(); ++i) {
            const auto &branch = (*branches)[i];
            CHECK(branch.conditions.empty());
            CHECK(same_structure(branch.remainder, remainder));
            const auto k = turns[i];
            auto phase = one;
            if (!k) {
                // A change O(t^k) in y affects the curve at order k+p*(n-1).
                CHECK(vanishes(curve, branch.value, p, n, order * n + 1 + p * (n - 1), context));
            } else if (k * 2 == n) phase = expr("-1", context);
            else if (k * 4 == n) phase = expr("complex(0,1)", context);
            else if (k * 4 == 3 * n) phase = expr("complex(0,-1)", context);
            else {
                const auto angle = take(multiply(take(rational(take(integer(2 * k, context)),
                    take(integer(n, context)), context)), pi, context));
                phase = take(complex(take(apply(Function::Cos, angle, context)),
                    take(apply(Function::Sin, angle, context)), context));
            }
            // Each phase has nth power one by de Moivre. Check it multiplies
            // the entire verified amplitude, not just the leading term.
            auto expected = k ? take(multiply(phase, amplitude, context)) : amplitude;
            if (!same_structure(center, zero)) expected = take(add(center, expected, context));
            CHECK(same_structure(branch.value, expected));
            CHECK(same_structure(take(decode(take(encode(branch.value, context)), context)), branch.value));
        }
        return 0;
    };
    CHECK(check("y^4-x^3-x^5", "0", 3, 5, "x^(3/4)*(1+1/4*x^2+(-3/32)*x^4)",
                "x^(21/4)", {2, 0, 3, 1}) == 0);
    CHECK(check("y^5-x^3-x^7", "0", 3, 5, "x^(3/5)*(1+1/5*x^4)", "x^(26/5)", {0, 3, 2, 4, 1}) == 0);
    CHECK(check("(y-a)^11-x^12", "a", 12, 2, "x^(12/11)", "x^(23/11)", {0, 6, 5, 7, 4, 8, 3, 9, 2, 10, 1}) == 0);
    CHECK(check("(y-x)^2-x^5", "x", 5, 3, "x^(5/2)", "x^(7/2)", {1, 0}) == 0);
    const auto tangent = take(puiseux(expr("(y-x)^2-x^5", context), x, y, zero, 2, context));
    CHECK(tangent && tangent->size() == 2);
    for (const auto &branch : *tangent) {
        CHECK(equal(branch.value, x, context));
        CHECK(same_structure(branch.remainder, expr("x^(5/2)", context)));
    }
    // The next row breaks the symmetry of the face y^2-x.
    const auto asymmetric = expr("y^2+x*y-x", context);
    const auto pair = take(puiseux(asymmetric, x, y, zero, 2, context));
    CHECK(pair && pair->size() == 2 && !same_structure(pair->front().value, pair->back().value));
    for (const auto &branch : *pair) {
        CHECK(same_structure(branch.remainder, expr("x^(5/2)", context)));
        CHECK(vanishes(asymmetric, branch.value, 1, 2, 6, context));
    }
    return 0;
}

static int implicit_sheets() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), a = expr("a", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto branches = [&](const char *curve, std::size_t order) {
        return take(puiseux(expr(curve, context), x, y, zero, order, context));
    };
    const auto at = [&](const Expression &value, const Expression &variable, const Expression &point) {
        const auto replaced = take(substitute(value, take(rule(variable, point, context)), context));
        return take(semantics::simplify(replaced, context)).expression();
    };
    const auto quintic = branches("y^5+a*y-2-x", 0);
    CHECK(quintic && quintic->size() == 5);
    for (std::size_t i = 0; i < quintic->size(); ++i) {
        const auto &branch = (*quintic)[i];
        CHECK(branch.conditions.size() == 1);
        const auto &guard = branch.conditions.front();
        CHECK(guard.property == semantics::Property::Nonzero && guard.truth);
        CHECK(equal(at(guard.subject, branch.value, one), expr("a+5", context), context));
        const auto encoded = take(encode(branch.value, context));
        const auto restored = take(decode(encoded, context));
        CHECK(same_structure(restored, branch.value));
        const auto &leading = restored;
        CHECK(leading.function() == Function::RootOf);
        CHECK(equal(take(leading.child(0)), take(integer(i, context)), context));
        const auto lower = take(subtract(take(multiply(a, leading, context)), expr("2", context), context));
        const auto high = take(power(leading, expr("5", context), context));
        CHECK(equal(take(semantics::simplify(high, context)).expression(), take(negate(lower, context)), context));
    }
    const auto &first = quintic->front().value;
    const auto derivative = take(calculus::differentiate(first, a, context));
    CHECK(derivative.kind() == semantics::ResultKind::Conditional);
    CHECK(equal(at(derivative.expression(), a, one), expr("-1/6", context), context));
    const auto lift = branches("y^5+a*y-2-x", 1);
    CHECK(lift && lift->size() == 5);
    const auto r = expr("r", context), t = expr("t", context);
    for (std::size_t i = 0; i < lift->size(); ++i) {
        const auto &branch = (*lift)[i];
        CHECK(same_structure(branch.remainder, expr("x^2", context)));
        CHECK(branch.conditions.size() == 1);
        const auto &guard = branch.conditions.front();
        CHECK(guard.truth && guard.property == semantics::Property::Nonzero);
        const auto name = take(rule((*quintic)[i].value, r, context));
        const auto slope = take(substitute(guard.subject, name, context));
        CHECK(same_structure(slope, expr("a+5*r^4", context)));
        const auto value = take(substitute(branch.value, name, context));
        CHECK(same_structure(value, expr("r+x/(a+5*r^4)", context)));
        // Reparameterize by t=x/F_y(r). The constant residual is the
        // defining polynomial, and the coefficient of t must vanish.
        const auto lifted = take(substitute(value, take(rule(take(divide(x, slope, context)), t, context)), context));
        const auto residual = take(substitute(expr("y^5+a*y-2-x", context), {
            take(rule(y, lifted, context)), take(rule(x, take(multiply(t, slope, context)), context))}, context));
        const auto terms = take(algebra::coefficients(residual, t, algebra::CoefficientDomain::Symbolic, context));
        CHECK(terms && terms->conditions.empty() && terms->coefficients.size() > 1);
        CHECK(equal(terms->coefficients[0], expr("r^5+a*r-2", context), context));
        CHECK(equal(terms->coefficients[1], zero, context));
    }
    CHECK(equal(at(at(lift->front().value, a, one), x, one), expr("7/6", context), context));
    const auto nonreal = at((*quintic)[1].value, a, one);
    CHECK(take(semantics::query(nonreal, semantics::Property::Real, context)).verdict() ==
        semantics::Verdict::Disproven);
    const auto family = branches("y^5+a*y+4-10*x", 1);
    const auto exceptional = expr("y^5-5*y+4-10*x", context);
    const auto resolved = take(puiseux(exceptional, x, y, zero, 1, context));
    CHECK(family && family->size() == 5 && resolved && resolved->size() == 5);
    for (std::size_t i = 3; i < 5; ++i) {
        CHECK((*family)[i].conditions.size() == 1);
        CHECK(equal(at((*family)[i].conditions.front().subject, a, expr("-5", context)), zero, context));
        const auto &branch = (*resolved)[i];
        CHECK(branch.conditions.empty() && same_structure(branch.remainder, expr("x^(3/2)", context)));
        CHECK(vanishes(exceptional, branch.value, 1, 2, 4, context));
    }
    CHECK(!same_structure((*resolved)[3].value, (*resolved)[4].value));
    const auto high_degree = branches("y^9+a*y*x^8-x^9", 1);
    CHECK(high_degree && high_degree->size() == 9);
    CHECK(at(high_degree->back().value, x, one).function() == Function::RootOf);
    const auto collision = branches("(y-a)^4-x^5", 1);
    CHECK(collision && collision->size() == 4);
    for (const auto &branch : *collision) {
        CHECK(equal(branch.value, a, context));
        CHECK(same_structure(branch.remainder, expr("x^(5/4)", context)));
    }
    const auto split = branches("(y-a)^4-x^5", 2);
    CHECK(split && split->size() == 4);
    for (std::size_t i = 0; i < split->size(); ++i) {
        const auto unit = at(at((*split)[i].value, a, zero), x, one);
        CHECK(equal(take(power(unit, expr("4", context), context)), one, context));
        for (std::size_t j = 0; j < i; ++j) CHECK(!same_structure((*split)[j].value, (*split)[i].value));
    }
    const auto repeated = branches("(y^4+a*y+1)^2-x", 0);
    CHECK(repeated && repeated->size() == 8);
    for (std::size_t i = 0; i < repeated->size(); i += 2) {
        CHECK((*repeated)[i].value.function() == Function::RootOf);
        CHECK(same_structure((*repeated)[i].value, (*repeated)[i + 1].value));
        CHECK(same_structure((*repeated)[i].remainder, expr("x^(1/2)", context)));
    }
    const auto double_root = expr("root_of(1,1,-2)", context);
    CHECK(equal(double_root, one, context));
    CHECK(!parse("root_of(2,1,a)", context));
    CHECK(!parse("root_of(a,1,2)", context));
    const auto radical = expr("root_of(1,-2,0)", context);
    for (auto precision : {15, 40}) {
        const auto expected = take(approximate(expr("sqrt(2)", context), precision, context));
        CHECK(take(numeric_equal(take(approximate(radical, precision, context)), expected, context)));
    }
    return 0;
}

static int local_intersections() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context);
    const auto length = [&](const char *f, const char *g, const char *x0 = "0", const char *y0 = "0") {
        return take(intersection_multiplicity(expr(f, context), expr(g, context), x, y,
            expr(x0, context), expr(y0, context), context));
    };
    const auto cusp = length("y^2-x^3", "y");
    CHECK(cusp && cusp->conditions.empty() && equal(cusp->expression, expr("3", context), context));
    const auto tangent = length("y-x-x^5", "y-x-x^7");
    CHECK(tangent && equal(tangent->expression, expr("5", context), context));
    const auto translated = length("(x-2)^2", "(y+3)^3", "2", "-3");
    CHECK(translated && equal(translated->expression, expr("6", context), context));
    const auto unit = length("(x-1)*x", "(x-1)*y");
    CHECK(unit && equal(unit->expression, expr("1", context), context));
    const auto shared = length("(x-1)*x", "(x-1)*y", "1", "0");
    CHECK(shared && same_structure(shared->expression, expr("infinity(1)", context)));
    const auto disjoint = length("x", "y-1");
    CHECK(disjoint && equal(disjoint->expression, zero, context));
    const auto parameter = length("y", "y-a*x^3");
    CHECK(parameter && !parameter->conditions.empty() && equal(parameter->expression, expr("3", context), context));
    CHECK(!length("sin(x)", "y"));
    CHECK(intersection_multiplicity(x, y, x, x, zero, zero, context).error().code == ErrorCode::InvalidArgument);
    CHECK(intersection_multiplicity(x, y, x, y, y, zero, context).error().code == ErrorCode::InvalidArgument);
    return 0;
}

static int contracts() {
    Context setup;
    const auto one = expr("1", setup), zero = expr("0", setup);
    Context context;
    const auto bad_order = multiply_series({one}, {one}, 0, context);
    CHECK(!bad_order && bad_order.error().code == ErrorCode::InvalidArgument);
    const auto bad_composition = compose_series({one}, {one}, 2, context);
    CHECK(!bad_composition && bad_composition.error().code == ErrorCode::Domain);
    const auto unknown_constant = compose_series({one}, {expr("a", setup)}, 2, context);
    CHECK(!unknown_constant && unknown_constant.error().code == ErrorCode::Domain);
    auto moved = one;
    const auto retained = std::move(moved);
    (void)retained;
    const auto invalid = add_series({moved}, {}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    const auto aggregate = add_series({take(vector({one}, setup))}, {}, context);
    CHECK(!aggregate && aggregate.error().code == ErrorCode::InvalidArgument);
    Budget budget;
    budget.max_output_nodes = 3;
    Context small(budget);
    const auto repeated = add_series({one, one, one, one}, {}, small);
    CHECK(!repeated && repeated.error().code == ErrorCode::ResourceLimit);
    Context huge;
    const auto overflow = multiply_series({one}, {one}, std::numeric_limits<std::size_t>::max(), huge);
    CHECK(!overflow && overflow.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    CHECK(add_series({}, {}, cancelled).error().code == ErrorCode::Cancelled);
    CHECK(multiply_series({one}, {one}, 1, cancelled).error().code == ErrorCode::Cancelled);
    CHECK(compose_series({one}, {zero, one}, 2, cancelled).error().code == ErrorCode::Cancelled);
    CHECK(revert_series({zero, one}, 3, cancelled).error().code == ErrorCode::Cancelled);
    CHECK(puiseux(expr("y^2-x", setup), expr("x", setup), expr("y", setup), zero, 3, cancelled)
        .error().code == ErrorCode::Cancelled);
    const auto x = expr("x", setup), y = expr("y", setup);
    CHECK(intersection_multiplicity(x, y, x, y, zero, zero, cancelled).error().code == ErrorCode::Cancelled);
    Budget limited;
    limited.max_expansion_terms = 4;
    Context restricted(limited);
    const auto quintic = puiseux(expr("y^5+a*y-2-x", setup), x, y, zero, 1, restricted);
    CHECK(!quintic && quintic.error().code == ErrorCode::ResourceLimit);
    const auto high_contact = intersection_multiplicity(expr("y-x^6", setup), y, x, y, zero, zero, restricted);
    CHECK(!high_contact && high_contact.error().code == ErrorCode::ResourceLimit);
    return 0;
}

int properties_test_series_arithmetic(int, char **) {
    try {
        CHECK(cauchy_properties() == 0);
        CHECK(composition_and_complex() == 0);
        CHECK(stored_precision() == 0);
        CHECK(reversion() == 0);
        CHECK(algebraic_branches() == 0);
        CHECK(unit_branches() == 0);
        CHECK(implicit_sheets() == 0);
        CHECK(local_intersections() == 0);
        CHECK(contracts() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
