#include <lmcas/polynomial_system.hpp>
#include <lmcas/parametric_system.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <cstdio>
#include <thread>
#include <utility>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using namespace lmcas::solve;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::take;

static Budget system_budget() {
    Budget budget;
    budget.max_steps = 200'000'000;
    return budget;
}
static PolynomialSystemSolutions finite_at(const std::vector<Expression> &equations,
    const std::vector<Expression> &variables, RootDomain domain, Context &context, int line) {
    auto result = take(polynomial_system(equations, variables, domain, context));
    if (!result || !result->components.empty()) {
        std::fprintf(stderr, "line %d: incomplete finite system\n", line);
        Context diagnostic;
        std::fprintf(stderr, "domain: %s\n", domain == RootDomain::Real ? "real" : "complex");
        for (const auto &equation : equations)
            std::fprintf(stderr, "equation: %s\n", take(display(equation, diagnostic)).c_str());
        throw Failure{ErrorCode::InternalInvariant, "expected a complete finite system"};
    }
    return std::move(*result);
}
#define finite(...) finite_at(__VA_ARGS__, __LINE__)
static Verdict resolved(Outcome<semantics::Proof> proof, Context &context) {
    return take(semantics::resolve(take(std::move(proof)), context));
}
static bool equal(const Expression &a, const Expression &b, Context &context) {
    return resolved(semantics::equivalent(a, b, context), context) == Verdict::Proven;
}
static bool roots_match(const std::vector<std::vector<Expression>> &rows, std::vector<int> expected,
                        Context &context) {
    for (const auto &row : rows) {
        if (row.size() != 1) return false;
        const auto match = std::find_if(expected.begin(), expected.end(), [&](int value) {
            return equal(row.front(), take(integer(value, context)), context);
        });
        if (match == expected.end()) return false;
        expected.erase(match);
    }
    return expected.empty();
}
static auto specialize(ParametricSystemSolutions family, const Rule &replacement, Context &context) {
    for (auto &branch : family.cases)
        for (auto &guard : branch.conditions)
            guard = take(semantics::substitute(guard, replacement, context));
    auto rows = take(select_parametric_cases(family, context));
    // Inactive formulas can have poles at this parameter value.
    if (rows)
        for (auto &row : *rows)
            for (auto &value : row) value = take(substitute(value, replacement, context));
    return rows;
}
static int certify_rows(const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    const PolynomialSystemSolutions &solutions, RootDomain domain, Context &context) {
    const auto zero = take(integer(0, context));
    for (const auto &point : solutions.values) {
        CHECK(point.size() == variables.size());
        std::vector<Rule> replacements;
        for (std::size_t i = 0; i < variables.size(); ++i) {
            replacements.push_back(take(rule(variables[i], point[i], context)));
            CHECK(point[i].precision() == 0);
            CHECK(resolved(semantics::query(point[i], Property::Finite, context), context) == Verdict::Proven);
            if (domain == RootDomain::Real)
                CHECK(resolved(semantics::query(point[i], Property::Real, context), context) == Verdict::Proven);
        }
        for (const auto &equation : equations) {
            const auto residual = take(substitute(equation, replacements, context));
            CHECK(resolved(semantics::query(residual, Property::Defined, context), context) == Verdict::Proven);
            CHECK(equal(residual, zero, context));
        }
    }
    return 0;
}
static int certify(const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    const PolynomialSystemSolutions &solutions, RootDomain domain, Context &setup) {
    for (const auto &condition : solutions.conditions) {
        const auto names = take(free_variables(condition.subject, setup));
        for (const auto &name : names)
            for (const auto &variable : variables) CHECK(!same_structure(name, variable));
    }
    auto assumptions = take(Assumptions::create(solutions.conditions, setup));
    Context context(system_budget(), {}, std::move(assumptions));
    CHECK(certify_rows(equations, variables, solutions, domain, context) == 0);
    for (std::size_t i = 0; i < solutions.values.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            bool distinct = false;
            for (std::size_t axis = 0; axis < variables.size() && !distinct; ++axis)
                distinct = resolved(semantics::equivalent(solutions.values[i][axis],
                    solutions.values[j][axis], context), context) == Verdict::Disproven;
            CHECK(distinct);
        }
    }
    return 0;
}

static int historical_systems() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context);
    const std::vector<Expression> equations{expr("x^2-1", context), expr("y-x", context)};
    const auto result = finite(equations, {x, y}, RootDomain::Complex, context);
    CHECK(result.conditions.empty() && result.values.size() == 2);
    CHECK(certify(equations, {x, y}, result, RootDomain::Complex, context) == 0);
    for (const auto root : {-1, 1}) {
        bool found = false;
        const auto expected = take(integer(root, context));
        for (const auto &point : result.values)
            found |= equal(point[0], expected, context) && equal(point[1], expected, context);
        CHECK(found);
    }
    const std::vector<Expression> ordered{expr("x-2*y", context), expr("y^2-1", context)};
    const auto reversed = finite(ordered, {y, x}, RootDomain::Real, context);
    CHECK(reversed.values.size() == 2);
    CHECK(certify(ordered, {y, x}, reversed, RootDomain::Real, context) == 0);
    for (const auto &point : reversed.values)
        CHECK(equal(point[1], take(multiply(expr("2", context), point[0], context)), context));
    const std::vector<Expression> repeated{expr("(x-1)^4", context), expr("(y-x)^3", context)};
    const auto once = finite(repeated, {x, y}, RootDomain::Complex, context);
    CHECK(once.values.size() == 1 && once.conditions.empty());
    CHECK(certify(repeated, {x, y}, once, RootDomain::Complex, context) == 0);
    const auto inconsistent = finite({expr("x", context), expr("x-1", context)}, {x, y}, RootDomain::Real, context);
    CHECK(inconsistent.values.empty() && inconsistent.conditions.empty());
    CHECK(finite({expr("7", context)}, {x, y}, RootDomain::Complex, context).values.empty());
    const auto line = take(polynomial_system({expr("0", context)}, {x}, RootDomain::Complex, context));
    CHECK(line && line->values.empty() && line->components.size() == 1);
    CHECK(line->components.front().conditions.empty() && line->components.front().values.size() == 1);
    CHECK(same_structure(line->components.front().values.front().front(), x));
    return 0;
}

static int real_constraints() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context);
    for (const auto source : {"x^2+y^2", "(x-2)^2+3*(y+1)^4"}) {
        const std::vector<Expression> system{expr(source, context)};
        const auto point = finite(system, {x, y}, RootDomain::Real, context);
        CHECK(point.values.size() == 1 && point.conditions.empty());
        CHECK(certify(system, {x, y}, point, RootDomain::Real, context) == 0);
    }
    CHECK(finite({expr("x^2+y^2+1", context)}, {x, y}, RootDomain::Real, context).values.empty());
    const auto equation = expr("x^2-1", context);
    const auto positive = expr("relation(\"gt\",x,0)", context);
    const auto right = finite({equation, positive}, {x}, RootDomain::Real, context);
    CHECK(right.values.size() == 1 && equal(right.values[0][0], expr("1", context), context));
    CHECK(right.conditions.empty());
    const auto inside = expr("logical_and(relation(\"lt\",-2,x),relation(\"lt\",x,2))", context);
    CHECK(finite({equation, inside}, {x}, RootDomain::Real, context).values.size() == 2);
    CHECK(finite({equation, positive, expr("relation(\"lt\",x,1)", context)}, {x},
                 RootDomain::Real, context).values.empty());
    CHECK(finite({equation}, {x}, RootDomain::Real, context).values.size() == 2);
    return 0;
}

static int real_parameter_fibres() {
    Context setup;
    const auto x = expr("x", setup), y = expr("y", setup), a = expr("a", setup);
    Context real(system_budget(), {}, take(Assumptions::create({{a, Property::Real}}, setup)));
    const auto scalar = take(equation(expr("(a-2)*x^2-2*a*x+a+2", setup), x, RootDomain::Real, {}, real));
    const auto *roots = std::get_if<std::vector<SolutionPoint>>(&scalar.solutions);
    CHECK(roots && scalar.conditions.empty());
    ParametricSystemSolutions cases;
    for (const auto &root : *roots) {
        CHECK(root.multiplicity == 1);
        cases.cases.push_back({root.conditions, {{root.value}}});
    }
    for (int n : {2, 4}) {
        const auto rows = specialize(cases, take(rule(a, take(integer(n, setup)), setup)), setup);
        CHECK(rows && roots_match(*rows, n == 2 ? std::vector<int>{1} : std::vector<int>{1, 3}, setup));
    }
    const auto repeated = take(equation(expr("x^2-a", setup), x, RootDomain::Real, {}, real));
    roots = std::get_if<std::vector<SolutionPoint>>(&repeated.solutions);
    CHECK(roots && std::any_of(roots->begin(), roots->end(), [](const auto &root) {
        return root.multiplicity == 2 && !root.conditions.empty();
    }));
    const auto family = take(polynomial_system({expr("x*y-a", setup), expr("x+y-4", setup),
        expr("membership(a,number_domain(\"R\"))", setup)}, {x, y}, RootDomain::Real, setup));
    CHECK(family && family->values.empty());
    for (int n : {3, 4, 5}) {
        const auto rows = specialize({family->components}, take(rule(a, take(integer(n, setup)), setup)), setup);
        CHECK(rows && rows->size() == static_cast<std::size_t>(5 - n));
        for (const auto &row : *rows) {
            CHECK(equal(take(add(row[0], row[1], setup)), expr("4", setup), setup));
            CHECK(equal(take(multiply(row[0], row[1], setup)), take(integer(n, setup)), setup));
        }
    }
    return 0;
}

static int real_triangular_rows() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto line = take(polynomial_system({expr("exp(y)*(x*exp(-y))", context)}, {x, y}, RootDomain::Real, context));
    CHECK(line && line->components.size() == 1 && line->components[0].values.size() == 1);
    const auto &row = line->components[0].values[0];
    CHECK(equal(row[0], expr("0", context), context) && same_structure(row[1], y));
    const auto positive = expr("relation(\"gt\",x,0)", context);
    const auto decay = finite({expr("4*exp(-3*x)-1", context), expr("16*exp(-x*y)-1", context), positive},
        {x, y}, RootDomain::Real, context);
    CHECK(decay.values.size() == 1 && equal(decay.values[0][1], expr("6", context), context));
    const auto graph = finite({expr("y-pi*x^2", context), expr("x^2-2", context), positive},
        {x, y}, RootDomain::Real, context);
    CHECK(graph.values.size() == 1 && equal(graph.values[0][1], expr("2*pi", context), context));
    CHECK(!take(polynomial_system({expr("sin(x)", context)}, {x, y}, RootDomain::Real, context)));
    const auto locus = take(polynomial_system({expr("abs(2*x)-4*abs(x-3)", context)}, {x}, RootDomain::Complex, context));
    CHECK(locus && locus->components.size() == 1 && locus->components.front().values.size() == 1);
    CHECK(same_structure(locus->components.front().values.front().front(), x));
    const auto on_circle = specialize({locus->components}, take(rule(x, expr("6", context), context)), context);
    const auto center = specialize({locus->components}, take(rule(x, expr("4", context), context)), context);
    CHECK(on_circle && on_circle->size() == 1 && center && center->empty());
    return 0;
}

static int components() {
    Context context;
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const auto zero = expr("0", context), one = expr("1", context);
    const auto axes = take(polynomial_system({expr("x*y", context)}, {x, y}, RootDomain::Real, context));
    CHECK(axes && axes->values.empty() && axes->conditions.empty() && axes->components.size() == 1);
    bool horizontal = false, vertical = false;
    for (const auto &row : axes->components.front().values) {
        horizontal |= same_structure(row[0], x) && equal(row[1], zero, context);
        vertical |= same_structure(row[1], y) && equal(row[0], zero, context);
    }
    CHECK(horizontal && vertical && axes->components.front().conditions.empty());

    const auto hyperbola = expr("x*y-1", context);
    const auto real = take(polynomial_system({hyperbola}, {x, y}, RootDomain::Real, context));
    const auto complex = take(parametric_system({hyperbola}, {x, y}, {}, context));
    const auto punctured = take(polynomial_system({expr("(x*y-1)/(x-2)", context)},
        {x, y}, RootDomain::Real, context));
    CHECK(real && complex && punctured && real->values.empty() && punctured->values.empty());
    for (const auto *cases : {&real->components, &complex->cases, &punctured->components}) {
        CHECK(cases->size() == 1 && cases->front().values.size() == 1);
        const auto &row = cases->front().values.front();
        const bool free_x = same_structure(row[0], x);
        CHECK(free_x || same_structure(row[1], y));
        const auto parameter = free_x ? x : y;
        for (int n : {0, 1, 2, -3}) {
            const auto replacement = take(rule(parameter, take(integer(n, context)), context));
            bool accepted = true;
            for (const auto &guard : cases->front().conditions) {
                const auto bound = take(semantics::substitute(guard, replacement, context));
                const auto verdict = resolved(semantics::query(bound, context), context);
                CHECK(verdict != Verdict::Undetermined);
                if (verdict == Verdict::Disproven) accepted = false;
            }
            CHECK(accepted == (n != 0 && !(cases == &punctured->components && n == 2 && free_x)));
            if (accepted) {
                auto fixed = take(substitute(row[free_x ? 1 : 0], replacement, context));
                CHECK(equal(fixed, take(divide(one, take(integer(n, context)), context)), context));
            }
        }
    }

    const auto lines = take(parametric_system({expr("x^2+y^2", context)}, {x, y}, {}, context));
    CHECK(lines && lines->cases.size() == 1 && lines->cases.front().conditions.empty());
    CHECK(lines->cases.front().values.size() == 2);
    const auto imaginary = expr("complex(0,1)", context);
    bool plus = false, minus = false;
    for (const auto &row : lines->cases.front().values) {
        CHECK(same_structure(row[0], x) || same_structure(row[1], y));
        const auto a = take(substitute(row[0], take(rule(y, one, context)), context));
        const auto b = take(substitute(row[1], take(rule(x, one, context)), context));
        const auto slope = same_structure(a, x) ? b : take(divide(one, a, context));
        plus |= equal(slope, imaginary, context);
        minus |= equal(slope, take(negate(imaginary, context)), context);
    }
    CHECK(plus && minus);

    const auto cone = take(polynomial_system({expr("x^2-y^2", context), expr("x^2-z^2", context)},
        {x, y, z}, RootDomain::Real, context));
    CHECK(cone && cone->values.empty() && cone->components.size() == 1 && cone->conditions.empty());
    CHECK(cone->components.front().conditions.empty() && cone->components.front().values.size() == 4);
    unsigned signs = 0;
    for (const auto &row : cone->components.front().values) {
        CHECK(same_structure(row[0], x) || same_structure(row[1], y) || same_structure(row[2], z));
        const auto opposite = take(negate(row[0], context));
        CHECK(equal(row[1], row[0], context) || equal(row[1], opposite, context));
        CHECK(equal(row[2], row[0], context) || equal(row[2], opposite, context));
        const unsigned index = 2 * equal(row[1], opposite, context) + equal(row[2], opposite, context);
        signs |= 1u << index;
    }
    CHECK(signs == 15u);
    return 0;
}

static int original_poles() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context);
    const std::vector<Expression> rational{expr("x/(x-1)-2", context)};
    const auto single = finite(rational, {x}, RootDomain::Complex, context);
    CHECK(single.values.size() == 1 && equal(single.values[0][0], expr("2", context), context));
    CHECK(certify(rational, {x}, single, RootDomain::Complex, context) == 0);
    const auto empty = finite({expr("(x-1)/(x-1)", context), expr("y-x", context)},
        {x, y}, RootDomain::Complex, context);
    CHECK(empty.values.empty() && empty.conditions.empty());
    const std::vector<Expression> cancelled{expr("(x^2-1)/(x-1)", context), expr("y-x", context)};
    const auto filtered = finite(cancelled, {x, y}, RootDomain::Real, context);
    CHECK(filtered.values.size() == 1 && equal(filtered.values[0][0], expr("-1", context), context));
    CHECK(certify(cancelled, {x, y}, filtered, RootDomain::Real, context) == 0);
    const std::vector<Expression> nested{expr("x/(1/y)-2", context), expr("y-1", context)};
    const auto reciprocal = finite(nested, {x, y}, RootDomain::Complex, context);
    CHECK(reciprocal.values.size() == 1);
    CHECK(equal(reciprocal.values[0][0], expr("2", context), context));
    CHECK(certify(nested, {x, y}, reciprocal, RootDomain::Complex, context) == 0);
    CHECK(finite({expr("(1/x)^0-1", context), x}, {x}, RootDomain::Real, context).values.empty());
    CHECK(finite({expr("(x/y)-1", context), x, y}, {x, y}, RootDomain::Complex, context).values.empty());
    return 0;
}

static int symbolic_coefficients() {
    Context setup(system_budget());
    const auto x = expr("x", setup), a = expr("a", setup);
    const std::vector<Expression> monic{expr("x+a", setup)};
    const auto linear = finite(monic, {x}, RootDomain::Complex, setup);
    CHECK(linear.values.size() == 1 && linear.conditions.empty());
    CHECK(equal(linear.values[0][0], expr("-a", setup), setup));
    CHECK(certify(monic, {x}, linear, RootDomain::Complex, setup) == 0);
    const std::vector<Expression> generic{expr("a*x+b", setup)};
    const auto conditional = finite(generic, {x}, RootDomain::Complex, setup);
    CHECK(conditional.values.size() == 1 && !conditional.conditions.empty());
    CHECK(certify(generic, {x}, conditional, RootDomain::Complex, setup) == 0);
    bool excludes_zero = false;
    for (const auto &condition : conditional.conditions)
        excludes_zero |= condition.property == Property::Nonzero && condition.truth && same_structure(condition.subject, a);
    CHECK(excludes_zero);
    const std::vector<Expression> parameter_pole{expr("x/a-1", setup)};
    const auto conditional_pole = finite(parameter_pole, {x}, RootDomain::Complex, setup);
    CHECK(conditional_pole.values.size() == 1 && !conditional_pole.conditions.empty());
    CHECK(certify(parameter_pole, {x}, conditional_pole, RootDomain::Complex, setup) == 0);
    auto positive = take(Assumptions::create({{a, Property::Positive}}, setup));
    Context context(system_budget(), {}, positive);
    const auto known_linear = finite(generic, {x}, RootDomain::Complex, context);
    CHECK(known_linear.values.size() == 1 && known_linear.conditions.empty());
    CHECK(certify(generic, {x}, known_linear, RootDomain::Complex, context) == 0);
    const std::vector<Expression> quadratic{expr("x^2-a", setup)};
    const auto roots = finite(quadratic, {x}, RootDomain::Real, context);
    CHECK(roots.values.size() == 2 && roots.conditions.empty());
    CHECK(certify(quadratic, {x}, roots, RootDomain::Real, context) == 0);
    const std::vector<Expression> repeated{expr("a*x^2", setup)};
    const auto double_root = finite(repeated, {x}, RootDomain::Complex, context);
    CHECK(double_root.values.size() == 1 && double_root.conditions.empty());
    CHECK(equal(double_root.values[0][0], expr("0", setup), context));
    CHECK(certify(repeated, {x}, double_root, RootDomain::Complex, context) == 0);
    const std::vector<Expression> shifted{expr("x^2+2*a*x+a^2", setup)};
    const auto shifted_root = finite(shifted, {x}, RootDomain::Complex, setup);
    CHECK(shifted_root.values.size() == 1 && shifted_root.conditions.empty());
    CHECK(equal(shifted_root.values[0][0], expr("-a", setup), setup));
    CHECK(certify(shifted, {x}, shifted_root, RootDomain::Complex, setup) == 0);
    CHECK(!take(polynomial_system({expr("a*x^3+1", setup)}, {x}, RootDomain::Complex, setup)));
    auto zero = take(Assumptions::create({{a, Property::Nonzero, false}}, setup));
    Context degenerate(system_budget(), {}, zero);
    for (const auto domain : {RootDomain::Real, RootDomain::Complex}) {
        const auto all = take(polynomial_system(repeated, {x}, domain, degenerate));
        CHECK(all && all->conditions.empty() && all->values.empty() && all->components.size() == 1);
        const auto &line = all->components.front();
        CHECK(line.conditions.empty() && line.values.size() == 1 && line.values.front().size() == 1);
        CHECK(same_structure(line.values.front().front(), x));
    }
    const auto dropped_degree = finite({expr("a*x^2+x-2", setup)}, {x}, RootDomain::Complex, degenerate);
    CHECK(dropped_degree.values.size() == 1 && equal(dropped_degree.values[0][0], expr("2", setup), degenerate));
    return 0;
}

static int algebraic_systems() {
    struct Fixture { const char *first; const char *second; std::size_t complex_count; std::size_t real_count; };
    const Fixture fixtures[] = {
        {"y^5-y-1", "x-y", 5, 1},
        {"y^3-2", "x^2-y", 6, 2},
        {"y^3-2", "x^2-y^2", 6, 2},
        {"y^3-2", "(x^2-y^2)/(x+y)", 3, 1},
        {"y^3-2", "y*x-1", 3, 1},
        {"x^2-2", "y^2-3", 4, 4},
        {"x^2+1", "y-x", 2, 0},
        {"(y^3-2)/(y^3-2)", "x-y", 0, 0}
    };
    for (const auto &fixture : fixtures) {
        Context setup;
        const auto x = expr("x", setup), y = expr("y", setup);
        const std::vector<Expression> equations{expr(fixture.first, setup), expr(fixture.second, setup)};
        for (const auto domain : {RootDomain::Real, RootDomain::Complex}) {
            Context context(system_budget());
            const auto solutions = finite(equations, {x, y}, domain, context);
            CHECK(solutions.conditions.empty());
            CHECK(solutions.values.size() == (domain == RootDomain::Real ? fixture.real_count : fixture.complex_count));
            if (fixture.complex_count == 5)
                CHECK(solutions.values.front()[1].kind() == ExpressionKind::AlgebraicRoot);
            CHECK(certify(equations, {x, y}, solutions, domain, context) == 0);
        }
    }
    Context setup;
    const auto x = expr("x", setup), y = expr("y", setup);
    const std::vector<Expression> circle{expr("x^2+y^2-1", setup), expr("x-y", setup)};
    Context intersection(system_budget());
    const auto points = finite(circle, {x, y}, RootDomain::Real, intersection);
    CHECK(points.conditions.empty() && points.values.size() == 2);
    CHECK(certify(circle, {x, y}, points, RootDomain::Real, setup) == 0);
    const auto zero = expr("0", setup);
    for (const auto &point : points.values) {
        const auto negative = take(numeric_compare(point[0], zero, intersection)) < 0;
        for (const auto &coordinate : point) {
            CHECK(coordinate.kind() == ExpressionKind::AlgebraicRoot);
            CHECK(take(display(coordinate, intersection)) == (negative ? "((-sqrt(2))/2)" : "(sqrt(2)/2)"));
        }
    }
    const std::vector<Expression> holes{expr("(y^6-4)/(y^3-2)", setup), expr("x-y", setup)};
    Context context(system_budget());
    const auto filtered = finite(holes, {x, y}, RootDomain::Complex, context);
    CHECK(filtered.values.size() == 3 && filtered.conditions.empty());
    CHECK(certify(holes, {x, y}, filtered, RootDomain::Complex, context) == 0);
    return 0;
}

static int cyclic_components() {
    Context context(system_budget());
    const std::vector<Expression> variables{expr("x", context), expr("y", context), expr("z", context), expr("w", context)};
    const std::vector<Expression> equations{expr("x+y+z+w", context), expr("x*y+y*z+z*w+w*x", context),
        expr("x*y*z+y*z*w+z*w*x+w*x*y", context), expr("x*y*z*w-1", context)};
    const auto result = take(polynomial_system(equations, variables, RootDomain::Complex, context));
    CHECK(result && result->values.empty() && result->conditions.empty());
    for (int product : {-1, 1, 2}) {
        const auto half = take(divide(take(integer(product, context)), expr("2", context), context));
        const std::vector<Expression> point{expr("-2", context), take(negate(half, context)), expr("2", context), half};
        std::vector<Rule> bindings;
        for (std::size_t i = 0; i < variables.size(); ++i)
            bindings.push_back(take(rule(variables[i], point[i], context)));
        bool found = false;
        for (const auto &item : result->components) {
            bool accepted = true;
            for (const auto &guard : item.conditions) {
                const auto fixed = take(semantics::substitute(guard, bindings, context));
                const auto proof = take(semantics::query(fixed, context));
                CHECK(proof.conditions().empty() && proof.verdict() != Verdict::Undetermined);
                accepted &= proof.verdict() == Verdict::Proven;
            }
            if (!accepted) continue;
            for (const auto &row : item.values) {
                bool matches = true;
                for (std::size_t i = 0; i < variables.size(); ++i)
                    matches &= equal(take(substitute(row[i], bindings, context)), point[i], context);
                found |= matches;
            }
        }
        CHECK(found == (product != 2));
    }
    return 0;
}

static int triangular_systems() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const std::vector<Expression> equations{expr("x^2+3-2*x-4*y", context), expr("y^2-2-x-2*y", context)};
    const std::vector<Expression> triangular{expr("y^4-4*y^3-2*y^2+8*y+11", context), expr("x-y^2+2*y+2", context)};
    for (const auto domain : {RootDomain::Real, RootDomain::Complex}) {
        const auto roots = finite(equations, {x, y}, domain, context);
        CHECK(roots.conditions.empty() && roots.values.size() == (domain == RootDomain::Real ? 2u : 4u));
        for (std::size_t i = 0; i < roots.values.size(); ++i) {
            const auto &point = roots.values[i];
            const std::vector<Rule> rules{take(rule(x, point[0], context)), take(rule(y, point[1], context))};
            for (const auto &row : triangular)
                CHECK(equal(take(substitute(row, rules, context)), expr("0", context), context));
            for (std::size_t j = 0; j < i; ++j)
                CHECK(resolved(semantics::equivalent(point[1], roots.values[j][1], context), context) == Verdict::Disproven);
        }
    }
    const std::vector<Expression> eco{expr("(x+x*y)*z-1", context), expr("y*z-2", context), expr("1+x+y", context)};
    const auto points = finite(eco, {x, y, z}, RootDomain::Complex, context);
    CHECK(points.conditions.empty() && points.values.size() == 2);
    CHECK(certify(eco, {x, y, z}, points, RootDomain::Complex, context) == 0);
    for (const auto &point : points.values) {
        const bool first = equal(point[0], expr("-1/2", context), context);
        CHECK(first || equal(point[0], expr("1", context), context));
        CHECK(equal(point[1], expr(first ? "-1/2" : "-2", context), context));
        CHECK(equal(point[2], expr(first ? "-4" : "-1", context), context));
    }
    return 0;
}

static int separating_coordinate() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context);
    const auto zero = expr("0", context), one = expr("1", context);
    for (const bool collision : {false, true}) {
        // With x=1, y=-1 the shear y+2*x collides with (0,1).
        const std::vector<Expression> equations{expr("x^2-x", context),
            expr(collision ? "x*(y+1)" : "x*(y-1)", context),
            expr(collision ? "(y^2-1)*(y^2-2)" : "(y-1)*(y^2-2)", context)};
        auto result = finite(equations, {x, y}, RootDomain::Complex, context);
        CHECK(result.conditions.empty() && result.values.size() == (collision ? 5u : 4u));
        unsigned seen = 0;
        for (const auto &row : result.values) {
            if (equal(row[0], one, context)) {
                CHECK(equal(row[1], expr(collision ? "-1" : "1", context), context));
                seen |= 1;
            } else {
                CHECK(equal(row[0], zero, context));
                const auto value = take(semantics::formal_simplify(row[1], context)).expression();
                if (equal(value, one, context)) seen |= 2;
                else if (equal(value, expr("-1", context), context)) seen |= 4;
                else {
                    CHECK(equal(take(multiply(value, value, context)), expr("2", context), context));
                    seen |= take(numeric_compare(value, zero, context)) < 0 ? 8 : 16;
                }
            }
        }
        CHECK(seen == (collision ? 31u : 27u));
    }
    return 0;
}

static int projection_fibres() {
    Context setup(system_budget());
    const auto x = expr("x", setup), y = expr("y", setup);
    std::vector<Expression> equations{expr("x^2-x-1", setup), expr("y^2-3*y+1", setup)};
    Context cancelled;
    cancelled.cancel();
    const auto stopped = polynomial_system(equations, {x, y}, RootDomain::Complex, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);

    // x+y takes only three values on the four points of the original grid.
    for (const bool sheared : {false, true}) {
        if (sheared) equations.front() = expr("(x+y/2)^2-(x+y/2)-1", setup);
        Context context(system_budget());
        const auto points = finite(equations, {x, y}, RootDomain::Complex, context);
        CHECK(points.conditions.empty() && points.values.size() == 4);
        CHECK(certify_rows(equations, {x, y}, points, RootDomain::Complex, setup) == 0);
        unsigned seen = 0;
        for (const auto &point : points.values) {
            const auto a = sheared ? take(add(point[0], take(divide(point[1], expr("2", setup), setup)), setup))
                                   : point[0];
            const auto b = take(subtract(point[1], expr("1", setup), setup));
            const auto right = resolved(semantics::query(a, Property::Positive, setup), setup);
            const auto upper = resolved(semantics::query(b, Property::Positive, setup), setup);
            CHECK(right != Verdict::Undetermined && upper != Verdict::Undetermined);
            seen |= 1u << (2 * (right == Verdict::Proven) + (upper == Verdict::Proven));
        }
        CHECK(seen == 15u);
        if (!sheared) {
            auto budget = system_budget();
            budget.max_steps = context.steps_used() / 2;
            Context limited(budget);
            const auto exhausted = polynomial_system(equations, {x, y}, RootDomain::Complex, limited);
            CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
        }
    }

    // The first word prime divides the denominator of this invertible
    // change of coordinates. Recover the complete grid in (u,v).
    const std::vector<Expression> grid{expr("(x+y/1073741827)*(x+y/1073741827-1)", setup),
        expr("(y-2*x)*(y-2*x-1)", setup)};
    const auto solutions = finite(grid, {x, y}, RootDomain::Complex, setup);
    CHECK(solutions.conditions.empty() && solutions.values.size() == 4);
    const auto denominator = expr("1073741827", setup);
    const auto zero = expr("0", setup), one = expr("1", setup);
    unsigned covered = 0;
    for (const auto &point : solutions.values) {
        const auto u = take(add(point[0], take(divide(point[1], denominator, setup)), setup));
        const auto v = take(subtract(point[1], take(add(point[0], point[0], setup)), setup));
        CHECK(equal(u, zero, setup) || equal(u, one, setup));
        CHECK(equal(v, zero, setup) || equal(v, one, setup));
        covered |= 1u << (2 * equal(u, one, setup) + equal(v, one, setup));
    }
    CHECK(covered == 15u);
    return 0;
}

static int scaled_fibres() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context);
    const std::vector<Expression> equations{expr("x*y-4", context), expr("(y-x)*(y-4*x)", context)};
    const auto points = finite(equations, {x, y}, RootDomain::Complex, context);
    CHECK(points.conditions.empty() && points.values.size() == 4);
    CHECK(certify(equations, {x, y}, points, RootDomain::Complex, context) == 0);
    // A zero product admits the origin, which lies outside the chart.
    const auto origin = finite({expr("x*y", context), expr("y-x", context)}, {x, y}, RootDomain::Complex, context);
    CHECK(origin.values.size() == 1);
    for (const auto &value : origin.values.front()) CHECK(equal(value, expr("0", context), context));
    return 0;
}

static int permutation_fibres() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    // Every coordinate satisfies the same quadratic. Its two roots can
    // occupy blocks of different sizes or coalesce on the diagonal.
    for (bool repeated : {false, true}) {
        const std::vector<Expression> equations{
            expr(repeated ? "x^2" : "x^2-1", context), expr(repeated ? "y^2" : "y^2-1", context),
            expr(repeated ? "z^2" : "z^2-1", context)};
        const auto result = finite(equations, {x, y, z}, RootDomain::Complex, context);
        CHECK(result.values.size() == (repeated ? 1u : 8u));
        CHECK(certify(equations, {x, y, z}, result, RootDomain::Complex, context) == 0);
    }
    // The local algebra at the origin needs two generators.
    for (const bool origin_only : {false, true}) {
        const std::vector<Expression> inputs{expr("x^2", context), expr("x*y", context),
            expr(origin_only ? "y^2" : "y^2*(y^2-2)", context)};
        const auto result = finite(inputs, {x, y}, RootDomain::Complex, context);
        CHECK(result.conditions.empty() && result.values.size() == (origin_only ? 1u : 3u));
        CHECK(certify(inputs, {x, y}, result, RootDomain::Complex, context) == 0);
    }
    return 0;
}

static int specialized_fibres() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context);
    // The linear row vanishes on both sheets over y^2=2. The quadratic
    // still has two roots there, even when the other sheets are poles.
    for (const bool punctured : {false, true}) {
        const std::vector<Expression> equations{
            expr("x*(x-1)", context),
            expr(punctured ? "x*(y^2-2)/(y^2-3)" : "x*(y^2-2)", context),
            expr("(y^2-2)*(y^2-3)", context)};
        const auto points = finite(equations, {x, y}, RootDomain::Real, context);
        CHECK(points.conditions.empty() && points.values.size() == (punctured ? 4u : 6u));
        CHECK(certify(equations, {x, y}, points, RootDomain::Real, context) == 0);
        unsigned fibres = 0;
        for (const auto &point : points.values) {
            const auto y2 = take(multiply(point[1], point[1], context));
            const unsigned sheet = equal(y2, expr("2", context), context) ? 0u : 4u;
            const unsigned sign = take(numeric_compare(point[1], expr("0", context), context)) > 0 ? 2u : 0u;
            const unsigned root = equal(point[0], expr("1", context), context) ? 1u : 0u;
            fibres |= 1u << (sheet + sign + root);
        }
        CHECK(fibres == (punctured ? 0x0fu : 0x5fu));
    }
    const auto t = expr("t", context), one = expr("1", context);
    const std::vector<Expression> equations{expr("(t-1)*(t^2+3*t+1)", context),
        expr("(t^2+3*t+1)*x^2+x-1", context)};
    const auto points = finite(equations, {x, t}, RootDomain::Complex, context);
    CHECK(points.conditions.empty() && points.values.size() == 4);
    CHECK(certify_rows(equations, {x, t}, points, RootDomain::Complex, context) == 0);
    unsigned seen = 0;
    for (const auto &point : points.values) {
        const bool quadratic = equal(point[1], one, context);
        if (!quadratic) CHECK(equal(point[0], one, context));
        const auto offset = quadratic ? point[0] : take(add(point[1], one, context));
        const auto negative = resolved(semantics::query(offset, Property::Negative, context), context);
        CHECK(negative != Verdict::Undetermined);
        seen |= (negative == Verdict::Proven ? 1u : 2u) << (quadratic ? 0 : 2);
    }
    CHECK(seen == 15u);
    return 0;
}

static int coordinate_eliminants() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context), z = expr("z", context);
    const auto zero = expr("0", context);
    // Both quadratics acquire an irrational coefficient after binding z.
    // Each retained coordinate satisfies t^4 = 2; the pole excludes equal signs.
    std::vector<Expression> equations{expr("x^2+z^3-3*z", context), expr("y^2-z", context), expr("z^2-2", context)};
    for (const bool punctured : {false, true}) {
        if (punctured) equations.front() = expr("(x^2-z)/(x-y)", context);
        const auto roots = finite(equations, {x, y, z}, RootDomain::Real, context);
        CHECK(roots.conditions.empty() && roots.values.size() == (punctured ? 2u : 4u));
        CHECK(certify(equations, {x, y, z}, roots, RootDomain::Real, context) == 0);
        unsigned signs = 0;
        for (const auto &point : roots.values) {
            CHECK(take(numeric_compare(point[2], zero, context)) > 0);
            const unsigned index = 2 * (take(numeric_compare(point[0], zero, context)) > 0) +
                (take(numeric_compare(point[1], zero, context)) > 0);
            signs |= 1u << index;
        }
        CHECK(signs == (punctured ? 6u : 15u));
    }
    return 0;
}

static int guarded_points() {
    Context context(system_budget());
    const auto x = expr("x", context), a = expr("a", context);
    for (const bool pole : {true, false}) {
        const auto domain = pole ? RootDomain::Complex : RootDomain::Real;
        std::vector<Expression> equations{expr(pole ? "x*(x-1)/(x-a)" : "x^2-1", context)};
        if (!pole) equations.push_back(expr("relation(\"gt\",x,a)", context));
        const auto family = take(polynomial_system(equations, {x}, domain, context));
        CHECK(family && family->conditions.empty() && family->values.empty());
        const auto result = take(finite_system(equations, {x}, true, {}, context));
        const auto *points = std::get_if<FiniteSystemSolutions>(&result);
        CHECK(points && points->conditions.empty());
        for (int parameter : {-2, -1, 0, 1, 2}) {
            std::vector<int> expected;
            if (pole) {
                if (parameter != 0) expected.push_back(0);
                if (parameter != 1) expected.push_back(1);
            } else {
                if (parameter < -1) expected.push_back(-1);
                if (parameter < 1) expected.push_back(1);
            }
            const auto replace = take(rule(a, take(integer(parameter, context)), context));
            for (const auto *cases : {&family->components, &points->cases}) {
                const auto selected = specialize({*cases}, replace, context);
                CHECK(selected && roots_match(*selected, expected, context));
            }
            auto fixed = equations;
            for (auto &equation : fixed) equation = take(substitute(equation, replace, context));
            const auto direct = finite(fixed, {x}, domain, context);
            CHECK(direct.conditions.empty() && roots_match(direct.values, expected, context));
        }
    }
    return 0;
}

static int joint_guards() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context), a = expr("a", context);
    const auto diagonal = take(polynomial_system({expr("x*(x-1)/(x-a)", context),
        expr("(y-x)/(y-a)", context)}, {x, y}, RootDomain::Complex, context));
    CHECK(diagonal && diagonal->values.empty() && diagonal->conditions.empty() && diagonal->components.size() == 2);
    for (const auto &branch : diagonal->components) {
        CHECK(branch.conditions.size() == 1 && branch.values.size() == 1);
        CHECK(branch.values[0].size() == 2 && equal(branch.values[0][0], branch.values[0][1], context));
    }
    for (int value : {0, 1}) {
        const auto rows = specialize({diagonal->components}, take(rule(a, take(integer(value, context)), context)), context);
        CHECK(rows && rows->size() == 1 && equal(rows->front()[0], take(integer(1 - value, context)), context));
    }
    const auto strict = take(polynomial_system({expr("x-a", context), expr("relation(\"gt\",x,a)", context)},
        {x}, RootDomain::Complex, context));
    CHECK(strict && strict->conditions.empty() && strict->values.empty());
    const auto selected = specialize({strict->components}, take(rule(a, expr("1", context), context)), context);
    CHECK(selected && selected->empty());
    return 0;
}

static int finite_systems() {
    Context context(system_budget());
    const auto x = expr("x", context), y = expr("y", context), a = expr("a", context);
    const auto one = expr("1", context), minus_one = expr("-1", context);
    const std::vector<Expression> equations{expr("x^2-1", context), expr("y-1", context)};
    const semantics::Condition distinct{expr("x-y", context), Property::Nonzero};
    const semantics::Condition premise{a, Property::Nonzero};
    const auto filtered = take(finite_system(equations, {x, y}, true, {distinct, premise}, context));
    const auto *points = std::get_if<FiniteSystemSolutions>(&filtered);
    CHECK(points && points->cases.size() == 1 && points->conditions.size() == 1);
    CHECK(points->conditions.front().property == Property::Nonzero &&
          same_structure(points->conditions.front().subject, a));
    const auto &branch = points->cases.front();
    CHECK(branch.conditions.empty() && branch.values.size() == 1);
    CHECK(equal(branch.values.front()[0], minus_one, context) && equal(branch.values.front()[1], one, context));

    const auto empty = take(finite_system({x}, {x}, false, {{x, Property::Nonzero}, premise}, context));
    points = std::get_if<FiniteSystemSolutions>(&empty);
    CHECK(points && points->cases.empty() && points->conditions.size() == 1);
    CHECK(same_structure(points->conditions.front().subject, a));

    const auto guarded = take(finite_system({expr("x-a", context)}, {x}, false, {{x, Property::Positive}}, context));
    points = std::get_if<FiniteSystemSolutions>(&guarded);
    CHECK(points && points->conditions.empty() && points->cases.size() == 1);
    CHECK(points->cases.front().conditions.size() == 1 && points->cases.front().values.size() == 1);
    const auto &positive = points->cases.front().conditions.front();
    CHECK(positive.property == Property::Positive && positive.truth && equal(positive.subject, a, context));

    const auto axes = take(finite_system({expr("x*y", context)}, {x, y}, false,
        {{x, Property::Nonzero}, {y, Property::Nonzero}}, context));
    points = std::get_if<FiniteSystemSolutions>(&axes);
    CHECK(points && points->cases.empty());

    const std::vector<Expression> symbolic{expr("a*x+1", context), expr("y-1", context)};
    Context polynomial_only(system_budget());
    const auto strict = take(finite_system(symbolic, {x, y}, true, {}, polynomial_only));
    const auto *unresolved = std::get_if<FiniteSystemIssue>(&strict);
    CHECK(unresolved && *unresolved == FiniteSystemIssue::Unresolved);
    const auto fallback = take(finite_system(symbolic, {x, y}, false, {}, context));
    points = std::get_if<FiniteSystemSolutions>(&fallback);
    CHECK(points && points->conditions.empty() && points->cases.size() == 1);
    const auto &regular = points->cases.front();
    CHECK(regular.values.size() == 1 && regular.conditions.size() == 1);
    CHECK(regular.conditions.front().property == Property::Nonzero && regular.conditions.front().truth &&
          same_structure(regular.conditions.front().subject, a));
    Context regular_context(system_budget(), {}, take(Assumptions::create(regular.conditions, context)));
    CHECK(equal(regular.values.front()[0], expr("-1/a", context), regular_context));
    CHECK(equal(regular.values.front()[1], one, context));

    const auto issue = [&](const std::vector<Expression> &inputs, FiniteSystemIssue expected) {
        const auto result = take(finite_system(inputs, {x, y}, false, {}, context));
        const auto *reason = std::get_if<FiniteSystemIssue>(&result);
        return reason && *reason == expected;
    };
    CHECK(issue({expr("x*y-1", context)}, FiniteSystemIssue::ParametricComponents));
    CHECK(issue({expr("a*x", context), expr("y-1", context)}, FiniteSystemIssue::FreeCoordinate));
    CHECK(issue({symbolic.front(), symbolic.back(), expr("relation(\"gt\",x,0)", context)},
                FiniteSystemIssue::Unresolved));

    auto budget = system_budget();
    budget.max_steps = polynomial_only.steps_used();
    Context limited(budget);
    const auto exhausted = finite_system(symbolic, {x, y}, false, {}, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return 0;
}

static int scoped_parametric_cases() {
    Context setup;
    const auto x = expr("x", setup), zero = expr("0", setup), one = expr("1", setup), two = expr("2", setup);
    const auto domain = take(sets::interval(zero, one, true, true, setup));
    const auto wider = take(sets::interval(zero, two, true, true, setup));
    const auto entire = take(sets::interval(take(infinity(InfinitySign::Negative, setup)),
        take(infinity(InfinitySign::Positive, setup)), false, false, setup));
    const semantics::Condition bounded{x, Property::Bounded, true, semantics::FunctionalScope{x, domain}};
    const semantics::Condition unbounded{x, Property::Bounded, true, semantics::FunctionalScope{x, entire}};
    ParametricSystemSolutions ranges{{{{bounded}, {{one}}}, {{unbounded}, {{two}}}}};
    const auto selected = take(select_parametric_cases(ranges, setup));
    CHECK(selected && selected->size() == 1 && same_structure(selected->front().front(), one));

    const semantics::Condition not_increasing{
        one, Property::Increasing, false, semantics::FunctionalScope{x, domain}};
    ParametricSystemSolutions negative{{{{not_increasing}, {{two}}}}};
    const auto negated = take(select_parametric_cases(negative, setup));
    CHECK(negated && negated->size() == 1 && same_structure(negated->front().front(), two));

    const auto function = take(symbolic_function("f", 1, setup));
    const auto fx = take(apply(function, {x}, setup));
    const semantics::Condition continuous{fx, Property::Continuous, true, semantics::FunctionalScope{x, domain}};
    ParametricSystemSolutions unknown{{{{continuous}, {{one}}}}};
    CHECK(!take(select_parametric_cases(unknown, setup)));
    const auto assumptions = take(Assumptions::create({continuous}, setup));
    Context declared({}, {}, assumptions);
    const auto known = take(select_parametric_cases(unknown, declared));
    CHECK(known && known->size() == 1);
    unknown.cases.front().conditions.front().scope->interval = wider;
    CHECK(!take(select_parametric_cases(unknown, declared)));

    Budget budget;
    budget.max_output_nodes = 4;
    Context limited(budget);
    const auto exhausted = select_parametric_cases(negative, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = select_parametric_cases(ranges, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return 0;
}

static int parametric_degrees() {
    Context setup;
    const auto x = expr("x", setup), a = expr("a", setup);
    Budget budget;
    budget.max_steps = 200'000;
    Context context(budget);
    const auto linear = take(parametric_system({expr("a*x+1", setup)}, {x}, {a}, context));
    CHECK(linear);
    bool impossible = false, solved = false;
    for (const auto &branch : linear->cases) {
        if (branch.values.empty()) impossible = true;
        else {
            CHECK(branch.values.size() == 1);
            Context active(system_budget(), {}, take(Assumptions::create(branch.conditions, setup)));
            CHECK(equal(branch.values.front().front(), expr("-1/a", setup), active));
            solved = true;
        }
    }
    CHECK(impossible && solved);
    const auto proportional = take(parametric_system({expr("2*a*x-2*a", setup), expr("a*x-a", setup)},
        {x}, {a}, context));
    CHECK(proportional && proportional->cases.size() == 2);
    for (const int parameter : {0, 3}) {
        const auto binding = take(rule(a, take(integer(parameter, setup)), setup));
        auto specialized = *proportional;
        for (auto &branch : specialized.cases)
            for (auto &guard : branch.conditions)
                guard = take(semantics::substitute(guard, binding, setup));
        const auto points = take(select_parametric_cases(specialized, setup));
        CHECK(points && points->size() == 1 && points->front().size() == 1);
        CHECK(equal(points->front().front(), parameter ? expr("1", setup) : x, setup));
    }
    const auto quadratic = take(parametric_system({expr("x^2-a", setup)}, {x}, {a}, context));
    CHECK(quadratic);
    bool repeated = false, distinct = false;
    for (const auto &branch : quadratic->cases) {
        if (branch.values.size() == 1) {
            CHECK(equal(branch.values.front().front(), expr("0", setup), setup));
            repeated = true;
        } else if (branch.values.size() == 2) distinct = true;
    }
    CHECK(repeated && distinct);
    for (const bool reverse : {false, true}) {
        auto first = expr("x^2-1", setup), second = expr("x^2+x+a", setup);
        if (reverse) std::swap(first, second);
        auto joint = take(parametric_system({first, second}, {x}, {a}, context));
        CHECK(joint);
        for (int parameter : {0, -2, 1}) {
            auto specialized = *joint;
            auto replace = take(rule(a, take(integer(parameter, setup)), setup));
            bool empty_certificate = false;
            for (auto &branch : specialized.cases) {
                bool active = true;
                for (auto &guard : branch.conditions) {
                    guard = take(semantics::substitute(guard, replace, setup));
                    const auto verdict = resolved(semantics::query(guard, setup), setup);
                    CHECK(verdict != Verdict::Undetermined);
                    if (verdict == Verdict::Disproven) active = false;
                }
                if (active && branch.values.empty()) empty_certificate = true;
            }
            const auto selected = take(select_parametric_cases(specialized, setup));
            CHECK(selected && empty_certificate == (parameter == 1));
            if (parameter == 1) CHECK(selected->empty());
            else CHECK(selected->size() == 1 && equal(selected->front().front(),
                take(integer(parameter == 0 ? -1 : 1, setup)), setup));
        }
    }
    CHECK(!take(parametric_system({expr("x^4+x+a", setup)}, {x}, {a}, context)));
    for (auto [source, at_zero] : {std::pair{"x^3-a", 1u}, std::pair{"x^3+a*x+1", 3u},
                                  std::pair{"a*x^3+x^2-1", 2u}}) {
        const auto family = take(parametric_system({expr(source, setup)}, {x}, {a}, context));
        CHECK(family);
        for (int parameter : {0, 1}) {
            auto specialized = *family;
            auto replace = take(rule(a, take(integer(parameter, setup)), setup));
            for (auto &branch : specialized.cases)
                for (auto &guard : branch.conditions) guard = take(semantics::substitute(guard, replace, setup));
            const auto selected = take(select_parametric_cases(specialized, setup));
            const auto expected = parameter ? 3u : at_zero;
            CHECK(selected && selected->size() == expected);
        }
    }
    const auto cubic = expr("x^3-3*a^2*x+2*a^3", setup);
    const auto repeated_cubic = take(parametric_system({cubic}, {x}, {a}, context));
    CHECK(repeated_cubic);
    for (int parameter : {1, 0, -2}) {
        const auto replace = take(rule(a, take(integer(parameter, setup)), setup));
        const auto expected = parameter ? std::vector<int>{parameter, -2 * parameter} : std::vector<int>{0};
        const auto selected = specialize(*repeated_cubic, replace, setup);
        CHECK(selected && roots_match(*selected, expected, setup));
        const auto direct = finite({take(substitute(cubic, replace, setup))}, {x}, RootDomain::Complex, setup);
        CHECK(direct.conditions.empty() && roots_match(direct.values, expected, setup));
    }
    const auto rational = take(parametric_system({expr("x^5-x-1", setup)}, {x}, {a}, context));
    CHECK(rational && rational->cases.size() == 1 && rational->cases.front().conditions.empty());
    CHECK(rational->cases.front().values.size() == 5);
    const auto assumptions = take(Assumptions::create({{a, Property::Nonzero, false}}, setup));
    Context zero(budget, {}, assumptions);
    for (const auto source : {"a*x^2+x-2", "a*x^4+x-2"}) {
        const auto lowered = take(parametric_system({expr(source, setup)}, {x}, {a}, zero));
        CHECK(lowered && lowered->cases.size() == 1 && lowered->cases.front().values.size() == 1);
        CHECK(equal(lowered->cases.front().values.front().front(), expr("2", setup), setup));
    }
    return 0;
}

static int execution_contract() {
    Context setup;
    const auto x = expr("x", setup), y = expr("y", setup);
    const std::vector<Expression> equations{expr("x^2-1", setup), expr("y-x", setup)};
    const auto empty_equations = polynomial_system({}, {x}, RootDomain::Real, setup);
    CHECK(!empty_equations && empty_equations.error().code == ErrorCode::InvalidArgument);
    const auto empty_variables = polynomial_system(equations, {}, RootDomain::Real, setup);
    CHECK(!empty_variables && empty_variables.error().code == ErrorCode::InvalidArgument);
    const auto duplicate = polynomial_system(equations, {x, x}, RootDomain::Real, setup);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);
    const auto nonsymbol = polynomial_system(equations, {expr("1", setup)}, RootDomain::Real, setup);
    CHECK(!nonsymbol && nonsymbol.error().code == ErrorCode::InvalidArgument);
    const auto invalid_domain = polynomial_system(equations, {x, y}, static_cast<RootDomain>(-1), setup);
    CHECK(!invalid_domain && invalid_domain.error().code == ErrorCode::InvalidArgument);
    const auto predicate = take(relations::relation(RelationOp::Equal, x, expr("0", setup), setup));
    const auto proposition = polynomial_system({predicate}, {x}, RootDomain::Real, setup);
    CHECK(!proposition && proposition.error().code == ErrorCode::InvalidArgument);
    for (int limit = 0; limit < 4; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_expansion_terms = 1;
        if (limit == 3) budget.max_depth = 1;
        Context limited(budget);
        const auto result = polynomial_system(equations, {x, y}, RootDomain::Complex, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = polynomial_system(equations, {x, y}, RootDomain::Real, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = polynomial_system(equations, {x, y}, RootDomain::Real, setup);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    const auto rounded = take(subtract(take(approximate(x, 3, setup)), x, setup));
    const auto saved = rounded;
    CHECK(!take(polynomial_system({rounded}, {x}, RootDomain::Real, setup)));
    CHECK(same_structure(rounded, saved));
    CHECK(!take(polynomial_system({expr("sin(x)", setup)}, {x}, RootDomain::Complex, setup)));
    const auto before = setup.steps_used();
    CHECK(finite(equations, {x, y}, RootDomain::Real, setup).values.size() == 2);
    CHECK(setup.steps_used() > before);
    const auto after = setup.steps_used();
    CHECK(finite(equations, {x, y}, RootDomain::Real, setup).values.size() == 2);
    CHECK(setup.steps_used() > after);
    Context measured;
    CHECK(finite(equations, {x, y}, RootDomain::Real, measured).values.size() == 2);
    Budget lifetime_budget;
    lifetime_budget.max_steps = measured.steps_used();
    Context lifetime(lifetime_budget);
    CHECK(finite(equations, {x, y}, RootDomain::Real, lifetime).values.size() == 2);
    const auto exhausted = polynomial_system(equations, {x, y}, RootDomain::Real, lifetime);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    const auto assumption = take(Assumptions::create({{x, Property::Positive}}, setup));
    Context shadowed(system_budget(), {}, assumption);
    const auto unrestricted = finite(equations, {x, y}, RootDomain::Real, shadowed);
    CHECK(unrestricted.values.size() == 2 && unrestricted.conditions.empty());
    return 0;
}

int regression_test_polynomial_system(int, char **) {
    try {
        if (historical_systems() || original_poles() || symbolic_coefficients() || algebraic_systems() ||
            real_constraints() || real_parameter_fibres() || real_triangular_rows() ||
            components() || cyclic_components() || triangular_systems() ||
            separating_coordinate() || projection_fibres() || permutation_fibres() || scaled_fibres() ||
            specialized_fibres() || coordinate_eliminants() || scoped_parametric_cases() ||
            guarded_points() || joint_guards() || finite_systems() || parametric_degrees() || execution_contract()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "polynomial system failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
