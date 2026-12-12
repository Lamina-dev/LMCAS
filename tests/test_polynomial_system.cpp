#include <lmcas/polynomial_system.hpp>
#include <lmcas/parametric_system.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::solve;
using semantics::Property;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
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
static bool equal(const Expression &a, const Expression &b, Context &context) {
    return take(semantics::equivalent(a, b, context)).verdict() == Verdict::Proven;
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
    const auto zero = take(integer(0, context));
    for (const auto &point : solutions.values) {
        CHECK(point.size() == variables.size());
        std::vector<Rule> replacements;
        for (std::size_t i = 0; i < variables.size(); ++i) {
            replacements.push_back(take(rule(variables[i], point[i], context)));
            CHECK(point[i].precision() == 0);
            CHECK(take(semantics::query(point[i], Property::Finite, context)).verdict() == Verdict::Proven);
            if (domain == RootDomain::Real)
                CHECK(take(semantics::query(point[i], Property::Real, context)).verdict() == Verdict::Proven);
        }
        for (const auto &equation : equations) {
            const auto residual = take(substitute(equation, replacements, context));
            CHECK(take(semantics::query(residual, Property::Defined, context)).verdict() == Verdict::Proven);
            CHECK(equal(residual, zero, context));
        }
    }
    for (std::size_t i = 0; i < solutions.values.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            bool identical = true;
            for (std::size_t axis = 0; axis < variables.size(); ++axis)
                identical &= equal(solutions.values[i][axis], solutions.values[j][axis], context);
            CHECK(!identical);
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
                if (take(semantics::query(bound, context)).verdict() != Verdict::Proven) accepted = false;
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
    CHECK(!take(polynomial_system(repeated, {x}, RootDomain::Complex, degenerate)));
    const auto dropped_degree = finite({expr("a*x^2+x-2", setup)}, {x}, RootDomain::Complex, degenerate);
    CHECK(dropped_degree.values.size() == 1 && equal(dropped_degree.values[0][0], expr("2", setup), degenerate));
    return 0;
}

static int algebraic_systems() {
    struct Fixture { const char *first; const char *second; std::size_t complex_count; std::size_t real_count; };
    const Fixture fixtures[] = {
        {"y^5-y-1", "x-y", 5, 1},
        {"y^3-2", "x^2-y", 6, 2},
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
    const std::vector<Expression> holes{expr("(y^6-4)/(y^3-2)", setup), expr("x-y", setup)};
    Context context(system_budget());
    const auto filtered = finite(holes, {x, y}, RootDomain::Complex, context);
    CHECK(filtered.values.size() == 3 && filtered.conditions.empty());
    CHECK(certify(holes, {x, y}, filtered, RootDomain::Complex, context) == 0);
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
            CHECK(equal(branch.values.front().front(), expr("-1/a", setup), setup));
            solved = true;
        }
    }
    CHECK(impossible && solved);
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
                    if (take(semantics::query(guard, setup)).verdict() != Verdict::Proven) active = false;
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
    const auto repeated_cubic = take(parametric_system({expr("x^3-3*a^2*x+2*a^3", setup)}, {x}, {a}, context));
    CHECK(repeated_cubic);
    auto at_one = take(rule(a, expr("1", setup), setup));
    auto specialized = *repeated_cubic;
    for (auto &branch : specialized.cases)
        for (auto &guard : branch.conditions) guard = take(semantics::substitute(guard, at_one, setup));
    const auto pair = take(select_parametric_cases(specialized, setup));
    CHECK(pair && pair->size() == 2);
    for (const auto &row : *pair) {
        const auto value = take(substitute(row.front(), at_one, setup));
        CHECK(equal(value, expr("-2", setup), setup) || equal(value, expr("1", setup), setup));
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

int main() {
    try {
        if (historical_systems() || original_poles() || symbolic_coefficients() || algebraic_systems() ||
            real_constraints() || components() || scoped_parametric_cases() ||
            parametric_degrees() || execution_contract()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "polynomial system failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
