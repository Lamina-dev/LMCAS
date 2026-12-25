#include <lmcas/solve.hpp>
#include <lmcas/solution_set.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/algebraic.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>
#include <utility>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using namespace lmcas::solve;
using test::aggregate_budget;
using test::expr;
using test::take;

static PolynomialSolutions solved(const Expression &input, const Expression &variable, RootDomain domain,
                                  Context &context) {
    auto result = take(solve::polynomial(input, variable, domain, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "rational polynomial was not recognized"};
    return std::move(*result);
}
static FinitePolynomialSolutions finite(const Expression &input, const Expression &variable, RootDomain domain,
                                       Context &context) {
    auto result = solved(input, variable, domain, context);
    auto *values = std::get_if<FinitePolynomialSolutions>(&result);
    if (!values) throw Failure{ErrorCode::InternalInvariant, "expected finite polynomial roots"};
    return std::move(*values);
}
static int residual(const Expression &input, const Expression &variable, const Expression &value, Context &context) {
    auto replaced = take(substitute(input, take(rule(variable, value, context)), context));
    const auto zero = take(integer(0, context));
    CHECK(take(semantics::equivalent(replaced, zero, context)).verdict() == semantics::Verdict::Proven);
    CHECK(take(numeric_equal(take(semantics::simplify(replaced, context)).expression(), zero, context)));
    return 0;
}

static int solution_variants() {
    Context context;
    const auto x = take(symbol("x", context));
    for (const auto domain : {RootDomain::Real, RootDomain::Complex}) {
        const auto all = solved(expr("x-x", context), x, domain, context);
        CHECK(std::holds_alternative<AllPolynomialSolutions>(all));
        CHECK(std::get<AllPolynomialSolutions>(all).domain == domain);
        CHECK(std::holds_alternative<NoPolynomialSolutions>(solved(expr("7/3", context), x, domain, context)));
        const auto point = solved(expr("(a/a)*x-1", context), x, domain, context);
        const auto identity = solved(expr("(a/a-1)*x", context), x, domain, context);
        const auto empty = solved(expr("a/a", context), x, domain, context);
        CHECK(std::holds_alternative<AllPolynomialSolutions>(identity));
        CHECK(std::holds_alternative<NoPolynomialSolutions>(empty));
        const auto &roots = std::get<FinitePolynomialSolutions>(point).roots;
        CHECK(roots.size() == 1 && same_structure(roots[0].value, expr("1", context)));
        for (const auto *result : {&point, &identity, &empty}) {
            const auto &guards = conditions(*result);
            CHECK(guards.size() == 1 && guards.front().truth);
            CHECK(guards.front().property == semantics::Property::Nonzero);
            CHECK(same_structure(guards.front().subject, expr("a", context)));
        }
    }
    CHECK(std::holds_alternative<NoPolynomialSolutions>(solved(expr("x^2+1", context), x, RootDomain::Real, context)));
    for (const char *source : {"a*x-1", "a*x^3+1", "sin(x)", "1/x", "exp(1000)*x^4-1"}) {
        const auto result = take(solve::polynomial(expr(source, context), x, RootDomain::Complex, context));
        CHECK(!result);
    }
    const auto approximate_coefficient = take(add(take(power(x, expr("3", context), context)),
        take(import_binary64(-2.0, context)), context));
    CHECK(!take(solve::polynomial(approximate_coefficient, x, RootDomain::Complex, context)));
    const auto bad_variable = solve::polynomial(x, expr("1", context), RootDomain::Real, context);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    const auto bad_domain = solve::polynomial(x, x, static_cast<RootDomain>(-1), context);
    CHECK(!bad_domain && bad_domain.error().code == ErrorCode::InvalidArgument);
    return 0;
}

static int equation_domains() {
    using semantics::Property;
    using semantics::Verdict;
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context), zero = expr("0", context);
    const auto equality = [&](Expression left) {
        return take(relations::relation(RelationOp::Equal, std::move(left), zero, context));
    };
    const auto punctured = take(semantics::formal_simplify(expr("x/x", context), context));
    const auto coefficient = take(semantics::formal_simplify(expr("a/a", context), context));
    CHECK(punctured.conditions().size() == 1 && coefficient.conditions().size() == 1);
    for (const auto domain : {RootDomain::Real, RootDomain::Complex}) {
        const auto direct = take(equation(equality(expr("(x/x)*x", context)), x, domain, {}, context));
        const auto simplified = take(equation(equality(take(multiply(punctured.expression(), x, context))),
            x, domain, punctured.conditions(), context));
        for (const auto *result : {&direct, &simplified}) {
            const auto *points = std::get_if<std::vector<SolutionPoint>>(&result->solutions);
            CHECK(points && points->empty() && result->conditions.empty());
        }
        const auto guarded = take(equation(equality(expr("(a/a)*x", context)), x, domain, {}, context));
        const auto inherited = take(equation(equality(take(multiply(coefficient.expression(), x, context))),
            x, domain, coefficient.conditions(), context));
        for (const auto *result : {&guarded, &inherited}) {
            const auto *points = std::get_if<std::vector<SolutionPoint>>(&result->solutions);
            CHECK(points && points->size() == 1 && same_structure(points->front().value, zero));
            CHECK(points->front().multiplicity == 1 && points->front().conditions.empty());
            CHECK(result->conditions.size() == 1 &&
                semantics::same_structure(result->conditions.front(), {a, Property::Nonzero}));
        }
    }
    const auto identity = take(equation(zero, x, {}, punctured.conditions(), context));
    const auto *region = std::get_if<EquationRegion>(&identity.solutions);
    CHECK(region && !region->region.predicate && identity.conditions.empty());
    CHECK(take(sets::contains(region->region.domain, zero, context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::contains(region->region.domain, expr("1", context), context)).verdict() == Verdict::Proven);

    const auto polynomial = expr("x^2+1", context);
    Context complex_context({}, {}, take(Assumptions::create({{x, Property::Complex}}, context)));
    const auto complex_roots = take(equation(polynomial, x, {}, {}, complex_context));
    const auto *roots = std::get_if<std::vector<SolutionPoint>>(&complex_roots.solutions);
    CHECK(roots && roots->size() == 2 && same_structure(roots->front().value, expr("complex(0,-1)", context)) &&
        same_structure(roots->back().value, expr("complex(0,1)", context)));
    const auto real = take(equation(polynomial, x, RootDomain::Real, {}, complex_context));
    const auto *none = std::get_if<std::vector<SolutionPoint>>(&real.solutions);
    CHECK(none && none->empty());
    const auto logarithms = take(equation(equality(expr("exp(2*x)+3", context)), x, {}, {}, complex_context));
    const auto *branches = std::get_if<EquationRegion>(&logarithms.solutions);
    CHECK(branches && branches->region.domain.number_domain() == NumberDomain::Complexes &&
        branches->families.size() == 1 && logarithms.conditions.empty());
    const auto &branch = branches->families.front();
    CHECK(branch.integer_parameters.size() == 1 && branch.conditions.empty() && branch.multiplicity == 1);
    for (int k : {-1, 0, 1}) {
        const auto point = take(substitute(branch.value,
            take(rule(branch.integer_parameters.front(), take(integer(k, context)), context)), context));
        const auto expected = take(substitute(expr("(ln(3)+I*(2*j+1)*pi)/2", context),
            take(rule(expr("j", context), take(integer(k, context)), context)), context));
        CHECK(take(semantics::equivalent(point, expected, context)).verdict() == Verdict::Proven);
    }
    const auto impossible = take(equation(expr("exp(x)", context), x, RootDomain::Complex, {}, context));
    CHECK(std::get<std::vector<SolutionPoint>>(impossible.solutions).empty());
    const auto source = equality(expr("exp(x^2)+1", context));
    const auto pending = take(equation(source, x, {}, {}, complex_context));
    const auto *held = std::get_if<EquationRegion>(&pending.solutions);
    CHECK(held && held->families.empty() && same_structure(held->variable, x));
    CHECK(held->region.domain.number_domain() == NumberDomain::Complexes && held->region.predicate &&
        same_structure(*held->region.predicate, source));

    Context vanished({}, {}, take(Assumptions::create({{a, Property::Nonzero, false}}, context)));
    const auto undefined = equation(expr("(a/a)*x", context), x, {}, {}, vanished);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    const auto invalid = equation(x, zero, {}, {}, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = equation(polynomial, x, {}, {}, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Context exhausted(test::step_budget(0));
    const auto limited = equation(polynomial, x, {}, {}, exhausted);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    return 0;
}

static int equation_bindings() {
    using semantics::Property;
    Context context(aggregate_budget());
    const auto x = expr("x", context), a = expr("a", context), sine = expr("sin(x)", context);
    const auto plain = take(equation(sine, x, {}, {}, context));
    const auto *periodic = std::get_if<EquationRegion>(&plain.solutions);
    CHECK(periodic && periodic->families.size() == 1 && periodic->families[0].integer_parameters.size() == 1);
    const auto bounded = take(equation(expr("2*cos(x)^2+sin(x)-1", context), x, RootDomain::Real,
        {{x, Property::Nonnegative}, {expr("x-2*pi", context), Property::Negative}}, context));
    const auto *bounded_roots = std::get_if<std::vector<SolutionPoint>>(&bounded.solutions);
    CHECK(bounded_roots && bounded_roots->size() == 3 && bounded.conditions.empty());
    for (const auto *expected : {"pi/2", "7*pi/6", "11*pi/6"}) {
        bool found = false;
        for (const auto &root : *bounded_roots) {
            CHECK(root.conditions.empty());
            if (take(semantics::equivalent(root.value, expr(expected, context), context)).verdict() ==
                semantics::Verdict::Proven) found = true;
        }
        CHECK(found);
    }
    const auto half_open = take(equation(sine, x, {}, {{x, Property::Positive},
        {expr("x-2*pi", context), Property::Nonpositive}}, context));
    const auto &inside = std::get<std::vector<SolutionPoint>>(half_open.solutions);
    CHECK(inside.size() == 2 && inside[0].conditions.empty() && inside[1].conditions.empty());
    CHECK(take(semantics::equivalent(inside[0].value, expr("pi", context), context)).verdict() ==
        semantics::Verdict::Proven);
    CHECK(take(semantics::equivalent(inside[1].value, expr("2*pi", context), context)).verdict() ==
        semantics::Verdict::Proven);
    const auto outer = periodic->families[0].integer_parameters[0];
    const auto guarded = take(equation(sine, x, {}, {{outer, Property::Nonzero}, {x, Property::Positive}}, context));
    const auto *region = std::get_if<EquationRegion>(&guarded.solutions);
    CHECK(region && region->families.size() == 1 && guarded.conditions.size() == 1);
    CHECK(semantics::same_structure(guarded.conditions[0], {outer, Property::Nonzero}));
    const auto &branch = region->families.front();
    CHECK(branch.integer_parameters.size() == 1 && !same_structure(branch.integer_parameters[0], outer));
    CHECK(branch.conditions.size() == 1 &&
        semantics::same_structure(branch.conditions.front(), {branch.value, Property::Positive}));
    const auto symbols = take(free_variables(branch.value, context));
    CHECK(symbols.size() == 1 && same_structure(symbols[0], branch.integer_parameters[0]));

    Context real({}, {}, take(Assumptions::create({{a, Property::Real}}, context)));
    const auto conditional = take(equation(expr("x*exp(x)-a", context), x, {}, {}, real));
    const auto *points = std::get_if<std::vector<SolutionPoint>>(&conditional.solutions);
    CHECK(points && points->size() == 2 && conditional.conditions.empty());
    for (const auto &point : *points) CHECK(point.multiplicity == 0 && !point.conditions.empty());

    Conditions guards;
    const auto before = take(relations::relation(RelationOp::Greater, x, a, context));
    const auto after = take(relations::relation(RelationOp::Greater, a, x, context));
    CHECK(take(constrain({x, a}, {a, x}, {{before, Property::Truth}}, guards, context)));
    CHECK(guards.size() == 1 && semantics::same_structure(guards[0], {after, Property::Truth}));
    const auto scope = semantics::FunctionalScope{x, take(sets::interval(expr("0", context), a, true, true, context))};
    const auto split = take(solution_conditions({x}, true, {{sine, Property::Continuous, true, scope}}, context));
    CHECK(split.restrictions.empty() && split.premises.size() == 1);
    const auto endpoint = take(solution_conditions({a}, true, split.premises, context));
    CHECK(endpoint.restrictions.size() == 1 && endpoint.premises.empty());
    return 0;
}

static int solution_operations() {
    using semantics::Property;
    using semantics::Verdict;
    Context context(aggregate_budget());
    const auto x = expr("x", context), k = expr("k", context);
    const auto predicate = take(relations::relation(RelationOp::Equal,
        expr("sin(2*x-3)/(2*x-3)", context), expr("0", context), context));
    auto data = std::make_shared<SolutionData>();
    data->preimage = RealPreimage{x, predicate};
    data->restrictions = {{x, Property::Negative}};
    data->families = {{expr("(3+k*acos(-1))/2", context), {k}, {{k, Property::Nonzero}}}};
    const auto reals = take(sets::number_domain(NumberDomain::Reals, context));
    const SolutionSet family{take(set_builder(x, reals, predicate, context)), data};
    struct Sample { const char *value; Verdict verdict; };
    for (const auto &sample : {Sample{"(3-acos(-1))/2", Verdict::Proven},
             Sample{"3/2", Verdict::Disproven}, Sample{"(3+acos(-1))/2", Verdict::Disproven}}) {
        const auto member = take(membership(family, expr(sample.value, context), context));
        CHECK(member);
        CHECK(take(relations::truth(*member, context)).verdict() == sample.verdict);
    }
    const auto one = expr("1", context);
    const auto points = take(collections::finite_set({one}, context));
    const auto singleton = [&](std::size_t order) {
        auto info = std::make_shared<SolutionData>();
        info->points.push_back({one, order, {}});
        return SolutionSet{points, std::move(info)};
    };
    const auto combined = take(set_operation(SetOperation::Union, singleton(2), singleton(3), context));
    CHECK(combined && !take(root_order(*combined, one, context)));
    const auto missing = take(root_order(*combined, expr("2", context), context));
    CHECK(missing && missing->multiplicity == 0);
    return 0;
}

static int ordinary_values() {
    struct Fixture { const char *input; const char *first; const char *second; };
    const Fixture fixtures[] = {
        {"x^2-1", "-1", "1"},
        {"-(x^2)+1", "-1", "1"},
        {"6*x^2-x-2", "-1/2", "2/3"},
        {"x^2+1", "complex(0,-1)", "complex(0,1)"},
        {"x^2+2*x+2", "complex(-1,-1)", "complex(-1,1)"},
        {"x^2+2*x+1+1e-400", "complex(-1,-1e-200)", "complex(-1,1e-200)"},
        {"x^2-1e400", "-1e200", "1e200"},
        {"x^2-x+1/2", "complex(1/2,-1/2)", "complex(1/2,1/2)"}
    };
    for (const auto &fixture : fixtures) {
        Context context;
        const auto x = take(symbol("x", context));
        const auto input = expr(fixture.input, context);
        const auto result = finite(input, x, RootDomain::Complex, context);
        CHECK(result.roots.size() == 2);
        CHECK(same_structure(result.roots[0].value, expr(fixture.first, context)));
        CHECK(same_structure(result.roots[1].value, expr(fixture.second, context)));
        for (const auto &root : result.roots) {
            CHECK(root.multiplicity == 1 && root.value.precision() == 0);
            CHECK(residual(input, x, root.value, context) == 0);
        }
    }
    Context context;
    const auto x = take(symbol("x", context));
    const auto linear = finite(expr("-3*x+2", context), x, RootDomain::Real, context);
    CHECK(linear.roots.size() == 1 && linear.roots[0].multiplicity == 1);
    CHECK(same_structure(linear.roots[0].value, expr("2/3", context)));
    const auto repeated = finite(expr("-7/3*(x-1/2)^3*(x+2)^2", context), x, RootDomain::Complex, context);
    CHECK(repeated.roots.size() == 2);
    CHECK(repeated.roots[0].multiplicity == 2 && same_structure(repeated.roots[0].value, expr("-2", context)));
    CHECK(repeated.roots[1].multiplicity == 3 && same_structure(repeated.roots[1].value, expr("1/2", context)));
    const auto zero = finite(expr("x^8", context), x, RootDomain::Complex, context);
    CHECK(zero.roots.size() == 1 && zero.roots[0].multiplicity == 8);
    CHECK(same_structure(zero.roots[0].value, expr("0", context)));
    const auto nary_sum = take(add({expr("x^2", context), x, expr("-2", context)}, context));
    const auto nary_product = take(multiply({expr("x-1", context), expr("x-1", context),
        expr("x+2", context)}, context));
    const auto nary_zero = take(add({x, take(negate(x, context)), expr("0", context)}, context));
    for (const auto domain : {RootDomain::Real, RootDomain::Complex}) {
        const auto sum_roots = finite(nary_sum, x, domain, context);
        CHECK(sum_roots.roots.size() == 2);
        CHECK(same_structure(sum_roots.roots[0].value, expr("-2", context)));
        CHECK(same_structure(sum_roots.roots[1].value, expr("1", context)));
        const auto product_roots = finite(nary_product, x, domain, context);
        CHECK(product_roots.roots.size() == 2);
        CHECK(product_roots.roots[0].multiplicity == 1 &&
            same_structure(product_roots.roots[0].value, expr("-2", context)));
        CHECK(product_roots.roots[1].multiplicity == 2 &&
            same_structure(product_roots.roots[1].value, expr("1", context)));
        CHECK(std::holds_alternative<AllPolynomialSolutions>(solved(nary_zero, x, domain, context)));
    }
    return 0;
}

static int repeated_radicals() {
    Context context;
    const auto x = expr("x", context);
    const auto input = expr("(x^2-2)^3*(x+1)^4", context);
    const auto solutions = finite(input, x, RootDomain::Real, context);
    CHECK(solutions.conditions.empty() && solutions.roots.size() == 3);
    const char *expected[] = {"(-sqrt(2))", "sqrt(2)", "-1"};
    for (std::size_t i = 0; i < solutions.roots.size(); ++i) {
        const auto &root = solutions.roots[i];
        CHECK(root.multiplicity == (i < 2 ? 3U : 4U));
        CHECK(take(display(root.value, context)) == expected[i]);
        CHECK(root.value.kind() == (i < 2 ? ExpressionKind::AlgebraicRoot : ExpressionKind::Number));
        CHECK(residual(input, x, root.value, context) == 0);
    }
    const auto &lower = solutions.roots[0].value, &upper = solutions.roots[1].value;
    const auto closed = take(sets::interval(lower, upper, true, true, context));
    const auto restored = take(decode(take(encode(closed, context)), context));
    CHECK(same_structure(restored, closed));
    const auto right = take(sets::interval(expr("sqrt(2)", context), expr("2", context), true, true, context));
    const auto overlap = take(sets::intersect(restored, right, context));
    CHECK(overlap && take(sets::contains(*overlap, upper, context)).verdict() == semantics::Verdict::Proven);
    CHECK(take(sets::contains(*overlap, lower, context)).verdict() == semantics::Verdict::Disproven);
    return 0;
}

static int higher_roots() {
    struct Fixture { const char *input; std::size_t count; std::size_t real; std::size_t total; };
    const Fixture fixtures[] = {
        {"x^2-2", 2, 2, 2},
        {"x^2+2", 2, 0, 2},
        {"x^3-2", 3, 1, 3},
        {"x^3-3*x+1", 3, 3, 3},
        {"x^4-5*x^2+4", 4, 4, 4},
        {"x^4+3*x^2-6*x+10", 4, 0, 4},
        {"x^4-x+1", 4, 0, 4},
        {"x^4-1e200*x^2+1", 4, 4, 4},
        {"x^4+1e-200*x", 4, 2, 4},
        {"(x+1)^4+1", 4, 0, 4},
        {"(x+1)^4+1e-15*(x+1)^2", 3, 1, 4},
        {"x^5-2", 5, 1, 5},
        {"x*(x^5-x-1)", 6, 2, 6},
        {"(x-1)^2*(x^5-x-1)", 6, 2, 7},
        {"(x^2+1)^3*(x^3-2)^2", 5, 1, 12},
        {"1e200*(x^3-6*x^2+11*x-6)", 3, 3, 3},
        {"x^3-1e-200", 3, 1, 3},
        {"1e400*x^3-1", 3, 1, 3}
    };
    for (const auto &fixture : fixtures) {
        Context setup;
        const auto x = take(symbol("x", setup));
        const auto input = expr(fixture.input, setup);
        Context context(aggregate_budget());
        const auto result = finite(input, x, RootDomain::Complex, context);
        CHECK(result.roots.size() == fixture.count);
        std::size_t total = 0, real = 0, previous_multiplicity = 0;
        for (const auto &root : result.roots) {
            CHECK(root.multiplicity >= previous_multiplicity);
            previous_multiplicity = root.multiplicity;
            total += root.multiplicity;
            real += take(semantics::query(root.value, semantics::Property::Real, context)).verdict() == semantics::Verdict::Proven;
            CHECK(residual(input, x, root.value, context) == 0);
        }
        CHECK(total == fixture.total && real == fixture.real);
        Context real_context(aggregate_budget());
        const auto real_result = solved(input, x, RootDomain::Real, real_context);
        if (!fixture.real) CHECK(std::holds_alternative<NoPolynomialSolutions>(real_result));
        else {
            CHECK(std::holds_alternative<FinitePolynomialSolutions>(real_result));
            const auto &only_real = std::get<FinitePolynomialSolutions>(real_result).roots;
            CHECK(only_real.size() == fixture.real);
            std::size_t index = 0;
            for (const auto &root : result.roots) {
                if (take(semantics::query(root.value, semantics::Property::Real, context)).verdict() != semantics::Verdict::Proven) continue;
                CHECK(same_structure(only_real[index].value, root.value));
                CHECK(only_real[index++].multiplicity == root.multiplicity);
            }
        }
    }
    return 0;
}

static int rational_recovery_and_identity() {
    Context context(aggregate_budget());
    const auto x = take(symbol("x", context));
    const auto input = expr("(x-1/2)*(x-1/3)*(x+1)*(x-2)*(x+5)*(x-7)", context);
    const auto values = finite(input, x, RootDomain::Complex, context);
    CHECK(values.roots.size() == 6);
    const char *expected[] = {"-5", "-1", "1/3", "1/2", "2", "7"};
    for (std::size_t i = 0; i < 6; ++i) CHECK(same_structure(values.roots[i].value, expr(expected[i], context)));
    const auto mixed = finite(expr("(x-1/3)*(x^5-x-1)", context), x, RootDomain::Complex, context);
    CHECK(mixed.roots.size() == 6);
    CHECK(same_structure(mixed.roots.front().value, expr("1/3", context)));
    for (std::size_t i = 1; i < mixed.roots.size(); ++i) CHECK(mixed.roots[i].value.kind() == ExpressionKind::AlgebraicRoot);
    // Modulo 2 the rational factors disappear and the quadratic has no roots.
    const auto scaled = finite(expr("(x^2-x-1)*(30*x+1)*(30*x-1)", context), x, RootDomain::Real, context);
    CHECK(scaled.roots.size() == 4);
    CHECK(same_structure(scaled.roots[1].value, expr("-1/30", context)));
    CHECK(same_structure(scaled.roots[2].value, expr("1/30", context)));
    const auto cubic = expr("x^3-2", context);
    const auto roots = finite(cubic, x, RootDomain::Complex, context);
    for (std::size_t i = 0; i < roots.roots.size(); ++i) {
        const auto single = take(algebra::algebraic_root(cubic, x, i, context));
        CHECK(single && same_structure(*single, roots.roots[i].value));
        CHECK(structural_hash(*single) == structural_hash(roots.roots[i].value));
        CHECK(same_structure(take(decode(take(encode(roots.roots[i].value, context)), context)), *single));
    }
    return 0;
}

static int batch_certificates() {
    const auto roots = [] {
        Context owner;
        return finite(expr("x^3-2", owner), take(symbol("x", owner)), RootDomain::Complex, owner);
    }();
    Context exhausted(test::step_budget(100));
    const auto failed = approximate(roots.roots[1].value, 30, exhausted);
    CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = approximate(roots.roots[2].value, 30, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    // Separate readers contend on one cold certificate, not on rounded values.
    bool success[2] = {false, false};
    auto reader = [&](std::size_t index) {
        Context context(aggregate_budget());
        auto value = approximate(roots.roots[index + 1].value, 30, context);
        success[index] = value && value.value().kind() == ExpressionKind::Complex &&
            take(value.value().child(0)).precision() == 30 && take(value.value().child(1)).precision() == 30;
    };
    std::thread first(reader, 0), second(reader, 1);
    first.join(); second.join();
    CHECK(success[0] && success[1]);
    Context warm(aggregate_budget());
    const auto reused = take(approximate(roots.roots[2].value, 30, warm));
    const auto reused_steps = warm.steps_used();
    Context setup;
    const auto single = take(algebra::algebraic_root(expr("x^3-2", setup), take(symbol("x", setup)), 2, setup));
    CHECK(single);
    Context cold(aggregate_budget());
    const auto independently = take(approximate(*single, 30, cold));
    CHECK(cold.steps_used() > reused_steps);
    CHECK(same_structure(reused, independently));
    NumericalPolicy down, up;
    down.rounding = Rounding::Floor;
    up.rounding = Rounding::Ceiling;
    Context floor_context(aggregate_budget(), down), ceiling_context(aggregate_budget(), up);
    const auto lower = take(approximate(roots.roots[2].value, 20, floor_context));
    const auto upper = take(approximate(roots.roots[2].value, 20, ceiling_context));
    CHECK(take(numeric_compare(take(lower.child(0)), take(upper.child(0)), warm)) < 0);
    CHECK(take(numeric_compare(take(lower.child(1)), take(upper.child(1)), warm)) < 0);
    const auto negative = take(approximate(roots.roots[1].value, 30, warm));
    CHECK(take(numeric_equal(take(negative.child(0)), take(reused.child(0)), warm)));
    CHECK(take(numeric_equal(take(negative.child(1)), take(negate(take(reused.child(1)), warm)), warm)));
    const auto high = take(approximate(roots.roots[2].value, 100, warm));
    CHECK(take(high.child(0)).precision() == 100 && take(high.child(1)).precision() == 100);
    CHECK(!approximate(roots.roots[1].value, 15, cancelled));
    return 0;
}

static int execution_failures() {
    Context setup;
    const auto x = take(symbol("x", setup));
    const auto input = expr("(x-1)^2*(x^5-x-1)", setup);
    for (int limit = 0; limit < 5; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_expansion_terms = 1;
        if (limit == 3) budget.max_depth = 1;
        if (limit == 4) budget.max_integer_bits = 1;
        Context limited(budget);
        const auto result = solve::polynomial(input, x, RootDomain::Complex, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = solve::polynomial(input, x, RootDomain::Complex, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto result = solve::polynomial(input, x, RootDomain::Complex, setup);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    Context retry(aggregate_budget());
    CHECK(finite(input, x, RootDomain::Complex, retry).roots.size() == 6);
    return 0;
}

int unit_test_polynomial_solutions(int, char **) {
    try {
        if (solution_variants() || equation_domains() || equation_bindings() || solution_operations() || ordinary_values() ||
            repeated_radicals() || higher_roots() || rational_recovery_and_identity() ||
            batch_certificates() || execution_failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "polynomial solutions failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
