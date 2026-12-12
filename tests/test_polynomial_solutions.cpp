#include <lmcas/solve.hpp>
#include <lmcas/algebraic.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::solve;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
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
static Budget aggregate_budget() {
    Budget budget;
    budget.max_steps = 200'000'000;
    return budget;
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
    Budget small;
    small.max_steps = 100;
    Context exhausted(small);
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

int main() {
    try {
        if (solution_variants() || ordinary_values() || higher_roots() || rational_recovery_and_identity() ||
            batch_certificates() || execution_failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "polynomial solutions failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
