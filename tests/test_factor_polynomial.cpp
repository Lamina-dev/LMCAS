#include <lmcas/factorization.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::algebra;

template<class T>
static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression number(std::int64_t value, Context &context) { return take(integer(value, context)); }
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static bool equal(const Expression &a, const Expression &b, const Expression &x, Context &context) {
    const auto values = take(coefficients(take(subtract(a, b, context)), x, CoefficientDomain::Rational, context));
    return values && values->coefficients.empty();
}
static bool reconstructs(const Expression &f, const RecombinedFactorization &result,
                         const Expression &x, Context &context) {
    auto value = take(multiply(result.factorization.coefficient, result.remaining_cofactor, context));
    for (const auto &factor : result.factorization.factors)
        value = take(multiply(value, take(power(factor.expression,
            take(numbers::from_unsigned(factor.multiplicity, context)), context)), context));
    return equal(f, value, x, context);
}
static bool contains(const RecombinedFactorization &result, const Expression &expected,
                     std::size_t multiplicity, const Expression &x, Context &context) {
    std::size_t count = 0;
    for (const auto &factor : result.factorization.factors)
        if (factor.multiplicity == multiplicity && equal(factor.expression, expected, x, context)) ++count;
    return count == 1;
}

struct ExpectedFactor { const char *expression; std::size_t multiplicity; };
static int known_factors() {
    struct Case { const char *input; const char *coefficient; std::vector<ExpectedFactor> factors; };
    for (const auto &test : {
        Case{"0", "0", {}}, Case{"1", "1", {}}, Case{"-7/3", "-7/3", {}},
        Case{"x", "1", {{"x", 1}}}, Case{"-6*x+9", "-6", {{"x-3/2", 1}}},
        Case{"6*x^2+5", "6", {{"x^2+5/6", 1}}},
        Case{"-7/9*(2*x+1)^3*(3*x^2+2)^2", "-56", {{"x+1/2", 3}, {"x^2+2/3", 2}}},
        Case{"x^4*(x-2)^2*(x+3)^3", "1", {{"x", 4}, {"x-2", 2}, {"x+3", 3}}},
        Case{"-3/5*(2*x+1)*(3*x-2)*(x^2+1)*(x^2+x+1)", "-18/5",
             {{"x+1/2", 1}, {"x-2/3", 1}, {"x^2+1", 1}, {"x^2+x+1", 1}}},
        Case{"6*x^4+7*x^2+2", "6", {{"x^2+1/2", 1}, {"x^2+2/3", 1}}},
        Case{"x^6-1", "1", {{"x-1", 1}, {"x+1", 1}, {"x^2+x+1", 1}, {"x^2-x+1", 1}}},
        Case{"x^4+x+1", "1", {{"x^4+x+1", 1}}},
        Case{"x^4+1", "1", {{"x^4+1", 1}}},
        Case{"(x^4+1)^2*(x^4+x+1)^3", "1", {{"x^4+1", 2}, {"x^4+x+1", 3}}},
        Case{"123456789012345678901234567890/37*(2*x+1)^2",
             "493827156049382715604938271560/37", {{"x+1/2", 2}}}}) {
        Context context;
        const auto x = take(symbol("x", context));
        const auto f = expr(test.input, context);
        auto result = take(factor_polynomial(f, x, context));
        CHECK(result && result->completeness == FactorizationCompleteness::Complete);
        CHECK(result->factorization.conditions.empty());
        CHECK(take(numeric_equal(result->factorization.coefficient, expr(test.coefficient, context), context)));
        CHECK(take(numeric_equal(result->remaining_cofactor, number(1, context), context)));
        CHECK(result->factorization.factors.size() == test.factors.size());
        for (const auto &expected : test.factors)
            CHECK(contains(*result, expr(expected.expression, context), expected.multiplicity, x, context));
        for (const auto &factor : result->factorization.factors) {
            const auto values = take(coefficients(factor.expression, x, CoefficientDomain::Rational, context));
            CHECK(values && values->coefficients.size() > 1);
            CHECK(take(numeric_equal(values->coefficients.back(), number(1, context), context)));
        }
        CHECK(reconstructs(f, *result, x, context));
    }
    return 0;
}

static int modular_certificates() {
    Context context;
    const auto x = take(symbol("x", context));
    // x^4+x+1 has no F_2 root and is not divisible by x^2+x+1,
    // the only monic irreducible quadratic over F_2.
    const auto irreducible = expr("x^4+x+1", context);
    auto reduction = take(berlekamp_factor(irreducible, x, 2, context));
    CHECK(reduction && reduction->factors.size() == 1 && reduction->nullspace_basis.size() == 1);
    auto result = take(factor_polynomial(irreducible, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Complete);
    CHECK(result->factorization.factors.size() == 1 && contains(*result, irreducible, 1, x, context));
    // Phi_8 is irreducible over Q, but its first good reduction splits.
    // Completion therefore needs exact recombination, not a rational-root test.
    const auto cyclotomic = expr("x^4+1", context);
    reduction = take(berlekamp_factor(cyclotomic, x, std::nullopt, context));
    CHECK(reduction && reduction->prime == 3 && reduction->factors.size() == 2);
    result = take(factor_polynomial(cyclotomic, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Complete);
    CHECK(result->factorization.factors.size() == 1 && contains(*result, cyclotomic, 1, x, context));
    CHECK(reconstructs(cyclotomic, *result, x, context));
    const auto reducible = expr("6*x^4+7*x^2+2", context);
    const auto roots = take(rational_roots(reducible, x, context));
    CHECK(roots && roots->kind == RationalRootSet::Finite && roots->roots.empty());
    result = take(factor_polynomial(reducible, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Complete);
    CHECK(result->factorization.factors.size() == 2);
    CHECK(contains(*result, expr("x^2+1/2", context), 1, x, context));
    CHECK(contains(*result, expr("x^2+2/3", context), 1, x, context));
    return 0;
}

static int automatic_choices() {
    Context context;
    const auto x = take(symbol("x", context));
    // All primes in the historical bridge's fixed list erase this root gap.
    const auto gap = expr("2*3*5*7*11*13*17*19*23*29*31", context);
    const auto other = take(subtract(x, gap, context));
    const auto f = take(multiply(x, other, context));
    const auto reduction = take(berlekamp_factor(f, x, std::nullopt, context));
    CHECK(reduction && reduction->prime > 31);
    auto result = take(factor_polynomial(f, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Complete);
    CHECK(result->factorization.factors.size() == 2);
    CHECK(contains(*result, x, 1, x, context) && contains(*result, other, 1, x, context));
    CHECK(reconstructs(f, *result, x, context));
    // The first good prime is two, and the required lift exceeds 100 powers.
    const auto height = take(add(take(numbers::shift_left(number(1, context), number(110, context), context)),
                                 number(2, context), context));
    const auto small = expr("x+1", context), tall = take(add(x, height, context));
    const auto large = take(multiply(small, tall, context));
    result = take(factor_polynomial(large, x, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Complete);
    CHECK(result->factorization.factors.size() == 2);
    CHECK(contains(*result, small, 1, x, context) && contains(*result, tall, 1, x, context));
    CHECK(reconstructs(large, *result, x, context));
    return 0;
}

static int rejected_inputs() {
    Context context;
    const auto x = take(symbol("x", context));
    for (const auto source : {"x+y", "sin(x)", "x^-1", "x^(1/2)", "x+sqrt(2)",
                              "approximate(0,15)", "x+approximate(1/2,15)", "x^approximate(2,15)"})
        CHECK(!take(factor_polynomial(expr(source, context), x, context)));
    CHECK(!take(factor_polynomial(take(infinity(InfinitySign::Positive, context)), x, context)));
    CHECK(!take(factor_polynomial(take(complex(number(1, context), number(1, context), context)), x, context)));
    CHECK(!take(factor_polynomial(take(vector({x}, context)), x, context)));
    auto bad_variable = factor_polynomial(number(0, context), number(1, context), context);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    auto moved = expr("x^2+1", context);
    const auto retained = std::move(moved);
    auto invalid = factor_polynomial(moved, x, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    auto variable = x;
    const auto retained_variable = std::move(variable);
    invalid = factor_polynomial(retained, variable, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(retained_variable.kind() == ExpressionKind::Symbol);
    return 0;
}

static int execution_and_lifetime() {
    Context setup;
    const auto x = take(symbol("x", setup));
    const auto f = expr("(100*x+1)^4", setup);
    Budget budget;
    budget.max_steps = 0;
    Context exhausted(budget);
    auto result = factor_polynomial(f, x, exhausted);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_expansion_terms = 4;
    Context terms(budget);
    result = factor_polynomial(f, x, terms);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_integer_bits = 8;
    Context integers(budget);
    result = factor_polynomial(f, x, integers);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_depth = 2;
    Context shallow(budget);
    result = factor_polynomial(f, x, shallow);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_output_nodes = 1;
    Context nodes(budget);
    // The coefficient and cofactor count separately, even when both are one.
    result = factor_polynomial(number(1, setup), x, nodes);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget.max_output_nodes = 2;
    Context two_nodes(budget);
    result = factor_polynomial(number(1, setup), x, two_nodes);
    CHECK(result && result.value() && result.value()->completeness == FactorizationCompleteness::Complete);
    Context cancelled;
    cancelled.cancel();
    result = factor_polynomial(f, x, cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto value = factor_polynomial(f, x, setup);
        wrong_thread = !value && value.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    const auto inputs = [] {
        Context source;
        return std::make_pair(expr("-2/3*(2*x+1)^2*(x^2+1)", source), take(symbol("x", source)));
    }();
    const auto surviving = [&] {
        Context owner;
        return take(factor_polynomial(inputs.first, inputs.second, owner));
    }();
    CHECK(surviving && surviving->completeness == FactorizationCompleteness::Complete);
    CHECK(surviving->factorization.factors.size() == 2);
    CHECK(contains(*surviving, expr("x+1/2", setup), 2, x, setup));
    CHECK(contains(*surviving, expr("x^2+1", setup), 1, x, setup));
    CHECK(reconstructs(inputs.first, *surviving, x, setup));
    auto again = take(factor_polynomial(inputs.first, inputs.second, setup));
    CHECK(again && again->completeness == FactorizationCompleteness::Complete);
    return 0;
}

int main() {
    try {
        if (known_factors() || modular_certificates() || automatic_choices() || rejected_inputs() ||
            execution_and_lifetime()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "polynomial factorization failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
