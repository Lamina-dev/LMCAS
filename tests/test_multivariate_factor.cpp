#include <lmcas/multivariate_factor.hpp>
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
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Expression number(std::int64_t value, Context &context) { return take(integer(value, context)); }
static std::vector<Expression> variables(Context &context) {
    return {take(symbol("x", context)), take(symbol("y", context)), take(symbol("z", context))};
}
static bool equal(const Expression &a, const Expression &b, const std::vector<Expression> &vars,
                  MonomialOrder order, Context &context) {
    const auto terms = take(multivariate_terms(take(subtract(a, b, context)), vars, order, context));
    return terms && terms->empty();
}
static bool reconstructs(const Expression &input, const MultivariateFactorization &result,
                         const std::vector<Expression> &vars, MonomialOrder order, Context &context) {
    auto value = take(multiply(result.coefficient, result.remaining_cofactor, context));
    for (const auto &factor : result.factors)
        value = take(multiply(value, take(power(factor.expression, factor.multiplicity, context)), context));
    return equal(input, value, vars, order, context);
}
static bool contains(const MultivariateFactorization &result, const Expression &factor,
                     const Expression &multiplicity, const std::vector<Expression> &vars,
                     MonomialOrder order, Context &context) {
    std::size_t found = 0;
    for (const auto &item : result.factors)
        if (take(numeric_equal(item.multiplicity, multiplicity, context)) &&
            equal(item.expression, factor, vars, order, context)) ++found;
    return found == 1;
}

struct ExpectedFactor { const char *expression; const char *multiplicity; };
static int known_factors() {
    struct Case { const char *input; const char *coefficient; std::vector<ExpectedFactor> factors; };
    for (const auto &test : {
        Case{"0", "0", {}}, Case{"42", "42", {}}, Case{"-7/9", "-7/9", {}},
        Case{"-6*x+9", "-3", {{"2*x-3", "1"}}},
        Case{"y^2+1", "1", {{"y^2+1", "1"}}},
        Case{"-7/9*(2*x+1)^3*(3*x^2+2)^2", "-7/9", {{"2*x+1", "3"}, {"3*x^2+2", "2"}}},
        Case{"x^2-y^2", "1", {{"x-y", "1"}, {"x+y", "1"}}},
        Case{"4*x^2-9*y^2*z^2", "1", {{"2*x-3*y*z", "1"}, {"2*x+3*y*z", "1"}}},
        Case{"x^2*y+x*y^2", "1", {{"x", "1"}, {"y", "1"}, {"x+y", "1"}}},
        Case{"6*x^2*y-3*x*y^2", "3", {{"x", "1"}, {"y", "1"}, {"2*x-y", "1"}}},
        Case{"x^2+2*x*y+y^2-z^2", "1", {{"x+y-z", "1"}, {"x+y+z", "1"}}},
        Case{"(x+y+1)*(x-y+2)", "1", {{"x+y+1", "1"}, {"x-y+2", "1"}}},
        Case{"-11/17*(2*x+3*y)^3*(x-y)^2", "-11/17", {{"2*x+3*y", "3"}, {"x-y", "2"}}},
        Case{"x^6-y^6", "1", {{"x-y", "1"}, {"x+y", "1"}, {"x^2+x*y+y^2", "1"}, {"x^2-x*y+y^2", "1"}}},
        Case{"(y+1)*(y+2)*(x+y+1)", "1", {{"y+1", "1"}, {"y+2", "1"}, {"x+y+1", "1"}}},
        Case{"(x+y+z+1)*(x+y-z+2)", "1", {{"x+y+z+1", "1"}, {"x+y-z+2", "1"}}},
        Case{"(x+y)*(x^2+y)", "1", {{"x+y", "1"}, {"x^2+y", "1"}}},
        Case{"(x+y+1)^2*(x-y+2)", "1", {{"x+y+1", "2"}, {"x-y+2", "1"}}},
        Case{"x^2+y^2+1", "1", {{"x^2+y^2+1", "1"}}},
        Case{"x*(x^2+y^2+1)", "1", {{"x", "1"}, {"x^2+y^2+1", "1"}}},
        Case{"y*x^2+x+1", "1", {{"y*x^2+x+1", "1"}}},
        Case{"(y*x+1)*(x+y)", "1", {{"y*x+1", "1"}, {"x+y", "1"}}},
        Case{"123456789012345678901234567890/37*(2*x+y)^2", "123456789012345678901234567890/37", {{"2*x+y", "2"}}}}) {
        Budget budget;
        budget.max_steps = 200'000'000;
        Context context(budget);
        const auto vars = variables(context);
        const auto input = expr(test.input, context);
        const auto result = take(factor_multivariate(input, vars, MonomialOrder::Lex, context));
        CHECK(result && result->completeness == FactorizationCompleteness::Complete);
        CHECK(take(numeric_equal(result->coefficient, expr(test.coefficient, context), context)));
        CHECK(take(numeric_equal(result->remaining_cofactor, number(1, context), context)));
        CHECK(result->factors.size() == test.factors.size());
        for (const auto &expected : test.factors)
            CHECK(contains(*result, expr(expected.expression, context), expr(expected.multiplicity, context),
                vars, MonomialOrder::Lex, context));
        for (const auto &factor : result->factors) {
            const auto primitive = take(multivariate_primitive_part(factor.expression, vars, MonomialOrder::Lex, context));
            CHECK(primitive && equal(factor.expression, *primitive, vars, MonomialOrder::Lex, context));
            CHECK(factor.multiplicity.precision() == 0 && factor.multiplicity.number_properties()->integer);
            CHECK(take(numeric_compare(factor.multiplicity, number(0, context), context)) > 0);
        }
        CHECK(reconstructs(input, *result, vars, MonomialOrder::Lex, context));
    }
    // Independent check for the former Inconclusive x^2+y^2+1 case: a real
    // quadratic factorization would have two affine linear factors, hence a
    // real zero. Strict positivity on R^2 excludes this, and thus Q factors.
    return 0;
}

static int orders_and_sparse_degrees() {
    for (const auto order : {MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex}) {
        Context context;
        auto vars = variables(context);
        std::swap(vars[0], vars[1]);
        vars.push_back(take(symbol("absent", context)));
        const auto input = expr("-2/3*(x-2*y)*(3*x+y+1)", context);
        const auto result = take(factor_multivariate(input, vars, order, context));
        CHECK(result && result->completeness == FactorizationCompleteness::Complete);
        CHECK(result->factors.size() == 2);
        for (const auto source : {"x-2*y", "3*x+y+1"}) {
            const auto expected = take(multivariate_primitive_part(expr(source, context), vars, order, context));
            CHECK(expected && contains(*result, *expected, number(1, context), vars, order, context));
        }
        CHECK(reconstructs(input, *result, vars, order, context));
        auto again = take(factor_multivariate(input, vars, order, context));
        CHECK(again && same_structure(again->coefficient, result->coefficient));
        for (std::size_t i = 0; i < result->factors.size(); ++i) {
            CHECK(same_structure(again->factors[i].expression, result->factors[i].expression));
            CHECK(same_structure(again->factors[i].multiplicity, result->factors[i].multiplicity));
        }
    }
    Context context;
    const auto vars = variables(context);
    const auto input = expr("-5/7*x^184467440737095516170*y^368934881474191032341*(x+y)", context);
    const auto result = take(factor_multivariate(input, vars, MonomialOrder::Lex, context));
    CHECK(result && result->completeness == FactorizationCompleteness::Complete);
    CHECK(result->factors.size() == 3);
    CHECK(contains(*result, vars[0], expr("184467440737095516170", context), vars, MonomialOrder::Lex, context));
    CHECK(contains(*result, vars[1], expr("368934881474191032341", context), vars, MonomialOrder::Lex, context));
    CHECK(contains(*result, expr("x+y", context), number(1, context), vars, MonomialOrder::Lex, context));
    CHECK(reconstructs(input, *result, vars, MonomialOrder::Lex, context));
    for (const auto source : {"0", "-3/7"}) {
        const auto constant = expr(source, context);
        const auto factored = take(factor_multivariate(constant, {}, MonomialOrder::Lex, context));
        CHECK(factored && factored->factors.empty());
        CHECK(take(numeric_equal(factored->coefficient, constant, context)));
    }
    return 0;
}

static int witnesses() {
    Context context;
    const auto vars = variables(context);
    for (const auto source : {"x^2-y^2", "4/9*x^4*y^2-25/49*z^6", "1-4*x^2",
                              "x^368934881474191032340-y^2"}) {
        const auto input = expr(source, context);
        const auto witness = take(difference_of_squares(input, vars, MonomialOrder::Lex, context));
        CHECK(witness);
        const auto reconstructed = take(subtract(take(power(witness->left, number(2, context), context)),
            take(power(witness->right, number(2, context), context)), context));
        CHECK(equal(input, reconstructed, vars, MonomialOrder::Lex, context));
    }
    for (const auto source : {"x^2+y^2", "2*x^2-y^2", "x^3-y^2", "x^2+y^2-z^2", "0"})
        CHECK(!take(difference_of_squares(expr(source, context), vars, MonomialOrder::Lex, context)));
    for (const auto source : {"x^3-y^3", "y^6-z^6", "y^184467440737095516170-x^184467440737095516170"}) {
        const auto input = expr(source, context);
        const auto witness = take(binomial_difference(input, vars, MonomialOrder::Lex, context));
        CHECK(witness && witness->left.kind() == ExpressionKind::Symbol && witness->right.kind() == ExpressionKind::Symbol);
        const auto reconstructed = take(subtract(take(power(witness->left, witness->exponent, context)),
            take(power(witness->right, witness->exponent, context)), context));
        CHECK(equal(input, reconstructed, vars, MonomialOrder::Lex, context));
    }
    for (const auto source : {"x-y", "x^2-y^3", "2*x^3-y^3", "x^3*y^3-z^3", "x^3+y^3", "x^3-1"})
        CHECK(!take(binomial_difference(expr(source, context), vars, MonomialOrder::Lex, context)));
    struct Common { const char *input; const char *factor; };
    for (const auto &test : {Common{"0", "1"}, Common{"7/9", "1"}, Common{"x+y", "1"},
        Common{"6*x^2*y-3*x*y^2", "x*y"},
        Common{"x^184467440737095516170*y^3*(x+y)", "x^184467440737095516170*y^3"}}) {
        const auto input = expr(test.input, context);
        const auto witness = take(common_monomial(input, vars, MonomialOrder::Lex, context));
        CHECK(witness);
        CHECK(equal(witness->factor, expr(test.factor, context), vars, MonomialOrder::Lex, context));
        CHECK(equal(input, take(multiply(witness->factor, witness->remainder, context)), vars, MonomialOrder::Lex, context));
    }
    return 0;
}

static int rejected_inputs() {
    Context context;
    const auto vars = variables(context);
    for (const auto source : {"x+w", "sin(x)", "x^-1", "x^(1/2)", "x+sqrt(2)",
                              "approximate(0,15)", "x+approximate(1/2,15)", "x^approximate(2,15)"}) {
        const auto input = expr(source, context);
        CHECK(!take(factor_multivariate(input, vars, MonomialOrder::Lex, context)));
        CHECK(!take(difference_of_squares(input, vars, MonomialOrder::Lex, context)));
        CHECK(!take(binomial_difference(input, vars, MonomialOrder::Lex, context)));
        CHECK(!take(common_monomial(input, vars, MonomialOrder::Lex, context)));
    }
    for (const auto &input : {take(infinity(InfinitySign::Positive, context)),
        take(complex(number(1, context), number(1, context), context)), take(vector({vars[0]}, context))})
        CHECK(!take(factor_multivariate(input, vars, MonomialOrder::Lex, context)));
    const auto zero = number(0, context);
    auto bad = factor_multivariate(zero, {vars[0], vars[0]}, MonomialOrder::Lex, context);
    CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
    bad = factor_multivariate(zero, {zero}, MonomialOrder::Lex, context);
    CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
    bad = factor_multivariate(zero, vars, static_cast<MonomialOrder>(99), context);
    CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
    auto moved = vars[0];
    const auto retained = std::move(moved);
    bad = factor_multivariate(moved, vars, MonomialOrder::Lex, context);
    CHECK(!bad && bad.error().code == ErrorCode::InvalidArgument);
    CHECK(retained.kind() == ExpressionKind::Symbol);
    return 0;
}

static int execution_and_lifetime() {
    Context setup;
    const auto vars = variables(setup);
    const auto input = expr("(x+y+1)*(x-y+2)", setup);
    for (int limitation = 0; limitation != 5; ++limitation) {
        Budget budget;
        if (limitation == 0) budget.max_steps = 0;
        if (limitation == 1) budget.max_expansion_terms = 3;
        if (limitation == 2) budget.max_depth = 2;
        if (limitation == 3) budget.max_integer_bits = 2;
        if (limitation == 4) budget.max_output_nodes = 1;
        Context limited(budget);
        const auto result = factor_multivariate(input, vars, MonomialOrder::Lex, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    Budget budget;
    budget.max_output_nodes = 1;
    Context nodes(budget);
    auto result = factor_multivariate(number(1, setup), {}, MonomialOrder::Lex, nodes);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget.max_output_nodes = 2;
    Context two_nodes(budget);
    result = factor_multivariate(number(1, setup), {}, MonomialOrder::Lex, two_nodes);
    CHECK(result && result.value() && result.value()->factors.empty());
    budget.max_output_nodes = 3;
    Context three_nodes(budget);
    result = factor_multivariate(vars[0], {vars[0]}, MonomialOrder::Lex, three_nodes);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    budget.max_output_nodes = 4;
    Context four_nodes(budget);
    result = factor_multivariate(vars[0], {vars[0]}, MonomialOrder::Lex, four_nodes);
    CHECK(result && result.value() && result.value()->factors.size() == 1);
    Context measured;
    const auto complete = take(factor_multivariate(input, vars, MonomialOrder::Lex, measured));
    CHECK(complete && complete->completeness == FactorizationCompleteness::Complete);
    budget = {};
    budget.max_steps = measured.steps_used() / 2;
    Context interrupted(budget);
    result = factor_multivariate(input, vars, MonomialOrder::Lex, interrupted);
    CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    result = factor_multivariate(input, vars, MonomialOrder::Lex, cancelled);
    CHECK(!result && result.error().code == ErrorCode::Cancelled);
    CHECK(!difference_of_squares(input, vars, MonomialOrder::Lex, cancelled));
    CHECK(!binomial_difference(input, vars, MonomialOrder::Lex, cancelled));
    CHECK(!common_monomial(input, vars, MonomialOrder::Lex, cancelled));
    bool wrong_thread = false;
    std::thread worker([&] {
        const auto value = factor_multivariate(input, vars, MonomialOrder::Lex, setup);
        wrong_thread = !value && value.error().code == ErrorCode::WrongThread;
    });
    worker.join();
    CHECK(wrong_thread);
    const auto surviving = [&] {
        Context owner;
        return take(factor_multivariate(input, vars, MonomialOrder::Lex, owner));
    }();
    CHECK(surviving && surviving->completeness == FactorizationCompleteness::Complete);
    CHECK(reconstructs(input, *surviving, vars, MonomialOrder::Lex, setup));
    result = factor_multivariate(input, vars, MonomialOrder::Lex, setup);
    CHECK(result && result.value() && result.value()->completeness == FactorizationCompleteness::Complete);
    return 0;
}

int main() {
    try {
        if (known_factors() || orders_and_sparse_degrees() || witnesses() || rejected_inputs() ||
            execution_and_lifetime()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "multivariate factorization failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
