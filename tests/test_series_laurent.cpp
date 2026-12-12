#include <lmcas/expansions.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <limits>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::analysis;
static const char *last_input = "";
template<class T> static T checked(Outcome<T> result, const char *call, int line) {
    if (!result) {
        std::fprintf(stderr, "line %d: %s; last parsed input: %s\n", line, call, last_input);
        throw result.error();
    }
    return std::move(result).value();
}
#define take(call) checked((call), #call, __LINE__)
static Expression expr(const char *source, Context &context) {
    last_input = source;
    return take(parse(source, context));
}
static Expression normal(Expression value, Context &context) {
    auto result = take(semantics::simplify(value, context));
    if (!result.conditions().empty()) throw Failure{ErrorCode::InternalInvariant, "conditional test value"};
    return result.expression();
}
static bool equal(Expression a, Expression b, Context &context) {
    return take(numeric_equal(normal(a, context), normal(b, context), context));
}
static Expression at(Expression value, Expression variable, Expression point, Context &context) {
    return normal(take(substitute(value, take(rule(variable, point, context)), context)), context);
}
static int samples(Expression actual, Expression expected, Expression variable, Context &context) {
    for (const auto *point : {"-2", "-1", "1/2", "2", "complex(1,1)"})
        CHECK(equal(at(actual, variable, expr(point, context), context),
            at(expected, variable, expr(point, context), context), context));
    return 0;
}

static int rational_germs() {
    Context context;
    const auto z = expr("z", context), zero = expr("0", context), one = expr("1", context);
    auto simple = take(laurent_series(expr("1/z", context), z, zero, 0, 0, context));
    CHECK(simple && simple->singularity == LaurentSingularity::Pole && simple->pole_order == 1);
    CHECK(equal(simple->value, zero, context));
    CHECK(equal(simple->residue, one, context));
    CHECK(simple->conditions.empty());
    auto high = take(laurent_series(expr("z^(-65)", context), z, zero, 0, 0, context));
    CHECK(high && high->pole_order == 65 && high->singularity == LaurentSingularity::Pole);
    CHECK(equal(high->value, zero, context) && equal(high->residue, zero, context));
    auto many = take(laurent_series(expr("1/(1-z)", context), z, zero, 0, 70, context));
    CHECK(many && many->singularity == LaurentSingularity::Regular);
    const auto many_coefficients = take(algebra::coefficients(many->value, z, algebra::CoefficientDomain::Rational, context));
    CHECK(many_coefficients && many_coefficients->coefficients.size() == 71);
    for (const auto &coefficient : many_coefficients->coefficients) CHECK(equal(coefficient, one, context));
    auto finite = take(laurent_series(one, z, zero, 0, std::numeric_limits<std::size_t>::max(), context));
    CHECK(finite && equal(finite->value, one, context));

    const auto f = expr("1/(z^2*(1-z-z^2))", context);
    auto full = take(laurent_series(f, z, zero, 2, 4, context));
    CHECK(full && full->pole_order == 2 && equal(full->residue, one, context));
    // The independent recurrence a_n=a_(n-1)+a_(n-2) gives 1,1,2,3,5,8,13.
    CHECK(samples(full->value, expr("z^(-2)+z^(-1)+2+3*z+5*z^2+8*z^3+13*z^4", context), z, context) == 0);
    const auto remainder = take(subtract(take(multiply(expr("z^2*(1-z-z^2)", context), full->value, context)), one, context));
    CHECK(samples(remainder, expr("-21*z^7-13*z^8", context), z, context) == 0);
    auto clipped = take(laurent_series(f, z, zero, 0, 2, context));
    CHECK(clipped && clipped->pole_order == 2 && equal(clipped->residue, one, context));
    const auto coefficients = take(algebra::coefficients(clipped->value, z, algebra::CoefficientDomain::Rational, context));
    CHECK(coefficients && coefficients->conditions.empty() && coefficients->coefficients.size() == 3);
    for (std::size_t i = 0; i < 3; ++i)
        CHECK(equal(coefficients->coefficients[i], take(integer(i == 0 ? 2 : i == 1 ? 3 : 5, context)), context));

    auto regular = take(laurent_series(expr("1/z", context), z, one, 2, 3, context));
    CHECK(regular && regular->singularity == LaurentSingularity::Regular && regular->pole_order == 0);
    CHECK(samples(regular->value, expr("1-(z-1)+(z-1)^2-(z-1)^3", context), z, context) == 0);
    auto shifted = take(laurent_series(expr("1/((z-3)^2*(z-2))", context), z, expr("3", context), 2, 2, context));
    CHECK(shifted && shifted->pole_order == 2 && equal(shifted->residue, expr("-1", context), context));
    CHECK(samples(shifted->value, expr("(z-3)^(-2)-(z-3)^(-1)+1-(z-3)+(z-3)^2", context), z, context) == 0);
    return 0;
}

static int original_point_domains() {
    Context context;
    const auto z = expr("z", context), zero = expr("0", context), one = expr("1", context);
    // z/z is identically one only on its punctured domain, unlike the constant 1.
    for (const auto *source : {"z/z", "z/(z*(z+1))", "(z^2-1)/(z-1)"}) {
        const auto center = source[0] == '(' ? one : zero;
        auto result = take(laurent_series(expr(source, context), z, center, 0, 2, context));
        CHECK(result && result->singularity == LaurentSingularity::Removable && result->pole_order == 0);
        CHECK(equal(result->residue, zero, context));
    }
    auto regular = take(laurent_series(one, z, zero, 0, 0, context));
    CHECK(regular && regular->singularity == LaurentSingularity::Regular && equal(regular->value, one, context));
    auto cancelled = take(laurent_series(expr("1/z-1/z", context), z, zero, 0, 0, context));
    CHECK(cancelled && cancelled->singularity == LaurentSingularity::Removable && equal(cancelled->value, zero, context));
    auto reciprocal_hole = take(laurent_series(expr("1/(1/z)", context), z, zero, 0, 2, context));
    CHECK(reciprocal_hole && reciprocal_hole->singularity == LaurentSingularity::Removable);
    CHECK(samples(reciprocal_hole->value, z, z, context) == 0);
    auto zero_power = take(laurent_series(expr("z^0", context), z, zero, 0, 0, context));
    CHECK(zero_power && zero_power->singularity == LaurentSingularity::Removable && equal(zero_power->value, one, context));
    // Denominator valuation alone would incorrectly report a pole here.
    auto cancellation = take(laurent_series(expr("z^3/z^2", context), z, zero, 0, 2, context));
    CHECK(cancellation && cancellation->singularity == LaurentSingularity::Removable && cancellation->pole_order == 0);
    CHECK(samples(cancellation->value, z, z, context) == 0);
    return 0;
}

static int entire_and_essential() {
    Context context;
    const auto z = expr("z", context), zero = expr("0", context);
    struct Case { const char *source; const char *expected; std::size_t order; };
    for (const auto &test : {Case{"sin(z)", "z-z^3/6+z^5/120", 5},
        Case{"cos(z^2)", "1-z^4/2+z^8/24", 8},
        Case{"exp(z+z^2)", "1+z+3*z^2/2+7*z^3/6+25*z^4/24", 4}}) {
        auto result = take(laurent_series(expr(test.source, context), z, zero, 0, test.order, context));
        CHECK(result && result->singularity == LaurentSingularity::Regular && result->conditions.empty());
        CHECK(samples(result->value, expr(test.expected, context), z, context) == 0);
        CHECK(equal(result->residue, zero, context));
    }
    auto shifted = take(laurent_series(expr("sin(z-2)", context), z, expr("2", context), 0, 3, context));
    CHECK(shifted && shifted->singularity == LaurentSingularity::Regular);
    CHECK(samples(shifted->value, expr("(z-2)-(z-2)^3/6", context), z, context) == 0);
    for (const auto negative_order : {std::size_t{0}, std::size_t{1}, std::size_t{3}}) {
        auto result = take(laurent_series(expr("exp(1/z)", context), z, zero, negative_order, 0, context));
        CHECK(result && result->singularity == LaurentSingularity::Essential && result->pole_order == 0);
        CHECK(equal(result->residue, expr("1", context), context));
        const auto expected = expr(negative_order == 0 ? "1" : negative_order == 1 ? "1+1/z" : "1+1/z+1/(2*z^2)+1/(6*z^3)", context);
        CHECK(samples(result->value, expected, z, context) == 0);
    }
    auto high = take(laurent_series(expr("exp(z^(-65))", context), z, zero, 0, 0, context));
    CHECK(high && high->singularity == LaurentSingularity::Essential && equal(high->residue, zero, context));
    auto even = take(laurent_series(expr("exp(1/(z-1)^2)", context), z, expr("1", context), 4, 0, context));
    CHECK(even && even->singularity == LaurentSingularity::Essential && equal(even->residue, zero, context));
    CHECK(samples(even->value, expr("1+(z-1)^(-2)+(z-1)^(-4)/2", context), z, context) == 0);
    auto scaled = take(laurent_series(expr("exp(-2/z)", context), z, zero, 0, 0, context));
    CHECK(scaled && scaled->singularity == LaurentSingularity::Essential && equal(scaled->residue, expr("-2", context), context));
    auto product = take(laurent_series(expr("z^2*sin(2/z)", context), z, zero, 3, 1, context));
    CHECK(product && product->singularity == LaurentSingularity::Essential);
    CHECK(samples(product->value, expr("2*z-4/(3*z)+4/(15*z^3)", context), z, context) == 0);
    CHECK(equal(product->residue, expr("-4/3", context), context));
    return 0;
}

static int coefficients() {
    Context context;
    const auto z = expr("z", context), zero = expr("0", context), n = expr("n", context);
    const auto cosine = expr("cos(sqrt(z))", context);
    auto formula = take(series_coefficient(cosine, z, zero, n, context));
    CHECK(formula && formula->kind() == semantics::ResultKind::Conditional);
    bool integer_index = false, nonnegative = false;
    for (const auto &condition : formula->conditions()) {
        CHECK(condition.truth && same_structure(condition.subject, n));
        integer_index |= condition.property == semantics::Property::Integer;
        nonnegative |= condition.property == semantics::Property::Nonnegative;
    }
    CHECK(integer_index && nonnegative);
    int degree = 0;
    for (const auto *expected : {"1", "-1/2", "1/24", "-1/720"}) {
        const auto index = take(integer(degree++, context));
        CHECK(equal(at(formula->expression(), n, index, context), expr(expected, context), context));
        auto coefficient = take(series_coefficient(cosine, z, zero, index, context));
        CHECK(coefficient && equal(coefficient->expression(), expr(expected, context), context));
    }
    struct Case { const char *source; int degree; const char *answer; };
    for (const auto &test : {Case{"1/(z^3*(1-z-z^2))", -1, "2"},
        Case{"1/(z^3*(1-z-z^2))", 2, "8"}, Case{"sin(z)/z^2", 1, "-1/6"},
        Case{"exp(z^3)", 5, "0"}, Case{"cos(sqrt(2*z))", 2, "1/6"},
        Case{"1/sin(z)", -2, "0"}, Case{"z^5*exp(2/z^3)", -1, "2"}}) {
        auto coefficient = take(series_coefficient(expr(test.source, context), z, zero,
            take(integer(test.degree, context)), context));
        CHECK(coefficient && equal(coefficient->expression(), expr(test.answer, context), context));
    }
    Budget budget;
    budget.max_expansion_terms = 16;
    Context small(budget);
    auto sparse = take(series_coefficient(expr("exp(z^1000)", context), z, zero, expr("2000", context), small));
    CHECK(sparse && equal(sparse->expression(), expr("1/2", context), context));
    CHECK(!take(series_coefficient(expr("sin(sqrt(z))", context), z, zero, n, context)));
    return 0;
}

static int essential_centers() {
    Context context;
    const auto z = expr("z", context), a = expr("a", context), t = expr("t", context);
    const auto one = expr("1", context), zero = expr("0", context), two = expr("2", context);
    for (const auto *source : {"1/3", "a", "complex(2,3)"}) {
        const auto center = expr(source, context);
        const auto distance = take(subtract(z, center, context));
        for (const auto m : {1, 2, 65}) {
            const auto input = take(apply(Function::Exp,
                take(divide(one, take(power(distance, take(integer(m, context)), context)), context)), context));
            for (const auto negative_order : {std::size_t{0}, m == 1 ? std::size_t{3} : std::size_t{4}}) {
                auto result = take(laurent_series(input, z, center, negative_order, 0, context));
                CHECK(result && result->singularity == LaurentSingularity::Essential && result->pole_order == 0);
                CHECK(result->conditions.empty());
                CHECK(equal(result->residue, m == 1 ? one : zero, context));
                const auto specialized = take(substitute(result->value, take(rule(a, two, context)), context));
                const auto point = normal(take(substitute(center, take(rule(a, two, context)), context)), context);
                const auto expected = expr(negative_order == 0 || m == 65 ? "1" : m == 1 ?
                    "1+1/t+1/(2*t^2)+1/(6*t^3)" : "1+1/t^2+1/(2*t^4)", context);
                for (const auto *offset : {"-2", "1/2", "complex(1,1)"}) {
                    const auto delta = expr(offset, context);
                    const auto where = normal(take(add(point, delta, context)), context);
                    CHECK(equal(at(specialized, z, where, context), at(expected, t, delta, context), context));
                }
            }
        }
    }
    const auto center = expr("1/a", context);
    const auto conditional_input = take(apply(Function::Exp,
        take(divide(one, take(subtract(z, center, context)), context)), context));
    auto conditional = take(laurent_series(conditional_input, z, center, 0, 0, context));
    CHECK(conditional && conditional->singularity == LaurentSingularity::Essential);
    CHECK(equal(conditional->value, one, context) && equal(conditional->residue, one, context));
    CHECK(!conditional->conditions.empty());
    for (const auto &condition : conditional->conditions) {
        const auto subject = at(condition.subject, a, two, context);
        CHECK(take(semantics::query(subject, condition.property, context)).verdict() ==
            (condition.truth ? semantics::Verdict::Proven : semantics::Verdict::Disproven));
    }
    // A lazy range retains its unevaluated body for independent analysis.
    const auto invalid_germ = take(expr("sum(k,1,0,exp(1/((z-a)-(z-a))))", context).child(0));
    auto no_germ = laurent_series(invalid_germ, z, a, 0, 0, context);
    CHECK(!no_germ && no_germ.error().code == ErrorCode::Domain);
    const auto rounded_center = take(import_binary64(0.1, context));
    const auto rounded_input = take(apply(Function::Exp,
        take(divide(one, take(subtract(z, rounded_center, context)), context)), context));
    CHECK(!take(laurent_series(rounded_input, z, rounded_center, 0, 0, context)));
    return 0;
}

static int contracts() {
    Context setup;
    const auto z = expr("z", setup), zero = expr("0", setup), one = expr("1", setup);
    for (const auto *source : {"abs(z)", "ln(z)", "z^(1/2)"}) {
        Context context;
        const auto result = laurent_series(expr(source, setup), z, zero, 2, 2, context);
        CHECK(result && !result.value());
    }
    const auto cosecant = take(laurent_series(expr("1/sin(z)", setup), z, zero, 2, 2, setup));
    CHECK(cosecant && cosecant->singularity == LaurentSingularity::Pole && cosecant->pole_order == 1);
    CHECK(equal(cosecant->residue, one, setup));
    CHECK(samples(cosecant->value, expr("1/z+z/6", setup), z, setup) == 0);
    const auto facts = take(Assumptions::create({{z, semantics::Property::Real}}, setup));
    Context real_context({}, {}, facts);
    CHECK(!take(laurent_series(expr("abs(z)", setup), z, zero, 0, 2, real_context)));
    const auto approximate_coefficient = take(import_binary64(0.1, setup));
    auto constant = take(laurent_series(approximate_coefficient, z, zero, 0, 3, setup));
    CHECK(constant && constant->singularity == LaurentSingularity::Regular);
    CHECK(constant->value.precision() == approximate_coefficient.precision());
    CHECK(equal(constant->value, approximate_coefficient, setup));
    const auto operational = take(divide(take(multiply(approximate_coefficient, z, setup)),
        take(add(z, one, setup)), setup));
    for (const auto &input : {operational, take(approximate(expr("z+1", setup), 3, setup)),
        take(round_result(expr("z+1", setup), 3, setup))}) {
        Context context;
        const auto result = laurent_series(input, z, zero, 0, 2, context);
        CHECK(result && !result.value());
    }
    Context context;
    CHECK(!take(laurent_series(one, z, take(import_binary64(0.0, setup)), 0, 0, context)));
    auto dependent = laurent_series(one, z, z, 0, 0, context);
    CHECK(!dependent && dependent.error().code == ErrorCode::InvalidArgument);
    auto bad_variable = laurent_series(one, one, zero, 0, 0, context);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    const auto invalid_input = take(expr("sum(k,1,0,1/(z-z))", setup).child(0));
    auto invalid_domain = laurent_series(invalid_input, z, zero, 0, 0, context);
    CHECK(!invalid_domain && invalid_domain.error().code == ErrorCode::Domain);
    auto infinite_center = laurent_series(one, z, take(infinity(InfinitySign::Positive, setup)), 0, 0, context);
    CHECK(!infinite_center && infinite_center.error().code == ErrorCode::InvalidArgument);
    auto aggregate = laurent_series(take(vector({one}, setup)), z, zero, 0, 0, context);
    CHECK(!aggregate && aggregate.error().code == ErrorCode::InvalidArgument);
    Budget budget;
    budget.max_output_nodes = 1;
    Context output_limited(budget);
    auto output = laurent_series(one, z, zero, 0, 0, output_limited);
    CHECK(!output && output.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_steps = 1;
    Context limited(budget);
    auto exhausted = laurent_series(expr("1/z", setup), z, zero, 2, 2, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_expansion_terms = 4;
    Context terms(budget);
    auto too_many = laurent_series(expr("exp(z)", setup), z, zero, 0, 5, terms);
    CHECK(!too_many && too_many.error().code == ErrorCode::ResourceLimit);
    Context overflow_context;
    auto overflow = laurent_series(expr("1/(1-z)", setup), z, zero, 0, std::numeric_limits<std::size_t>::max(), overflow_context);
    CHECK(!overflow && overflow.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto stopped = laurent_series(one, z, zero, 0, 0, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return 0;
}

int main() {
    try {
        CHECK(rational_germs() == 0);
        CHECK(original_point_domains() == 0);
        CHECK(entire_and_essential() == 0);
        CHECK(coefficients() == 0);
        CHECK(essential_centers() == 0);
        CHECK(contracts() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
