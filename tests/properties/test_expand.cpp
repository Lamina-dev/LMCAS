#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/quantity.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <array>
#include <cstdio>
#include <map>
#include <thread>
#include <utility>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/outcome.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using test::take;

using Degree = std::array<unsigned, 3>;
using Coefficients = std::map<Degree, Expression>;

// This reader accepts sums of monomials only. In particular, it cannot expand
// a product of sums or a power of a sum on behalf of the implementation.
static bool monomial(const Expression &value, const std::array<Expression, 3> &variables,
                     Degree &degree, Expression &coefficient, Context &context) {
    if (value.number_properties() || value.kind() == ExpressionKind::Complex) {
        coefficient = take(multiply(coefficient, value, context));
        return true;
    }
    if (value.kind() == ExpressionKind::Multiply)
        return monomial(take(value.child(0)), variables, degree, coefficient, context) &&
               monomial(take(value.child(1)), variables, degree, coefficient, context);
    if (value.kind() == ExpressionKind::Negate) {
        coefficient = take(negate(coefficient, context));
        return monomial(take(value.child(0)), variables, degree, coefficient, context);
    }
    auto base = value;
    unsigned exponent = 1;
    if (value.kind() == ExpressionKind::Power) {
        base = take(value.child(0));
        const auto power = take(value.child(1));
        const auto properties = power.number_properties();
        if (!properties || !properties->integer || properties->signbit || properties->zero) return false;
        const auto n = take(export_binary64(power, context));
        if (n > 1024) return false;
        exponent = static_cast<unsigned>(n);
    }
    for (std::size_t i = 0; i < variables.size(); ++i) {
        if (!same_structure(base, variables[i])) continue;
        degree[i] += exponent;
        return true;
    }
    return false;
}

static bool coefficients(const Expression &value, const std::array<Expression, 3> &variables,
                         Coefficients &result, Context &context, bool negative = false) {
    if (value.kind() == ExpressionKind::Add || value.kind() == ExpressionKind::Subtract)
        return coefficients(take(value.child(0)), variables, result, context, negative) &&
               coefficients(take(value.child(1)), variables, result, context,
                            negative != (value.kind() == ExpressionKind::Subtract));
    if (value.kind() == ExpressionKind::Negate)
        return coefficients(take(value.child(0)), variables, result, context, !negative);
    auto coefficient = take(integer(negative ? -1 : 1, context));
    Degree degree{};
    if (!monomial(value, variables, degree, coefficient, context)) return false;
    if (take(numeric_equal(coefficient, take(integer(0, context)), context)))
        return value.number_properties() && value.number_properties()->zero;
    return result.emplace(degree, std::move(coefficient)).second;
}

static bool coefficient(const Coefficients &values, Degree degree, const Expression &expected, Context &context) {
    const auto found = values.find(degree);
    return found != values.end() && take(numeric_equal(found->second, expected, context));
}

static Expression evaluate(const Expression &value, Context &context) {
    if (value.number_properties()) return value;
    const auto left = evaluate(take(value.child(0)), context);
    if (value.kind() == ExpressionKind::Negate) return take(negate(left, context));
    if (value.kind() == ExpressionKind::Approximate) return take(approximate(left, value.precision(), context));
    const auto right = evaluate(take(value.child(1)), context);
    switch (value.kind()) {
    case ExpressionKind::Add: return take(add(left, right, context));
    case ExpressionKind::Subtract: return take(subtract(left, right, context));
    case ExpressionKind::Multiply: return take(multiply(left, right, context));
    case ExpressionKind::Divide: return take(divide(left, right, context));
    case ExpressionKind::Power: return take(power(left, right, context));
    case ExpressionKind::Complex: return take(complex(left, right, context));
    default: throw Failure{ErrorCode::InvalidArgument, "not a numeric test expression"};
    }
}

static Expression specialize(const Expression &value, const std::vector<Rule> &rules, Context &context) {
    return evaluate(take(substitute(value, rules, context)), context);
}

static Expression encoded_binary(char operation, const Expression &left, const Expression &right, Context &context) {
    const auto record = [&](const Expression &value) {
        const auto encoded = take(encode(value, context));
        const std::string prefix = "LMCAS-GRAPH/1;1:1";
        if (value.child_count() || encoded.compare(0, prefix.size(), prefix) != 0)
            throw Failure{ErrorCode::InvalidArgument, "encoding fixture requires atomic operands"};
        return encoded.substr(prefix.size(), encoded.size() - prefix.size() - 3);
    };
    return take(decode("LMCAS-GRAPH/1;1:3" + record(left) + record(right) +
        "12:1:" + operation + "1:21:01:11:2", context));
}

int properties_test_expand(int, char **) {
    try {
        Context context;
        const auto zero = take(integer(0, context)), one = take(integer(1, context));
        const auto two = take(integer(2, context)), three = take(integer(3, context));
        const auto minus_one = take(integer(-1, context));
        const auto x = take(symbol("x", context)), y = take(symbol("y", context));
        const auto z = take(symbol("z", context));
        const std::array<Expression, 3> variables{x, y, z};
        const auto plus = take(add({x, two, minus_one}, context));
        const auto minus = take(subtract(x, one, context));
        for (const auto &input : {take(multiply({plus, minus, x}, context)),
                                 take(multiply(plus, take(multiply({minus, x}, context)), context))}) {
            const auto expanded = take(algebra::expand(input, context));
            Coefficients table;
            CHECK(expanded.kind() == ResultKind::Value && coefficients(expanded.expression(), variables, table, context));
            CHECK(table.size() == 2 && coefficient(table, {3, 0, 0}, one, context));
            CHECK(coefficient(table, {1, 0, 0}, minus_one, context));
        }
        const auto sum = take(add(x, y, context));
        const auto square = take(power(sum, two, context));
        const auto eighth = take(power(sum, take(integer(8, context)), context));
        const auto ay = take(symbol("Ay", context)), da = take(symbol("DA", context));
        const auto distinct = take(add({x, y, ay, da}, context));
        CHECK(same_structure(take(semantics::normalize(distinct, context)), distinct));
        const auto repeated_atom = take(add({ay, da, x, take(symbol("Ay", context)), z}, context));
        const auto combined = take(semantics::normalize(repeated_atom, context));
        CHECK(same_structure(combined, take(parse("(2*Ay+DA)+(x+z)", context))));
        const auto right = take(parse("x+((y+z)+(x-(z-y)))", context));
        const auto left = take(parse("((x+y)+z)+(x-(z-y))", context));
        const auto normalized = take(semantics::normalize(right, context));
        CHECK(same_structure(normalized, take(semantics::normalize(left, context))));
        CHECK(same_structure(normalized, take(parse("2*x+2*y", context))));
        const std::vector<Rule> values{take(rule(x, take(integer(-2, context)), context)),
            take(rule(y, three, context)), take(rule(z, take(integer(5, context)), context))};

        for (unsigned n : {2U, 8U}) {
            const auto input = n == 2 ? square : eighth;
            const auto result = take(algebra::expand(input, context));
            CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
            CHECK(!same_structure(result.expression(), input));
            Coefficients table;
            CHECK(coefficients(result.expression(), variables, table, context));
            CHECK(table.size() == n + 1);
            std::int64_t binomial = 1;
            for (unsigned k = 0; k <= n; ++k) {
                CHECK(coefficient(table, {k, n - k, 0}, take(integer(binomial, context)), context));
                if (k != n) binomial = binomial * (n - k) / (k + 1);
            }
            CHECK(take(numeric_equal(specialize(result.expression(), values, context), one, context)));
            const auto again = take(algebra::expand(result.expression(), context));
            CHECK(same_structure(result.expression(), again.expression()));
        }

        const auto repeated = take(multiply(take(multiply(sum, take(add(y, z, context)), context)), sum, context));
        const auto repeated_result = take(algebra::expand(repeated, context));
        Coefficients multivariate;
        CHECK(coefficients(repeated_result.expression(), variables, multivariate, context));
        CHECK(multivariate.size() == 6);
        CHECK(coefficient(multivariate, {2, 1, 0}, one, context));
        CHECK(coefficient(multivariate, {2, 0, 1}, one, context));
        CHECK(coefficient(multivariate, {1, 2, 0}, two, context));
        CHECK(coefficient(multivariate, {1, 1, 1}, two, context));
        CHECK(coefficient(multivariate, {0, 3, 0}, one, context));
        CHECK(coefficient(multivariate, {0, 2, 1}, one, context));
        CHECK(take(numeric_equal(specialize(repeated_result.expression(), values, context), take(integer(8, context)), context)));

        const auto fractional = take(power(take(add(take(divide(x, two, context)),
            take(divide(y, three, context)), context)), two, context));
        Coefficients fractions;
        CHECK(coefficients(take(algebra::expand(fractional, context)).expression(), variables, fractions, context));
        CHECK(fractions.size() == 3);
        CHECK(coefficient(fractions, {2, 0, 0}, take(rational(one, take(integer(4, context)), context)), context));
        CHECK(coefficient(fractions, {1, 1, 0}, take(rational(one, three, context)), context));
        CHECK(coefficient(fractions, {0, 2, 0}, take(rational(one, take(integer(9, context)), context)), context));

        const auto symbolic = take(power(take(add(take(multiply(z, x, context)),
            take(multiply(z, y, context)), context)), two, context));
        Coefficients symbols;
        CHECK(coefficients(take(algebra::expand(symbolic, context)).expression(), variables, symbols, context));
        CHECK(symbols.size() == 3);
        CHECK(coefficient(symbols, {2, 0, 2}, one, context));
        CHECK(coefficient(symbols, {1, 1, 2}, two, context));
        CHECK(coefficient(symbols, {0, 2, 2}, one, context));

        const auto i = take(complex(zero, one, context));
        const auto one_i = take(complex(one, one, context));
        const auto complex_square = take(power(take(add(take(multiply(i, x, context)),
            take(multiply(one_i, y, context)), context)), two, context));
        Coefficients complex_terms;
        const auto complex_result = take(algebra::expand(complex_square, context));
        CHECK(coefficients(complex_result.expression(), variables, complex_terms, context));
        CHECK(complex_terms.size() == 3);
        CHECK(coefficient(complex_terms, {2, 0, 0}, minus_one, context));
        CHECK(coefficient(complex_terms, {1, 1, 0}, take(complex(take(integer(-2, context)), two, context)), context));
        CHECK(coefficient(complex_terms, {0, 2, 0}, take(complex(zero, two, context)), context));
        CHECK(take(numeric_equal(specialize(complex_result.expression(), values, context),
            take(complex(take(integer(8, context)), take(integer(6, context)), context)), context)));

        const auto cancel = take(subtract(take(multiply(sum, sum, context)), square, context));
        const auto cancelled_terms = take(algebra::expand(cancel, context));
        CHECK(take(numeric_equal(cancelled_terms.expression(), zero, context)));
        const auto doubled = take(add(take(multiply(x, y, context)), take(multiply(y, x, context)), context));
        Coefficients collected;
        CHECK(coefficients(take(algebra::expand(doubled, context)).expression(), variables, collected, context));
        CHECK(collected.size() == 1 && coefficient(collected, {1, 1, 0}, two, context));

        const auto aggregate = take(matrix(2, 2, {square, fractional, symbolic, complex_square}, context));
        const auto aggregate_result = take(algebra::expand(aggregate, context));
        CHECK(aggregate_result.expression().shape() == aggregate.shape());
        for (std::size_t j = 0; j < 4; ++j) {
            Coefficients table;
            CHECK(coefficients(take(aggregate_result.expression().child(j)), variables, table, context));
            CHECK(table.size() == 3);
        }
        const auto vector_result = take(algebra::expand(take(vector({square, eighth}, context)), context));
        CHECK(vector_result.expression().shape().value().kind == ShapeKind::Vector);
        CHECK(vector_result.expression().child_count() == 2);
        const auto function = take(symbolic_function("f", 1, context));
        const auto call = take(apply(function, {square}, context));
        const auto call_result = take(algebra::expand(call, context));
        CHECK(call_result.expression().symbolic_function() &&
            same_structure(*call_result.expression().symbolic_function(), function));
        Coefficients argument;
        CHECK(coefficients(take(call_result.expression().child(0)), variables, argument, context));
        CHECK(argument.size() == 3);

        const auto measured = take(units::quantity(square, "cm", context));
        const auto measured_result = take(algebra::expand(measured, context));
        CHECK(measured_result.kind() == ResultKind::Value && measured_result.conditions().empty());
        CHECK(measured_result.expression().quantity());
        CHECK(measured_result.expression().quantity()->display_unit == "cm");
        CHECK(same_structure(measured_result.expression().quantity()->unit.scale_to_base(),
            measured.quantity()->unit.scale_to_base()));
        Coefficients measured_terms;
        CHECK(coefficients(take(units::strip_display(measured_result.expression(), context)),
            variables, measured_terms, context));
        CHECK(measured_terms.size() == 3);
        CHECK(coefficient(measured_terms, {2, 0, 0}, one, context));
        CHECK(coefficient(measured_terms, {1, 1, 0}, two, context));
        CHECK(coefficient(measured_terms, {0, 2, 0}, one, context));

        const auto reciprocal = take(divide(one, x, context));
        const auto hole = take(subtract(reciprocal, reciprocal, context));
        const auto zero_power = take(power(x, zero, context));
        for (const auto &input : {hole, zero_power, take(multiply(zero, reciprocal, context))}) {
            const auto result = take(algebra::expand(input, context));
            CHECK(result.kind() == ResultKind::Unevaluated);
            CHECK(same_structure(result.expression(), input));
            CHECK(take(semantics::query(result.expression(), Property::Defined, context)).verdict() == Verdict::Undetermined);
        }
        const auto assumptions = take(Assumptions::create({{x, Property::Nonzero}}, context));
        Context nonzero({}, {}, assumptions);
        CHECK(take(numeric_equal(take(algebra::expand(hole, nonzero)).expression(), zero, nonzero)));
        CHECK(take(numeric_equal(take(algebra::expand(zero_power, nonzero)).expression(), one, nonzero)));
        const auto rejected_zero_power = substitute(zero_power, take(rule(x, zero, context)), context);
        CHECK(!rejected_zero_power && rejected_zero_power.error().code == ErrorCode::Domain);
        const auto raw_zero_power = encoded_binary('^', zero, zero, context);
        const auto undefined = take(algebra::expand(raw_zero_power, context));
        CHECK(undefined.kind() == ResultKind::Unevaluated && same_structure(undefined.expression(), raw_zero_power));
        CHECK(take(semantics::query(undefined.expression(), Property::Defined, context)).verdict() == Verdict::Disproven);

        const auto inf = take(infinity(InfinitySign::Positive, context));
        const auto rejected_infinite_product = substitute(take(multiply(inf, x, context)),
            take(rule(x, take(subtract(y, y, context)), context)), context);
        CHECK(!rejected_infinite_product && rejected_infinite_product.error().code == ErrorCode::Domain);
        const auto infinite_product = encoded_binary('*', inf, zero, context);
        const auto infinite_result = take(algebra::expand(infinite_product, context));
        CHECK(infinite_result.kind() == ResultKind::Unevaluated);
        CHECK(infinite_result.expression().kind() == ExpressionKind::Multiply);
        CHECK(take(semantics::query(infinite_result.expression(), Property::Defined, context)).verdict() == Verdict::Disproven);
        const auto rejected_hole = substitute(hole, take(rule(x, zero, context)), context);
        CHECK(!rejected_hole && rejected_hole.error().code == ErrorCode::Domain);
        const auto infinite_hole = encoded_binary('/', one, zero, context);
        CHECK(same_structure(take(algebra::expand(infinite_hole, context)).expression(), infinite_hole));

        const auto half = take(rational(one, two, context));
        const auto principal = take(power(take(power(x, two, context)), half, context));
        const auto principal_result = take(algebra::expand(principal, context));
        CHECK(same_structure(principal_result.expression(), principal));
        CHECK(take(numeric_equal(take(approximate(specialize(principal_result.expression(),
            {take(rule(x, minus_one, context))}, context), 15, context)), one, context)));

        const auto rounded = take(approximate(square, 3, context));
        const auto rounded_result = take(algebra::expand(rounded, context));
        CHECK(rounded_result.kind() == ResultKind::Unevaluated);
        CHECK(same_structure(rounded_result.expression(), rounded));
        const auto mixed = take(add(rounded, square, context));
        const auto mixed_result = take(algebra::expand(mixed, context));
        CHECK(same_structure(take(mixed_result.expression().child(0)), rounded));
        Coefficients exact_sibling;
        CHECK(coefficients(take(mixed_result.expression().child(1)), variables, exact_sibling, context));
        CHECK(exact_sibling.size() == 3);
        const auto approximate_coefficient = take(approximate(take(exact("1.2345", context)), 3, context));
        const auto local_rounding = take(multiply(take(multiply(approximate_coefficient, sum, context)), sum, context));
        CHECK(same_structure(take(algebra::expand(local_rounding, context)).expression(), local_rounding));
        const std::vector<Rule> rounding_values{take(rule(x, take(exact("1000", context)), context)),
            take(rule(y, one, context))};
        CHECK(take(numeric_equal(specialize(rounded_result.expression(), rounding_values, context),
            specialize(rounded, rounding_values, context), context)));

        const auto body = take(add(zero_power, square, context));
        const auto binder = take(integral(body, {x, zero_power, two}, context));
        const auto scoped = take(algebra::expand(take(vector({binder, zero_power}, context)), nonzero));
        const auto retained = take(scoped.expression().child(0));
        CHECK(retained.kind() == ExpressionKind::Integral);
        CHECK(retained.binding_scope() && retained.binding_scope()->variable == "x");
        CHECK(take(numeric_equal(take(retained.child(1)), one, nonzero)));
        CHECK(same_structure(take(take(retained.child(0)).child(0)), zero_power));
        Coefficients integrand;
        CHECK(coefficients(take(take(retained.child(0)).child(1)), variables, integrand, context));
        CHECK(integrand.size() == 3);
        CHECK(take(numeric_equal(take(scoped.expression().child(1)), one, nonzero)));
        CHECK(take(semantics::query(x, Property::Nonzero, nonzero)).verdict() == Verdict::Proven);
        CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);
        const auto nested = take(integral(binder, {x, zero, one}, context));
        const auto nested_result = take(algebra::expand(nested, nonzero));
        const auto inner = take(nested_result.expression().child(0));
        CHECK(inner.kind() == ExpressionKind::Integral);
        CHECK(same_structure(take(inner.child(1)), zero_power));
        CHECK(same_structure(take(take(inner.child(0)).child(0)), zero_power));
        const auto elementary = take(integral(x, {x, zero, one}, context));
        const auto integral_product = take(multiply(elementary, square, context));
        const auto structural = take(algebra::expand(integral_product, context));
        CHECK(structural.expression().kind() == ExpressionKind::Multiply);
        CHECK(same_structure(take(structural.expression().child(0)), elementary));
        Coefficients other_factor;
        CHECK(coefficients(take(structural.expression().child(1)), variables, other_factor, context));
        CHECK(other_factor.size() == 3);

        const auto huge = take(exact("18446744073709551616", context));
        const auto huge_monomial = take(power(take(multiply(x, y, context)), huge, context));
        const auto huge_result = take(algebra::expand(huge_monomial, context));
        CHECK(huge_result.kind() == ResultKind::Value);
        CHECK(huge_result.expression().kind() == ExpressionKind::Multiply);
        for (std::size_t j = 0; j < 2; ++j)
            CHECK(take(numeric_equal(take(take(huge_result.expression().child(j)).child(1)), huge, context)));
        const auto cheap_one = take(power(take(add(take(subtract(x, x, context)), one, context)), huge, context));
        const auto cheap_zero = take(power(take(subtract(x, x, context)), huge, context));
        CHECK(take(numeric_equal(take(algebra::expand(cheap_one, context)).expression(), one, context)));
        CHECK(take(numeric_equal(take(algebra::expand(cheap_zero, context)).expression(), zero, context)));
        const auto cheap_negative = take(power(take(subtract(take(subtract(x, x, context)), one, context)), huge, context));
        CHECK(take(numeric_equal(take(algebra::expand(cheap_negative, context)).expression(), one, context)));
        const auto complex_cycle = take(power(take(add(take(subtract(x, x, context)), i, context)), huge, context));
        CHECK(take(numeric_equal(take(algebra::expand(complex_cycle, context)).expression(), one, context)));

        Budget term_budget;
        term_budget.max_expansion_terms = 9;
        Context nine_terms(term_budget);
        CHECK(algebra::expand(eighth, nine_terms));
        term_budget.max_expansion_terms = 8;
        Context eight_terms(term_budget);
        const auto term_failure = algebra::expand(eighth, eight_terms);
        CHECK(!term_failure && term_failure.error().code == ErrorCode::ResourceLimit);
        Context huge_terms(term_budget);
        const auto huge_failure = algebra::expand(take(power(sum, huge, context)), huge_terms);
        CHECK(!huge_failure && huge_failure.error().code == ErrorCode::ResourceLimit);
        Budget output_budget;
        output_budget.max_output_nodes = 10;
        Context short_output(output_budget);
        const auto output_failure = algebra::expand(eighth, short_output);
        CHECK(!output_failure && output_failure.error().code == ErrorCode::ResourceLimit);
        Context short_work(test::step_budget(10));
        const auto work_failure = algebra::expand(square, short_work);
        CHECK(!work_failure && work_failure.error().code == ErrorCode::ResourceLimit);
        Budget bits_budget;
        bits_budget.max_integer_bits = 4;
        Context short_bits(bits_budget);
        const auto bits_failure = algebra::expand(eighth, short_bits);
        CHECK(!bits_failure && bits_failure.error().code == ErrorCode::ResourceLimit);
        Budget depth_budget;
        depth_budget.max_depth = 2;
        Context short_depth(depth_budget);
        const auto depth_failure = algebra::expand(square, short_depth);
        CHECK(!depth_failure && depth_failure.error().code == ErrorCode::ResourceLimit);

        Context cancelled;
        cancelled.cancel();
        const auto cancellation = algebra::expand(square, cancelled);
        CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
        auto moved = x;
        const auto live = std::move(moved);
        const auto invalid = algebra::expand(std::move(moved), context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
        CHECK(same_structure(take(algebra::expand(live, context)).expression(), x));
        bool wrong_thread = false;
        std::thread other([&] {
            const auto result = algebra::expand(square, context);
            wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
        });
        other.join();
        CHECK(wrong_thread);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "unexpected failure: %s\n", failure.message);
        return 1;
    }
    return 0;
}
