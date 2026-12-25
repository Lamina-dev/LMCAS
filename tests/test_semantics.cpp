#include <lmcas/functions.hpp>
#include <lmcas/equivalence.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/quantity.hpp>
#include "semantics/scope.hpp"
#ifdef LMCAS_KERNEL_STATIC_DEFINE
#include <lmcas/collections.hpp>
#include <lmcas/piecewise.hpp>
#include "semantics/reasoning.hpp"
#endif

#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
using namespace lmcas::semantics;

static_assert(!std::is_default_constructible_v<Proof>);
static_assert(!std::is_constructible_v<Proof, Verdict, std::vector<Condition>>);
static_assert(!std::is_default_constructible_v<Result>);
static_assert(!std::is_default_constructible_v<Assumptions>);

template<class T>
T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "unexpected failure: %s\n", result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}

Verdict property(const Expression &expression, Property requested, Context &context) {
    return value(query(expression, requested, context)).verdict();
}

bool is_number(const Expression &expression, std::int64_t expected, Context &context) {
    return expression.number_properties() && value(numeric_compare(expression, value(integer(expected, context)), context)) == 0;
}

std::string frame(const std::string &text) {
    return std::to_string(text.size()) + ':' + text;
}

std::string next_frame(const std::string &text, std::size_t &offset) {
    const auto colon = text.find(':', offset);
    const auto size = static_cast<std::size_t>(std::stoull(text.substr(offset, colon - offset)));
    const auto result = text.substr(colon + 1, size);
    offset = colon + 1 + size;
    return result;
}

// Decode is structural: replacing the sole leaf can retain a known undefined term.
Expression replace_leaf(const Expression &expression, const Expression &replacement, Context &context) {
    auto encoded = value(encode(expression, context));
    const auto leaf = value(encode(replacement, context));
    std::size_t source = encoded.find(';') + 1;
    std::size_t target = leaf.find(';') + 1;
    (void)next_frame(encoded, source);
    (void)next_frame(leaf, target);
    const auto begin = source;
    (void)next_frame(encoded, source);
    encoded.replace(begin, source - begin, frame(next_frame(leaf, target)));
    return value(decode(encoded, context));
}

bool assumptions() {
    Context context;
    const auto x = value(symbol("x", context));
    CHECK(property(x, Property::Defined, context) == Verdict::Proven);
    for (const auto requested : {Property::Real, Property::Integer, Property::Nonzero, Property::Positive, Property::Nonnegative})
        CHECK(property(x, requested, context) == Verdict::Undetermined);

    const auto positive = value(Assumptions::create({{x, Property::Positive}}, context));
    Context positive_context({}, {}, positive);
    for (const auto requested : {Property::Defined, Property::Real, Property::Nonzero, Property::Positive, Property::Nonnegative})
        CHECK(property(x, requested, positive_context) == Verdict::Proven);
    CHECK(property(x, Property::Integer, positive_context) == Verdict::Undetermined);
    CHECK(property(x, Property::Positive, context) == Verdict::Undetermined);
    CHECK(positive->facts().size() == 1);

    const auto integers = value(Assumptions::create({{x, Property::Integer}}, positive_context));
    Context integer_context({}, {}, integers);
    CHECK(property(x, Property::Integer, integer_context) == Verdict::Proven);
    CHECK(property(x, Property::Positive, integer_context) == Verdict::Proven);
    CHECK(positive->facts().size() == 1);
    CHECK(integers->facts().size() == 2);

    for (const auto &facts : std::vector<std::vector<Condition>>{
             {{x, Property::Positive}, {x, Property::Positive, false}},
             {{x, Property::Positive}, {x, Property::Real, false}},
             {{x, Property::Integer}, {x, Property::Real, false}},
             {{x, Property::Nonzero, false}, {x, Property::Integer, false}},
             {{x, Property::Nonnegative}, {x, Property::Nonzero}, {x, Property::Positive, false}},
             {{x, Property::Defined, false}}}) {
        const auto contradiction = Assumptions::create(facts, context);
        CHECK(!contradiction && contradiction.error().code == ErrorCode::ConflictingRules);
    }
    const auto inherited = Assumptions::create({{x, Property::Nonzero, false}}, positive_context);
    CHECK(!inherited && inherited.error().code == ErrorCode::ConflictingRules);
    const auto minus_one = value(integer(-1, context));
    const auto false_number = Assumptions::create({{minus_one, Property::Positive}}, context);
    CHECK(!false_number && false_number.error().code == ErrorCode::ConflictingRules);
    const auto exponential = value(apply(Function::Exp, {x}, context));
    const auto false_function = Assumptions::create({{exponential, Property::Nonzero, false}}, context);
    CHECK(!false_function && false_function.error().code == ErrorCode::ConflictingRules);
    const auto logarithm = value(apply(Function::Ln, {x}, context));
    const auto false_domain = Assumptions::create({{logarithm, Property::Defined}, {x, Property::Nonzero, false}}, context);
    CHECK(!false_domain && false_domain.error().code == ErrorCode::ConflictingRules);

    const auto factored = value(parse("(x+1)*(x-1)", context));
    const auto expanded = value(parse("x^2-1", context));
    for (const bool reverse : {false, true}) {
        const auto &first = reverse ? expanded : factored;
        const auto &second = reverse ? factored : expanded;
        const auto contradiction = Assumptions::create(
            {{x, Property::Real}, {first, Property::Positive}, {second, Property::Nonpositive}}, context);
        CHECK(!contradiction && contradiction.error().code == ErrorCode::ConflictingRules);
        Context consistent({}, {}, value(Assumptions::create(
            {{x, Property::Real}, {first, Property::Positive}, {second, Property::Positive}}, context)));
        CHECK(property(factored, Property::Positive, consistent) == Verdict::Proven);
        CHECK(property(expanded, Property::Positive, consistent) == Verdict::Proven);
    }

    const auto zero_facts = value(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context zero_context({}, {}, zero_facts);
    CHECK(property(x, Property::Integer, zero_context) == Verdict::Proven);
    CHECK(property(x, Property::Nonnegative, zero_context) == Verdict::Proven);
    CHECK(property(x, Property::Positive, zero_context) == Verdict::Disproven);
    return true;
}

bool product_premises() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto two = value(integer(2, context));
    const auto product = value(multiply(two, y, context));
    const auto premises = value(Assumptions::create({{product, Property::Nonzero}}, context));
    Context assumed({}, {}, premises);
    CHECK(property(y, Property::Nonzero, assumed) == Verdict::Proven);
    CHECK(property(y, Property::Nonzero, context) == Verdict::Undetermined);
    const auto left = value(divide(value(negate(value(multiply(two, x, context)), context)), product, context));
    const auto right = value(divide(value(negate(x, context)), y, context));
    const auto equality = value(equivalent(left, right, assumed));
    CHECK(equality.verdict() == Verdict::Proven && equality.conditions().empty());
    CHECK(!value(equivalent(left, right, context)).conditions().empty());
    CHECK(property(value(subtract(x, two, context)), Property::Nonzero, context) == Verdict::Undetermined);
    const auto zero = value(integer(0, context));
    for (const auto coefficient : {2, -3}) {
        const auto scaled = value(multiply(value(integer(coefficient, context)), y, context));
        const auto predicate = value(relations::relation(RelationOp::NotEqual, scaled, zero, context));
        Context vanished({}, {}, value(Assumptions::create(
            {{y, Property::Real}, {predicate, Property::Truth, false}}, context)));
        CHECK(property(y, Property::Zero, vanished) == Verdict::Proven);
        CHECK(value(relations::truth(value(relations::relation(RelationOp::NotEqual, y, zero, context)),
            vanished)).verdict() == Verdict::Disproven);
        Context regular({}, {}, value(Assumptions::create(
            {{y, Property::Real}, {predicate, Property::Truth}}, context)));
        CHECK(property(y, Property::Nonzero, regular) == Verdict::Proven);
    }
    for (const char *coefficient : {"3/2", "-3/2", "2.00", "-0.125"}) {
        const auto scale = value(parse(coefficient, context));
        const bool negative = scale.number_properties()->signbit;
        const auto scaled = value(multiply(scale, y, context));
        for (const bool strict : {false, true}) {
            const auto expected = negative ?
                (strict ? Property::Negative : Property::Nonpositive) :
                (strict ? Property::Positive : Property::Nonnegative);
            const auto facts = value(Assumptions::create(
                {{scaled, strict ? Property::Positive : Property::Nonnegative}}, context));
            Context signed_context({}, {}, facts);
            const auto proof = value(query(y, expected, signed_context));
            CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
            {
                lmcas::detail::AssumptionScope binding(signed_context, y, BindingDomain::Real);
                CHECK(property(y, expected, signed_context) == Verdict::Undetermined);
            }
            CHECK(property(y, expected, signed_context) == Verdict::Proven);
        }
    }
    const auto zero_product = value(multiply(zero, y, context));
    Context unconstrained({}, {}, value(Assumptions::create({{zero_product, Property::Zero}}, context)));
    CHECK(property(y, Property::Zero, unconstrained) == Verdict::Undetermined);

    const auto nested = value(multiply(x, product, context));
    const std::vector<Condition> local{{nested, Property::Nonzero}};
    {
        lmcas::detail::AssumptionScope frame(context, local);
        CHECK(property(x, Property::Nonzero, context) == Verdict::Proven);
        CHECK(property(y, Property::Nonzero, context) == Verdict::Proven);
        {
            lmcas::detail::AssumptionScope binding(context, x, BindingDomain::Real);
            // Shadowing any part of the source premise hides all its consequences.
            CHECK(property(y, Property::Nonzero, context) == Verdict::Undetermined);
            lmcas::detail::AssumptionScope inner(context, local);
            CHECK(property(y, Property::Nonzero, context) == Verdict::Proven);
        }
        CHECK(property(y, Property::Nonzero, context) == Verdict::Proven);
    }
    CHECK(property(y, Property::Nonzero, context) == Verdict::Undetermined);
    {
        lmcas::detail::AssumptionScope binding(assumed, y, BindingDomain::Real);
        CHECK(property(y, Property::Nonzero, assumed) == Verdict::Undetermined);
    }
    const auto zeros = value(Assumptions::create({{nested, Property::Nonzero, false}}, context));
    Context zero_context({}, {}, zeros);
    CHECK(property(x, Property::Nonzero, zero_context) == Verdict::Undetermined);
    CHECK(property(y, Property::Nonzero, zero_context) == Verdict::Undetermined);
    const auto contradiction = Assumptions::create(
        {{nested, Property::Nonzero}, {y, Property::Nonzero, false}}, context);
    CHECK(!contradiction && contradiction.error().code == ErrorCode::ConflictingRules);

    const auto endpoint = value(infinity(InfinitySign::Positive, context));
    const auto uncertain = value(power(x, endpoint, context));
    const auto extended_product = value(multiply(two, uncertain, context));
    const auto extended = value(Assumptions::create({{extended_product, Property::Nonzero}}, context));
    Context extended_context({}, {}, extended);
    CHECK(property(uncertain, Property::Defined, extended_context) == Verdict::Proven);
    CHECK(property(uncertain, Property::Nonzero, extended_context) == Verdict::Proven);
    CHECK(property(uncertain, Property::Finite, extended_context) == Verdict::Undetermined);
    const auto quotient = value(divide(uncertain, uncertain, context));
    const auto conditional = value(formal_simplify(quotient, extended_context));
    CHECK(conditional.kind() == ResultKind::Conditional);
    CHECK(conditional.conditions().size() == 1);
    CHECK(conditional.conditions()[0].property == Property::Finite);
    const auto z = value(symbol("z", context));
    const auto fraction = value(divide(product, z, context));
    const auto fraction_facts = value(Assumptions::create({{fraction, Property::Nonzero}}, context));
    Context nonzero_fraction({}, {}, fraction_facts);
    CHECK(property(y, Property::Nonzero, nonzero_fraction) == Verdict::Proven);
    CHECK(property(z, Property::Nonzero, nonzero_fraction) == Verdict::Proven);
    const auto square = value(power(x, two, context));
    const auto square_facts = value(Assumptions::create({{square, Property::Nonzero}}, context));
    Context nonzero_square({}, {}, square_facts);
    CHECK(property(x, Property::Nonzero, nonzero_square) == Verdict::Proven);

    const auto three = value(integer(3, context));
    const auto yy = value(power(y, two, context));
    const auto unscaled = value(subtract(yy, x, context));
    const auto scaled = value(subtract(value(multiply(three, yy, context)), value(multiply(three, x, context)), context));
    const auto scaled_facts = value(Assumptions::create({{scaled, Property::Nonzero}}, context));
    Context nonzero_scaled({}, {}, scaled_facts);
    CHECK(property(unscaled, Property::Nonzero, nonzero_scaled) == Verdict::Proven);
    const auto rounded_three = value(import_binary64(3.0, context));
    const auto rounded_scaled = value(subtract(value(multiply(rounded_three, yy, context)),
        value(multiply(three, x, context)), context));
    const auto rounded_facts = value(Assumptions::create({{rounded_scaled, Property::Nonzero}}, context));
    Context rounded_context({}, {}, rounded_facts);
    CHECK(property(unscaled, Property::Nonzero, rounded_context) == Verdict::Undetermined);
    const auto forty_ninth = value(divide(value(integer(1, context)), value(integer(49, context)), context));
    const auto rounding_residual = value(subtract(value(multiply(rounded_three, forty_ninth, context)),
        value(multiply(three, forty_ninth, context)), context));
    CHECK(property(rounding_residual, Property::Nonzero, context) == Verdict::Proven);
    const auto numerator = value(parse("3*x-1", context));
    const auto zero_quotient = value(divide(numerator, yy, context));
    Context zero_fraction({}, {}, value(Assumptions::create(
        {{y, Property::Real}, {zero_quotient, Property::Zero}}, context)));
    for (const char *text : {"x-1/3", "1-3*x"})
        CHECK(property(value(parse(text, context)), Property::Zero, zero_fraction) == Verdict::Proven);
    CHECK(property(y, Property::Nonzero, zero_fraction) == Verdict::Proven);
    const Condition real_y{y, Property::Real};
    const Condition nonzero_numerator{numerator, Property::Nonzero};
    for (const bool reverse : {false, true}) {
        const auto invalid = Assumptions::create({reverse ? nonzero_numerator : real_y,
            {zero_quotient, Property::Zero}, reverse ? real_y : nonzero_numerator}, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::ConflictingRules);
    }
    const auto vanished = value(divide(x, value(infinity(InfinitySign::Positive, context)), context));
    Context infinite_denominator({}, {}, value(Assumptions::create(
        {{x, Property::Positive}, {vanished, Property::Zero}}, context)));
    CHECK(property(x, Property::Zero, infinite_denominator) == Verdict::Disproven);
    const auto forward = value(parse("(x+y)*(x-y)", context));
    const auto backward = value(parse("(x-y)*(x+y)", context));
    for (const auto sign : {Property::Positive, Property::Nonnegative, Property::Negative,
            Property::Nonpositive, Property::Zero, Property::Nonzero}) {
        Context commuted({}, {}, value(Assumptions::create(
            {{x, Property::Real}, {y, Property::Real}, {forward, sign}}, context)));
        const auto proof = value(query(backward, sign, commuted));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        {
            lmcas::detail::AssumptionScope binding(commuted, x, BindingDomain::Real);
            CHECK(property(backward, sign, commuted) == Verdict::Undetermined);
        }
        CHECK(property(backward, sign, commuted) == Verdict::Proven);
    }
    const auto opposite_products = Assumptions::create(
        {{forward, Property::Positive}, {backward, Property::Nonpositive}}, context);
    CHECK(!opposite_products && opposite_products.error().code == ErrorCode::ConflictingRules);
    return true;
}

bool number_properties() {
    Context context;
    const auto negative_zero = value(import_binary64(-0.0, context));
    CHECK(property(negative_zero, Property::Integer, context) == Verdict::Proven);
    CHECK(property(negative_zero, Property::Nonnegative, context) == Verdict::Proven);
    CHECK(property(negative_zero, Property::Positive, context) == Verdict::Disproven);
    CHECK(property(negative_zero, Property::Nonzero, context) == Verdict::Disproven);
    const auto fraction = value(exact("-0.000000000000000000000000000000000000000000000001", context));
    CHECK(property(fraction, Property::Nonzero, context) == Verdict::Proven);
    CHECK(property(fraction, Property::Integer, context) == Verdict::Disproven);
    CHECK(property(fraction, Property::Nonnegative, context) == Verdict::Disproven);
    const auto huge = value(exact("123456789012345678901234567890123456789012345678901234567890", context));
    CHECK(property(huge, Property::Integer, context) == Verdict::Proven);
    CHECK(property(huge, Property::Positive, context) == Verdict::Proven);
    const auto i = value(complex(value(integer(0, context)), value(integer(1, context)), context));
    CHECK(property(i, Property::Real, context) == Verdict::Disproven);
    CHECK(property(i, Property::Finite, context) == Verdict::Proven);
    CHECK(property(i, Property::ExtendedReal, context) == Verdict::Disproven);
    CHECK(property(huge, Property::Finite, context) == Verdict::Proven);
    CHECK(property(huge, Property::ExtendedReal, context) == Verdict::Proven);
    CHECK(property(i, Property::Nonzero, context) == Verdict::Proven);
    const auto imaginary_root = value(apply(Function::Sqrt, {value(integer(-1, context))}, context));
    CHECK(property(imaginary_root, Property::Real, context) == Verdict::Disproven);
    CHECK(property(imaginary_root, Property::Nonzero, context) == Verdict::Proven);
    return true;
}

bool exact_arithmetic() {
    Context context;
    for (const auto &example : std::vector<std::pair<const char *, const char *>>{
             {"x+x", "2*x"}, {"x*x", "x^2"}, {"x-x", "0"},
             {"(a+a)+a", "3*a"}, {"a+(a+a)", "3*a"}, {"a*(a*a)", "a^3"},
             {"x*(y*x)", "x^2*y"}, {"2*y+3*y-y", "4*y"},
             {"x*y+y*x", "2*(x*y)"}, {"x/2+x/3", "(5/6)*x"},
             {"sin(z)+sin(z)", "2*sin(z)"}, {"sin(z+z)", "sin(2*z)"},
             {"sqrt(8)", "2*sqrt(2)"}, {"sqrt(72)", "6*sqrt(2)"},
             {"sqrt(175)", "5*sqrt(7)"}, {"sqrt(50/9)", "(5/3)*sqrt(2)"},
             {"sqrt(8*x)", "2*sqrt(2*x)"}, {"sqrt(8)*sqrt(8)", "8"},
             {"sqrt(72)^2", "72"}, {"8^(1/2)", "2*sqrt(2)"},
             {"sqrt(-1)", "complex(0,1)"}, {"sqrt(-12)", "complex(0,2*sqrt(3))"}}) {
        const auto input = value(parse(example.first, context));
        const auto expected = value(parse(example.second, context));
        const auto normalized = value(normalize(input, context));
        CHECK(same_structure(normalized, expected));
        CHECK(same_structure(value(normalize(normalized, context)), expected));
        for (const auto &result : {value(simplify(input, context)), value(formal_simplify(input, context))}) {
            CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
            CHECK(same_structure(result.expression(), expected));
        }
    }
    for (const auto *text : {"x/x", "x^0", "0*(1/x)", "(1/x)-(1/x)", "sqrt(x^2)",
                             "sqrt(x)*sqrt(y)", "(x+1)*(x-1)", "(x+1)^1000000",
                             "sin(x)^2+cos(x)^2", "quantity(x,\"m\")"}) {
        const auto input = value(parse(text, context));
        CHECK(same_structure(value(normalize(input, context)), input));
    }
    const auto x = value(symbol("x", context));
    const auto sum = value(add(x, x, context));
    CHECK(sum.kind() == ExpressionKind::Add && same_structure(sum, value(parse("x+x", context))));
    CHECK(same_structure(value(decode(value(encode(sum, context)), context)), sum));
    const auto matrix_x = value(matrix(1, 1, {x}, context));
    const auto square = value(multiply(matrix_x, matrix_x, context));
    CHECK(same_structure(value(normalize(square, context)), square));
    const auto arbitrary = value(symbol("a", SymbolDomain::Value, context));
    const auto difference = value(subtract(arbitrary, arbitrary, context));
    CHECK(same_structure(value(normalize(difference, context)), difference));
    lmcas::detail::AssumptionScope bound(context, x, BindingDomain::Value);
    CHECK(same_structure(value(normalize(sum, context)), sum));
    return true;
}

bool deep_arithmetic() {
    Context setup;
    const auto x = value(symbol("x", setup));
    auto sum = x, product = x;
    auto distinct = x;
    std::size_t normalize_steps = 0;
    std::size_t sum_steps = 0, product_steps = 0;
    for (int n = 2; n <= 128; ++n) {
        sum = value(add(sum, x, setup));
        product = value(multiply(product, x, setup));
        distinct = value(multiply(distinct, value(symbol("x" + std::to_string(n), setup)), setup));
        if (n != 64 && n != 128) continue;
        const auto count = value(integer(n, setup));
        Context normalized;
        CHECK(same_structure(value(normalize(distinct, normalized)), distinct));
        if (normalize_steps) CHECK(normalized.steps_used() < 3 * normalize_steps);
        normalize_steps = normalized.steps_used();
        const auto check = [&](const Expression &input, const Expression &expected, std::size_t &steps) {
            Context context;
            const auto result = value(simplify(input, context));
            CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
            CHECK(same_structure(result.expression(), expected));
            // Doubling the chain must not rescan every preceding prefix.
            if (steps) CHECK(context.steps_used() < 3 * steps);
            steps = context.steps_used();
            CHECK(same_structure(value(normalize(input, setup)), expected));
            return true;
        };
        CHECK(check(sum, value(multiply(count, x, setup)), sum_steps));
        CHECK(check(product, value(power(x, count, setup)), product_steps));
    }
    const auto quotient = value(divide(x, x, setup));
    const auto with_hole = value(add(sum, quotient, setup));
    const auto expected = value(add(value(parse("128*x", setup)), quotient, setup));
    CHECK(same_structure(value(normalize(with_hole, setup)), expected));
    CHECK(same_structure(value(simplify(with_hole, setup)).expression(), expected));
    const auto formal = value(formal_simplify(with_hole, setup));
    CHECK(formal.kind() == ResultKind::Conditional && formal.conditions().size() == 1);
    CHECK(formal.conditions()[0].property == Property::Nonzero && formal.conditions()[0].truth);
    CHECK(same_structure(formal.conditions()[0].subject, x));
    CHECK(same_structure(formal.expression(), value(parse("1+128*x", setup))));

    for (bool depth : {false, true}) {
        Budget budget;
        if (depth) budget.max_depth = 127;
        else budget.max_output_nodes = 254;
        Context limited(budget);
        const auto normalized = normalize(sum, limited);
        const auto reduced = simplify(sum, limited);
        CHECK(!normalized && normalized.error().code == ErrorCode::ResourceLimit);
        CHECK(!reduced && reduced.error().code == ErrorCode::ResourceLimit);
    }
    return true;
}

bool cancellation() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto one = value(integer(1, context));
    const auto zero = value(integer(0, context));
    const auto quotient = value(divide(x, x, context));
    const auto preserved = value(simplify(quotient, context));
    CHECK(preserved.kind() == ResultKind::Value);
    CHECK(same_structure(preserved.expression(), quotient));
    CHECK(preserved.conditions().empty());
    const auto conditional = value(formal_simplify(quotient, context));
    CHECK(conditional.kind() == ResultKind::Conditional);
    CHECK(is_number(conditional.expression(), 1, context));
    CHECK(conditional.conditions().size() == 1);
    CHECK(conditional.conditions()[0].property == Property::Nonzero);
    CHECK(conditional.conditions()[0].truth);
    CHECK(same_structure(conditional.conditions()[0].subject, x));

    const auto nonzero = value(Assumptions::create({{x, Property::Nonzero}}, context));
    Context nonzero_context({}, {}, nonzero);
    const auto cancelled = value(simplify(quotient, nonzero_context));
    CHECK(cancelled.kind() == ResultKind::Value && cancelled.conditions().empty());
    CHECK(is_number(cancelled.expression(), 1, context));
    const auto inverse = value(divide(one, x, context));
    const auto zero_product = value(multiply(zero, inverse, context));
    CHECK(same_structure(value(simplify(zero_product, context)).expression(), zero_product));
    const auto formal_zero = value(formal_simplify(zero_product, context));
    CHECK(formal_zero.kind() == ResultKind::Conditional);
    CHECK(is_number(formal_zero.expression(), 0, context));
    CHECK(formal_zero.conditions()[0].property == Property::Defined);
    CHECK(is_number(value(simplify(zero_product, nonzero_context)).expression(), 0, context));

    const auto reciprocal_power = value(power(x, value(integer(-1, context)), context));
    const auto inverse_product = value(multiply(x, reciprocal_power, context));
    CHECK(same_structure(value(simplify(inverse_product, context)).expression(), inverse_product));
    CHECK(is_number(value(simplify(inverse_product, nonzero_context)).expression(), 1, context));
    const auto y = value(symbol("y", context));
    const auto numerator = value(divide(one, y, context));
    const auto fraction = value(divide(numerator, x, context));
    Context finite_context({}, {}, value(Assumptions::create(
        {{x, Property::Nonzero}, {y, Property::Nonzero}}, context)));
    for (const bool reverse : {false, true}) {
        const auto product = reverse ? value(multiply(fraction, x, context)) :
            value(multiply(x, fraction, context));
        CHECK(same_structure(value(simplify(product, context)).expression(), product));
        CHECK(same_structure(value(simplify(product, nonzero_context)).expression(), product));
        const auto reduced = value(simplify(product, finite_context));
        CHECK(reduced.kind() == ResultKind::Value && reduced.conditions().empty());
        CHECK(same_structure(reduced.expression(), numerator));
    }
    for (const bool reverse : {false, true}) {
        const auto difference = value(subtract(x, numerator, context));
        const auto nested = reverse ? value(add(numerator, difference, context)) :
            value(add(difference, numerator, context));
        CHECK(same_structure(value(simplify(nested, context)).expression(), nested));
        Context nonzero_y({}, {}, value(Assumptions::create({{y, Property::Nonzero}}, context)));
        const auto reduced = value(simplify(nested, nonzero_y));
        CHECK(reduced.conditions().empty() && same_structure(reduced.expression(), x));
    }
    Context real_context({}, {}, value(Assumptions::create(
        {{x, Property::Nonzero}, {y, Property::Real}}, context)));
    const auto square = value(multiply(y, y, context));
    const auto radicand = value(multiply(x, value(divide(square, x, context)), context));
    const auto root = value(simplify(value(apply(Function::Sqrt, radicand, context)), real_context));
    CHECK(root.conditions().empty());
    CHECK(same_structure(root.expression(), value(apply(Function::Abs, y, context))));
    const auto zeroth = value(power(x, zero, context));
    CHECK(same_structure(value(simplify(zeroth, context)).expression(), zeroth));
    CHECK(is_number(value(simplify(zeroth, nonzero_context)).expression(), 1, context));
    Context positive_context({}, {}, value(Assumptions::create({{x, Property::Positive}}, context)));
    for (const char *text : {"((6+16*x)-2)-4", "(16*x+6)-(2+4)", "(6+x)-6"}) {
        const auto reduced = value(formal_simplify(value(parse(text, context)), positive_context));
        CHECK(reduced.conditions().empty());
        CHECK(property(reduced.expression(), Property::Positive, positive_context) == Verdict::Proven);
    }
    const auto rounded_one = value(approximate(one, 1, context));
    const auto rounded_difference = value(subtract(value(add(rounded_one, x, context)), rounded_one, context));
    const auto rounded_preserved = value(formal_simplify(rounded_difference, context));
    const auto small = value(parse("1/100", context));
    const auto rounded_at_small = value(substitute(rounded_preserved.expression(), value(rule(x, small, context)), context));
    CHECK(is_number(value(approximate(rounded_at_small, 1, context)), 0, context));

    const auto zero_quotient = replace_leaf(quotient, zero, context);
    CHECK(property(zero_quotient, Property::Defined, context) == Verdict::Disproven);
    const auto undefined_simplification = simplify(zero_quotient, context);
    CHECK(!undefined_simplification && undefined_simplification.error().code == ErrorCode::Domain);
    const auto undefined_equality = equivalent(zero_quotient, zero_quotient, context);
    CHECK(!undefined_equality && undefined_equality.error().code == ErrorCode::Domain);
    const auto raw_zero_power = replace_leaf(value(power(x, x, context)), zero, context);
    CHECK(property(raw_zero_power, Property::Defined, context) == Verdict::Disproven);
    const auto zero_power = power(zero, zero, context);
    CHECK(!zero_power && zero_power.error().code == ErrorCode::Domain);
    const auto negative_power = power(zero, value(integer(-1, context)), context);
    CHECK(!negative_power && negative_power.error().code == ErrorCode::Domain);
    return true;
}

bool principal_functions() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context));
    const auto one = value(integer(1, context));
    const auto two = value(integer(2, context));
    const auto square = value(power(x, two, context));
    const auto root = value(apply(Function::Sqrt, {square}, context));
    CHECK(same_structure(value(simplify(root, context)).expression(), root));
    CHECK(property(root, Property::Real, context) == Verdict::Undetermined);
    const auto real_facts = value(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, real_facts);
    const auto absolute = value(simplify(root, real_context));
    CHECK(absolute.expression().function() == Function::Abs);
    CHECK(same_structure(value(absolute.expression().child(0)), x));
    CHECK(property(root, Property::Real, real_context) == Verdict::Proven);
    const auto nonnegative = value(Assumptions::create({{x, Property::Nonnegative}}, context));
    Context nonnegative_context({}, {}, nonnegative);
    CHECK(same_structure(value(simplify(root, nonnegative_context)).expression(), x));
    const auto negative = value(Assumptions::create({{x, Property::Real}, {x, Property::Nonnegative, false}}, context));
    Context negative_context({}, {}, negative);
    const auto abs_x = value(apply(Function::Abs, {x}, context));
    CHECK(same_structure(value(simplify(abs_x, negative_context)).expression(), value(negate(x, context))));
    const auto y = value(symbol("y", context));
    const auto difference = value(parse("abs(3*x-y)", context));
    const auto equal = value(relations::relation(RelationOp::Equal, y, value(parse("3*x", context)), context));
    const auto shared = value(Assumptions::create({{x, Property::Real}, {y, Property::Real}}, context));
    {
        Context::AssumptionOverride use(context, value(shared->with_facts({{equal, Property::Truth}}, context)));
        CHECK(is_number(value(simplify(difference, context)).expression(), 0, context));
    }
    Context unrestricted({}, {}, shared);
    CHECK(same_structure(value(simplify(difference, unrestricted)).expression(), difference));

    const auto rational_root = value(rational(value(integer(5, context)), value(integer(7, context)), context));
    for (const auto sign : {1, -1}) {
        const auto input = value(rational(value(integer(sign * 25, context)), value(integer(49, context)), context));
        const auto result = value(simplify(value(apply(Function::Sqrt, input, context)), context));
        const auto expected = sign > 0 ? rational_root : value(complex(zero, rational_root, context));
        CHECK(result.kind() == ResultKind::Value && result.expression().precision() == 0);
        CHECK(value(numeric_equal(result.expression(), expected, context)));
    }
    for (const auto &parts : {std::pair<int, int>{2, 9}, std::pair<int, int>{9, 2}}) {
        const auto input = value(rational(value(integer(parts.first, context)), value(integer(parts.second, context)), context));
        const auto call = value(apply(Function::Sqrt, input, context));
        CHECK(same_structure(value(simplify(call, context)).expression(), call));
    }
    const auto large_root = value(exact("123456789012345678901", context));
    const auto large_square = value(multiply(large_root, large_root, context));
    CHECK(value(numeric_equal(value(simplify(value(apply(Function::Sqrt, large_square, context)), context)).expression(),
                              large_root, context)));
    const auto sqrt_two = value(apply(Function::Sqrt, two, context));
    CHECK(value(numeric_equal(value(simplify(value(multiply(sqrt_two, sqrt_two, context)), context)).expression(),
                              two, context)));
    const auto sqrt_negative_two = value(apply(Function::Sqrt, value(negate(two, context)), context));
    CHECK(value(numeric_equal(value(simplify(value(multiply(sqrt_negative_two, sqrt_negative_two, context)),
                                            context)).expression(), value(negate(two, context)), context)));
    const auto scaled_roots = value(multiply(value(multiply(value(integer(3, context)), sqrt_two, context)),
                                             value(multiply(value(integer(5, context)), sqrt_two, context)), context));
    const auto scaled_proof = value(equivalent(scaled_roots, value(integer(30, context)), context));
    CHECK(scaled_proof.verdict() == Verdict::Proven && scaled_proof.conditions().empty());
    const auto rounded_root = value(apply(Function::Sqrt, value(approximate(two, 15, context)), context));
    const auto rounded_square = value(simplify(value(multiply(rounded_root, rounded_root, context)), context)).expression();
    CHECK(rounded_square.precision() == 15);
    CHECK(value(numeric_equal(rounded_square, value(exact("2.00000000000001", context)), context)));

    const auto denominator = value(add(square, one, real_context));
    const auto projection = value(subtract(
        value(multiply(value(subtract(one, value(divide(square, denominator, real_context)), real_context)),
                       x, real_context)),
        value(divide(x, denominator, real_context)), real_context));
    const auto projection_proof = value(equivalent(projection, zero, real_context));
    CHECK(projection_proof.verdict() == Verdict::Proven && projection_proof.conditions().empty());
    const auto unconstrained_projection = value(equivalent(projection, zero, context));
    CHECK(unconstrained_projection.verdict() != Verdict::Proven || !unconstrained_projection.conditions().empty());
    const auto squared_norm = value(multiply(x, x, context));
    const auto projection_facts = value(Assumptions::create({{x, Property::Real}, {squared_norm, Property::Positive}},
                                                           context));
    Context projection_context({}, {}, projection_facts);
    const auto doubled = value(multiply(two, x, projection_context));
    const auto coefficient = value(divide(value(multiply(x, doubled, projection_context)), squared_norm, projection_context));
    const auto dependent = value(subtract(doubled, value(multiply(coefficient, x, projection_context)), projection_context));
    const auto dependence_proof = value(equivalent(value(multiply(dependent, dependent, projection_context)), zero,
                                                   projection_context));
    CHECK(dependence_proof.verdict() == Verdict::Proven && dependence_proof.conditions().empty());

    for (const auto function : {Function::Ln, Function::Log10}) {
        const auto logarithm = value(apply(function, {x}, context));
        CHECK(property(logarithm, Property::Defined, context) == Verdict::Undetermined);
        const auto nonzero = value(Assumptions::create({{x, Property::Nonzero}}, context));
        Context nonzero_context({}, {}, nonzero);
        CHECK(property(logarithm, Property::Defined, nonzero_context) == Verdict::Proven);
        CHECK(property(logarithm, Property::Real, negative_context) == Verdict::Disproven);
        const auto positive = value(Assumptions::create({{x, Property::Positive}}, context));
        Context positive_context({}, {}, positive);
        CHECK(property(logarithm, Property::Real, positive_context) == Verdict::Proven);
        const auto log_zero = replace_leaf(logarithm, zero, context);
        CHECK(property(log_zero, Property::Defined, context) == Verdict::Disproven);
        const auto invalid_property = query(log_zero, Property::Real, context);
        CHECK(!invalid_property && invalid_property.error().code == ErrorCode::Domain);
        const auto invalid_call = apply(function, {zero}, context);
        CHECK(!invalid_call && invalid_call.error().code == ErrorCode::Domain);
        CHECK(is_number(value(simplify(value(apply(function, {one}, context)), context)).expression(), 0, context));
    }
    for (const auto function : {Function::Sin, Function::Cos, Function::Exp}) {
        const auto call = value(apply(function, {x}, context));
        CHECK(property(call, Property::Defined, context) == Verdict::Proven);
        CHECK(property(call, Property::Real, real_context) == Verdict::Proven);
    }
    const auto sine = value(apply(Function::Sin, {x}, context));
    const auto cosine = value(apply(Function::Cos, {x}, context));
    const auto identity = value(add(value(power(sine, two, context)), value(power(cosine, two, context)), context));
    CHECK(is_number(value(simplify(identity, context)).expression(), 1, context));
    CHECK(value(equivalent(identity, one, context)).verdict() == Verdict::Proven);
    const auto exponential = value(apply(Function::Exp, {x}, context));
    const auto log_exp = value(apply(Function::Ln, {exponential}, context));
    CHECK(same_structure(value(simplify(log_exp, context)).expression(), log_exp));
    CHECK(same_structure(value(simplify(log_exp, real_context)).expression(), x));
    const auto above_one = value(subtract(value(apply(Function::Exp, one, context)), one, context));
    CHECK(property(above_one, Property::Positive, context) == Verdict::Proven);
    const auto below_one = value(subtract(value(apply(Function::Exp, value(integer(-1, context)), context)), one, context));
    CHECK(property(below_one, Property::Nonnegative, context) == Verdict::Disproven);
    CHECK(property(value(subtract(exponential, one, context)), Property::Positive, real_context) == Verdict::Undetermined);
    const auto unknown_identity = equivalent(log_exp, x, context);
    CHECK(unknown_identity && unknown_identity.value().verdict() == Verdict::Undetermined);
    const auto logarithm = value(apply(Function::Ln, {x}, context));
    const auto exp_log = value(apply(Function::Exp, {logarithm}, context));
    CHECK(same_structure(value(simplify(exp_log, context)).expression(), exp_log));
    CHECK(value(formal_simplify(exp_log, context)).kind() == ResultKind::Conditional);
    CHECK(is_number(value(simplify(value(apply(Function::Sin, {zero}, context)), context)).expression(), 0, context));
    CHECK(is_number(value(simplify(value(apply(Function::Cos, {zero}, context)), context)).expression(), 1, context));
    CHECK(is_number(value(simplify(value(apply(Function::Exp, {zero}, context)), context)).expression(), 1, context));
    CHECK(is_number(value(simplify(value(apply(Function::Log10, {value(integer(10, context))}, context)), context)).expression(), 1, context));
    return true;
}

bool circular_reductions() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto reduced = [&](const char *text) {
        return value(simplify(value(parse(text, context)), context)).expression();
    };
    for (const auto &item : {
             std::pair<const char *, const char *>{"abs(-cos(3*x+1))", "acos(-1)/3"},
             {"abs(3*sin(4*x))", "acos(-1)/4"}, {"sin(x)^4", "acos(-1)"},
             {"cos(x)^3", "2*acos(-1)"}, {"abs(1+sin(x))", "2*acos(-1)"},
             {"abs(tan(x))", "acos(-1)"}}) {
        const auto result = value(periodicity(value(parse(item.first, context)), x, context));
        CHECK(result.proof.verdict() == Verdict::Proven && result.proof.conditions().empty());
        CHECK(result.period && same_structure(*result.period, reduced(item.second)));
    }
    for (const auto &item : {
             std::pair<const char *, const char *>{"atan(tan(-17*acos(-1)/11))", "5*acos(-1)/11"},
             {"asin(sin(9*acos(-1)/7))", "-2*acos(-1)/7"},
             {"acos(cos(-11*acos(-1)/7))", "3*acos(-1)/7"},
             {"cos(7*acos(-1)/12)*sin(7*acos(-1)/12)", "-1/4"}})
        CHECK(same_structure(reduced(item.first), reduced(item.second)));
    CHECK(reduced("atan(tan(x))").function() == Function::Atan);
    return true;
}

bool real_normalization() {
    Context context;
    const auto z = value(symbol("z", context)), b = value(symbol("b", context));
    const auto two = value(integer(2, context));
    const auto facts = value(Assumptions::create({{z, Property::Real}, {b, Property::Real}}, context));
    Context real_context({}, {}, facts);
    for (const auto *text : {"3*z-2", "sin(5*z+b)", "cos(2*z-b)"}) {
        const auto input = value(parse(text, context));
        const auto root = value(apply(Function::Sqrt, value(power(input, two, context)), context));
        const auto absolute = value(apply(Function::Abs, input, context));
        const auto normalized = value(simplify(root, real_context));
        CHECK(normalized.conditions().empty());
        CHECK(same_structure(normalized.expression(), absolute));
        const auto log_exp = value(apply(Function::Ln, value(apply(Function::Exp, input, context)), context));
        const auto logarithm = value(simplify(log_exp, real_context));
        CHECK(logarithm.conditions().empty() && same_structure(logarithm.expression(), input));
    }
    const auto a = value(symbol("a", context));
    const auto positive = value(Assumptions::create({{a, Property::Positive}, {z, Property::Real},
                                                    {b, Property::Real}}, context));
    Context positive_context({}, {}, positive);
    for (const auto *text : {"a", "a+2", "exp(3*z+b)"}) {
        const auto base = value(parse(text, context));
        const auto logarithm = value(apply(Function::Ln, base, context));
        const auto exp_log = value(apply(Function::Exp, logarithm, context));
        const auto exponential = value(simplify(exp_log, positive_context));
        CHECK(exponential.conditions().empty() && same_structure(exponential.expression(), base));
    }
    for (const auto *text : {"ln(a)", "exp(z)+b^2"}) {
        const auto coefficient = value(parse(text, context));
        const auto sine = value(parse("sin((3*z+b)/2)", context));
        const auto cosine = value(parse("cos((3*z+b)/2)", context));
        const auto product = value(multiply(std::vector<Expression>{two, cosine, coefficient, sine}, context));
        const auto expected = value(multiply(coefficient, value(parse("sin(3*z+b)", context)), context));
        const auto identity = value(equivalent(product, expected, positive_context));
        CHECK(identity.verdict() == Verdict::Proven && identity.conditions().empty());
    }
    for (const auto function : {Function::Ln, Function::Log10}) {
        for (const auto *text : {"1/2", "2/3", "7/11"}) {
            const auto argument = value(parse(text, context));
            const auto reciprocal = value(divide(value(integer(1, context)), argument, context));
            const auto source = value(apply(function, argument, context));
            const auto expected = value(negate(value(apply(function, reciprocal, context)), context));
            const auto normalized = value(simplify(source, context));
            CHECK(normalized.conditions().empty() && same_structure(normalized.expression(), expected));
        }
        for (const auto *text : {"-2/3", "complex(0,1/2)", "complex(1/3,1/2)"}) {
            const auto source = value(apply(function, value(parse(text, context)), context));
            const auto normalized = value(simplify(source, context));
            CHECK(normalized.conditions().empty() && same_structure(normalized.expression(), source));
        }
    }
    const auto rounded_log = value(simplify(value(parse("ln(approximate(2/3,3))", context)), context));
    CHECK(rounded_log.conditions().empty() && rounded_log.expression().precision() == 3);
    CHECK(value(numeric_compare(rounded_log.expression(), value(parse("-405/1000", context)), context)) == 0);
    const auto principal = value(parse("ln(z^2)", context));
    CHECK(same_structure(value(simplify(principal, context)).expression(), principal));
    const auto hole = replace_leaf(value(parse("exp(ln(a))", context)), value(integer(0, context)), context);
    const auto undefined = simplify(hole, context);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    return true;
}

bool logarithm_identities() {
    Context context;
    const auto zero = value(integer(0, context));
    const auto ratio = value(simplify(value(parse("(-3*ln(1/8))/(2*ln(4))", context)), context));
    CHECK(ratio.conditions().empty() && value(numeric_equal(ratio.expression(), value(parse("9/4", context)), context)));
    for (const auto &identity : {
             std::pair<const char *, const char *>{
                 "((-1/4*ln(4))+((1/8*acos(-1))+(1/2*ln(1/2*sqrt(2)))))-(-1/4*ln(8))", "acos(-1)/8"},
             {"ln(9)/2-ln(3)", "0"},
             {"ln(5/7)+ln(7/11)", "ln(5/11)"},
             {"3*ln(sqrt(13))/7", "3*ln(13)/14"},
             {"ln(25)/6+ln(125)/9", "2*ln(5)/3"}}) {
        const auto proof = value(equivalent(value(parse(identity.first, context)),
                                            value(parse(identity.second, context)), context));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    const auto a = value(symbol("a", context)), b = value(symbol("b", context));
    const auto facts = value(Assumptions::create({{a, Property::Positive}, {b, Property::Positive}}, context));
    Context positive({}, {}, facts);
    for (const auto *text : {"ln(a*b)-ln(a)-ln(b)",
                             "ln(a/b)-ln(a)+ln(b)",
                             "ln(a^(2/3))-2*ln(a)/3",
                             "ln(sqrt(a*b))/5-ln(a)/10-ln(b)/10"}) {
        const auto input = value(parse(text, context));
        const auto proof = value(equivalent(input, zero, positive));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
        const auto unknown = value(equivalent(input, zero, context));
        CHECK(unknown.verdict() != Verdict::Proven || !unknown.conditions().empty());
    }
    for (const auto *text : {"ln(-3)+ln(-7)-ln(21)",
                             "2*ln(complex(0,-1))-ln(-1)",
                             "ln((-2)^2)-2*ln(-2)"}) {
        const auto proof = value(equivalent(value(parse(text, context)), zero, context));
        CHECK(proof.verdict() != Verdict::Proven);
    }
    const auto nonnegative = value(Assumptions::create({{a, Property::Nonnegative}}, context));
    Context boundary({}, {}, nonnegative);
    const auto identity = value(parse("ln(a^2)-2*ln(a)", context));
    const auto hole = value(equivalent(identity, zero, boundary));
    CHECK(hole.verdict() != Verdict::Proven || !hole.conditions().empty());
    const auto undefined = replace_leaf(value(parse("ln(a)", context)), zero, context);
    const auto rejected = equivalent(undefined, zero, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    const auto input = value(parse("ln(9)/2-ln(3)", context));
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    const auto exhausted = equivalent(input, zero, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = equivalent(input, zero, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto rounded = value(parse("2*ln(approximate(7,3))-ln(approximate(49,3))", context));
    const auto rounded_proof = value(equivalent(rounded, zero, context));
    CHECK(rounded_proof.verdict() == Verdict::Disproven && rounded_proof.conditions().empty());
    return true;
}

bool nested_powers() {
    Context context;
    const auto z = value(symbol("z", context));
    for (const auto &exponents : {std::pair<int, int>{2, 3}, {3, 4}, {5, 7}}) {
        const auto inner = value(integer(exponents.first, context));
        const auto outer = value(integer(exponents.second, context));
        for (const auto *text : {"z", "3*z-2"}) {
            const auto base = value(parse(text, context));
            const auto nested = value(power(value(power(base, inner, context)), outer, context));
            const auto normalized = value(simplify(nested, context));
            const auto expected = value(power(base, value(integer(exponents.first * exponents.second, context)), context));
            CHECK(normalized.conditions().empty() && same_structure(normalized.expression(), expected));
        }
        const auto nested = value(power(value(power(z, inner, context)), outer, context));
        const auto zero = value(integer(0, context));
        CHECK(is_number(value(simplify(replace_leaf(nested, zero, context), context)).expression(), 0, context));
    }
    const auto m = value(symbol("m", context)), n = value(symbol("n", context));
    const auto integers = value(Assumptions::create({{m, Property::PositiveInteger}, {n, Property::PositiveInteger}},
                                                   context));
    Context integer_context({}, {}, integers);
    const auto symbolic = value(power(value(power(z, m, context)), n, context));
    const auto normalized = value(simplify(symbolic, integer_context));
    CHECK(normalized.conditions().empty());
    CHECK(same_structure(normalized.expression(), value(power(z, value(multiply(m, n, context)), context))));
    const auto negative = value(parse("(z^2)^(-3)", context));
    CHECK(same_structure(value(simplify(negative, context)).expression(), negative));
    const auto conditional = value(formal_simplify(negative, context));
    CHECK(conditional.kind() == ResultKind::Conditional && conditional.conditions().size() == 1);
    CHECK(conditional.conditions()[0].property == Property::Nonzero);
    CHECK(same_structure(conditional.conditions()[0].subject, z));
    CHECK(same_structure(conditional.expression(), value(parse("z^(-6)", context))));
    const auto real = value(Assumptions::create({{z, Property::Real}}, context));
    Context real_context({}, {}, real);
    const auto square_root = value(simplify(value(parse("(z^2)^(1/2)", context)), real_context));
    CHECK(square_root.conditions().empty());
    CHECK(same_structure(value(simplify(square_root.expression(), real_context)).expression(),
                         value(apply(Function::Abs, z, context))));
    for (const auto &example : {
            std::pair<const char *, const char *>{"sign(z)*abs(z)", "z"},
            {"abs(z)*sign(z)", "z"}, {"sign(z)^3", "sign(z)"},
            {"z*sign(z)", "abs(z)"}, {"sign(z)*z", "abs(z)"},
            {"(2*z)*sign(z)", "2*abs(z)"},
            {"sign(z)*(z*sin(z))", "sin(z)*abs(z)"},
            {"(sin(z)*sign(z))*z", "sin(z)*abs(z)"}}) {
        const auto normalized = value(simplify(value(parse(example.first, context)), real_context));
        CHECK(normalized.conditions().empty());
        CHECK(same_structure(normalized.expression(), value(parse(example.second, context))));
        CHECK(is_number(value(simplify(replace_leaf(normalized.expression(), value(integer(0, context)), context),
                                       context)).expression(), 0, context));
    }
    const auto even_sign = value(formal_simplify(value(parse("sign(z)^2", context)), real_context));
    CHECK(even_sign.conditions().empty());
    CHECK(is_number(value(simplify(replace_leaf(even_sign.expression(), value(integer(0, context)), context),
                                   context)).expression(), 0, context));
    Context nonzero_real({}, {}, value(Assumptions::create({{z, Property::Nonzero}}, real_context)));
    const auto unit_sign = value(simplify(value(parse("sign(z)^2", context)), nonzero_real));
    CHECK(unit_sign.conditions().empty() && is_number(unit_sign.expression(), 1, context));
    for (const auto &example : {
            std::pair<const char *, const char *>{"z^(1/3)*z^(1/3)", "z^(2/3)"},
            {"z^(1/3)*z^(2/3)", "z"}, {"sqrt(z)*z^(1/3)", "z^(5/6)"},
            {"z*z^(1/3)", "z^(4/3)"}, {"(z^(1/3))^2", "z^(2/3)"},
            {"(z^(2/3))^3", "z^2"}}) {
        const auto product = value(parse(example.first, context));
        const auto combined = value(simplify(product, context));
        CHECK(combined.conditions().empty());
        CHECK(same_structure(combined.expression(), value(parse(example.second, context))));
        CHECK(is_number(value(simplify(replace_leaf(product, value(integer(0, context)), context),
                                       context)).expression(), 0, context));
    }
    const auto reciprocal_product = value(formal_simplify(
        value(parse("z^(-1/3)*z^(1/3)", context)), context));
    CHECK(is_number(reciprocal_product.expression(), 1, context));
    CHECK(reciprocal_product.conditions().size() == 1);
    CHECK(reciprocal_product.conditions()[0].property == Property::Nonzero);
    CHECK(same_structure(reciprocal_product.conditions()[0].subject, z));
    const auto regrouped = value(formal_simplify(
        value(parse("4*z^(-5/6)*(z*sqrt(z))", context)), context));
    CHECK(same_structure(regrouped.expression(), value(parse("4*z^(2/3)", context))));
    CHECK(regrouped.conditions().size() == 1);
    CHECK(regrouped.conditions()[0].property == Property::Nonzero);
    CHECK(same_structure(regrouped.conditions()[0].subject, z));
    const auto ratio = value(parse("(3*z+2)/(z+4)", context));
    const auto ratio_facts = value(Assumptions::create({{ratio, Property::Nonnegative},
        {value(parse("z+4", context)), Property::Nonzero}}, real_context));
    Context ratio_context({}, {}, ratio_facts);
    const auto scaled_radical = value(equivalent(value(parse("sqrt((12*z+8)/(z+4))", context)),
        value(parse("2*sqrt((3*z+2)/(z+4))", context)), ratio_context));
    CHECK(scaled_radical.verdict() == Verdict::Proven && scaled_radical.conditions().empty());
    return true;
}

bool equality_and_rounding() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context)), two = value(integer(2, context));
    CHECK(value(equivalent(one, two, context)).verdict() == Verdict::Disproven);
    CHECK(value(equivalent(x, y, context)).verdict() == Verdict::Undetermined);
    CHECK(value(equivalent(x, value(add(x, zero, context)), context)).verdict() == Verdict::Proven);
    CHECK(value(equivalent(value(add(x, y, context)), value(add(y, x, context)), context)).verdict() == Verdict::Proven);
    CHECK(value(equivalent(value(multiply(x, y, context)), value(multiply(y, x, context)), context)).verdict() == Verdict::Proven);
    const auto inverse = value(divide(one, x, context));
    const auto identity = value(equivalent(inverse, inverse, context));
    CHECK(identity.verdict() == Verdict::Proven && identity.conditions().size() == 1);
    CHECK(identity.conditions()[0].property == Property::Defined);
    const auto quotient = value(divide(x, x, context));
    const auto conditional = value(equivalent(quotient, one, context));
    CHECK(conditional.verdict() == Verdict::Proven && !conditional.conditions().empty());
    const auto positive = value(Assumptions::create({{x, Property::Positive}}, context));
    Context positive_context({}, {}, positive);
    CHECK(value(equivalent(x, zero, positive_context)).verdict() == Verdict::Disproven);

    const auto low = value(approximate(value(integer(1000000, context)), 3, context));
    const auto low_one = value(approximate(one, 3, context));
    const auto high_one = value(approximate(one, 15, context));
    const auto left = value(add(value(add(low, low_one, context)), high_one, context));
    const auto right = value(add(low, value(add(low_one, high_one, context)), context));
    CHECK(is_number(left, 1000001, context));
    CHECK(is_number(right, 1000002, context));
    CHECK(value(equivalent(left, right, context)).verdict() == Verdict::Disproven);
    const auto symbolic = value(add(low, value(add(x, low_one, context)), context));
    const auto before = value(encode(symbolic, context));
    CHECK(value(encode(value(simplify(symbolic, context)).expression(), context)) == before);
    CHECK(value(encode(value(formal_simplify(symbolic, context)).expression(), context)) == before);
    const auto regrouped = value(add(value(add(low, x, context)), low_one, context));
    CHECK(value(equivalent(symbolic, regrouped, context)).verdict() == Verdict::Undetermined);
    const auto approximate_zero = value(subtract(value(approximate(x, 3, context)), value(approximate(x, 3, context)), context));
    CHECK(same_structure(value(simplify(approximate_zero, context)).expression(), approximate_zero));
    return true;
}

bool numeric_complex_equality() {
    Context context;
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto half = value(rational(one, value(integer(2, context)), context));
    const auto third = value(rational(one, value(integer(3, context)), context));
    const auto exact_complex = value(complex(half, third, context));
    const auto low = value(complex(value(approximate(half, 15, context)), third, context));
    const auto high = value(complex(value(approximate(half, 100, context)), third, context));
    const auto finite_complex = value(complex(half, value(approximate(value(exact("0.3", context)), 15, context)), context));
    Budget coefficient_budget;
    coefficient_budget.max_integer_bits = 1;
    Context short_coefficients(coefficient_budget);
    const auto coefficient_limit = equivalent(exact_complex, finite_complex, short_coefficients);
    CHECK(!coefficient_limit && coefficient_limit.error().code == ErrorCode::ResourceLimit);
    CHECK(!same_structure(low, high));
    CHECK(value(numeric_equal(low, high, context)));
    for (const auto &operand : {exact_complex, low, high}) {
        const auto proof = value(equivalent(operand, high, context));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    for (const std::int64_t precision : {15, 100}) {
        const auto rounded = value(approximate(exact_complex, precision, context));
        CHECK(value(equivalent(exact_complex, rounded, context)).verdict() == Verdict::Disproven);
        const auto finite = value(exact("0." + std::string(static_cast<std::size_t>(precision), '3'), context));
        CHECK(value(equivalent(rounded, value(complex(half, finite, context)), context)).verdict() == Verdict::Proven);
        CHECK(value(equivalent(low, value(complex(half, one, context)), context)).verdict() == Verdict::Disproven);
        CHECK(value(equivalent(low, value(complex(one, third, context)), context)).verdict() == Verdict::Disproven);
        CHECK(value(equivalent(rounded, half, context)).verdict() == Verdict::Disproven);
    }
    const auto negative_zero = value(import_binary64(-0.0, context));
    const auto real = value(complex(half, negative_zero, context));
    const auto nested_zero = value(complex(negative_zero, negative_zero, context));
    const auto nested = value(complex(real, nested_zero, context));
    CHECK(!same_structure(nested, half));
    CHECK(value(equivalent(nested, half, context)).verdict() == Verdict::Proven);
    CHECK(value(equivalent(nested_zero, zero, context)).verdict() == Verdict::Proven);
    CHECK(value(equivalent(nested, one, context)).verdict() == Verdict::Disproven);
    const auto x = value(symbol("x", context));
    const auto symbolic_low = value(complex(x, value(approximate(one, 15, context)), context));
    const auto symbolic_high = value(complex(x, value(approximate(one, 100, context)), context));
    CHECK(value(equivalent(symbolic_low, symbolic_high, context)).verdict() == Verdict::Undetermined);

    for (int limit = 0; limit != 3; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_depth = 1;
        Context bounded(budget);
        const auto exhausted = equivalent(nested, half, bounded);
        CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    }
    Context cancelled;
    cancelled.cancel();
    const auto stopped = equivalent(low, high, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread other([&] {
        const auto result = equivalent(low, high, context);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    other.join();
    CHECK(wrong_thread);
    return true;
}

bool complex_domains() {
    Context context;
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto x = value(symbol("x", context));
    const auto i = value(complex(zero, one, context));
    const auto positive_real_part = value(complex(one, one, context));
    const auto extended_zero = value(power(zero, positive_real_part, context));
    CHECK(property(extended_zero, Property::Defined, context) == Verdict::Proven);
    CHECK(is_number(value(simplify(extended_zero, context)).expression(), 0, context));
    const auto imaginary_power = power(zero, i, context);
    CHECK(!imaginary_power && imaginary_power.error().code == ErrorCode::Domain);
    const auto negative_real_part = value(complex(value(integer(-1, context)), one, context));
    const auto negative_power = power(zero, negative_real_part, context);
    CHECK(!negative_power && negative_power.error().code == ErrorCode::Domain);
    const auto unknown_power = value(power(zero, x, context));
    const auto nonreal = value(Assumptions::create({{x, Property::Real, false}}, context));
    Context nonreal_context({}, {}, nonreal);
    CHECK(property(unknown_power, Property::Defined, nonreal_context) == Verdict::Undetermined);
    const auto invalid_complex = complex(i, zero, context);
    CHECK(!invalid_complex && invalid_complex.error().code == ErrorCode::Domain);
    const auto partial_complex = value(complex(x, zero, context));
    CHECK(property(partial_complex, Property::Defined, context) == Verdict::Undetermined);
    CHECK(same_structure(value(simplify(partial_complex, context)).expression(), partial_complex));
    const auto formal = value(formal_simplify(partial_complex, context));
    CHECK(formal.kind() == ResultKind::Conditional);
    CHECK(formal.conditions().size() == 1 && formal.conditions()[0].property == Property::Real);
    const auto reals = value(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, reals);
    CHECK(property(partial_complex, Property::Defined, real_context) == Verdict::Proven);
    CHECK(same_structure(value(simplify(partial_complex, real_context)).expression(), x));
    Context punctured({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {x, Property::Nonzero}}, context)));
    const auto cancellation = value(parse("complex(0,x^3/x^4)-complex(0,1/x)", context));
    const auto proof = value(equivalent(cancellation, zero, punctured));
    CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    CHECK(value(equivalent(cancellation, zero, real_context)).conditions().size() != 0);
    return true;
}

bool symbolic_identity() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto f = value(symbolic_function(std::string("f\0x", 3), 1, context));
    const auto same_f = value(symbolic_function(std::string("f\0x", 3), 1, context));
    const auto g = value(symbolic_function(std::string("f\0y", 3), 1, context));
    const auto fx = value(apply(f, {x}, context));
    const auto duplicate = value(apply(same_f, {x}, context));
    CHECK(same_structure(fx, duplicate));
    CHECK(structural_hash(fx) == structural_hash(duplicate));
    const auto identity = value(equivalent(fx, duplicate, context));
    CHECK(identity.verdict() == Verdict::Proven && identity.conditions().size() == 1);
    CHECK(identity.conditions()[0].property == Property::Defined);
    CHECK(same_structure(identity.conditions()[0].subject, fx));
    const auto gx = value(apply(g, {x}, context));
    CHECK(!same_structure(fx, gx));
    CHECK(value(equivalent(fx, gx, context)).verdict() == Verdict::Undetermined);

    const auto sum = value(add(x, y, context)), reversed = value(add(y, x, context));
    const auto left = value(apply(f, {sum}, context));
    CHECK(value(equivalent(left, value(apply(same_f, {reversed}, context)), context)).verdict() == Verdict::Proven);
    CHECK(value(equivalent(left, value(apply(g, {reversed}, context)), context)).verdict() == Verdict::Undetermined);
    const auto binary = value(symbolic_function(f.name(), 2, context));
    const auto pair = value(apply(binary, {x, y}, context));
    CHECK(!same_structure(fx, pair));
    CHECK(value(equivalent(fx, pair, context)).verdict() == Verdict::Undetermined);
    CHECK(value(equivalent(pair, value(apply(binary, {y, x}, context)), context)).verdict() == Verdict::Undetermined);

    const auto named_sin = value(symbolic_function("sin", 1, context));
    const auto symbolic_sin = value(apply(named_sin, {x}, context));
    const auto builtin_sin = value(apply(Function::Sin, {x}, context));
    CHECK(!same_structure(symbolic_sin, builtin_sin));
    CHECK(value(equivalent(symbolic_sin, builtin_sin, context)).verdict() == Verdict::Undetermined);
    const auto symbolic_zero = value(apply(named_sin, {value(integer(0, context))}, context));
    CHECK(same_structure(value(simplify(symbolic_zero, context)).expression(), symbolic_zero));
    CHECK(property(symbolic_zero, Property::Defined, context) == Verdict::Undetermined);
    return true;
}

bool symbolic_domains() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto f = value(symbolic_function("f", 1, context));
    const auto fx = value(apply(f, {x}, context));
    for (const auto requested : {Property::Defined, Property::Real, Property::Integer,
                                 Property::Nonzero, Property::Positive, Property::Nonnegative})
        CHECK(property(fx, requested, context) == Verdict::Undetermined);
    const auto quotient = value(divide(fx, fx, context));
    const auto product = value(multiply(zero, fx, context));
    CHECK(same_structure(value(simplify(quotient, context)).expression(), quotient));
    CHECK(same_structure(value(simplify(product, context)).expression(), product));
    const auto formal_quotient = value(formal_simplify(quotient, context));
    CHECK(is_number(formal_quotient.expression(), 1, context));
    CHECK(formal_quotient.kind() == ResultKind::Conditional && formal_quotient.conditions().size() == 1);
    CHECK(formal_quotient.conditions()[0].property == Property::Nonzero);
    CHECK(same_structure(formal_quotient.conditions()[0].subject, fx));
    const auto formal_product = value(formal_simplify(product, context));
    CHECK(is_number(formal_product.expression(), 0, context));
    CHECK(formal_product.kind() == ResultKind::Conditional && formal_product.conditions().size() == 1);
    CHECK(formal_product.conditions()[0].property == Property::Defined);
    CHECK(same_structure(formal_product.conditions()[0].subject, fx));

    const auto facts = value(Assumptions::create({{fx, Property::Positive}}, context));
    Context assumed({}, {}, facts);
    const auto duplicate = value(apply(value(symbolic_function("f", 1, context)), {x}, context));
    CHECK(property(duplicate, Property::Real, assumed) == Verdict::Proven);
    CHECK(property(duplicate, Property::Nonzero, assumed) == Verdict::Proven);
    CHECK(is_number(value(simplify(quotient, assumed)).expression(), 1, context));
    CHECK(is_number(value(simplify(product, assumed)).expression(), 0, context));
    CHECK(value(equivalent(fx, duplicate, assumed)).conditions().empty());
    const auto gx = value(apply(value(symbolic_function("g", 1, context)), {x}, context));
    CHECK(property(gx, Property::Defined, assumed) == Verdict::Undetermined);
    const auto contradiction = Assumptions::create({{duplicate, Property::Defined, false}}, assumed);
    CHECK(!contradiction && contradiction.error().code == ErrorCode::ConflictingRules);

    const auto inverse = value(divide(one, x, context));
    const auto uncertain = value(apply(f, {inverse}, context));
    CHECK(property(uncertain, Property::Defined, context) == Verdict::Undetermined);
    const auto nonzero = value(Assumptions::create({{x, Property::Nonzero}}, context));
    Context nonzero_context({}, {}, nonzero);
    CHECK(property(uncertain, Property::Defined, nonzero_context) == Verdict::Undetermined);
    const auto triple = value(symbolic_function("triple", 3, context));
    const auto ratio = value(divide(x, x, context));
    const auto raw = replace_leaf(value(apply(triple, {x, x, ratio}, context)), zero, context);
    CHECK(property(raw, Property::Defined, context) == Verdict::Disproven);
    const auto undefined_query = query(raw, Property::Real, context);
    CHECK(!undefined_query && undefined_query.error().code == ErrorCode::Domain);
    const auto undefined_rewrite = simplify(raw, context);
    CHECK(!undefined_rewrite && undefined_rewrite.error().code == ErrorCode::Domain);
    const auto undefined_equality = equivalent(raw, raw, context);
    CHECK(!undefined_equality && undefined_equality.error().code == ErrorCode::Domain);
    const auto impossible = Assumptions::create({{raw, Property::Defined}}, context);
    CHECK(!impossible && impossible.error().code == ErrorCode::ConflictingRules);
    const auto zeros = value(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context zero_context({}, {}, zeros);
    const auto first_undefined = value(apply(triple, {ratio, x, x}, context));
    CHECK(property(first_undefined, Property::Defined, zero_context) == Verdict::Disproven);
    return true;
}

bool symbolic_rewriting() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context));
    const auto nullary = value(symbolic_function("f", 0, context));
    const auto leaf = value(apply(nullary, {}, context));
    CHECK(property(leaf, Property::Defined, context) == Verdict::Undetermined);
    const auto unchanged = value(simplify(leaf, context));
    CHECK(unchanged.kind() == ResultKind::Value && same_structure(unchanged.expression(), leaf));
    const auto leaf_copy = value(apply(value(symbolic_function("f", 0, context)), {}, context));
    const auto identity = value(equivalent(leaf, leaf_copy, context));
    CHECK(identity.verdict() == Verdict::Proven && identity.conditions().size() == 1);
    const auto other_leaf = value(apply(value(symbolic_function("g", 0, context)), {}, context));
    CHECK(value(equivalent(leaf, other_leaf, context)).verdict() == Verdict::Undetermined);
    const auto leaf_facts = value(Assumptions::create({{leaf, Property::Real}}, context));
    Context leaf_context({}, {}, leaf_facts);
    CHECK(property(leaf_copy, Property::Real, leaf_context) == Verdict::Proven);
    CHECK(property(other_leaf, Property::Real, leaf_context) == Verdict::Undetermined);

    const auto unary = value(symbolic_function("f", 1, context));
    const auto unary_result = value(simplify(value(apply(unary, {value(add(x, zero, context))}, context)), context));
    CHECK(unary_result.expression().symbolic_function());
    CHECK(same_structure(*unary_result.expression().symbolic_function(), unary));
    CHECK(same_structure(value(unary_result.expression().child(0)), x));
    const auto binary = value(symbolic_function("f", 2, context));
    const auto binary_result = value(simplify(value(apply(binary, {value(add(x, zero, context)),
                                                                  value(add(y, zero, context))}, context)), context));
    CHECK(binary_result.expression().symbolic_function());
    CHECK(same_structure(*binary_result.expression().symbolic_function(), binary));
    CHECK(same_structure(value(binary_result.expression().child(0)), x));
    CHECK(same_structure(value(binary_result.expression().child(1)), y));

    const auto f = value(symbolic_function("f", 3, context));
    const auto call = value(apply(f, {value(add(x, zero, context)), value(add(y, zero, context)),
                                      value(subtract(x, x, context))}, context));
    const auto simplified = value(simplify(call, context));
    CHECK(simplified.conditions().empty() && simplified.expression().child_count() == 3);
    CHECK(simplified.expression().symbolic_function());
    CHECK(same_structure(*simplified.expression().symbolic_function(), f));
    CHECK(same_structure(value(simplified.expression().child(0)), x));
    CHECK(same_structure(value(simplified.expression().child(1)), y));
    CHECK(is_number(value(simplified.expression().child(2)), 0, context));
    const auto quotient = value(divide(x, x, context));
    const auto conditional = value(formal_simplify(value(apply(f, {x, y, quotient}, context)), context));
    CHECK(conditional.kind() == ResultKind::Conditional && conditional.conditions().size() == 1);
    CHECK(conditional.conditions()[0].property == Property::Nonzero);
    CHECK(same_structure(conditional.conditions()[0].subject, x));
    CHECK(same_structure(*conditional.expression().symbolic_function(), f));
    CHECK(same_structure(value(conditional.expression().child(0)), x));
    CHECK(same_structure(value(conditional.expression().child(1)), y));
    CHECK(is_number(value(conditional.expression().child(2)), 1, context));

    const auto low = value(approximate(value(integer(1, context)), 3, context));
    const auto high = value(approximate(value(integer(1, context)), 15, context));
    const auto rounded = value(apply(f, {quotient, x, low}, context));
    CHECK(same_structure(value(simplify(rounded, context)).expression(), rounded));
    const auto formal = value(formal_simplify(rounded, context));
    CHECK(formal.conditions().empty() && same_structure(formal.expression(), rounded));
    const auto other_precision = value(apply(f, {quotient, x, high}, context));
    CHECK(value(equivalent(rounded, other_precision, context)).verdict() == Verdict::Undetermined);
    const auto boundary = value(approximate(value(apply(f, {quotient, x, zero}, context)), 7, context));
    CHECK(boundary.kind() == ExpressionKind::Approximate && boundary.precision() == 7);
    CHECK(same_structure(value(formal_simplify(boundary, context)).expression(), boundary));
    const auto inner = value(boundary.child(0));
    CHECK(inner.symbolic_function() && same_structure(*inner.symbolic_function(), f));
    CHECK(value(inner.child(2)).precision() == 0);
    return true;
}

bool symbolic_limits() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto f = value(symbolic_function("f", 3, context));
    const auto child = value(add(x, x, context));
    const auto repeated = value(apply(f, {child, child, child}, context));
    Budget budget;
    budget.max_output_nodes = 9;
    Context no_nodes(budget);
    const auto too_large = query(repeated, Property::Defined, no_nodes);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);

    const std::string name(1024, 'f');
    const auto left = value(apply(value(symbolic_function(name, 0, context)), {}, context));
    const auto right = value(apply(value(symbolic_function(name, 0, context)), {}, context));
    budget = Budget{};
    budget.max_steps = 128;
    Context no_steps(budget);
    const auto costly_identity = equivalent(left, right, no_steps);
    CHECK(!costly_identity && costly_identity.error().code == ErrorCode::ResourceLimit);
    const auto facts = value(Assumptions::create({{left, Property::Defined}}, context));
    Context costly_assumption(budget, {}, facts);
    const auto costly_query = query(right, Property::Defined, costly_assumption);
    CHECK(!costly_query && costly_query.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_output_nodes = 1;
    budget.max_expansion_terms = 0;
    Context single_node(budget);
    CHECK(property(left, Property::Defined, single_node) == Verdict::Undetermined);
    return true;
}

bool equivalence_limits() {
    Context setup;
    const auto x = value(symbol("x", setup));
    const auto zero = value(integer(0, setup));
    auto left = value(add(x, zero, setup)), right = x;
    for (int i = 0; i < 70; ++i) {
        left = value(apply(Function::Sin, {left}, setup));
        right = value(apply(Function::Sin, {right}, setup));
    }
    EquivalenceOptions options;
    options.profile = EquivalenceProfile::TrigBasic;
    Context deep;
    const auto deep_proof = value(equivalent(left, right, options, deep));
    CHECK(deep_proof.verdict() == Verdict::Proven && deep_proof.conditions().empty());

    std::vector<Expression> terms;
    terms.reserve(300);
    for (int i = 0; i < 300; ++i) {
        const auto argument = value(add(x, value(integer(i, setup)), setup));
        terms.push_back(value(apply(Function::Sin, {argument}, setup)));
    }
    auto forward = terms.front(), reverse = terms.back();
    for (std::size_t i = 1; i < terms.size(); ++i) {
        forward = value(add(forward, terms[i], setup));
        reverse = value(add(reverse, terms[terms.size() - 1 - i], setup));
    }
    Context wide;
    const auto wide_proof = value(equivalent(forward, reverse, options, wide));
    CHECK(wide_proof.verdict() == Verdict::Proven && wide_proof.conditions().empty());

    for (int limit = 0; limit < 3; ++limit) {
        auto limited_options = options;
        if (limit == 0) limited_options.max_steps = 1;
        if (limit == 1) limited_options.max_depth = 1;
        if (limit == 2) limited_options.max_node_growth = 0;
        Context limited;
        const auto rejected = equivalent(left, right, limited_options, limited);
        CHECK(!rejected && rejected.error().code == ErrorCode::ResourceLimit);
    }
    return true;
}

bool shared_graph_accounting() {
    Context context;
    const auto x = value(symbol("x", context));
    auto subtree = x;
    for (int i = 0; i < 24; ++i) subtree = value(apply(Function::Sin, {subtree}, context));
    const auto repeated = value(vector(std::vector<Expression>(1000, subtree), context));
    Budget budget;
    budget.max_steps = 20000;
    Context cached_context(budget);
    CHECK(property(repeated, Property::Defined, cached_context) == Verdict::Proven);
    CHECK(cached_context.steps_used() < budget.max_steps);
    budget.max_output_nodes = 25001;
    Context exact_occurrences(budget);
    CHECK(property(repeated, Property::Defined, exact_occurrences) == Verdict::Proven);
    budget.max_output_nodes = 25000;
    Context occurrence_context(budget);
    const auto occurrences = query(repeated, Property::Defined, occurrence_context);
    CHECK(!occurrences && occurrences.error().code == ErrorCode::ResourceLimit);

    const auto shallow = value(vector({x, x}, context));
    budget = Budget{};
    budget.max_depth = 1;
    Context shallow_depth(budget);
    const auto too_deep = query(shallow, Property::Defined, shallow_depth);
    CHECK(!too_deep && too_deep.error().code == ErrorCode::ResourceLimit);
    budget.max_depth = 2;
    Context exact_depth(budget);
    CHECK(property(shallow, Property::Defined, exact_depth) == Verdict::Proven);
    budget = Budget{};
    budget.max_steps = 0;
    Context zero_steps(budget);
    const auto exhausted = query(shallow, Property::Defined, zero_steps);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return true;
}

bool aggregates_and_limits() {
    Context context;
    const auto x = value(symbol("x", context)), one = value(integer(1, context));
    const auto quotient = value(divide(x, x, context));
    const auto aggregate = value(vector({quotient, one}, context));
    CHECK(property(aggregate, Property::Defined, context) == Verdict::Undetermined);
    const auto scalar_only = query(aggregate, Property::Integer, context);
    CHECK(!scalar_only && scalar_only.error().code == ErrorCode::InvalidArgument);
    const auto formal = value(formal_simplify(aggregate, context));
    CHECK(formal.kind() == ResultKind::Conditional);
    CHECK(is_number(value(formal.expression().child(0)), 1, context));
    const auto scaled = value(divide(value(vector({one, x}, context)), x, context));
    CHECK(property(scaled, Property::Defined, context) == Verdict::Undetermined);
    const auto quantity = value(units::quantity(one, "m", context));
    const auto quantities = value(vector({quantity, quantity}, context));
    Budget quantity_budget;
    quantity_budget.max_output_nodes = 8;
    Context no_unit_space(quantity_budget);
    const auto unit_limit = query(quantities, Property::Defined, no_unit_space);
    CHECK(!unit_limit && unit_limit.error().code == ErrorCode::ResourceLimit);
    quantity_budget.max_output_nodes = 9;
    Context exact_unit_space(quantity_budget);
    CHECK(property(quantities, Property::Defined, exact_unit_space) == Verdict::Proven);
    const auto zero_facts = value(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context zero_context({}, {}, zero_facts);
    CHECK(property(scaled, Property::Defined, zero_context) == Verdict::Disproven);

    Budget budget;
    budget.max_steps = 0;
    Context no_steps(budget);
    const auto exhausted = equivalent(quotient, quotient, no_steps);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_output_nodes = 1;
    Context no_nodes(budget);
    const auto too_large = query(quotient, Property::Defined, no_nodes);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_expansion_terms = 0;
    Context no_conditions(budget);
    const auto condition_limit = formal_simplify(quotient, no_conditions);
    CHECK(!condition_limit && condition_limit.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_depth = 1;
    Context no_depth(budget);
    const auto too_deep = simplify(quotient, no_depth);
    CHECK(!too_deep && too_deep.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto cancelled_query = query(x, Property::Defined, cancelled);
    CHECK(!cancelled_query && cancelled_query.error().code == ErrorCode::Cancelled);
    const auto cancelled_assumptions = Assumptions::create({}, cancelled);
    CHECK(!cancelled_assumptions && cancelled_assumptions.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread other([&] {
        const auto result = query(x, Property::Defined, context);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    other.join();
    CHECK(wrong_thread);
    auto moved = x;
    auto retained = std::move(moved);
    const auto invalid = query(moved, Property::Defined, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(property(retained, Property::Defined, context) == Verdict::Proven);
    const auto before = context.steps_used();
    CHECK(value(equivalent(quotient, quotient, context)).verdict() == Verdict::Proven);
    CHECK(context.steps_used() > before);
    return true;
}

bool infinity_properties() {
    Context context;
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    for (const auto &endpoint : {positive, negative, value(approximate(positive, 7, context))}) {
        for (const auto requested : {Property::Defined, Property::ExtendedReal, Property::Nonzero})
            CHECK(property(endpoint, requested, context) == Verdict::Proven);
        for (const auto requested : {Property::Real, Property::Finite, Property::Integer})
            CHECK(property(endpoint, requested, context) == Verdict::Disproven);
    }
    CHECK(property(positive, Property::Positive, context) == Verdict::Proven);
    CHECK(property(positive, Property::Nonnegative, context) == Verdict::Proven);
    CHECK(property(negative, Property::Positive, context) == Verdict::Disproven);
    CHECK(property(negative, Property::Nonnegative, context) == Verdict::Disproven);
    const auto x = value(symbol("x", context));
    CHECK(property(x, Property::Finite, context) == Verdict::Proven);
    CHECK(property(x, Property::ExtendedReal, context) == Verdict::Undetermined);
    const auto f = value(symbolic_function("f", 1, context));
    const auto call = value(apply(f, {positive}, context));
    CHECK(property(call, Property::Defined, context) == Verdict::Undetermined);
    CHECK(property(call, Property::Finite, context) == Verdict::Undetermined);
    const auto known = value(Assumptions::create({{call, Property::Defined}}, context));
    Context known_context({}, {}, known);
    CHECK(property(call, Property::Finite, known_context) == Verdict::Proven);
    for (const auto &fact : std::vector<Condition>{{positive, Property::Finite}, {negative, Property::Real},
                                                  {positive, Property::ExtendedReal, false},
                                                  {x, Property::Finite, false}, {call, Property::Finite, false}}) {
        const auto contradiction = Assumptions::create({fact, {fact.subject, Property::Defined}}, context);
        CHECK(!contradiction && contradiction.error().code == ErrorCode::ConflictingRules);
    }
    const auto aggregate = value(vector({positive, negative}, context));
    CHECK(property(aggregate, Property::Defined, context) == Verdict::Proven);
    const auto scalar_only = query(aggregate, Property::Finite, context);
    CHECK(!scalar_only && scalar_only.error().code == ErrorCode::InvalidArgument);
    CHECK(value(equivalent(positive, positive, context)).verdict() == Verdict::Proven);
    CHECK(value(equivalent(positive, negative, context)).verdict() == Verdict::Disproven);
    CHECK(value(equivalent(positive, value(approximate(positive, 7, context)), context)).verdict() == Verdict::Proven);
    return true;
}

bool infinity_domains() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    const auto i = value(complex(zero, one, context));
    for (const auto &endpoint : {positive, negative, value(approximate(positive, 7, context))}) {
        for (const auto &pattern : {value(subtract(x, x, context)), value(add(x, value(negate(x, context)), context)),
                                   value(divide(x, x, context)), value(multiply(x, zero, context)),
                                   value(multiply(x, i, context)), value(complex(x, one, context)),
                                   value(complex(x, zero, context))}) {
            const auto raw = replace_leaf(pattern, endpoint, context);
            CHECK(raw.child_count() != 0);
            CHECK(property(raw, Property::Defined, context) == Verdict::Disproven);
            const auto finite = query(raw, Property::Finite, context);
            CHECK(!finite && finite.error().code == ErrorCode::Domain);
            const auto simplified = simplify(raw, context);
            CHECK(!simplified && simplified.error().code == ErrorCode::Domain);
            const auto formal = formal_simplify(raw, context);
            CHECK(!formal && formal.error().code == ErrorCode::Domain);
            const auto equality = equivalent(raw, raw, context);
            CHECK(!equality && equality.error().code == ErrorCode::Domain);
        }
        for (const auto &result : {subtract(endpoint, endpoint, context), divide(endpoint, endpoint, context),
                                  multiply(zero, endpoint, context), multiply(endpoint, i, context),
                                  complex(endpoint, zero, context), complex(endpoint, one, context)})
            CHECK(!result && result.error().code == ErrorCode::Domain);
        const auto sum = replace_leaf(value(add(x, one, context)), endpoint, context);
        CHECK(property(sum, Property::Defined, context) == Verdict::Proven);
        CHECK(property(sum, Property::Finite, context) == Verdict::Disproven);
        CHECK(property(sum, Property::ExtendedReal, context) == Verdict::Proven);
        CHECK(property(sum, Property::Positive, context) == property(endpoint, Property::Positive, context));
    }
    const auto mixed = value(add(positive, x, context));
    CHECK(property(mixed, Property::Defined, context) == Verdict::Undetermined);
    const auto reals = value(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, reals);
    CHECK(property(mixed, Property::Defined, real_context) == Verdict::Proven);
    CHECK(property(mixed, Property::Positive, real_context) == Verdict::Proven);
    CHECK(property(mixed, Property::Finite, real_context) == Verdict::Disproven);
    const auto squared = value(power(mixed, value(integer(2, context)), context));
    CHECK(property(squared, Property::Defined, real_context) == Verdict::Proven);
    CHECK(property(squared, Property::Finite, real_context) == Verdict::Disproven);
    CHECK(property(squared, Property::Positive, real_context) == Verdict::Proven);
    const auto zeroth = value(power(mixed, zero, context));
    CHECK(property(zeroth, Property::Defined, real_context) == Verdict::Proven);
    CHECK(property(zeroth, Property::Integer, real_context) == Verdict::Proven);
    const auto nonreals = value(Assumptions::create({{x, Property::Real, false}}, context));
    Context nonreal_context({}, {}, nonreals);
    CHECK(property(mixed, Property::Defined, nonreal_context) == Verdict::Disproven);
    const auto other = value(add(positive, value(symbol("y", context)), context));
    CHECK(value(equivalent(mixed, other, context)).verdict() == Verdict::Undetermined);
    return true;
}

bool infinity_functions() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto positive = value(infinity(InfinitySign::Positive, context));
    const auto negative = value(infinity(InfinitySign::Negative, context));
    for (const auto function : {Function::Sin, Function::Cos, Function::Exp, Function::Ln,
                                Function::Log10, Function::Sqrt, Function::Abs}) {
        const auto pattern = value(apply(function, {x}, context));
        for (const auto &endpoint : {positive, negative}) {
            const auto raw = replace_leaf(pattern, endpoint, context);
            const bool is_negative = endpoint.number_properties()->signbit;
            const bool invalid = function == Function::Sin || function == Function::Cos ||
                                 (is_negative && (function == Function::Ln || function == Function::Log10 ||
                                                  function == Function::Sqrt));
            CHECK(property(raw, Property::Defined, context) == (invalid ? Verdict::Disproven : Verdict::Proven));
            const auto constructed = apply(function, {endpoint}, context);
            if (invalid) {
                CHECK(!constructed && constructed.error().code == ErrorCode::Domain);
                const auto formal = formal_simplify(raw, context);
                CHECK(!formal && formal.error().code == ErrorCode::Domain);
            } else {
                CHECK(constructed);
                CHECK(property(raw, Property::Finite, context) ==
                      (is_negative && function == Function::Exp ? Verdict::Proven : Verdict::Disproven));
                CHECK(property(raw, Property::ExtendedReal, context) == Verdict::Proven);
                const auto reduced = value(simplify(raw, context));
                CHECK(reduced.kind() == ResultKind::Value);
                CHECK(value(numeric_equal(reduced.expression(), constructed.value(), context)));
            }
        }
    }
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto minus_one = value(integer(-1, context)), two = value(integer(2, context));
    const auto half = value(exact("0.5", context));
    for (const auto &base : {positive, negative, zero, one, minus_one, two, half}) {
        for (const auto &exponent : {positive, negative, zero, one, minus_one, two, half}) {
            if (base.number_properties()->finite && exponent.number_properties()->finite) continue;
            const auto raw = replace_leaf(value(power(x, exponent, context)), base, context);
            const auto constructed = power(base, exponent, context);
            if (!constructed) {
                CHECK(constructed.error().code == ErrorCode::Domain);
                CHECK(property(raw, Property::Defined, context) == Verdict::Disproven);
                const auto equality = equivalent(raw, raw, context);
                CHECK(!equality && equality.error().code == ErrorCode::Domain);
            } else {
                CHECK(property(raw, Property::Defined, context) == Verdict::Proven);
                for (const auto requested : {Property::Finite, Property::ExtendedReal, Property::Nonzero, Property::Positive})
                    CHECK(property(raw, requested, context) == property(constructed.value(), requested, context));
                const auto reduced = value(simplify(raw, context));
                CHECK(reduced.kind() == ResultKind::Value);
                CHECK(value(numeric_equal(reduced.expression(), constructed.value(), context)));
            }
        }
    }
    return true;
}

bool infinity_conditions() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto endpoint = value(infinity(InfinitySign::Positive, context));
    const auto uncertain = value(power(x, endpoint, context));
    CHECK(property(uncertain, Property::Defined, context) == Verdict::Undetermined);
    CHECK(property(uncertain, Property::Finite, context) == Verdict::Undetermined);
    const auto difference = value(subtract(uncertain, uncertain, context));
    const auto preserved = value(simplify(difference, context));
    CHECK(preserved.kind() == ResultKind::Value && same_structure(preserved.expression(), difference));
    const auto conditional = value(formal_simplify(difference, context));
    CHECK(conditional.kind() == ResultKind::Conditional);
    CHECK(is_number(conditional.expression(), 0, context));
    CHECK(conditional.conditions().size() == 1);
    CHECK(conditional.conditions()[0].property == Property::Finite);
    CHECK(same_structure(conditional.conditions()[0].subject, uncertain));
    const auto quotient = value(divide(uncertain, uncertain, context));
    const auto formal = value(formal_simplify(quotient, context));
    CHECK(formal.kind() == ResultKind::Conditional && is_number(formal.expression(), 1, context));
    CHECK(formal.conditions().size() == 2);
    CHECK(formal.conditions()[0].property == Property::Nonzero);
    CHECK(formal.conditions()[1].property == Property::Finite);
    const auto finite = value(Assumptions::create({{uncertain, Property::Finite}}, context));
    Context finite_context({}, {}, finite);
    const auto simplified = value(simplify(difference, finite_context));
    CHECK(simplified.conditions().empty() && is_number(simplified.expression(), 0, context));
    const auto infinite = value(Assumptions::create({{uncertain, Property::Defined},
                                                   {uncertain, Property::Finite, false}}, context));
    Context infinite_context({}, {}, infinite);
    CHECK(property(difference, Property::Defined, infinite_context) == Verdict::Disproven);
    CHECK(property(quotient, Property::Defined, infinite_context) == Verdict::Disproven);
    const auto invalid = formal_simplify(quotient, infinite_context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    const auto equality = value(equivalent(difference, value(integer(0, context)), context));
    CHECK(equality.verdict() == Verdict::Proven);
    bool finite_premise = false;
    for (const auto &condition : equality.conditions())
        finite_premise = finite_premise || (condition.property == Property::Finite &&
                                          same_structure(condition.subject, uncertain));
    CHECK(finite_premise);
    Budget budget;
    budget.max_expansion_terms = 0;
    Context no_conditions(budget);
    const auto limited = formal_simplify(difference, no_conditions);
    CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_output_nodes = 1;
    Context no_nodes(budget);
    const auto too_large = query(difference, Property::Defined, no_nodes);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = query(endpoint, Property::Finite, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return true;
}

bool integral_scope() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto abs_x = value(apply(Function::Abs, x, context));
    const auto abs_y = value(apply(Function::Abs, y, context));
    const auto log_exp_x = value(apply(Function::Ln, value(apply(Function::Exp, x, context)), context));
    const auto f = value(symbolic_function("f", 3, context));
    const auto body = value(apply(f, {abs_x, abs_y, log_exp_x}, context));
    const auto expression = value(integral(body, {x, zero, one}, context));
    const auto area = value(integral(value(power(x, value(integer(2, context)), context)), {x, zero, one}, context));
    Context direct;
    CHECK(property(area, Property::Positive, direct) == Verdict::Proven);
    const auto stated = value(Assumptions::create({{area, Property::Positive}}, context));
    Budget budget;
    budget.max_steps = direct.steps_used();
    Context known(budget, {}, stated);
    CHECK(property(area, Property::Positive, known) == Verdict::Proven);
    CHECK(known.steps_used() < direct.steps_used());
    const auto conflict = Assumptions::create({{area, Property::Negative}}, context);
    CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
    for (const bool positive_x : {true, false}) {
        const auto facts = value(Assumptions::create(
            {{x, positive_x ? Property::Positive : Property::Nonzero, positive_x},
             {y, Property::Positive}}, context));
        Context scoped({}, {}, facts);
        const auto result = value(formal_simplify(expression, scoped));
        CHECK(result.conditions().empty());
        CHECK(result.expression().kind() == ExpressionKind::Integral);
        const auto rewritten = value(result.expression().child(0));
        CHECK(same_structure(value(rewritten.child(0)), abs_x));
        CHECK(same_structure(value(rewritten.child(1)), y));
        CHECK(same_structure(value(rewritten.child(2)), x));
        CHECK(property(x, Property::Positive, scoped) ==
              (positive_x ? Verdict::Proven : Verdict::Disproven));
        CHECK(property(y, Property::Positive, scoped) == Verdict::Proven);
    }

    const auto unary = value(symbolic_function("g", 1, context));
    const auto scoped_log = value(integral(value(apply(unary, {log_exp_x}, context)), {x, zero, one}, context));
    const auto sequence = value(vector({log_exp_x, scoped_log, log_exp_x}, context));
    const auto simplified = value(simplify(sequence, context));
    CHECK(same_structure(value(simplified.expression().child(0)), log_exp_x));
    CHECK(same_structure(value(simplified.expression().child(2)), log_exp_x));
    const auto middle = value(value(simplified.expression().child(1)).child(0));
    CHECK(same_structure(value(middle.child(0)), x));
    CHECK(property(x, Property::Real, context) == Verdict::Undetermined);

    const auto positive = value(Assumptions::create({{x, Property::Positive}}, context));
    Context outer({}, {}, positive);
    const auto inner = value(integral(value(apply(unary, {abs_x}, context)), {x, abs_x, one}, context));
    const auto nested = value(integral(inner, {x, abs_x, one}, context));
    const auto reduced = value(simplify(nested, outer));
    CHECK(same_structure(value(reduced.expression().child(1)), x));
    const auto inner_result = value(reduced.expression().child(0));
    CHECK(inner_result.kind() == ExpressionKind::Integral);
    CHECK(same_structure(value(inner_result.child(1)), abs_x));
    CHECK(same_structure(value(value(inner_result.child(0)).child(0)), abs_x));
    CHECK(property(x, Property::Positive, outer) == Verdict::Proven);

    const auto logarithm = value(apply(Function::Ln, x, context));
    const auto log_exp_log = value(apply(Function::Ln, value(apply(Function::Exp, logarithm, context)), context));
    const auto composite_facts = value(Assumptions::create({{logarithm, Property::Positive}}, context));
    Context composite({}, {}, composite_facts);
    CHECK(same_structure(value(simplify(log_exp_log, composite)).expression(), logarithm));
    const auto composite_integral = value(integral(value(apply(unary, {log_exp_log}, context)),
                                                   {x, zero, one}, context));
    const auto masked = value(simplify(composite_integral, composite));
    CHECK(same_structure(value(value(masked.expression().child(0)).child(0)), log_exp_log));
    CHECK(property(logarithm, Property::Positive, composite) == Verdict::Proven);
    return true;
}

bool integral_properties() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto two = value(integer(2, context)), minus_one = value(integer(-1, context));
    const auto reciprocal_square = value(power(x, value(integer(-2, context)), context));
    const auto convergent = value(integral(reciprocal_square, {x, one, two}, context));
    CHECK(property(convergent, Property::Defined, context) == Verdict::Proven);
    CHECK(property(convergent, Property::Real, context) == Verdict::Proven);
    CHECK(property(convergent, Property::Finite, context) == Verdict::Proven);
    CHECK(property(convergent, Property::Integer, context) == Verdict::Disproven);
    const auto half = value(exact("0.5", context));
    CHECK(value(numeric_equal(value(simplify(convergent, context)).expression(), half, context)));
    const auto divergent = value(integral(reciprocal_square, {x, minus_one, one}, context));
    CHECK(property(divergent, Property::Defined, context) == Verdict::Proven);
    CHECK(property(divergent, Property::ExtendedReal, context) == Verdict::Proven);
    CHECK(property(divergent, Property::Finite, context) == Verdict::Disproven);
    CHECK(property(divergent, Property::Positive, context) == Verdict::Proven);
    CHECK(value(numeric_equal(value(simplify(divergent, context)).expression(),
                              value(infinity(InfinitySign::Positive, context)), context)));

    const auto inverse = value(power(x, minus_one, context));
    const auto zeroth = value(power(x, zero, context));
    const auto logarithm = value(apply(Function::Ln, x, context));
    const auto invalid_log = replace_leaf(logarithm, zero, context);
    const auto positive = value(Assumptions::create({{x, Property::Positive}}, context));
    Context outer({}, {}, positive);
    for (const auto &invalid : {
             value(integral(inverse, {x, minus_one, one}, context)),
             value(integral(zeroth, {x, zero, zero}, context)),
             value(integral(invalid_log, {x, zero, one}, context))}) {
        CHECK(property(invalid, Property::Defined, outer) == Verdict::Disproven);
        const auto real = query(invalid, Property::Real, outer);
        CHECK(!real && real.error().code == ErrorCode::Domain);
        const auto result = formal_simplify(invalid, outer);
        CHECK(!result && result.error().code == ErrorCode::Domain);
        CHECK(property(x, Property::Positive, outer) == Verdict::Proven);
    }
    const auto f = value(symbolic_function("f", 1, context));
    const auto unknown = value(integral(value(apply(f, {x}, context)), {x, zero, one}, context));
    for (const auto requested : {Property::Defined, Property::Finite, Property::Real, Property::Positive})
        CHECK(property(unknown, requested, context) == Verdict::Undetermined);
    const auto unchanged = value(simplify(unknown, context));
    CHECK(unchanged.kind() == ResultKind::Unevaluated && unchanged.conditions().empty());
    CHECK(same_structure(unchanged.expression(), unknown));
    const auto nested = value(simplify(value(add(unknown, one, context)), context));
    CHECK(nested.kind() == ResultKind::Unevaluated);
    CHECK(nested.expression().has_pending_operation());

    const auto real_x = value(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, real_x);
    const auto outer_endpoint = value(integral(x, {x, zero, x}, context));
    const auto expected = value(divide(value(power(x, two, context)), two, context));
    const auto result = value(simplify(outer_endpoint, real_context));
    CHECK(result.conditions().empty());
    CHECK(value(equivalent(result.expression(), expected, real_context)).verdict() == Verdict::Proven);
    CHECK(property(x, Property::Real, context) == Verdict::Undetermined);
    return true;
}

bool integral_conditions() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto expression = value(integral(y, {x, zero, one}, context));
    const auto preserved = value(simplify(expression, context));
    CHECK(preserved.conditions().empty() && same_structure(preserved.expression(), expression));
    CHECK(property(expression, Property::Defined, context) == Verdict::Undetermined);
    const auto conditional = value(formal_simplify(expression, context));
    CHECK(conditional.kind() == ResultKind::Conditional);
    CHECK(!conditional.conditions().empty());
    CHECK(same_structure(conditional.expression(), y));
    for (const auto &condition : conditional.conditions()) {
        const auto variables = value(free_variables(condition.subject, context));
        CHECK(!variables.empty());
        for (const auto &variable : variables) CHECK(same_structure(variable, y));
    }
    const auto reals = value(Assumptions::create({{y, Property::Real}}, context));
    Context real_context({}, {}, reals);
    const auto unconditional = value(simplify(expression, real_context));
    CHECK(unconditional.conditions().empty() && same_structure(unconditional.expression(), y));

    const auto f = value(symbolic_function("f", 1, context));
    const auto quotient = value(divide(x, x, context));
    const auto bound_condition = value(integral(value(apply(f, {quotient}, context)), {x, zero, one}, context));
    const auto retained = value(formal_simplify(bound_condition, context));
    CHECK(retained.conditions().empty() && same_structure(retained.expression(), bound_condition));
    const auto nested = value(integral(value(integral(x, {y, zero, one}, context)), {x, zero, one}, context));
    const auto nested_result = value(formal_simplify(nested, context));
    CHECK(nested_result.conditions().empty());
    CHECK(value(numeric_equal(nested_result.expression(), value(exact("0.5", context)), context)));
    return true;
}

bool integral_limits() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto expression = value(integral(x, {x, zero, one}, context));
    Budget budget;
    budget.max_output_nodes = 4;
    Context no_declaration_space(budget);
    const auto too_large = query(expression, Property::Defined, no_declaration_space);
    CHECK(!too_large && too_large.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_steps = 0;
    Context no_steps(budget);
    const auto exhausted = simplify(expression, no_steps);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = formal_simplify(expression, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    const auto stopped_query = query(expression, Property::Defined, cancelled);
    CHECK(!stopped_query && stopped_query.error().code == ErrorCode::Cancelled);
    CHECK(property(x, Property::Real, context) == Verdict::Undetermined);
    auto moved = expression;
    const auto owner = std::move(moved);
    const auto invalid = query(moved, Property::Defined, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(property(owner, Property::Defined, context) == Verdict::Proven);
    return true;
}

#ifdef LMCAS_KERNEL_STATIC_DEFINE
// Keep the private reasoning frames alive across the nested public queries.
bool snapshot_frames() {
    using lmcas::semantics::detail::ScopedFacts;
    Context setup;
    const auto x = value(symbol("x", setup)), y = value(symbol("y", setup));
    const auto positive = value(Assumptions::create({{x, Property::Positive}}, setup));
    const auto negative = value(Assumptions::create({{x, Property::Negative}}, setup));
    Context request({}, {}, positive), other({}, {}, negative);
    ScopedFacts outer(request);
    ScopedFacts unrelated(other);
    CHECK(property(x, Property::Positive, request) == Verdict::Proven);
    const auto before = request.steps_used();
    {
        Context::AssumptionOverride replace(request, negative);
        CHECK(property(x, Property::Negative, request) == Verdict::Proven);
        CHECK(property(x, Property::Positive, request) == Verdict::Disproven);
        ScopedFacts inner(request);
        CHECK(property(x, Property::Negative, request) == Verdict::Proven);
        {
            Context::AssumptionOverride nested(request, positive);
            CHECK(property(x, Property::Positive, request) == Verdict::Proven);
            CHECK(property(x, Property::Negative, other) == Verdict::Proven);
        }
        CHECK(property(x, Property::Negative, request) == Verdict::Proven);
    }
    CHECK(request.steps_used() > before);
    CHECK(property(x, Property::Positive, request) == Verdict::Proven);
    struct Leave {};
    try {
        Context::AssumptionOverride empty(request, {});
        CHECK(property(x, Property::Positive, request) == Verdict::Undetermined);
        CHECK(property(x, Property::Negative, request) == Verdict::Undetermined);
        throw Leave{};
    } catch (const Leave &) {
        CHECK(property(x, Property::Positive, request) == Verdict::Proven);
    }
    const std::vector<Condition> local{{y, Property::Positive}};
    {
        lmcas::detail::AssumptionScope premise(request, local);
        lmcas::detail::AssumptionScope binding(request, x, BindingDomain::Real);
        ScopedFacts active(request);
        CHECK(property(y, Property::Positive, request) == Verdict::Proven);
        CHECK(property(x, Property::Positive, request) == Verdict::Undetermined);
        {
            Context::AssumptionOverride replace(request, positive);
            CHECK(property(y, Property::Positive, request) == Verdict::Undetermined);
            CHECK(property(x, Property::Positive, request) == Verdict::Proven);
        }
        CHECK(property(y, Property::Positive, request) == Verdict::Proven);
        CHECK(property(x, Property::Positive, request) == Verdict::Undetermined);
    }
    CHECK(property(y, Property::Positive, request) == Verdict::Undetermined);
    CHECK(property(x, Property::Positive, request) == Verdict::Proven);
    CHECK(property(x, Property::Negative, other) == Verdict::Proven);
    return true;
}

bool cached_frames() {
    using lmcas::semantics::detail::Reasoning;
    using lmcas::semantics::detail::ScopedFacts;
    Context setup;
    const auto x = value(symbol("x", setup)), y = value(symbol("y", setup));
    const auto positive = value(Assumptions::create({{x, Property::Positive}}, setup));
    Context request({}, {}, positive);
    Reasoning outer(request);
    CHECK(outer.is(x, Property::Positive));
    {
        lmcas::detail::AssumptionScope binding(request, x, BindingDomain::Real);
        CHECK(!outer.is(x, Property::Positive));
        CHECK(outer.is(x, Property::Real));
    }
    CHECK(outer.is(x, Property::Positive));
    {
        const std::vector<Condition> local{{x, Property::Positive}, {y, Property::Positive}};
        ScopedFacts temporary(request, local, local);
        Reasoning nested(request);
        CHECK(nested.is(y, Property::Positive));
        {
            Context::AssumptionOverride replace(request, positive);
            CHECK(property(y, Property::Positive, request) == Verdict::Undetermined);
            CHECK(!nested.is(y, Property::Positive));
            CHECK(nested.is(x, Property::Positive));
        }
        CHECK(nested.is(y, Property::Positive));
    }
    CHECK(property(y, Property::Positive, request) == Verdict::Undetermined);
    return true;
}

bool structural_piecewise() {
    Context setup;
    const auto x = value(symbol("x", setup)), a = value(symbol("a", setup));
    const auto zero = value(integer(0, setup)), one = value(integer(1, setup));
    const auto area = value(integral(value(multiply(x, x, setup)), {x, zero, one}, setup));
    const auto guard = value(parse("relation(\"gt\",a,0)", setup));
    const auto expression = value(piecewise({{area, guard}}, one, setup));
    Context context({}, {}, value(Assumptions::create({{a, Property::Real}}, setup)));
    lmcas::semantics::detail::Reasoning reasoning(context);
    const auto structural = [&](const Expression &subject, Property requested) {
        return lmcas::semantics::detail::verdict(reasoning.structural_facts(subject).values, requested);
    };
    CHECK(structural(expression, Property::Positive) == Verdict::Undetermined);
    CHECK(reasoning.infer(expression).is(Property::Positive));

    const auto positive = value(relations::relation(RelationOp::Greater, area, zero, setup));
    const auto selected = value(piecewise({{one, positive}}, zero, setup));
    CHECK(structural(positive, Property::Defined) == Verdict::Undetermined);
    CHECK(structural(selected, Property::Positive) == Verdict::Undetermined);
    CHECK(reasoning.infer(selected).is(Property::Positive));
    CHECK(structural(selected, Property::Positive) == Verdict::Undetermined);
    CHECK(is_number(value(simplify(selected, context)).expression(), 1, context));

    const auto unit = value(integral(one, {x, zero, one}, setup));
    const auto rounded = value(add(unit, value(approximate(zero, 15, setup)), setup));
    const auto domain = value(collections::finite_set({one}, setup));
    for (const auto &predicate : {unit, rounded}) {
        const auto exists = value(quantifier(QuantifierType::Exists, a, domain, predicate, setup));
        const auto choice = value(piecewise({{one, exists}}, zero, setup));
        CHECK(structural(choice, Property::Positive) == Verdict::Undetermined);
        CHECK(property(choice, Property::Positive, context) == Verdict::Proven);
        CHECK(is_number(value(simplify(choice, context)).expression(), 1, context));
    }

    const std::vector<Condition> premises{{area, Property::Negative}};
    lmcas::detail::AssumptionScope assumed(context, premises);
    CHECK(structural(area, Property::Negative) == Verdict::Proven);
    const auto conflict = query(area, Property::Positive, context);
    CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
    return true;
}
#endif

bool conditional_frames() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto reciprocal = value(divide(value(integer(1, context)), x, context));
    const std::vector<Condition> premises{{x, Property::Nonzero}, {y, Property::Real},
                                          {reciprocal, Property::Finite}};
    const auto initial_steps = context.steps_used();
    {
        lmcas::detail::AssumptionScope premise_frame(context, premises);
        CHECK(property(x, Property::Nonzero, context) == Verdict::Proven);
        CHECK(property(reciprocal, Property::Finite, context) == Verdict::Proven);
        {
            lmcas::detail::AssumptionScope binding(context, x, BindingDomain::Real);
            CHECK(property(x, Property::Real, context) == Verdict::Proven);
            CHECK(property(x, Property::Nonzero, context) == Verdict::Undetermined);
            CHECK(property(reciprocal, Property::Finite, context) == Verdict::Undetermined);
            CHECK(property(y, Property::Real, context) == Verdict::Proven);
            {
                const std::vector<Condition> local{{x, Property::Positive}};
                lmcas::detail::AssumptionScope local_frame(context, local);
                CHECK(property(x, Property::Nonzero, context) == Verdict::Proven);
                CHECK(property(reciprocal, Property::Finite, context) == Verdict::Proven);
            }
            CHECK(property(x, Property::Nonzero, context) == Verdict::Undetermined);
        }
        CHECK(property(x, Property::Nonzero, context) == Verdict::Proven);
        {
            const std::vector<Condition> conflicting{{x, Property::Nonzero, false}};
            lmcas::detail::AssumptionScope invalid_frame(context, conflicting);
            const auto conflict = query(x, Property::Nonzero, context);
            CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
        }
        CHECK(property(x, Property::Nonzero, context) == Verdict::Proven);
    }
    CHECK(property(x, Property::Nonzero, context) == Verdict::Undetermined);
    CHECK(property(reciprocal, Property::Finite, context) == Verdict::Undetermined);
    CHECK(property(y, Property::Real, context) == Verdict::Undetermined);
    CHECK(context.steps_used() > initial_steps);
    return true;
}

bool premise_lifetime() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto equality = value(relations::relation(RelationOp::Equal, x, y, context));
    std::vector<Condition> premises{{x, Property::Positive}, {equality, Property::Truth}};
    {
        lmcas::detail::AssumptionScope outer(context, premises);
        const auto before = context.steps_used();
        CHECK(property(y, Property::Positive, context) == Verdict::Proven);
        const auto first = context.steps_used();
        CHECK(property(y, Property::Positive, context) == Verdict::Proven);
        CHECK(context.steps_used() - first < first - before);
        {
            lmcas::detail::AssumptionScope bound(context, x, BindingDomain::Real);
            CHECK(property(y, Property::Positive, context) == Verdict::Undetermined);
        }
        CHECK(property(y, Property::Positive, context) == Verdict::Proven);
        premises[0] = {x, Property::Negative};
        CHECK(property(y, Property::Negative, context) == Verdict::Proven);
        premises.push_back({x, Property::Positive});
        const auto conflict = add(x, y, context);
        CHECK(!conflict && conflict.error().code == ErrorCode::ConflictingRules);
        premises.pop_back();
        CHECK(property(y, Property::Positive, context) == Verdict::Disproven);
        context.cancel();
        const auto cancelled = query(y, Property::Finite, context);
        CHECK(!cancelled && cancelled.error().code == ErrorCode::Cancelled);
    }
    return true;
}

bool arithmetic_domains() {
    Context setup;
    const auto x = value(symbol("x", setup)), one = value(integer(1, setup));
    const auto zero = value(integer(0, setup)), endpoint = value(infinity(InfinitySign::Positive, setup));
    Budget budget;
    budget.max_steps = 4096;
    Context limited(budget, {}, value(Assumptions::create({{x, Property::ExtendedReal}}, setup)));
    auto polynomial = x;
    for (int i = 0; i < 48; ++i)
        polynomial = value(add(value(multiply(polynomial, x, limited)), one, limited));
    CHECK(property(polynomial, Property::Finite, limited) == Verdict::Proven);
    const auto arbitrary = value(symbol("v", SymbolDomain::Value, setup));
    CHECK(property(arbitrary, Property::Finite, setup) == Verdict::Undetermined);
    {
        lmcas::detail::AssumptionScope bound(setup, x, BindingDomain::Value);
        CHECK(property(x, Property::Finite, setup) == Verdict::Undetermined);
    }
    Context origin({}, {}, value(Assumptions::create({{x, Property::Zero}}, setup)));
    for (const auto &invalid : {multiply(endpoint, x, origin), divide(one, x, origin), power(x, zero, origin)})
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    return true;
}

bool radical_domain_hypotheses() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto one = value(integer(1, context));
    const auto vanished = value(parse("(sqrt(2)+1)*(sqrt(2)-1)-1", context));
    CHECK(property(vanished, Property::Defined, context) == Verdict::Proven);
    CHECK(property(vanished, Property::Zero, context) == Verdict::Proven);
    CHECK(property(vanished, Property::Nonzero, context) == Verdict::Disproven);
    const auto pole = divide(one, vanished, context);
    if (pole) CHECK(property(pole.value(), Property::Defined, context) == Verdict::Disproven);
    else CHECK(pole.error().code == ErrorCode::Domain);
    const auto contradiction = Assumptions::create({{vanished, Property::Nonzero}}, context);
    CHECK(!contradiction && contradiction.error().code == ErrorCode::ConflictingRules);
    Budget budget;
    budget.max_steps = 0;
    Context no_steps(budget);
    const auto exhausted = query(vanished, Property::Defined, no_steps);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto stopped = query(vanished, Property::Defined, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    for (const auto *coordinate : {"x", "cos(x)"}) {
        const std::string q = std::string("2+") + coordinate;
        const std::string triple = std::string("6+3*") + coordinate;
        const auto source = value(parse(q + "-sqrt(3)-sqrt(" + triple + ")+sqrt(" + q + ")", context));
        const auto canonical = value(parse(q + "-sqrt(3)-sqrt(" + triple +
            ")+sqrt(3)*sqrt(" + triple + ")/3", context));
        Context regular({}, {}, value(Assumptions::create(
            {{x, Property::Real}, {source, Property::Nonzero}}, context)));
        const auto premise = value(query(canonical, Property::Nonzero, regular));
        CHECK(premise.verdict() == Verdict::Proven && premise.conditions().empty());
        const auto equality = value(equivalent(value(divide(one, source, regular)),
            value(divide(one, canonical, regular)), regular));
        CHECK(equality.verdict() == Verdict::Proven && equality.conditions().empty());
        {
            lmcas::detail::AssumptionScope binding(regular, x, BindingDomain::Real);
            CHECK(property(canonical, Property::Nonzero, regular) == Verdict::Undetermined);
        }
        CHECK(property(canonical, Property::Nonzero, context) == Verdict::Undetermined);
    }
    Context real({}, {}, value(Assumptions::create({{x, Property::Real}}, context)));
    const char *powers[][2] = {
        {"sqrt(x^4)", "x^2"},
        {"sqrt(x^6)", "abs(x^3)"},
        {"sqrt((x-2)^4/144)", "(x-2)^2/12"},
        {"sqrt((x^2+1)^6)", "(x^2+1)^3"},
        {"piecewise(sqrt(x^2),relation(\"gt\",x,0),0)",
            "piecewise(abs(x),relation(\"gt\",x,0),0)"},
        {"piecewise(sqrt(x^4),relation(\"gt\",x,0),piecewise(sqrt(x^2),relation(\"lt\",x,0),0))",
            "piecewise(x^2,relation(\"gt\",x,0),piecewise(abs(x),relation(\"lt\",x,0),0))"},
        {"piecewise(1,relation(\"gt\",sqrt(x^2),0),0)",
            "piecewise(1,relation(\"gt\",abs(x),0),0)"},
        {"piecewise(x,logical_and(relation(\"gt\",sqrt(x^2),0),relation(\"lt\",x,2)),0)",
            "piecewise(x,logical_and(relation(\"gt\",abs(x),0),relation(\"lt\",x,2)),0)"},
        {"sin(asin(x))", "x"}, {"cos(acos(x))", "x"}, {"tan(atan(x))", "x"}};
    for (const auto &pair : powers) {
        const auto equality = value(equivalent(value(parse(pair[0], real)),
            value(parse(pair[1], real)), real));
        CHECK(equality.verdict() == Verdict::Proven && equality.conditions().empty());
    }
    Context nonzero({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {x, Property::Nonzero}}, context)));
    const auto reciprocal = value(equivalent(value(parse("sqrt(x^(-4))", nonzero)),
        value(parse("x^(-2)", nonzero)), nonzero));
    CHECK(reciprocal.verdict() == Verdict::Proven && reciprocal.conditions().empty());
    const auto complex_root = value(simplify(value(parse("sqrt(x^4)", context)), context));
    CHECK(complex_root.conditions().empty());
    const auto imaginary = value(complex(value(integer(0, context)), one, context));
    const auto at_imaginary = value(substitute(complex_root.expression(),
        {value(rule(x, imaginary, context))}, context));
    const auto principal = value(equivalent(at_imaginary, one, context));
    CHECK(principal.verdict() == Verdict::Proven && principal.conditions().empty());
    return true;
}

bool function_domain_hypotheses() {
    Context context;
    const auto x = value(symbol("x", context));
    for (const auto function : {Function::Ln, Function::Log10}) {
        const auto logarithm = value(apply(function, x, context));
        Context real({}, {}, value(Assumptions::create({{logarithm, Property::Real}}, context)));
        const auto positive = value(query(x, Property::Positive, real));
        CHECK(positive.verdict() == Verdict::Proven && positive.conditions().empty());
        CHECK(property(x, Property::Real, real) == Verdict::Proven);
        Context defined({}, {}, value(Assumptions::create({{logarithm, Property::Defined}}, context)));
        const auto nonzero = value(query(x, Property::Nonzero, defined));
        CHECK(nonzero.verdict() == Verdict::Proven && nonzero.conditions().empty());
        CHECK(property(x, Property::Real, defined) == Verdict::Undetermined);
        const auto log_magnitude = value(apply(function, value(apply(Function::Abs, x, context)), context));
        Context defined_magnitude({}, {}, value(Assumptions::create({{log_magnitude, Property::Defined}}, context)));
        const auto nonzero_magnitude = value(query(x, Property::Nonzero, defined_magnitude));
        CHECK(nonzero_magnitude.verdict() == Verdict::Proven && nonzero_magnitude.conditions().empty());
        const auto invalid = Assumptions::create(
            {{logarithm, Property::Real}, {x, Property::Negative}}, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::ConflictingRules);
    }
    for (const auto function : {Function::Abs, Function::Sqrt}) {
        const auto result = value(apply(function, x, context));
        Context nonzero({}, {}, value(Assumptions::create({{result, Property::Nonzero}}, context)));
        const auto premise = value(query(x, Property::Nonzero, nonzero));
        CHECK(premise.verdict() == Verdict::Proven && premise.conditions().empty());
        CHECK(property(x, Property::Real, nonzero) == Verdict::Undetermined);
    }
    for (const auto *text : {"x^(3/2)", "x^(-5/2)"}) {
        const auto result = value(parse(text, context));
        Context nonzero({}, {}, value(Assumptions::create({{result, Property::Nonzero}}, context)));
        const auto premise = value(query(x, Property::Nonzero, nonzero));
        CHECK(premise.verdict() == Verdict::Proven && premise.conditions().empty());
        CHECK(property(x, Property::Real, nonzero) == Verdict::Undetermined);
    }
    const auto negative_power = value(parse("x^(-5/2)", context));
    Context defined_negative({}, {}, value(Assumptions::create(
        {{negative_power, Property::Defined}}, context)));
    CHECK(property(x, Property::Nonzero, defined_negative) == Verdict::Proven);
    for (const auto &result : {value(apply(Function::Sqrt, x, context)), value(parse("x^(3/2)", context))}) {
        Context defined({}, {}, value(Assumptions::create({{result, Property::Defined}}, context)));
        CHECK(property(x, Property::Nonzero, defined) == Verdict::Undetermined);
    }
    const auto y = value(symbol("y", context));
    const auto angle = value(apply(Function::Atan2, {x, y}, context));
    Context real({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {y, Property::Real}}, context)));
    CHECK(property(angle, Property::Defined, real) == Verdict::Undetermined);
    Context punctured({}, {}, value(Assumptions::create(
        {{value(parse("x^2+y^2", context)), Property::Nonzero}}, real)));
    for (const auto requested : {Property::Defined, Property::Real, Property::Finite}) {
        const auto proof = value(query(angle, requested, punctured));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    const auto scaled = value(parse("atan2(x*(4*sqrt(y)),x+1)", context));
    Context positive({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {y, Property::Positive}}, context)));
    const auto norm = value(parse("(x+1)^2+16*(x^2*y)", context));
    Context scaled_domain({}, {}, value(Assumptions::create({{norm, Property::Nonzero}}, positive)));
    const auto defined = value(query(scaled, Property::Defined, scaled_domain));
    CHECK(defined.verdict() == Verdict::Proven && defined.conditions().empty());
    const auto origin = replace_leaf(value(apply(Function::Atan2, {x, x}, context)),
        value(integer(0, context)), context);
    CHECK(property(origin, Property::Defined, context) == Verdict::Disproven);
    return true;
}

bool piecewise_hypotheses() {
    Context context;
    const auto x = value(symbol("x", context)), a = value(symbol("a", context));
    Context real({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {x, Property::Nonzero}, {a, Property::Real}}, context)));
    const auto quadratic = value(parse("piecewise(1/(x^2+a^2),relation(\"ne\",a,0),1/x^2)", real));
    const auto reciprocal = value(parse("1/(x^2+a^2)", real));
    const auto identity = value(equivalent(quadratic, reciprocal, real));
    CHECK(identity.verdict() == Verdict::Proven && identity.conditions().empty());
    const auto guarded = value(parse("piecewise(1/a,relation(\"ne\",a,0),0)", real));
    CHECK(property(guarded, Property::Real, real) == Verdict::Proven);
    const auto pole = value(parse("piecewise(1/a,relation(\"ge\",a,0),0)", real));
    CHECK(property(pole, Property::Real, real) != Verdict::Proven);
    const auto overlap = value(parse("piecewise(x,relation(\"ge\",a,0),-x,relation(\"gt\",a,0),x)", real));
    CHECK(value(equivalent(overlap, x, real)).verdict() == Verdict::Proven);
    const auto different = value(parse("piecewise(x,relation(\"ge\",a,0),-x)", real));
    CHECK(value(equivalent(different, x, real)).verdict() != Verdict::Proven);
    Context difference({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {a, Property::Real},
         {value(parse("x^2-a^2", context)), Property::Nonzero}}, context)));
    CHECK(property(value(parse("(x-a)*(x+a)", difference)), Property::Nonzero, difference) == Verdict::Proven);
    for (const auto *text : {"2*x-2*a", "2*x+2*a"}) {
        const auto nonzero = value(query(value(parse(text, difference)), Property::Nonzero, difference));
        CHECK(nonzero.verdict() == Verdict::Proven && nonzero.conditions().empty());
    }
    CHECK(property(x, Property::Nonzero, difference) == Verdict::Undetermined);
    Context sixth({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {a, Property::Real},
         {value(parse("x^6-a^6", context)), Property::Nonzero}}, context)));
    for (const auto *text : {"x^3-a^3", "x^3+a^3"}) {
        const auto nonzero = value(query(value(parse(text, sixth)), Property::Nonzero, sixth));
        CHECK(nonzero.verdict() == Verdict::Proven && nonzero.conditions().empty());
    }
    CHECK(property(x, Property::Nonzero, sixth) == Verdict::Undetermined);
    Context zero_radius({}, {}, value(Assumptions::create(
        {{x, Property::Real}, {a, Property::Real}, {a, Property::Zero},
         {value(parse("x^6-a^6", context)), Property::Nonzero}}, context)));
    for (const auto *text : {"x", "x^3"}) {
        const auto nonzero = value(query(value(parse(text, zero_radius)), Property::Nonzero, zero_radius));
        CHECK(nonzero.verdict() == Verdict::Proven && nonzero.conditions().empty());
    }
    const auto witness = value(parse("piecewise(x+1,relation(\"gt\",a,0),x-1)", real));
    Context constrained({}, {}, value(Assumptions::create({{witness, Property::Nonzero}}, real)));
    const auto reordered = value(parse("piecewise(1+x,relation(\"gt\",a,0),x-1)", constrained));
    const auto nonzero = value(query(reordered, Property::Nonzero, constrained));
    CHECK(nonzero.verdict() == Verdict::Proven && nonzero.conditions().empty());
    for (const auto *text : {"a^2", "-(a^2)"}) {
        Context zero({}, {}, value(Assumptions::create(
            {{value(parse(text, context)), Property::Zero}, {a, Property::Real}}, context)));
        CHECK(property(a, Property::Zero, zero) == Verdict::Proven);
    }
    return true;
}

} // namespace

int main() {
#ifdef LMCAS_KERNEL_STATIC_DEFINE
    const bool snapshots = snapshot_frames();
    const bool cached = cached_frames();
    if (!structural_piecewise() || !snapshots || !cached) return 1;
#endif
    return assumptions() && product_premises() && number_properties() && exact_arithmetic() &&
           deep_arithmetic() && cancellation() && principal_functions() &&
           circular_reductions() && real_normalization() && logarithm_identities() && nested_powers() &&
           equality_and_rounding() && numeric_complex_equality() && complex_domains() &&
           symbolic_identity() && symbolic_domains() && symbolic_rewriting() && symbolic_limits() &&
           equivalence_limits() && shared_graph_accounting() && aggregates_and_limits() && infinity_properties() &&
           infinity_domains() && infinity_functions() && infinity_conditions() && integral_scope() &&
           integral_properties() && integral_conditions() && integral_limits() && conditional_frames() &&
           premise_lifetime() && arithmetic_domains() && radical_domain_hypotheses() &&
           function_domain_hypotheses() && piecewise_hypotheses() ? 0 : 1;
}
