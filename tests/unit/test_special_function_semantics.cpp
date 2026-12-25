#include <lmcas/functions.hpp>
#include <lmcas/scalar_tasks.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>
#include <lmcas/rules.hpp>

#include <cmath>
#include <utility>

#include "support/check.hpp"
#include "support/outcome.hpp"

namespace {
using namespace lmcas;
using namespace lmcas::semantics;
using test::value;

Verdict property(const Expression &expression, Property requested, Context &context) {
    return value(query(expression, requested, context)).verdict();
}

bool number(const Expression &expression, std::int64_t expected, Context &context) {
    return expression.number_properties() &&
        value(numeric_equal(expression, value(integer(expected, context)), context));
}

bool contains_call(const Expression &expression, Function function, std::size_t arity) {
    if (expression.function() == function && expression.child_count() == arity) return true;
    for (std::size_t i = 0; i < expression.child_count(); ++i)
        if (contains_call(value(expression.child(i)), function, arity)) return true;
    return false;
}

bool domains() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto two = value(integer(2, context)), minus_one = value(integer(-1, context));
    const auto half = value(exact("0.5", context));
    const auto imaginary = value(complex(zero, one, context));
    const auto factorial = value(apply(Function::Factorial, x, context));
    const auto binomial = value(apply(Function::Binomial, {x, two}, context));
    CHECK(property(factorial, Property::Defined, context) == Verdict::Undetermined);
    CHECK(property(binomial, Property::Defined, context) == Verdict::Undetermined);
    const auto at = [&](const Expression &body, const Expression &point) {
        return value(simplify(value(substitute(body, value(rule(x, point, context)), context)), context)).expression();
    };
    CHECK(number(at(factorial, value(integer(5, context))), 120, context));
    CHECK(number(at(binomial, value(integer(7, context))), 21, context));
    CHECK(number(at(binomial, one), 0, context));
    const auto invalid_factorial = substitute(factorial, value(rule(x, minus_one, context)), context);
    const auto invalid_binomial = substitute(binomial, value(rule(x, half, context)), context);
    CHECK(!invalid_factorial && invalid_factorial.error().code == ErrorCode::Domain);
    CHECK(!invalid_binomial && invalid_binomial.error().code == ErrorCode::Domain);
    const auto bessel = value(apply(Function::BesselJ, {minus_one, x}, context));
    CHECK(property(bessel, Property::Finite, context) == Verdict::Proven);
    CHECK(number(at(bessel, zero), 0, context));
    const auto fractional_order = apply(Function::BesselJ, {half, one}, context);
    CHECK(!fractional_order && fractional_order.error().code == ErrorCode::Domain);
    CHECK(value(numeric_equal(value(round_result(at(bessel, two), 18, context)),
        value(exact("-0.576724807756873387", context)), context)));
    for (const auto function : {Function::Erf, Function::Erfc, Function::Si}) {
        CHECK(property(value(apply(function, x, context)), Property::Defined, context) == Verdict::Proven);
        CHECK(property(value(apply(function, imaginary, context)), Property::Finite, context) == Verdict::Proven);
    }
    for (const auto function : {Function::Gamma, Function::LogGamma, Function::Digamma}) {
        CHECK(property(value(apply(function, x, context)), Property::Defined, context) == Verdict::Undetermined);
        CHECK(property(value(apply(function, imaginary, context)), Property::Defined, context) == Verdict::Proven);
        const auto pole = apply(function, minus_one, context);
        CHECK(!pole && pole.error().code == ErrorCode::Domain);
        const auto near = value(apply(function, value(exact("-1.00000000000000000001", context)), context));
        CHECK(property(near, Property::Defined, context) == Verdict::Proven);
    }
    CHECK(property(value(apply(Function::Gamma, value(negate(half, context)), context)), Property::Real, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Ei, minus_one, context)), Property::Real, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::E1, half, context)), Property::Positive, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::E1, minus_one, context)), Property::Real, context) == Verdict::Disproven);
    CHECK(property(value(apply(Function::Ci, minus_one, context)), Property::Real, context) == Verdict::Disproven);
    CHECK(property(value(apply(Function::Li, half, context)), Property::Real, context) == Verdict::Proven);
    for (const auto function : {Function::Ei, Function::E1, Function::Ci, Function::Li, Function::LambertWMinusOne}) {
        const auto pole = apply(function, zero, context);
        CHECK(!pole && pole.error().code == ErrorCode::Domain);
    }
    const auto li_pole = apply(Function::Li, one, context);
    CHECK(!li_pole && li_pole.error().code == ErrorCode::Domain);
    const auto composed_li_pole = parse("li(exp(0))", context);
    CHECK(!composed_li_pole && composed_li_pole.error().code == ErrorCode::Domain);
    for (const auto function : {Function::Li, Function::Zeta, Function::EllipticK}) {
        const auto input = value(complex(one, value(exact("-0", context)), context));
        const auto pole = apply(function, input, context);
        CHECK(!pole && pole.error().code == ErrorCode::Domain);
        const auto call = value(apply(function, x, context));
        const auto restored = value(decode(value(encode(call, context)), context));
        const auto at_pole = substitute(restored, value(rule(x, input, context)), context);
        CHECK(!at_pole && at_pole.error().code == ErrorCode::Domain);
    }
    const auto li = value(apply(Function::Li, x, context));
    const auto positive_x = value(Assumptions::create({{x, Property::Positive}, {x, Property::Real}}, context));
    Context positive_context({}, {}, positive_x);
    CHECK(property(li, Property::Defined, positive_context) == Verdict::Undetermined);
    const auto regular_x = value(Assumptions::create({{x, Property::Positive}, {x, Property::Real},
        {value(subtract(x, one, context)), Property::Nonzero}}, context));
    Context regular_context({}, {}, regular_x);
    CHECK(property(li, Property::Defined, regular_context) == Verdict::Proven);
    const auto zeta = value(apply(Function::Zeta, x, context));
    const auto magnitude = value(apply(Function::Abs, zeta, context));
    CHECK(property(zeta, Property::Negative, regular_context) == Verdict::Undetermined);
    CHECK(property(zeta, Property::Positive, regular_context) == Verdict::Undetermined);
    CHECK(same_structure(value(simplify(magnitude, regular_context)).expression(), magnitude));
    for (const auto side : {Property::Negative, Property::Positive}) {
        Context restricted({}, {}, value(Assumptions::create({{x, Property::Positive},
            {value(subtract(x, one, context)), side}}, context)));
        const auto expected = side == Property::Positive ? zeta : value(negate(zeta, context));
        CHECK(same_structure(value(simplify(magnitude, restricted)).expression(), expected));
    }
    CHECK(property(value(apply(Function::Ei, value(exact("1e-100", context)), context)), Property::Defined, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Li, value(exact("1.00000000000000000001", context)), context)), Property::Defined, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Beta, {half, two}, context)), Property::Positive, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Beta, {value(negate(half, context)), half}, context)), Property::Defined, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Beta, {minus_one, one}, context)), Property::Defined, context) == Verdict::Undetermined);
    for (const auto &arguments : {std::vector<Expression>{zero, two}, {two, zero}, {minus_one, half}, {half, minus_one}}) {
        const auto pole = apply(Function::Beta, arguments, context);
        CHECK(!pole && pole.error().code == ErrorCode::Domain);
    }
    const auto halves = value(simplify(value(parse("beta(5/2,1/2)", context)), context));
    CHECK(halves.kind() == ResultKind::Value && halves.conditions().empty());
    CHECK(value(equivalent(halves.expression(), value(parse("3*acos(-1)/8", context)), context)).verdict() ==
        Verdict::Proven);
    const auto mixed = value(simplify(value(parse("beta(3,3/2)", context)), context));
    CHECK(value(numeric_equal(mixed.expression(), value(parse("16/105", context)), context)));
    CHECK(number(value(simplify(value(parse("beta(-3/2,1/2)", context)), context)).expression(), 0, context));
    const auto beta = value(apply(Function::Beta, {two, y}, context));
    const auto zero_y = value(Assumptions::create({{y, Property::Nonzero, false}}, context));
    Context at_zero({}, {}, zero_y);
    CHECK(property(beta, Property::Defined, at_zero) == Verdict::Disproven);
    return true;
}

bool multiple_operands() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context)), z = value(symbol("z", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context)), two = value(integer(2, context));
    const auto real_facts = value(Assumptions::create({{x, Property::Real}, {y, Property::Real}, {z, Property::Real}}, context));
    Context real_context({}, {}, real_facts);
    const auto ordered = value(Assumptions::create({{x, Property::Negative}, {x, Property::Real}}, context));
    Context negative({}, {}, ordered);
    CHECK(same_structure(value(simplify(value(apply(Function::Max, {x, zero}, context)), negative)).expression(), zero));
    CHECK(same_structure(value(simplify(value(apply(Function::Min, {zero, x}, context)), negative)).expression(), x));
    for (const auto function : {Function::Max, Function::Min}) {
        const auto expression = value(apply(function, {x, y, z}, context));
        CHECK(property(expression, Property::Defined, context) == Verdict::Undetermined);
        CHECK(property(expression, Property::Real, real_context) == Verdict::Proven);
        CHECK(same_structure(value(simplify(expression, real_context)).expression(), expression));
        const auto rewritten = value(simplify(value(apply(function,
            {value(add(x, zero, context)), value(add(y, zero, context)), value(add(z, zero, context))}, context)), real_context));
        CHECK(same_structure(rewritten.expression(), expression));
        CHECK(number(value(simplify(value(apply(function, {two, two, two}, context)), context)).expression(), 2, context));
        const auto bad = apply(function, {one, two, value(complex(zero, one, context))}, context);
        CHECK(!bad && bad.error().code == ErrorCode::Domain);
    }
    const auto atan = value(apply(Function::Atan2, {y, x}, context));
    CHECK(property(atan, Property::Defined, real_context) == Verdict::Undetermined);
    const auto nonzero = value(Assumptions::create({{x, Property::Nonzero}}, real_context));
    Context off_origin({}, {}, nonzero);
    CHECK(property(atan, Property::Real, off_origin) == Verdict::Proven);
    CHECK(number(value(simplify(value(apply(Function::Atan2, {zero, two}, context)), context)).expression(), 0, context));
    const auto origin = apply(Function::Atan2, {zero, zero}, context);
    CHECK(!origin && origin.error().code == ErrorCode::Domain);
    const auto below_cut = value(apply(Function::Atan2,
        {value(exact("-0", context)), value(integer(-1, context))}, context));
    CHECK(property(below_cut, Property::Positive, context) == Verdict::Disproven);
    const auto minus_pi = value(negate(value(apply(Function::Acos, value(integer(-1, context)), context)), context));
    CHECK(same_structure(value(simplify(below_cut, context)).expression(), minus_pi));
    const auto logarithm = value(apply(Function::Log, {x, y}, context));
    CHECK(property(logarithm, Property::Defined, context) == Verdict::Undetermined);
    const auto bad_base = apply(Function::Log, {two, one}, context);
    CHECK(!bad_base && bad_base.error().code == ErrorCode::Domain);
    CHECK(property(value(apply(Function::Log, {two, value(exact("1.00000000000000000001", context))}, context)),
        Property::Defined, context) == Verdict::Proven);
    CHECK(number(value(simplify(value(apply(Function::Log, {one, two}, context)), context)).expression(), 0, context));
    CHECK(number(value(simplify(value(apply(Function::Log, {two, two}, context)), context)).expression(), 1, context));
    CHECK(property(value(apply(Function::Log, {value(integer(-2, context)), two}, context)), Property::Real, context) == Verdict::Disproven);
    return true;
}

bool exact_logarithms() {
    Context context;
    struct Example { const char *source; const char *expected; };
    const Example examples[] = {
        {"log(64,4)", "3"}, {"log(81,3)", "4"}, {"log(1/8,2)", "-3"},
        {"log(2,2)", "1"}, {"log(27,9)", "3/2"}, {"log(27/8,4/9)", "-3/2"},
        {"log(8/27,4/9)", "3/2"}, {"log(7^123,7^3)", "41"}, {"log(1,1/2)", "0"},
        {"log(sqrt(81),3)+1", "3"}, {"log10(1/1000)", "-3"},
        {"log(exp(1))", "1"}, {"exp(log(2))", "2"}, {"exp(log(-2))", "-2"}
    };
    for (const auto &example : examples) {
        const auto input = value(parse(example.source, context));
        const auto expected = value(parse(example.expected, context));
        const auto normalized = value(normalize(input, context));
        CHECK(normalized.kind() == ExpressionKind::Number && !normalized.precision());
        CHECK(value(numeric_equal(normalized, expected, context)));
        const auto reduced = value(simplify(input, context));
        CHECK(reduced.kind() == ResultKind::Value && reduced.conditions().empty());
        CHECK(reduced.expression().kind() == ExpressionKind::Number && !reduced.expression().precision());
        CHECK(value(numeric_equal(reduced.expression(), expected, context)));
    }
    for (const auto *source : {"log(27/7,9/4)", "log(8+1e-70,2)", "log(-8,2)",
                               "log(exp(z))", "log(exp(complex(0,4)))", "exp(log(z))"}) {
        const auto input = value(parse(source, context));
        CHECK(same_structure(value(normalize(input, context)), input));
    }
    const auto z = value(symbol("z", context));
    Context real({}, {}, value(Assumptions::create({{z, Property::Real}}, context)));
    Context nonzero({}, {}, value(Assumptions::create({{z, Property::Nonzero}}, context)));
    CHECK(same_structure(value(normalize(value(parse("log(exp(z))", context)), real)), z));
    CHECK(same_structure(value(normalize(value(parse("exp(log(z))", context)), nonzero)), z));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    for (const auto &base : {zero, one, value(integer(-2, context))}) {
        const auto invalid = apply(Function::Log, {one, base}, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    const auto pole = parse("exp(log(0))", context);
    CHECK(!pole && pole.error().code == ErrorCode::Domain);

    const auto input = value(parse("log(8,2)", context));
    const auto final = value(round_result(input, 30, context));
    CHECK(final.precision() == 30 && number(final, 3, context));
    const auto step = value(scalar::approximate_step(input, 30, context));
    CHECK(step.precision() == 30);
    CHECK(value(numeric_equal(step, value(exact("2.99999999999999999999999999999", context)), context)));
    return true;
}

bool endpoints() {
    Context context;
    const auto zero = value(integer(0, context)), one = value(integer(1, context)), two = value(integer(2, context));
    const char *circular[][2] = {
        {"asin(1)", "acos(-1)/2"}, {"asin(-1)", "-acos(-1)/2"},
        {"acos(0)", "acos(-1)/2"}, {"atan(1)", "acos(-1)/4"},
        {"atan(-1)", "-acos(-1)/4"}, {"cos(acos(-1/2))", "-1/2"},
        {"sin(asin(2))", "2"}, {"tan(atan(3/4))", "3/4"},
        {"sin(acos(-1/2))", "sqrt(3)/2"}, {"cos(asin(1/2))", "sqrt(3)/2"},
        {"asin(1/2)", "acos(-1)/6"}, {"asin(-1/2)", "-acos(-1)/6"},
        {"acos(1/2)", "acos(-1)/3"}, {"acos(-1/2)", "2*acos(-1)/3"},
        {"sin(acos(-3/5))", "4/5"}, {"cos(asin(3/5))", "4/5"},
        {"sin(2*atan(3/4))", "24/25"}, {"cos(4*atan(3/4))", "-527/625"},
        {"atan(6*exp(-5)/(3*sqrt(4/exp(6))))", "atan(exp(-2))"},
        {"atan(2*(exp(-3)/(2*exp(-2))))", "atan(exp(-1))"}};
    for (const auto &pair : circular) {
        const auto equality = value(equivalent(value(parse(pair[0], context)),
            value(parse(pair[1], context)), context));
        CHECK(equality.verdict() == Verdict::Proven && equality.conditions().empty());
    }
    const auto cut = value(equivalent(value(parse("sqrt(exp(complex(0,2*pi)))", context)),
        value(parse("exp(complex(0,pi))", context)), context));
    CHECK(cut.verdict() != Verdict::Proven);
    const auto approximate_one = value(approximate(one, 15, context));
    for (const auto function : {Function::Asin, Function::Atan}) {
        const auto result = value(apply(function, approximate_one, context));
        CHECK(result.precision() == 15);
    }
    const auto t = value(parse("t", context));
    Context interval({}, {}, value(Assumptions::create({{t, Property::Real},
        {value(parse("1-t", context)), Property::Nonnegative},
        {value(parse("1+t", context)), Property::Nonnegative}}, context)));
    for (auto function : {Function::Asin, Function::Acos}) {
        const auto angle = value(apply(function, t, context));
        CHECK(property(angle, Property::Real, interval) == Verdict::Proven);
        CHECK(property(angle, Property::Real, context) != Verdict::Proven);
    }
    const auto outside = value(simplify(value(parse("sin(acos(2))", context)), context));
    const auto rounded_outside = value(approximate(outside.expression(), 20, context));
    const auto imaginary_part = value(apply(Function::ImagPart, rounded_outside, context));
    CHECK(property(imaginary_part, Property::Negative, context) == Verdict::Proven);
    for (const auto function : {Function::Erf, Function::Si, Function::LambertW})
        CHECK(number(value(simplify(value(apply(function, zero, context)), context)).expression(), 0, context));
    CHECK(number(value(simplify(value(apply(Function::Erfc, zero, context)), context)).expression(), 1, context));
    for (const auto &input : {one, two}) {
        CHECK(number(value(simplify(value(apply(Function::Gamma, input, context)), context)).expression(), 1, context));
        CHECK(number(value(simplify(value(apply(Function::LogGamma, input, context)), context)).expression(), 0, context));
    }
    for (const auto &pair : {std::pair{"gamma(1/2)", "sqrt(acos(-1))"},
                             std::pair{"gamma(7/2)", "15/8*sqrt(acos(-1))"},
                             std::pair{"gamma(-5/2)", "-8/15*sqrt(acos(-1))"}}) {
        const auto result = value(parse(pair.first, context));
        CHECK(same_structure(result, value(parse(pair.second, context))));
        CHECK(same_structure(value(decode(value(encode(result, context)), context)), result));
    }
    const auto endpoint = value(negate(value(apply(Function::Exp, value(integer(-1, context)), context)), context));
    for (const auto function : {Function::LambertW, Function::LambertWMinusOne}) {
        CHECK(number(value(simplify(value(apply(function, endpoint, context)), context)).expression(), -1, context));
        const auto near = value(apply(function, value(exact("-0.36787944117144233", context)), context));
        CHECK(!number(value(simplify(near, context)).expression(), -1, context));
    }
    CHECK(value(numeric_equal(value(simplify(value(apply(Function::Beta, {one, two}, context)), context)).expression(),
        value(exact("0.5", context)), context)));
    const auto negative_infinity = value(infinity(InfinitySign::Negative, context));
    const auto erfc = value(apply(Function::Erfc, negative_infinity, context));
    CHECK(number(value(simplify(erfc, context)).expression(), 2, context));
    CHECK(property(erfc, Property::Integer, context) == Verdict::Proven);
    return true;
}

bool integer_images() {
    Context context;
    struct Case { Function function; double input; std::int64_t expected; };
    for (const auto &test : {Case{Function::Floor, std::nextafter(1.0, 0.0), 0},
                            Case{Function::Ceil, std::nextafter(1.0, 2.0), 2},
                            Case{Function::Round, std::nextafter(0.5, 0.0), 0},
                            Case{Function::Round, 0.5, 1}, Case{Function::Round, -0.5, -1},
                            Case{Function::Floor, -0.1, -1}, Case{Function::Ceil, -0.1, 0},
                            Case{Function::Sign, 1e-100, 1}, Case{Function::Sign, -1e-100, -1}}) {
        const auto input = value(import_binary64(test.input, context));
        const auto result = value(simplify(value(apply(test.function, input, context)), context)).expression();
        CHECK(number(result, test.expected, context));
        CHECK(property(result, Property::Integer, context) == Verdict::Proven);
    }
    const auto half = value(exact("0.499999999999999999999999999999", context));
    CHECK(number(value(simplify(value(apply(Function::Round, half, context)), context)).expression(), 0, context));
    const auto x = value(symbol("x", context));
    const auto facts = value(Assumptions::create({{x, Property::Integer}}, context));
    Context integers({}, {}, facts);
    for (const auto function : {Function::Floor, Function::Ceil, Function::Round})
        CHECK(same_structure(value(simplify(value(apply(function, x, context)), integers)).expression(), x));
    return true;
}

bool combinatorial_shifts() {
    Context context;
    const auto n = value(symbol("n", context)), k = value(symbol("k", context));
    const auto gap = value(subtract(n, k, context));
    const auto natural = value(Assumptions::create({{n, Property::Natural}, {k, Property::Natural}}, context));
    Context counts({}, {}, natural);
    Context support({}, {}, value(natural->with_facts({{gap, Property::Nonnegative}}, context)));
    const auto expr = [&](const char *source) { return value(parse(source, context)); };
    const auto at = [&](int top, int bottom) {
        return std::vector<Rule>{value(rule(n, value(integer(top, context)), context)),
                                 value(rule(k, value(integer(bottom, context)), context))};
    };
    const auto rising = value(simplify(expr("rising(3,n+2)/rising(3,n)"), counts));
    CHECK(rising.conditions().empty() && !contains_call(rising.expression(), Function::Rising, 2));
    CHECK(value(equivalent(rising.expression(), expr("(n+3)*(n+4)"), counts)).verdict() == Verdict::Proven);
    const auto falling = value(formal_simplify(expr("falling(n,k+1)/falling(n,k)"), counts));
    CHECK(!contains_call(falling.expression(), Function::Falling, 2));
    CHECK(value(equivalent(falling.expression(), gap, counts)).verdict() == Verdict::Proven);
    const auto zero_divisor = specialize_conditions(falling.conditions(), at(2, 3), context);
    CHECK(!zero_divisor && zero_divisor.error().code == ErrorCode::Domain);
    CHECK(number(expr("rising(-3,5)"), 0, context) && number(expr("falling(-3,3)"), -60, context));
    CHECK(number(expr("rising(0,0)"), 1, context) && number(expr("falling(0,0)"), 1, context));
    const auto factorial = expr("factorial(2*n+3)/factorial(2*n)");
    CHECK(contains_call(value(simplify(factorial, context)).expression(), Function::Factorial, 1));
    const auto guarded = value(formal_simplify(factorial, context));
    CHECK(guarded.kind() == ResultKind::Conditional);
    CHECK(!contains_call(guarded.expression(), Function::Factorial, 1));
    const auto invalid = specialize_conditions(guarded.conditions(), at(-1, 0), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    const auto forward = value(simplify(factorial, counts));
    CHECK(forward.conditions().empty() && !contains_call(forward.expression(), Function::Factorial, 1));
    CHECK(value(equivalent(forward.expression(), expr("(2*n+1)*(2*n+2)*(2*n+3)"), counts)).verdict() ==
        Verdict::Proven);
    Context positive({}, {}, value(Assumptions::create({{n, Property::PositiveInteger}}, context)));
    const auto previous = value(simplify(expr("factorial(n)/factorial(n-1)"), positive));
    CHECK(previous.conditions().empty() && same_structure(previous.expression(), n));
    CHECK(property(expr("binomial(n,k)"), Property::Nonzero, counts) == Verdict::Undetermined);
    CHECK(property(expr("binomial(n,k)"), Property::PositiveInteger, support) == Verdict::Proven);
    CHECK(property(expr("binomial(n+k,k)"), Property::PositiveInteger, counts) == Verdict::Proven);
    CHECK(number(value(simplify(expr("binomial(n,n+2)"), counts)).expression(), 0, context));
    CHECK(number(value(simplify(expr("binomial(n,n)"), counts)).expression(), 1, context));
    CHECK(same_structure(value(simplify(expr("binomial(n,1)"), counts)).expression(), n));
    const auto ratio = expr("binomial(n+1,k+3)/binomial(n,k)");
    CHECK(contains_call(value(simplify(ratio, counts)).expression(), Function::Binomial, 2));
    const auto conditional = value(formal_simplify(ratio, counts));
    CHECK(conditional.kind() == ResultKind::Conditional);
    CHECK(!contains_call(conditional.expression(), Function::Binomial, 2));
    const auto outside = specialize_conditions(conditional.conditions(), at(6, 7), context);
    CHECK(!outside && outside.error().code == ErrorCode::Domain);
    CHECK(value(specialize_conditions(conditional.conditions(), at(6, 6), context)).empty());
    const auto boundary = value(substitute(conditional.expression(), at(6, 6), context));
    CHECK(number(value(simplify(boundary, context)).expression(), 0, context));
    struct Sample { const char *source; const char *expected; };
    for (const auto &sample : {
            Sample{"factorial(n)/factorial(n+2)", "1/56"},
            Sample{"factorial(n+2)^2/factorial(n)^2", "3136"},
            Sample{"binomial(n+1,k+3)/binomial(n,k)", "7/5"},
            Sample{"binomial(n+2,k)/binomial(n,k)", "28/15"},
            Sample{"binomial(n,k+1)^2/binomial(n,k)^2", "16/9"},
            Sample{"factorial(2*n+3)*binomial(n,k+1)/(factorial(2*n)*binomial(n,k))", "3640"}}) {
        const auto reduced = value(simplify(expr(sample.source), support));
        CHECK(reduced.conditions().empty());
        CHECK(!contains_call(reduced.expression(), Function::Factorial, 1));
        CHECK(!contains_call(reduced.expression(), Function::Binomial, 2));
        const auto evaluated = value(substitute(reduced.expression(), at(6, 2), context));
        CHECK(value(numeric_equal(value(simplify(evaluated, context)).expression(), expr(sample.expected), context)));
    }
    return true;
}

bool source_domains() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto zero = value(integer(0, context)), one = value(integer(1, context));
    const auto logarithm = value(apply(Function::Log, {x, x}, context));
    CHECK(same_structure(value(simplify(logarithm, context)).expression(), logarithm));
    const auto conditional = value(formal_simplify(logarithm, context));
    CHECK(conditional.kind() == ResultKind::Conditional && !conditional.conditions().empty());
    CHECK(number(conditional.expression(), 1, context));
    const auto quotient = value(divide(x, x, context));
    const auto expression = value(apply(Function::Max, {one, one, quotient}, context));
    const auto ordinary = value(simplify(expression, context));
    CHECK(contains_call(ordinary.expression(), Function::Max, 3));
    const auto formal = value(formal_simplify(expression, context));
    CHECK(formal.kind() == ResultKind::Conditional && !formal.conditions().empty());
    CHECK(number(formal.expression(), 1, context));
    const auto shifted = value(parse("gamma(x+3)/gamma(x)", context));
    CHECK(contains_call(value(simplify(shifted, context)).expression(), Function::Gamma, 1));
    const auto recurrence = value(formal_simplify(shifted, context));
    CHECK(recurrence.kind() == ResultKind::Conditional && !recurrence.conditions().empty());
    CHECK(!contains_call(recurrence.expression(), Function::Gamma, 1));
    const auto positive = value(Assumptions::create({{x, Property::Positive}, {x, Property::Real}}, context));
    Context positive_context({}, {}, positive);
    const auto w = value(parse("lambert_w(x*exp(x))", context));
    CHECK(!same_structure(value(simplify(w, context)).expression(), x));
    CHECK(same_structure(value(simplify(w, positive_context)).expression(), x));
    const auto lower = value(parse("lambert_w_minus_one(exp(x)*x)", context));
    const auto below = value(Assumptions::create({{x, Property::Real},
        {value(add(x, one, context)), Property::Negative}}, context));
    Context lower_context({}, {}, below);
    CHECK(same_structure(value(simplify(lower, lower_context)).expression(), x));
    CHECK(!same_structure(value(simplify(w, lower_context)).expression(), x));
    const auto product = value(simplify(shifted, positive_context));
    CHECK(product.conditions().empty() && !contains_call(product.expression(), Function::Gamma, 1));
    CHECK(value(equivalent(product.expression(), value(parse("x*(x+1)*(x+2)", context)),
        positive_context)).verdict() == Verdict::Proven);
    const auto inverse = value(simplify(value(parse("gamma(x)/gamma(x+2)", context)), positive_context));
    CHECK(inverse.conditions().empty() && !contains_call(inverse.expression(), Function::Gamma, 1));
    CHECK(value(equivalent(inverse.expression(), value(parse("1/(x*(x+1))", context)),
        positive_context)).verdict() == Verdict::Proven);
    const auto unrelated = value(parse("gamma(3/4)/gamma(1/4)", context));
    CHECK(contains_call(value(simplify(unrelated, context)).expression(), Function::Gamma, 1));
    const auto at_zero = value(Assumptions::create({{x, Property::Nonzero, false}}, context));
    Context zero_context({}, {}, at_zero);
    CHECK(property(expression, Property::Defined, zero_context) == Verdict::Disproven);
    const auto real = value(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, real);
    const auto cosine = value(apply(Function::Cos, value(apply(Function::Abs, x, context)), context));
    CHECK(same_structure(value(simplify(cosine, real_context)).expression(), value(apply(Function::Cos, x, context))));
    CHECK(same_structure(value(simplify(cosine, context)).expression(), cosine));
    CHECK(!same_structure(value(simplify(value(apply(Function::Si, value(exact("1e-100", context)), context)), context)).expression(), zero));
    const auto angle = value(parse("atan2(-abs(0),-1)", context));
    CHECK(property(angle, Property::Positive, context) == Verdict::Undetermined);
    const auto simplified_angle = value(simplify(angle, context)).expression();
    CHECK(property(simplified_angle, Property::Positive, context) == Verdict::Disproven);
    const auto negative_pi = value(parse("-acos(-1)", context));
    const auto identity = value(equivalent(simplified_angle, negative_pi, context));
    CHECK(identity.verdict() == Verdict::Proven && identity.conditions().empty());
    return true;
}

bool banks() {
    Context context;
    const auto x = value(symbol("x", context));
    const auto upper = value(exact("0", context)), lower = value(exact("-0", context));
    struct Bank { Function function; const char *x, *re, *im; };
    // mpmath, 145 digits, at x + 10^-110 i.
    const Bank cases[] = {
        {Function::Ei, "-2", "-0.04890051070806111956723984", "3.141592653589793238462643"},
        {Function::E1, "-2", "-4.954234356001890163379505", "-3.141592653589793238462643"},
        {Function::Li, "0.25", "-0.1186620564471231053050957", "3.141592653589793238462643"},
        {Function::Ci, "-2", "0.4229808287748649956985652", "3.141592653589793238462643"},
        {Function::EllipticK, "1.5", "1.656638170236594166448468", "1.415737208425956198892166"},
        {Function::EllipticE, "1.5", "0.7163119387000892647018471", "-0.3360340672688616631343359"},
        {Function::LambertW, "-1", "-0.3181315052047641353126543", "1.337235701430689408901162"}
    };
    for (const auto &sample : cases) {
        const auto re = value(exact(sample.x, context));
        const auto call = value(apply(sample.function, x, context));
        const auto plus = value(complex(re, upper, context)), minus = value(complex(re, lower, context));
        CHECK(!same_structure(plus, minus));
        CHECK(value(equivalent(plus, minus, context)).verdict() == Verdict::Proven);
        for (const auto &point : {plus, minus}) {
            CHECK(value(numeric_equal(point, re, context)));
            CHECK(value(numeric_compare(point, re, context)) == 0);
            CHECK(value(equivalent(point, re, context)).verdict() == Verdict::Proven);
            const auto restored = value(decode(value(encode(point, context)), context));
            CHECK(same_structure(restored, point) && structural_hash(restored) == structural_hash(point));
            CHECK(same_structure(value(simplify(point, context)).expression(), re));
        }
        const auto at = [&](const Expression &point) {
            const auto result = value(substitute(call, value(rule(x, point, context)), context));
            const auto reduced = value(simplify(result, context));
            return value(decode(value(encode(reduced.expression(), context)), context));
        };
        const auto above = at(plus), below = at(minus);
        CHECK(property(above, Property::Real, context) == Verdict::Disproven);
        CHECK(value(equivalent(above, below, context)).verdict() != Verdict::Proven);
        const auto expected = value(complex(value(exact(sample.re, context)), value(exact(sample.im, context)), context));
        CHECK(value(numeric_equal(value(round_result(above, 25, context)), expected, context)));
        const auto conjugate = value(complex(value(exact(sample.re, context)),
            value(negate(value(exact(sample.im, context)), context)), context));
        CHECK(value(numeric_equal(value(approximate(below, 25, context)), conjugate, context)));
    }
    const auto re = value(exact("-0.1", context));
    const auto branch = value(apply(Function::LambertWMinusOne, value(complex(re, lower, context)), context));
    CHECK(property(branch, Property::Real, context) == Verdict::Disproven);
    const auto result = value(round_result(value(simplify(branch, context)).expression(), 25, context));
    CHECK(value(numeric_equal(result,
        value(parse("complex(-4.449098178700889864086716,-7.307060789217608631014417)", context)), context)));
    return true;
}

bool retained_continuations() {
    Context context;
    const auto x = value(symbol("x", context)), y = value(symbol("y", context));
    for (const auto function : {Function::Beta, Function::Atan2, Function::Log}) {
        const auto call = value(apply(function, {x, y}, context));
        const auto approximate_call = value(approximate(call, 19, context));
        const auto result = value(simplify(approximate_call, context));
        CHECK(contains_call(result.expression(), function, 2));
        CHECK(same_structure(value(decode(value(encode(result.expression(), context)), context)), result.expression()));
    }
    const auto negative_half = value(approximate(value(exact("-0.5", context)), 19, context));
    const auto gamma = value(apply(Function::Gamma, negative_half, context));
    CHECK(gamma.precision() == 19 && value(numeric_equal(gamma, value(exact("-3.544907701811032055", context)), context)));
    const auto log_gamma = value(apply(Function::LogGamma, negative_half, context));
    CHECK(contains_call(value(simplify(log_gamma, context)).expression(), Function::LogGamma, 1));
    CHECK(property(log_gamma, Property::Defined, context) == Verdict::Proven);
    struct Sample { Function function; const char *expected; };
    for (const auto &sample : {Sample{Function::Digamma, "0.03648997397857652056"},
             Sample{Function::Ei, "-0.5597735947761608117"},
             Sample{Function::Ci, "complex(-0.1777840788066129013,3.141592653589793238)"},
             Sample{Function::E1, "complex(-0.4542199048631735799,-3.141592653589793238)"}}) {
        const auto call = value(apply(sample.function, negative_half, context));
        CHECK(call.precision() == 19 && value(numeric_equal(call, value(parse(sample.expected, context)), context)));
        CHECK(property(call, Property::Defined, context) == Verdict::Proven);
        CHECK(same_structure(value(simplify(call, context)).expression(), call));
    }
    for (const auto function : {Function::Max, Function::Min}) {
        const auto call = value(approximate(value(apply(function, {x, y, value(integer(2, context))}, context)), 19, context));
        CHECK(contains_call(value(simplify(call, context)).expression(), function, 3));
    }
    return true;
}
} // namespace

int unit_test_special_function_semantics(int, char **) {
    return domains() && multiple_operands() && exact_logarithms() && endpoints() && integer_images() &&
        combinatorial_shifts() && source_domains() && banks() && retained_continuations() ? 0 : 1;
}
