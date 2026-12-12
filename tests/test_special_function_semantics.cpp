#include <lmcas/functions.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
using namespace lmcas::semantics;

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
    CHECK(property(value(apply(Function::Ci, minus_one, context)), Property::Real, context) == Verdict::Disproven);
    CHECK(property(value(apply(Function::Li, half, context)), Property::Real, context) == Verdict::Proven);
    for (const auto function : {Function::Ei, Function::Ci, Function::Li, Function::LambertWMinusOne}) {
        const auto pole = apply(function, zero, context);
        CHECK(!pole && pole.error().code == ErrorCode::Domain);
    }
    const auto li_pole = apply(Function::Li, one, context);
    CHECK(!li_pole && li_pole.error().code == ErrorCode::Domain);
    const auto composed_li_pole = parse("li(exp(0))", context);
    CHECK(!composed_li_pole && composed_li_pole.error().code == ErrorCode::Domain);
    const auto li = value(apply(Function::Li, x, context));
    const auto positive_x = value(Assumptions::create({{x, Property::Positive}, {x, Property::Real}}, context));
    Context positive_context({}, {}, positive_x);
    CHECK(property(li, Property::Defined, positive_context) == Verdict::Undetermined);
    const auto regular_x = value(Assumptions::create({{x, Property::Positive}, {x, Property::Real},
        {value(subtract(x, one, context)), Property::Nonzero}}, context));
    Context regular_context({}, {}, regular_x);
    CHECK(property(li, Property::Defined, regular_context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Ei, value(exact("1e-100", context)), context)), Property::Defined, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Li, value(exact("1.00000000000000000001", context)), context)), Property::Defined, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Beta, {half, two}, context)), Property::Positive, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Beta, {value(negate(half, context)), half}, context)), Property::Defined, context) == Verdict::Proven);
    CHECK(property(value(apply(Function::Beta, {minus_one, one}, context)), Property::Defined, context) == Verdict::Undetermined);
    for (const auto &arguments : {std::vector<Expression>{zero, two}, {two, zero}, {minus_one, half}, {half, minus_one}}) {
        const auto pole = apply(Function::Beta, arguments, context);
        CHECK(!pole && pole.error().code == ErrorCode::Domain);
    }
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
        {"sin(acos(-3/5))", "4/5"}, {"cos(asin(3/5))", "4/5"}};
    for (const auto &pair : circular) {
        const auto equality = value(equivalent(value(parse(pair[0], context)),
            value(parse(pair[1], context)), context));
        CHECK(equality.verdict() == Verdict::Proven && equality.conditions().empty());
    }
    const auto approximate_one = value(approximate(one, 15, context));
    for (const auto function : {Function::Asin, Function::Atan}) {
        const auto result = value(apply(function, approximate_one, context));
        CHECK(result.precision() == 15);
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
    for (const auto function : {Function::LogGamma, Function::Digamma, Function::Ei, Function::Ci}) {
        const auto call = value(apply(function, negative_half, context));
        CHECK(contains_call(value(simplify(call, context)).expression(), function, 1));
        CHECK(property(call, Property::Defined, context) == Verdict::Proven);
    }
    for (const auto function : {Function::Max, Function::Min}) {
        const auto call = value(approximate(value(apply(function, {x, y, value(integer(2, context))}, context)), 19, context));
        CHECK(contains_call(value(simplify(call, context)).expression(), function, 3));
    }
    return true;
}
} // namespace

int main() {
    return domains() && multiple_operands() && endpoints() && integer_images() && source_domains() &&
        retained_continuations() ? 0 : 1;
}
