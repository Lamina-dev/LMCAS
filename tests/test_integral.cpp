#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/scalar_tasks.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <utility>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;

template<class T>
static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

static bool equal(const Expression &a, const Expression &b, Context &context) {
    return take(semantics::equivalent(a, b, context)).verdict() == Verdict::Proven;
}

static bool numeric_value(const Outcome<semantics::Result> &result, const Expression &expected, Context &context) {
    return result && result.value().kind() == ResultKind::Value &&
        take(numeric_equal(result.value().expression(), expected, context));
}

static Expression expression(const char *source, Context &context) {
    const auto parsed = take(parse(source, context));
    return take(substitute(parsed, take(rule(take(symbol("pi", context)),
        take(scalar::pi(context)), context)), context));
}

static bool constant_equal(const Expression &a, const Expression &b, Context &context) {
    const auto proof = take(semantics::equivalent(a, b, context));
    if (proof.verdict() != Verdict::Undetermined) return proof.verdict() == Verdict::Proven;
    const auto close = take(scalar::approximately_equal(take(approximate(a, 40, context)),
        take(approximate(b, 40, context)), take(exact("1e-35", context)), context));
    return close && *close;
}

static semantics::Result integral_sample(const char *source, Context &context) {
    auto answer = calculus::integrate(expression(source, context), context);
    if (!answer) std::fprintf(stderr, "%s: %s\n", source, answer.error().message);
    else if (answer.value().kind() != ResultKind::Value || !answer.value().conditions().empty()) {
        std::fprintf(stderr, "unresolved integral: %s => %s (%zu conditions)\n", source,
            take(display(answer.value().expression(), context)).c_str(), answer.value().conditions().size());
        for (const auto &condition : answer.value().conditions())
            std::fprintf(stderr, "condition: %s property=%u truth=%d\n",
                take(display(condition.subject, context)).c_str(),
                static_cast<unsigned>(condition.property), condition.truth);
    }
    return take(std::move(answer));
}

int main() {
    try {
        Context context;
        for (auto [source, expected] : {
                 std::pair{"integral(x,0,pi,sqrt(1+cos(x)^2))", "2*elliptic_e(-1)"},
                 std::pair{"integral(x,0,pi,sqrt(1+sin(x)^2))", "2*elliptic_e(-1)"},
                 std::pair{"integral(x,pi,0,sqrt(4-2*sin(2*x+1)^2))", "-4*elliptic_e(1/2)"},
                 std::pair{"integral(x,0,pi/2,1/sqrt(1-sin(x)^2/2))", "elliptic_k(1/2)"}}) {
            const auto answer = integral_sample(source, context);
            CHECK(answer.kind() == ResultKind::Value && equal(answer.expression(), expression(expected, context), context));
        }
        {
            const auto m = expression("m", context), s = expression("s", context);
            Context density({}, {}, take(Assumptions::create({{m, Property::Real}, {s, Property::Positive}}, context)));
            const auto area = integral_sample("integral(x,m-s,m+s,exp(-(x-m)^2/(2*s^2))/(s*sqrt(2*acos(-1))))", density);
            CHECK(area.kind() == ResultKind::Value && area.conditions().empty());
            CHECK(take(free_variables(area.expression(), density)).empty());
            CHECK(equal(area.expression(), expression("erf(sqrt(1/2))", density), density));
            const auto rounded = take(round_result(area.expression(), 2, density));
            CHECK(take(numeric_equal(rounded, take(exact("0.68", density)), density)));
            const auto scaled = integral_sample("integral(t,-2*s,0,3*exp(-t^2/(3*s^2))/(s*sqrt(3*pi)))", density);
            CHECK(scaled.kind() == ResultKind::Value && scaled.conditions().empty());
            CHECK(take(free_variables(scaled.expression(), density)).empty());
            CHECK(constant_equal(scaled.expression(), expression("3*erf(sqrt(4/3))/2", density), density));
        }
        const auto zero = take(integer(0, context)), one = take(integer(1, context));
        const auto two = take(integer(2, context)), three = take(integer(3, context));
        const auto minus_one = take(integer(-1, context)), minus_two = take(integer(-2, context));
        const auto half = take(rational(one, two, context));
        const auto x = take(symbol("x", context)), y = take(symbol("y", context));
        const auto positive_infinity = take(infinity(InfinitySign::Positive, context));
        const auto negative_infinity = take(infinity(InfinitySign::Negative, context));
        const auto square = take(power(x, two, context));
        const auto reciprocal = take(power(x, minus_one, context));
        const auto inverse_square = take(power(x, minus_two, context));
        const auto call = [&](const Expression &body, const Expression &a, const Expression &b) {
            return take(integral(body, {x, a, b}, context));
        };
        const auto integrate = [&](const Expression &body, const Expression &a, const Expression &b) {
            return calculus::integrate(call(body, a, b), context);
        };

        CHECK(numeric_value(integrate(inverse_square, one, two), half, context));
        CHECK(numeric_value(integrate(inverse_square, minus_one, one), positive_infinity, context));
        CHECK(numeric_value(integrate(take(negate(inverse_square, context)), minus_one, one), negative_infinity, context));
        CHECK(numeric_value(integrate(inverse_square, one, minus_one), negative_infinity, context));
        CHECK(numeric_value(integrate(take(negate(inverse_square, context)), one, minus_one), positive_infinity, context));
        auto divergent = integrate(reciprocal, minus_one, one);
        CHECK(!divergent && divergent.error().code == ErrorCode::Domain);
        divergent = integrate(reciprocal, one, minus_one);
        CHECK(!divergent && divergent.error().code == ErrorCode::Domain);
        const auto undefined_fact = Assumptions::create(
            {{call(reciprocal, minus_one, one), Property::Finite}}, context);
        CHECK(!undefined_fact && undefined_fact.error().code == ErrorCode::ConflictingRules);
        const auto divergent_fact = Assumptions::create(
            {{call(inverse_square, minus_one, one), Property::Finite}}, context);
        CHECK(!divergent_fact && divergent_fact.error().code == ErrorCode::ConflictingRules);
        CHECK(take(semantics::query(call(inverse_square, one, two), Property::Finite, context)).verdict()
            == Verdict::Proven);
        const auto logarithm = take(apply(Function::Ln, two, context));
        auto logarithmic = integrate(reciprocal, one, two);
        CHECK(logarithmic && logarithmic.value().kind() == ResultKind::Value);
        CHECK(equal(logarithmic.value().expression(), logarithm, context));
        logarithmic = integrate(reciprocal, minus_two, minus_one);
        CHECK(logarithmic && logarithmic.value().kind() == ResultKind::Value);
        CHECK(equal(logarithmic.value().expression(), take(negate(logarithm, context)), context));

        const auto inverse_fourth = take(power(x, take(integer(-4, context)), context));
        const auto dominant = take(subtract(inverse_fourth, inverse_square, context));
        CHECK(numeric_value(integrate(dominant, minus_one, one), positive_infinity, context));
        CHECK(numeric_value(integrate(take(negate(dominant, context)), minus_one, one), negative_infinity, context));
        const auto cancelling = take(subtract(dominant, inverse_fourth, context));
        CHECK(numeric_value(integrate(cancelling, minus_one, one), negative_infinity, context));
        CHECK(numeric_value(integrate(square, minus_one, one), take(rational(two, three, context)), context));
        CHECK(numeric_value(integrate(square, one, zero), take(rational(minus_one, three, context)), context));

        const auto inverse_root = take(power(x, take(negate(half, context)), context));
        CHECK(numeric_value(integrate(inverse_root, zero, one), two, context));
        CHECK(numeric_value(integrate(inverse_root, one, zero), minus_two, context));
        auto nonreal = integrate(inverse_root, minus_one, zero);
        CHECK(!nonreal && nonreal.error().code == ErrorCode::Domain);
        const auto fractional_cancel = take(subtract(inverse_root, inverse_root, context));
        CHECK(numeric_value(integrate(fractional_cancel, minus_one, one), zero, context));

        CHECK(numeric_value(integrate(inverse_square, one, positive_infinity), one, context));
        CHECK(numeric_value(integrate(inverse_square, negative_infinity, minus_one), one, context));
        CHECK(numeric_value(integrate(inverse_square, positive_infinity, one), minus_one, context));
        const auto tail = take(power(x, take(rational(take(integer(-3, context)), two, context)), context));
        CHECK(numeric_value(integrate(tail, one, positive_infinity), two, context));
        CHECK(numeric_value(integrate(square, negative_infinity, positive_infinity), positive_infinity, context));
        divergent = integrate(x, negative_infinity, positive_infinity);
        CHECK(!divergent && divergent.error().code == ErrorCode::Domain);
        divergent = integrate(take(subtract(inverse_square, one, context)), zero, positive_infinity);
        CHECK(!divergent && divergent.error().code == ErrorCode::Domain);
        const auto dominant_tail = take(subtract(square, x, context));
        CHECK(numeric_value(integrate(dominant_tail, one, positive_infinity), positive_infinity, context));
        const auto equal_infinities = call(one, positive_infinity, positive_infinity);
        auto unresolved = calculus::integrate(equal_infinities, context);
        CHECK(unresolved && unresolved.value().kind() == ResultKind::Unevaluated);
        CHECK(same_structure(unresolved.value().expression(), equal_infinities));

        const auto zero_power = take(power(x, zero, context));
        CHECK(numeric_value(integrate(zero_power, minus_one, one), two, context));
        auto singleton = integrate(zero_power, zero, zero);
        CHECK(!singleton && singleton.error().code == ErrorCode::Domain);
        singleton = integrate(inverse_square, zero, zero);
        CHECK(!singleton && singleton.error().code == ErrorCode::Domain);
        CHECK(numeric_value(integrate(square, zero, zero), zero, context));
        CHECK(numeric_value(integrate(zero_power, one, one), zero, context));

        const auto binomial = take(power(take(add(x, one, context)), three, context));
        CHECK(numeric_value(integrate(binomial, zero, one), take(rational(take(integer(15, context)), take(integer(4, context)), context)), context));
        const auto quotient = take(divide(take(add(square, one, context)), square, context));
        CHECK(numeric_value(integrate(quotient, one, two), take(rational(three, two, context)), context));
        const auto scaled = take(divide(square, two, context));
        CHECK(numeric_value(integrate(scaled, zero, one), take(rational(one, take(integer(6, context)), context)), context));

        // Exponents retain Number precision, including beyond int64 and close
        // rational exponents which binary64 cannot distinguish from one.
        const auto large = take(exact("9223372036854775808", context));
        const auto next = take(exact("9223372036854775809", context));
        const auto huge_power = take(power(x, large, context));
        CHECK(numeric_value(integrate(huge_power, zero, one), take(rational(one, next, context)), context));
        const auto rational_power = take(power(x, take(rational(large, next, context)), context));
        CHECK(numeric_value(integrate(rational_power, zero, one),
            take(rational(next, take(exact("18446744073709551617", context)), context)), context));

        auto real_x = take(Assumptions::create({{x, Property::Real}}, context));
        Context outer_real({}, {}, real_x);
        const auto same_name_endpoint = call(x, zero, x);
        auto endpoint_result = calculus::integrate(same_name_endpoint, outer_real);
        CHECK(endpoint_result && endpoint_result.value().kind() == ResultKind::Value);
        const auto expected_square = take(multiply(half, square, outer_real));
        CHECK(equal(endpoint_result.value().expression(), expected_square, outer_real));
        endpoint_result = calculus::integrate(same_name_endpoint, context);
        CHECK(endpoint_result && endpoint_result.value().kind() == ResultKind::Conditional);
        bool real_endpoint_condition = false;
        for (const auto &condition : endpoint_result.value().conditions()) {
            if (same_structure(condition.subject, x) && condition.property == Property::Real)
                real_endpoint_condition = true;
        }
        CHECK(real_endpoint_condition);
        CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);

        auto real_xy = take(Assumptions::create({{x, Property::Real}, {y, Property::Real}}, context));
        Context endpoints({}, {}, real_xy);
        auto symbolic = calculus::integrate(call(square, x, y), endpoints);
        CHECK(symbolic && symbolic.value().kind() == ResultKind::Value);
        const auto cube_x = take(power(x, three, endpoints)), cube_y = take(power(y, three, endpoints));
        const auto third = take(rational(one, three, endpoints));
        const auto expected = take(subtract(take(multiply(third, cube_y, endpoints)), take(multiply(third, cube_x, endpoints)), endpoints));
        CHECK(equal(symbolic.value().expression(), expected, endpoints));

        const auto collapsing_interval = call(zero_power, zero, y);
        auto collapsing_result = calculus::integrate(collapsing_interval, endpoints);
        CHECK(collapsing_result && collapsing_result.value().kind() == ResultKind::Unevaluated);
        CHECK(same_structure(collapsing_result.value().expression(), collapsing_interval));
        auto zero_y = take(Assumptions::create({{y, Property::Nonzero, false}}, context));
        Context collapsed({}, {}, zero_y);
        collapsing_result = calculus::integrate(collapsing_interval, collapsed);
        CHECK(!collapsing_result && collapsing_result.error().code == ErrorCode::Domain);
        auto positive_y = take(Assumptions::create({{y, Property::Positive}}, context));
        Context separated({}, {}, positive_y);
        collapsing_result = calculus::integrate(collapsing_interval, separated);
        CHECK(collapsing_result && collapsing_result.value().kind() == ResultKind::Value);
        CHECK(equal(collapsing_result.value().expression(), y, separated));

        const auto coefficient_body = take(multiply(y, x, context));
        auto conditional = integrate(coefficient_body, zero, one);
        CHECK(conditional && conditional.value().kind() == ResultKind::Conditional);
        CHECK(!conditional.value().conditions().empty());
        for (const auto &condition : conditional.value().conditions())
            CHECK(same_structure(condition.subject, y));
        CHECK(equal(conditional.value().expression(), take(divide(y, two, endpoints)), endpoints));
        CHECK(numeric_value(integrate(take(subtract(coefficient_body, coefficient_body, context)), minus_one, one), zero, context));
        const auto imaginary = take(complex(zero, one, context));
        const auto imaginary_body = take(multiply(imaginary, x, context));
        CHECK(numeric_value(integrate(take(subtract(imaginary_body, imaginary_body, context)), minus_one, one), zero, context));
        const auto unknown_sign = call(take(multiply(y, inverse_square, context)), minus_one, one);
        unresolved = calculus::integrate(unknown_sign, context);
        CHECK(unresolved && unresolved.value().kind() == ResultKind::Unevaluated);
        CHECK(same_structure(unresolved.value().expression(), unknown_sign));

        auto positive_x = take(Assumptions::create({{x, Property::Positive}}, context));
        Context masked_positive({}, {}, positive_x);
        auto masked = calculus::integrate(call(reciprocal, minus_one, one), masked_positive);
        CHECK(!masked && masked.error().code == ErrorCode::Domain);
        CHECK(take(semantics::query(x, Property::Positive, masked_positive)).verdict() == Verdict::Proven);
        auto zero_x = take(Assumptions::create({{x, Property::Nonzero, false}}, context));
        Context masked_zero({}, {}, zero_x);
        CHECK(numeric_value(calculus::integrate(call(inverse_square, one, two), masked_zero), half, context));
        CHECK(take(semantics::query(x, Property::Nonzero, masked_zero)).verdict() == Verdict::Disproven);

        const auto inner = call(x, zero, one);
        CHECK(numeric_value(integrate(inner, zero, two), one, context));
        const auto nested_endpoint = call(x, zero, x);
        CHECK(numeric_value(integrate(nested_endpoint, zero, one),
            take(rational(one, take(integer(6, context)), context)), context));
        const auto bytes = take(symbol(std::string_view("\0x", 2), context));
        const auto byte_integral = take(integral(bytes, {bytes, zero, one}, context));
        CHECK(numeric_value(calculus::integrate(byte_integral, context), half, context));

        // Rational and absolute-value primitives retain exact endpoint values.
        const auto rational_family = take(divide(one, take(add(square, one, context)), context));
        const auto algebraic_family = take(apply(Function::Sqrt, take(add(square, one, context)), context));
        const auto trigonometric_family = take(apply(Function::Sin, x, context));
        CHECK(numeric_value(integrate(trigonometric_family, minus_one, one), zero, context));
        const auto square_root = take(power(square, half, context));
        const auto rational_integral = integrate(rational_family, minus_one, one);
        CHECK(rational_integral && rational_integral.value().kind() == ResultKind::Value);
        CHECK(equal(rational_integral.value().expression(),
            take(multiply(two, take(apply(Function::Atan, one, context)), context)), context));
        CHECK(numeric_value(integrate(square_root, minus_one, one), one, context));
        const auto root_request = call(algebraic_family, minus_one, one);
        const auto root_integral = calculus::integrate(root_request, context);
        CHECK(root_integral && root_integral.value().kind() == ResultKind::Value);
        // Conjugate logarithms need not have a proved symbolic normal form.
        CHECK(constant_equal(root_integral.value().expression(),
            take(parse("sqrt(2)+ln(1+sqrt(2))", context)), context));

        const auto absolute = take(apply(Function::Abs, x, context));
        CHECK(numeric_value(integrate(absolute, minus_one, one), one, context));
        CHECK(numeric_value(integrate(absolute, one, minus_one), minus_one, context));
        const auto shifted_absolute = take(apply(Function::Abs, take(subtract(x, half, context)), context));
        CHECK(numeric_value(integrate(shifted_absolute, zero, one), take(divide(half, two, context)), context));
        const auto root_two = take(apply(Function::Sqrt, two, context));
        const auto cone_integrand = take(multiply(absolute, root_two, context));
        const auto cone = integrate(cone_integrand, zero, one);
        CHECK(cone && cone.value().kind() == ResultKind::Value);
        CHECK(equal(cone.value().expression(), take(divide(root_two, two, context)), context));
        CHECK(take(semantics::query(x, Property::Real, context)).verdict() == Verdict::Undetermined);
        {
            Budget budget;
            budget.max_steps = 40'000'000;
            Context bounded(budget);
            const auto body = take(parse("1/cos(3*x-3)^4", bounded));
            const auto upper = take(add(one, take(divide(take(scalar::pi(bounded)),
                take(integer(12, bounded)), bounded)), bounded));
            const auto request = take(integral(body, {x, one, upper}, bounded));
            const auto answer = calculus::integrate(request, bounded);
            CHECK(answer && answer.value().kind() == ResultKind::Value && answer.value().conditions().empty());
            CHECK(equal(answer.value().expression(), take(parse("4/9", context)), context));
        }

        struct IntegralSample { const char *request; const char *expected; };
        for (const auto &sample : {
            IntegralSample{"integral(z,-1,1,1/sqrt(1+z^2))", "2*ln(1+sqrt(2))"},
            IntegralSample{"integral(z,-1,2,sqrt(4+(2*z-1)^2))", "(3*sqrt(13)+4*ln((3+sqrt(13))/2))/2"},
            IntegralSample{"integral(z,0,3,abs(sqrt(z+1)-sqrt(2)))", "6-11*sqrt(2)/3"}}) {
            const auto answer = integral_sample(sample.request, context);
            CHECK(answer.kind() == ResultKind::Value && answer.conditions().empty());
            const bool matches = constant_equal(answer.expression(), expression(sample.expected, context), context);
            if (!matches) std::fprintf(stderr, "%s: actual=%s expected=%s\n", sample.request,
                take(display(answer.expression(), context)).c_str(), sample.expected);
            CHECK(matches);
        }
        for (const auto &sample : {
            IntegralSample{"integral(z,0,pi/2,(z+sin(z))/(1+cos(z)))", "pi/2"},
            IntegralSample{"integral(z,pi/2,0,(z+sin(z))/(1+cos(z)))", "-pi/2"},
            IntegralSample{"integral(z,2*pi,5*pi/2,(z+sin(z))/(1+cos(z)))", "5*pi/2"},
            IntegralSample{"integral(z,0,pi/4,(z-sin(-2*z)/2)/(1+cos(-2*z)))", "pi/8"},
            IntegralSample{"integral(z,-1,-1+pi/6,(3*z+3+sin(3*z+3))/(1+cos(3*z+3)))", "pi/6"},
            IntegralSample{"integral(z,0,pi/4,ln(1+tan(z)))", "pi*ln(2)/8"},
            IntegralSample{"integral(z,1,1+pi/12,ln(1+tan(3*z-3)))", "pi*ln(2)/24"},
            IntegralSample{"integral(z,1+pi/12,1,ln(1+tan(3*z-3)))", "-pi*ln(2)/24"},
            IntegralSample{"integral(z,0,pi/12,ln(1+tan(pi/4-3*z)))", "pi*ln(2)/24"},
            IntegralSample{"integral(z,pi/12,0,ln(1+tan(pi/4-3*z)))", "-pi*ln(2)/24"},
            IntegralSample{"integral(z,0,pi/4,ln(1+tan(z))/5)", "pi*ln(2)/40"},
            IntegralSample{"integral(z,0,pi/2,-ln(sin(z))/3)", "pi*ln(2)/6"},
            IntegralSample{"integral(z,-2,-2+pi/8,(4*z+8+sin(4*z+8))/(1+cos(4*z+8)))", "pi/8"},
            IntegralSample{"integral(z,1,1+pi/6,(-3*z+3-sin(-3*z+3))/(1+cos(-3*z+3)))", "-pi/6+2*ln(2)/3"},
            IntegralSample{"integral(z,1,3,1/(z-1+sqrt(4-(z-1)^2)))", "pi/4"},
            IntegralSample{"integral(z,3,1,1/(z-1+sqrt(4-(z-1)^2)))", "-pi/4"},
            IntegralSample{"integral(z,0,1,1/(z+sqrt(1-z^2)))", "pi/4"},
            IntegralSample{"integral(z,-2,1,1/(z+2+sqrt(9-(z+2)^2)))", "pi/4"},
            IntegralSample{"integral(z,0,pi/2,sqrt(1-sin(2*z)))", "2*(sqrt(2)-1)"},
            IntegralSample{"integral(z,0,pi/6,sqrt(1+sin(6*z)))", "2/3"},
            IntegralSample{"integral(z,0,pi/2,1/(1+cos(z)^2))", "pi/(2*sqrt(2))"},
            IntegralSample{"integral(z,0,2*pi,1/(1+cos(z)^2))", "sqrt(2)*pi"},
            IntegralSample{"integral(z,2*pi,0,1/(1+cos(z)^2))", "-sqrt(2)*pi"},
            IntegralSample{"integral(z,0,2*pi,1/(1+cos(z)))", "infinity(1)"},
            IntegralSample{"integral(z,2*pi,0,1/(1+cos(z)))", "infinity(-1)"},
            IntegralSample{"integral(z,0,2*pi,1/(2+cos(z)))", "2*pi/sqrt(3)"},
            IntegralSample{"integral(z,0,pi,abs(1+2*cos(z)))", "pi/3+2*sqrt(3)"},
            IntegralSample{"integral(z,1,1+pi/3,abs(1+2*cos(3*z-3)))", "pi/9+2*sqrt(3)/3"},
            IntegralSample{"integral(z,1,1+pi/6,1/(2+3*cos(3*(z-1))^2))", "pi/(6*sqrt(10))"},
            IntegralSample{"integral(z,-1,-1+pi/4,1/(3-2*cos(2*(z+1))^2))", "pi/(4*sqrt(3))"},
            IntegralSample{"integral(z,0,2*pi,1/(3-2*cos(z)^2))", "2*pi/sqrt(3)"},
            IntegralSample{"integral(z,2*pi,0,1/(3-2*cos(z)^2))", "-2*pi/sqrt(3)"},
            IntegralSample{"integral(z,pi/2,pi,1/(3-2*cos(z)^2))", "pi/(2*sqrt(3))"},
            IntegralSample{"integral(z,-1,-1+pi/4,1/(3-2*cos(-2*(z+1))^2))", "pi/(4*sqrt(3))"},
            IntegralSample{"integral(z,1,1+pi/3,1/(5-4*sin(3-3*z)^2))", "pi/(3*sqrt(5))"},
            IntegralSample{"integral(z,0,pi/4,1/cos(z)^10)", "1328/315"},
            IntegralSample{"integral(z,pi/4,pi/2,1/sin(z)^4)", "4/3"},
            IntegralSample{"integral(z,0,pi,1/cos(z)^4)", "infinity(1)"},
            IntegralSample{"integral(z,0,pi,abs(cos(z)^6))", "5*pi/16"},
            IntegralSample{"integral(z,0,pi,abs(cos(z)^(-4)))", "infinity(1)"},
            IntegralSample{"integral(z,2*pi/3,pi,sqrt(cos(z)^2)/cos(z))", "-pi/3"},
            IntegralSample{"integral(z,0,pi,z*sqrt(cos(z)^2-cos(z)^4))", "pi/2"},
            IntegralSample{"integral(z,0,pi/2,z*sqrt(cos(2*z)^2-cos(2*z)^4))", "pi/8"},
            IntegralSample{"integral(z,0,pi,sqrt(2-2*cos(4*z)))", "4"},
            IntegralSample{"integral(z,1/3,1/3+pi/3,sqrt(8-8*cos(6*z-2)))", "8/3"},
            IntegralSample{"integral(z,1/3,(1-pi)/3,sqrt(8-8*cos(2-6*z)))", "-8/3"},
            IntegralSample{"integral(z,0,pi,z^2*abs(cos(z)))", "pi^2/2+2*pi-4"},
            IntegralSample{"integral(z,0,infinity(1),1/(exp(z+1)+exp(3-z)))", "exp(-2)*(pi/2-atan(exp(-1)))"},
            IntegralSample{"integral(z,1/2,3/2,1/sqrt(abs(z^2-z)))", "pi/2+ln(2+sqrt(3))"},
            IntegralSample{"integral(z,0,pi/2,ln(sin(z)))", "-pi*ln(2)/2"},
            IntegralSample{"integral(z,-pi/21,5*pi/42,ln(sin(3*z+pi/7)))", "-pi*ln(2)/6"},
            IntegralSample{"integral(z,0,infinity(1),1/(1+z^4))", "pi*sqrt(2)/4"},
            IntegralSample{"integral(z,infinity(1),0,z^2/(z^4+16))", "-pi*sqrt(2)/8"},
            IntegralSample{"integral(z,infinity(-1),infinity(1),1/(z^4+2*z^2+1))", "pi/2"},
            IntegralSample{"integral(z,0,infinity(1),1/((z+1)*(z+2)))", "ln(2)"},
            IntegralSample{"integral(z,0,infinity(1),1/((4+z^2)*(1+(z/2)^(-3))))", "pi/8"},
            IntegralSample{"integral(z,0,infinity(1),1/((9+z^2)*(1+(z/3)^0)))", "pi/12"},
            IntegralSample{"integral(z,0,1,ln(z))", "-1"},
            IntegralSample{"integral(z,1,2,1/sqrt(z-1))", "2"}}) {
            const auto answer = integral_sample(sample.request, context);
            CHECK(answer.kind() == ResultKind::Value && answer.conditions().empty());
            const bool matches = constant_equal(answer.expression(), expression(sample.expected, context), context);
            if (!matches) std::fprintf(stderr, "%s: actual=%s expected=%s\n", sample.request,
                take(display(answer.expression(), context)).c_str(), sample.expected);
            CHECK(matches);
        }
        const auto a = take(symbol("a", context)), s = take(symbol("s", context));
        const auto parameters = take(Assumptions::create({{a, Property::Real}, {s, Property::Positive}}, context));
        Context parameter_context({}, {}, parameters);
        const auto reciprocal_parameter = take(calculus::integrate(take(parse(
            "integral(z,0,infinity(1),1/((s^2+z^2)*(1+(z/s)^a)))", parameter_context)), parameter_context));
        CHECK(reciprocal_parameter.kind() == ResultKind::Value && reciprocal_parameter.conditions().empty());
        CHECK(equal(reciprocal_parameter.expression(), expression("pi/(4*s)", parameter_context), parameter_context));
        const auto positive_radius = take(Assumptions::create({{a, Property::Positive}}, context));
        Context radius_context({}, {}, positive_radius);
        const auto radius_integral = take(calculus::integrate(take(parse(
            "integral(z,0,a,1/(z+sqrt(a^2-z^2)))", radius_context)), radius_context));
        CHECK(radius_integral.kind() == ResultKind::Value && radius_integral.conditions().empty());
        CHECK(equal(radius_integral.expression(), expression("pi/4", radius_context), radius_context));
        const auto interior_pole = calculus::integrate(take(parse("integral(z,0,2,1/(z-1))", context)), context);
        CHECK(!interior_pole && interior_pole.error().code == ErrorCode::Domain);
        for (const auto *source : {
            "integral(z,pi/2,3*pi/2,1/sin(z))",
            "integral(z,3*pi/2,pi/2,1/sin(z))",
            "integral(z,0,1,1/(z-sqrt(1-z^2)))",
            "integral(z,1,0,1/(z-sqrt(1-z^2)))",
            "integral(z,0,pi,1/(1+2*cos(z)))"}) {
            try {
                const auto pole = calculus::integrate(expression(source, context), context);
                CHECK(!pole && pole.error().code == ErrorCode::Domain);
            } catch (const Failure &failure) {
                CHECK(failure.code == ErrorCode::Domain);
            }
        }

        const auto budget_input = call(binomial, zero, one);
        Budget terms_budget;
        terms_budget.max_expansion_terms = 2;
        Context small_terms(terms_budget);
        auto limited = calculus::integrate(budget_input, small_terms);
        CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
        CHECK(take(semantics::query(x, Property::Real, small_terms)).verdict() == Verdict::Undetermined);
        Budget node_budget;
        node_budget.max_output_nodes = 2;
        Context small_nodes(node_budget);
        limited = calculus::integrate(budget_input, small_nodes);
        CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
        Budget step_budget;
        step_budget.max_steps = 0;
        Context small_steps(step_budget);
        limited = calculus::integrate(budget_input, small_steps);
        CHECK(!limited && limited.error().code == ErrorCode::ResourceLimit);
        Context cancelled;
        cancelled.cancel();
        auto stopped = calculus::integrate(budget_input, cancelled);
        CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
        auto moved = call(x, zero, one);
        auto retained = std::move(moved);
        auto invalid = calculus::integrate(moved, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
        invalid = calculus::integrate(one, context);
        CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
        CHECK(numeric_value(calculus::integrate(retained, context), half, context));
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
