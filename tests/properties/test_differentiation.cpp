#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#include "support/check_status.hpp"
#include "support/context.hpp"
#include "support/outcome.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::ResultKind;
using semantics::Verdict;
using test::take;

static bool numeric(const Outcome<semantics::Result> &result, const Expression &expected, Context &context) {
    return result && result.value().kind() == ResultKind::Value &&
        take(numeric_equal(result.value().expression(), expected, context));
}

int properties_test_differentiation(int, char **) {
    try {
        Context context;
        const auto zero = take(integer(0, context)), one = take(integer(1, context));
        const auto two = take(integer(2, context)), four = take(integer(4, context));
        const auto minus_one = take(integer(-1, context));
        const auto x = take(symbol("x", context)), y = take(symbol("y", context));
        const auto square = take(power(x, two, context));
        const auto abs_x = take(apply(Function::Abs, x, context));
        const auto ln_x = take(apply(Function::Ln, x, context));
        const auto at = [&](Expression body, Expression point, BindingDomain domain = BindingDomain::Complex) {
            return take(derivative(std::move(body), {x, std::move(point), domain}, context));
        };
        CHECK(numeric(calculus::differentiate(at(square, two), context), four, context));
        CHECK(numeric(calculus::differentiate(at(x, zero), context), one, context));
        CHECK(numeric(calculus::differentiate(at(square, zero), context), zero, context));
        CHECK(numeric(calculus::differentiate(at(take(apply(Function::Sin, x, context)), zero), context), one, context));
        CHECK(numeric(calculus::differentiate(at(take(apply(Function::Exp, x, context)), zero), context), one, context));
        auto unsupported = calculus::differentiate(abs_x, x, context);
        CHECK(!unsupported && unsupported.error().code == ErrorCode::Domain);
        CHECK(numeric(calculus::differentiate(at(take(apply(Function::Abs, square, context)), zero), context), zero, context));
        const auto real_abs = at(abs_x, x, BindingDomain::Real);
        unsupported = calculus::differentiate(real_abs, context);
        CHECK(unsupported && unsupported.value().kind() == ResultKind::Unevaluated);
        CHECK(same_structure(unsupported.value().expression(), real_abs));
        CHECK(numeric(calculus::differentiate(at(abs_x, minus_one, BindingDomain::Real), context), minus_one, context));
        auto corner = calculus::differentiate(at(abs_x, zero, BindingDomain::Real), context);
        CHECK(!corner && corner.error().code == ErrorCode::Domain);
        CHECK(numeric(calculus::evaluate_real(at(abs_x, two, BindingDomain::Real), context),
            one, context));
        const auto sign_x = take(apply(Function::Sign, x, context));
        for (const auto &point : {minus_one, one})
            CHECK(numeric(calculus::evaluate_real(at(sign_x, point, BindingDomain::Real), context),
                zero, context));
        const auto sign_jump = calculus::evaluate_real(at(sign_x, zero, BindingDomain::Real), context);
        CHECK(!sign_jump && sign_jump.error().code == ErrorCode::Domain);
        const auto sign_result = take(calculus::evaluate_real(at(sign_x, x, BindingDomain::Real), context));
        CHECK(sign_result.kind() == ResultKind::Conditional);
        CHECK(take(numeric_equal(sign_result.expression(), zero, context)));
        bool excludes_sign_jump = false;
        for (const auto &condition : sign_result.conditions())
            if (condition.property == Property::Nonzero && same_structure(condition.subject, x))
                excludes_sign_jump = true;
        CHECK(excludes_sign_jump);
        for (const auto &body : {
                take(apply(Function::Sign, take(add(one, abs_x, context)), context)),
                take(apply(Function::Sign, take(subtract(x, x, context)), context))})
            CHECK(numeric(calculus::evaluate_real(at(body, zero, BindingDomain::Real), context),
                zero, context));
        const auto squared_sign = take(apply(Function::Sign, square, context));
        const auto squared_jump = calculus::evaluate_real(at(squared_sign, zero, BindingDomain::Real), context);
        CHECK(!squared_jump && squared_jump.error().code == ErrorCode::Domain);
        const auto sine = take(apply(Function::Sin, x, context));
        const auto cosine = take(apply(Function::Cos, x, context));
        const auto folded = take(apply(Function::Asin, sine, context));
        const auto folded_result = take(calculus::evaluate_real(
            at(folded, x, BindingDomain::Real), context));
        CHECK(folded_result.kind() == ResultKind::Conditional);
        const auto folded_expected = take(divide(cosine, take(apply(Function::Abs, cosine, context)), context));
        CHECK(same_structure(folded_result.expression(), folded_expected));
        bool excludes_corner = false;
        for (const auto &condition : folded_result.conditions())
            if (condition.property == Property::Nonzero && same_structure(condition.subject, cosine))
                excludes_corner = true;
        CHECK(excludes_corner);
        const auto half_pi = take(divide(take(apply(Function::Acos, minus_one, context)), two, context));
        const auto folded_corner = calculus::evaluate_real(
            at(folded, half_pi, BindingDomain::Real), context);
        CHECK(!folded_corner && folded_corner.error().code == ErrorCode::Domain);
        const auto mobius_denominator = take(subtract(one, x, context));
        const auto mobius = take(divide(take(add(one, x, context)), mobius_denominator, context));
        const auto angle = take(apply(Function::Atan, mobius, context));
        const auto angle_result = take(calculus::evaluate_real(
            at(angle, x, BindingDomain::Real), context));
        CHECK(angle_result.kind() == ResultKind::Conditional);
        const auto angle_expected = take(divide(one, take(add(one, square, context)), context));
        CHECK(take(semantics::equivalent(angle_result.expression(), angle_expected, context)).verdict() ==
            Verdict::Proven);
        bool excludes_hole = false;
        for (const auto &condition : angle_result.conditions())
            if (condition.property == Property::Nonzero &&
                same_structure(condition.subject, mobius_denominator)) excludes_hole = true;
        CHECK(excludes_hole);
        const auto angle_hole = calculus::evaluate_real(
            at(angle, one, BindingDomain::Real), context);
        CHECK(!angle_hole && angle_hole.error().code == ErrorCode::Domain);
        const auto real_log_negative = calculus::evaluate_real(
            at(ln_x, minus_one, BindingDomain::Real), context);
        CHECK(!real_log_negative && real_log_negative.error().code == ErrorCode::Domain);
        const auto real_log = take(calculus::evaluate_real(
            at(ln_x, x, BindingDomain::Real), context));
        CHECK(real_log.kind() == ResultKind::Conditional);
        bool positive_log = false;
        for (const auto &condition : real_log.conditions())
            if (condition.property == Property::Positive && same_structure(condition.subject, x))
                positive_log = true;
        CHECK(positive_log);
        const auto sqrt_x = take(apply(Function::Sqrt, x, context));
        const auto real_sqrt = take(calculus::evaluate_real(
            at(sqrt_x, x, BindingDomain::Real), context));
        CHECK(real_sqrt.kind() == ResultKind::Conditional);
        bool positive_root = false;
        for (const auto &condition : real_sqrt.conditions())
            if (condition.property == Property::Positive && same_structure(condition.subject, x))
                positive_root = true;
        CHECK(positive_root);
        const auto cubic_magnitude = take(parse("(x^2)^(3/2)", context));
        CHECK(numeric(calculus::evaluate_real(
            at(cubic_magnitude, zero, BindingDomain::Real), context), zero, context));
        for (const auto &point : {minus_one, one})
            CHECK(numeric(calculus::evaluate_real(
                at(cubic_magnitude, point, BindingDomain::Real), context),
                take(multiply(take(integer(3, context)), point, context)), context));
        for (const char *text : {"(x^2)^(1/2)", "x^(3/2)", "(x^2/x)^(3/2)",
                "(x^2)^(-1/2)", "(x^2)^0"}) {
            const auto boundary = calculus::evaluate_real(
                at(take(parse(text, context)), zero, BindingDomain::Real), context);
            CHECK(!boundary && boundary.error().code == ErrorCode::Domain);
        }
        const auto square_root_corner = at(
            take(apply(Function::Sqrt, square, context)), zero, BindingDomain::Real);
        const auto square_root_result = calculus::evaluate_real(square_root_corner, context);
        CHECK(!square_root_result && square_root_result.error().code == ErrorCode::Domain);
        CHECK(numeric(calculus::evaluate_real(at(take(parse("sqrt(x^4)", context)),
            zero, BindingDomain::Real), context), zero, context));
        for (const auto function : {Function::EllipticE, Function::EllipticK}) {
            const auto elliptic = take(apply(function, take(multiply(two, x, context)), context));
            const auto slope = take(calculus::differentiate(at(elliptic, zero, BindingDomain::Real), context));
            const auto expected = take(parse(function == Function::EllipticK ? "acos(-1)/4" : "-acos(-1)/4", context));
            CHECK(take(semantics::equivalent(slope.expression(), expected, context)).verdict() == Verdict::Proven);
            const auto half = take(divide(one, two, context));
            const auto e = take(apply(Function::EllipticE, half, context));
            const auto k = take(apply(Function::EllipticK, half, context));
            const auto numerator = function == Function::EllipticK ? take(multiply(two, e, context)) : e;
            const auto ordinary = take(calculus::differentiate(
                at(take(apply(function, x, context)), half, BindingDomain::Real), context));
            CHECK(ordinary.kind() == ResultKind::Value);
            CHECK(take(semantics::equivalent(ordinary.expression(), take(subtract(numerator, k, context)),
                context)).verdict() == Verdict::Proven);
        }
        const auto log_quotient = take(apply(Function::Ln, take(divide(x, x, context)), context));
        const auto first_hole = at(log_quotient, x, BindingDomain::Real);
        const auto second_hole = at(first_hole, x, BindingDomain::Real);
        const auto second_result = take(calculus::evaluate_real(second_hole, context));
        CHECK(second_result.kind() == ResultKind::Conditional);
        CHECK(take(numeric_equal(second_result.expression(), zero, context)));
        bool second_excludes_hole = false;
        for (const auto &condition : second_result.conditions())
            if (condition.property == Property::Nonzero && same_structure(condition.subject, x))
                second_excludes_hole = true;
        CHECK(second_excludes_hole);
        CHECK(numeric(calculus::evaluate_real(at(first_hole, two, BindingDomain::Real), context),
            zero, context));
        const auto second_at_hole = calculus::evaluate_real(at(first_hole, zero, BindingDomain::Real), context);
        CHECK(!second_at_hole && second_at_hole.error().code == ErrorCode::Domain);
        const auto parameter_abs = take(apply(Function::Abs, take(multiply(y, x, context)), context));
        const auto parameter_abs_result = take(calculus::evaluate_real(
            at(parameter_abs, two, BindingDomain::Real), context));
        CHECK(parameter_abs_result.kind() == ResultKind::Conditional);
        for (const auto &condition : parameter_abs_result.conditions())
            for (const auto &variable : take(free_variables(condition.subject, context)))
                CHECK(!same_structure(variable, x));
        const auto three = take(integer(3, context));
        const auto phase = take(add(take(multiply(three, x, context)), one, context));
        const auto affine_folded = take(apply(Function::Asin,
            take(apply(Function::Sin, phase, context)), context));
        CHECK(numeric(calculus::evaluate_real(
            at(affine_folded, take(divide(minus_one, three, context)), BindingDomain::Real), context),
            three, context));
        const auto shifted_mobius = take(apply(Function::Atan,
            take(divide(take(add(two, x, context)), take(subtract(three, x, context)), context)), context));
        CHECK(numeric(calculus::evaluate_real(
            at(shifted_mobius, zero, BindingDomain::Real), context),
            take(divide(take(integer(5, context)), take(integer(13, context)), context)), context));
        const auto angular_root = take(parse("atan2(sqrt(x),1)", context));
        CHECK(numeric(calculus::evaluate_real(
            at(angular_root, one, BindingDomain::Real), context),
            take(divide(one, take(integer(4, context)), context)), context));
        const auto local_base = take(parse("log(exp(x),exp(sqrt(x)))", context));
        CHECK(numeric(calculus::evaluate_real(
            at(local_base, one, BindingDomain::Real), context), take(divide(one, two, context)), context));
        const auto negative_root = calculus::evaluate_real(
            at(sqrt_x, minus_one, BindingDomain::Real), context);
        CHECK(!negative_root && negative_root.error().code == ErrorCode::Domain);
        const auto local_radical = take(parse("ln(abs(x+sqrt(x^2-4)))", context));
        const auto radical_slope = take(parse("1/sqrt(5)", context));
        for (const auto &point : {take(negate(three, context)), three}) {
            const auto slope = take(calculus::evaluate_real(at(local_radical, point, BindingDomain::Real), context));
            CHECK(slope.kind() != ResultKind::Unevaluated);
            Context proof({}, {}, take(Assumptions::create(slope.conditions(), context)));
            const auto identity = take(semantics::equivalent(slope.expression(), radical_slope, proof));
            CHECK(identity.verdict() == Verdict::Proven && identity.conditions().empty());
        }
        const auto complex_projection = take(parse("abs(ln(-x))", context));
        CHECK(take(calculus::evaluate_real(at(complex_projection, one, BindingDomain::Real), context)).kind() ==
            ResultKind::Unevaluated);
        const auto complex_request = at(square, two);
        const auto invalid_real = calculus::evaluate_real(complex_request, context);
        CHECK(!invalid_real && invalid_real.error().code == ErrorCode::InvalidArgument);
        const auto imaginary = take(complex(zero, one, context));
        const auto imaginary_square = take(multiply(imaginary, square, context));
        const auto nonreal_request = at(imaginary_square, zero, BindingDomain::Real);
        const auto nonreal_result = take(calculus::evaluate_real(nonreal_request, context));
        CHECK(nonreal_result.kind() == ResultKind::Unevaluated);
        CHECK(same_structure(nonreal_result.expression(), nonreal_request));
        const auto rotating_sign = take(apply(Function::Sign,
            take(add(one, take(multiply(imaginary, x, context)), context)), context));
        CHECK(take(calculus::differentiate(at(rotating_sign, zero, BindingDomain::Real), context)).kind() ==
            ResultKind::Unevaluated);
        CHECK(numeric(calculus::differentiate(at(ln_x, minus_one, BindingDomain::Real), context), minus_one, context));
        auto cut = calculus::differentiate(at(ln_x, minus_one), context);
        CHECK(cut && cut.value().kind() == ResultKind::Unevaluated);
        CHECK(numeric(calculus::differentiate(at(ln_x, one), context), one, context));
        auto log_zero = calculus::differentiate(at(ln_x, zero), context);
        CHECK(!log_zero && log_zero.error().code == ErrorCode::Domain);
        const auto positive = take(Assumptions::create({{x, Property::Positive}}, context));
        Context positive_context({}, {}, positive);
        CHECK(numeric(calculus::differentiate(abs_x, x, positive_context), one, positive_context));
        CHECK(numeric(calculus::differentiate(real_abs, positive_context), one, positive_context));
        CHECK(numeric(calculus::differentiate(at(abs_x, minus_one, BindingDomain::Real), positive_context), minus_one, positive_context));
        auto complex_abs = at(abs_x, x);
        CHECK(!same_structure(complex_abs, real_abs));
        const auto encoded = take(encode(real_abs, context));
        CHECK(same_structure(take(decode(encoded, positive_context)), real_abs));
        CHECK(same_structure(take(parse(take(display(real_abs, context)), context)), real_abs));
        CHECK(same_structure(take(decode(take(encode(complex_abs, context)), context)), complex_abs));
        auto preserved = calculus::differentiate(complex_abs, positive_context);
        CHECK(!preserved && preserved.error().code == ErrorCode::Domain);
        const auto formal = at(take(multiply(y, square, context)), x);
        const auto free = take(free_variables(formal, context));
        CHECK(free.size() == 2);
        const auto substituted = take(substitute(at(square, x), take(rule(x, two, context)), context));
        CHECK(numeric(calculus::differentiate(substituted, context), four, context));
        const auto captured = take(substitute(formal, take(rule(y, x, context)), context));
        CHECK(captured.binding_scope()->variable != "x");
        const auto capture_result = take(calculus::differentiate(captured, context));
        CHECK(capture_result.kind() == ResultKind::Value);
        CHECK(take(semantics::equivalent(capture_result.expression(), take(multiply(two, square, context)), context)).verdict() == Verdict::Proven);
        const auto udf = take(symbolic_function("f", 1, context));
        const auto unknown = at(take(apply(udf, {x}, context)), one);
        const auto retained = take(calculus::differentiate(unknown, context));
        CHECK(retained.kind() == ResultKind::Unevaluated && same_structure(retained.expression(), unknown));
        {
            const auto fx = take(apply(udf, {x}, context));
            const auto slope = at(fx, x, BindingDomain::Real);
            const auto request = at(take(apply(Function::Atan, fx, context)), x, BindingDomain::Real);
            const auto expected = take(divide(slope, take(add(one, take(power(fx, two, context)), context)), context));
            for (const auto &answer : {take(calculus::differentiate(request, context)),
                                       take(calculus::evaluate_real(request, context))}) {
                CHECK(answer.kind() == ResultKind::Conditional);
                bool differentiable = false;
                for (const auto &condition : answer.conditions()) {
                    differentiable |= condition.truth && condition.property == Property::Real &&
                        same_structure(condition.subject, slope);
                    CHECK(condition.property != Property::Nonzero || !same_structure(condition.subject, fx));
                }
                CHECK(differentiable);
                Context real({}, {}, take(Assumptions::create(answer.conditions(), context)));
                const auto identity = take(semantics::equivalent(answer.expression(), expected, real));
                CHECK(identity.verdict() == Verdict::Proven && identity.conditions().empty());
            }
            const auto composed = take(apply(udf, {square}, context));
            const auto chain = take(calculus::differentiate(at(composed, two, BindingDomain::Real), context));
            CHECK(chain.kind() == ResultKind::Conditional);
            const auto at_four = at(fx, four, BindingDomain::Real);
            Context real({}, {}, take(Assumptions::create(chain.conditions(), context)));
            CHECK(take(semantics::equivalent(chain.expression(), take(multiply(four, at_four, real)), real)).verdict() ==
                Verdict::Proven);
            CHECK(take(free_variables(chain.expression(), context)).empty());
            const auto pole = take(apply(udf, {take(divide(one, x, context))}, context));
            const auto invalid = calculus::differentiate(at(pole, zero, BindingDomain::Real), context);
            CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
            const auto leaves_axis = take(apply(udf, {imaginary_square}, context));
            const auto along_complex = take(calculus::differentiate(at(leaves_axis, zero, BindingDomain::Real), context));
            CHECK(along_complex.kind() == ResultKind::Unevaluated);
        }
        const auto rounded = at(take(add(x, take(approximate(one, 15, context)), context)), one);
        CHECK(take(calculus::differentiate(rounded, context)).kind() == ResultKind::Unevaluated);
        const auto quotient = take(divide(x, x, context));
        CHECK(take(calculus::differentiate(at(quotient, x), context)).kind() == ResultKind::Unevaluated);
        CHECK(numeric(calculus::differentiate(at(quotient, one), context), zero, context));
        const auto hole = calculus::differentiate(at(quotient, zero), positive_context);
        CHECK(!hole && hole.error().code == ErrorCode::Domain);
        {
            const auto t = take(symbol("t", context));
            const auto reciprocal = take(divide(one, t, context));
            const auto family = take(primitive(reciprocal, {t, x, BindingDomain::Real}, context));
            const auto pair = take(vector({family, family}, context));
            const auto slopes = take(calculus::differentiate(at(pair, two, BindingDomain::Real), context));
            CHECK(slopes.kind() == ResultKind::Value && slopes.conditions().empty());
            const auto half = take(divide(one, two, context));
            for (std::size_t i = 0; i < 2; ++i)
                CHECK(take(numeric_equal(take(slopes.expression().child(i)), half, context)));
            const auto at_pole = at(pair, zero, BindingDomain::Real);
            const auto unresolved = take(calculus::differentiate(at_pole, context));
            CHECK(unresolved.kind() == ResultKind::Unevaluated);
            CHECK(same_structure(unresolved.expression(), at_pole));
        }
        const auto aggregate = at(take(matrix(1, 2, {square, x}, context)), two);
        const auto matrix_result = take(calculus::differentiate(aggregate, context));
        CHECK(matrix_result.kind() == ResultKind::Value);
        CHECK((matrix_result.expression().shape() == Shape{ShapeKind::Matrix, 1, 2}));
        CHECK(take(numeric_equal(take(matrix_result.expression().child(0)), four, context)));
        const auto approximate_matrix = take(approximate(aggregate, 15, context));
        CHECK(approximate_matrix.kind() == ExpressionKind::Matrix);
        CHECK(take(approximate_matrix.child(0)).precision() == 15);
        CHECK(take(numeric_equal(take(approximate_matrix.child(1)), one, context)));
        const auto expansion = take(algebra::expand(at(take(power(take(add(x, one, context)), two, context)), x), context));
        CHECK(expansion.expression().binding_scope()->domain == BindingDomain::Complex);
        CHECK(take(semantics::equivalent(take(calculus::differentiate(expansion.expression(), context)).expression(),
            take(multiply(two, take(add(x, one, context)), context)), context)).verdict() == Verdict::Proven);
        Context limited(test::step_budget(1));
        auto exhausted = calculus::differentiate(at(square, two), limited);
        CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
        Context cancelled;
        cancelled.cancel();
        auto stopped = calculus::differentiate(at(square, two), cancelled);
        CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
        bool wrong_thread = false;
        std::thread worker([&] {
            auto result = calculus::differentiate(formal, context);
            wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
        });
        worker.join();
        CHECK(wrong_thread);
        {
            Context angular;
            const auto coordinate = take(parse("x", angular));
            Context real({}, {}, take(Assumptions::create({{coordinate, Property::Real}}, angular)));
            struct Sample { const char *source; const char *derivative; };
            for (const auto &sample : {
                Sample{"atan2(x,1-x^2)", "(1+x^2)/(x^4-x^2+1)"},
                Sample{"atan2(2*x,3-x^2)", "(6+2*x^2)/(x^4-2*x^2+9)"}}) {
                const auto source = take(parse(sample.source, real));
                const auto expected = take(parse(sample.derivative, real));
                const auto request = take(derivative(source, {coordinate, coordinate, BindingDomain::Real}, real));
                const auto answer = take(calculus::evaluate_real(request, real));
                CHECK(answer.kind() != ResultKind::Unevaluated);
                for (const char *point : {"0", "-2", "2"}) {
                    Context numeric;
                    const auto value = take(parse(point, numeric));
                    const auto replacement = take(rule(coordinate, value, numeric));
                    for (const auto &condition : answer.conditions())
                        CHECK(take(semantics::query(take(semantics::substitute(condition, replacement, numeric)),
                            numeric)).verdict() == Verdict::Proven);
                    const auto slope = take(semantics::simplify(
                        take(substitute(answer.expression(), replacement, numeric)), numeric));
                    const auto expected_slope = take(semantics::simplify(
                        take(substitute(expected, replacement, numeric)), numeric));
                    CHECK(take(numeric_equal(slope.expression(), expected_slope.expression(), numeric)));
                }
            }
        }
        {
            Context source;
            const auto coordinate = take(symbol("x", source)), parameter = take(symbol("k", source));
            Context real({}, {}, take(Assumptions::create(
                {{coordinate, Property::Real}, {parameter, Property::Real}}, source)));
            const auto body = take(parse("piecewise(x^2,relation(\"gt\",k,0),1/x)", real));
            const auto answer = take(calculus::evaluate_real(take(derivative(
                body, {coordinate, coordinate, BindingDomain::Real}, real)), real));
            CHECK(answer.kind() != ResultKind::Unevaluated);
            const auto permits = [&](const std::vector<Rule> &values, Context &numeric) {
                for (const auto &condition : answer.conditions()) {
                    const auto specialized = semantics::substitute(condition, values, numeric);
                    if (!specialized) return false;
                    const auto proof = semantics::query(specialized.value(), numeric);
                    if (!proof || proof.value().verdict() != Verdict::Proven) return false;
                }
                return true;
            };
            struct Sample { int parameter, point; const char *slope; };
            for (const auto &sample : {Sample{1, 0, "0"}, Sample{-1, 2, "-1/4"}}) {
                Context numeric;
                const std::vector<Rule> values{
                    take(rule(parameter, take(integer(sample.parameter, numeric)), numeric)),
                    take(rule(coordinate, take(integer(sample.point, numeric)), numeric))};
                CHECK(permits(values, numeric));
                const auto slope = take(semantics::simplify(take(substitute(answer.expression(), values, numeric)), numeric));
                CHECK(take(numeric_equal(slope.expression(), take(parse(sample.slope, numeric)), numeric)));
            }
            Context numeric;
            CHECK(!permits({take(rule(parameter, take(integer(-1, numeric)), numeric)),
                take(rule(coordinate, take(integer(0, numeric)), numeric))}, numeric));
        }
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
