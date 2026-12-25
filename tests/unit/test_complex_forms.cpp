#include <lmcas/complex_analysis.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>
#include <limits>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using namespace lmcas::analysis;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::take;

static Expression normal(Expression value, Context &context) {
    return take(semantics::simplify(value, context)).expression();
}
static bool equal(Expression a, Expression b, Context &context) {
    return take(semantics::equivalent(normal(a, context), normal(b, context), context)).verdict() == Verdict::Proven;
}
static double numerical(Expression value, Context &context) {
    auto rounded_result = round_result(value, 15, context);
    if (!rounded_result) {
        Context diagnostic;
        std::fprintf(stderr, "rounding witness: %s\n", take(display(value, diagnostic)).c_str());
    }
    const auto rounded = take(std::move(rounded_result));
    const auto result = export_binary64(rounded, context);
    if (!result) std::fprintf(stderr, "numeric witness: %s\n", take(display(rounded, context)).c_str());
    return take(result);
}
static Expression at(Expression value, Expression variable, Expression point, Context &context) {
    return normal(take(substitute(value, take(rule(variable, point, context)), context)), context);
}

static int arithmetic_and_projections() {
    Context context;
    const auto a = expr("complex(1,2)", context), b = expr("complex(3,4)", context);
    CHECK(equal(take(complex_add(a, b, context)).expression(), expr("complex(4,6)", context), context));
    CHECK(equal(take(complex_subtract(a, b, context)).expression(), expr("complex(-2,-2)", context), context));
    CHECK(equal(take(complex_multiply(a, b, context)).expression(), expr("complex(-5,10)", context), context));
    CHECK(equal(take(complex_divide(a, b, context)).expression(), expr("complex(11/25,2/25)", context), context));
    CHECK(equal(take(conjugate(b, context)).expression(), expr("complex(3,-4)", context), context));
    CHECK(equal(take(modulus(b, context)).expression(), expr("5", context), context));
    CHECK(equal(take(argument(expr("1", context), context)).expression(), expr("0", context), context));
    CHECK(equal(take(argument(expr("complex(0,1)", context), context)).expression(), expr("acos(-1)/2", context), context));
    const auto product = take(multiply(expr("complex(2,1)", context), expr("complex(1,1)", context), context));
    CHECK(equal(take(real_part(product, context)).expression(), expr("1", context), context));
    CHECK(equal(take(imag_part(product, context)).expression(), expr("3", context), context));
    for (const auto *name : {"z", "i", "I"}) {
        const auto z = take(symbol(name, context));
        CHECK(take(real_part(z, context)).expression().function() == Function::RealPart);
        CHECK(take(imag_part(z, context)).expression().function() == Function::ImagPart);
        CHECK(take(conjugate(z, context)).expression().function() == Function::Conjugate);
    }
    const auto quotient = expr("complex(4,-3)/complex(1,2)", context);
    CHECK(take(numeric_equal(take(apply(Function::RealPart, quotient, context)), expr("-2/5", context), context)));
    CHECK(take(numeric_equal(take(apply(Function::ImagPart, quotient, context)), expr("-11/5", context), context)));
    const auto modulus_call = take(apply(Function::Abs, quotient, context));
    CHECK(modulus_call.function() == Function::Abs);
    CHECK(same_structure(normal(modulus_call, context), expr("sqrt(5)", context)));
    CHECK(take(numeric_equal(take(apply(Function::Sqrt, expr("complex(-5,-12)", context), context)),
        expr("complex(2,-3)", context), context)));
    const auto root_call = take(apply(Function::Sqrt, expr("complex(1,-1)", context), context));
    CHECK(root_call.function() == Function::Sqrt);
    const auto irrational = normal(root_call, context);
    CHECK(irrational.kind() == ExpressionKind::Complex);
    CHECK(equal(take(irrational.child(0)), expr("sqrt((sqrt(2)+1)/2)", context), context));
    CHECK(equal(take(irrational.child(1)), expr("-sqrt((sqrt(2)-1)/2)", context), context));
    const auto cut = expr("ln(-9)", context);
    CHECK(equal(take(real_part(cut, context)).expression(), expr("ln(9)", context), context));
    CHECK(equal(take(imag_part(cut, context)).expression(), expr("acos(-1)", context), context));
    const auto twice = expr("2*ln(complex(0,-3))", context);
    CHECK(equal(take(real_part(twice, context)).expression(), expr("2*ln(3)", context), context));
    CHECK(equal(take(imag_part(twice, context)).expression(), expr("-acos(-1)", context), context));
    const auto nested = normal(expr("sqrt(5-2*sqrt(6))", context), context);
    CHECK(nested.function() != Function::Sqrt);
    CHECK(equal(nested, expr("sqrt(3)-sqrt(2)", context), context));
    CHECK(normal(expr("sqrt(2+sqrt(2))", context), context).function() == Function::Sqrt);
    const auto square_root = expr("sqrt(-4)", context);
    CHECK(equal(take(real_part(square_root, context)).expression(), expr("0", context), context));
    CHECK(equal(take(imag_part(square_root, context)).expression(), expr("2", context), context));
    CHECK(equal(take(polar_form(expr("2", context), expr("acos(-1)/2", context), context)).expression(),
        expr("complex(0,2)", context), context));
    return 0;
}

static int symbolic_domains() {
    Context setup;
    const auto x = expr("x", setup), y = expr("y", setup), z = expr("z", setup);
    const auto assumptions = take(Assumptions::create({{x, Property::Real}, {y, Property::Real}}, setup));
    Context context({}, {}, assumptions);
    const auto reciprocal = take(calculus::evaluate_real(expr("1/(sqrt(x+3)-sqrt(x-2))", context), context));
    CHECK(reciprocal.conditions().size() == 1 && reciprocal.conditions()[0].property == Property::Nonnegative);
    CHECK(equal(reciprocal.conditions()[0].subject, expr("x-2", context), context));
    CHECK(equal(reciprocal.expression(), expr("(sqrt(x+3)+sqrt(x-2))/5", context), context));
    const auto cancelled = take(calculus::evaluate_real(expr("(sqrt(x+9)-3)/x", context), context));
    CHECK(equal(cancelled.expression(), expr("1/(sqrt(x+9)+3)", context), context));
    CHECK(cancelled.conditions().size() == 2);
    const auto hole = take(rule(x, expr("0", context), context));
    const auto invalid = semantics::specialize_conditions(cancelled.conditions(), hole, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    const auto pieces = take(calculus::evaluate_real(expr("sqrt(4*x^2-4*x+1)+sqrt(x^2+2*x+1)", context), context));
    CHECK(pieces.conditions().empty() && pieces.expression().kind() == ExpressionKind::Piecewise);
    for (const auto &point : {"-2", "-1", "0", "1/2", "2"}) {
        const auto t = expr(point, context);
        CHECK(equal(at(pieces.expression(), x, t, context), at(expr("abs(2*x-1)+abs(x+1)", context), x, t, context), context));
    }
    CHECK(equal(take(real_part(x, context)).expression(), x, context));
    CHECK(equal(take(imag_part(x, context)).expression(), expr("0", context), context));
    CHECK(equal(take(conjugate(x, context)).expression(), x, context));
    CHECK(take(imag_part(x, setup)).expression().function() == Function::ImagPart);
    const auto square = take(multiply(take(complex(x, y, context)), take(complex(x, y, context)), context));
    CHECK(equal(take(real_part(square, context)).expression(), expr("x*x-y*y", context), context));
    CHECK(equal(take(imag_part(square, context)).expression(), expr("2*x*y", context), context));
    auto quotient = take(complex_divide(expr("1", context), z, context));
    CHECK(quotient.kind() == semantics::ResultKind::Conditional);
    bool nonzero = false;
    for (const auto &condition : quotient.conditions())
        nonzero = nonzero || (condition.property == Property::Nonzero && same_structure(condition.subject, z));
    CHECK(nonzero);
    CHECK(take(polar_form(x, y, context)).conditions().empty());
    const auto unknown_angle = take(polar_form(x, y, setup));
    CHECK(unknown_angle.kind() == semantics::ResultKind::Conditional);
    bool real = false;
    for (const auto &condition : unknown_angle.conditions())
        real = real || (condition.property == Property::Real && same_structure(condition.subject, x));
    CHECK(real);
    CHECK(equal(take(polar_form(expr("-2", context), expr("0", context), context)).expression(),
        expr("-2", context), context));
    const auto path = expr("complex(x,x*x)", context);
    const auto point = expr("1", context);
    for (const auto &test : {std::pair<Function, const char *>{Function::RealPart, "1"},
        {Function::ImagPart, "2"}, {Function::Conjugate, "complex(1,-2)"}, {Function::Arg, "1/2"}}) {
        const auto call = take(derivative(take(apply(test.first, path, context)),
            {x, point, BindingDomain::Real}, context));
        const auto differentiated = take(calculus::differentiate(call, context));
        CHECK(differentiated.kind() == semantics::ResultKind::Value);
        CHECK(equal(differentiated.expression(), expr(test.second, context), context));
    }
    return 0;
}

static int roots() {
    Context context;
    const auto zero = expr("0", context), one = expr("1", context);
    for (const auto *source : {"4", "-4", "2", "complex(3,4)"}) {
        const auto input = expr(source, context);
        const auto roots = take(nth_roots(input, 2, context));
        CHECK(roots.values.size() == 2 && roots.conditions.empty());
        for (const auto &root : roots.values) {
            const auto squared = take(complex_multiply(root, root, context)).expression();
            CHECK(equal(squared, input, context));
        }
        CHECK(equal(take(add(roots.values[0], roots.values[1], context)), zero, context));
    }
    for (std::size_t n = 1; n <= 9; ++n) {
        const auto roots = take(nth_roots(one, n, context));
        CHECK(roots.values.size() == n && roots.conditions.empty());
        // Roots of unity independently have modulus one and angles 2*pi*k/n.
        for (std::size_t k = 0; k < n; ++k) {
            CHECK(roots.values[k].precision() == 0);
            const auto real = numerical(take(real_part(roots.values[k], context)).expression(), context);
            const auto imag = numerical(take(imag_part(roots.values[k], context)).expression(), context);
            const auto angle = 2 * std::acos(-1.0) * static_cast<double>(k) / static_cast<double>(n);
            CHECK(std::abs(real - std::cos(angle)) < 1e-12);
            CHECK(std::abs(imag - std::sin(angle)) < 1e-12);
            CHECK(std::abs(real * real + imag * imag - 1) < 1e-12);
        }
        const auto repeated = take(nth_roots(zero, n, context));
        CHECK(repeated.values.size() == n);
        for (const auto &root : repeated.values) CHECK(equal(root, zero, context));
    }
    struct Quadratic { const char *a; const char *b; const char *c; const char *plus; const char *minus; };
    for (const auto &q : {Quadratic{"1", "0", "1", "complex(0,1)", "complex(0,-1)"},
        Quadratic{"1", "-3", "2", "2", "1"}, Quadratic{"1", "-2", "1", "1", "1"},
        Quadratic{"-2", "0", "-2", "complex(0,-1)", "complex(0,1)"},
        Quadratic{"1", "-2", "-1", "1+sqrt(2)", "1-sqrt(2)"}}) {
        const auto a = expr(q.a, context), b = expr(q.b, context), c = expr(q.c, context);
        const auto result = take(quadratic_roots(a, b, c, context));
        CHECK(result.values.size() == 2 && result.conditions.empty());
        CHECK(equal(result.values[0], expr(q.plus, context), context));
        CHECK(equal(result.values[1], expr(q.minus, context), context));
        for (const auto &root : result.values) {
            auto residual = take(add(take(multiply(take(add(take(multiply(a, root, context)), b, context)), root, context)), c, context));
            residual = take(algebra::expand(residual, context)).expression();
            CHECK(equal(residual, zero, context));
        }
    }
    const auto p = expr("p", context);
    const auto facts = take(Assumptions::create({{p, Property::Positive}}, context));
    Context positive({}, {}, facts);
    const auto parameter_roots = take(quadratic_roots(one, zero, p, positive));
    CHECK(parameter_roots.values.size() == 2);
    CHECK(equal(take(real_part(parameter_roots.values[0], positive)).expression(), zero, positive));
    for (const auto &root : parameter_roots.values)
        CHECK(equal(take(add(take(multiply(root, root, positive)), p, positive)), zero, positive));
    const auto conditional = take(quadratic_roots(p, one, one, context));
    CHECK(conditional.values.size() == 2 && !conditional.conditions.empty());
    // Unknown discriminant signs do not discard either principal-formula root.
    const auto general = take(quadratic_roots(one, p, one, context));
    CHECK(general.values.size() == 2);
    for (const auto &root : general.values) {
        const auto specialized = at(root, p, expr("3", context), context);
        CHECK(equal(take(add(take(multiply(take(add(specialized, expr("3", context), context)), specialized, context)), one, context)), zero, context));
    }
    const auto symbolic_roots = take(nth_roots(p, 3, context));
    CHECK(symbolic_roots.values.size() == 3);
    for (const auto &root : symbolic_roots.values) {
        const auto specialized = at(root, p, expr("8", context), context);
        const auto residual = take(subtract(take(power(specialized, expr("3", context), context)),
            expr("8", context), context));
        CHECK(std::abs(numerical(take(real_part(residual, context)).expression(), context)) < 1e-12);
        CHECK(std::abs(numerical(take(imag_part(residual, context)).expression(), context)) < 1e-12);
    }
    const auto complex_roots = take(quadratic_roots(one, zero, expr("complex(0,-2)", context), context));
    CHECK(complex_roots.values.size() == 2);
    CHECK(equal(complex_roots.values[0], expr("complex(1,1)", context), context));
    CHECK(equal(complex_roots.values[1], expr("complex(-1,-1)", context), context));
    return 0;
}

static int approximate_quadratics() {
    Context setup;
    const auto one = expr("1", setup), zero = expr("0", setup);
    // Exact inputs take the symbolic path, independently rounded after solving.
    const auto exact = take(quadratic_roots(one, expr("1e20", setup), one, setup));
    CHECK(exact.values.size() == 2 && exact.conditions.empty());
    for (const auto &root : exact.values) CHECK(root.precision() == 0);
    CHECK(numerical(exact.values[0], setup) == -1e-20);
    CHECK(numerical(exact.values[1], setup) == -1e20);
    const auto reference_small = expr("-1.000000000001000000000002000000000005e-6", setup);

    for (const auto mode : {Rounding::HalfEven, Rounding::Ceiling, Rounding::Floor,
            Rounding::Down, Rounding::Up, Rounding::HalfUp, Rounding::HalfDown,
            Rounding::ZeroFiveUp, Rounding::Truncate}) {
        NumericalPolicy policy;
        policy.rounding = mode;
        Context context({}, policy);
        for (const auto *source : {"1e6", "1e8", "1e20", "-1e20"}) {
            const auto linear = take(approximate(expr(source, setup), 15, context));
            const auto result = take(quadratic_roots(one, linear, one, context));
            CHECK(result.values.size() == 2 && result.conditions.empty());
            const auto b = take(export_binary64(linear, setup));
            if (b == 1e6)
                CHECK(take(numeric_equal(result.values[0], take(approximate(reference_small, 15, context)), context)));
            const auto x = take(export_binary64(result.values[0], setup));
            const auto y = take(export_binary64(result.values[1], setup));
            CHECK(x > y && std::abs((x + y + b) / b) < 2e-14 && std::abs(x * y - 1) < 2e-14);
            // The first two terms of the reciprocal-power expansion have relative error < 3e-24.
            const auto small = -(1 + 1 / (b * b)) / b;
            CHECK(std::abs((b < 0 ? y : x) / small - 1) < 2e-14);
            for (const auto r : {x, y}) {
                const auto residual = std::abs(std::fma(r + b, r, 1.0));
                CHECK(residual / (r * r + std::abs(b * r) + 1) < 2e-14);
            }
            for (const auto &root : result.values) CHECK(root.precision() == 15);
        }
    }
    for (const auto precision : {7, 15, 50}) {
        const auto b = take(approximate(expr("1e20", setup), precision, setup));
        const auto result = take(quadratic_roots(one, b, one, setup));
        for (std::size_t i = 0; i < 2; ++i) {
            const auto reference = take(round_result(exact.values[i], precision, setup));
            CHECK(result.values[i].precision() == precision && take(numeric_equal(result.values[i], reference, setup)));
        }
        const auto two = take(approximate(expr("2", setup), precision, setup));
        const auto repeated = take(quadratic_roots(expr("1/3", setup), two, expr("3", setup), setup));
        for (const auto &root : repeated.values) CHECK(take(numeric_equal(root, expr("-3", setup), setup)));
        const auto zeros = take(quadratic_roots(two, zero, zero, setup));
        for (const auto &root : zeros.values) CHECK(root.precision() == precision && take(numeric_equal(root, zero, setup)));
        for (const auto sign : {1, -1}) {
            const auto simple = take(quadratic_roots(one, sign > 0 ? two : take(negate(two, setup)), zero, setup));
            CHECK(take(numeric_equal(simple.values[sign < 0], zero, setup)));
            CHECK(take(export_binary64(simple.values[sign > 0], setup)) == -2 * sign);
        }
    }

    // b^2 - 4ac is +/- 4e-24, much smaller than a 15-digit ulp of b^2.
    const auto linear = take(approximate(expr("-2", setup), 15, setup));
    const auto close = take(quadratic_roots(one, linear, expr("1-1e-24", setup), setup));
    CHECK(take(numeric_equal(close.values[0], expr("1.000000000001", setup), setup)));
    CHECK(take(numeric_equal(close.values[1], expr("0.999999999999", setup), setup)));
    const auto pair = take(quadratic_roots(one, linear, expr("1+1e-24", setup), setup));
    for (std::size_t i = 0; i < 2; ++i) {
        CHECK(take(numeric_equal(take(real_part(pair.values[i], setup)).expression(), one, setup)));
        const auto imag = take(imag_part(pair.values[i], setup)).expression();
        CHECK(take(numeric_equal(imag, expr(i ? "-1e-12" : "1e-12", setup), setup)));
    }

    NumericalPolicy narrow;
    narrow.emin = -25;
    narrow.emax = 25;
    Context scaled({}, narrow);
    for (const auto *source : {"1e20", "1e-20"}) {
        const auto factor = take(approximate(expr(source, setup), 15, scaled));
        const auto b = take(multiply(factor, expr("3", setup), scaled));
        const auto c = take(multiply(factor, expr("-2", setup), scaled));
        const auto result = take(quadratic_roots(take(negate(factor, scaled)), b, c, scaled));
        CHECK(take(numeric_equal(result.values[0], one, scaled)));
        CHECK(take(numeric_equal(result.values[1], expr("2", setup), scaled)));
    }
    const auto symmetric = take(quadratic_roots(one, zero, linear, setup));
    CHECK(std::abs(numerical(symmetric.values[0], setup) - std::sqrt(2.0)) < 1e-14);
    CHECK(std::abs(numerical(symmetric.values[1], setup) + std::sqrt(2.0)) < 1e-14);
    const auto imaginary = take(quadratic_roots(linear, zero, linear, setup));
    CHECK(equal(imaginary.values[0], expr("complex(0,-1)", setup), setup));
    CHECK(equal(imaginary.values[1], expr("complex(0,1)", setup), setup));
    const auto tiny = take(approximate(expr("1e-20", setup), 15, setup));
    const auto huge = take(approximate(expr("1e20", setup), 15, setup));
    Context overflow_context({}, narrow), underflow_context({}, narrow);
    auto overflow = quadratic_roots(tiny, huge, one, overflow_context);
    CHECK(!overflow && overflow.error().code == ErrorCode::NumericalRange && overflow_context.numeric_status() != 0);
    auto underflow = quadratic_roots(one, huge, tiny, underflow_context);
    CHECK(!underflow && underflow.error().code == ErrorCode::NumericalRange && underflow_context.numeric_status() != 0);
    auto degenerate = quadratic_roots(take(approximate(zero, 15, setup)), one, one, setup);
    CHECK(!degenerate && degenerate.error().code == ErrorCode::Domain);
    Context cancelled;
    cancelled.cancel();
    auto stopped = quadratic_roots(one, huge, one, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Budget budget;
    budget.max_integer_bits = 32;
    Context limited(budget);
    auto exhausted = quadratic_roots(one, huge, one, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return 0;
}

static int stored_values_and_branches() {
    Context context;
    const auto lower = take(complex(expr("-9", context), take(exact("-0", context)), context));
    CHECK(take(numeric_equal(take(apply(Function::Sqrt, lower, context)), expr("complex(0,-3)", context), context)));
    CHECK(equal(take(argument(lower, context)).expression(), expr("-acos(-1)", context), context));
    const auto logarithm = take(apply(Function::Ln, lower, context));
    CHECK(equal(take(real_part(logarithm, context)).expression(), expr("ln(9)", context), context));
    CHECK(equal(take(imag_part(logarithm, context)).expression(), expr("-acos(-1)", context), context));
    for (const auto precision : {15, 100}) {
        const auto three = take(approximate(expr("3", context), precision, context));
        const auto four = take(approximate(expr("4", context), precision, context));
        const auto z = take(complex(three, four, context));
        const auto real = take(real_part(z, context)).expression();
        const auto imag = take(imag_part(z, context)).expression();
        CHECK(real.precision() == precision && imag.precision() == precision);
        CHECK(take(numeric_equal(real, three, context)) && take(numeric_equal(imag, four, context)));
        const auto length = take(modulus(z, context)).expression();
        CHECK(length.precision() == precision && take(numeric_equal(length, expr("5", context), context)));
        const auto roots = take(nth_roots(take(approximate(expr("4", context), precision, context)), 2, context));
        CHECK(roots.values.size() == 2);
        CHECK(equal(roots.values[0], expr("2", context), context));
        CHECK(equal(roots.values[1], expr("-2", context), context));
        for (const double side : {0.0, -0.0}) {
            const auto signed_zero = take(approximate(take(import_binary64(side, context)), precision, context));
            const auto cut = take(complex(expr("-1", context), signed_zero, context));
            const auto root = take(apply(Function::Sqrt, cut, context));
            const auto imaginary = take(imag_part(root, context)).expression();
            CHECK(std::abs(numerical(imaginary, context) - (std::signbit(side) ? -1.0 : 1.0)) < 1e-12);
            const auto phase = numerical(take(argument(cut, context)).expression(), context);
            CHECK(std::abs(phase - (std::signbit(side) ? -std::acos(-1.0) : std::acos(-1.0))) < 1e-12);
        }
    }
    for (const auto *source : {"1e200", "1e-200"}) {
        const auto component = take(approximate(expr(source, context), 100, context));
        const auto length = take(modulus(take(complex(component, component, context)), context)).expression();
        const auto ratio = numerical(take(divide(length, component, context)), context);
        CHECK(std::abs(ratio - std::sqrt(2.0)) < 1e-12);
    }
    return 0;
}

static int loci_and_contracts() {
    Context context;
    const auto z = expr("z", context), zero = expr("0", context), one = expr("1", context);
    const auto circle = take(circle_locus(expr("complex(1,2)", context), expr("3", context), z, context));
    for (const auto *source : {"complex(4,2)", "complex(1,5)", "complex(-2,2)", "complex(1,-1)"})
        CHECK(take(relations::truth(at(circle.expression(), z, expr(source, context), context), context)).verdict() == Verdict::Proven);
    CHECK(take(relations::truth(at(circle.expression(), z, expr("complex(1,2)", context), context), context)).verdict() == Verdict::Disproven);
    const auto bisector = take(perpendicular_bisector_locus(one, expr("3", context), z, context));
    for (const auto *source : {"2", "complex(2,7)", "complex(2,-3)"})
        CHECK(take(relations::truth(at(bisector.expression(), z, expr(source, context), context), context)).verdict() == Verdict::Proven);
    CHECK(take(relations::truth(at(bisector.expression(), z, zero, context), context)).verdict() == Verdict::Disproven);
    const auto ratio = take(distance_ratio_locus(zero, expr("3", context), expr("2", context), z, context));
    CHECK(ratio.conditions().empty());
    CHECK(equal(take(ratio.expression().child(1)), expr("2", context), context));
    CHECK(take(relations::truth(at(ratio.expression(), z, expr("complex(4,2)", context), context), context)).verdict() == Verdict::Proven);
    const auto line = take(distance_ratio_locus(one, expr("3", context), one, z, context));
    CHECK(take(relations::truth(at(line.expression(), z, zero, context), context)).verdict() == Verdict::Disproven);
    auto negative_ratio = distance_ratio_locus(zero, one, expr("-1", context), z, context);
    CHECK(!negative_ratio && negative_ratio.error().code == ErrorCode::Domain);
    const auto coincident = take(perpendicular_bisector_locus(one, one, z, context));
    CHECK(take(relations::truth(coincident.expression(), context)).verdict() == Verdict::Proven);
    auto division = complex_divide(one, zero, context);
    CHECK(!division && division.error().code == ErrorCode::Domain);
    auto no_argument = argument(zero, context);
    CHECK(!no_argument && no_argument.error().code == ErrorCode::Domain);
    auto invalid_radius = circle_locus(zero, expr("-1", context), z, context);
    CHECK(!invalid_radius && invalid_radius.error().code == ErrorCode::Domain);
    auto degree = nth_roots(one, 0, context);
    CHECK(!degree && degree.error().code == ErrorCode::InvalidArgument);
    auto degenerate = quadratic_roots(zero, one, one, context);
    CHECK(!degenerate && degenerate.error().code == ErrorCode::Domain);
    auto shape = real_part(take(vector({one}, context)), context);
    CHECK(!shape && shape.error().code == ErrorCode::InvalidArgument);
    auto variable = circle_locus(zero, one, one, context);
    CHECK(!variable && variable.error().code == ErrorCode::InvalidArgument);
    Context cancelled;
    cancelled.cancel();
    auto stopped = conjugate(one, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    auto exhausted = modulus(one, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_output_nodes = 2;
    Context output_limited(budget);
    auto roots = nth_roots(one, 3, output_limited);
    CHECK(!roots && roots.error().code == ErrorCode::ResourceLimit);
    auto enormous = nth_roots(one, std::numeric_limits<std::size_t>::max(), context);
    CHECK(!enormous && enormous.error().code == ErrorCode::ResourceLimit);
    return 0;
}

int unit_test_complex_forms(int, char **) {
    try {
        return arithmetic_and_projections() || symbolic_domains() || roots() ||
            approximate_quadratics() || stored_values_and_branches() || loci_and_contracts();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "complex forms failure: %s\n", failure.message);
        return 1;
    }
}
