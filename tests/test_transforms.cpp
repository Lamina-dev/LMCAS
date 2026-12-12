#include <lmcas/transforms.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cmath>
#include <cstdio>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using analysis::Transform;
using semantics::Property;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Budget budget() {
    Budget value;
    value.max_steps = 200'000'000;
    return value;
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Expression replace(Expression value, Expression variable, Expression at, Context &context) {
    return take(substitute(value, take(rule(variable, at, context)), context));
}
static Expression at(Expression value, Expression variable, const char *point, Context &context) {
    return replace(std::move(value), std::move(variable), expr(point, context), context);
}
static bool equal(Expression left, Expression right, Context &context) {
    const auto a = take(semantics::simplify(left, context));
    const auto b = take(semantics::simplify(right, context));
    if (!a.conditions().empty() || !b.conditions().empty()) return false;
    const auto proof = take(semantics::equivalent(a.expression(), b.expression(), context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
static bool numeric_same(Expression left, Expression right, Context &context) {
    const auto a = take(semantics::simplify(left, context));
    const auto b = take(semantics::simplify(right, context));
    if (!a.conditions().empty() || !b.conditions().empty())
        throw Failure{ErrorCode::InternalInvariant, "numeric witness requires unconditional evaluation"};
    return take(numeric_equal(a.expression(), b.expression(), context));
}
static double real_value(Expression value, Context &context) {
    return take(export_binary64(take(approximate(value, 15, context)), context));
}
static bool near(double left, double right, double tolerance = 1e-11) {
    return std::isfinite(left) && std::abs(left - right) <= tolerance * (1 + std::abs(right));
}
static Verdict property_at(const semantics::Condition &condition, const Expression &variable,
    const char *point, Context &context) {
    // Normalize specialized boundaries so inference receives their exact values.
    const auto specialized = take(semantics::simplify(at(condition.subject, variable, point, context), context));
    if (!specialized.conditions().empty()) return Verdict::Undetermined;
    return take(semantics::query(specialized.expression(), condition.property, context)).verdict();
}
static bool accepted(const std::vector<semantics::Condition> &conditions,
    const Expression &variable, const char *point, Context &context) {
    for (const auto &condition : conditions) {
        const auto verdict = property_at(condition, variable, point, context);
        if (verdict != (condition.truth ? Verdict::Proven : Verdict::Disproven)) {
            std::fprintf(stderr, "ROC condition %s, property %d, at %s: verdict %d\n",
                take(display(condition.subject, context)).c_str(), static_cast<int>(condition.property),
                point, static_cast<int>(verdict));
            return false;
        }
    }
    return true;
}
static bool rejected(const std::vector<semantics::Condition> &conditions,
    const Expression &variable, const char *point, Context &context) {
    for (const auto &condition : conditions) {
        const auto verdict = property_at(condition, variable, point, context);
        if (verdict == (condition.truth ? Verdict::Disproven : Verdict::Proven)) return true;
    }
    return false;
}
static bool has_precision(const Expression &value, std::int64_t precision) {
    if (value.number_properties() && value.precision() == precision) return true;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (has_precision(take(value.child(i)), precision)) return true;
    return false;
}

static int laplace_pairs() {
    Context context(budget());
    const auto t = expr("t", context), s = expr("s", context);
    struct Sample { const char *input; const char *s; const char *value; };
    const Sample samples[] = {
        {"5", "5", "1"}, {"t", "2", "1/4"}, {"t^2", "2", "1/4"},
        {"t^21", "1", "51090942171709440000"},
        {"sin(2*t)", "3", "2/13"}, {"cos(2*t)", "3", "3/13"},
        {"sinh(2*t)", "3", "2/5"}, {"cosh(2*t)", "3", "3/5"},
        {"exp(2*t)", "3", "1"}, {"exp(2*t)*t^2", "3", "2"},
        {"3*(t+exp(2*t))", "3", "10/3"},
        {"exp(-2*t)*sin(3*t)", "1", "1/6"},
        {"exp(t)*exp(2*t)*t", "4", "1"}
    };
    for (const auto &sample : samples) {
        const auto result = take(analysis::laplace(expr(sample.input, context), t, s, context));
        CHECK(result);
        CHECK(equal(at(result->value, s, sample.s, context), expr(sample.value, context), context));
        if (!accepted(result->region, s, sample.s, context)) {
            std::fprintf(stderr, "Laplace ROC input: %s\n", sample.input);
            return 1;
        }
    }
    const auto shifted = take(analysis::laplace(expr("exp(2*t)*(t+1)", context), t, s, context));
    CHECK(shifted && rejected(shifted->region, s, "2", context));
    const auto sum = take(analysis::laplace(expr("exp(2*t)+exp(3*t)", context), t, s, context));
    CHECK(sum && accepted(sum->region, s, "4", context) && rejected(sum->region, s, "5/2", context));
    const auto hyperbolic = take(analysis::laplace(expr("cosh(-2*t)", context), t, s, context));
    CHECK(hyperbolic && rejected(hyperbolic->region, s, "2", context));

    const auto imaginary = take(complex(expr("0", context), expr("2", context), context));
    const auto oscillation = take(apply(Function::Sin, take(multiply(imaginary, t, context)), context));
    const auto complex_trig = take(analysis::laplace(oscillation, t, s, context));
    CHECK(complex_trig && rejected(complex_trig->region, s, "1", context));
    CHECK(equal(at(complex_trig->value, s, "3", context),
        take(complex(expr("0", context), expr("2/5", context), context)), context));
    const auto rate = take(complex(expr("1", context), expr("1", context), context));
    const auto exponential = take(apply(Function::Exp, take(multiply(rate, t, context)), context));
    const auto complex_exp = take(analysis::laplace(exponential, t, s, context));
    CHECK(complex_exp && accepted(complex_exp->region, s, "3", context));
    CHECK(rejected(complex_exp->region, s, "1", context));
    CHECK(equal(at(complex_exp->value, s, "3", context),
        take(complex(expr("2/5", context), expr("1/5", context), context)), context));
    const auto scaled = take(analysis::laplace(take(multiply(rate, t, context)), t, s, context));
    CHECK(scaled && equal(at(scaled->value, s, "2", context),
        take(complex(expr("1/4", context), expr("1/4", context), context)), context));
    return 0;
}

static int inverse_laplace_pairs() {
    Context context(budget());
    const auto t = expr("t", context), s = expr("s", context);
    struct Sample { const char *input; const char *at_one; };
    const Sample samples[] = {
        {"1/s", "1"}, {"1/s^3", "1/2"}, {"1/s^22", "1/51090942171709440000"},
        {"(s-2)^(-3)", "exp(2)/2"}, {"3/(s+2)^2", "3*exp(-2)"},
        {"1/s+2/(s-1)", "1+2*exp(1)"}, {"1/(2*s+4)^2", "exp(-2)/4"}
    };
    for (const auto &sample : samples) {
        const auto original = expr(sample.input, context);
        const auto inverse = take(analysis::inverse_laplace(original, s, t, context));
        CHECK(inverse && !inverse->region.empty());
        CHECK(equal(at(inverse->value, t, "1", context), expr(sample.at_one, context), context));
        const auto roundtrip = take(analysis::laplace(inverse->value, t, s, context));
        CHECK(roundtrip);
        CHECK(equal(at(roundtrip->value, s, "5", context), at(original, s, "5", context), context));
    }
    const auto simple = take(analysis::inverse_laplace(expr("1/(s-2)", context), s, t, context));
    CHECK(simple && equal(at(simple->value, t, "0", context), expr("1", context), context));
    CHECK(rejected(simple->region, s, "2", context));
    CHECK(!take(analysis::inverse_laplace(expr("1/(s*s+1)", context), s, t, context)));
    const auto pole = take(complex(expr("1", context), expr("1", context), context));
    const auto original = take(divide(pole, take(power(take(subtract(s, pole, context)),
        expr("2", context), context)), context));
    const auto complex_inverse = take(analysis::inverse_laplace(original, s, t, context));
    CHECK(complex_inverse && rejected(complex_inverse->conditions, t, "-1", context));
    CHECK(accepted(complex_inverse->region, s, "2", context));
    const auto complex_roundtrip = take(analysis::laplace(complex_inverse->value, t, s, context));
    CHECK(complex_roundtrip && equal(at(complex_roundtrip->value, s, "3", context),
        at(original, s, "3", context), context));
    return 0;
}

// Simpson quadrature is independent of the symbolic Gaussian and decay rules.
static double gaussian_integral(double a, double w) {
    constexpr int count = 4096;
    constexpr double lo = -12, hi = 12;
    const double h = (hi - lo) / count;
    double sum = 0;
    for (int i = 0; i <= count; ++i) {
        const double x = lo + i * h;
        sum += (i == 0 || i == count ? 1 : i % 2 ? 4 : 2) * std::exp(-a*x*x) * std::cos(w*x);
    }
    return sum * h / 3;
}
static int fourier_pairs() {
    Context context(budget());
    const auto t = expr("t", context), w = expr("w", context);
    const auto gaussian = expr("exp(-2*t^2)", context);
    const auto forward = take(analysis::fourier(gaussian, t, w, context));
    CHECK(forward && !forward->region.empty());
    CHECK(near(real_value(at(forward->value, w, "3", context), context), gaussian_integral(2, 3)));
    CHECK(near(real_value(at(forward->value, w, "0", context), context), std::sqrt(std::acos(-1.0)/2)));
    const auto inverse = take(analysis::inverse_fourier(forward->value, w, t, context));
    CHECK(inverse);
    CHECK(near(real_value(at(inverse->value, t, "1/2", context), context), std::exp(-0.5)));
    const auto pure_inverse = take(analysis::inverse_fourier(expr("exp(-w^2)", context), w, t, context));
    CHECK(pure_inverse);
    CHECK(near(real_value(at(pure_inverse->value, t, "2", context), context),
        std::exp(-1.0)/(2*std::sqrt(std::acos(-1.0)))));
    const auto decay = take(analysis::fourier(expr("3*exp(-2*abs(t))", context), t, w, context));
    CHECK(decay && equal(at(decay->value, w, "2", context), expr("3/2", context), context));
    const auto decay_inverse = take(analysis::inverse_fourier(decay->value, w, t, context));
    CHECK(decay_inverse);
    CHECK(near(real_value(at(decay_inverse->value, t, "-1", context), context), 3*std::exp(-2.0)));
    const auto canonical = take(analysis::inverse_fourier(expr("2/(1+w^2)", context), w, t, context));
    CHECK(canonical && near(real_value(at(canonical->value, t, "-2", context), context), std::exp(-2.0)));
    const auto combination = take(analysis::fourier(expr("2*exp(-t^2)-exp(-2*abs(t))", context), t, w, context));
    CHECK(combination && near(real_value(at(combination->value, w, "0", context), context),
        2*std::sqrt(std::acos(-1.0))-1));
    const auto coefficient = take(complex(expr("2", context), expr("3", context), context));
    const auto complex_decay = take(analysis::fourier(
        take(multiply(coefficient, expr("exp(-abs(t))", context), context)), t, w, context));
    CHECK(complex_decay && equal(at(complex_decay->value, w, "1", context), coefficient, context));
    return 0;
}

static int convolution_pairs() {
    Context context(budget());
    const auto t = expr("t", context), w = expr("w", context);
    const auto first = expr("2*exp(-t^2)", context), second = expr("3*exp(-2*t^2)", context);
    const auto result = take(analysis::convolve(first, second, t, context));
    CHECK(result);
    const double scale = 6*std::sqrt(std::acos(-1.0)/3);
    CHECK(near(real_value(at(result->value, t, "0", context), context), scale));
    CHECK(near(real_value(at(result->value, t, "1", context), context), scale*std::exp(-2.0/3)));
    const auto left = take(analysis::fourier(first, t, w, context));
    const auto right = take(analysis::fourier(second, t, w, context));
    const auto transformed = take(analysis::fourier(result->value, t, w, context));
    CHECK(left && right && transformed);
    CHECK(near(real_value(at(transformed->value, w, "2", context), context),
        real_value(at(left->value, w, "2", context), context) * real_value(at(right->value, w, "2", context), context)));
    const auto combination = take(analysis::convolve(expr("exp(-t^2)+exp(-2*t^2)", context),
        expr("exp(-t^2)", context), t, context));
    CHECK(combination && near(real_value(at(combination->value, t, "0", context), context),
        std::sqrt(std::acos(-1.0)/2)+std::sqrt(std::acos(-1.0)/3)));
    const auto growing = take(analysis::convolve(expr("exp(t^2)", context), expr("exp(-2*t^2)", context), t, context));
    CHECK(growing && near(real_value(at(growing->value, t, "1", context), context),
        std::sqrt(std::acos(-1.0))*std::exp(2.0)));
    const auto zero = take(analysis::convolve(expr("0", context), first, t, context));
    CHECK(zero && equal(zero->value, expr("0", context), context));
    const auto coefficient = take(complex(expr("0", context), expr("2", context), context));
    const auto complex_result = take(analysis::convolve(take(multiply(coefficient, first, context)), second, t, context));
    CHECK(complex_result && equal(complex_result->value, take(multiply(coefficient, result->value, context)), context));
    return 0;
}

static int z_pairs() {
    Context context(budget());
    const auto n = expr("n", context), z = expr("z", context);
    struct Sample { const char *input; const char *point; const char *value; };
    const Sample samples[] = {
        {"5", "3", "15/2"}, {"n", "3", "3/4"}, {"n^2", "3", "3/2"},
        {"n^3", "2", "26"}, {"n^3", "-2", "2/27"}, {"2^n", "4", "2"},
        {"(-2)^n", "-4", "2"}, {"n*2^n", "4", "2"}, {"1+n", "3", "9/4"},
        {"3*2^n", "4", "6"}
    };
    for (const auto &sample : samples) {
        const auto result = take(analysis::z_transform(expr(sample.input, context), n, z, context));
        CHECK(result && equal(at(result->value, z, sample.point, context), expr(sample.value, context), context));
        CHECK(accepted(result->region, z, sample.point, context));
        CHECK(rejected(result->region, z, "0", context));
    }
    const auto geometric = take(analysis::z_transform(expr("2^n", context), n, z, context));
    const auto weighted = take(analysis::z_transform(expr("n*2^n", context), n, z, context));
    CHECK(geometric && weighted && rejected(geometric->region, z, "2", context));
    const auto point = expr("4", context);
    const auto derivative = take(calculus::differentiate(
        take(lmcas::derivative(geometric->value, {z, point, BindingDomain::Complex}, context)), context));
    CHECK(derivative.kind() != semantics::ResultKind::Unevaluated && derivative.conditions().empty());
    const auto moment = take(negate(take(multiply(point, derivative.expression(), context)), context));
    CHECK(equal(moment, at(weighted->value, z, "4", context), context));

    const auto angle = expr("7/10", context);
    const auto argument = take(multiply(angle, n, context));
    for (const auto function : {Function::Sin, Function::Cos}) {
        const auto transformed = take(analysis::z_transform(take(apply(function, argument, context)), n, z, context));
        CHECK(transformed);
        double series = 0;
        double weight = 1;
        for (int k = 0; k != 80; ++k, weight *= 0.5)
            series += weight * (function == Function::Sin ? std::sin(0.7*k) : std::cos(0.7*k));
        CHECK(near(real_value(at(transformed->value, z, "2", context), context), series));
        CHECK(rejected(transformed->region, z, "1", context));
    }
    const auto base = take(complex(expr("0", context), expr("2", context), context));
    const auto complex_sequence = take(power(base, n, context));
    const auto complex_result = take(analysis::z_transform(complex_sequence, n, z, context));
    CHECK(complex_result && accepted(complex_result->region, z, "3", context));
    CHECK(rejected(complex_result->region, z, "2", context));
    CHECK(equal(at(complex_result->value, z, "4", context),
        take(complex(expr("4/5", context), expr("2/5", context), context)), context));
    const auto imaginary_frequency = take(complex(expr("0", context), expr("2", context), context));
    const auto imaginary_sine = take(apply(Function::Sin,
        take(multiply(imaginary_frequency, n, context)), context));
    const auto complex_trig = take(analysis::z_transform(imaginary_sine, n, z, context));
    CHECK(complex_trig && rejected(complex_trig->region, z, "exp(2)", context));
    CHECK(accepted(complex_trig->region, z, "exp(3)", context));
    // Certify the exact ROC and check its finite margins independently below.
    bool certified_growth = false;
    for (const auto &condition : complex_trig->region) {
        if (condition.property != Property::Positive || !condition.truth) continue;
        if (!equal(condition.subject, expr("abs(z)-exp(2)", context), context)) continue;
        certified_growth = true;
        CHECK(near(real_value(at(condition.subject, z, "2", context), context), 2-std::exp(2.0)));
        CHECK(near(real_value(at(condition.subject, z, "8", context), context), 8-std::exp(2.0)));
    }
    CHECK(certified_growth);
    // sin(2*i*n) = i*sinh(2*n); its generating series has radius exp(2).
    double imaginary_sum = 0, weight = 1;
    for (int k = 0; k < 100; ++k, weight /= 16)
        imaginary_sum += weight * std::sinh(2.0*k);
    const auto numeric = take(approximate(at(complex_trig->value, z, "16", context), 15, context));
    CHECK(numeric.kind() == ExpressionKind::Complex);
    CHECK(near(real_value(take(numeric.child(0)), context), 0));
    CHECK(near(real_value(take(numeric.child(1)), context), imaginary_sum));
    return 0;
}

static int conditions_and_stored_values() {
    Context setup(budget());
    const auto t = expr("t", setup), w = expr("w", setup), a = expr("a", setup), b = expr("b", setup);
    const auto facts = take(Assumptions::create({{a, Property::Real, true}, {b, Property::Real, true}}, setup));
    Context context(budget(), {}, facts);
    const auto conditional = take(analysis::fourier(expr("3*exp(-2*a*abs(t))+exp(-b*abs(t))", context), t, w, context));
    CHECK(conditional && conditional->conditions.size() == 2);
    bool excludes_negative_a = false, excludes_negative_b = false;
    for (const auto &condition : conditional->conditions) {
        auto subject = at(at(condition.subject, a, "-1", context), b, "1", context);
        excludes_negative_a |= take(semantics::query(subject, condition.property, context)).verdict() == Verdict::Disproven;
        subject = at(at(condition.subject, a, "1", context), b, "-1", context);
        excludes_negative_b |= take(semantics::query(subject, condition.property, context)).verdict() == Verdict::Disproven;
    }
    CHECK(excludes_negative_a && excludes_negative_b);
    const auto coefficient = take(import_binary64(0.1, context));
    const auto constant = take(analysis::laplace(coefficient, t, w, context));
    CHECK(constant && has_precision(constant->value, 15));
    CHECK(numeric_same(at(constant->value, w, "1", context),
        take(divide(coefficient, expr("1", context), context)), context));
    const auto n = expr("n", context);
    const auto constant_sequence = take(analysis::z_transform(coefficient, n, w, context));
    CHECK(constant_sequence && has_precision(constant_sequence->value, 15));
    CHECK(near(real_value(at(constant_sequence->value, w, "2", context), context), 0.2));
    const auto wrapped_coefficient = take(approximate(a, 4, context));
    const auto wrapped = take(analysis::laplace(wrapped_coefficient, t, w, context));
    CHECK(wrapped && wrapped->value.precision() == 4);
    CHECK(near(real_value(at(at(wrapped->value, a, "12345/10000", context), w, "2", context), context), 0.617));
    CHECK(!take(analysis::fourier(expr("exp(-a*abs(t))", setup), t, w, setup)));
    return 0;
}

static int rounded_dependence() {
    Context context(budget());
    const auto t = expr("t", context), s = expr("s", context);
    const auto coefficient = take(import_binary64(0.1, context));
    const auto stored = expr("3602879701896397/36028797018963968", context);
    CHECK(numeric_same(coefficient, stored, context));
    const auto rounded_linear = take(multiply(coefficient, t, context));
    const auto exact_linear = take(multiply(stored, t, context));
    CHECK(!numeric_same(at(rounded_linear, t, "1e30", context),
        at(exact_linear, t, "1e30", context), context));
    CHECK(!take(analysis::laplace(rounded_linear, t, s, context)));
    CHECK(!take(analysis::z_transform(rounded_linear, t, s, context)));
    CHECK(take(analysis::laplace(exact_linear, t, s, context)));
    CHECK(take(analysis::z_transform(exact_linear, t, s, context)));

    // Rounding survives on distinct integer subsequences arbitrarily far out.
    const auto ratio = take(divide(rounded_linear, take(add(t, expr("1", context), context)), context));
    for (const char *large : {"1e30", "1e60"}) {
        const auto first = expr(large, context);
        const auto second = take(multiply(expr("1000000000000004", context), first, context));
        CHECK(numeric_same(replace(ratio, t, first, context), expr("1/10", context), context));
        CHECK(numeric_same(replace(ratio, t, second, context), expr("0.0999999999999996", context), context));
    }
    CHECK(!take(analysis::z_transform(ratio, t, s, context)));
    const auto gaussian = expr("exp(-t^2)", context);
    const auto rounded_gaussian = take(multiply(coefficient, gaussian, context));
    CHECK(!take(analysis::fourier(rounded_gaussian, t, s, context)));
    CHECK(!take(analysis::inverse_fourier(rounded_gaussian, t, s, context)));
    CHECK(!take(analysis::inverse_laplace(take(divide(coefficient, t, context)), t, s, context)));
    CHECK(!take(analysis::convolve(rounded_gaussian, gaussian, t, context)));
    CHECK(!take(analysis::convolve(gaussian, rounded_gaussian, t, context)));
    const auto half = take(import_binary64(0.5, context));
    CHECK(!take(analysis::z_transform(take(power(half, t, context)), t, s, context)));
    CHECK(!take(analysis::laplace(take(power(t, take(import_binary64(21, context)), context)), t, s, context)));
    const auto angle = take(multiply(take(import_binary64(0.7, context)), t, context));
    CHECK(!take(analysis::z_transform(take(apply(Function::Sin, angle, context)), t, s, context)));
    const auto rounded_rate = take(apply(Function::Exp,
        take(negate(take(multiply(half, take(power(t, expr("2", context), context)), context)), context)), context));
    CHECK(!take(analysis::fourier(rounded_rate, t, s, context)));
    CHECK(!take(analysis::fourier(take(approximate(gaussian, 4, context)), t, s, context)));
    CHECK(!take(analysis::fourier(take(round_result(gaussian, 4, context)), t, s, context)));
    const auto exact_gaussian = take(analysis::fourier(expr("exp(-t^2/2)", context), t, s, context));
    CHECK(exact_gaussian && near(real_value(at(exact_gaussian->value, s, "1", context), context),
        gaussian_integral(0.5, 1)));
    return 0;
}

static int domain_and_execution() {
    Context setup(budget());
    const auto t = expr("t", setup), s = expr("s", setup), one = expr("1", setup);
    const auto unsupported = expr("ln(t)", setup);
    CHECK(!take(analysis::laplace(unsupported, t, s, setup)));
    CHECK(!take(analysis::fourier(unsupported, t, s, setup)));
    CHECK(!take(analysis::z_transform(unsupported, t, s, setup)));
    CHECK(!take(analysis::convolve(unsupported, one, t, setup)));
    for (const char *source : {"1", "exp(t)", "exp(t^2)", "exp(abs(t))"}) {
        const auto divergent = analysis::fourier(expr(source, setup), t, s, setup);
        CHECK(!divergent && divergent.error().code == ErrorCode::Domain);
    }
    const auto cancellation = analysis::fourier(expr("exp(t)-exp(t)", setup), t, s, setup);
    CHECK(cancellation);
    const auto undecided_scale = take(analysis::fourier(expr("a*exp(t)", setup), t, s, setup));
    CHECK(!undecided_scale);
    const auto nonreal = take(complex(one, one, setup));
    const auto absolute = take(apply(Function::Abs, t, setup));
    const auto complex_decay = take(apply(Function::Exp, take(negate(take(multiply(nonreal, absolute, setup)), setup)), setup));
    CHECK(!take(analysis::fourier(complex_decay, t, s, setup)));
    const auto near_square = expr("exp(-t^(20000000000001/10000000000000))", setup);
    CHECK(!take(analysis::fourier(near_square, t, s, setup)));
    CHECK(!take(analysis::convolve(near_square, expr("exp(-t^2)", setup), t, setup)));
    CHECK(!take(analysis::z_transform(expr("t^(20000000000001/10000000000000)", setup), t, s, setup)));
    CHECK(!take(analysis::fourier(expr("exp(-(t^2*t^2))", setup), t, s, setup)));
    const auto a = expr("a", setup);
    const auto zero_base = take(Assumptions::create({{a, Property::Nonzero, false}}, setup));
    Context zero_context(budget(), {}, zero_base);
    const auto undefined = analysis::z_transform(take(power(a, t, setup)), t, s, zero_context);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    const auto undefined_coefficient = analysis::fourier(
        expr("exp(-t^2)/a+exp(-2*t^2)", setup), t, s, zero_context);
    CHECK(!undefined_coefficient && undefined_coefficient.error().code == ErrorCode::Domain);
    const auto zeroth = analysis::z_transform(take(power(t, expr("0", setup), setup)), t, s, setup);
    CHECK(!zeroth && zeroth.error().code == ErrorCode::Domain);
    const auto same_variable = analysis::laplace(one, t, t, setup);
    CHECK(!same_variable && same_variable.error().code == ErrorCode::InvalidArgument);
    const auto nonsymbol = analysis::fourier(one, one, s, setup);
    CHECK(!nonsymbol && nonsymbol.error().code == ErrorCode::InvalidArgument);
    const auto infinite = analysis::laplace(take(infinity(InfinitySign::Positive, setup)), t, s, setup);
    CHECK(!infinite && infinite.error().code == ErrorCode::Domain);
    const auto divergent_convolution = analysis::convolve(expr("exp(t^2)", setup), expr("exp(t^2)", setup), t, setup);
    CHECK(!divergent_convolution && divergent_convolution.error().code == ErrorCode::Domain);

    using Task = Outcome<std::optional<Transform>> (*)(Expression, Expression, Expression, Context &);
    const Task tasks[] = {analysis::laplace, analysis::inverse_laplace, analysis::fourier,
        analysis::inverse_fourier, analysis::z_transform, analysis::convolve};
    for (const auto task : tasks) {
        Context cancelled;
        cancelled.cancel();
        const auto stopped = task(one, t, s, cancelled);
        CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
        Budget limits;
        limits.max_steps = 0;
        Context limited(limits);
        const auto exhausted = task(one, t, s, limited);
        CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    }
    Budget limits;
    limits.max_integer_bits = 32;
    Context factorial_limited(limits);
    const auto factorial = analysis::laplace(expr("t^21", setup), t, s, factorial_limited);
    CHECK(!factorial && factorial.error().code == ErrorCode::ResourceLimit);
    limits = Budget{};
    limits.max_output_nodes = 3;
    Context output_limited(limits);
    const auto output = analysis::laplace(one, t, s, output_limited);
    CHECK(!output && output.error().code == ErrorCode::ResourceLimit);
    limits = Budget{};
    limits.max_depth = 1;
    Context shallow(limits);
    const auto deep = analysis::laplace(expr("exp(2*t)*t^2", setup), t, s, shallow);
    CHECK(!deep && deep.error().code == ErrorCode::ResourceLimit);
    auto moved = one;
    const auto retained = std::move(moved);
    const auto invalid = analysis::laplace(moved, t, s, setup);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(equal(retained, one, setup));
    CHECK(take(analysis::laplace(t, t, s, setup)));
    return 0;
}

int main() {
    try {
        if (laplace_pairs() || inverse_laplace_pairs() || fourier_pairs() || convolution_pairs() ||
            z_pairs() || conditions_and_stored_values() || rounded_dependence() || domain_and_execution()) return 1;
        return 0;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "transform failure: %s\n", failure.message);
        return 1;
    }
}
