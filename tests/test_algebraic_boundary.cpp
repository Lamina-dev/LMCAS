#include <lmcas/algebraic.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>
#include <lmmc/decimal.h>

#include <array>
#include <cstdio>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *text, Context &context) { return take(parse(text, context)); }

static int identity_and_text() {
    Context context;
    const auto real = expr("algebraic_root(x,1,x^2-2)", context);
    const auto same = expr("algebraic_root(t,2,(t^2-2)*(t^2-3))", context);
    const auto zero = take(approximate(expr("0", context), 15, context));
    const auto wrapped = take(complex(real, zero, context));
    CHECK(take(numeric_equal(real, wrapped, context)));
    CHECK(take(numeric_equal(wrapped, same, context)));
    CHECK(take(numeric_compare(real, wrapped, context)) == 0);
    CHECK(take(numeric_compare(wrapped, expr("1", context), context)) > 0);
    CHECK(take(numeric_compare(expr("2", context), wrapped, context)) > 0);
    CHECK(take(export_binary64(real, context)) == 0x1.6a09e667f3bcdp+0);
    CHECK(take(export_binary64(wrapped, context)) == 0x1.6a09e667f3bcdp+0);
    const auto a = take(complex(real, expr("1", context), context));
    const auto b = take(complex(same, expr("1", context), context));
    CHECK(take(numeric_equal(a, b, context)));
    const auto unity = expr("algebraic_root(x,1,x^3-1)", context);
    const auto coordinates = take(complex(expr("algebraic_root(t,0,2*t+1)", context),
        expr("algebraic_root(t,0,4*t^2-3)", context), context));
    CHECK(take(numeric_equal(unity, coordinates, context)));
    CHECK(take(numeric_equal(coordinates, unity, context)));
    const auto symbolic = take(complex(expr("s", context), expr("1", context), context));
    const auto unknown = numeric_equal(unity, symbolic, context);
    CHECK(!unknown && unknown.error().code == ErrorCode::InvalidArgument);
    CHECK(take(semantics::equivalent(unity, symbolic, context)).verdict() == semantics::Verdict::Undetermined);
    CHECK(take(display(real, context)) == "sqrt(2)");
    CHECK(same_structure(take(parse(take(display(unity, context)), context)), unity));
    CHECK(same_structure(take(parse(take(display(coordinates, context)), context)),
        expr("complex(-1/2,-sqrt(3)/2)", context)));
    for (const auto &value : {real, unity, coordinates}) {
        const auto encoded = take(encode(value, context));
        const auto restored = take(decode(encoded, context));
        CHECK(same_structure(value, restored));
        CHECK(take(encode(restored, context)) == encoded);
        CHECK(take(display(value, context)) == take(display(restored, context)));
    }
    return 0;
}

static int rounding_and_status() {
    Context setup;
    const auto positive = expr("algebraic_root(x,1,4*x^2-25)", setup);
    const auto negative = expr("algebraic_root(x,0,4*x^2-25)", setup);
    const std::array<Rounding, 9> modes{Rounding::Up, Rounding::Down, Rounding::Ceiling,
        Rounding::Floor, Rounding::HalfUp, Rounding::HalfDown, Rounding::HalfEven,
        Rounding::ZeroFiveUp, Rounding::Truncate};
    const std::array<int, 9> above{3, 2, 3, 2, 3, 2, 2, 2, 2};
    const std::array<int, 9> below{-3, -2, -2, -3, -3, -2, -2, -2, -2};
    for (std::size_t i = 0; i < modes.size(); ++i) {
        NumericalPolicy policy;
        policy.rounding = modes[i];
        Context context({}, policy);
        CHECK(take(numeric_equal(take(approximate(positive, 1, context)), take(integer(above[i], context)), context)));
        CHECK(take(numeric_equal(take(approximate(negative, 1, context)), take(integer(below[i], context)), context)));
        CHECK((context.numeric_status() & (LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED)) ==
            (LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED));
    }
    Context exact_context;
    CHECK(take(approximate(positive, 3, exact_context)).precision() == 3);
    CHECK(exact_context.numeric_status() == 0);
    const auto radical = expr("algebraic_root(x,1,x^2-2)", setup);
    Context inexact_context;
    CHECK(take(approximate(radical, 100, inexact_context)).precision() == 100);
    CHECK(inexact_context.numeric_status() == (LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED));
    const auto huge = expr("algebraic_root(x,1,x^2-2000000)", setup);
    NumericalPolicy range;
    range.emax = 2; range.emin = -2;
    Context overflow({}, range);
    const auto failed = approximate(huge, 3, overflow);
    CHECK(!failed && failed.error().code == ErrorCode::NumericalRange);
    CHECK(overflow.numeric_status() & LMMC_DECIMAL_OVERFLOW);
    for (const char *source : {"algebraic_root(x,0,10000000000*x^2-2)",
                               "algebraic_root(x,1,10000000000*x^2-2)"}) {
        Context context({}, range);
        const auto root = expr(source, context);
        const auto result = approximate(root, 3, context);
        CHECK(!result && result.error().code == ErrorCode::NumericalRange);
        CHECK(context.numeric_status() & LMMC_DECIMAL_UNDERFLOW);
        CHECK(context.numeric_status() & LMMC_DECIMAL_SUBNORMAL);
    }
    Context subnormal({}, range);
    const auto small = take(approximate(expr("algebraic_root(x,0,10000*x+1)", subnormal), 3, subnormal));
    CHECK(take(numeric_equal(small, expr("-0.0001", subnormal), subnormal)));
    CHECK(small.number_properties()->signbit);
    CHECK(subnormal.numeric_status() == LMMC_DECIMAL_SUBNORMAL);
    return 0;
}

static int cancelled_poles() {
    for (const std::size_t index : {std::size_t{2}, std::size_t{3}}) {
        Context setup;
        const auto polynomial = expr("(x^2-2)*(x^2-3)", setup);
        const auto selected = take(algebra::algebraic_root(polynomial, expr("x", setup), index, setup));
        CHECK(selected);
        const auto one = expr("1", setup);
        const auto replacement = take(rule(expr("a", setup), *selected, setup));
        for (const char *source : {"1/(1/(a^2-2))", "(1/(a^2-2))^0", "(a^2-2)/(a^2-2)"}) {
            Context context;
            const auto substituted = substitute(expr(source, setup), replacement, context);
            if (!substituted) {
                CHECK(index == 2 && substituted.error().code == ErrorCode::Domain);
                continue;
            }
            const auto &input = substituted.value();
            const auto defined = take(semantics::query(input, semantics::Property::Defined, context));
            CHECK(defined.verdict() == (index == 2 ? semantics::Verdict::Disproven : semantics::Verdict::Proven));
            CHECK(defined.conditions().empty());
            const auto nonzero = semantics::query(input, semantics::Property::Nonzero, context);
            const auto result = semantics::simplify(input, context);
            if (index == 2) {
                CHECK(!nonzero && nonzero.error().code == ErrorCode::Domain);
                CHECK(!result && result.error().code == ErrorCode::Domain);
            } else {
                CHECK(nonzero && nonzero.value().verdict() == semantics::Verdict::Proven);
                CHECK(nonzero.value().conditions().empty());
                CHECK(result && result.value().kind() == semantics::ResultKind::Value);
                CHECK(result.value().conditions().empty());
                CHECK(take(numeric_equal(result.value().expression(), one, context)));
            }
        }
    }
    return 0;
}

static int approximate_participation() {
    Context setup;
    const auto root = expr("algebraic_root(x,1,x^2-2)", setup);
    const auto low = take(approximate(expr("1000", setup), 3, setup));
    const auto high = take(approximate(expr("1", setup), 15, setup));
    const auto inner = take(subtract(take(add(root, low, setup)), low, setup));
    Context low_context;
    const auto rounded = take(semantics::simplify(inner, low_context));
    CHECK(rounded.kind() == semantics::ResultKind::Value && rounded.conditions().empty());
    CHECK(rounded.expression().precision() == 3);
    CHECK(take(numeric_equal(rounded.expression(), expr("0", low_context), low_context)));
    // The inner sum rounds at p3 before its stored result participates in the p15 outer sum.
    Context mixed_context;
    const auto mixed = take(semantics::simplify(take(add(inner, high, mixed_context)), mixed_context));
    CHECK(mixed.kind() == semantics::ResultKind::Value && mixed.conditions().empty());
    CHECK(mixed.expression().precision() == 15);
    CHECK(take(numeric_equal(mixed.expression(), expr("1", mixed_context), mixed_context)));
    CHECK(low.precision() == 3 && take(numeric_equal(low, expr("1000", setup), setup)));
    return 0;
}

static int binary64_ties() {
    Context context;
    const auto lower = expr("algebraic_root(x,1,(9007199254740992*x-9007199254740993)*(x^2-2))", context);
    const auto upper = expr("algebraic_root(x,1,(9007199254740992*x-9007199254740995)*(x^2-2))", context);
    CHECK(take(export_binary64(lower, context)) == 1.0);
    CHECK(take(export_binary64(upper, context)) == 0x1.0000000000002p+0);
    const auto negative = expr("algebraic_root(x,0,x^2-2)", context);
    CHECK(take(export_binary64(negative, context)) == -0x1.6a09e667f3bcdp+0);
    return 0;
}

static int certificate_retry_and_threads() {
    Context setup;
    const auto root = expr("algebraic_root(x,1,x^3-1)", setup);
    Budget budget;
    budget.max_steps = 4;
    Context limited(budget);
    const auto failure = approximate(root, 100, limited);
    CHECK(!failure && failure.error().code == ErrorCode::ResourceLimit);
    std::array<bool, 2> successful{false, false};
    const auto run = [&](std::size_t index) {
        Context context;
        const auto value = approximate(root, 100, context);
        if (value) {
            const auto real = value.value().child(0), imaginary = value.value().child(1);
            successful[index] = real && imaginary && real.value().precision() == 100 &&
                imaginary.value().precision() == 100;
        }
    };
    std::thread first(run, 0), second(run, 1);
    first.join(); second.join();
    CHECK(successful[0] && successful[1]);
    Context context;
    CHECK(take(numeric_equal(take(approximate(root, 15, context)),
        expr("complex(-0.500000000000000,-0.866025403784439)", context), context)));
    return 0;
}

int main() {
    try {
        return identity_and_text() || rounding_and_status() || cancelled_poles() ||
            approximate_participation() || binary64_ties() || certificate_retry_and_threads();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
