#include <lmcas/calculus.hpp>
#include <lmcas/expansions.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/series.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <limits>

#include "support/check_status.hpp"
#include "support/series.hpp"

using namespace lmcas;
using namespace lmcas::analysis;

static int samples(const semantics::Result &result, Expression expected, Expression variable, Context &context) {
    for (const auto *point : {"1", "2", "5", "100"}) {
        const auto where = expr(point, context);
        for (const auto &condition : result.conditions()) {
            const auto subject = at(condition.subject, variable, where, context);
            const auto proof = take(semantics::query(subject, condition.property, context)).verdict();
            CHECK(proof != semantics::Verdict::Undetermined);
            CHECK((proof == semantics::Verdict::Proven) == condition.truth);
        }
        CHECK(equal(at(result.expression(), variable, where, context), at(expected, variable, where, context), context));
    }
    return 0;
}

static int rational_and_regular() {
    Context context;
    const auto x = expr("x", context);
    struct Case { const char *source; const char *expected; std::size_t order; };
    for (const auto &test : {Case{"1/(x+1)", "0", 0},
        Case{"1/(x+1)", "1/x-1/x^2+1/x^3-1/x^4", 4},
        Case{"x^2/(x+1)", "x-1+1/x-1/x^2+1/x^3", 3},
        Case{"x^3+2*x+7+1/x", "x^3+2*x+7", 0},
        Case{"sin(1/x)", "1/x-1/(6*x^3)+1/(120*x^5)", 5},
        Case{"cos(1/x)", "1-1/(2*x^2)+1/(24*x^4)", 4},
        Case{"exp(1/x)", "1+1/x+1/(2*x^2)+1/(6*x^3)", 3},
        Case{"exp(1/(x+1))", "1+1/x-1/(2*x^2)+1/(6*x^3)", 3}}) {
        auto result = take(asymptotic_series(expr(test.source, context), x, test.order, context));
        CHECK(result && result->kind() != semantics::ResultKind::Unevaluated);
        CHECK(samples(*result, expr(test.expected, context), x, context) == 0);
    }
    const auto f = expr("1/(1-1/x-1/x^2)", context);
    auto recurrence = take(asymptotic_series(f, x, 5, context));
    CHECK(recurrence);
    CHECK(samples(*recurrence, expr("1+1/x+2/x^2+3/x^3+5/x^4+8/x^5", context), x, context) == 0);
    // Multiplying by the exact denominator leaves only the omitted tail:
    // D*S_5 - 1 = -13/x^6 - 8/x^7.
    const auto residual = take(subtract(take(multiply(expr("1-1/x-1/x^2", context), recurrence->expression(), context)),
        expr("1", context), context));
    for (const auto *point : {"2", "3", "10", "100"})
        CHECK(equal(at(residual, x, expr(point, context), context),
            at(expr("-13/x^6-8/x^7", context), x, expr(point, context), context), context));
    auto hole = take(asymptotic_series(expr("(x-1)/(x-1)", context), x, 3, context));
    CHECK(hole && samples(*hole, expr("1", context), x, context) == 0);
    return 0;
}

static int real_scales() {
    Context context;
    const auto x = expr("x", context);
    const auto pi = take(rule(expr("acos(-1)", context), expr("6", context), context));
    const auto angle = take(series_at_infinity(expr("atan(x)", context), x, 5, context));
    CHECK(angle);
    const auto polynomial = take(substitute(angle->value, pi, context));
    for (const auto *point : {"1", "2", "3", "4", "5", "6"}) {
        const auto where = expr(point, context);
        CHECK(equal(at(polynomial, x, where, context),
            at(expr("3-1/x+1/(3*x^3)-1/(5*x^5)", context), x, where, context), context));
        CHECK(equal(at(angle->remainder, x, where, context), at(expr("1/x^7", context), x, where, context), context));
    }
    const auto opposite = take(series_at_infinity(expr("atan(-2*x)", context), x, 1, context));
    CHECK(opposite);
    CHECK(equal(at(take(substitute(opposite->value, pi, context)), x, expr("2", context), context),
        expr("-11/4", context), context));

    const auto root = take(series(expr("sqrt(sin(x))", context), x, 10, context));
    CHECK(root);
    for (const auto *point : {"1", "4", "9", "16", "25"}) {
        const auto where = expr(point, context);
        const auto expected = expr("sqrt(x)*(1-x^2/12+x^4/1440-x^6/24192-67*x^8/29030400)", context);
        CHECK(equal(at(root->value, x, where, context), at(expected, x, where, context), context));
        CHECK(equal(at(root->remainder, x, where, context), at(expr("sqrt(x)*x^10", context), x, where, context), context));
    }
    const auto cube = take(series(expr("(x^2+x^3)^(1/3)", context), x, 2, context));
    CHECK(cube);
    CHECK(equal(at(cube->value, x, expr("1", context), context), expr("4/3", context), context));
    const auto logarithmic = take(series(expr("x^x", context), x, 4, context));
    CHECK(logarithmic);
    const auto log = take(rule(expr("ln(x)", context), expr("-2", context), context));
    const auto prefix = take(substitute(logarithmic->value, log, context));
    const auto tail = take(substitute(logarithmic->remainder, log, context));
    for (const auto *point : {"1", "2", "3", "4", "5"}) {
        const auto where = expr(point, context);
        CHECK(equal(at(prefix, x, where, context), at(expr("1-2*x+2*x^2-4*x^3/3+2*x^4/3", context), x, where, context), context));
        CHECK(equal(at(tail, x, where, context), at(expr("32*x^5", context), x, where, context), context));
    }
    const auto flat = take(series(expr("x^(1/x)", context), x, 4, context));
    CHECK(flat && flat->conditions.empty());
    for (const auto *point : {"1/2", "1/3", "1/4"}) {
        const auto where = expr(point, context);
        const auto scale = at(expr("x^(1/x)", context), x, where, context);
        CHECK(equal(at(flat->value, x, where, context), scale, context));
        CHECK(equal(at(flat->remainder, x, where, context),
            take(multiply(scale, at(expr("x^5", context), x, where, context), context)), context));
    }
    return 0;
}

static int composite_scales() {
    Context context;
    const auto x = expr("x", context);
    const auto root_exp = expr("exp(sqrt(x))", context);
    for (const auto order : {3u, 5u}) {
        const auto expansion = take(series(root_exp, x, order, context));
        CHECK(expansion && expansion->conditions.empty());
        for (int t = 1; t <= 2 * static_cast<int>(order) + 1; ++t) {
            const auto point = take(integer(t * t, context));
            auto term = expr("1", context), expected = term;
            for (unsigned k = 1; k <= 2 * order; ++k) {
                term = take(multiply(term, take(divide(take(integer(t, context)),
                    take(integer(k, context)), context)), context));
                expected = take(add(expected, term, context));
            }
            CHECK(equal(at(expansion->value, x, point, context), expected, context));
            CHECK(equal(at(expansion->remainder, x, point, context),
                take(power(take(integer(t, context)), take(integer(2 * order + 1, context)), context)), context));
        }
    }
    const auto difference = take(series_at_infinity(expr("sqrt(x^2+1)-x", context), x, 3, context));
    CHECK(difference);
    for (const auto *point : {"1", "2", "3", "4"}) {
        const auto where = expr(point, context);
        CHECK(equal(at(difference->value, x, where, context),
            at(expr("1/(2*x)-1/(8*x^3)", context), x, where, context), context));
        CHECK(equal(at(difference->remainder, x, where, context), at(expr("1/x^5", context), x, where, context), context));
    }
    const auto sinc = take(series(expr("sin(sqrt(x))/sqrt(x)", context), x, 3, context));
    CHECK(sinc && sinc->conditions.empty());
    const auto limit_power = take(series(expr("(1+x)^(1/x)", context), x, 3, context));
    CHECK(limit_power && limit_power->conditions.empty());
    const auto scaled = take(substitute(limit_power->value,
        take(rule(expr("exp(1)", context), expr("48", context), context)), context));
    for (const auto *point : {"1", "2", "3", "4"}) {
        const auto where = expr(point, context);
        CHECK(equal(at(sinc->value, x, where, context),
            at(expr("1-x/6+x^2/120-x^3/5040", context), x, where, context), context));
        CHECK(equal(at(scaled, x, where, context),
            at(expr("48-24*x+22*x^2-21*x^3", context), x, where, context), context));
        for (const auto *tail : {&sinc->remainder, &limit_power->remainder})
            CHECK(equal(at(*tail, x, where, context), at(expr("x^4", context), x, where, context), context));
    }

    // Substitute the logarithm independently of x to compare its powers,
    // including the absolute value in the first omitted scale.
    struct Case { const char *source; std::size_t order; const char *expected; const char *tail; };
    for (const auto &test : {
        Case{"ln(x+x^2)", 4, "l+x-x^2/2+x^3/3-x^4/4", "x^5"},
        Case{"ln(x+x^2)^2", 2, "l^2+2*l*x+(1-l)*x^2", "x^3*abs(l)"},
        Case{"ln(x)^2", 2, "l^2", "x^3"},
        Case{"x*ln(x)", 0, "0", "x*abs(l)"},
        Case{"exp(x*ln(x))", 3, "1+x*l+(x*l)^2/2+(x*l)^3/6", "x^4*l^4"},
        Case{"x^x-1", 3, "x*l+(x*l)^2/2+(x*l)^3/6", "x^4*l^4"},
        Case{"exp(x*ln(x)^2)", 2, "1+x*l^2+x^2*l^4/2", "x^3*l^6"},
        Case{"exp(x/ln(x))", 2, "1+x/l+x^2/(2*l^2)", "x^3/abs(l)^3"},
        Case{"x^sqrt(x)", 2, "1+sqrt(x)*l+x*l^2/2+x*sqrt(x)*l^3/6+x^2*l^4/24", "x^2*sqrt(x)*abs(l)^5"},
        Case{"(x^x-exp(x*ln(x)))/sqrt(x)", 2, "0", "x^2*sqrt(x)*abs(l)^3"}}) {
        const auto expansion = take(series(expr(test.source, context), x, test.order, context));
        CHECK(expansion && expansion->conditions.empty());
        for (const auto *log : {"-2", "3"}) {
            const auto l = expr(log, context);
            const auto replacement = take(rule(expr("ln(x)", context), l, context));
            const auto prefix = take(substitute(expansion->value, replacement, context));
            const auto tail = take(substitute(expansion->remainder, replacement, context));
            const auto parameter = take(rule(expr("l", context), l, context));
            const auto expected = take(substitute(expr(test.expected, context), parameter, context));
            const auto scale = take(substitute(expr(test.tail, context), parameter, context));
            for (const auto *point : {"1", "4", "9", "16", "25"}) {
                const auto where = expr(point, context);
                CHECK(equal(at(prefix, x, where, context), at(expected, x, where, context), context));
                CHECK(equal(at(tail, x, where, context), at(scale, x, where, context), context));
            }
        }
    }
    for (const auto *source : {"ln(-x)", "ln(x^2-x)", "(-x)^x", "sin(ln(x))",
        "sin(1/x)", "ln(exp(complex(0,1)/x))", "sqrt(-x+a*x^2)"})
        CHECK(!take(series(expr(source, context), x, 3, context)));
    return 0;
}

static int branches_and_parameters() {
    Context context;
    const auto x = expr("x", context), a = expr("a", context), one = expr("1", context);
    struct Case { const char *source; std::size_t order; const char *prefix; const char *tail; };
    for (const auto &test : {
        Case{"sqrt(-x)", 2, "complex(0,1)*sqrt(x)", "x^2*sqrt(x)"},
        Case{"exp(sqrt(-x))", 2, "1-x/2+x^2/24+complex(0,1)*sqrt(x)*(1-x/6)", "x^2*sqrt(x)"},
        Case{"sqrt(-x-complex(0,1)*x^2)", 2, "sqrt(x)*(x/2-complex(0,1))", "x^2*sqrt(x)"},
        Case{"sqrt(-x+complex(0,1)*x^2)", 2, "sqrt(x)*(x/2+complex(0,1))", "x^2*sqrt(x)"},
        Case{"sqrt(-x+x^2)", 2, "complex(0,1)*sqrt(x)*(1-x/2)", "x^2*sqrt(x)"},
        Case{"1/(sqrt(x)+x)", 1, "1/sqrt(x)-1+sqrt(x)-x", "x*sqrt(x)"}}) {
        auto result = take(series(expr(test.source, context), x, test.order, context));
        CHECK(result && result->conditions.empty());
        for (const auto *point : {"1", "4", "9", "16", "25"}) {
            const auto where = expr(point, context);
            CHECK(equal(at(result->value, x, where, context), at(expr(test.prefix, context), x, where, context), context));
            CHECK(equal(at(result->remainder, x, where, context), at(expr(test.tail, context), x, where, context), context));
        }
    }
    const auto four = take(rule(a, expr("4", context), context));
    const auto power = take(series(expr("x^a*(1+x)^a", context), x, 2, context));
    CHECK(power);
    const auto half = expr("1/2", context);
    CHECK(equal(at(take(substitute(power->value, four, context)), x, half, context), expr("9/32", context), context));
    CHECK(equal(at(take(substitute(power->remainder, four, context)), x, half, context), expr("1/128", context), context));
    const auto binomial = take(series(expr("(1+x)^a", context), x, 2, context));
    CHECK(binomial && equal(at(take(substitute(binomial->value, four, context)), x, one, context),
        expr("11", context), context));
    for (const bool infinity : {false, true}) {
        const auto result = infinity ?
            take(series_at_infinity(expr("sqrt(a/x+1/x^2)", context), x, 2, context)) :
            take(series(expr("sqrt(a*x+x^2)", context), x, 2, context));
        CHECK(result);
        bool guarded = false;
        for (const auto &condition : result->conditions) {
            if (same_structure(condition.subject, a) && condition.truth &&
                condition.property == semantics::Property::PrincipalLogInterior) guarded = true;
        }
        CHECK(guarded);
        const auto prefix = take(substitute(result->value, four, context));
        CHECK(equal(at(prefix, x, one, context), expr("9/4", context), context));
        CHECK(equal(at(result->remainder, x, expr(infinity ? "1/4" : "4", context), context),
            expr("32", context), context));
    }
    return 0;
}

static int exponential_scales() {
    Context context;
    const auto x = expr("x", context), one = expr("1", context);
    struct Case { const char *source; const char *point; const char *factor; const char *prefix; const char *tail; };
    for (const auto &test : {
        Case{"exp(1/x)", "1/2", "exp(2)", "1", "1/8"},
        Case{"exp(1/x+x)", "1/2", "exp(2)", "13/8", "1/8"},
        Case{"exp(1/x)+exp(x)", "1/2", "exp(2)", "21/8", "1/4"},
        Case{"exp(1/sqrt(x))/(1-x)", "1/4", "exp(2)", "21/16", "1/64"},
        Case{"exp(ln(x)^2)", "1/2", "exp(ln(2)^2)", "1", "1/8"},
        Case{"exp(1/x)*exp(-1/x+x)", "1/2", "exp(2)", "13/8", "1/8"}}) {
        auto result = take(series(expr(test.source, context), x, 2, context));
        CHECK(result);
        const auto factor = take(rule(normal(expr(test.factor, context), context), one, context));
        const auto where = expr(test.point, context);
        CHECK(equal(take(substitute(at(result->value, x, where, context), factor, context)),
            expr(test.prefix, context), context));
        CHECK(equal(take(substitute(at(result->remainder, x, where, context), factor, context)),
            expr(test.tail, context), context));
    }
    for (const auto &test : {Case{"exp(x)", "2", "exp(2)", "1", "1/16"},
        Case{"exp(-x)", "2", "exp(-2)", "1", "1/16"},
        Case{"ei(x)", "2", "exp(2)", "1", "1/16"},
        Case{"e1(x)", "2", "exp(-2)", "1/2", "1/16"}}) {
        auto result = take(series_at_infinity(expr(test.source, context), x, 3, context));
        CHECK(result);
        const auto factor = take(rule(expr(test.factor, context), one, context));
        const auto where = expr(test.point, context);
        CHECK(equal(take(substitute(at(result->value, x, where, context), factor, context)),
            expr(test.prefix, context), context));
        CHECK(equal(take(substitute(at(result->remainder, x, where, context), factor, context)),
            expr(test.tail, context), context));
    }
    return 0;
}

static int special_germs() {
    Context context;
    const auto x = expr("x", context), one = expr("1", context);
    const auto psi = take(rule(expr("digamma(1)", context), expr("-2", context), context));
    struct Case { const char *source; const char *prefix; const char *tail; };
    for (const auto &test : {Case{"si(sqrt(x))", "1-1/18+1/600", "128"},
        Case{"lambert_w(x)", "1-1+3/2", "256"}, Case{"ei(x)", "2+1+1/4+1/18", "256"},
        Case{"ci(x)", "2-1/4", "256"}, Case{"e1(x)", "-2+1-1/4+1/18", "256"}}) {
        const auto result = take(series(expr(test.source, context), x, 3, context));
        CHECK(result && result->conditions.empty());
        CHECK(equal(at(take(substitute(result->value, psi, context)), x, one, context),
            expr(test.prefix, context), context));
        CHECK(equal(at(result->remainder, x, expr("4", context), context), expr(test.tail, context), context));
    }
    const auto pi = take(rule(expr("acos(-1)", context), expr("4", context), context));
    for (const auto &test : {Case{"erf(sqrt(x))", "1-1/3", "32"},
        Case{"erfc(sqrt(x))", "1/3", "32"}, Case{"elliptic_k(x)", "89/32", "64"},
        Case{"elliptic_e(x)", "45/32", "64"}}) {
        const auto result = take(series(expr(test.source, context), x, 2, context));
        CHECK(result && result->conditions.empty());
        CHECK(equal(at(take(substitute(result->value, pi, context)), x, one, context),
            expr(test.prefix, context), context));
        CHECK(equal(at(result->remainder, x, expr("4", context), context), expr(test.tail, context), context));
    }
    for (const auto &test : {Case{"erf(sqrt(x))", "23/30", "128"},
                             Case{"erfc(sqrt(x))", "7/30", "128"}}) {
        const auto result = take(series(expr(test.source, context), x, 3, context));
        CHECK(result && result->conditions.empty());
        CHECK(equal(at(take(substitute(result->value, pi, context)), x, one, context),
            expr(test.prefix, context), context));
        CHECK(equal(at(result->remainder, x, expr("4", context), context), expr(test.tail, context), context));
    }
    struct Limit { const char *source; const char *prefix; };
    for (const auto &test : {Limit{"(si(sqrt(x))-sqrt(x))/(x*sqrt(x))", "-1/18"},
        Limit{"x^(1/x)/x^5", "0"}, Limit{"(lambert_w(x)-x)/x^2", "-1"}}) {
        const auto request = take(limit(expr(test.source, context),
            {x, expr("0", context), BindingDomain::Real, LimitDirection::FromAbove}, context));
        const auto result = take(calculus::limit(request, context));
        const auto *answer = std::get_if<semantics::Result>(&result);
        CHECK(answer && answer->kind() == semantics::ResultKind::Value);
        CHECK(equal(answer->expression(), expr(test.prefix, context), context));
    }
    return 0;
}

static int transseries() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context), one = expr("1", context);
    struct Case { const char *source; const char *expected; const char *tail; };
    for (const auto &test : {
        Case{"exp(exp(-1/x))", "1+q+q^2/2+q^3/6", "q^4"},
        Case{"1/(1+exp(-1/x))", "1-q+q^2-q^3", "q^4"},
        Case{"ln(1+exp(-1/x))", "q-q^2/2+q^3/3", "q^4"},
        Case{"exp(-1/x)*sin(exp(-1/x))", "q^2-q^4/6", "q^6"}}) {
        const auto expansion = take(series(expr(test.source, context), x, 3, context));
        CHECK(expansion && expansion->conditions.empty());
        const auto pair = take(vector({expansion->value, expansion->remainder}, context));
        auto decoded = take(decode(take(encode(pair, context)), context));
        CHECK(same_structure(decoded, pair));
        for (int n = 2; n <= 5; ++n) {
            const auto q = take(integer(n, context));
            auto polynomial = at(take(decoded.child(0)), x, one, context);
            auto bound = at(take(decoded.child(1)), x, one, context);
            for (int j = 1; j <= 6; ++j) {
                const auto phase = take(apply(Function::Exp, take(integer(-j, context)), context));
                const auto replacement = take(rule(phase, take(power(q, take(integer(j, context)), context)), context));
                polynomial = take(substitute(polynomial, replacement, context));
                bound = take(substitute(bound, replacement, context));
            }
            CHECK(equal(polynomial, at(expr(test.expected, context), expr("q", context), q, context), context));
            CHECK(equal(bound, at(expr(test.tail, context), expr("q", context), q, context), context));
        }
    }
    const auto slow = take(series(expr("exp(1/ln(x))", context), x, 2, context));
    CHECK(slow);
    const auto log = take(rule(expr("ln(x)", context), expr("-2", context), context));
    CHECK(equal(take(substitute(slow->value, log, context)), expr("5/8", context), context));
    CHECK(equal(take(substitute(slow->remainder, log, context)), expr("1/8", context), context));

    struct Order { const char *a; const char *b; int expected; };
    for (const auto &test : {
        Order{"exp(-1/x)", "x^100", -1}, Order{"x^2*ln(x)^2", "x^2*ln(x)", 1},
        Order{"exp(-exp(1/x))", "exp(-1/x^2)", -1}, Order{"ln(-ln(x))", "-ln(x)", -1},
        Order{"exp(1/x+x)", "exp(1/x)", 0}, Order{"exp(-1/x)/x", "exp(-2/x)", 1},
        Order{"sin(x)-x", "x^3", 0}, Order{"exp(complex(0,1)/x)", "1", 0},
        Order{"sin(x)-x+x^3/6-x^5/120", "x^8", 1},
        Order{"x^5", "exp(x)-1-x-x^2/2-x^3/6-x^4/24", 0},
        Order{"exp(1/ln(x))-1-1/ln(x)-1/(2*ln(x)^2)", "1/ln(x)^2", -1},
        Order{"exp(1/ln(x)+x)-exp(1/ln(x))", "x", 0},
        Order{"sin(1/ln(x)+x)-sin(1/ln(x))", "x", 0},
        Order{"exp(x+x^101)-exp(x)", "x^101", 0},
        Order{"exp(1/ln(x)+x)-exp(1/ln(x))*(1+x)", "x^2", 0},
        Order{"abs(sin(x)-x)", "x^3", 0},
        Order{"exp(x+exp(-1/x))-exp(x)", "exp(-1/x)", 0},
        Order{"sin(x+exp(-1/x))-sin(x)", "exp(-1/x)", 0},
         Order{"exp(x+exp(-1/x))-exp(x)", "exp(-sqrt(2)/x)", 1},
         Order{"sin(x+exp(-1/x))-sin(x)", "exp(-pi/x)", 1},
         Order{"exp(x+exp(-1/x))-exp(x)-exp(x-1/x)", "exp(-sqrt(2)/x)", -1},
        Order{"exp(x+x^2*exp(-1/x))-exp(x)", "x*exp(-1/x)", -1},
        Order{"(sin(x+exp(-1/x))-sin(x))*exp(-1/x^2)", "exp(-1/x^2-1/x)", 0},
        Order{"exp(exp(-1/x))-1-exp(-1/x)-exp(-2/x)/2", "exp(-3/x)", 0},
        Order{"ln(1+x+exp(-2/x))-ln(1+x)", "exp(-1/x)", -1},
        Order{"exp(exp(-1/x))-1", "exp(-1/x)", 0}, Order{"x^a*x", "x^a", -1}}) {
        auto cmp = take(compare_scales(expr(test.a, context), expr(test.b, context), x, context));
        CHECK(cmp && cmp->conditions().empty());
        CHECK(equal(cmp->expression(), take(integer(test.expected, context)), context));
    }
    auto unknown = take(compare_scales(expr("x^a", context), one, x, context));
    CHECK(!unknown);
    auto guarded = take(compare_scales(x, expr("a*x", context), x, context));
    CHECK(guarded && !guarded->conditions().empty() && equal(guarded->expression(), zero, context));
    auto assumptions = take(Assumptions::create({{expr("a", context), semantics::Property::Positive}}, context));
    Context positive({}, {}, assumptions);
    auto decay = take(compare_scales(expr("exp(-a/x)", context), x, x, positive));
    CHECK(decay && decay->conditions().empty() && equal(decay->expression(), expr("-1", context), context));
     auto unordered = take(compare_scales(expr("exp(x+exp(-1/x))-exp(x)", positive),
         expr("exp(-a/x)", positive), x, positive));
     CHECK(!unordered);
    for (const auto *source : {"(exp(exp(-1/x))-1)/exp(-1/x)", "ln(1+exp(-1/x))/exp(-1/x)"}) {
        const auto request = take(limit(expr(source, context),
            {x, zero, BindingDomain::Real, LimitDirection::FromAbove}, context));
        const auto result = take(calculus::limit(request, context));
        const auto *answer = std::get_if<semantics::Result>(&result);
        CHECK(answer && answer->kind() == semantics::ResultKind::Value);
        CHECK(equal(answer->expression(), one, context));
    }
    return 0;
}

static int special_tails() {
    Context context;
    const auto x = expr("x", context), two = expr("2", context);
    const auto asymptotic = take(series_at_infinity(expr("digamma(x)", context), x, 4, context));
    CHECK(asymptotic);
    const auto log = take(rule(expr("ln(2)", context), expr("3", context), context));
    const auto prefix = at(asymptotic->value, x, two, context);
    CHECK(equal(take(substitute(prefix, log, context)), expr("3-1/4-1/48+1/1920", context), context));
    CHECK(equal(at(asymptotic->remainder, x, two, context), expr("1/64", context), context));
    const auto complementary = take(series_at_infinity(expr("erfc(x)", context), x, 3, context));
    CHECK(complementary);
    const auto pi = take(rule(expr("acos(-1)", context), expr("4", context), context));
    const auto exponential = take(rule(expr("exp(-4)", context), two, context));
    const auto scaled = take(substitute(complementary->value, pi, context));
    CHECK(equal(take(substitute(at(scaled, x, two, context), exponential, context)), expr("7/16", context), context));
    CHECK(equal(take(substitute(at(complementary->remainder, x, two, context), exponential, context)),
        expr("1/16", context), context));
    return 0;
}

static int scale_calculus() {
    Context context;
    const auto x = expr("x", context), one = expr("1", context), zero = expr("0", context);
    const auto log = take(rule(expr("ln(x)", context), expr("-3", context), context));
    for (const auto *source : {"x*ln(x)", "ln(x)^2/x", "1/(x*ln(x))", "sqrt(x)*ln(x)^2"}) {
        const auto input = expr(source, context);
        auto primitive = take(integrate_series(input, x, 3, context));
        CHECK(primitive && primitive->conditions.empty());
        auto derivative = take(differentiate_series(primitive->value, x, 3, context));
        CHECK(derivative && derivative->conditions.empty());
        for (const auto *point : {"1", "4", "9"}) {
            const auto where = expr(point, context);
            CHECK(equal(at(take(substitute(derivative->value, log, context)), x, where, context),
                at(take(substitute(input, log, context)), x, where, context), context));
        }
    }
    auto flat = take(integrate_series(expr("exp(-1/x)", context), x, 4, context));
    CHECK(flat);
    const auto scale = take(rule(expr("exp(-2)", context), one, context));
    const auto half = expr("1/2", context);
    CHECK(equal(take(substitute(at(flat->value, x, half, context), scale, context)), expr("3/8", context), context));
    CHECK(equal(take(substitute(at(flat->remainder, x, half, context), scale, context)), expr("1/32", context), context));
    const auto chain = take(differentiate_series(expr("exp(-1/x+x)", context), x, 1, context));
    CHECK(chain);
    CHECK(equal(take(substitute(at(chain->value, x, half, context), scale, context)), expr("97/12", context), context));

    struct Inverse { const char *source; const char *prefix; const char *error; };
    for (const auto &test : {
        Inverse{"x+x^2", "x-x^2+2*x^3", "x^4"},
        Inverse{"sqrt(x)+x", "x^2-2*x^3", "x^4"},
        Inverse{"x^2+x^4", "sqrt(x)*(1-x/2+7*x^2/8)", "x^3*sqrt(x)"},
        Inverse{"ln(1+x)", "x+x^2/2+x^3/6", "x^4"}}) {
        auto inverse = take(inverse_series(expr(test.source, context), x, 3, context));
        CHECK(inverse && inverse->conditions.empty());
        for (const auto *point : {"1", "4", "9", "16"}) {
            const auto where = expr(point, context);
            CHECK(equal(at(inverse->value, x, where, context), at(expr(test.prefix, context), x, where, context), context));
            CHECK(equal(at(inverse->remainder, x, where, context), at(expr(test.error, context), x, where, context), context));
        }
    }
    const auto bad = inverse_series(expr("1+x", context), x, 3, context);
    CHECK(!bad && bad.error().code == ErrorCode::Domain);
    auto divisor = compare_scales(one, zero, x, context);
    CHECK(!divisor && divisor.error().code == ErrorCode::Domain);
    Budget budget;
    budget.max_expansion_terms = 3;
    Context limited(budget);
    auto exhausted = series(expr("exp(exp(-1/x))", context), x, 4, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    Context bounded(budget);
    const auto cancelled = compare_scales(expr("exp(x)-1-x-x^2/2", context), x, x, bounded);
    CHECK(!cancelled && cancelled.error().code == ErrorCode::ResourceLimit);
    Context stopped;
    stopped.cancel();
    for (auto operation : {differentiate_series, integrate_series, inverse_series}) {
        const auto result = operation(x, x, 2, stopped);
        CHECK(!result && result.error().code == ErrorCode::Cancelled);
    }
    auto cmp = compare_scales(x, one, x, stopped);
    CHECK(!cmp && cmp.error().code == ErrorCode::Cancelled);
    return 0;
}

static int capture_and_original_germ() {
    Context context;
    const auto x = expr("x", context);
    // Both the old implementation's fixed suffix and the fresh-name stem
    // already occur freely. Neither is the reciprocal expansion variable.
    for (const auto *name : {"x__asym_t", "asym_t", "asym_t_local", "asym_t_local_"}) {
        const auto parameter = take(symbol(name, context));
        const auto f = take(add(parameter, expr("1/x", context), context));
        auto result = take(asymptotic_series(f, x, 2, context));
        CHECK(result);
        const auto specialized = take(substitute(result->expression(), take(rule(parameter, expr("7", context), context)), context));
        for (const auto *point : {"1", "2", "5"})
            CHECK(equal(at(specialized, x, expr(point, context), context),
                at(expr("7+1/x", context), x, expr(point, context), context), context));
    }
    const auto local_name = expr("asym_t", context);
    auto same_stem = take(asymptotic_series(expr("1/(asym_t+1)", context), local_name, 2, context));
    CHECK(same_stem && samples(*same_stem, expr("1/asym_t-1/asym_t^2", context), local_name, context) == 0);
    // Analyze the unevaluated body of a lazy range with an identically zero divisor.
    const auto invalid_germ = take(expr("sum(k,1,0,1/(x-x))", context).child(0));
    auto no_germ = asymptotic_series(invalid_germ, x, 2, context);
    CHECK(!no_germ && no_germ.error().code == ErrorCode::Domain);
    const auto log = take(series_at_infinity(expr("ln(x)", context), x, 0, context));
    CHECK(log);
    CHECK(same_structure(at(log->value, x, expr("2", context), context), normal(expr("-ln(1/2)", context), context)));
    CHECK(equal(at(log->remainder, x, expr("2", context), context), expr("1/2", context), context));
    // A real-path rule for abs must not be used as a complex holomorphy proof.
    CHECK(!take(series(expr("abs(sin(x)-x)", context), x, 3, context)));
    for (const auto *source : {"abs(1/x)", "ln(-x)", "sin(x)", "cos(x^2)"}) {
        auto result = asymptotic_series(expr(source, context), x, 0, context);
        CHECK(result && !result.value());
    }
    return 0;
}

static int operational_and_resources() {
    Context setup;
    const auto x = expr("x", setup), one = expr("1", setup);
    const auto imported = take(import_binary64(0.1, setup));
    auto constant = take(asymptotic_series(imported, x, 3, setup));
    CHECK(constant && constant->expression().precision() == imported.precision());
    CHECK(equal(constant->expression(), imported, setup));
    const auto rounded = take(divide(take(multiply(imported, x, setup)), take(add(x, one, setup)), setup));
    for (const auto &input : {rounded, take(approximate(expr("1+1/x", setup), 3, setup)),
        take(round_result(expr("1+1/x", setup), 3, setup))}) {
        Context context;
        auto result = asymptotic_series(input, x, 3, context);
        CHECK(result && !result.value());
    }
    const auto root_exp = expr("exp(sqrt(x))", setup);
    for (const auto &input : {take(multiply(imported, root_exp, setup)),
        take(approximate(root_exp, 3, setup)), take(round_result(root_exp, 3, setup))})
        CHECK(!take(series(input, x, 3, setup)));
    Context context;
    auto invalid = asymptotic_series(one, one, 0, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    auto aggregate = asymptotic_series(take(vector({one}, setup)), x, 0, context);
    CHECK(!aggregate && aggregate.error().code == ErrorCode::InvalidArgument);
    auto moved = one;
    const auto retained = std::move(moved);
    (void)retained;
    auto empty = asymptotic_series(moved, x, 0, context);
    CHECK(!empty && empty.error().code == ErrorCode::InvalidArgument);
    Budget budget;
    budget.max_steps = 1;
    Context small(budget);
    auto exhausted = asymptotic_series(expr("1/(x+1)", setup), x, 3, small);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = Budget{};
    budget.max_expansion_terms = 4;
    Context terms(budget);
    auto too_many = asymptotic_series(expr("exp(1/x)", setup), x, 5, terms);
    CHECK(!too_many && too_many.error().code == ErrorCode::ResourceLimit);
    Context fractional_terms(budget);
    auto fractional = series(root_exp, x, 3, fractional_terms);
    CHECK(!fractional && fractional.error().code == ErrorCode::ResourceLimit);
    Context overflow_context;
    auto overflow = asymptotic_series(expr("1/(x+1)", setup), x, std::numeric_limits<std::size_t>::max(), overflow_context);
    CHECK(!overflow && overflow.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto stopped = asymptotic_series(one, x, 0, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    return 0;
}

int unit_test_series_asymptotic(int, char **) {
    try {
        CHECK(rational_and_regular() == 0);
        CHECK(real_scales() == 0);
        CHECK(composite_scales() == 0);
        CHECK(branches_and_parameters() == 0);
        CHECK(exponential_scales() == 0);
        CHECK(special_germs() == 0);
        CHECK(transseries() == 0);
        CHECK(special_tails() == 0);
        CHECK(scale_calculus() == 0);
        CHECK(capture_and_original_germ() == 0);
        CHECK(operational_and_resources() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
