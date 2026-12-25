#include <lmcas/transcendental_factor.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/algebraization.hpp>
#include <lmcas/equivalence.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/multivariate.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#include "support/check_status.hpp"
#include "support/expression.hpp"

using namespace lmcas;
using namespace lmcas::algebra;
using semantics::Property;
using semantics::Verdict;
using test::expr;
using test::fails;
using test::take;

static Expression product(const TranscendentalFactorization &result, Context &context) {
    auto value = take(integer(1, context));
    for (const auto &factor : result.factors) value = take(multiply(value, factor, context));
    return value;
}
static bool ring_equal(const Expression &left, const Expression &right, const Expression &x, Context &context) {
    const auto ring = take(algebraize({left, right}, {x}, AlgebraizationPolicy::PolynomialAtoms, context));
    if (!ring) return false;
    auto difference = take(subtract(ring->expressions[0], ring->expressions[1], context));
    if (!ring->zero_relations.empty()) {
        const auto basis = take(groebner_basis(ring->zero_relations, ring->variables, MonomialOrder::Lex, context));
        if (!basis) return false;
        const auto reduced = take(normal_form(difference, *basis, context));
        if (!reduced) return false;
        difference = *reduced;
    }
    const auto normalized = take(multivariate_polynomial(difference, ring->variables, MonomialOrder::Lex, context));
    return normalized && normalized->number_properties() && normalized->number_properties()->zero;
}
static bool reconstructs(const Expression &source, const TranscendentalFactorization &result,
                         const Expression &x, Context &context) {
    Context scoped({}, {}, take(Assumptions::create(result.conditions, context)));
    return ring_equal(source, product(result, scoped), x, scoped);
}
static bool has_factor(const TranscendentalFactorization &result, const Expression &expected,
                       const Expression &x, Context &context) {
    for (const auto &factor : result.factors)
        if (ring_equal(factor, expected, x, context)) return true;
    return false;
}
static bool excludes(const std::vector<semantics::Condition> &conditions, const Expression &x,
                     const Expression &value, Context &context) {
    const auto replacement = take(rule(x, value, context));
    for (const auto &condition : conditions) {
        const auto subject = substitute(condition.subject, replacement, context);
        if (!subject) {
            if (subject.error().code == ErrorCode::Domain) return true;
            throw subject.error();
        }
        const auto proof = semantics::query(subject.value(), condition.property, context);
        if (!proof) {
            if (proof.error().code == ErrorCode::Domain) return true;
            throw proof.error();
        }
        if (proof.value().verdict() == (condition.truth ? Verdict::Disproven : Verdict::Proven)) return true;
    }
    return false;
}

static int products_and_units() {
    struct Case { const char *source; std::vector<const char *> factors; };
    for (const auto &test : {
        Case{"x*sin(x)", {"x", "sin(x)"}},
        Case{"x^2*exp(x)*cos(x)", {"x^2", "exp(x)", "cos(x)"}},
        Case{"2*x*sin(x)", {"2", "x", "sin(x)"}},
        Case{"(2*sin(x))*(5*cos(x))", {"10", "sin(x)", "cos(x)"}},
        Case{"exp(x)*x+exp(x)", {"exp(x)", "x+1"}},
        Case{"exp(x)*x^2+2*exp(x)*x+exp(x)", {"exp(x)", "(x+1)^2"}},
        Case{"sin(x)^2+5*sin(x)+4", {"sin(x)+1", "sin(x)+4"}},
        Case{"3*sin(x)^2+4*sin(x)+1", {"sin(x)+1", "3*sin(x)+1"}},
        Case{"sin(x)^3-sin(x)", {"sin(x)", "sin(x)-1", "sin(x)+1"}},
        Case{"sin(x)^4-1", {"sin(x)-1", "sin(x)+1", "sin(x)^2+1"}},
        Case{"(sin(x)-1)^3*(sin(x)+1)", {"(sin(x)-1)^3", "sin(x)+1"}},
        Case{"123456789012345678901234567890/37*sin(x)^2", {"123456789012345678901234567890/37", "sin(x)^2"}},
        Case{"sin(x)^18446744073709551617", {"sin(x)^18446744073709551617"}},
        Case{"0", {"0"}}, Case{"1", {"1"}}, Case{"-7/3", {"-7/3"}}
    }) {
        Context context;
        const auto x = take(symbol("x", context)), source = expr(test.source, context);
        const auto result = take(factor_transcendental(source, x, context));
        CHECK(result && result->factors.size() == test.factors.size());
        CHECK(reconstructs(source, *result, x, context));
        for (const auto expected : test.factors) CHECK(has_factor(*result, expr(expected, context), x, context));
    }
    return 0;
}

static int trig_polynomials() {
    Context context;
    const auto x = take(symbol("x", context));
    struct Case { const char *source; const char *expected; };
    for (const auto test : {
        Case{"4*cos(x)^3-3*cos(x)", "cos(3*x)"},
        Case{"2*sin(5*x/3)*cos(2*x/3)-sin(7*x/3)", "sin(x)"},
        Case{"2*sin(x+1)*cos(x+1)-sin(2*x+2)", "0"},
        Case{"2*sin(x+y)*cos(x-y)-sin(2*y)", "sin(2*x)"},
        Case{"cos(x+y+z)-cos(x+y)*cos(z)+sin(x+y)*sin(z)", "0"},
        Case{"sin(5*x+acos(-1)/2)-cos(5*x)", "0"},
        Case{"sin(x+pi/3)+sin(x-pi/3)", "sin(x)"},
        Case{"cos(x+pi/9)+cos(x+7*pi/9)+cos(x+13*pi/9)", "0"},
        Case{"2*cos(acos(-1)*x)^2-1-cos(2*acos(-1)*x)", "0"},
        Case{"8*sin(x)^2*cos(x)^2+cos(4*x)", "1"}
    }) {
        const auto source = expr(test.source, context), expected = expr(test.expected, context);
        const auto result = take(simplify_trigonometric(source, context));
        CHECK(result.conditions().empty() && same_structure(result.expression(), expected));
        const auto proof = take(semantics::equivalent(source, expected, {semantics::EquivalenceProfile::TrigBasic}, context));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    for (const auto test : {
        Case{"cos(x)^4+sin(x)^4", "acos(-1)/2"},
        Case{"2*cos(5*x+y)*cos(3*x-y)-cos(2*x+2*y)", "acos(-1)/4"},
        Case{"cos(x+pi/3)+cos(x-pi/3)-cos(x)+sin(6*x)", "acos(-1)/3"},
        Case{"cos(x+acos(-1)/4)^4+sin(x+acos(-1)/4)^4", "acos(-1)/2"},
        Case{"2*cos(3*x/2)*cos(x/2)-cos(x)", "acos(-1)"},
        Case{"sin(7*x/3)^2*cos(7*x/3)^2", "3*acos(-1)/14"},
        Case{"abs(sin(x)+sin(3*x))", "acos(-1)"},
        Case{"abs(sin(x)+sin(2*x))", "2*acos(-1)"},
        Case{"abs(1+sin(3*x))", "2*acos(-1)/3"}
    }) {
        const auto result = take(semantics::periodicity(expr(test.source, context), x, context));
        CHECK(result.proof.verdict() == Verdict::Proven && result.proof.conditions().empty());
        CHECK(result.period);
        const auto proof = take(semantics::equivalent(*result.period, expr(test.expected, context), context));
        CHECK(proof.verdict() == Verdict::Proven && proof.conditions().empty());
    }
    const auto constant = take(semantics::periodicity(expr("8*sin(x)^2*cos(x)^2+cos(4*x)", context), x, context));
    CHECK(constant.proof.verdict() == Verdict::Proven && constant.proof.conditions().empty() && !constant.period);
    const auto quotient = take(simplify_trigonometric(expr("sin(x)/sin(x)", context), context));
    CHECK(excludes(quotient.conditions(), x, expr("0", context), context));
    return 0;
}

static int identities_and_multivariate() {
    Context context;
    const auto x = take(symbol("x", context));
    struct Case { const char *source; const char *expected; };
    for (const auto test : {
        Case{"sin(x)^2+cos(x)^2", "1"},
        Case{"2*sin(x)^2+2*cos(x)^2", "2"},
        Case{"sin(2*x)^2+cos(2*x)^2", "1"},
        Case{"(sin(x)^2+cos(x)^2)^2", "1"}
    }) {
        const auto result = take(simplify_trigonometric(expr(test.source, context), context));
        CHECK(result.kind() == semantics::ResultKind::Value && result.conditions().empty());
        CHECK(same_structure(result.expression(), expr(test.expected, context)));
    }
    const auto shifted = take(simplify_trigonometric(expr("4*cos(2*x)-3*sin(2*x)", context), context));
    const auto principal = take(semantics::simplify(expr("5*sin(2*x+(-atan(4/3)+acos(-1)))", context), context));
    CHECK(shifted.conditions().empty() && same_structure(shifted.expression(), principal.expression()));
    for (const auto test : {
        Case{"sin(x)^2+cos(x)^2", "1"},
        Case{"sin(x)^2+cos(x)^2+x", "x+1"},
        Case{"2*sin(x)^2+2*cos(x)^2", "2"},
        Case{"exp(x)*exp(-x)", "1"},
        Case{"sin(x)^2+cos(x)^2+exp(x)*exp(-x)", "2"}
    }) {
        const auto source = expr(test.source, context);
        const auto result = take(factor_transcendental(source, x, context));
        CHECK(result && result->factors.size() == 1);
        CHECK(ring_equal(result->factors.front(), expr(test.expected, context), x, context));
        CHECK(reconstructs(source, *result, x, context));
    }
    const auto squares = expr("sin(x)^2-x^2", context);
    const auto split = take(factor_transcendental(squares, x, context));
    CHECK(split && split->factors.size() >= 2);
    CHECK(reconstructs(squares, *split, x, context));
    for (const auto text : {"sin(x)+x", "2*sin(x)+3*x+1", "sin(x)+cos(x)+x",
                            "exp(x)+sin(x)", "sin(x)^2+cos(y)^2", "sin(x)^2+x",
                            "sin(x)*cos(x)+sin(x)", "sin(exp(x))^2-1", "sin(y)^2-x^2"}) {
        const auto source = expr(text, context);
        const auto result = take(factor_transcendental(source, x, context));
        CHECK(result && !result->factors.empty());
        CHECK(reconstructs(source, *result, x, context));
    }
    return 0;
}

static int substitutions() {
    struct Case { const char *source; const char *atom; std::vector<const char *> coefficients; };
    for (const auto &test : {
        Case{"sin(x)^2+sin(x)+1", "sin(x)", {"1", "1", "1"}},
        Case{"2*sin(x)^3-3*sin(x)+5", "sin(x)", {"5", "-3", "0", "2"}},
        Case{"ln(x)^2-3*ln(x)+2", "ln(x)", {"2", "-3", "1"}},
        Case{"tan(x)^2-1", "tan(x)", {"-1", "0", "1"}},
        Case{"sin(exp(x))^2+1", "sin(exp(x))", {"1", "0", "1"}},
        Case{"a*sin(x)^2+b*sin(x)+sin(y)", "sin(x)", {"sin(y)", "b", "a"}},
        Case{"x^2+3*x+2", "x", {"2", "3", "1"}}
    }) {
        Context context;
        const auto x = take(symbol("x", context)), source = expr(test.source, context);
        const auto result = take(substitution_polynomial(source, x, context));
        CHECK(result && result->variable.kind() == ExpressionKind::Symbol);
        CHECK(!same_structure(result->variable, x));
        CHECK(same_structure(result->atom, expr(test.atom, context)));
        const auto values = take(coefficients(result->polynomial, result->variable, CoefficientDomain::Symbolic, context));
        CHECK(values && values->coefficients.size() == test.coefficients.size());
        for (std::size_t i = 0; i < test.coefficients.size(); ++i)
            CHECK(ring_equal(values->coefficients[i], expr(test.coefficients[i], context), x, context));
        const auto restored = take(substitute(result->polynomial, take(rule(result->variable, result->atom, context)), context));
        Context scoped({}, {}, take(Assumptions::create(result->conditions, context)));
        CHECK(ring_equal(source, restored, x, scoped));
    }
    return 0;
}

static int exponential_phases() {
    struct Case { const char *source; const char *atom; const char *polynomial; };
    for (const auto test : {
        Case{"exp(2*x)+exp(x)+1", "exp(x)", "u^2+u+1"},
        Case{"exp(x)+exp(2*x)+1", "exp(x)", "u^2+u+1"},
        Case{"exp(6*x)+exp(4*x)+1", "exp(2*x)", "u^3+u^2+1"},
        Case{"exp(2*(3*x))+exp(x*4)+1", "exp(2*x)", "u^3+u^2+1"},
        Case{"exp(-2*x)+exp(-x)+1", "exp(-x)", "u^2+u+1"},
        Case{"exp(2*(x+1))+exp(x+1)+1", "exp(x+1)", "u^2+u+1"},
        Case{"exp(2*x)-2*exp(x)+1", "exp(x)", "u^2-2*u+1"}
    }) {
        Context context;
        const auto x = take(symbol("x", context)), u = take(symbol("u", context));
        const auto source = expr(test.source, context);
        const auto result = take(substitution_polynomial(source, x, context));
        CHECK(result);
        const auto atom_equal = take(semantics::equivalent(result->atom, expr(test.atom, context), context));
        CHECK(atom_equal.verdict() == Verdict::Proven);
        const auto expected = take(substitute(expr(test.polynomial, context), take(rule(u, result->variable, context)), context));
        CHECK(ring_equal(result->polynomial, expected, x, context));
        // Coefficients, not samples, certify the exponential identity exp(n*z)=exp(z)^n.
        const auto factorization = take(factor_transcendental(source, x, context));
        CHECK(factorization);
        const auto restored = take(substitute(expected, take(rule(result->variable, result->atom, context)), context));
        CHECK(ring_equal(product(*factorization, context), restored, x, context));
    }
    return 0;
}

static int domains_and_hygiene() {
    Context context;
    const auto x = take(symbol("x", context)), zero = expr("0", context), one = expr("1", context);
    for (const auto text : {"ln(x)*x", "sin(x)/x", "sin(x)^0", "(x-1)*sin(x)/(x-1)"}) {
        const auto source = expr(text, context);
        const auto result = take(factor_transcendental(source, x, context));
        CHECK(result && !result->conditions.empty());
        CHECK(reconstructs(source, *result, x, context));
        CHECK(excludes(result->conditions, x, text[0] == '(' ? one : zero, context));
    }
    const auto logarithm = expr("ln(x)^2-1", context);
    const auto substitution = take(substitution_polynomial(logarithm, x, context));
    CHECK(substitution && excludes(substitution->conditions, x, zero, context));
    const auto source = expr("sin(x)^2+u_local*sin(x)+__algebra_0", context);
    const auto reserved = take(symbol("u_local_", context));
    const auto facts = take(Assumptions::create({{x, Property::Positive}, {reserved, Property::Nonzero, false}}, context));
    Context assumed({}, {}, facts);
    const auto fresh = take(substitution_polynomial(source, x, assumed));
    CHECK(fresh && fresh->variable.symbol_name() != "u_local" && !same_structure(fresh->variable, reserved));
    CHECK(fresh->variable.symbol_name() != "__algebra_0");
    CHECK(take(semantics::query(fresh->variable, Property::Nonzero, assumed)).verdict() == Verdict::Undetermined);
    const auto restored = take(substitute(fresh->polynomial, take(rule(fresh->variable, fresh->atom, assumed)), assumed));
    CHECK(ring_equal(source, restored, x, assumed));
    const auto factored = take(factor_transcendental(logarithm, x, assumed));
    CHECK(factored && factored->conditions.empty());
    CHECK(take(semantics::query(x, Property::Positive, assumed)).verdict() == Verdict::Proven);
    CHECK(take(semantics::query(x, Property::Positive, context)).verdict() == Verdict::Undetermined);
    Context vanished({}, {}, take(Assumptions::create({{x, Property::Nonzero, false}}, context)));
    CHECK(fails(factor_transcendental(logarithm, x, vanished), ErrorCode::Domain));
    CHECK(fails(substitution_polynomial(logarithm, x, vanished), ErrorCode::Domain));
    return 0;
}

static int unsupported_and_failures() {
    Context context;
    const auto x = take(symbol("x", context)), source = expr("sin(x)^2+5*sin(x)+4", context);
    for (const auto text : {"sin(x)^(-1)+sin(x)^2", "sin(x)^(1/2)+sin(x)",
                            "sin(x)+x", "sin(x)+cos(x)", "exp(x)+exp(-x)", "exp(x)+exp(x^2)"})
        CHECK(!take(substitution_polynomial(expr(text, context), x, context)));
    for (const auto &unsupported : {take(approximate(source, 15, context)),
             take(multiply(take(approximate(expr("2", context), 15, context)), source, context)),
             take(infinity(InfinitySign::Positive, context)), take(vector({x}, context))}) {
        CHECK(!take(factor_transcendental(unsupported, x, context)));
        CHECK(!take(substitution_polynomial(unsupported, x, context)));
    }
    CHECK(fails(factor_transcendental(source, expr("1", context), context), ErrorCode::InvalidArgument));
    CHECK(fails(substitution_polynomial(source, expr("1", context), context), ErrorCode::InvalidArgument));
    auto moved = source;
    const auto retained = std::move(moved);
    CHECK(fails(factor_transcendental(moved, x, context), ErrorCode::InvalidArgument));
    CHECK(fails(substitution_polynomial(moved, x, context), ErrorCode::InvalidArgument));
    for (int limit = 0; limit < 4; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_depth = 1;
        if (limit == 3) budget.max_expansion_terms = 0;
        Context factor_context(budget), substitution_context(budget);
        CHECK(fails(factor_transcendental(source, x, factor_context), ErrorCode::ResourceLimit));
        CHECK(fails(substitution_polynomial(source, x, substitution_context), ErrorCode::ResourceLimit));
    }
    for (const auto text : {"exp(1000*x)+exp(x)+1", "x^1000+x+1",
                            "exp(18446744073709551617*x)+exp(x)+1"}) {
        const auto large = expr(text, context);
        Budget budget;
        budget.max_expansion_terms = 32;
        Context limited(budget);
        CHECK(fails(substitution_polynomial(large, x, limited), ErrorCode::ResourceLimit));
    }
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(factor_transcendental(source, x, cancelled), ErrorCode::Cancelled));
    CHECK(fails(substitution_polynomial(source, x, cancelled), ErrorCode::Cancelled));
    bool rejected = false;
    std::thread wrong_thread([&] {
        rejected = fails(factor_transcendental(source, x, context), ErrorCode::WrongThread) &&
            fails(substitution_polynomial(source, x, context), ErrorCode::WrongThread);
    });
    wrong_thread.join();
    CHECK(rejected);
    CHECK(take(factor_transcendental(retained, x, context)));
    return 0;
}

int unit_test_transcendental_factor(int, char **) {
    try {
        return products_and_units() || trig_polynomials() || identities_and_multivariate() || substitutions() ||
               exponential_phases() || domains_and_hygiene() || unsupported_and_failures();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
