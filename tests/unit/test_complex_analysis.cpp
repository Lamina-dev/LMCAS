#include <lmcas/complex_analysis.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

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

static int residues() {
    Context context;
    const auto z = expr("z", context);
    struct Case { const char *input; const char *center; const char *expected; };
    for (const auto &test : {Case{"1/(z-2)", "2", "1"},
        Case{"1/(z-complex(0,1))", "complex(0,1)", "1"},
        Case{"complex(0,1)/z", "0", "complex(0,1)"},
        Case{"ln(z)/(z-2)", "2", "ln(2)"},
        Case{"sqrt(z)/(z-4)", "4", "2"},
        Case{"1/((z-3)^2*(z-2))", "3", "-1"},
        Case{"1/(z^2*(1-z-z^2))", "0", "1"},
        Case{"z^(-65)", "0", "0"},
        Case{"z/z", "0", "0"}, Case{"z^3", "0", "0"},
        Case{"exp(1/z)", "0", "1"}, Case{"exp(-2/z)", "0", "-2"},
        Case{"exp(1/z^2)", "0", "0"},
        Case{"exp(1/z)/z", "0", "1"}, Case{"exp(1/z^2)/z^2", "0", "0"},
        Case{"exp(1/z^3)/z^2", "0", "0"}, Case{"sin(1/z)/z^2", "0", "0"},
        Case{"exp(complex(0,1)/z)", "0", "complex(0,1)"},
        Case{"exp(1/z^3)/(z^2*(z-1))", "0", "-exp(1)"},
        Case{"exp(1/z^3)/(z^2*(z-1))", "1", "exp(1)"},
        Case{"-z*exp(z^3)/(1-z)", "0", "0"},
        Case{"exp(1/z)^2/(z-1)", "0", "1-exp(2)"},
        Case{"exp(1/z)/(z-complex(0,1))^2", "0", "-exp(complex(0,-1))"},
        Case{"exp(2/(z-3)^2)/((z-3)^2*(z-5))", "3", "-exp(1/2)/4"},
        Case{"(1+z)*exp(1/z)/(z-1)", "0", "3-2*exp(1)"},
        Case{"exp(2/z^2+3/z+1)/(z-1)^2", "0", "7*exp(6)"},
        Case{"exp(1/z^2)/((z-1)*(z-2)^2)", "0", "5*exp(1/4)/4-exp(1)"},
        Case{"z*exp(1/z^2)/(z^2+1)", "0", "1-exp(-1)"},
        Case{"exp(1/z^2)/(z*(z^2-2))", "0", "-exp(1/2)/2"},
        Case{"sin(1/z)", "0", "1"}, Case{"z*exp(1/z)", "0", "1/2"},
        Case{"z^2*sin(2/z)", "0", "-4/3"}, Case{"cos(3/z)/z", "0", "1"},
        Case{"(z-2)^3*exp(2/(z-2)^2)", "2", "2"},
        Case{"sin(1/z^2)", "0", "0"}, Case{"z*cos(1/z^2)", "0", "0"},
        Case{"exp(1/(z-complex(2,3)))", "complex(2,3)", "1"},
        Case{"exp(z)/z^3", "0", "1/2"}, Case{"sin(z)/z^2", "0", "1"}}) {
        auto result = take(residue(expr(test.input, context), z, expr(test.center, context), context));
        CHECK(result);
        CHECK(result->conditions().empty());
        CHECK(equal(result->expression(), expr(test.expected, context), context));
    }
    // Full-germ metadata distinguishes zero residue from an unrecognized germ.
    for (const auto *source : {"ln(z)", "sqrt(z)", "abs(z)", "exp(1/z)/(1-sin(z))", "exp(1/z+z)/(1-z)"})
        CHECK(!take(residue(expr(source, context), z, expr("0", context), context)));
    const auto a = expr("a", context);
    const auto c = expr("c", context);
    auto moving = take(residue(expr("exp(1/(z-c)^2)/((z-c)^2*(z-a))", context), z, c, context));
    CHECK(moving && moving->kind() == semantics::ResultKind::Conditional);
    const auto collision = take(rule(a, c, context));
    const auto separate = take(rule(a, expr("c+2", context), context));
    bool excluded = false;
    for (const auto &condition : moving->conditions()) {
        auto bound = take(semantics::substitute(condition, collision, context));
        bound.subject = normal(bound.subject, context);
        excluded |= take(semantics::query(bound, context)).verdict() == Verdict::Disproven;
        bound = take(semantics::substitute(condition, separate, context));
        bound.subject = normal(bound.subject, context);
        CHECK(take(semantics::query(bound, context)).verdict() == Verdict::Proven);
    }
    CHECK(excluded);
    CHECK(equal(take(substitute(moving->expression(), separate, context)), expr("-exp(1/4)/4", context), context));
    auto sheets = take(residue(expr("exp(1/z^2)/(z*(z^2-a))", context), z, expr("0", context), context));
    CHECK(sheets && sheets->kind() == semantics::ResultKind::Conditional);
    const auto four = take(rule(a, expr("4", context), context));
    CHECK(equal(take(substitute(sheets->expression(), four, context)), expr("-exp(1/4)/4", context), context));
    const auto symbolic_center = expr("1/a", context);
    const auto input = take(apply(Function::Exp, take(divide(expr("1", context),
        take(subtract(z, symbolic_center, context)), context)), context));
    auto conditional = take(residue(input, z, symbolic_center, context));
    CHECK(conditional && !conditional->conditions().empty());
    CHECK(equal(conditional->expression(), expr("1", context), context));
    for (const auto &condition : conditional->conditions()) {
        const auto subject = normal(take(substitute(condition.subject,
            take(rule(a, expr("2", context), context)), context)), context);
        CHECK(take(semantics::query(subject, condition.property, context)).verdict() ==
            (condition.truth ? Verdict::Proven : Verdict::Disproven));
    }
    return 0;
}

static int cauchy_formulas() {
    Context context;
    const auto z = expr("z", context), zero = expr("0", context);
    struct Case { const char *input; const char *center; std::size_t order; const char *expected; };
    for (const auto &test : {Case{"1", "0", 1, "complex(0,2)*acos(-1)"},
        Case{"z^3", "2", 3, "complex(0,12)*acos(-1)"},
        Case{"exp(z)", "0", 3, "complex(0,1)*acos(-1)"},
        Case{"sin(z)", "0", 2, "complex(0,2)*acos(-1)"},
        Case{"z^65", "0", 66, "complex(0,2)*acos(-1)"},
        Case{"z", "complex(0,1)", 1, "-2*acos(-1)"}}) {
        auto result = take(cauchy_integral(expr(test.input, context), z,
            expr(test.center, context), test.order, context));
        CHECK(result && result->conditions().empty());
        CHECK(equal(result->expression(), expr(test.expected, context), context));
    }
    for (const auto *source : {"1/z", "z/z", "exp(1/z)"}) {
        const auto result = cauchy_integral(expr(source, context), z, zero, 1, context);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    // A principal logarithm has no holomorphic neighborhood across its cut.
    CHECK(!take(cauchy_integral(expr("ln(z)", context), z, expr("-1", context), 1, context)));
    return 0;
}

static int circle_integrals() {
    Context context;
    const auto z = expr("z", context), center = expr("1", context);
    const auto value = expr("1/((z-1)^2*(z-4))", context);
    const auto inside = take(circle_integral(value, z, center, expr("2", context), context));
    CHECK(inside && inside->conditions().empty());
    CHECK(equal(inside->expression(), expr("complex(0,-2/9)*pi", context), context));
    const auto both = take(circle_integral(value, z, center, expr("4", context), context));
    CHECK(both && equal(both->expression(), expr("0", context), context));
    const auto boundary = circle_integral(value, z, center, expr("3", context), context);
    CHECK(!boundary && boundary.error().code == ErrorCode::Domain);
    CHECK(!take(circle_integral(value, z, center, expr("r", context), context)));
    return 0;
}

static int holomorphy() {
    Context context;
    const auto z = expr("z", context), w = expr("w", context);
    for (const auto *source : {"z", "z*z+3*z-2", "sin(z)", "exp(z)", "sin(w)", "z^2+exp(z)",
        "complex(real_part(z),imag_part(z))", "real_part(z)+complex(0,1)*imag_part(z)",
        "2*real_part(z)-conjugate(z)", "conjugate(conjugate(z))",
        "conjugate(z)*conjugate(z)-conjugate(z^2)", "abs(z)^2-z*conjugate(z)",
        "abs(z+1)^2-(z+1)*conjugate(z+1)", "conjugate(exp(conjugate(z)))"}) {
        auto result = take(is_analytic(expr(source, context), z, context));
        CHECK(result.verdict() == Verdict::Proven);
        CHECK(result.conditions().empty());
    }
    const auto rational = take(is_analytic(expr("1/z", context), z, context));
    CHECK(rational.verdict() == Verdict::Proven && !rational.conditions().empty());
    bool excludes_zero = false;
    for (const auto &condition : rational.conditions()) {
        auto replaced = substitute(condition.subject, take(rule(z, expr("0", context), context)), context);
        if (!replaced) {
            CHECK(replaced.error().code == ErrorCode::Domain);
            excludes_zero = true;
        } else {
            const auto proof = semantics::query(replaced.value(), condition.property, context);
            excludes_zero = excludes_zero || (!proof && proof.error().code == ErrorCode::Domain) ||
                (proof && proof.value().verdict() == Verdict::Disproven && condition.truth);
        }
    }
    CHECK(excludes_zero);
    const auto logarithm = take(is_analytic(expr("ln(z)", context), z, context));
    CHECK(logarithm.verdict() == Verdict::Proven);
    bool interior = false;
    for (const auto &condition : logarithm.conditions())
        interior = interior || condition.property == Property::PrincipalLogInterior;
    CHECK(interior);
    const auto punctured = take(is_analytic(expr("conjugate(z)/conjugate(z)", context), z, context));
    CHECK(punctured.verdict() == Verdict::Proven && !punctured.conditions().empty());
    const auto cut = take(is_analytic(expr("conjugate(ln(conjugate(z)))", context), z, context));
    CHECK(cut.verdict() == Verdict::Proven);
    interior = false;
    for (const auto &condition : cut.conditions()) {
        interior |= condition.property == Property::PrincipalLogInterior;
        for (const auto &name : take(free_variables(condition.subject, context)))
            CHECK(same_structure(name, z));
    }
    CHECK(interior);
    for (const auto *source : {"abs(z)^2", "z*conjugate(z)", "2*real_part(z)+conjugate(z)"})
        CHECK(take(is_analytic(expr(source, context), z, context)).verdict() == Verdict::Disproven);
    CHECK(take(is_analytic(expr("w*conjugate(z)", context), z, context)).verdict() == Verdict::Undetermined);
    CHECK(take(is_analytic(expr("complex(z,1)", context), z, context)).verdict() == Verdict::Undetermined);
    CHECK(take(is_analytic(expr("conjugate(z)+call(\"f\",1,z)", context), z, context)).verdict() ==
        Verdict::Undetermined);
    CHECK(take(is_analytic(expr("abs(z)", context), z, context)).verdict() == Verdict::Disproven);
    for (const auto function : {Function::Conjugate, Function::RealPart, Function::ImagPart, Function::Arg}) {
        const auto result = take(is_analytic(take(apply(function, z, context)), z, context));
        CHECK(result.verdict() == Verdict::Disproven);
    }
    const auto f = take(symbolic_function("f", 1, context));
    CHECK(take(is_analytic(take(apply(f, {z}, context)), z, context)).verdict() == Verdict::Undetermined);
    CHECK(take(is_analytic(take(apply(f, {w}, context)), z, context)).verdict() == Verdict::Proven);
    // The integration variable shadows the differentiation variable.
    const auto bound = take(integral(take(apply(f, {z}, context)), {z, expr("0", context), expr("1", context)}, context));
    CHECK(take(is_analytic(bound, z, context)).verdict() == Verdict::Proven);
    // A free symbol bearing an old synthetic-coordinate name must stay free.
    const auto collision = expr("z*z+z_re*z+z_im", context);
    CHECK(take(is_analytic(collision, z, context)).verdict() == Verdict::Proven);
    const auto real = take(Assumptions::create({{z, Property::Real}}, context));
    Context real_context({}, {}, real);
    CHECK(take(is_analytic(expr("abs(z)", context), z, real_context)).verdict() == Verdict::Disproven);
    return 0;
}

static int precision_and_contracts() {
    Context context;
    const auto z = expr("z", context), zero = expr("0", context), one = expr("1", context);
    for (const auto precision : {15, 100}) {
        const auto coefficient = take(approximate(expr("1/3", context), precision, context));
        auto constant = take(is_analytic(coefficient, z, context));
        CHECK(constant.verdict() == Verdict::Proven);
        const auto rounded = take(multiply(coefficient, z, context));
        CHECK(take(is_analytic(rounded, z, context)).verdict() == Verdict::Undetermined);
        CHECK(!take(residue(rounded, z, zero, context)));
        CHECK(take(is_analytic(take(round_result(z, precision, context)), z, context)).verdict() == Verdict::Undetermined);
    }
    const auto normalized = take(semantics::simplify(expr("z+z", context), context));
    CHECK(equal(normalized.expression(), expr("2*z", context), context));
    const auto cut = expr("ln(-1)", context);
    CHECK(equal(take(semantics::simplify(cut, context)).expression(), cut, context));
    auto bad_order = cauchy_integral(one, z, zero, 0, context);
    CHECK(!bad_order && bad_order.error().code == ErrorCode::InvalidArgument);
    auto bad_variable = residue(one, one, zero, context);
    CHECK(!bad_variable && bad_variable.error().code == ErrorCode::InvalidArgument);
    auto dependent_center = residue(one, z, z, context);
    CHECK(!dependent_center && dependent_center.error().code == ErrorCode::InvalidArgument);
    auto shape = is_analytic(take(vector({one}, context)), z, context);
    CHECK(!shape && shape.error().code == ErrorCode::InvalidArgument);
    auto moved = one;
    const auto keep = std::move(moved);
    auto invalid = real_part(moved, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(equal(keep, one, context));
    Context stopped;
    stopped.cancel();
    auto cancelled = residue(one, z, zero, stopped);
    CHECK(!cancelled && cancelled.error().code == ErrorCode::Cancelled);
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    auto exhausted = is_analytic(one, z, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {};
    budget.max_output_nodes = 0;
    Context output_limited(budget);
    auto output = semantics::simplify(one, output_limited);
    CHECK(!output && output.error().code == ErrorCode::ResourceLimit);
    return 0;
}

int unit_test_complex_analysis(int, char **) {
    try {
        return residues() || cauchy_formulas() || circle_integrals() || holomorphy() || precision_and_contracts();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "complex analysis failure: %s\n", failure.message);
        return 1;
    }
}
