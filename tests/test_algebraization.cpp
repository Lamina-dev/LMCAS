#include <lmcas/algebraization.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/multivariate.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::algebra;
using semantics::Property;
using semantics::Verdict;
using Policy = AlgebraizationPolicy;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression parsed(const char *text, Context &context) { return take(parse(text, context)); }
static Algebraization converted(const std::vector<Expression> &expressions,
    const std::vector<Expression> &variables, Policy policy, Context &context) {
    auto result = take(algebraize(expressions, variables, policy, context));
    if (!result) throw Failure{ErrorCode::InternalInvariant, "expected exact scalar algebraization"};
    return std::move(*result);
}
static bool equal(const Expression &a, const Expression &b, Context &context) {
    const auto proof = take(semantics::equivalent(a, b, context));
    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
}
template<class T> static bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}

static int polynomial_atoms() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto source = parsed("x+sin(x)+sin(x)+a", context);
    auto result = converted({source}, {x}, Policy::PolynomialAtoms, context);
    CHECK(result.variables.size() == 3 && result.restoration.size() == 1);
    CHECK(same_structure(result.variables[0], x));
    CHECK(result.variables[2].symbol_name() == "a");
    CHECK(take(multivariate_polynomial(result.expressions[0], result.variables, MonomialOrder::Lex, context)));
    CHECK(same_structure(take(substitute(result.expressions[0], result.restoration, context)), source));

    const auto rational_source = parsed("x/(x-1)", context);
    auto rational = converted({rational_source}, {x}, Policy::PolynomialAtoms, context);
    CHECK(rational.restoration.size() == 1);
    CHECK(take(multivariate_polynomial(rational.expressions[0], rational.variables, MonomialOrder::Lex, context)));
    CHECK(!rational.conditions.empty());
    Context scoped({}, {}, take(Assumptions::create(rational.conditions, context)));
    CHECK(equal(take(substitute(rational.expressions[0], rational.restoration, scoped)), rational_source, scoped));
    const auto hole = parsed("x^0", context);
    auto zero_power = converted({hole}, {x}, Policy::PolynomialAtoms, context);
    CHECK(take(numeric_equal(zero_power.expressions[0], parsed("1", context), context)));
    CHECK(zero_power.conditions.size() == 1 && zero_power.conditions[0].property == Property::Nonzero);
    CHECK(same_structure(zero_power.conditions[0].subject, x));

    for (const auto source_text : {"sqrt(4)+x", "x^(1/2)+x^(-1)", "x^18446744073709551617"}) {
        auto item = converted({parsed(source_text, context)}, {x}, Policy::PolynomialAtoms, context);
        CHECK(take(multivariate_polynomial(item.expressions[0], item.variables, MonomialOrder::Lex, context)));
    }
    return 0;
}

static int dependent_calls() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto independent = parsed("sin(y)+x^2", context);
    auto unchanged = converted({independent}, {x}, Policy::DependentCalls, context);
    CHECK(unchanged.restoration.empty() && same_structure(unchanged.expressions[0], independent));
    CHECK(!take(multivariate_polynomial(unchanged.expressions[0], unchanged.variables, MonomialOrder::Lex, context)));
    const auto nested = parsed("sin(exp(x))", context);
    auto result = converted({nested}, {x}, Policy::DependentCalls, context);
    CHECK(result.restoration.size() == 2);
    CHECK(same_structure(result.restoration[0].right(), nested));
    CHECK(result.restoration[1].right().function() == Function::Exp);
    CHECK(same_structure(result.expressions[0], result.restoration[0].left()));
    CHECK(same_structure(take(substitute(result.expressions[0], result.restoration, context)), nested));

    const auto declaration = take(symbolic_function(std::string_view("f\0a", 3), 1, context));
    const auto other_declaration = take(symbolic_function(std::string_view("f\0b", 3), 1, context));
    const auto a = take(apply(declaration, {x}, context)), b = take(apply(other_declaration, {x}, context));
    auto distinct = converted({a, b, a}, {x}, Policy::DependentCalls, context);
    CHECK(distinct.restoration.size() == 2);
    CHECK(same_structure(distinct.expressions[0], distinct.expressions[2]));
    CHECK(!same_structure(distinct.expressions[0], distinct.expressions[1]));
    CHECK(same_structure(take(substitute(distinct.expressions[1], distinct.restoration, context)), b));
    CHECK(!distinct.conditions.empty());

    Context real_context({}, {}, take(Assumptions::create({{x, Property::Real}}, context)));
    const char *guarded[][2] = {
        {"piecewise(-(1+2*cos(x)),relation(\"lt\",1+2*cos(x),0),1+2*cos(x))", "3"},
        {"piecewise(sin(x),relation(\"lt\",x,-1),cos(x),relation(\"lt\",x,1),exp(x))", "1"}};
    for (const auto &sample : guarded) {
        const auto source = parsed(sample[0], real_context);
        const auto ring = converted({source}, {x}, Policy::DependentCalls, real_context);
        const auto restored = take(substitute(ring.expressions[0], ring.restoration, real_context));
        CHECK(equal(restored, source, real_context));
        const auto at_zero = take(substitute(restored,
            take(rule(x, take(integer(0, real_context)), real_context)), real_context));
        CHECK(equal(at_zero, parsed(sample[1], real_context), real_context));
    }
    return 0;
}

static int fresh_names_and_binders() {
    Context context;
    const auto x = take(symbol("x", context));
    const auto source = parsed("integral(__algebra_0,0,1,1)+sin(x)+__algebra_1", context);
    auto result = converted({source}, {x}, Policy::DependentCalls, context);
    CHECK(result.restoration.size() == 1);
    CHECK(result.restoration[0].left().symbol_name() != "__algebra_0");
    CHECK(result.restoration[0].left().symbol_name() != "__algebra_1");
    CHECK(same_structure(take(substitute(result.expressions[0], result.restoration, context)), source));
    const auto bound = parsed("integral(x,0,1,sin(x))", context);
    auto stopped = converted({bound}, {x}, Policy::DependentCalls, context);
    CHECK(stopped.restoration.empty() && same_structure(stopped.expressions[0], bound));
    auto opaque = converted({bound}, {x}, Policy::PolynomialAtoms, context);
    CHECK(opaque.restoration.size() == 1 && same_structure(opaque.restoration[0].right(), bound));

    const auto nul_name = take(symbol(std::string_view("__algebra_0\0x", 13), context));
    const auto nul_source = take(add(nul_name, parsed("sin(x)", context), context));
    auto nul = converted({nul_source}, {x}, Policy::PolynomialAtoms, context);
    CHECK(nul.variables.size() == 3);
    CHECK(!same_structure(nul.variables[1], nul.variables[2]));
    CHECK(same_structure(take(substitute(nul.expressions[0], nul.restoration, context)), nul_source));

    const auto sine = parsed("sin(x)", context);
    const auto first = converted({sine}, {x}, Policy::DependentCalls, context);
    const auto reserved = first.restoration[0].left();
    Context assumed({}, {}, take(Assumptions::create({{reserved, Property::Nonzero, false}}, context)));
    const auto fresh = converted({sine}, {x}, Policy::DependentCalls, assumed);
    CHECK(!same_structure(fresh.restoration[0].left(), reserved));
    CHECK(take(semantics::query(fresh.restoration[0].left(), Property::Nonzero, assumed)).verdict() ==
          Verdict::Undetermined);
    CHECK(same_structure(take(substitute(fresh.expressions[0], fresh.restoration, assumed)), sine));
    return 0;
}

static int identities_and_rounding() {
    Context context;
    const auto x = take(symbol("x", context)), zero = parsed("0", context);
    for (const auto text : {"sin(x)^2+cos(x)^2+exp(x)*exp(-x)",
                            "exp(x)*exp(-1*x)+cos(x)^2+sin(x)^2"}) {
        auto result = converted({parsed(text, context)}, {x}, Policy::DependentCalls, context);
        CHECK(result.zero_relations.size() == 2);
        Context scoped({}, {}, take(Assumptions::create(result.conditions, context)));
        for (const auto &relation : result.zero_relations) {
            CHECK(take(multivariate_polynomial(relation, result.variables, MonomialOrder::Lex, scoped)));
            CHECK(equal(take(substitute(relation, result.restoration, scoped)), zero, scoped));
        }
    }
    auto unrelated = converted({parsed("sin(x)+cos(2*x)", context)}, {x}, Policy::DependentCalls, context);
    CHECK(unrelated.zero_relations.empty());
    const auto rounded_a = take(approximate(take(apply(Function::Exp, x, context)), 15, context));
    const auto rounded_b = take(approximate(take(apply(Function::Exp, take(negate(x, context)), context)), 15, context));
    const auto rounded_product = take(multiply(rounded_a, rounded_b, context));
    const auto simplified = take(semantics::simplify(rounded_product, context));
    const auto specialized = take(substitute(simplified.expression(),
        {take(rule(x, parsed("13", context), context))}, context));
    const auto numeric = take(approximate(specialized, 15, context));
    CHECK(numeric.precision() == 15);
    CHECK(take(numeric_equal(numeric, parsed("0.999999999999999", context), context)));
    CHECK(!take(algebraize({rounded_product}, {x}, Policy::PolynomialAtoms, context)));
    return 0;
}

static int basis_pipeline() {
    Context context;
    const auto x = take(symbol("x", context));
    for (const auto coefficient : {"a", "sin(x)"}) {
        const auto a = parsed(coefficient, context);
        auto converted = ::converted({take(add(x, a, context)), take(subtract(x, a, context))},
            {x}, Policy::PolynomialAtoms, context);
        auto basis = take(groebner_basis(converted.expressions, converted.variables, MonomialOrder::Lex, context));
        CHECK(basis);
        const auto reduced = take(reduce_basis(*basis, context));
        CHECK(reduced.polynomials().size() == 2);
        bool found_x = false, found_a = false;
        Context scoped({}, {}, take(Assumptions::create(converted.conditions, context)));
        for (const auto &polynomial : reduced.polynomials()) {
            const auto restored = take(substitute(polynomial, converted.restoration, scoped));
            found_x = found_x || equal(restored, x, scoped);
            found_a = found_a || equal(restored, a, scoped);
        }
        CHECK(found_x && found_a);
    }
    return 0;
}

static int boundaries() {
    Context context;
    const auto x = take(symbol("x", context)), source = parsed("sin(exp(x))", context);
    CHECK(fails(algebraize({source}, {x, x}, Policy::DependentCalls, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebraize({source}, {parsed("1", context)}, Policy::PolynomialAtoms, context), ErrorCode::InvalidArgument));
    CHECK(fails(algebraize({source}, {x}, static_cast<Policy>(-1), context), ErrorCode::InvalidArgument));
    CHECK(!take(algebraize({take(import_binary64(3, context))}, {}, Policy::PolynomialAtoms, context)));
    CHECK(!take(algebraize({take(infinity(InfinitySign::Positive, context))}, {}, Policy::PolynomialAtoms, context)));
    CHECK(!take(algebraize({take(matrix(1, 1, {x}, context))}, {x}, Policy::PolynomialAtoms, context)));
    const auto empty = converted({}, {}, Policy::DependentCalls, context);
    CHECK(empty.expressions.empty() && empty.variables.empty() && empty.restoration.empty());
    auto moved = x;
    const auto retained = std::move(moved);
    CHECK(fails(algebraize({moved}, {retained}, Policy::DependentCalls, context), ErrorCode::InvalidArgument));
    Context vanished({}, {}, take(Assumptions::create({{x, Property::Nonzero, false}}, context)));
    for (const auto text : {"x^0", "1/x"})
        CHECK(fails(algebraize({parsed(text, context)}, {x}, Policy::PolynomialAtoms, vanished), ErrorCode::Domain));
    const auto bound = parsed("integral(t,0,1,1)", context);
    Budget repeated_output;
    repeated_output.max_output_nodes = 9;
    Context short_output(repeated_output);
    CHECK(fails(algebraize({bound, bound}, {}, Policy::DependentCalls, short_output), ErrorCode::ResourceLimit));
    repeated_output.max_output_nodes = 10;
    Context exact_output(repeated_output);
    CHECK(take(algebraize({bound, bound}, {}, Policy::DependentCalls, exact_output)));
    for (int limit = 0; limit < 4; ++limit) {
        Budget budget;
        if (limit == 0) budget.max_steps = 0;
        if (limit == 1) budget.max_output_nodes = 1;
        if (limit == 2) budget.max_depth = 1;
        if (limit == 3) budget.max_expansion_terms = 0;
        Context limited(budget);
        CHECK(fails(algebraize({source}, {x}, Policy::DependentCalls, limited), ErrorCode::ResourceLimit));
    }
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(algebraize({source}, {x}, Policy::DependentCalls, cancelled), ErrorCode::Cancelled));
    bool rejected = false;
    std::thread wrong_thread([&] {
        rejected = fails(algebraize({source}, {x}, Policy::DependentCalls, context), ErrorCode::WrongThread);
    });
    wrong_thread.join();
    CHECK(rejected);
    Budget one_term;
    one_term.max_expansion_terms = 1;
    Context small(one_term);
    CHECK(take(algebraize({x}, {x}, Policy::PolynomialAtoms, small)));
    return 0;
}

int main() {
    try {
        return polynomial_atoms() || dependent_calls() || fresh_names_and_binders() ||
               identities_and_rounding() || basis_pipeline() || boundaries();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
