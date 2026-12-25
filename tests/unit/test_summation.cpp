#include <lmcas/summation.hpp>
#include <lmcas/text.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/functions.hpp>

#include <cstdio>

#include "support/check_status.hpp"
#include "support/equivalence.hpp"

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;
using semantics::ResultKind;
using test::equal;
using test::expr;
using test::take;

static Budget budget() { Budget value; value.max_steps = 20'000'000; return value; }
static semantics::Result evaluate(const Expression &value, Context &context) {
    return take(value.kind() == ExpressionKind::Summation ? analysis::sum(value, context) :
        analysis::product(value, context));
}

static int finite_values() {
    struct Sample { const char *input; const char *expected; };
    const Sample samples[] = {
        {"sum(k,1,5,3)", "15"}, {"sum(k,1,10,k)", "55"},
        {"sum(k,1,5,k^2)", "55"}, {"sum(k,1,4,k^3)", "100"},
        {"sum(k,0,3,2^k)", "15"}, {"sum(k,0,9,(-1)^k)", "0"},
        {"sum(k,-2,1,3*(-1/2)^k)", "15/2"},
        {"sum(k,2,5,3/2^k)", "45/32"},
        {"sum(k,1,5,0^k)", "0"},
        {"sum(k,0,9,k*factorial(k))", "3628799"},
        {"sum(k,0,5,(4*k^2+6*k+1)*factorial(2*k))", "479001599"},
        {"sum(k,0,9,(2*k+1)/(k^2+1)/((k+1)^2+1)+k*factorial(k))", "3628800-1/101"},
        {"sum(k,1,1000000,4*1^k)", "4000000"},
        {"sum(k,-3,2,k)", "-3"}, {"sum(k,5,3,1/k)", "0"},
        {"sum(k,1,5,complex(0,1)*k)", "complex(0,15)"},
        {"sum(k,999999999999999999999999999999,1000000000000000000000000000000,k)",
         "1999999999999999999999999999999"},
        {"product(k,1,5,k)", "120"}, {"product(k,1,4,k+2)", "360"},
        {"sum(t,1,1000000,(2*t+1)/((t^2+1)*((t+1)^2+1)))", "1/2-1/1000002000002"},
        {"product(j,1,1000000,((j+1)^2+1)/(j^2+1))", "500001000001"},
        {"product(k,1,1000000,(k-2)/k)", "0"},
        {"product(k,1,3,((k-4)/(k-4))*((k+1)^2+1)/(k^2+1))", "17/2"},
        {"product(k,5,3,1/k)", "1"}, {"product(k,1,4,complex(0,1))", "1"},
        {"sum(k,3,2,1/0)", "0"}, {"product(k,3,2,1/0)", "1"},
        {"sum(k,1,0,0^0)", "0"}, {"product(k,1,0,0^0)", "1"},
        {"sum(k,1,0,sum(j,0,0,1/j))", "0"},
        {"product(k,1,0,sum(j,0,0,1/j))", "1"}
    };
    for (const auto &sample : samples) {
        Context context(budget());
        const auto graph = expr(sample.input, context);
        const auto result = evaluate(graph, context);
        CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
        CHECK(equal(result.expression(), expr(sample.expected, context), context));
        const auto simplified = take(semantics::simplify(graph, context));
        CHECK(equal(simplified.expression(), expr(sample.expected, context), context));
    }
    return 0;
}

static int infinite_values() {
    struct Sample { const char *input; const char *expected; };
    const Sample samples[]{
        {"sum(k,0,infinity(1),(1/2)^k)", "2"},
        {"sum(k,-2,infinity(1),3*(-1/2)^k)", "8"},
        {"sum(k,2,infinity(1),3/2^k)", "3/2"},
        {"sum(k,0,infinity(1),(k^2+2)/2^k)", "10"},
        {"sum(k,infinity(-1),0,k*2^k)", "-2"},
        {"sum(k,1,infinity(1),(-1)^k/k)", "-ln(2)"},
        {"sum(k,1,infinity(1),1/(k*(k+1)*(k+2)))", "1/4"},
        {"sum(k,1,infinity(1),1/k^2-1/(k+2)^2)", "5/4"},
        {"sum(j,0,infinity(1),j/(j^2+1)^2-(j+3)/((j+3)^2+1)^2)", "33/100"},
        {"sum(j,1,infinity(1),1/(j^2-2)-1/((j+2)^2-2))", "-1/2"},
        {"sum(t,infinity(-1),0,1/(t^2+1)-1/((t-1)^2+1))", "1"},
        {"product(k,2,infinity(1),1-1/k^2)", "1/2"},
        {"product(k,infinity(-1),-2,1-1/k^2)", "1/2"},
        {"sum(k,0,infinity(1),(-2)^(-2*k-1))", "-2/3"},
        {"sum(k,0,infinity(1),complex(1/2,1/2)^k)", "complex(1,1)"},
        {"sum(k,infinity(-1),2,2^k)", "8"},
        {"sum(k,1,infinity(1),0^k)", "0"},
        {"sum(k,1,infinity(1),1/k^2)", "acos(-1)^2/6"},
        {"sum(k,1,infinity(1),1/k^3)", "zeta(3)"},
        {"sum(k,2,infinity(1),3*k^(-4))", "3*(acos(-1)^4/90-1)"},
        {"sum(k,1,infinity(1),1/k^6)", "acos(-1)^6/945"}
    };
    for (const auto &sample : samples) {
        Context context(budget());
        const auto graph = expr(sample.input, context);
        const auto result = evaluate(graph, context);
        CHECK(result.kind() == ResultKind::Value && result.conditions().empty());
        const auto expected = expr(sample.expected, context);
        if (expected.number_properties()) CHECK(result.expression().number_properties());
        CHECK(equal(result.expression(), expected, context));
        CHECK(equal(take(semantics::simplify(graph, context)).expression(), result.expression(), context));
    }
    Context context(budget());
    for (const char *source : {"sum(k,1,infinity(1),(-1)^k)", "sum(k,0,infinity(1),2^k)",
             "sum(k,infinity(-1),0,(1/2)^k)",
             "sum(k,1,infinity(1),1/((k-2)/(k-2)*k*(k+1)))",
             "product(k,1,infinity(1),((k+1)^2+1)/(k^2+1))",
             "product(k,1,infinity(1),(k-1)/(k-2))",
             "product(k,0,infinity(1),(1/2)^k)"}) {
        const auto graph = expr(source, context);
        const auto result = evaluate(graph, context);
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), graph));
    }
    const auto undefined = analysis::sum(expr("sum(k,0,infinity(1),0^k)", context), context);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    const auto parameter = evaluate(expr("sum(k,0,infinity(1),q^k)", context), context);
    CHECK(parameter.kind() == ResultKind::Conditional);
    for (const char *source : {"0", "1", "-1", "2", "1/2"}) {
        const auto replacement = take(rule(expr("q", context), expr(source, context), context));
        bool satisfied = true;
        for (const auto &condition : parameter.conditions()) {
            auto specialized = take(semantics::substitute(condition, replacement, context));
            const auto subject = take(semantics::simplify(specialized.subject, context));
            CHECK(subject.kind() == ResultKind::Value && subject.conditions().empty());
            specialized.subject = subject.expression();
            const auto proof = take(semantics::query(specialized, context));
            CHECK(proof.verdict() != Verdict::Undetermined);
            if (proof.verdict() == Verdict::Disproven) satisfied = false;
        }
        if (std::string_view(source) == "1/2") {
            CHECK(satisfied);
            CHECK(equal(take(substitute(parameter.expression(), replacement, context)), expr("2", context), context));
        } else CHECK(!satisfied);
    }
    return 0;
}

static int symbolic_ranges() {
    Context context(budget());
    const auto n = expr("n", context), k = expr("k", context);
    const auto linear = evaluate(expr("sum(k,1,n,k)", context), context);
    CHECK(linear.kind() == ResultKind::Conditional);
    bool integer_bound = false;
    for (const auto &condition : linear.conditions())
        if (condition.property == Property::Integer && same_structure(condition.subject, n)) integer_bound = true;
    CHECK(integer_bound);
    for (const auto value : {-3, 0, 1, 10}) {
        const auto specialized = take(substitute(linear.expression(),
            take(rule(n, take(integer(value, context)), context)), context));
        const auto expected = take(integer(value > 0 ? value * (value + 1) / 2 : 0, context));
        CHECK(equal(take(semantics::simplify(specialized, context)).expression(), expected, context));
    }
    const auto geometric = evaluate(expr("sum(k,1,n,3/(-2)^k)", context), context);
    CHECK(geometric.kind() == ResultKind::Conditional);
    for (const auto value : {0, 4}) {
        const auto specialized = take(substitute(geometric.expression(),
            take(rule(n, take(integer(value, context)), context)), context));
        CHECK(equal(take(semantics::simplify(specialized, context)).expression(),
            expr(value ? "-15/16" : "0", context), context));
    }
    for (const auto *source : {"sum(k,1,n,sin(k))", "product(k,1,n,sin(k))", "sum(k,1,infinity(1),1/k)"}) {
        const auto graph = expr(source, context);
        const auto result = evaluate(graph, context);
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), graph));
    }
    const auto weighted = evaluate(expr("sum(k,1,n,k^2*r^k)", context), context);
    CHECK(weighted.kind() == ResultKind::Conditional);
    const auto four = take(substitute(weighted.expression(), take(rule(n, expr("4", context), context)), context));
    for (const auto &[ratio, expected] : {std::pair{0, 0}, std::pair{1, 30}, std::pair{-1, 10}, std::pair{2, 346}}) {
        const auto value = take(substitute(four, take(rule(expr("r", context), take(integer(ratio, context)), context)), context));
        CHECK(equal(take(semantics::simplify(value, context)).expression(), take(integer(expected, context)), context));
    }
    const auto reflected = evaluate(expr("sum(k,infinity(-1),-1,k^3*2^k)", context), context);
    CHECK(reflected.kind() == ResultKind::Value && equal(reflected.expression(), expr("-26", context), context));
    const auto product = evaluate(expr("product(k,3,n,1-4/k^2)", context), context);
    CHECK(product.kind() == ResultKind::Conditional);
    for (const auto value : {1, 5}) {
        const auto specialized = take(substitute(product.expression(),
            take(rule(n, take(integer(value, context)), context)), context));
        CHECK(equal(take(semantics::simplify(specialized, context)).expression(),
            expr(value == 1 ? "1" : "7/20", context), context));
    }
    const auto quadratic = expr("sum(k,1,n,k^2)", context);
    const auto formula = evaluate(quadratic, context);
    CHECK(formula.kind() == ResultKind::Conditional && formula.conditions().size() == 1);
    CHECK(formula.conditions()[0].property == Property::Integer);
    for (const auto value : {-1, 5}) {
        const auto specialized = take(substitute(formula.expression(),
            take(rule(n, take(integer(value, context)), context)), context));
        CHECK(equal(take(semantics::simplify(specialized, context)).expression(),
            expr(value < 0 ? "0" : "55", context), context));
    }
    const auto bound = take(substitute(quadratic, take(rule(n, expr("5", context), context)), context));
    CHECK(equal(evaluate(bound, context).expression(), expr("55", context), context));
    CHECK(take(semantics::query(k, Property::Integer, context)).verdict() == Verdict::Undetermined);
    return 0;
}

static int rational_ranges() {
    Context context(budget());
    const auto n = expr("n", context);
    struct Sample { const char *input; const char *at_one; const char *at_three; };
    const Sample samples[] = {
        {"sum(j,n,2,j^2+1/(j^2+1)-1/((j+1)^2+1))", "27/5", "0"},
        {"product(j,n,2,((j+1)^2+1)/(j^2+1))", "5", "1"},
        {"product(j,1,n,2*(j^2+1)/((j+1)^2+1))", "4/5", "16/17"},
        {"product(j,1,n,(j-2)/j)", "-1", "0"}
    };
    for (const auto &sample : samples) {
        const auto result = evaluate(expr(sample.input, context), context);
        CHECK(result.kind() == ResultKind::Conditional);
        for (const auto index : {1, 3}) {
            const auto replacement = take(rule(n, take(integer(index, context)), context));
            const auto specialized = take(substitute(result.expression(), replacement, context));
            CHECK(equal(take(semantics::simplify(specialized, context)).expression(),
                expr(index == 1 ? sample.at_one : sample.at_three, context), context));
        }
    }
    for (const auto *source : {"sum(j,1,n,1/(j^2+1)-2/((j+1)^2+1))",
             "product(j,1,n,(j^2+1)/(j^2+2))",
             "product(j,1,n,((j-2)/(j-2))*((j+1)^2+1)/(j^2+1))"}) {
        const auto graph = expr(source, context);
        const auto result = evaluate(graph, context);
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), graph));
    }
    const auto hole = analysis::product(expr("product(j,1,3,(j-1)/(j-2))", context), context);
    CHECK(!hole && hole.error().code == ErrorCode::Domain);
    return 0;
}

static int creative_telescoping() {
    Context context(budget());
    const auto n = expr("n", context), k = expr("k", context);
    const auto pair = take(analysis::zeilberger(expr("binomial(n,k)^3", context), k, n, context));
    CHECK(pair && pair->coefficients.size() == 3);
    const auto row = take(rule(n, expr("3", context), context));
    const auto at_three = [&](const Expression &value) {
        return take(semantics::simplify(take(substitute(value, row, context)), context)).expression();
    };
    // Franel recurrence at n=3, and the unsummed identity at k=1.
    const auto a = at_three(pair->coefficients[0]), b = at_three(pair->coefficients[1]);
    const auto c = at_three(pair->coefficients[2]);
    CHECK(!equal(c, expr("0", context), context));
    CHECK(equal(take(divide(a, c, context)), expr("-128/25", context), context));
    CHECK(equal(take(divide(b, c, context)), expr("-142/25", context), context));
    const auto certificate = at_three(pair->certificate);
    const auto left = take(substitute(certificate, take(rule(k, expr("1", context), context)), context));
    const auto right = take(substitute(certificate, take(rule(k, expr("2", context), context)), context));
    auto difference = take(subtract(right, left, context));
    CHECK(equal(take(divide(difference, c, context)), expr("(-128*27-142*64+25*125)/(25*27)", context), context));

    struct Sample { const char *input; const char *values[5]; };
    const Sample samples[] = {
        {"sum(k,0,n,k*factorial(k)+1/((k+1)*(k+2)))", {"1/2", "5/3", "23/4", "119/5", "5039+7/8"}},
        {"sum(k,0,n,(2*k+1)*2^k*factorial(k))", {"1", "7", "47", "383", "645119"}},
        {"sum(k,0,n,(-1)^k*binomial(n,k)^2)", {"1", "0", "-2", "0", "-20"}},
        {"sum(k,0,n,4^k*binomial(n,2*k))", {"1", "1", "5", "13", "365"}},
        {"sum(k,1,n,binomial(n,k)^2)", {"0", "1", "5", "19", "923"}},
        {"sum(k,0,n-1,binomial(n-1,k)^2)", {"0", "1", "2", "6", "252"}},
        {"sum(k,0,n,(n-2)*binomial(n,k))", {"-2", "-2", "0", "8", "256"}},
        {"sum(k,0,n,(k^2+1)*binomial(n,k))", {"1", "3", "10", "32", "736"}},
        {"sum(k,0,n,(k^3+1)*binomial(2,k)*binomial(3,n-k))", {"1", "7", "24", "40", "0"}},
        {"sum(k,0,n,k*(k-1)*binomial(n,k)^2)", {"0", "0", "2", "24", "6300"}},
        {"sum(k,0,n,(k^3+1)*(-1)^k*binomial(n,k))", {"1", "-1", "6", "-6", "0"}}
    };
    for (const auto &sample : samples) {
        const auto result = evaluate(expr(sample.input, context), context);
        CHECK(result.kind() == ResultKind::Conditional);
        int i = 0;
        for (const auto index : {0, 1, 2, 3, 6}) {
            auto replacement = take(rule(n, take(integer(index, context)), context));
            auto value = take(substitute(result.expression(), replacement, context));
            CHECK(equal(take(semantics::simplify(value, context)).expression(), expr(sample.values[i++], context), context));
        }
    }
    const auto convolution = evaluate(expr("sum(k,0,n,(k^3+1)*binomial(a,k)*binomial(b,n-k))", context), context);
    CHECK(convolution.kind() == ResultKind::Conditional);
    for (const auto index : {-1, 0, 3, 6}) {
        const std::vector<Rule> values{take(rule(n, take(integer(index, context)), context)),
            take(rule(expr("a", context), expr("2", context), context)),
            take(rule(expr("b", context), expr("3", context), context))};
        const auto value = take(substitute(convolution.expression(), values, context));
        const auto expected = take(integer(index == 3 ? 40 : index == 0 ? 1 : 0, context));
        CHECK(equal(take(semantics::simplify(value, context)).expression(), expected, context));
    }
    for (const auto *input : {"sum(k,0,n,binomial(n,k)/binomial(n,2*k))",
                              "sum(k,0,n,binomial(n,k)*(k-2)/(k-2))"}) {
        const auto graph = expr(input, context);
        const auto result = evaluate(graph, context);
        CHECK(result.kind() == ResultKind::Unevaluated && same_structure(result.expression(), graph));
    }
    return 0;
}

static int lexical_scope_and_encoding() {
    Context context(budget());
    const auto k = expr("k", context), x = expr("x", context);
    const auto graph = expr("sum(k,k,2,k)", context);
    CHECK(graph.binding_scope() && graph.binding_scope()->domain == BindingDomain::Integer);
    const auto free = take(free_variables(graph, context));
    CHECK(free.size() == 1 && same_structure(free.front(), k));
    const auto bound = take(substitute(graph, take(rule(k, expr("1", context), context)), context));
    CHECK(equal(evaluate(bound, context).expression(), expr("3", context), context));

    for (const auto *source : {"sum(k,1,2,x+k)", "product(k,1,2,x+k)"}) {
        const auto original = expr(source, context);
        const auto captured = take(substitute(original, take(rule(x, k, context)), context));
        CHECK(captured.binding_scope()->variable != "k");
        const auto variables = take(free_variables(captured, context));
        CHECK(variables.size() == 1 && same_structure(variables.front(), k));
        CHECK(same_structure(captured, take(decode(take(encode(captured, context)), context))));
        CHECK(same_structure(captured, take(parse(take(display(captured, context)), context))));
        const auto specialized = take(substitute(captured, take(rule(k, expr("10", context), context)), context));
        CHECK(equal(evaluate(specialized, context).expression(),
            expr(original.kind() == ExpressionKind::Summation ? "23" : "132", context), context));
    }
    const auto assumptions = take(Assumptions::create({{k, Property::Nonzero, false}}, context));
    Context shadowed(budget(), {}, assumptions);
    const auto local = expr("sum(k,1,2,k/k)", shadowed);
    CHECK(equal(evaluate(local, shadowed).expression(), expr("2", shadowed), shadowed));
    CHECK(shadowed.assumptions() == assumptions.get());
    return 0;
}

static int stored_precision() {
    Context context(budget());
    const auto k = expr("k", context), one = expr("1", context);
    const auto coefficient = take(approximate(expr("0.14", context), 2, context));
    const auto sum = take(analysis::sum(coefficient, {k, one, expr("11", context)}, context));
    CHECK(take(numeric_equal(sum.expression(), expr("1.4", context), context)));
    const auto infinite = take(analysis::sum(take(power(coefficient, k, context)),
        {k, one, expr("infinity(1)", context)}, context));
    CHECK(infinite.kind() == ResultKind::Unevaluated);
    CHECK(sum.expression().precision() == 2);
    const auto product = take(analysis::product(coefficient, {k, one, expr("3", context)}, context));
    CHECK(take(numeric_equal(product.expression(), expr("0.0028", context), context)));
    CHECK(product.expression().precision() == 2);
    const auto imported = take(import_binary64(0.1, context));
    const auto singleton = take(analysis::sum(imported, {k, one, one}, context));
    CHECK(same_structure(singleton.expression(), imported));
    const auto bad_upper = take(import_binary64(1.000000000000001, context));
    const auto rejected = analysis::sum(k, {k, one, bad_upper}, context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    return 0;
}

static int failures_and_recovery() {
    Context setup(budget());
    const auto graph = expr("sum(k,1,n,sin(k))", setup);
    const auto invalid = analysis::sum(expr("2", setup), setup);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    const auto undefined = analysis::sum(expr("sum(k,0,0,1/k)", setup), setup);
    CHECK(!undefined && undefined.error().code == ErrorCode::Domain);
    for (const auto *source : {"sum(k,0,0,1/0)", "product(k,0,0,0^0)"}) {
        const auto value = expr(source, setup);
        const auto result = value.kind() == ExpressionKind::Summation ?
            analysis::sum(value, setup) : analysis::product(value, setup);
        CHECK(!result && result.error().code == ErrorCode::Domain);
    }
    Context cancelled;
    cancelled.cancel();
    const auto interrupted = analysis::sum(graph, cancelled);
    CHECK(!interrupted && interrupted.error().code == ErrorCode::Cancelled);
    auto limits = budget();
    limits.max_steps = 100;
    Context exhausted(limits);
    const auto stopped = analysis::sum(expr("sum(k,1,1000000,sin(k))", setup), exhausted);
    CHECK(!stopped && stopped.error().code == ErrorCode::ResourceLimit);
    limits = budget();
    limits.max_expansion_terms = 2;
    Context short_series(limits);
    const auto zeta = analysis::sum(expr("sum(k,1,infinity(1),1/k^6)", setup), short_series);
    CHECK(!zeta && zeta.error().code == ErrorCode::ResourceLimit);
    limits = budget();
    limits.max_output_nodes = 1;
    Context output(limits);
    const auto oversized = analysis::sum(graph, output);
    CHECK(!oversized && oversized.error().code == ErrorCode::ResourceLimit);
    CHECK(take(numeric_equal(take(add(expr("1", setup), expr("1", setup), output)), expr("2", setup), output)));
    return 0;
}

int unit_test_summation(int, char **) {
    try {
        CHECK(finite_values() == 0);
        CHECK(infinite_values() == 0);
        CHECK(symbolic_ranges() == 0);
        CHECK(rational_ranges() == 0);
        CHECK(creative_telescoping() == 0);
        CHECK(lexical_scope_and_encoding() == 0);
        CHECK(stored_precision() == 0);
        CHECK(failures_and_recovery() == 0);
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
