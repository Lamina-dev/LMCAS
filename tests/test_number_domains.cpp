#include <lmcas/sets.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/text.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/quantity.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/tensor.hpp>

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using semantics::Property;
using semantics::Verdict;

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression expr(const char *source, Context &context) { return take(parse(source, context)); }
static Expression domain(NumberDomain value, Context &context) { return take(sets::number_domain(value, context)); }
static Verdict member(const Expression &set, const Expression &value, Context &context) {
    auto proof = take(sets::contains(set, value, context));
    if (!proof.conditions().empty())
        throw Failure{ErrorCode::InternalInvariant, "unexpected conditional membership"};
    return proof.verdict();
}
static std::string frame(const std::string &value) { return std::to_string(value.size()) + ':' + value; }
static Expression stored(const char *payload, std::int64_t precision, Context &context) {
    const auto number = "N1A" + frame(std::to_string(precision)) + frame(payload);
    return take(decode("LMCAS-GRAPH/1;" + frame("1") + frame(frame("N") + frame(number)) + frame("0"), context));
}
static std::string next_frame(const std::string &text, std::size_t &offset) {
    const auto colon = text.find(':', offset);
    const auto size = static_cast<std::size_t>(std::stoull(text.substr(offset, colon - offset)));
    auto result = text.substr(colon + 1, size);
    offset = colon + 1 + size;
    return result;
}
static Expression replace_leaf(const Expression &value, const Expression &replacement, Context &context) {
    auto encoded = take(encode(value, context));
    const auto leaf = take(encode(replacement, context));
    std::size_t source = encoded.find(';') + 1, target = leaf.find(';') + 1;
    (void)next_frame(encoded, source);
    (void)next_frame(leaf, target);
    const auto begin = source;
    (void)next_frame(encoded, source);
    encoded.replace(begin, source - begin, frame(next_frame(leaf, target)));
    return take(decode(encoded, context));
}

static int hierarchy_and_codec() {
    Context context;
    const std::array<NumberDomain, 6> kinds{NumberDomain::Integers, NumberDomain::Rationals,
        NumberDomain::Reals, NumberDomain::Complexes, NumberDomain::NumericExpressions, NumberDomain::Expressions};
    const std::array<const char *, 6> names{"Z", "Q", "R", "C", "Num", "Expr"};
    std::vector<Expression> domains;
    for (std::size_t i = 0; i < kinds.size(); ++i) {
        auto value = domain(kinds[i], context);
        CHECK(value.kind() == ExpressionKind::NumberDomain);
        CHECK(value.shape().value().kind == ShapeKind::Set && value.child_count() == 0 && value.precision() == 0);
        CHECK(value.number_domain() == kinds[i]);
        CHECK(!value.number_properties() && !value.function() && !value.interval_closure());
        const auto syntax = std::string("number_domain(\"") + names[i] + "\")";
        const auto parsed = take(parse(syntax, context));
        CHECK(same_structure(value, parsed));
        CHECK(structural_hash(value) == structural_hash(parsed));
        const auto roundtrip = take(decode(take(encode(value, context)), context));
        CHECK(same_structure(value, roundtrip));
        CHECK(roundtrip.number_domain() == kinds[i]);
        domains.push_back(std::move(value));
    }
    for (std::size_t i = 0; i < domains.size(); ++i)
        for (std::size_t j = 0; j < domains.size(); ++j) {
            CHECK(take(sets::subset(domains[i], domains[j], context)).verdict() ==
                (i <= j ? Verdict::Proven : Verdict::Disproven));
            CHECK(member(domains[j], domains[i], context) ==
                (kinds[j] == NumberDomain::Expressions ? Verdict::Proven : Verdict::Disproven));
        }
    const auto all = take(collections::finite_set(domains, context));
    CHECK(all.child_count() == kinds.size());
    CHECK(same_structure(all, take(decode(take(encode(all, context)), context))));
    CHECK(!expr("0", context).number_domain());
    const auto invalid = sets::number_domain(static_cast<NumberDomain>(99), context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    for (const char *text : {"number_domain(\"N\")", "number_domain(Z)", "number_domain(\"Q\",1)"})
        CHECK(!parse(text, context));
    return 0;
}

static int stored_membership() {
    Context context;
    const auto z = domain(NumberDomain::Integers, context), q = domain(NumberDomain::Rationals, context);
    const auto r = domain(NumberDomain::Reals, context), c = domain(NumberDomain::Complexes, context);
    const auto expressions = domain(NumberDomain::Expressions, context);
    for (const auto &value : {expr("2", context), expr("-123456789012345678901234567890", context),
            stored("10000000000000000000000000000000000000", 1, context),
            stored("-0.0000", 3, context), take(import_binary64(-0.0, context)),
            take(import_binary64(0x1p60, context))}) {
        for (const auto &set : {z, q, r, c, expressions}) CHECK(member(set, value, context) == Verdict::Proven);
    }
    for (const auto &value : {expr("1/2", context), stored("1.0000000000000001", 1, context),
            stored("-2.0000000000000001", 1, context), expr("approximate(1/3,20)", context),
            take(import_binary64(0.1, context)), take(import_binary64(std::nextafter(1.0, 2.0), context)),
            take(import_binary64(std::numeric_limits<double>::denorm_min(), context))}) {
        CHECK(member(z, value, context) == Verdict::Disproven);
        for (const auto &set : {q, r, c, expressions}) CHECK(member(set, value, context) == Verdict::Proven);
    }
    const auto payload = stored("1.2345", 3, context);
    CHECK(member(z, payload, context) == Verdict::Disproven);
    CHECK(member(q, payload, context) == Verdict::Proven);
    const auto rounded = take(add(stored("1.0000000000000001", 1, context), expr("0", context), context));
    CHECK(member(z, rounded, context) == Verdict::Proven);
    CHECK(member(q, expr("approximate(sqrt(2),20)", context), context) == Verdict::Proven);
    for (const auto sign : {InfinitySign::Negative, InfinitySign::Positive}) {
        const auto value = take(infinity(sign, context));
        for (const auto &set : {z, q, r, c}) CHECK(member(set, value, context) == Verdict::Disproven);
        CHECK(member(expressions, value, context) == Verdict::Proven);
    }
    const auto real_complex = take(complex(expr("2", context), stored("-0.0", 1, context), context));
    CHECK(real_complex.kind() == ExpressionKind::Complex);
    CHECK(member(z, real_complex, context) == Verdict::Proven);
    const auto tiny_imaginary = take(complex(expr("2", context), stored("1E-100", 1, context), context));
    for (const auto &set : {z, q, r}) CHECK(member(set, tiny_imaginary, context) == Verdict::Disproven);
    CHECK(member(c, tiny_imaginary, context) == Verdict::Proven);
    return 0;
}

static int exact_membership() {
    Context context;
    const auto z = domain(NumberDomain::Integers, context), q = domain(NumberDomain::Rationals, context);
    const auto r = domain(NumberDomain::Reals, context), c = domain(NumberDomain::Complexes, context);
    struct Case { const char *source; bool integer, rational, real; };
    const Case cases[] = {
        {"1/2+1/2", true, true, true}, {"sqrt(2)*sqrt(2)", true, true, true},
        {"sin(0)", true, true, true}, {"cos(0)", true, true, true}, {"exp(0)", true, true, true},
        {"ln(1)", true, true, true}, {"(-1)^(-1)", true, true, true},
        {"sqrt(4/9)", false, true, true}, {"sqrt(2/9)", false, false, true},
        {"sqrt(2)", false, false, true}, {"2^(1/2)", false, false, true},
        {"1+sqrt(2)", false, false, true}, {"(1+sqrt(2))*(1-sqrt(2))", true, true, true},
        {"1/(1+sqrt(2))", false, false, true}, {"(1+sqrt(2))^(-2)", false, false, true},
        {"complex(0,1)", false, false, false}, {"sqrt(-1)", false, false, false},
        {"complex(1/2,0)", false, true, true}, {"complex(1/2,1/3)", false, false, false},
        {"algebraic_root(x,0,3*x-1)", false, true, true},
        {"algebraic_root(x,0,x+7)", true, true, true},
        {"algebraic_root(x,1,(3*x-1)*(x^2-2))", false, true, true},
        {"algebraic_root(x,0,(3*x-1)*(x^2-2))", false, false, true},
        {"algebraic_root(x,1,x^2-2)", false, false, true},
        {"algebraic_root(x,0,x^3-2)", false, false, true},
        {"algebraic_root(x,0,x^2+1)", false, false, false}
    };
    for (const auto &test : cases) {
        const auto value = expr(test.source, context);
        CHECK(member(z, value, context) == (test.integer ? Verdict::Proven : Verdict::Disproven));
        CHECK(member(q, value, context) == (test.rational ? Verdict::Proven : Verdict::Disproven));
        CHECK(member(r, value, context) == (test.real ? Verdict::Proven : Verdict::Disproven));
        CHECK(member(c, value, context) == Verdict::Proven);
    }
    const auto root = expr("algebraic_root(x,0,3*x-1)", context);
    const auto wrapped = take(complex(root, stored("-0", 2, context), context));
    CHECK(member(q, wrapped, context) == Verdict::Proven);
    CHECK(member(z, wrapped, context) == Verdict::Disproven);
    auto solved = take(solve::polynomial(expr("(3*x-1)*(x^3-2)", context), expr("x", context),
        solve::RootDomain::Real, context));
    CHECK(solved && std::holds_alternative<solve::FinitePolynomialSolutions>(*solved));
    const auto &roots = std::get<solve::FinitePolynomialSolutions>(*solved).roots;
    CHECK(roots.size() == 2);
    CHECK(member(q, roots[0].value, context) == Verdict::Proven);
    CHECK(member(q, roots[1].value, context) == Verdict::Disproven);
    return 0;
}

static int symbolic_domains() {
    Context context;
    const auto z = domain(NumberDomain::Integers, context), q = domain(NumberDomain::Rationals, context);
    const auto r = domain(NumberDomain::Reals, context), c = domain(NumberDomain::Complexes, context);
    const auto expressions = domain(NumberDomain::Expressions, context);
    const auto x = expr("x", context);
    for (const char *source : {"x", "i", "I", "4*i", "3+4*i", "1/2+x"}) {
        const auto value = expr(source, context);
        for (const auto &set : {z, q, r}) CHECK(member(set, value, context) == Verdict::Undetermined);
        CHECK(member(c, value, context) == Verdict::Proven);
        CHECK(member(expressions, value, context) == Verdict::Proven);
    }
    const auto integral = take(Assumptions::create({{x, Property::Integer}}, context));
    Context integers({}, {}, integral);
    CHECK(member(z, x, integers) == Verdict::Proven);
    CHECK(member(q, x, integers) == Verdict::Proven);
    CHECK(member(r, x, integers) == Verdict::Proven);
    CHECK(member(q, x, context) == Verdict::Undetermined);
    const auto real = take(Assumptions::create({{x, Property::Real}}, context));
    Context reals({}, {}, real);
    CHECK(member(r, x, reals) == Verdict::Proven);
    CHECK(member(q, x, reals) == Verdict::Undetermined);
    for (const char *source : {"x/x", "x^0", "0*(1/x)", "ln(x)"}) {
        const auto value = expr(source, context);
        for (const auto &set : {z, q, r, c}) CHECK(member(set, value, context) == Verdict::Undetermined);
        CHECK(member(expressions, value, context) == Verdict::Proven);
    }
    const auto nonzero = take(Assumptions::create({{x, Property::Nonzero}}, context));
    Context nonzero_context({}, {}, nonzero);
    CHECK(member(q, expr("x/x", context), nonzero_context) == Verdict::Proven);
    const auto zero = expr("0", context);
    for (const auto &value : {replace_leaf(expr("ln(x)", context), zero, context),
            replace_leaf(expr("x^(-1)", context), zero, context)}) {
        for (const auto &set : {z, q, r, c}) {
            const auto failed = sets::contains(set, value, context);
            CHECK(!failed && failed.error().code == ErrorCode::Domain);
        }
        CHECK(member(expressions, value, context) == Verdict::Proven);
    }
    for (const auto &value : {expr("vector(1,x)", context), expr("matrix(1,1,2)", context),
            expr("finite_set(1,2)", context), expr("interval(0,1,1,1)", context)}) {
        for (const auto &set : {z, q, r, c}) CHECK(member(set, value, context) == Verdict::Disproven);
        CHECK(member(expressions, value, context) == Verdict::Proven);
    }
    return 0;
}

static int numeric_expression_membership() {
    Context context;
    const auto numeric = domain(NumberDomain::NumericExpressions, context);
    const auto expressions = domain(NumberDomain::Expressions, context);
    const auto real = domain(NumberDomain::Reals, context);
    const auto x = expr("x", context), one = expr("1", context);
    const auto condition = take(relations::relation(RelationOp::Equal, x, one, context));
    const auto mixed_numeric = take(piecewise({{one, condition}}, condition, context));
    CHECK(!mixed_numeric.shape());
    for (const auto &value : {one, x, expr("x/x", context), expr("infinity(1)", context),
                              condition, mixed_numeric})
        CHECK(member(numeric, value, context) == Verdict::Proven);
    const auto matrix = expr("matrix(1,1,2)", context);
    const auto quantity = take(units::quantity(one, "m", context));
    for (const auto &value : {matrix, quantity, real, expr("finite_set(1)", context)}) {
        CHECK(member(numeric, value, context) == Verdict::Disproven);
        CHECK(member(expressions, value, context) == Verdict::Proven);
    }
    CHECK(member(real, quantity, context) == Verdict::Disproven);
    const auto mixed_shapes = take(piecewise({{one, condition}}, matrix, context));
    CHECK(member(numeric, mixed_shapes, context) == Verdict::Undetermined);
    const auto general = take(symbol("v", SymbolDomain::Value, context));
    CHECK(member(numeric, general, context) == Verdict::Undetermined);
    const auto predicate = take(relations::relation(RelationOp::Equal, general, one, context));
    const auto filtered_reals = take(set_builder(general, real, predicate, context));
    CHECK(take(sets::subset(filtered_reals, numeric, context)).verdict() == Verdict::Proven);
    const auto candidates = take(collections::finite_set({one, matrix}, context));
    const auto filtered_values = take(set_builder(general, candidates, predicate, context));
    CHECK(take(sets::subset(filtered_values, numeric, context)).verdict() == Verdict::Proven);
    const auto numeric_values = take(collections::finite_set({one, condition, mixed_numeric}, context));
    CHECK(take(sets::subset(numeric_values, numeric, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::subset(candidates, numeric, context)).verdict() == Verdict::Disproven);
    return 0;
}

static int element_domains() {
    Context context;
    const auto one = expr("1", context), half = expr("1/2", context), x = expr("x", context);
    const auto condition = take(relations::relation(RelationOp::Equal, x, one, context));
    const auto quantity = take(units::display_quantity(one, "m", context));
    const auto vector = take(lmcas::vector({one, half}, context));
    const auto matrix = take(lmcas::matrix(1, 2, {one, half}, context));
    const auto tensor = take(lmcas::tensor::from_flat(std::vector<Expression>{one, half}, {2}, context));
    const auto elements = [&](const Expression &value, NumberDomain domain) {
        const auto proof = take(semantics::elements_in_domain(value, domain, context));
        if (!proof.conditions().empty())
            throw Failure{ErrorCode::InternalInvariant, "unexpected conditional element domain"};
        return proof.verdict();
    };
    for (const auto &value : {vector, matrix, tensor}) {
        CHECK(elements(value, NumberDomain::Integers) == Verdict::Disproven);
        for (const auto domain : {NumberDomain::Rationals, NumberDomain::Reals,
                                 NumberDomain::Complexes, NumberDomain::NumericExpressions,
                                 NumberDomain::Expressions})
            CHECK(elements(value, domain) == Verdict::Proven);
    }
    for (const auto &value : {take(lmcas::vector({}, context)), take(lmcas::matrix(0, 0, {}, context))})
        CHECK(elements(value, NumberDomain::Integers) == Verdict::Proven);
    CHECK(elements(take(lmcas::vector({condition}, context)), NumberDomain::NumericExpressions) == Verdict::Proven);
    CHECK(elements(take(lmcas::vector({condition}, context)), NumberDomain::Reals) == Verdict::Disproven);
    const auto quantities = take(lmcas::vector({quantity}, context));
    CHECK(elements(quantities, NumberDomain::NumericExpressions) == Verdict::Disproven);
    CHECK(elements(quantities, NumberDomain::Expressions) == Verdict::Proven);
    const auto partial = take(lmcas::vector({expr("x/x", context)}, context));
    CHECK(elements(partial, NumberDomain::NumericExpressions) == Verdict::Proven);
    const auto general = take(symbol("v", SymbolDomain::Value, context));
    CHECK(elements(take(lmcas::vector({general}, context)), NumberDomain::NumericExpressions) == Verdict::Undetermined);
    CHECK(elements(general, NumberDomain::NumericExpressions) == Verdict::Undetermined);

    const auto halves = take(lmcas::vector({half}, context));
    const auto sum = take(add({halves, halves}, context));
    CHECK(sum.kind() == ExpressionKind::NaryAdd);
    CHECK(elements(sum, NumberDomain::Integers) == Verdict::Proven);
    const auto integers = take(lmcas::vector({one}, context));
    CHECK(elements(take(add({integers, integers}, context)), NumberDomain::Integers) == Verdict::Proven);
    const auto mixed = take(piecewise({{integers, condition}},
        take(lmcas::vector({condition}, context)), context));
    CHECK(elements(mixed, NumberDomain::NumericExpressions) == Verdict::Proven);
    CHECK(elements(take(piecewise({{quantities, condition}}, quantities, context)),
                   NumberDomain::NumericExpressions) == Verdict::Disproven);
    CHECK(elements(take(piecewise({{integers, condition}}, quantities, context)),
                   NumberDomain::NumericExpressions) == Verdict::Undetermined);

    const auto scalar = semantics::elements_in_domain(one, NumberDomain::Reals, context);
    CHECK(!scalar && scalar.error().code == ErrorCode::InvalidArgument);
    const auto annotated = semantics::elements_in_domain(
        take(units::display_quantity(matrix, "m", context)), NumberDomain::NumericExpressions, context);
    CHECK(!annotated && annotated.error().code == ErrorCode::InvalidArgument);
    const auto bad_domain = semantics::elements_in_domain(matrix, static_cast<NumberDomain>(255), context);
    CHECK(!bad_domain && bad_domain.error().code == ErrorCode::InvalidArgument);
    Context cancelled;
    cancelled.cancel();
    const auto cancellation = semantics::elements_in_domain(matrix, NumberDomain::NumericExpressions, cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    Budget budget;
    budget.max_steps = 0;
    Context limited(budget);
    const auto exhausted = semantics::elements_in_domain(matrix, NumberDomain::NumericExpressions, limited);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    bool wrong_thread = false;
    std::thread foreign([&] {
        const auto result = semantics::elements_in_domain(matrix, NumberDomain::NumericExpressions, context);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    foreign.join();
    CHECK(wrong_thread);
    return 0;
}

static int partial_element_domains() {
    Context context;
    const auto x = expr("x", context), zero = expr("0", context);
    const auto guard = take(relations::relation(RelationOp::Greater, x, zero, context));
    const auto integers = expr("vector(1)", context);
    const auto partial = take(piecewise({{integers, guard}}, std::nullopt, context));
    for (const auto domain : {NumberDomain::Integers, NumberDomain::Reals,
                             NumberDomain::NumericExpressions, NumberDomain::Expressions}) {
        const auto unknown = take(semantics::elements_in_domain(partial, domain, context));
        CHECK(unknown.verdict() == Verdict::Undetermined);
        Context active({}, {}, take(Assumptions::create({{guard, Property::Truth}}, context)));
        const auto known = take(semantics::elements_in_domain(partial, domain, active));
        CHECK(known.verdict() == Verdict::Proven && known.conditions().empty());
    }
    const auto total = take(piecewise({{integers, guard}}, integers, context));
    CHECK(take(semantics::elements_in_domain(total,
        NumberDomain::Integers, context)).verdict() == Verdict::Proven);
    const auto root = expr("vector(sqrt(x))", context);
    const auto guarded = take(piecewise({{root, guard}}, integers, context));
    Context real({}, {}, take(Assumptions::create({{x, Property::Real}}, context)));
    const auto branch_proof = take(semantics::elements_in_domain(guarded, NumberDomain::Reals, real));
    CHECK(branch_proof.verdict() == Verdict::Proven && branch_proof.conditions().empty());
    return 0;
}

static int finite_subsets() {
    Context context;
    const auto z = domain(NumberDomain::Integers, context), q = domain(NumberDomain::Rationals, context);
    const auto r = domain(NumberDomain::Reals, context), c = domain(NumberDomain::Complexes, context);
    const auto expressions = domain(NumberDomain::Expressions, context);
    auto source = expr("1/2", context);
    const auto snapshot = take(collections::finite_set({source}, context));
    source = expr("sqrt(2)", context);
    CHECK(take(sets::subset(snapshot, q, context)).verdict() == Verdict::Proven);
    CHECK(member(q, source, context) == Verdict::Disproven);
    CHECK(take(sets::subset(snapshot, z, context)).verdict() == Verdict::Disproven);
    const auto numeric = expr("finite_set(2,1/2,approximate(1/2,15))", context);
    for (const auto &set : {q, r, c, expressions})
        CHECK(take(sets::subset(numeric, set, context)).verdict() == Verdict::Proven);
    const auto nonreal = expr("finite_set(2,complex(0,1))", context);
    CHECK(take(sets::subset(nonreal, r, context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::subset(nonreal, c, context)).verdict() == Verdict::Proven);
    const auto symbols = expr("finite_set(i,3+4*i)", context);
    CHECK(take(sets::subset(symbols, r, context)).verdict() == Verdict::Undetermined);
    CHECK(take(sets::subset(symbols, c, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::subset(symbols, expressions, context)).verdict() == Verdict::Proven);
    const auto empty = take(collections::finite_set({}, context));
    for (const auto &set : {z, q, r, c, expressions})
        CHECK(take(sets::subset(empty, set, context)).verdict() == Verdict::Proven);
    const auto aggregate = expr("finite_set(vector(1),matrix(1,1,2))", context);
    CHECK(take(sets::subset(aggregate, c, context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::subset(aggregate, expressions, context)).verdict() == Verdict::Proven);
    return 0;
}

static int interval_subsets() {
    Context context;
    const auto z = domain(NumberDomain::Integers, context);
    const auto q = domain(NumberDomain::Rationals, context);
    const auto r = domain(NumberDomain::Reals, context);
    const auto c = domain(NumberDomain::Complexes, context);
    for (const auto *source : {"interval(0,1,0,0)", "interval(infinity(-1),infinity(1),0,0)",
                              "interval_union(interval(0,1,1,1),interval(2,3,1,1))"}) {
        const auto value = expr(source, context);
        CHECK(take(sets::subset(value, z, context)).verdict() == Verdict::Disproven);
        CHECK(take(sets::subset(value, q, context)).verdict() == Verdict::Disproven);
        CHECK(take(sets::subset(value, r, context)).verdict() == Verdict::Proven);
        CHECK(take(sets::subset(value, c, context)).verdict() == Verdict::Proven);
    }
    for (const auto *source : {"interval_union()", "interval(1,0,1,1)", "interval(1,1,0,1)"}) {
        const auto empty = expr(source, context);
        CHECK(take(sets::subset(empty, z, context)).verdict() == Verdict::Proven);
        CHECK(take(sets::subset(empty, q, context)).verdict() == Verdict::Proven);
    }
    const auto integer = expr("interval(-2,-2,1,1)", context);
    const auto rational = expr("interval(1/2,1/2,1,1)", context);
    const auto irrational = expr("interval(sqrt(2),sqrt(2),1,1)", context);
    CHECK(take(sets::subset(integer, z, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::subset(rational, z, context)).verdict() == Verdict::Disproven);
    CHECK(take(sets::subset(rational, q, context)).verdict() == Verdict::Proven);
    CHECK(take(sets::subset(irrational, q, context)).verdict() == Verdict::Disproven);
    const auto x = expr("x", context);
    Context real_context({}, {}, take(Assumptions::create({{x, Property::Real}}, context)));
    const auto singleton = take(sets::interval(x, x, true, true, real_context));
    CHECK(take(sets::subset(singleton, z, real_context)).verdict() == Verdict::Undetermined);
    CHECK(take(sets::subset(singleton, r, real_context)).verdict() == Verdict::Proven);
    const auto mixed = take(sets::interval_union(
        {singleton, expr("interval(0,1,0,0)", real_context)}, real_context));
    CHECK(take(sets::subset(mixed, q, real_context)).verdict() == Verdict::Disproven);
    return 0;
}

static int execution_and_lifetime() {
    auto escaped = [] {
        Context context;
        return std::array<Expression, 3>{domain(NumberDomain::Rationals, context),
            expr("algebraic_root(x,1,(1009*x-17)*(x^2-2))", context),
            expr("algebraic_root(x,0,x^3-2)", context)};
    }();
    Context setup;
    const auto reference = take(decode(take(encode(escaped[1], setup)), setup));
    CHECK(member(escaped[0], reference, setup) == Verdict::Proven);
    const auto before = setup.steps_used();
    CHECK(member(escaped[0], reference, setup) == Verdict::Proven);
    Budget budget;
    budget.max_steps = setup.steps_used() - before + 1;
    Context limited(budget);
    const auto failed = sets::contains(escaped[0], escaped[1], limited);
    CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
    std::array<bool, 2> successful{false, false};
    const auto run = [&](std::size_t index) {
        Context context;
        const auto rational = sets::contains(escaped[0], escaped[1], context);
        const auto irrational = sets::contains(escaped[0], escaped[2], context);
        successful[index] = rational && irrational && rational.value().verdict() == Verdict::Proven &&
            irrational.value().verdict() == Verdict::Disproven;
    };
    std::thread first(run, 0), second(run, 1);
    first.join(); second.join();
    CHECK(successful[0] && successful[1]);
    Context cancelled;
    cancelled.cancel();
    const auto cancellation = sets::contains(escaped[0], escaped[1], cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    const auto cancelled_factory = sets::number_domain(NumberDomain::Integers, cancelled);
    CHECK(!cancelled_factory && cancelled_factory.error().code == ErrorCode::Cancelled);
    bool wrong_thread = false;
    std::thread foreign([&] {
        const auto result = sets::contains(escaped[0], escaped[1], setup);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
    });
    foreign.join();
    CHECK(wrong_thread);
    auto moved = expr("1", setup);
    const auto live = std::move(moved);
    const auto invalid = sets::contains(escaped[0], moved, setup);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(member(escaped[0], live, setup) == Verdict::Proven);
    budget = Budget{};
    budget.max_output_nodes = 1;
    Context nodes(budget);
    const auto aggregate = expr("vector(1,2)", setup);
    const auto exhausted = sets::contains(domain(NumberDomain::Expressions, setup), aggregate, nodes);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    return 0;
}

int main() {
    try {
        return hierarchy_and_codec() || stored_membership() || exact_membership() ||
            symbolic_domains() || numeric_expression_membership() || element_domains() || partial_element_domains() || finite_subsets() ||
            interval_subsets() || execution_and_lifetime();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
