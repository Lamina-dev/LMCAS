#include <lmcas/ideals.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <cstdio>
#include <numeric>
#include <thread>
#include <type_traits>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "line %d: %s\n", __LINE__, #condition); return 1; \
} } while (0)

using namespace lmcas;
using namespace lmcas::algebra;
using semantics::Verdict;

static_assert(!std::is_default_constructible_v<GroebnerBasis>);
static_assert(!std::is_aggregate_v<GroebnerBasis>);

template<class T> static T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
static Expression parsed(const char *text, Context &context) { return take(parse(text, context)); }
static bool equal(Expression a, Expression b, Context &context) {
    auto difference = take(subtract(std::move(a), std::move(b), context));
    auto expanded = take(expand(difference, context));
    auto simplified = take(semantics::formal_simplify(expanded.expression(), context));
    return take(semantics::query(simplified.expression(), semantics::Property::Nonzero, context)).verdict() == Verdict::Disproven;
}
static bool member(Expression value, const GroebnerBasis &basis, Context &context) {
    auto proof = take(ideal_membership(std::move(value), basis, context));
    return proof && proof->verdict() == Verdict::Proven && proof->conditions().empty();
}
static bool remainder_zero(Expression value, const GroebnerBasis &basis, Context &context) {
    auto result = take(normal_form(std::move(value), basis, context));
    return result && result->number_properties() && result->number_properties()->zero;
}
static bool dimension_is(const GroebnerBasis &basis, const char *expected, Context &context) {
    auto dimension = take(quotient_dimension(basis, context));
    const auto *finite = std::get_if<FiniteQuotientDimension>(&dimension);
    return finite && take(numeric_equal(finite->value, take(exact(expected, context)), context));
}

// Extract coefficients through the univariate polynomial interface, independently
// of the ideal implementation's sparse parser and leading-term representation.
struct TestTerm { std::vector<std::size_t> powers; Expression coefficient; };
static void terms(Expression value, const std::vector<Expression> &variables,
                  std::vector<std::size_t> &powers, std::size_t index,
                  std::vector<TestTerm> &result, Context &context) {
    if (index == variables.size()) {
        if (!value.number_properties() || !value.number_properties()->zero)
            result.push_back({powers, std::move(value)});
        return;
    }
    auto projection = take(coefficients(value, variables[index], CoefficientDomain::Symbolic, context));
    if (!projection) throw Failure{ErrorCode::InternalInvariant, "test polynomial projection failed"};
    for (std::size_t i = 0; i < projection->coefficients.size(); ++i) {
        powers[index] = i;
        terms(projection->coefficients[i], variables, powers, index + 1, result, context);
    }
}
static bool greater(const TestTerm &a, const TestTerm &b, MonomialOrder order) {
    if (order != MonomialOrder::Lex) {
        const auto da = std::accumulate(a.powers.begin(), a.powers.end(), std::size_t{0});
        const auto db = std::accumulate(b.powers.begin(), b.powers.end(), std::size_t{0});
        if (da != db) return da > db;
    }
    if (order == MonomialOrder::GradedReverseLex) {
        for (std::size_t i = a.powers.size(); i > 0; --i)
            if (a.powers[i - 1] != b.powers[i - 1]) return a.powers[i - 1] < b.powers[i - 1];
        return false;
    }
    return a.powers > b.powers;
}
static Expression monomial(const std::vector<std::size_t> &powers,
                           const std::vector<Expression> &variables, Context &context) {
    auto result = take(integer(1, context));
    for (std::size_t i = 0; i < powers.size(); ++i) {
        if (!powers[i]) continue;
        result = take(multiply(result, take(power(variables[i], take(numbers::from_unsigned(powers[i], context)), context)), context));
    }
    return result;
}
static std::vector<TestTerm> ordered_terms(Expression expression, const GroebnerBasis &basis, Context &context) {
    std::vector<TestTerm> result;
    std::vector<std::size_t> powers(basis.variables().size(), 0);
    terms(std::move(expression), basis.variables(), powers, 0, result, context);
    std::sort(result.begin(), result.end(), [&](const TestTerm &a, const TestTerm &b) { return greater(a, b, basis.order()); });
    return result;
}
static int buchberger_criterion(const GroebnerBasis &basis, bool reduced, Context &context) {
    std::vector<std::vector<TestTerm>> polynomials;
    for (const auto &polynomial : basis.polynomials()) {
        polynomials.push_back(ordered_terms(polynomial, basis, context));
        CHECK(!polynomials.back().empty());
        if (reduced) CHECK(take(numeric_equal(polynomials.back().front().coefficient, take(integer(1, context)), context)));
    }
    for (std::size_t i = 0; i < polynomials.size(); ++i) {
        for (std::size_t j = i + 1; j < polynomials.size(); ++j) {
            const auto &a = polynomials[i].front(), &b = polynomials[j].front();
            std::vector<std::size_t> left(a.powers.size()), right(a.powers.size());
            for (std::size_t k = 0; k < left.size(); ++k) {
                const auto common = std::max(a.powers[k], b.powers[k]);
                left[k] = common - a.powers[k]; right[k] = common - b.powers[k];
            }
            auto first = take(multiply(take(divide(monomial(left, basis.variables(), context), a.coefficient, context)), basis.polynomials()[i], context));
            auto second = take(multiply(take(divide(monomial(right, basis.variables(), context), b.coefficient, context)), basis.polynomials()[j], context));
            CHECK(remainder_zero(take(subtract(first, second, context)), basis, context));
        }
        if (!reduced) continue;
        for (std::size_t j = 0; j < polynomials.size(); ++j) {
            if (i == j) continue;
            for (const auto &term : polynomials[i]) {
                bool divisible = true;
                for (std::size_t k = 0; k < term.powers.size(); ++k)
                    divisible &= term.powers[k] >= polynomials[j].front().powers[k];
                CHECK(!divisible);
            }
        }
    }
    return 0;
}
static int same_ideal(const GroebnerBasis &a, const GroebnerBasis &b, Context &context) {
    for (const auto &polynomial : a.polynomials()) CHECK(remainder_zero(polynomial, b, context));
    for (const auto &polynomial : b.polynomials()) CHECK(remainder_zero(polynomial, a, context));
    CHECK(buchberger_criterion(a, false, context) == 0);
    CHECK(buchberger_criterion(b, false, context) == 0);
    return 0;
}

static int monomials() {
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context)), z = take(symbol("z", context));
    const auto one = take(integer(1, context));
    const std::vector<Expression> variables{x, y, z};
    CHECK(*take(monomial_compare(x, parsed("y^2", context), variables, MonomialOrder::Lex, context)) == 1);
    CHECK(*take(monomial_compare(x, parsed("y^2", context), variables, MonomialOrder::GradedLex, context)) == -1);
    CHECK(*take(monomial_compare(parsed("x*z", context), parsed("y^2", context), variables, MonomialOrder::GradedLex, context)) == 1);
    CHECK(*take(monomial_compare(parsed("x*z", context), parsed("y^2", context), variables, MonomialOrder::GradedReverseLex, context)) == -1);
    CHECK(*take(monomial_compare(parsed("y^2", context), parsed("x*z", context), variables, MonomialOrder::GradedReverseLex, context)) == 1);
    for (auto order : {MonomialOrder::Lex, MonomialOrder::GradedLex, MonomialOrder::GradedReverseLex}) {
        CHECK(*take(monomial_compare(x, y, {y, x}, order, context)) == -1);
        CHECK(*take(monomial_compare(one, one, {}, order, context)) == 0);
    }
    CHECK(take(numeric_equal(*take(monomial_degree(parsed("x^3*y^4*z^2", context), variables, context)), take(integer(9, context)), context)));
    CHECK(take(numeric_equal(*take(monomial_degree(one, {}, context)), take(integer(0, context)), context)));
    CHECK(equal(*take(monomial_lcm(parsed("x^3*y", context), parsed("x*y^4", context), variables, context)), parsed("x^3*y^4", context), context));
    CHECK(*take(monomial_divides(parsed("x^3*y", context), parsed("x^3*y^4", context), variables, context)));
    CHECK(!*take(monomial_divides(parsed("x^3*y", context), parsed("x^2*y^4", context), variables, context)));
    CHECK(*take(monomial_divides(one, one, {}, context)));
    const auto huge = parsed("x^18446744073709551616*y^3", context);
    CHECK(take(numeric_equal(*take(monomial_degree(huge, {x, y}, context)), take(exact("18446744073709551619", context)), context)));
    CHECK(*take(monomial_divides(parsed("x^18446744073709551615", context), huge, {x, y}, context)));
    for (const auto source : {"0", "2*x", "x+y", "x^0", "x^-1", "x^(1/2)", "x^approximate(2,15)", "approximate(1,15)*x", "sin(x)"})
        CHECK(!take(monomial_degree(parsed(source, context), variables, context)));
    return 0;
}

static int bases() {
    for (auto order : {MonomialOrder::Lex, MonomialOrder::GradedReverseLex, MonomialOrder::GradedLex}) {
        Context context;
        const auto x = take(symbol("x", context)), y = take(symbol("y", context));
        const std::vector<Expression> generators{parsed("x*y-1", context), parsed("y^2-x", context)};
        auto basis = take(groebner_basis(generators, {x, y}, order, context));
        CHECK(basis && basis->order() == order && basis->variables().size() == 2);
        for (const auto &generator : generators) CHECK(remainder_zero(generator, *basis, context));
        CHECK(buchberger_criterion(*basis, false, context) == 0);
        CHECK(member(parsed("y^3-1", context), *basis, context));
        auto negative = take(ideal_membership(parsed("y+1", context), *basis, context));
        CHECK(negative && negative->verdict() == Verdict::Disproven && negative->conditions().empty());
        auto reduced = take(reduce_basis(*basis, context));
        CHECK(buchberger_criterion(reduced, true, context) == 0);
        CHECK(same_ideal(*basis, reduced, context) == 0);
        auto again = take(reduce_basis(reduced, context));
        CHECK(again.polynomials().size() == reduced.polynomials().size());
        for (std::size_t i = 0; i < again.polynomials().size(); ++i)
            CHECK(equal(again.polynomials()[i], reduced.polynomials()[i], context));
        auto circle = take(groebner_basis({parsed("x^2+y^2-1", context), parsed("x-y", context)}, {x, y}, order, context));
        CHECK(circle);
        reduced = take(reduce_basis(*circle, context));
        CHECK(reduced.polynomials().size() == 2);
        CHECK(member(parsed("2*y^2-1", context), reduced, context));
        CHECK(buchberger_criterion(reduced, true, context) == 0);
        auto eliminated = take(eliminate(*circle, 1, context));
        CHECK(eliminated.order() == MonomialOrder::Lex);
        CHECK(eliminated.variables().size() == 1 && same_structure(eliminated.variables()[0], y));
        CHECK(member(parsed("2*y^2-1", context), eliminated, context));
        CHECK(take(ideal_membership(y, eliminated, context))->verdict() == Verdict::Disproven);
        CHECK(dimension_is(eliminated, "2", context));
        auto all = take(eliminate(*circle, 2, context));
        CHECK(all.variables().empty() && all.polynomials().empty());
        auto none = take(eliminate(*circle, 0, context));
        CHECK(same_ideal(*circle, none, context) == 0);
    }
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    auto rational_basis = take(groebner_basis({parsed("123456789012345678901234567890*x/7+y/100000000000000000003", context), y}, {x, y}, MonomialOrder::Lex, context));
    CHECK(rational_basis && member(x, *rational_basis, context) && member(y, *rational_basis, context));
    auto linear = take(groebner_basis({parsed("x+y", context), parsed("x-y", context)}, {x, y}, MonomialOrder::Lex, context));
    CHECK(linear && !member(parsed("x+1", context), *linear, context));
    const std::vector<Expression> generators{parsed("x+y-1", context), parsed("x-y", context)};
    const auto affine = take(groebner_basis(generators, {x, y}, MonomialOrder::Lex, context));
    CHECK(affine);
    for (const auto &generator : generators) CHECK(remainder_zero(generator, *affine, context));
    CHECK(buchberger_criterion(*affine, false, context) == 0);
    const auto point = take(groebner_basis({parsed("x-1/2", context), parsed("y-1/2", context)},
        {x, y}, MonomialOrder::Lex, context));
    CHECK(point && same_ideal(*affine, *point, context) == 0);
    const auto reduced = take(reduce_basis(*affine, context));
    CHECK(buchberger_criterion(reduced, true, context) == 0);
    CHECK(same_ideal(*affine, reduced, context) == 0);
    return 0;
}

static int dimensions_and_conversion() {
    for (auto source : {MonomialOrder::Lex, MonomialOrder::GradedReverseLex, MonomialOrder::GradedLex}) {
        for (auto target : {MonomialOrder::Lex, MonomialOrder::GradedReverseLex, MonomialOrder::GradedLex}) {
            Context context;
            const auto x = take(symbol("x", context)), y = take(symbol("y", context));
            auto basis = take(groebner_basis({parsed("x^2-1", context), parsed("y-x", context)}, {x, y}, source, context));
            CHECK(basis && dimension_is(*basis, "2", context));
            auto converted = take(fglm_convert(*basis, target, context));
            CHECK(converted.order() == target && dimension_is(converted, "2", context));
            CHECK(same_ideal(*basis, converted, context) == 0);
            CHECK(buchberger_criterion(converted, true, context) == 0);
            auto back = take(fglm_convert(converted, source, context));
            CHECK(same_ideal(*basis, back, context) == 0);
        }
    }
    Context context;
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    auto source = take(groebner_basis({parsed("x^2-y", context), parsed("y^2-1", context)}, {x, y}, MonomialOrder::GradedReverseLex, context));
    CHECK(source && dimension_is(*source, "4", context));
    auto target = take(fglm_convert(*source, MonomialOrder::Lex, context));
    CHECK(same_ideal(*source, target, context) == 0);
    CHECK(member(parsed("x^4-1", context), target, context));
    // Dependencies here have several nonzero quotient coordinates, not just a repeated unit column.
    auto mixed = take(groebner_basis({parsed("x^2-y-1", context), parsed("y^2-x-y", context)}, {x, y}, MonomialOrder::GradedReverseLex, context));
    CHECK(mixed && dimension_is(*mixed, "4", context));
    auto converted = take(fglm_convert(*mixed, MonomialOrder::Lex, context));
    CHECK(same_ideal(*mixed, converted, context) == 0);
    CHECK(member(parsed("y^4-2*y^3+y^2-y-1", context), converted, context));
    auto positive = take(groebner_basis({parsed("x*y", context)}, {x, y}, MonomialOrder::Lex, context));
    CHECK(positive && std::holds_alternative<InfiniteQuotientDimension>(take(quotient_dimension(*positive, context))));
    auto invalid = fglm_convert(*positive, MonomialOrder::GradedLex, context);
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    auto huge = take(groebner_basis({parsed("x^18446744073709551616", context), parsed("y^3", context), parsed("x^2*y", context)}, {x, y}, MonomialOrder::Lex, context));
    CHECK(huge && dimension_is(*huge, "18446744073709551620", context));
    auto square = take(groebner_basis({parsed("x^2", context), parsed("y^2", context)}, {x, y}, MonomialOrder::GradedReverseLex, context));
    CHECK(square && dimension_is(*square, "4", context));
    CHECK(remainder_zero(parsed("x^3", context), *square, context));
    CHECK(equal(*take(normal_form(parsed("x*y", context), *square, context)), parsed("x*y", context), context));
    return 0;
}

static int historical_bounds() {
    Budget budget;
    budget.max_steps = 100'000'000;
    Context context(budget);
    const auto x = take(symbol("x", context)), y = take(symbol("y", context));
    auto high = take(groebner_basis({parsed("x^51", context), y}, {x, y}, MonomialOrder::Lex, context));
    CHECK(high && dimension_is(*high, "51", context));
    auto converted = take(fglm_convert(*high, MonomialOrder::GradedReverseLex, context));
    CHECK(dimension_is(converted, "51", context));
    for (const auto &p : high->polynomials()) CHECK(remainder_zero(p, converted, context));
    for (const auto &p : converted.polynomials()) CHECK(remainder_zero(p, *high, context));
    auto linear = take(groebner_basis({parsed("x-1", context)}, {x}, MonomialOrder::Lex, context));
    CHECK(linear);
    auto remainder = take(normal_form(parsed("x^10001", context), *linear, context));
    CHECK(remainder && take(numeric_equal(*remainder, take(integer(1, context)), context)));
    return 0;
}

static int empty_and_unit() {
    Context context;
    const auto x = take(symbol("x", context)), one = take(integer(1, context)), zero = take(integer(0, context));
    for (const auto &variables : {std::vector<Expression>{}, std::vector<Expression>{x}}) {
        auto empty = take(groebner_basis({}, variables, MonomialOrder::Lex, context));
        auto zeros = take(groebner_basis({zero, zero}, variables, MonomialOrder::Lex, context));
        CHECK(empty && zeros && empty->polynomials().empty() && zeros->polynomials().empty());
        CHECK(take(reduce_basis(*empty, context)).polynomials().empty());
        CHECK(member(zero, *empty, context));
        CHECK(take(ideal_membership(one, *empty, context))->verdict() == Verdict::Disproven);
        if (variables.empty()) {
            CHECK(dimension_is(*empty, "1", context));
            CHECK(take(fglm_convert(*empty, MonomialOrder::GradedLex, context)).polynomials().empty());
        } else {
            CHECK(std::holds_alternative<InfiniteQuotientDimension>(take(quotient_dimension(*empty, context))));
            CHECK(equal(*take(normal_form(parsed("x^2+1", context), *empty, context)), parsed("x^2+1", context), context));
        }
        auto unit = take(groebner_basis({take(integer(7, context)), zero}, variables, MonomialOrder::GradedReverseLex, context));
        CHECK(unit && dimension_is(*unit, "0", context));
        CHECK(member(one, *unit, context));
        CHECK(take(reduce_basis(*unit, context)).polynomials().size() == 1);
        auto converted = take(fglm_convert(*unit, MonomialOrder::Lex, context));
        CHECK(converted.polynomials().size() == 1 && dimension_is(converted, "0", context));
        CHECK(take(numeric_equal(converted.polynomials().front(), one, context)));
        auto eliminated = take(eliminate(*unit, variables.size(), context));
        CHECK(eliminated.variables().empty() && eliminated.polynomials().size() == 1 && dimension_is(eliminated, "0", context));
    }
    auto unit = take(groebner_basis({parsed("x-1", context), parsed("x-2", context)}, {x}, MonomialOrder::Lex, context));
    CHECK(unit && dimension_is(*unit, "0", context) && member(x, *unit, context));
    return 0;
}

static int failures() {
    Context setup;
    const auto x = take(symbol("x", setup)), one = take(integer(1, setup));
    auto duplicate = groebner_basis({}, {x, x}, MonomialOrder::Lex, setup);
    CHECK(!duplicate && duplicate.error().code == ErrorCode::InvalidArgument);
    auto invalid_variable = groebner_basis({}, {one}, MonomialOrder::Lex, setup);
    CHECK(!invalid_variable && invalid_variable.error().code == ErrorCode::InvalidArgument);
    auto invalid_order = groebner_basis({}, {x}, static_cast<MonomialOrder>(77), setup);
    CHECK(!invalid_order && invalid_order.error().code == ErrorCode::InvalidArgument);
    for (const auto source : {"x+a", "sin(x)", "x^0", "x^-1", "x^(1/2)", "sqrt(2)+x", "approximate(0,15)", "approximate(1,15)*x", "x^approximate(2,15)"})
        CHECK(!take(groebner_basis({parsed(source, setup)}, {x}, MonomialOrder::Lex, setup)));
    auto zero_power = parse("(x-x)^0", setup);
    CHECK(!zero_power && zero_power.error().code == ErrorCode::Domain);
    CHECK(!take(groebner_basis({one, parsed("sin(x)", setup)}, {x}, MonomialOrder::Lex, setup)));
    CHECK(!take(groebner_basis({x}, {}, MonomialOrder::Lex, setup)));
    CHECK(!take(groebner_basis({take(infinity(InfinitySign::Positive, setup))}, {x}, MonomialOrder::Lex, setup)));
    CHECK(!take(groebner_basis({take(complex(one, one, setup))}, {x}, MonomialOrder::Lex, setup)));
    auto basis = take(groebner_basis({parsed("x^2-1", setup)}, {x}, MonomialOrder::Lex, setup));
    CHECK(basis);
    CHECK(!take(normal_form(parsed("sin(x)", setup), *basis, setup)));
    CHECK(!take(ideal_membership(parsed("x+a", setup), *basis, setup)));
    auto invalid_count = eliminate(*basis, 2, setup);
    CHECK(!invalid_count && invalid_count.error().code == ErrorCode::InvalidArgument);
    auto invalid_target = fglm_convert(*basis, static_cast<MonomialOrder>(77), setup);
    CHECK(!invalid_target && invalid_target.error().code == ErrorCode::InvalidArgument);
    auto moved = std::move(*basis);
    auto invalid_basis = reduce_basis(*basis, setup);
    CHECK(!invalid_basis && invalid_basis.error().code == ErrorCode::InvalidArgument);
    CHECK(!normal_form(one, *basis, setup));
    CHECK(!ideal_membership(one, *basis, setup));
    CHECK(!eliminate(*basis, 0, setup));
    CHECK(!quotient_dimension(*basis, setup));
    CHECK(!fglm_convert(*basis, MonomialOrder::Lex, setup));
    auto moved_expression = take(symbol("z", setup));
    const auto retained = std::move(moved_expression);
    auto invalid_expression = normal_form(moved_expression, moved, setup);
    CHECK(!invalid_expression && invalid_expression.error().code == ErrorCode::InvalidArgument);
    CHECK(retained.kind() == ExpressionKind::Symbol);
    Budget budget;
    budget.max_steps = 0;
    Context no_steps(budget);
    auto exhausted = groebner_basis({}, {}, MonomialOrder::Lex, no_steps);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_expansion_terms = 4;
    Context no_terms(budget);
    exhausted = groebner_basis({parsed("(x+1)^10", setup)}, {x}, MonomialOrder::Lex, no_terms);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_integer_bits = 8;
    Context small_integers(budget);
    exhausted = groebner_basis({parsed("(100*x+1)^4", setup)}, {x}, MonomialOrder::Lex, small_integers);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_output_nodes = 4;
    Context no_nodes(budget);
    auto node_failure = reduce_basis(moved, no_nodes);
    CHECK(!node_failure && node_failure.error().code == ErrorCode::ResourceLimit);
    budget = {}; budget.max_depth = 2;
    Context shallow(budget);
    exhausted = groebner_basis({parsed("(x+1)^10", setup)}, {x}, MonomialOrder::Lex, shallow);
    CHECK(!exhausted && exhausted.error().code == ErrorCode::ResourceLimit);
    auto large = take(groebner_basis({parsed("x^100", setup)}, {x}, MonomialOrder::Lex, setup));
    CHECK(large);
    budget = {}; budget.max_expansion_terms = 8;
    Context small_quotient(budget);
    auto conversion_limit = fglm_convert(*large, MonomialOrder::GradedLex, small_quotient);
    CHECK(!conversion_limit && conversion_limit.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    auto cancellation = quotient_dimension(moved, cancelled);
    CHECK(!cancellation && cancellation.error().code == ErrorCode::Cancelled);
    auto cancelled_conversion = fglm_convert(moved, MonomialOrder::Lex, cancelled);
    CHECK(!cancelled_conversion && cancelled_conversion.error().code == ErrorCode::Cancelled);
    Context owned;
    bool wrong_thread = false, shared_value = false;
    std::thread worker([&] {
        auto result = normal_form(one, moved, owned);
        wrong_thread = !result && result.error().code == ErrorCode::WrongThread;
        Context local;
        shared_value = dimension_is(moved, "2", local);
    });
    worker.join();
    CHECK(wrong_thread && shared_value);
    return 0;
}

int main() {
    try {
        if (monomials() || bases() || dimensions_and_conversion() || historical_bounds() || empty_and_unit() || failures()) return 1;
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s\n", failure.message);
        return 1;
    }
    return 0;
}
