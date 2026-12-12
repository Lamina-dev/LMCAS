#include <lmcas/linear_algebra.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <cstdlib>
#include <thread>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
namespace la = lmcas::linear_algebra;
using Classification = la::QuadraticClassification;
using semantics::Property;
using semantics::Verdict;
const char *test_name = "";
const char *test_input = "";
const char *test_stage = "";

template<class T>
T value(Outcome<T> result) {
    if (!result) {
        std::fprintf(stderr, "%s: %s [%s]: unexpected failure: %s\n",
            test_name, test_input, test_stage, result.error().message);
        std::exit(1);
    }
    return std::move(result).value();
}
template<class T>
T decided(Outcome<std::optional<T>> result) {
    auto answer = value(std::move(result));
    if (!answer) {
        std::fprintf(stderr, "%s: %s [%s]: unexpected undecided result\n", test_name, test_input, test_stage);
        std::exit(1);
    }
    return std::move(*answer);
}
template<class T>
bool fails(const Outcome<T> &result, ErrorCode code) {
    return !result && result.error().code == code;
}
Expression expression(const char *text, Context &context) { return value(parse(text, context)); }
bool equal(const Expression &a, const Expression &b, Context &context) {
    if (!(a.shape() == b.shape())) return false;
    if (a.shape() == Shape{})
        return value(semantics::equivalent(a, b, context)).verdict() == Verdict::Proven;
    for (std::size_t i = 0; i < a.child_count(); ++i)
        if (!equal(value(a.child(i)), value(b.child(i)), context)) return false;
    return true;
}
bool product_is(const Expression &a, const Expression &b, const Expression &expected, Context &context) {
    return decided(la::check_product(a, b, expected, context)).zero_residual.verdict() == Verdict::Proven;
}


bool radical_domains() {
    Context context;
    const auto square = expression("(5-sqrt(5))/2", context);
    CHECK(value(semantics::query(square, Property::Positive, context)).verdict() == Verdict::Proven);
    const auto root = value(apply(Function::Sqrt, square, context));
    CHECK(value(semantics::query(root, Property::Real, context)).verdict() == Verdict::Proven);
    CHECK(equal(value(apply(Function::Conjugate, root, context)), root, context));
    CHECK(value(semantics::query(expression("1/(1-sqrt(5))", context), Property::Negative, context)).verdict() == Verdict::Proven);
    CHECK(value(semantics::query(expression("(sqrt(5)+1)*(sqrt(5)-1)-4", context),
                                 Property::Zero, context)).verdict() == Verdict::Proven);
    CHECK(equal(expression("sqrt((3+sqrt(5))/2)", context), expression("(1+sqrt(5))/2", context), context));
    CHECK(equal(expression("sqrt((3-sqrt(5))/2)", context), expression("(sqrt(5)-1)/2", context), context));
    CHECK(equal(expression("sqrt(9-4*sqrt(5))", context), expression("sqrt(5)-2", context), context));
    CHECK(equal(expression("sqrt(9+4*sqrt(5))", context), expression("2+sqrt(5)", context), context));
    CHECK(equal(expression("(1+sqrt(20))/(1+sqrt(5))", context), expression("(9-sqrt(5))/4", context), context));
    const auto pole = parse("1/((sqrt(5)+1)*(sqrt(5)-1)-4)", context);
    if (pole)
        CHECK(value(semantics::query(pole.value(), Property::Defined, context)).verdict() == Verdict::Disproven);
    else CHECK(fails(pole, ErrorCode::Domain));
    CHECK(value(semantics::query(expression("sqrt(-5)", context), Property::Real, context)).verdict() == Verdict::Disproven);
    CHECK(value(semantics::query(expression("sqrt(x)", context), Property::Real, context)).verdict() == Verdict::Undetermined);
    return true;
}


bool pseudoinverses() {
    const char *fixtures[][2] = {
        {"matrix(2,2,1,2,2,4)", "matrix(2,2,1/25,2/25,2/25,4/25)"},
        {"matrix(1,3,1,2,3)", "matrix(3,1,1/14,1/7,3/14)"},
        {"matrix(3,1,1,2,3)", "matrix(1,3,1/14,1/7,3/14)"},
        {"matrix(1,2,1,complex(0,1))", "matrix(2,1,1/2,complex(0,-1/2))"},
        {"matrix(2,2,1,2,0,1)", "matrix(2,2,1,-2,0,1)"},
        {"matrix(2,3,0,0,0,0,0,0)", "matrix(3,2,0,0,0,0,0,0)"},
        {"matrix(0,3)", "matrix(3,0)"},
        {"matrix(3,0)", "matrix(0,3)"},
        {"matrix(0,0)", "matrix(0,0)"}
    };
    for (const auto &fixture : fixtures) {
        Context context;
        test_input = fixture[0];
        test_stage = "pseudoinverse";
        const auto input = expression(fixture[0], context);
        const auto inverse = decided(la::pseudoinverse(input, context));
        test_stage = "Penrose certificates";
        CHECK(equal(inverse, expression(fixture[1], context), context));
        const auto left = decided(la::multiply(input, inverse, context));
        const auto right = decided(la::multiply(inverse, input, context));
        CHECK(product_is(left, input, input, context));
        CHECK(product_is(right, inverse, inverse, context));
        CHECK(equal(decided(la::adjoint(left, context)), left, context));
        CHECK(equal(decided(la::adjoint(right, context)), right, context));
        for (std::size_t i = 0; i < inverse.child_count(); ++i)
            CHECK(value(inverse.child(i)).precision() == 0);
    }
    return true;
}

bool rounded_components(const Expression &actual, const Expression &exact, std::int64_t precision, Context &context) {
    CHECK(actual.shape() == exact.shape());
    for (std::size_t i = 0; i < actual.child_count(); ++i) {
        const auto entry = value(actual.child(i));
        CHECK(entry.precision() == precision);
        CHECK(value(numeric_equal(entry, value(round_result(value(exact.child(i)), precision, context)), context)));
    }
    return true;
}

bool dense_rounding() {
    for (const auto precision : {15, 100}) {
        Context context;
        const auto imported = value(import_binary64(1.0000000000000002, context));
        const auto low_zero = value(approximate(expression("0", context), 3, context));
        const auto high_zero = value(approximate(expression("0", context), precision, context));
        const auto input = value(matrix(3, 2, {imported, imported, imported, imported, low_zero, high_zero}, context));
        CHECK(rounded_components(decided(la::pseudoinverse(input, context)),
            expression("matrix(2,3,1125899906842624/4503599627370497,1125899906842624/4503599627370497,0,"
                       "1125899906842624/4503599627370497,1125899906842624/4503599627370497,0)", context),
            precision, context));
    }
    Context context;
    const auto one = expression("1", context);
    const auto input = value(matrix(2, 2, {one, one, one,
        value(import_binary64(1.0000000000000002, context))}, context));
    CHECK(decided(la::rank(input, context)) == 2);
    CHECK(rounded_components(decided(la::pseudoinverse(input, context)),
        expression("matrix(2,2,4503599627370497,-4503599627370496,-4503599627370496,4503599627370496)", context),
        15, context));
    return true;
}


bool quadratic_classifications() {
    Context context;
    const std::pair<const char *, Classification> cases[] = {
        {"matrix(1,1,0)", Classification::PositiveSemidefinite},
        {"matrix(2,2,0,0,0,0)", Classification::PositiveSemidefinite},
        {"matrix(2,2,2,-1,-1,2)", Classification::PositiveDefinite},
        {"matrix(2,2,-2,1,1,-2)", Classification::NegativeDefinite},
        {"matrix(2,2,1,2,2,4)", Classification::PositiveSemidefinite},
        {"matrix(2,2,-1,-2,-2,-4)", Classification::NegativeSemidefinite},
        {"matrix(2,2,1,2,2,1)", Classification::Indefinite},
        {"matrix(2,2,0,1,1,0)", Classification::Indefinite},
        {"matrix(2,2,0,1/7,1/7,3)", Classification::Indefinite},
        {"matrix(3,3,1,0,0,0,0,2,0,2,0)", Classification::Indefinite},
        {"matrix(3,3,0,0,0,0,2,1,0,1,3)", Classification::PositiveSemidefinite},
        {"matrix(3,3,0,0,0,0,-2,-1,0,-1,-3)", Classification::NegativeSemidefinite},
        {"matrix(2,2,1/100000000000000000000,0,0,1/7)", Classification::PositiveDefinite},
        {"matrix(2,2,sqrt(2),0,0,1)", Classification::PositiveDefinite},
        {"matrix(2,2,-sqrt(2),0,0,-1)", Classification::NegativeDefinite}
    };
    for (const auto &item : cases)
        CHECK(decided(la::classify_quadratic_form(expression(item.first, context), context)) == item.second);
    CHECK(!value(la::classify_quadratic_form(expression("matrix(0,0)", context), context)));
    const auto change = expression("matrix(3,3,1,1/3,2,0,1,-1/7,0,0,1)", context);
    CHECK(value(numeric_compare(decided(la::determinant(change, context)), expression("0", context), context)) != 0);
    for (const auto &item : std::vector<std::pair<const char *, Classification>>{
             {"matrix(3,3,1/2,0,0,0,3/7,0,0,0,5)", Classification::PositiveDefinite},
             {"matrix(3,3,-1/2,0,0,0,-3/7,0,0,0,-5)", Classification::NegativeDefinite},
             {"matrix(3,3,0,0,0,0,3/7,0,0,0,5)", Classification::PositiveSemidefinite},
             {"matrix(3,3,0,0,0,0,-3/7,0,0,0,-5)", Classification::NegativeSemidefinite},
             {"matrix(3,3,0,0,0,0,3/7,0,0,0,-5)", Classification::Indefinite}}) {
        const auto diagonal = expression(item.first, context);
        const auto transformed = decided(la::multiply(value(la::transpose(change, context)),
            decided(la::multiply(diagonal, change, context)), context));
        CHECK(decided(la::classify_quadratic_form(transformed, context)) == item.second);
    }
    return true;
}

bool stored_classifications() {
    Context context;
    const auto one = expression("1", context);
    for (const auto &item : std::vector<std::pair<double, Classification>>{
             {1.0000000000000002, Classification::PositiveDefinite},
             {1.0, Classification::PositiveSemidefinite},
             {0.9999999999999999, Classification::Indefinite}}) {
        const auto stored = value(import_binary64(item.first, context));
        CHECK(stored.precision() == 15);
        const auto input = value(matrix(2, 2, {one, one, one, stored}, context));
        CHECK(decided(la::classify_quadratic_form(input, context)) == item.second);
    }
    for (const auto precision : {15, 100}) {
        const auto tiny = value(approximate(expression("1e-1000", context), precision, context));
        CHECK(decided(la::classify_quadratic_form(value(matrix(1, 1, {tiny}, context)), context)) ==
              Classification::PositiveDefinite);
        CHECK(decided(la::classify_quadratic_form(value(matrix(1, 1, {value(negate(tiny, context))}, context)), context)) ==
              Classification::NegativeDefinite);
    }
    CHECK(decided(la::classify_quadratic_form(expression(
        "matrix(2,2,1,1,1,approximate(1.000000000000000000000000000001,100))", context), context)) ==
        Classification::PositiveDefinite);
    CHECK(decided(la::classify_quadratic_form(expression(
        "matrix(2,2,1,1,1,approximate(0.999999999999999999999999999999,100))", context), context)) ==
        Classification::Indefinite);
    CHECK(decided(la::classify_quadratic_form(value(matrix(1, 1,
        {value(import_binary64(-0.0, context))}, context)), context)) == Classification::PositiveSemidefinite);
    return true;
}

bool symbolic_classifications() {
    Context source;
    const auto x = expression("x", source);
    const auto positive = value(Assumptions::create({{x, Property::Real}, {x, Property::Positive}}, source));
    const auto negative = value(Assumptions::create({{x, Property::Real}, {x, Property::Nonnegative, false}}, source));
    const auto real = value(Assumptions::create({{x, Property::Real}}, source));
    const auto nonzero = value(Assumptions::create({{x, Property::Real}, {x, Property::Nonzero}}, source));
    Context pos({}, {}, positive), neg({}, {}, negative), unknown({}, {}, real), nz({}, {}, nonzero);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,1,1,1,x+1)", source), pos)) ==
          Classification::PositiveDefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,-1,-1,-1,x-1)", source), neg)) ==
          Classification::NegativeDefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,1,1,1,x+1)", source), neg)) ==
          Classification::Indefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(3,3,x,0,0,0,1,0,0,0,-1)", source), unknown)) ==
          Classification::Indefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,x,0,0,1)", source), pos)) == Classification::PositiveDefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,x,0,0,0)", source), pos)) == Classification::PositiveSemidefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,x,0,0,-1)", source), neg)) == Classification::NegativeDefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,x,0,0,0)", source), neg)) == Classification::NegativeSemidefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,x,0,0,1)", source), neg)) == Classification::Indefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(3,3,0,0,0,0,x,0,0,0,1)", source), pos)) ==
          Classification::PositiveSemidefinite);
    CHECK(decided(la::classify_quadratic_form(expression("matrix(2,2,0,x,x,1)", source), nz)) == Classification::Indefinite);
    CHECK(!value(la::classify_quadratic_form(expression("matrix(2,2,x,0,0,1)", source), unknown)));
    CHECK(!value(la::classify_quadratic_form(expression("matrix(2,2,0,x,x,0)", source), unknown)));
    CHECK(!value(la::classify_quadratic_form(expression("matrix(2,2,1,x,0,1)", source), unknown)));
    CHECK(!value(la::classify_quadratic_form(expression("matrix(1,1,1/x)", source), unknown)));
    return true;
}

bool domains_and_execution() {
    Context source;
    const auto a = expression("matrix(2,2,1,0,0,2)", source);
    CHECK(fails(la::classify_quadratic_form(expression("matrix(1,1,complex(0,1))", source), source), ErrorCode::Domain));
    for (const auto &input : {value(matrix(1, 1, {value(infinity(InfinitySign::Positive, source))}, source)),
                            value(matrix(1, 1, {value(infinity(InfinitySign::Negative, source))}, source))}) {
        CHECK(fails(la::pseudoinverse(input, source), ErrorCode::Domain));
        CHECK(fails(la::classify_quadratic_form(input, source), ErrorCode::Domain));
    }
    CHECK(fails(la::pseudoinverse(expression("1", source), source), ErrorCode::InvalidArgument));
    CHECK(fails(la::classify_quadratic_form(expression("1", source), source), ErrorCode::InvalidArgument));
    CHECK(fails(la::classify_quadratic_form(expression("matrix(1,2,1,2)", source), source), ErrorCode::InvalidArgument));
    CHECK(fails(la::classify_quadratic_form(expression("matrix(2,2,1,2,0,1)", source), source), ErrorCode::Domain));
    for (int kind = 0; kind < 4; ++kind) {
        Budget budget;
        if (kind == 0) budget.max_steps = 0;
        if (kind == 1) budget.max_depth = 0;
        if (kind == 2) budget.max_output_nodes = 3;
        if (kind == 3) budget.max_expansion_terms = 3;
        Context limited(budget);
        CHECK(fails(la::pseudoinverse(a, limited), ErrorCode::ResourceLimit));
        CHECK(fails(la::classify_quadratic_form(a, limited), ErrorCode::ResourceLimit));
    }
    Budget budget;
    budget.max_integer_bits = 100;
    Context bits(budget);
    CHECK(fails(la::classify_quadratic_form(expression(
        "matrix(2,2,1,1180591620717411303424,1180591620717411303424,1)", source), bits), ErrorCode::ResourceLimit));
    Context cancelled;
    cancelled.cancel();
    CHECK(fails(la::pseudoinverse(a, cancelled), ErrorCode::Cancelled));
    CHECK(fails(la::classify_quadratic_form(a, cancelled), ErrorCode::Cancelled));
    bool wrong_thread = false;
    std::thread worker([&] {
        wrong_thread = fails(la::pseudoinverse(a, source), ErrorCode::WrongThread) &&
            fails(la::classify_quadratic_form(a, source), ErrorCode::WrongThread);
    });
    worker.join();
    CHECK(wrong_thread);
    auto moved = a;
    const auto retained = std::move(moved);
    CHECK(fails(la::pseudoinverse(moved, source), ErrorCode::InvalidArgument));
    CHECK(fails(la::classify_quadratic_form(moved, source), ErrorCode::InvalidArgument));
    CHECK(same_structure(retained, a));
    const auto survivor = [] {
        Context temporary;
        return decided(la::pseudoinverse(expression("matrix(1,1,-3/7)", temporary), temporary));
    }();
    CHECK(equal(survivor, expression("matrix(1,1,-7/3)", source), source));
    return true;
}
} // namespace

int main() {
    const struct { const char *name; bool (*run)(); } tests[] = {
        {"radical_domains", radical_domains}, {"pseudoinverses", pseudoinverses},
        {"dense_rounding", dense_rounding},
        {"quadratic_classifications", quadratic_classifications}, {"stored_classifications", stored_classifications},
        {"symbolic_classifications", symbolic_classifications}, {"domains_and_execution", domains_and_execution}
    };
    for (const auto &test : tests) {
        test_name = test.name;
        test_input = "";
        test_stage = "";
        if (!test.run()) return 1;
    }
    return 0;
}
