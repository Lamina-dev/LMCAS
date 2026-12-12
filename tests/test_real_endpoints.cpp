#include <lmcas/sets.hpp>
#include <lmcas/text.hpp>
#include <lmcas/functions.hpp>

#include <cstdio>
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
static Expression expr(const char *text, Context &context) { return take(parse(text, context)); }
static Expression interval(Expression a, Expression b, Context &context, bool lower = true, bool upper = true) {
    return take(sets::interval(std::move(a), std::move(b), lower, upper, context));
}
static Verdict empty(const Expression &set, Context &context) {
    return take(sets::is_empty(set, context)).verdict();
}
static int ordered(const Expression &a, const Expression &b, int order, Context &context) {
    const auto forward = interval(a, b, context);
    const auto reverse = interval(b, a, context);
    CHECK(empty(forward, context) == (order > 0 ? Verdict::Proven : Verdict::Disproven));
    CHECK(empty(reverse, context) == (order < 0 ? Verdict::Proven : Verdict::Disproven));
    CHECK(empty(interval(a, b, context, false), context) ==
        (order >= 0 ? Verdict::Proven : Verdict::Disproven));
    const auto normalized = take(sets::normalize(forward, context));
    CHECK(normalized && normalized->child_count() == (order > 0 ? 0U : 1U));
    CHECK(take(sets::contains(forward, a, context)).verdict() ==
        (order > 0 ? Verdict::Disproven : Verdict::Proven));
    CHECK(take(sets::contains(reverse, b, context)).verdict() ==
        (order < 0 ? Verdict::Disproven : Verdict::Proven));
    return 0;
}

static int exact_endpoints() {
    struct Pair { const char *a; const char *b; int order; };
    const Pair cases[] = {
        {"9007199254740992", "9007199254740993", -1},
        {"1/3+1/6", "1/2", 0},
        {"sqrt(2)", "2", -1},
        {"-sqrt(2)", "-2", 1},
        {"sqrt(2)", "sqrt(3)", -1},
        {"1+sqrt(2)", "sqrt(3)", 1},
        {"sqrt(2)+sqrt(3)", "4", -1},
        {"1-sqrt(2)", "0", -1},
        {"1/(1+sqrt(2))", "sqrt(2)-1", 0},
        {"(1+sqrt(2))^(-1)", "sqrt(2)-1", 0},
        {"(1+sqrt(2))*(1-sqrt(2))", "-1", 0},
        {"(3+2*sqrt(2))/(1+sqrt(2))", "1+sqrt(2)", 0},
        {"(1+sqrt(2))^8", "577+408*sqrt(2)", 0},
        {"sqrt(2)^4098", "2^2049", 0},
        {"sqrt(4/9)", "2/3", 0},
        {"(2/3)^(1/2)", "sqrt(2/3)", 0},
        {"sqrt(1/3)", "sqrt(1/2)", -1},
        {"-2-sqrt(3)", "-2-sqrt(2)", -1},
        {"sin(0)", "0", 0},
        {"cos(0)", "1", 0},
        {"exp(0)", "1", 0},
        {"exp(1)", "2", 1},
        {"exp(1)", "3", -1},
        {"acos(-1)", "22/7", -1},
        {"acos(-1)", "3", 1},
        {"exp(1)-acos(-1)", "0", -1},
        {"exp(1)-2.718281828459045235360287471352662497", "0", 1},
        {"ln(1)", "0", 0},
        {"abs(-7/3)", "7/3", 0}
    };
    for (const auto &item : cases) {
        Context context;
        CHECK(ordered(expr(item.a, context), expr(item.b, context), item.order, context) == 0);
        CHECK(context.numeric_status() == 0);
    }
    Context context;
    const auto lower = expr("9007199254740992", context), upper = expr("9007199254740993", context);
    const auto points = take(sets::interval_union({interval(upper, upper, context), interval(lower, lower, context)}, context));
    const auto normalized = take(sets::normalize(points, context));
    CHECK(normalized && normalized->child_count() == 2);
    CHECK(same_structure(take(take(normalized->child(0)).child(0)), lower));
    CHECK(same_structure(take(take(normalized->child(1)).child(0)), upper));
    return 0;
}

static int stored_approximates() {
    Context context;
    const auto third = expr("1/3", context);
    const auto imported = take(import_binary64(1.0 / 3.0, context));
    CHECK(ordered(imported, third, -1, context) == 0);
    const auto exact_payload = expr("6004799503160661/18014398509481984", context);
    CHECK(ordered(imported, exact_payload, 0, context) == 0);
    const auto negative_zero = take(import_binary64(-0.0, context));
    CHECK(ordered(negative_zero, expr("0", context), 0, context) == 0);
    const auto wrapped = take(complex(imported, negative_zero, context));
    CHECK(ordered(wrapped, third, -1, context) == 0);
    const auto rounded = take(approximate(expr("1.2345", context), 3, context));
    const auto product = take(multiply(rounded, expr("2", context), context));
    CHECK(ordered(product, expr("2.46", context), 0, context) == 0);
    const auto root = expr("sqrt(2)", context);
    const auto approximate_root = take(approximate(root, 15, context));
    CHECK(ordered(root, approximate_root, -1, context) == 0);
    return 0;
}

static int root_certificates() {
    Context context;
    const auto root = expr("algebraic_root(x,1,x^2-2)", context);
    const auto same = expr("algebraic_root(t,2,(t^2-2)*(t^2-3))", context);
    const auto larger = expr("algebraic_root(x,1,x^2-3)", context);
    CHECK(ordered(root, same, 0, context) == 0);
    CHECK(ordered(root, expr("sqrt(2)", context), 0, context) == 0);
    CHECK(ordered(root, larger, -1, context) == 0);
    CHECK(ordered(expr("algebraic_root(x,0,x-1)", context), expr("1", context), 0, context) == 0);
    CHECK(ordered(expr("algebraic_root(x,0,x^5-x-1)", context), root, -1, context) == 0);
    const auto wrapped = take(complex(root, take(import_binary64(-0.0, context)), context));
    CHECK(ordered(wrapped, same, 0, context) == 0);
    const auto points = take(sets::interval_union({interval(root, root, context), interval(same, same, context)}, context));
    const auto normalized = take(sets::normalize(points, context));
    CHECK(normalized && normalized->child_count() == 1);
    CHECK(context.numeric_status() == 0);
    return 0;
}

static int domains_and_assumptions() {
    Context context;
    const auto zero = expr("0", context), one = expr("1", context), x = expr("x", context);
    const auto symbolic = interval(x, x, context);
    CHECK(!take(sets::normalize(symbolic, context)));
    CHECK(empty(symbolic, context) == Verdict::Undetermined);
    CHECK(take(sets::contains(symbolic, zero, context)).verdict() == Verdict::Undetermined);
    const auto real = take(Assumptions::create({{x, Property::Real}}, context));
    Context real_context({}, {}, real);
    CHECK(empty(symbolic, real_context) == Verdict::Disproven);
    CHECK(take(sets::contains(symbolic, x, real_context)).verdict() == Verdict::Proven);
    CHECK(!take(sets::normalize(interval(zero, x, context), real_context)));
    const auto positive = take(Assumptions::create({{x, Property::Positive}}, context));
    Context positive_context({}, {}, positive);
    CHECK(empty(interval(x, zero, context), positive_context) == Verdict::Proven);
    CHECK(empty(interval(zero, x, context), positive_context) == Verdict::Disproven);
    const auto nonreal = take(Assumptions::create({{x, Property::Real, false}}, context));
    Context nonreal_context({}, {}, nonreal);
    const auto rejected = sets::normalize(symbolic, nonreal_context);
    CHECK(!rejected && rejected.error().code == ErrorCode::Domain);
    for (const char *text : {"ln(0)", "ln(-1)", "sqrt(-1)", "complex(0,1)",
                             "algebraic_root(x,0,x^2+1)"}) {
        auto input = parse(text, context);
        const auto invalid = input ? sets::interval(std::move(input).value(), one, true, true, context) :
            Outcome<Expression>(input.error());
        CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    }
    const auto cancelled_zero = expr("sqrt(2)-sqrt(2)", context);
    auto undefined = divide(one, cancelled_zero, context);
    const auto invalid = undefined ? sets::interval(std::move(undefined).value(), one, true, true, context) :
        Outcome<Expression>(undefined.error());
    CHECK(!invalid && invalid.error().code == ErrorCode::Domain);
    auto zero_power = power(cancelled_zero, zero, context);
    const auto invalid_power = zero_power ? sets::interval(std::move(zero_power).value(), one, true, true, context) :
        Outcome<Expression>(zero_power.error());
    CHECK(!invalid_power && invalid_power.error().code == ErrorCode::Domain);
    return 0;
}

static int infinite_endpoints() {
    Context context;
    const auto negative = take(infinity(InfinitySign::Negative, context));
    const auto positive = take(infinity(InfinitySign::Positive, context));
    const auto line = interval(negative, positive, context, false, false);
    CHECK(empty(line, context) == Verdict::Disproven);
    CHECK(take(sets::normalize(line, context)).has_value());
    CHECK(take(sets::contains(line, expr("sqrt(2)", context), context)).verdict() == Verdict::Proven);
    CHECK(take(sets::contains(line, positive, context)).verdict() == Verdict::Disproven);
    CHECK(empty(interval(positive, negative, context, false, false), context) == Verdict::Proven);
    CHECK(empty(interval(positive, positive, context, false, false), context) == Verdict::Proven);
    const auto closed = sets::interval(negative, positive, true, false, context);
    CHECK(!closed && closed.error().code == ErrorCode::InvalidArgument);
    const auto x = expr("x", context);
    const auto real = take(Assumptions::create({{x, Property::Real}}, context));
    Context assumed({}, {}, real);
    CHECK(take(sets::contains(line, x, assumed)).verdict() == Verdict::Proven);
    return 0;
}

static int execution_and_lifetime() {
    const auto set = [] {
        Context context;
        return interval(expr("1/(1+sqrt(2))", context), expr("sqrt(3)", context), context);
    }();
    Context setup;
    const auto member = expr("sqrt(2)", setup);
    for (unsigned kind = 0; kind < 4; ++kind) {
        Budget budget;
        if (kind == 0) budget.max_steps = 0;
        if (kind == 1) budget.max_depth = 0;
        if (kind == 2) budget.max_output_nodes = 0;
        if (kind == 3) budget.max_integer_bits = 0;
        Context limited(budget);
        const auto result = sets::normalize(set, limited);
        CHECK(!result && result.error().code == ErrorCode::ResourceLimit);
    }
    const auto tiny = take(import_binary64(0x1p-100, setup));
    const auto third = expr("1/3", setup);
    const auto point = interval(third, third, setup);
    Budget budget;
    budget.max_integer_bits = 64;
    Context limited(budget);
    const auto too_wide = sets::contains(point, tiny, limited);
    CHECK(!too_wide && too_wide.error().code == ErrorCode::ResourceLimit);
    Context cancelled;
    cancelled.cancel();
    const auto interrupted = sets::normalize(set, cancelled);
    CHECK(!interrupted && interrupted.error().code == ErrorCode::Cancelled);
    Context owner;
    bool wrong_thread = false, shared_value = false;
    std::thread worker([&] {
        const auto wrong = sets::normalize(set, owner);
        wrong_thread = !wrong && wrong.error().code == ErrorCode::WrongThread;
        Context local;
        const auto valid = sets::contains(set, member, local);
        shared_value = valid && valid.value().verdict() == Verdict::Proven;
    });
    worker.join();
    CHECK(wrong_thread && shared_value);
    Context retry;
    CHECK(take(sets::contains(set, member, retry)).verdict() == Verdict::Proven);
    CHECK(retry.numeric_status() == 0);
    return 0;
}

int main() {
    try {
        return exact_endpoints() || stored_approximates() || root_certificates() ||
            domains_and_assumptions() || infinite_endpoints() || execution_and_lifetime();
    } catch (const Failure &failure) {
        std::fprintf(stderr, "%s (%d)\n", failure.message, static_cast<int>(failure.code));
        return 1;
    }
}
