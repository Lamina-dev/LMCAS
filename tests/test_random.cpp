#include <lmcas/random.hpp>
#include <lmcas/text.hpp>

#include <cstdio>
#include <limits>
#include <optional>

#define CHECK(condition) do { if (!(condition)) { \
    std::fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); return false; \
} } while (false)

namespace {
using namespace lmcas;
constexpr std::uint64_t seed = UINT64_C(0x0123456789abcdef);
constexpr std::uint64_t first = UINT64_C(0xa2c2a42038d4ec3d);
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
Expression value(const char *text, Context &context) { return take(parse(text, context)); }
Budget budget() { Budget result; result.max_steps = 200'000'000; return result; }
bool equal(const Expression &actual, const char *expected, Context &context) {
    return take(numeric_compare(actual, value(expected, context), context)) == 0;
}
bool near(const Expression &actual, const char *expected, std::int64_t precision, Context &context) {
    auto stored = take(exact(take(display(actual, context)), context));
    auto difference = take(subtract(stored, value(expected, context), context));
    return take(numeric_compare(difference, value(precision == 15 ? "1e-13" : "1e-98", context), context)) < 0 &&
        take(numeric_compare(difference, value(precision == 15 ? "-1e-13" : "-1e-98", context), context)) > 0;
}

bool lifetime_and_streams() {
    std::optional<random::Generator> retained;
    {
        Context temporary;
        retained.emplace(take(random::Generator::create(seed, temporary)));
    }
    Context context;
    auto copy = take(retained->clone(context));
    CHECK(take(retained->next(context)) == first && take(copy.next(context)) == first);
    CHECK(take(copy.integer(7, 7, context)) == 7);
    CHECK(take(copy.next(context)) == UINT64_C(0x05fc25d0738e7b0f));
    take(copy.seed(seed, context));
    take(copy.jump(context));
    CHECK(take(copy.next(context)) == UINT64_C(0xa6c7c7bc2f6f5f50));
    take(copy.seed(seed, context));
    take(copy.long_jump(context));
    CHECK(take(copy.next(context)) == UINT64_C(0x72d1ee527e23c070));
    take(copy.seed(seed, context));
    CHECK(take(copy.integer(INT64_MIN, INT64_MAX, context)) == static_cast<std::int64_t>(first - (UINT64_C(1) << 63)));
    auto moved = std::move(copy);
    auto invalid = copy.next(context);
    CHECK(!invalid && invalid.error().code == ErrorCode::InvalidArgument);
    CHECK(take(moved.next(context)) == UINT64_C(0x05fc25d0738e7b0f));
    return true;
}

bool independent_samples() {
    using D = random::Distribution;
    for (const auto precision : {15, 100}) {
        Context context(budget());
        auto generator = take(random::Generator::create(seed, context));
        auto uniform = take(generator.sample({D::Uniform, {value("0", context), value("1", context)}}, precision, context));
        CHECK(uniform.precision() == precision);
        CHECK(equal(uniform, precision == 15 ? "0.635782487742136" :
            "0.6357824877421369180515244456957539702296080209983865059300587796811354191344996187803666949619772998", context));
        take(generator.seed(seed, context));
        auto normal = take(generator.sample({D::Normal, {value("0", context), value("1", context)}}, precision, context));
        CHECK(normal.precision() == precision && near(normal, precision == 15 ?
            "-1.16097111528958356681336092248347174236345370044024213130806028658052636492465613715449924392502186200677883939594808" :
            "-0.544269418312708743281778342932981858826835737274369662289015044444675065421118637413419992868541425403236640367910307", precision, context));
        take(generator.seed(seed, context));
        auto exponential = take(generator.sample({D::Exponential, {value("2", context)}}, precision, context));
        CHECK(exponential.precision() == precision && near(exponential, precision == 15 ?
            "0.877776405178837845203231245745955835150158198197042260381981479198653737738813515639119660667021831369416562588422282" :
            "0.877776405178837845097443558062794953824774033407382854007736564621573612345204043820446897359498148049790189812479253", precision, context));
        take(generator.seed(seed, context));
        auto poisson = take(generator.sample({D::Poisson, {value("2.5", context)}}, precision, context));
        CHECK(poisson.precision() == 0 && equal(poisson, "1", context));
        take(generator.seed(seed, context));
        auto binomial = take(generator.sample({D::Binomial, {value("0.3", context)}, 8}, precision, context));
        CHECK(binomial.precision() == 0 && equal(binomial, "1", context));
        take(generator.seed(seed, context));
        auto endpoint = take(generator.sample({D::Binomial, {value("1", context)}, std::numeric_limits<std::size_t>::max()}, precision, context));
        CHECK(endpoint.precision() == 0 && equal(endpoint, std::to_string(std::numeric_limits<std::size_t>::max()).c_str(), context));
        CHECK(take(generator.next(context)) == first);
    }
    return true;
}

bool vectors_and_selection() {
    Context context(budget());
    auto generator = take(random::Generator::create(seed, context));
    auto scalar = take(generator.clone(context));
    const auto lo = value("1/3", context), hi = value("7/5", context);
    auto batch = take(generator.uniform_vector(4, lo, hi, 100, context));
    CHECK(batch.kind() == ExpressionKind::Vector && batch.child_count() == 4);
    for (std::size_t i = 0; i < 4; ++i) {
        auto expected = take(scalar.sample({random::Distribution::Uniform, {lo, hi}}, 100, context));
        CHECK(take(numeric_compare(take(batch.child(i)), expected, context)) == 0);
        CHECK(take(batch.child(i)).precision() == 100);
    }
    CHECK(take(generator.next(context)) == take(scalar.next(context)));
    take(generator.seed(seed, context));
    auto empty = take(generator.uniform_vector(0, lo, hi, 100, context));
    CHECK(empty.child_count() == 0 && take(generator.next(context)) == first);
    take(generator.seed(seed, context));
    auto input = value("vector(x,1/3,2,3,4)", context);
    auto output = take(generator.shuffled(input, context));
    const std::size_t expected[] = {1, 0, 4, 3, 2};
    for (std::size_t i = 0; i < 5; ++i)
        CHECK(take(encode(take(output.child(i)), context)) == take(encode(take(input.child(expected[i])), context)));
    take(generator.seed(seed, context));
    auto selected = take(generator.choice(input, context));
    CHECK(equal(selected, "2", context));
    take(generator.seed(seed, context));
    auto singleton = value("vector(x)", context);
    CHECK(take(encode(take(generator.choice(singleton, context)), context)) == take(encode(value("x", context), context)));
    CHECK(take(generator.next(context)) == first);
    return true;
}

bool failures_and_late_import() {
    Context setup;
    auto generator = take(random::Generator::create(seed, setup));
    const auto lo = value("0", setup), hi = value("1", setup);
    const random::Request uniform{random::Distribution::Uniform, {lo, hi}};
    auto missing = generator.sample({random::Distribution::Normal, {lo}}, 15, setup);
    CHECK(!missing && missing.error().code == ErrorCode::InvalidArgument);
    auto precision = generator.sample(uniform, 0, setup);
    CHECK(!precision && precision.error().code == ErrorCode::InvalidArgument);
    auto bounds = generator.sample({random::Distribution::Uniform, {hi, lo}}, 15, setup);
    CHECK(!bounds && bounds.error().code == ErrorCode::InvalidArgument);
    auto choice = generator.choice(value("vector()", setup), setup);
    CHECK(!choice && choice.error().code == ErrorCode::InvalidArgument);
    auto wrong_shape = generator.shuffled(lo, setup);
    CHECK(!wrong_shape && wrong_shape.error().code == ErrorCode::InvalidArgument);
    Context cancelled; cancelled.cancel();
    auto stopped = generator.sample(uniform, 100, cancelled);
    CHECK(!stopped && stopped.error().code == ErrorCode::Cancelled);
    CHECK(take(generator.next(setup)) == first);
    for (const bool batch : {false, true}) {
        take(generator.seed(seed, setup));
        Context measured;
        auto expected = batch ? take(generator.uniform_vector(3, lo, hi, 100, measured)) :
            take(generator.sample(uniform, 100, measured));
        auto limits = budget(); limits.max_steps = measured.steps_used() - 1;
        take(generator.seed(seed, setup));
        Context limited(limits);
        auto failed = batch ? generator.uniform_vector(3, lo, hi, 100, limited) : generator.sample(uniform, 100, limited);
        CHECK(!failed && failed.error().code == ErrorCode::ResourceLimit);
        CHECK(take(generator.next(setup)) == first);
        take(generator.seed(seed, setup));
        Context recovery;
        auto actual = batch ? take(generator.uniform_vector(3, lo, hi, 100, recovery)) :
            take(generator.sample(uniform, 100, recovery));
        CHECK(take(encode(actual, setup)) == take(encode(expected, setup)));
    }
    return true;
}
}

int main() {
    try { return lifetime_and_streams() && independent_samples() && vectors_and_selection() && failures_and_late_import() ? 0 : 1; }
    catch (const lmcas::Failure &error) { std::fprintf(stderr, "%s\n", error.message); return 1; }
}
