#include "cli_random.hpp"
#include "cli_common.hpp"

#include <lmcas/random.hpp>
#include <lmcas/numbers.hpp>
#include <charconv>

namespace lmcas_cli {
namespace {
using namespace lmcas;
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
bool set(std::optional<std::string_view> &field, std::string_view value) {
    if (field) return false;
    field = value;
    return true;
}
std::string_view required(const std::optional<std::string_view> &value, const char *name) {
    if (!value) throw Failure{ErrorCode::InvalidArgument, name};
    return *value;
}
template<class T> T integer(const std::optional<std::string_view> &value, const char *name) {
    const auto text = required(value, name);
    T result = 0;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
        throw Failure{ErrorCode::InvalidArgument, "random option requires an in-range decimal integer"};
    return result;
}
random::Distribution family(std::string_view name) {
    using D = random::Distribution;
    if (name == "uniform") return D::Uniform;
    if (name == "normal") return D::Normal;
    if (name == "exponential") return D::Exponential;
    if (name == "gamma") return D::Gamma;
    if (name == "beta") return D::Beta;
    if (name == "chi_squared") return D::ChiSquared;
    if (name == "student_t") return D::StudentT;
    if (name == "f") return D::F;
    if (name == "poisson") return D::Poisson;
    if (name == "binomial") return D::Binomial;
    throw Failure{ErrorCode::InvalidArgument, "unknown sampling family"};
}
}

bool random_option(RandomOptions &options, std::string_view mode,
    std::string_view option, std::string_view value) {
    if (option == "--seed") return set(options.seed, value);
    if (option == "--jump") return set(options.jump, value);
    if (option == "--long-jump") return set(options.long_jump, value);
    if (mode == "random") {
        if (option == "--family") return set(options.family, value);
        if (option == "--trials") return set(options.trials, value);
    }
    if ((mode == "random_words" || mode == "random_vector") && option == "--count")
        return set(options.count, value);
    if (mode == "random_integer") {
        if (option == "--lower") return set(options.lower, value);
        if (option == "--upper") return set(options.upper, value);
    }
    return false;
}

Outcome<std::string> random_command(std::string_view mode, const Expression &input,
    const RandomOptions &options, std::int64_t precision, Context &context) try {
    auto generator = take(random::Generator::create(integer<std::uint64_t>(options.seed, "--seed"), context));
    if (options.jump) {
        const auto count = integer<std::size_t>(options.jump, "--jump");
        for (std::size_t i = 0; i < count; ++i) take(generator.jump(context));
    }
    if (options.long_jump) {
        const auto count = integer<std::size_t>(options.long_jump, "--long-jump");
        for (std::size_t i = 0; i < count; ++i) take(generator.long_jump(context));
    }
    if (mode == "random_shuffle") return display_value(take(generator.shuffled(input, context)), context);
    if (mode == "random_choice") return display_value(take(generator.choice(input, context)), context);
    if (mode == "random") {
        random::Request request{family(required(options.family, "--family")), vector_entries(input)};
        if (request.distribution == random::Distribution::Binomial)
            request.trials = integer<std::size_t>(options.trials, "--trials");
        else if (options.trials)
            throw Failure{ErrorCode::InvalidArgument, "--trials belongs to binomial sampling"};
        return display_value(take(generator.sample(request, precision, context)), context);
    }
    const auto parameters = vector_entries(input);
    if (mode == "random_vector") {
        if (parameters.size() != 2)
            throw Failure{ErrorCode::InvalidArgument, "uniform batch requires two endpoints"};
        return display_value(take(generator.uniform_vector(integer<std::size_t>(options.count, "--count"),
            parameters[0], parameters[1], precision, context)), context);
    }
    if (!parameters.empty())
        throw Failure{ErrorCode::InvalidArgument, "integer and word commands take vector()"};
    if (mode == "random_integer")
        return std::to_string(take(generator.integer(integer<std::int64_t>(options.lower, "--lower"),
            integer<std::int64_t>(options.upper, "--upper"), context)));
    const auto count = integer<std::size_t>(options.count, "--count");
    if (count > context.budget().max_output_nodes)
        throw Failure{ErrorCode::ResourceLimit, "random word vector exceeds the output budget"};
    std::vector<Expression> values;
    values.reserve(count);
    for (std::size_t i = 0; i < count; ++i)
        values.push_back(take(numbers::from_unsigned(take(generator.next(context)), context)));
    return display_value(take(vector(std::move(values), context)), context);
} catch (const Failure &error) { return error; }
} // namespace lmcas_cli
