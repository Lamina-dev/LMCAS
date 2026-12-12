#include "cli_decomposition.hpp"
#include "cli_common.hpp"

#include <lmcas/numeric_linear_algebra.hpp>
#include <charconv>

namespace lmcas_cli {
namespace {
using namespace lmcas;
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
bool set(std::optional<std::string_view> &field, std::string_view value) {
    if (field) return false;
    field = value;
    return true;
}
std::string_view required(const std::optional<std::string_view> &value, const char *name) {
    if (!value) throw Failure{ErrorCode::InvalidArgument, name};
    return *value;
}
std::size_t iterations(const DecompositionOptions &options) {
    const auto text = required(options.iterations, "--max-iterations");
    std::size_t result = 0;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() || !result)
        throw Failure{ErrorCode::InvalidArgument, "iteration limit must be a positive integer"};
    return result;
}
}

bool decomposition_option(DecompositionOptions &options, std::string_view mode,
    std::string_view option, std::string_view value) {
    if (option == "--max-iterations") return set(options.iterations, value);
    if (mode == "eigen_numeric") {
        if (option == "--method") return set(options.method, value);
        if (option == "--vectors") return set(options.vectors, value);
    }
    if ((mode == "pinv_numeric" || mode == "effective_rank") && option == "--tolerance")
        return set(options.tolerance, value);
    return false;
}

Outcome<std::string> decomposition_command(std::string_view mode, const Expression &input,
    const DecompositionOptions &options, std::int64_t precision, Context &context) try {
    const auto limit = iterations(options);
    if (mode == "svd_numeric") {
        auto result = take(decomposition::svd(input, limit, precision, context));
        return "svd(left=" + display_value(result.left, context) +
            ",singular_values=" + display_value(result.singular_values, context) +
            ",right_transpose=" + display_value(result.right_transpose, context) +
            ",iterations=" + std::to_string(result.iterations) + ")";
    }
    if (mode == "eigen_numeric") {
        const auto method = required(options.method, "--method");
        if (method != "symmetric" && method != "general")
            throw Failure{ErrorCode::InvalidArgument, "eigen method must be symmetric or general"};
        const auto vectors = required(options.vectors, "--vectors");
        if (vectors != "true" && vectors != "false")
            throw Failure{ErrorCode::InvalidArgument, "--vectors must be true or false"};
        auto result = take(decomposition::eigen(input, method == "symmetric" ?
            decomposition::EigenKind::Symmetric : decomposition::EigenKind::General,
            vectors == "true", limit, precision, context));
        auto output = "eigen(values=" + display_value(result.values, context);
        if (result.vectors) output += ",vectors=" + display_value(*result.vectors, context);
        return output + ",iterations=" + std::to_string(result.iterations) + ")";
    }
    auto tolerance = take(parse(required(options.tolerance, "--tolerance"), context));
    if (mode == "pinv_numeric")
        return display_value(take(decomposition::pseudoinverse(input, std::move(tolerance),
            limit, precision, context)), context);
    return std::to_string(take(decomposition::effective_rank(input, std::move(tolerance),
        limit, precision, context)));
} catch (const Failure &error) { return error; }
} // namespace lmcas_cli
