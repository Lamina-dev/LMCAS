#pragma once

#include <lmcas/expression.hpp>
#include <optional>
#include <string>
#include <string_view>

namespace lmcas_cli {
struct DecompositionOptions {
    std::optional<std::string_view> iterations, method, vectors, tolerance;
};
bool decomposition_option(DecompositionOptions &options, std::string_view mode,
    std::string_view option, std::string_view value);
lmcas::Outcome<std::string> decomposition_command(std::string_view mode,
    const lmcas::Expression &input, const DecompositionOptions &options,
    std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
