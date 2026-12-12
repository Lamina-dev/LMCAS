#pragma once

#include <lmcas/expression.hpp>
#include <optional>
#include <string>
#include <string_view>

namespace lmcas_cli {
struct RandomOptions {
    std::optional<std::string_view> seed, family, count, trials, jump, long_jump, lower, upper;
};
bool random_option(RandomOptions &options, std::string_view mode,
    std::string_view option, std::string_view value);
lmcas::Outcome<std::string> random_command(std::string_view mode, const lmcas::Expression &input,
    const RandomOptions &options, std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
