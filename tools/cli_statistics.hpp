#pragma once

#include <lmcas/expression.hpp>
#include <optional>
#include <string>
#include <string_view>

namespace lmcas_cli {
struct StatisticsOptions {
    std::optional<std::string_view> method, paired, probability, bins;
    std::optional<std::string_view> family, operation, argument, count, trials, maximum_iterations;
};
bool statistics_option(StatisticsOptions &options, std::string_view mode,
                       std::string_view option, std::string_view value);
lmcas::Outcome<std::string> statistics_command(std::string_view mode, const lmcas::Expression &input,
    const StatisticsOptions &options, std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
