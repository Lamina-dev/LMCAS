#pragma once

#include <lmcas/expression.hpp>
#include <string>
#include <string_view>

namespace lmcas_cli {
struct SamplingOptions {
    std::optional<std::string_view> algorithm, method, boundary;
    std::optional<std::string_view> nodes, queries, x_nodes, y_nodes, query_x, query_y;
    std::optional<std::string_view> derivative_left, derivative_right, periodic_tolerance, akima_tolerance;
};

bool sampling_option(SamplingOptions &options, std::string_view mode,
                     std::string_view option, std::string_view value);
lmcas::Outcome<std::string> sampling_command(std::string_view mode, const lmcas::Expression &input,
    const SamplingOptions &options, std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
