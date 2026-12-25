#pragma once

#include <lmcas/expression.hpp>
#include <optional>
#include <string>
#include <string_view>

namespace lmcas_cli {
struct SparseOptions {
    std::optional<std::string_view> rows, columns, epsilon, right, row, column, scalar, method;
    std::optional<std::string_view> absolute_tolerance, relative_tolerance, maximum_iterations;
    std::optional<std::string_view> restart, preconditioner, drop_tolerance, maximum_fill, initial;
    std::optional<std::string_view> maximum_sweeps, tolerance;
};
bool sparse_operation(std::string_view mode) noexcept;
bool sparse_option(SparseOptions &options, std::string_view mode,
    std::string_view option, std::string_view value);
lmcas::Outcome<std::string> sparse_command(std::string_view mode,
    const lmcas::Expression &input, const SparseOptions &options,
    std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
