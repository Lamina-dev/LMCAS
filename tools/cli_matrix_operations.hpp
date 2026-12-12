#pragma once

#include <lmcas/expression.hpp>
#include <optional>
#include <string>
#include <string_view>

namespace lmcas_cli {
struct MatrixOptions {
    std::optional<std::string_view> right, exponent, operation, upper, unit;
    std::optional<std::string_view> lower, permutation, orthogonal;
};
bool matrix_operation(std::string_view mode) noexcept;
bool matrix_option(MatrixOptions &options, std::string_view mode,
    std::string_view option, std::string_view value);
lmcas::Outcome<std::string> matrix_command(std::string_view mode,
    const lmcas::Expression &input, const MatrixOptions &options,
    std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
