#pragma once

#include <lmcas/expression.hpp>
#include <optional>
#include <string>
#include <string_view>

namespace lmcas_cli {
struct TensorOptions {
    std::optional<std::string_view> right, shape, indices, axes, left_axes, right_axes;
    std::optional<std::string_view> axis, operation, begin, end, keepdims;
};
bool tensor_operation(std::string_view mode) noexcept;
bool tensor_option(TensorOptions &options, std::string_view mode,
    std::string_view option, std::string_view value);
lmcas::Outcome<std::string> tensor_command(std::string_view mode,
    const lmcas::Expression &input, const TensorOptions &options,
    std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
