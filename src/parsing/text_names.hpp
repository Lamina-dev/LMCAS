#pragma once

#include <array>
#include <string_view>

namespace lmcas::detail {
inline constexpr std::array<std::string_view, 4> text_constants{"pi", "e", "phi", "I"};

inline std::size_t text_constant(std::string_view name) noexcept {
    for (std::size_t i = 0; i < text_constants.size(); ++i)
        if (text_constants[i] == name) return i;
    return text_constants.size();
}
} // namespace lmcas::detail
