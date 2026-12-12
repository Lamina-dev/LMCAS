#pragma once

#include <lmcas/semantics.hpp>
#include <string>
#include <string_view>

namespace lmcas_cli {
lmcas::Outcome<std::string> geometry_command(std::string_view mode, const lmcas::Expression &input,
    const std::vector<lmcas::Expression> &variables, const std::optional<lmcas::Expression> &right,
    const std::optional<lmcas::Expression> &third, std::optional<std::size_t> order,
    std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
