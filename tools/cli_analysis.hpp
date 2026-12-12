#pragma once

#include <lmcas/expression.hpp>
#include <lmcas/transforms.hpp>

#include <string>
#include <string_view>

namespace lmcas_cli {
std::string render_transform(const lmcas::analysis::Transform &result, lmcas::Context &context);
lmcas::Outcome<std::string> analysis_command(std::string_view mode, const lmcas::Expression &input,
    const std::vector<lmcas::Expression> &variables, const std::optional<lmcas::Expression> &right,
    std::optional<std::size_t> order, std::optional<std::size_t> negative_order, lmcas::Context &context);
lmcas::Outcome<std::string> complex_command(std::string_view mode, const lmcas::Expression &input,
    const std::vector<lmcas::Expression> &variables, const std::optional<lmcas::Expression> &right,
    const std::optional<lmcas::Expression> &third, std::optional<std::size_t> order,
    std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
