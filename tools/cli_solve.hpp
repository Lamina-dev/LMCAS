#pragma once

#include <lmcas/expression.hpp>
#include <string>
#include <string_view>

namespace lmcas_cli {
lmcas::Outcome<std::string> solve_command(std::string_view mode, const lmcas::Expression &input,
    const lmcas::Expression &variable, lmcas::Context &context);
} // namespace lmcas_cli
