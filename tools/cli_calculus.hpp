#pragma once

#include <lmcas/geometric_calculus.hpp>
#include <string>
#include <string_view>

namespace lmcas_cli {
lmcas::Outcome<std::string> calculus_command(std::string_view mode, const lmcas::Expression &input,
    const std::vector<lmcas::Expression> &variables, const std::optional<lmcas::Expression> &right,
    const std::vector<lmcas::IntegrationDomain> &domains,
    std::optional<lmcas::calculus::RevolutionAxis> axis, std::optional<lmcas::solve::RootDomain> root_domain,
    std::int64_t precision, lmcas::Context &context);
} // namespace lmcas_cli
