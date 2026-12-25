#pragma once

#include <lmcas/numeric_optimization.hpp>
#include <string>
#include <string_view>

namespace lmcas_cli {

struct OptimizationOptions {
    std::string_view initial;
    std::string_view jacobian;
    std::string_view gradient;
    std::string_view absolute_tolerance;
    std::string_view relative_tolerance;
    std::string_view maximum_iterations;
    std::string_view maximum_trials;
    std::string_view lbfgs_memory;
    std::string_view initial_damping;
    std::string_view lower;
    std::string_view upper;
};

bool optimization_option(OptimizationOptions &options, std::string_view mode,
                         std::string_view option, std::string_view value);
lmcas::Outcome<std::string> optimization_command(std::string_view mode, lmcas::Expression input,
    const std::vector<lmcas::Expression> &variables, const OptimizationOptions &options,
    std::int64_t precision, lmcas::Context &context);

} // namespace lmcas_cli
