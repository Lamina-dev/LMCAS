#pragma once

#include <lmcas/numeric_quadrature.hpp>
#include <lmcas/numeric_root.hpp>
#include <string>
#include <string_view>

namespace lmcas_cli {

struct NumericOptions {
    std::optional<std::string_view> method, lower, upper, initial, second_initial, derivative;
    std::optional<std::string_view> absolute_tolerance, relative_tolerance, residual_tolerance;
    std::optional<std::string_view> step_absolute_tolerance, step_relative_tolerance;
    std::optional<std::string_view> minimum_derivative, derivative_step;
    std::optional<std::string_view> minimum_width;
    std::optional<std::size_t> panels, order, maximum_depth, maximum_levels, maximum_evaluations;
    std::optional<std::size_t> maximum_iterations, maximum_roots;
    std::optional<std::size_t> maximum_intervals;
};

bool numeric_option(NumericOptions &options, std::string_view mode,
                    std::string_view option, std::string_view value);
lmcas::Outcome<std::string> numeric_command(std::string_view mode, const lmcas::Expression &input,
    const lmcas::Expression &variable, const NumericOptions &options,
    std::int64_t precision, lmcas::Context &context);

} // namespace lmcas_cli
