#pragma once

#include <lmcas/numeric_ode.hpp>
#include <lmcas/ode_classification.hpp>

#include <string>
#include <string_view>

namespace lmcas_cli {

struct OdeOptions {
    std::optional<lmcas::BindingDomain> domain;
    std::optional<std::int64_t> exponent;
    std::optional<lmcas::ode::Method> method;
    std::optional<lmcas::ode::FirstOrderKind> first_order_kind;
    std::optional<lmcas::ode::HigherOrderKind> higher_order_kind;
    std::optional<std::string_view> initial_time;
    std::optional<std::string_view> initial_state;
    std::optional<std::string_view> times;
    std::optional<std::string_view> step;
    std::optional<std::string_view> minimum_step;
    std::optional<std::string_view> maximum_step;
    std::optional<std::string_view> absolute_tolerance;
    std::optional<std::string_view> relative_tolerance;
    std::optional<std::string_view> safety;
    std::optional<std::size_t> maximum_steps;
    std::optional<std::size_t> maximum_newton_iterations;
};

lmcas::Outcome<std::string> ode_command(std::string_view mode, const lmcas::Expression &input,
    const std::vector<lmcas::Expression> &variables, const std::optional<lmcas::Expression> &right,
    const std::optional<lmcas::Expression> &third, const OdeOptions &options,
    std::int64_t precision, lmcas::Context &context);

} // namespace lmcas_cli
