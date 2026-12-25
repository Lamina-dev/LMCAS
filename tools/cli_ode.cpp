#include "cli_ode.hpp"
#include "cli_analysis.hpp"
#include "cli_common.hpp"

#include <lmcas/ode_first_order.hpp>
#include <lmcas/ode_reduction.hpp>
#include <lmcas/ode_system.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/text.hpp>

#include <cstdio>

namespace lmcas_cli {
namespace {

using lmcas::Context;
using lmcas::Expression;
using lmcas::Failure;
using lmcas::Outcome;

// Keep execution failures separate from unsupported symbolic strategies.
template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

std::vector<Expression> elements(const Expression &value) {
    if (value.kind() != lmcas::ExpressionKind::Vector)
        throw Failure{lmcas::ErrorCode::InvalidArgument, "ODE input must be a vector"};
    std::vector<Expression> result;
    result.reserve(value.child_count());
    for (std::size_t i = 0; i < value.child_count(); ++i)
        result.push_back(take(value.child(i)));
    return result;
}

void append_list(std::string &output, const std::vector<Expression> &values, Context &context) {
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) output += ',';
        output += take(lmcas::display(values[i], context));
    }
}

std::string render(const lmcas::ode::LinearFamily &family, Context &context, bool fitted = false) {
    std::string output;
    if (fitted) output = family.basis.empty() ? "linear_ivp(unique," : "linear_ivp(underdetermined,";
    output += "linear_family(local,basis(";
    append_list(output, family.basis, context);
    output += "),particular(";
    output += take(lmcas::display(family.particular, context));
    output += "))";
    if (fitted) output += ')';
    return conditional(std::move(output), family.conditions, context);
}

std::string render(const lmcas::ode::LinearFit &fit, Context &context) {
    if (const auto *conflict = std::get_if<lmcas::ode::InconsistentInitialData>(&fit))
        return conditional("linear_ivp(inconsistent)", conflict->conditions, context);
    return render(std::get<lmcas::ode::LinearFamily>(fit), context, true);
}

std::string branch(std::string output, const Expression &value,
    const std::vector<Expression> &parameters, const std::vector<lmcas::semantics::Condition> &conditions,
    Context &context) {
    output += take(lmcas::display(value, context));
    if (!parameters.empty()) {
        output += ",parameters(";
        append_list(output, parameters, context);
        output += ')';
    }
    output += ')';
    return conditional(std::move(output), conditions, context);
}

std::string render(const lmcas::ode::FirstIntegral &integral, Context &context, bool homogeneous) {
    auto output = branch("first_integral(local,", integral.value, {}, integral.conditions, context);
    if (integral.equilibria.empty()) return output;
    output.insert(0, "branches(");
    for (const auto &solution : integral.equilibria) {
        output += ',';
        output += branch(homogeneous ? "constant_ratio(" : "equilibrium(",
            solution.value, solution.parameters, solution.conditions, context);
    }
    return output + ')';
}

std::string render(const std::vector<lmcas::ode::InitialCurve> &curves, Context &context) {
    std::string output = "branches(";
    for (std::size_t i = 0; i < curves.size(); ++i) {
        if (i) output += ',';
        output += branch(curves[i].vertical_tangent ? "level_curve(local,vertical_tangent," : "level_curve(local,",
            curves[i].equation, curves[i].parameters, curves[i].conditions, context);
    }
    return output + ')';
}

std::string render(const lmcas::ode::IntegratingFactor &factor, Context &context) {
    std::string output = "integrating_factor(local,";
    output += take(lmcas::display(factor.value, context));
    output += ')';
    return conditional(std::move(output), factor.conditions, context);
}

const char *strategy_name(lmcas::ode::FirstOrderKind kind) {
    switch (kind) {
    case lmcas::ode::FirstOrderKind::Separable: return "separable";
    case lmcas::ode::FirstOrderKind::Linear: return "linear";
    case lmcas::ode::FirstOrderKind::Homogeneous: return "homogeneous";
    case lmcas::ode::FirstOrderKind::Bernoulli: return "bernoulli";
    }
    throw Failure{lmcas::ErrorCode::InternalInvariant, "unknown ODE classification strategy"};
}

std::string render(const lmcas::ode::FirstOrderClassification &classification, Context &context) {
    std::string output = "classification(";
    if (const auto *form = std::get_if<lmcas::ode::SeparatedFactors>(&classification.form)) {
        output += "separable,x_factor(" + take(lmcas::display(form->x_factor, context));
        output += "),y_factor(" + take(lmcas::display(form->y_factor, context)) + ')';
    } else if (const auto *form = std::get_if<lmcas::ode::LinearCoefficients>(&classification.form)) {
        output += "linear,p(" + take(lmcas::display(form->p, context));
        output += "),q(" + take(lmcas::display(form->q, context)) + ')';
    } else if (const auto *form = std::get_if<lmcas::ode::BernoulliCoefficients>(&classification.form)) {
        output += "bernoulli,p(" + take(lmcas::display(form->p, context));
        output += "),q(" + take(lmcas::display(form->q, context));
        output += "),exponent(" + take(lmcas::display(form->exponent, context)) + ')';
    } else {
        output += "homogeneous";
    }
    output += ')';
    return conditional(std::move(output), classification.conditions, context);
}

std::string render(const lmcas::ode::HigherOrderClassification &classification, Context &context) {
    std::string output = classification.kind == lmcas::ode::HigherOrderKind::ConstantCoefficient ?
        "classification(constant_coefficients,coefficients(" : "classification(euler,coefficients(";
    append_list(output, classification.coefficients, context);
    output += "))";
    return conditional(std::move(output), classification.conditions, context);
}

const char *stop_name(lmcas::ode::Stop value) noexcept {
    switch (value) {
    case lmcas::ode::Stop::Complete: return "complete";
    case lmcas::ode::Stop::Event: return "event";
    case lmcas::ode::Stop::StepLimit: return "step_limit";
    case lmcas::ode::Stop::StepSizeLimit: return "step_size_limit";
    case lmcas::ode::Stop::RoundoffLimit: return "roundoff_limit";
    case lmcas::ode::Stop::NewtonLimit: return "newton_limit";
    case lmcas::ode::Stop::SingularJacobian: return "singular_jacobian";
    case lmcas::ode::Stop::Stagnation: return "stagnation";
    }
    return "?";
}

void append_sample(std::string &output, const lmcas::ode::Sample &sample, Context &context) {
    output += take(lmcas::display(sample.time, context));
    output += ",vector(";
    append_list(output, sample.state, context);
    output += ')';
}

std::string render(const lmcas::ode::Solution &solution, Context &context) {
    std::string output = "ivp(stop(";
    output += stop_name(solution.stop);
    output += "),samples(";
    for (std::size_t i = 0; i < solution.samples.size(); ++i) {
        if (i) output += ',';
        output += "sample(";
        append_sample(output, solution.samples[i], context);
        output += ')';
    }
    output += "),last(";
    append_sample(output, solution.last, context);
    output += "),accepted_steps(" + std::to_string(solution.accepted_steps) +
        "),rejected_steps(" + std::to_string(solution.rejected_steps) +
        "),rhs_evaluations(" + std::to_string(solution.rhs_evaluations) +
        "),jacobian_evaluations(" + std::to_string(solution.jacobian_evaluations) +
        "),time_derivative_evaluations(" + std::to_string(solution.time_derivative_evaluations) + ')';
    output += ",local_error_norm(";
    output += solution.local_error_norm ? take(lmcas::display(*solution.local_error_norm, context)) : "none";
    output += ')';
    char status[32];
    std::snprintf(status, sizeof status, ",status(0x%04x))", static_cast<unsigned>(solution.numeric_status));
    output += status;
    return output;
}

lmcas::ode::Solution ivp(const Expression &input, const std::vector<Expression> &variables,
                       const OdeOptions &options, std::int64_t precision, Context &context) {
    if (input.kind() != lmcas::ExpressionKind::Vector)
        throw Failure{lmcas::ErrorCode::InvalidArgument, "ODE RHS must be a vector"};
    auto initial_time = take(lmcas::parse(*options.initial_time, context));
    auto initial_state = elements(take(lmcas::parse(*options.initial_state, context)));
    auto times = elements(take(lmcas::parse(*options.times, context)));
    if (initial_state.size() != input.child_count() || variables.size() != initial_state.size() + 1)
        throw Failure{lmcas::ErrorCode::InvalidArgument, "ODE state, RHS and variable dimensions must match"};
    lmcas::ode::Controls controls{
        take(lmcas::parse(*options.step, context)),
        options.minimum_step ? take(lmcas::parse(*options.minimum_step, context)) : take(lmcas::integer(0, context)),
        take(lmcas::parse(*options.absolute_tolerance, context)),
        take(lmcas::parse(*options.relative_tolerance, context)),
        *options.maximum_steps, *options.maximum_newton_iterations, std::nullopt, std::nullopt};
    if (options.maximum_step) controls.maximum_step = take(lmcas::parse(*options.maximum_step, context));
    if (options.safety) controls.safety = take(lmcas::parse(*options.safety, context));
    lmcas::ode::Callback rhs = [&input, &variables](const Expression &time,
        const std::vector<Expression> &state, Context &callback_context) -> Outcome<std::vector<Expression>> {
        try {
            std::vector<lmcas::Rule> rules;
            rules.reserve(variables.size());
            rules.push_back(take(lmcas::rule(variables.front(), time, callback_context)));
            for (std::size_t i = 0; i < state.size(); ++i)
                rules.push_back(take(lmcas::rule(variables[i + 1], state[i], callback_context)));
            return elements(take(lmcas::substitute(input, rules, callback_context)));
        } catch (const Failure &error) {
            return error;
        }
    };
    lmcas::ode::IVP request{std::move(initial_time), std::move(initial_state), std::move(times),
        *options.method, std::move(controls), std::move(rhs), {}, {}};
    return take(lmcas::ode::solve_ivp(request, precision, context));
}

} // namespace

Outcome<std::string> ode_command(std::string_view mode, const Expression &input,
    const std::vector<Expression> &variables, const std::optional<Expression> &right,
    const std::optional<Expression> &third, const OdeOptions &options,
    std::int64_t precision, Context &context) try {
    const auto domain = options.domain.value_or(lmcas::BindingDomain::Real);
    for (std::size_t i = 0; i < variables.size(); ++i)
        for (std::size_t j = 0; j < i; ++j)
            if (lmcas::same_structure(variables[i], variables[j]))
                return Failure{lmcas::ErrorCode::InvalidArgument, "ODE variables must be distinct"};
    if (mode == "ode_ivp") return render(ivp(input, variables, options, precision, context), context);
    std::optional<Expression> point;
    std::optional<Expression> state;
    std::vector<Expression> data;
    if (options.initial_time) {
        point = take(lmcas::parse(*options.initial_time, context));
        state = take(lmcas::parse(*options.initial_state, context));
        if (mode != "ode_system" && mode != "ode_laplace") {
            data = elements(*state);
            if (data.empty() || (variables.size() == 2 && data.size() != 1))
                throw Failure{lmcas::ErrorCode::InvalidArgument, "invalid symbolic ODE initial state size"};
        }
    }
    if (mode == "ode_system") {
        auto family = take(lmcas::ode::constant_system(input, variables[0], point, state, context));
        if (family) return render(*family, context, point.has_value());
    } else if (mode == "ode_laplace") {
        auto solution = take(lmcas::ode::laplace_initial_value(elements(input), *right,
            variables[0], variables[1], *point, *state, context));
        if (solution) return "laplace_ivp(" + render_transform(solution->transform, context) + ',' +
            render(solution->solution, context, true) + ')';
    } else if (mode == "ode_reduce") {
        auto solutions = take(lmcas::ode::reduce_autonomous(input, variables[0], variables[1], variables[2],
            context, point, data));
        if (solutions) {
            std::string output = "branches(";
            for (const auto &solution : *solutions) {
                if (&solution != &solutions->front()) output += ',';
                output += branch("explicit(local,", solution.value, solution.parameters, solution.conditions, context);
            }
            return output + ')';
        }
    } else if (mode == "ode_curve") {
        std::optional<std::pair<Expression, Expression>> initial;
        if (point) initial.emplace(*point, data.front());
        auto curves = take(lmcas::ode::integral_curves(input, *right, variables[0], variables[1], context, initial, domain));
        if (curves) return render(*curves, context);
    } else if (mode == "ode_constant_coefficients" || mode == "ode_euler" || mode == "ode_linear" ||
        mode == "ode_linear_first_order" || mode == "ode_variation") {
        const auto &x = variables.front();
        auto result = take(mode == "ode_constant_coefficients" ?
            lmcas::ode::constant_coefficients(elements(input), *right, x, context) :
            mode == "ode_euler" ? lmcas::ode::euler_equation(elements(input), *right, x, context) :
            mode == "ode_linear" ? lmcas::ode::linear_equation(elements(input), *right, x, context, point) :
            mode == "ode_linear_first_order" ? lmcas::ode::linear_first_order(input, *right, x, context, domain) :
            lmcas::ode::variation_of_parameters(input, *right, *third, x, context, domain));
        if (result) {
            if (!point) {
                auto output = render(*result, context);
                if (result->extensions.empty()) return output;
                output.insert(0, "branches(");
                for (const auto &extension : result->extensions)
                    output += ',' + branch("explicit(local,", extension.value, extension.parameters,
                        extension.conditions, context);
                return output + ')';
            }
            auto fit = take(lmcas::ode::fit_initial_conditions(*result, x, *point, data, context, domain));
            if (fit) return render(*fit, context);
        }
    } else if (mode == "ode_classify_first_order" || mode == "ode_recognize_first_order") {
        auto result = take(mode == "ode_classify_first_order" ?
            lmcas::ode::classify_first_order(input, variables[0], variables[1], context, domain) :
            lmcas::ode::recognize_first_order(*options.first_order_kind, input, variables[0], variables[1], context, domain));
        if (result) return render(*result, context);
    } else if (mode == "ode_classify_higher_order" || mode == "ode_recognize_higher_order") {
        const auto coefficients = elements(input);
        auto result = take(mode == "ode_classify_higher_order" ?
            lmcas::ode::classify_higher_order(coefficients, variables.front(), context) :
            lmcas::ode::recognize_higher_order(*options.higher_order_kind, coefficients, variables.front(), context));
        if (result) return render(*result, context);
    } else if (mode == "ode_recognize_exact") {
        auto result = take(lmcas::ode::recognize_exact(input, *right, variables[0], variables[1], context, domain));
        if (result) return conditional("classification(exact)", result->conditions, context);
    } else if (mode == "ode_integrating_factor") {
        auto result = take(lmcas::ode::integrating_factor(input, *right, variables[0], variables[1], context, domain));
        if (result) return render(*result, context);
    } else {
        auto result = take(mode == "ode_separable" ? lmcas::ode::separable(input, variables[0], variables[1], context, domain) :
            mode == "ode_homogeneous" ? lmcas::ode::homogeneous(input, variables[0], variables[1], context, domain) :
            mode == "ode_bernoulli" ? lmcas::ode::bernoulli(input, *right, *options.exponent, variables[0], variables[1], context, domain) :
            lmcas::ode::exact_equation(input, *right, variables[0], variables[1], context, domain));
        if (result) {
            if (!point) return render(*result, context, mode == "ode_homogeneous");
            auto curves = take(lmcas::ode::fit_initial_conditions(*result, variables[0], variables[1],
                *point, data.front(), context, domain));
            if (curves) return render(*curves, context);
        }
    }
    std::string output = "unevaluated(";
    output += mode;
    output += '(';
    output += take(lmcas::display(input, context));
    for (const auto &variable : variables) {
        output += ',';
        output += take(lmcas::display(variable, context));
    }
    if (right) output += ',' + take(lmcas::display(*right, context));
    if (third) output += ',' + take(lmcas::display(*third, context));
    if (options.exponent) output += ',' + std::to_string(*options.exponent);
    if (point) output += ",initial(" + take(lmcas::display(*point, context)) + ',' +
        take(lmcas::display(*state, context)) + ')';
    if (options.domain) output += domain == lmcas::BindingDomain::Real ? ",real" : ",complex";
    if (options.first_order_kind) output += ',' + std::string(strategy_name(*options.first_order_kind));
    if (options.higher_order_kind) output += *options.higher_order_kind == lmcas::ode::HigherOrderKind::ConstantCoefficient ?
        ",constant" : ",euler";
    output += "))";
    return output;
} catch (const Failure &error) {
    return error;
}

} // namespace lmcas_cli
