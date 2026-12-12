#include "cli_sampling.hpp"
#include "cli_common.hpp"

#include <lmcas/fft.hpp>
#include <lmcas/interpolation.hpp>

namespace lmcas_cli {
namespace {
using namespace lmcas;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
bool set(std::optional<std::string_view> &field, std::string_view value) {
    if (field) return false;
    field = value;
    return true;
}
std::string_view required(const std::optional<std::string_view> &value, const char *name) {
    if (!value) throw Failure{ErrorCode::InvalidArgument, name};
    return *value;
}
Expression parsed(const std::optional<std::string_view> &value, const char *name, Context &context) {
    return take(parse(required(value, name), context));
}
std::optional<Expression> parsed(const std::optional<std::string_view> &value, Context &context) {
    if (value) return take(parse(*value, context));
    return std::nullopt;
}
interpolation::Method method(std::string_view name) {
    using M = interpolation::Method;
    if (name == "linear") return M::Linear;
    if (name == "lagrange") return M::Lagrange;
    if (name == "spline") return M::CubicSpline;
    if (name == "pchip") return M::PCHIP;
    if (name == "akima") return M::Akima;
    throw Failure{ErrorCode::InvalidArgument, "unknown interpolation method"};
}
interpolation::Boundary boundary(std::string_view name) {
    using B = interpolation::Boundary;
    if (name == "natural") return B::Natural;
    if (name == "clamped") return B::Clamped;
    if (name == "not_a_knot") return B::NotAKnot;
    if (name == "periodic") return B::Periodic;
    throw Failure{ErrorCode::InvalidArgument, "unknown spline boundary"};
}
} // namespace

bool sampling_option(SamplingOptions &options, std::string_view mode,
                     std::string_view option, std::string_view value) {
    if (mode == "fft" || mode == "inverse_fft")
        return option == "--algorithm" && set(options.algorithm, value);
    if (mode == "fft_pad") return false;
    if (option == "--method") return set(options.method, value);
    if (mode == "interpolate_grid") {
        if (option == "--x-nodes") return set(options.x_nodes, value);
        if (option == "--y-nodes") return set(options.y_nodes, value);
        if (option == "--query-x") return set(options.query_x, value);
        if (option == "--query-y") return set(options.query_y, value);
        return false;
    }
    if (option == "--nodes") return set(options.nodes, value);
    if (option == "--query") return set(options.queries, value);
    if (option == "--boundary") return set(options.boundary, value);
    if (option == "--derivative-left") return set(options.derivative_left, value);
    if (option == "--derivative-right") return set(options.derivative_right, value);
    if (option == "--periodic-tolerance") return set(options.periodic_tolerance, value);
    if (option == "--akima-tolerance") return set(options.akima_tolerance, value);
    return false;
}

Outcome<std::string> sampling_command(std::string_view mode, const Expression &input,
    const SamplingOptions &options, std::int64_t precision, Context &context) try {
    if (mode == "fft_pad") return display_value(take(fft::pad_radix4(input, precision, context)), context);
    if (mode == "fft" || mode == "inverse_fft") {
        auto algorithm = fft::Algorithm::Auto;
        if (options.algorithm) {
            if (*options.algorithm == "radix4") algorithm = fft::Algorithm::Radix4;
            else if (*options.algorithm != "auto")
                throw Failure{ErrorCode::InvalidArgument, "unknown FFT algorithm"};
        }
        const auto direction = mode == "fft" ? fft::Direction::Forward : fft::Direction::Inverse;
        return display_value(take(fft::transform(input, direction, precision, context, algorithm)), context);
    }
    const auto name = required(options.method, "--method");
    if (mode == "interpolate_grid") {
        interpolation::GridMethod selected;
        if (name == "bilinear") selected = interpolation::GridMethod::Bilinear;
        else if (name == "bicubic") selected = interpolation::GridMethod::Bicubic;
        else throw Failure{ErrorCode::InvalidArgument, "unknown grid interpolation method"};
        const interpolation::GridProblem request{selected,
            parsed(options.x_nodes, "--x-nodes", context), parsed(options.y_nodes, "--y-nodes", context), input,
            parsed(options.query_x, "--query-x", context), parsed(options.query_y, "--query-y", context)};
        return display_value(take(interpolation::evaluate_grid(request, precision, context)), context);
    }
    const interpolation::Controls controls{boundary(options.boundary.value_or("natural")),
        parsed(options.derivative_left, context), parsed(options.derivative_right, context),
        parsed(options.periodic_tolerance, context), parsed(options.akima_tolerance, context)};
    const interpolation::Problem request{method(name), controls, parsed(options.nodes, "--nodes", context),
        input, parsed(options.queries, "--query", context)};
    return display_value(take(interpolation::evaluate(request, precision, context)), context);
} catch (const Failure &error) {
    return error;
}
} // namespace lmcas_cli
