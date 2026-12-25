#include "cli_tensor.hpp"
#include "cli_common.hpp"

#include <lmcas/tensor.hpp>
#include <limits>
#include <numeric>

namespace lmcas_cli {
namespace {
using namespace lmcas;
namespace tn = lmcas::tensor;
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
tn::Elementwise operation(std::string_view value) {
    if (value == "add") return tn::Elementwise::Add;
    if (value == "subtract") return tn::Elementwise::Subtract;
    if (value == "multiply") return tn::Elementwise::Multiply;
    if (value == "divide") return tn::Elementwise::Divide;
    if (value == "power") return tn::Elementwise::Power;
    throw Failure{ErrorCode::InvalidArgument, "unknown tensor elementwise operation"};
}
std::optional<tn::Reduction> reduction(std::string_view mode) {
    if (mode == "tensor_sum_axis" || mode == "tensor_sum") return tn::Reduction::Sum;
    if (mode == "tensor_minimum") return tn::Reduction::Minimum;
    if (mode == "tensor_maximum") return tn::Reduction::Maximum;
    if (mode == "tensor_norm") return tn::Reduction::Norm;
    return {};
}
}

bool tensor_operation(std::string_view mode) noexcept {
    return mode == "tensor_from_flat" || mode == "tensor_shape" || mode == "tensor_elements" ||
        mode == "tensor_at" || mode == "tensor_reshape" || mode == "tensor_permute" ||
        mode == "tensor_slice" || mode == "tensor_contract" || mode == "tensor_mode_product" ||
        mode == "tensor_elementwise" || mode == "tensor_scale" || reduction(mode).has_value();
}
bool tensor_option(TensorOptions &options, std::string_view mode,
    std::string_view option, std::string_view value) {
    if (option == "--right" && (mode == "tensor_contract" || mode == "tensor_mode_product" ||
        mode == "tensor_elementwise" || mode == "tensor_scale")) return set(options.right, value);
    if (option == "--shape" && (mode == "tensor_from_flat" || mode == "tensor_reshape"))
        return set(options.shape, value);
    if (option == "--axis" && mode == "tensor_mode_product") return set(options.axis, value);
    if (reduction(mode)) {
        if (option == "--axis" && !options.axes) return set(options.axis, value);
        if (option == "--axes" && !options.axis) return set(options.axes, value);
        if (option == "--keepdims") return set(options.keepdims, value);
    }
    if (option == "--indices" && mode == "tensor_at") return set(options.indices, value);
    if (option == "--axes" && mode == "tensor_permute") return set(options.axes, value);
    if (option == "--operation" && mode == "tensor_elementwise") return set(options.operation, value);
    if (mode == "tensor_contract") {
        if (option == "--left-axes") return set(options.left_axes, value);
        if (option == "--right-axes") return set(options.right_axes, value);
    }
    if (mode == "tensor_slice") {
        if (option == "--begin") return set(options.begin, value);
        if (option == "--end") return set(options.end, value);
    }
    return false;
}

Outcome<std::string> tensor_command(std::string_view mode, const Expression &input,
    const TensorOptions &options, std::int64_t precision, Context &context) try {
    const auto argument = [&](const std::optional<std::string_view> &value, const char *name) {
        return take(parse(required(value, name), context));
    };
    const auto indices = [&](const std::optional<std::string_view> &value, const char *name) {
        const auto values = argument(value, name);
        if (values.kind() != ExpressionKind::Vector)
            throw Failure{ErrorCode::InvalidArgument, "tensor control requires an integer vector"};
        std::vector<std::size_t> result;
        result.reserve(values.child_count());
        for (std::size_t i = 0; i < values.child_count(); ++i)
            result.push_back(integer_argument<std::size_t>(take(values.child(i)), context));
        return result;
    };
    std::optional<Expression> result;
    if (mode == "tensor_from_flat") result = take(tn::from_flat(input, indices(options.shape, "--shape"), context));
    else if (mode == "tensor_shape") {
        const auto shape = input.shape();
        if (!shape || (shape->kind != ShapeKind::Tensor && shape->kind != ShapeKind::Matrix &&
                       shape->kind != ShapeKind::Scalar))
            throw Failure{ErrorCode::InvalidArgument, "tensor_shape requires a tensor"};
        std::vector<Expression> dimensions;
        if (shape->kind == ShapeKind::Matrix) {
            for (const auto dimension : {shape->rows, shape->cols}) {
                if (dimension > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()))
                    throw Failure{ErrorCode::InvalidArgument, "tensor dimension out of range"};
                dimensions.push_back(take(integer(static_cast<std::int64_t>(dimension), context)));
            }
        } else if (shape->dimensions) {
            dimensions.reserve(shape->dimensions->size());
            for (const auto dimension : *shape->dimensions)
                dimensions.push_back(take(integer(static_cast<std::int64_t>(dimension), context)));
        }
        result = take(vector(std::move(dimensions), context));
    }
    else if (mode == "tensor_elements") result = take(tn::elements(input, context));
    else if (mode == "tensor_at") result = take(tn::element_at(input, indices(options.indices, "--indices"), context));
    else if (mode == "tensor_reshape") result = take(tn::reshape(input, indices(options.shape, "--shape"), context));
    else if (mode == "tensor_permute") result = take(tn::permute(input, indices(options.axes, "--axes"), context));
    else if (mode == "tensor_slice") result = take(tn::slice(input,
        indices(options.begin, "--begin"), indices(options.end, "--end"), context));
    else if (mode == "tensor_contract") result = take(tn::contract(input, argument(options.right, "--right"),
        indices(options.left_axes, "--left-axes"), indices(options.right_axes, "--right-axes"), context));
    else if (mode == "tensor_mode_product") result = take(tn::mode_product(input,
        argument(options.right, "--right"), integer_argument<std::size_t>(argument(options.axis, "--axis"), context), context));
    else if (mode == "tensor_elementwise") result = take(tn::elementwise(input,
        argument(options.right, "--right"), operation(required(options.operation, "--operation")), context));
    else if (mode == "tensor_scale") result = take(tn::scale(input, argument(options.right, "--right"), context));
    else if (options.axis || options.axes || options.keepdims || mode == "tensor_sum_axis") {
        if (options.keepdims && *options.keepdims != "true" && *options.keepdims != "false")
            throw Failure{ErrorCode::InvalidArgument, "tensor keepdims requires true or false"};
        std::vector<std::size_t> axes;
        if (options.axes) axes = indices(options.axes, "--axes");
        else if (options.axis || mode == "tensor_sum_axis")
            axes.push_back(integer_argument<std::size_t>(argument(options.axis, "--axis"), context));
        else {
            const auto shape = input.shape();
            if (!shape || (shape->kind != ShapeKind::Tensor && shape->kind != ShapeKind::Matrix))
                throw Failure{ErrorCode::InvalidArgument, "operation requires an explicit tensor"};
            axes.resize(shape->dimensions ? shape->dimensions->size() : 2);
            std::iota(axes.begin(), axes.end(), std::size_t{0});
        }
        result = take(tn::reduce(input, *reduction(mode), axes, options.keepdims == "true", context));
    }
    else if (mode == "tensor_norm") result = take(tn::norm(input, context));
    else if (mode == "tensor_sum") result = take(tn::sum(input, context));
    else if (mode == "tensor_minimum") result = take(tn::minimum(input, context));
    else if (mode == "tensor_maximum") result = take(tn::maximum(input, context));
    if (result) return display_value(std::move(*result), context, precision);
    return display_pending(mode, input, {
        {"right", &options.right}, {"shape", &options.shape}, {"indices", &options.indices},
        {"axes", &options.axes}, {"left_axes", &options.left_axes}, {"right_axes", &options.right_axes},
        {"axis", &options.axis}, {"keepdims", &options.keepdims}, {"operation", &options.operation},
        {"begin", &options.begin}, {"end", &options.end}}, context, precision);
} catch (const Failure &error) { return error; }
} // namespace lmcas_cli
