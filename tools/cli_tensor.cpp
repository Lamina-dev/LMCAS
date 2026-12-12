#include "cli_tensor.hpp"
#include "cli_common.hpp"

#include <lmcas/tensor.hpp>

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
}

bool tensor_operation(std::string_view mode) noexcept {
    return mode == "tensor_from_flat" || mode == "tensor_shape" || mode == "tensor_elements" ||
        mode == "tensor_at" || mode == "tensor_reshape" || mode == "tensor_permute" ||
        mode == "tensor_slice" || mode == "tensor_contract" || mode == "tensor_mode_product" ||
        mode == "tensor_elementwise" || mode == "tensor_scale" || mode == "tensor_norm" ||
        mode == "tensor_sum" || mode == "tensor_minimum" || mode == "tensor_maximum" ||
        mode == "tensor_sum_axis";
}
bool tensor_option(TensorOptions &options, std::string_view mode,
    std::string_view option, std::string_view value) {
    if (option == "--right" && (mode == "tensor_contract" || mode == "tensor_mode_product" ||
        mode == "tensor_elementwise" || mode == "tensor_scale")) return set(options.right, value);
    if (option == "--shape" && (mode == "tensor_from_flat" || mode == "tensor_reshape"))
        return set(options.shape, value);
    if (option == "--axis" && (mode == "tensor_mode_product" || mode == "tensor_sum_axis"))
        return set(options.axis, value);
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
        if (!shape || shape->kind != ShapeKind::Tensor)
            throw Failure{ErrorCode::InvalidArgument, "tensor_shape requires a tensor"};
        std::vector<Expression> dimensions;
        dimensions.reserve(shape->dimensions->size());
        for (const auto dimension : *shape->dimensions)
            dimensions.push_back(take(integer(static_cast<std::int64_t>(dimension), context)));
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
    else if (mode == "tensor_norm") result = take(tn::norm(input, context));
    else if (mode == "tensor_sum") result = take(tn::sum(input, context));
    else if (mode == "tensor_minimum") result = take(tn::minimum(input, context));
    else if (mode == "tensor_maximum") result = take(tn::maximum(input, context));
    else if (mode == "tensor_sum_axis") result = take(tn::sum_axis(input,
        integer_argument<std::size_t>(argument(options.axis, "--axis"), context), context));
    if (result) return display_value(std::move(*result), context, precision);
    return display_pending(mode, input, {
        {"right", &options.right}, {"shape", &options.shape}, {"indices", &options.indices},
        {"axes", &options.axes}, {"left_axes", &options.left_axes}, {"right_axes", &options.right_axes},
        {"axis", &options.axis}, {"operation", &options.operation},
        {"begin", &options.begin}, {"end", &options.end}}, context, precision);
} catch (const Failure &error) { return error; }
} // namespace lmcas_cli
