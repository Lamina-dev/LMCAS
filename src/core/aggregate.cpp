#include "expression_internal.hpp"
#include "units/quantity_internal.hpp"

namespace lmcas::detail {

Outcome<Expression> evaluate_aggregate(Expression value, Execution &execution, std::int64_t participating_precision) {
    auto checked = measure(value, execution);
    if (!checked) return checked.error();
    const auto shape = value.shape();
    if (!shape || (shape->kind != ShapeKind::Vector && shape->kind != ShapeKind::Matrix && shape->kind != ShapeKind::Tensor) ||
        value.kind() == Kind::Vector || value.kind() == Kind::Matrix || value.kind() == Kind::Tensor) return value;
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    const auto &data = *compound(*ExpressionAccess::get(value));
    const auto kind = value.kind();
    const auto &left = data.children[0];
    if (left.quantity()) {
        if (kind == Kind::Negate || kind == Kind::Approximate)
            return unary(kind, left, value.precision(), execution);
        if (kind == Kind::RoundResult) return round_result(left, value.precision(), execution);
    }
    if (kind >= Kind::Add && kind <= Kind::Power &&
        (left.quantity() || data.children[1].quantity()))
        return quantity_binary(kind, left, data.children[1], execution.context(), participating_precision);
    const auto literal = [](const Expression &operand) {
        return operand.shape() == Shape{} || operand.kind() == Kind::Vector ||
            operand.kind() == Kind::Matrix || operand.kind() == Kind::Tensor;
    };
    for (const auto &operand : data.children) {
        checked = execution.step();
        if (!checked) return checked.error();
        if (!literal(operand)) return value;
    }
    if (kind == Kind::Approximate) return unary(kind, left, value.precision(), execution);
    if (kind == Kind::RoundResult) return round_result(left, value.precision(), execution);
    if (kind != Kind::Negate && kind != Kind::Add && kind != Kind::Subtract &&
        kind != Kind::Multiply && kind != Kind::Divide) return value;
    if (kind == Kind::Multiply && left.kind() == Kind::Matrix &&
        !(data.children[1].shape() == Shape{})) {
        auto result = matrix_product(left, data.children[1], execution.context(), participating_precision);
        if (!result) return result.error();
        return result.value() ? std::move(*result.value()) : std::move(value);
    }
    const auto &elements = left.shape() == Shape{} ? data.children[1] : left;
    const auto count = elements.child_count();
    checked = execution.terms(count);
    if (!checked) return checked.error();
    std::vector<Expression> output;
    output.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        checked = execution.step();
        if (!checked) return checked.error();
        auto a = left.shape() == Shape{} ? Outcome<Expression>(left) : left.child(i);
        if (!a) return a.error();
        auto result = [&]() -> Outcome<Expression> {
            if (kind == Kind::Negate) return unary(kind, std::move(a).value(), 0, execution);
            const auto &right = data.children[1];
            auto b = right.shape() == Shape{} ? Outcome<Expression>(right) : right.child(i);
            if (!b) return b.error();
            return binary(kind, std::move(a).value(), std::move(b).value(), execution, participating_precision);
        }();
        if (!result) return result.error();
        output.push_back(std::move(result).value());
    }
    if (shape->kind == ShapeKind::Tensor)
        return checked_compound(Kind::Tensor, std::move(output), 0, 0, 0, execution, shape->dimensions);
    return checked_compound(shape->kind == ShapeKind::Vector ? Kind::Vector : Kind::Matrix,
        std::move(output), shape->rows, shape->cols, 0, execution);
}

} // namespace lmcas::detail
