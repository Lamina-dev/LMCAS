#include "expression_internal.hpp"
#include "limit_internal.hpp"
#include "rounding_internal.hpp"
#include "quantity_internal.hpp"
#include "piecewise_internal.hpp"
#include "remainder_internal.hpp"
#include <lmcas/calculus.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/summation.hpp>
#include <algorithm>

namespace lmcas::detail {

Outcome<Expression> evaluate_real_power(const Number &base, const Number &exponent,
                                        std::int64_t precision, Execution &execution) {
    auto result = base.real_power(exponent, precision, execution);
    if (!result) return result.error();
    if (result.value()[1].is_zero())
        return make_number(std::move(result.value()[0]), execution);
    return make_complex(std::move(result), execution);
}

namespace {
Outcome<Expression> evaluate_complex_call(Function function, const NumericParts &parts,
    std::int64_t precision, Execution &execution, bool negative = false) {
    auto result = Number::evaluate_complex(function, *parts.real, *parts.imaginary, precision, execution, negative);
    if (!result) return result.error();
    if (function == Function::Abs || function == Function::RealPart ||
        function == Function::ImagPart || function == Function::Arg)
        return make_number(std::move(result.value()[0]), execution);
    return make_complex(std::move(result), execution);
}

bool discrete_function(Function function) noexcept {
    return function == Function::Sign || function == Function::Floor ||
        function == Function::Ceil || function == Function::Round;
}

bool real_only_numerical(Function function) noexcept {
    return discrete_function(function) || function == Function::Erf || function == Function::Erfc ||
        function == Function::Si || function == Function::Zeta ||
        function == Function::EllipticE || function == Function::EllipticK ||
        function == Function::Gamma || function == Function::LogGamma || function == Function::Digamma ||
        function == Function::LambertW || function == Function::LambertWMinusOne;
}

bool real_numerical_applicable(Function function, const Number &input) noexcept {
    if (!input.is_finite()) return true;
    if (function == Function::Ei || function == Function::Ci || function == Function::Li)
        return false;
    if (function == Function::LogGamma || function == Function::Digamma)
        return !input.is_negative() && !input.is_zero();
    return true;
}

bool symbolic_numerical(Function function) noexcept {
    return function == Function::Ei || function == Function::Ci || function == Function::Li;
}

Outcome<Expression> finish_image(Expression value, std::int64_t precision, Execution &execution, bool negative) {
    if (const auto *input = number(value))
        return make_number(input->approximate(precision, execution, negative), execution);
    if (negative) {
        auto negated = unary(Kind::Negate, std::move(value), 0, execution);
        if (!negated) return negated.error();
        value = std::move(negated).value();
    }
    return round_result(std::move(value), precision, execution);
}

Outcome<std::optional<Expression>> rounded_numeric_call(
    const Expression &value, std::int64_t precision, Execution &execution) {
    const bool negative = value.kind() == Kind::Negate;
    const auto &operand = negative ? compound(*ExpressionAccess::get(value))->children[0] : value;
    if (operand.kind() != Kind::Call || !operand.function() || operand.function() == Function::Log)
        return std::optional<Expression>{};
    const auto &arguments = compound(*ExpressionAccess::get(operand))->children;
    if (operand.function() == Function::Remainder) {
        auto result = evaluate_call(Function::Remainder, arguments, precision, execution, negative);
        if (!result) return result.error();
        return std::optional<Expression>(std::move(result).value());
    }
    for (const auto &argument : arguments) {
        auto input = numeric_parts(argument, execution);
        if (!input) return input.error();
        if (!input.value().real) return std::optional<Expression>{};
    }
    auto result = evaluate_call(*operand.function(), arguments, precision, execution, negative);
    if (!result) return result.error();
    auto numeric = numeric_parts(result.value(), execution);
    if (!numeric) return numeric.error();
    return numeric.value().real ? std::optional<Expression>(std::move(result).value()) : std::optional<Expression>{};
}
} // namespace

Outcome<Expression> evaluate_numeric(Expression value, std::int64_t precision, Execution &execution) {
    const auto *node = ExpressionAccess::get(value);
    if (!node) return Failure{ErrorCode::InvalidArgument, "moved-from expression"};
    if (node->kind == Kind::Number || node->kind == Kind::Symbol) return value;
    if (node->kind == Kind::Primitive) return value;
    if (node->kind == Kind::Piecewise) {
        Recursion recursion(execution);
        if (!recursion) return recursion.error();
        auto selected = select_piecewise(value, execution);
        if (!selected) return selected.error();
        if (!selected.value()) return value;
        return evaluate_numeric(compound(*node)->children[*selected.value()], precision, execution);
    }
    if (node->kind == Kind::NaryAdd || node->kind == Kind::NaryMultiply) {
        Recursion recursion(execution);
        if (!recursion) return recursion.error();
        const auto working = value.precision() ? value.precision() : precision;
        auto children = map_children(compound(*node)->children, [&](const Expression &child) {
            return evaluate_numeric(child, working, execution);
        });
        if (!children) return children.error();
        return evaluate_nary(node->kind, std::move(children).value(), execution);
    }
    if ((!node->shape || node->shape->kind != ShapeKind::Scalar) && node->kind != Kind::Derivative) {
        if (node->kind == Kind::Vector || node->kind == Kind::Matrix || node->kind == Kind::Tensor ||
            (node->shape && (node->shape->kind == ShapeKind::Set || node->shape->kind == ShapeKind::Proposition)))
            return value;
        auto simplified = semantics::simplify(value, execution.context());
        if (!simplified) return simplified.error();
        if (simplified.value().kind() == semantics::ResultKind::Value)
            return simplified.value().expression();
        return value;
    }
    if (const auto *root = algebraic(value)) return root->approximate(precision, execution);
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    // Participating precision belongs to this operation before an outer operation rounds its result.
    if (value.precision()) precision = value.precision();
    if (is_binding(node->kind)) {
        if (node->kind == Kind::Transform) {
            auto result = semantics::simplify(value, execution.context());
            if (!result) return result.error();
            if (result.value().kind() == semantics::ResultKind::Value &&
                !same_structure(value, result.value().expression()))
                return evaluate_numeric(result.value().expression(), precision, execution);
            return value;
        }
        auto result = node->kind == Kind::Integral ? calculus::integrate(value, execution.context()) :
            node->kind == Kind::Limit ? limit_value(value, execution.context()) :
            node->kind == Kind::Summation ? analysis::sum(value, execution.context()) :
            node->kind == Kind::Product ? analysis::product(value, execution.context()) :
            calculus::differentiate(value, execution.context());
        if (!result) return result.error();
        if (result.value().kind() == semantics::ResultKind::Value)
            return evaluate_numeric(result.value().expression(), precision, execution);
        return value;
    }
    const auto &data = *compound(*node);
    if (node->kind == Kind::Quantity) {
        auto coefficient = evaluate_numeric(data.children[0], precision, execution);
        if (!coefficient) return coefficient.error();
        if (same_structure(coefficient.value(), data.children[0])) return value;
        return checked_compound(Kind::Quantity, {std::move(coefficient).value()}, 0, 0, 0, execution, data.metadata);
    }
    if (node->kind == Kind::Call) {
        if (const auto *builtin = std::get_if<Function>(&data.metadata))
            return evaluate_call(*builtin, data.children, precision, execution);
        std::vector<Expression> arguments;
        for (std::size_t i = 0; i < data.children.size(); ++i) {
            auto checked = execution.step();
            if (!checked) return checked.error();
            auto argument = evaluate_numeric(data.children[i], precision, execution);
            if (!argument) return argument.error();
            if (arguments.empty() && !same_structure(argument.value(), data.children[i])) {
                arguments.reserve(data.children.size());
                for (std::size_t j = 0; j < i; ++j) arguments.push_back(data.children[j]);
                arguments.push_back(std::move(argument).value());
            } else if (!arguments.empty()) arguments.push_back(std::move(argument).value());
        }
        if (arguments.empty()) return value;
        return make_call(data.metadata, std::move(arguments), execution);
    }
    if (node->kind == Kind::Approximate)
        return unary(Kind::Approximate, data.children[0], data.precision, execution);
    if (node->kind == Kind::RoundResult)
        return round_result(data.children[0], data.precision, execution);
    if (node->kind == Kind::Multiply && !node->has_approximation && number(data.children[0]) &&
        data.children[1].function() == Function::Sqrt) {
        const auto &root = compound(*ExpressionAccess::get(data.children[1]))->children[0];
        auto pi = exact_pi(root, execution);
        if (!pi) return pi.error();
        if (pi.value()) return round_result(std::move(value), precision, execution);
    }
    auto left = evaluate_numeric(data.children[0], precision, execution);
    if (!left) return left.error();
    if (node->kind == Kind::Negate) {
        if (same_structure(left.value(), data.children[0]) && !number(left.value()) &&
            left.value().kind() != Kind::Complex && !left.value().quantity()) return value;
        return unary(Kind::Negate, std::move(left).value(), 0, execution);
    }
    auto right = evaluate_numeric(data.children[1], precision, execution);
    if (!right) return right.error();
    if (node->kind == Kind::Power) {
        const auto *base = number(left.value()), *exponent = number(right.value());
        if (base && exponent) {
            const auto participating = std::max(base->precision(), exponent->precision());
            return evaluate_real_power(*base, *exponent, participating ? participating : precision, execution);
        }
    }
    const bool unchanged = same_structure(left.value(), data.children[0]) &&
                           same_structure(right.value(), data.children[1]);
    if (node->kind == Kind::Complex)
        return unchanged ? Outcome<Expression>(std::move(value)) :
            checked_compound(Kind::Complex, {std::move(left).value(), std::move(right).value()}, 0, 0, 0, execution);
    if (left.value().quantity() || right.value().quantity())
        return quantity_binary(node->kind, left.value(), right.value(), execution.context());
    if (unchanged && ((left.value().kind() != Kind::Number && left.value().kind() != Kind::Complex) ||
                      (right.value().kind() != Kind::Number && right.value().kind() != Kind::Complex))) return value;
    return binary(node->kind, std::move(left).value(), std::move(right).value(), execution);
}

Outcome<Expression> evaluate_call(Function function, const Children &arguments,
                                  std::int64_t precision, Execution &execution, bool negate_result) {
    auto arity = check_function_arity(function, arguments.size());
    if (!arity) return arity.error();
    auto policy = execution.decimal_context(precision);
    if (!policy) return policy.error();
    for (const auto &argument : arguments) {
        auto checked = measure(argument, execution);
        if (!checked) return checked.error();
        const auto shape = argument.shape();
        if (shape && shape->kind != ShapeKind::Scalar)
            return Failure{ErrorCode::InvalidArgument, "registered function requires scalar arguments"};
    }
    if (function == Function::Remainder) {
        auto result = detail::remainder(arguments[0], arguments[1], execution, true);
        if (!result) return result.error();
        if (result.value().function() != Function::Remainder) {
            if (!negate_result && number(result.value()) && result.value().precision() == precision)
                return result;
            return finish_image(std::move(result).value(), precision, execution, negate_result);
        }
        if (negate_result) result = unary(Kind::Negate, std::move(result).value(), 0, execution);
        if (!result) return result.error();
        return checked_compound(Kind::Approximate, {std::move(result).value()}, 0, 0, precision, execution);
    }
    if (arguments.size() == 1) {
        if (function == Function::Sqrt && arguments[0].function() == Function::Acos) {
            auto pi = exact_pi(arguments[0], execution);
            if (!pi) return pi.error();
            if (pi.value()) {
                auto root = make_call(function, {arguments[0]}, execution);
                if (!root) return root.error();
                return finish_image(std::move(root).value(), precision, execution, negate_result);
            }
        }
        auto circular = circular_image(function, arguments[0], execution);
        if (!circular) return circular.error();
        if (circular.value().pole) return Failure{ErrorCode::Domain, "circular function has a pole"};
        if (circular.value().value)
            return finish_image(std::move(*circular.value().value), precision, execution, negate_result);
    }
    if (!discrete_function(function) || arguments[0].precision() == 0) {
        auto image = special_function_image(function, arguments, execution);
        if (!image) return image.error();
        if (image.value()) return finish_image(std::move(*image.value()), precision, execution, negate_result);
    }
    bool quantity = false, changed = false;
    auto evaluated = map_children(arguments, [&](const Expression &argument) -> Outcome<Expression> {
        auto input = evaluate_numeric(argument, precision, execution);
        if (!input) return input.error();
        quantity = quantity || input.value().quantity();
        changed = changed || !same_structure(input.value(), argument);
        return input;
    });
    if (!evaluated) return evaluated.error();
    const auto &inputs = evaluated.value();
    if (quantity) {
        auto call = make_call(function, std::move(evaluated).value(), execution);
        if (!call) return call.error();
        if (negate_result) call = unary(Kind::Negate, std::move(call).value(), 0, execution);
        if (!call) return call.error();
        return unary(Kind::Approximate, std::move(call).value(), precision, execution);
    }
    if (changed && (!discrete_function(function) || inputs[0].precision() == 0)) {
        auto image = special_function_image(function, inputs, execution);
        if (!image) return image.error();
        if (image.value()) return finish_image(std::move(*image.value()), precision, execution, negate_result);
    }
    if (function == Function::Beta || function == Function::Atan2) {
        const auto *left = number(inputs[0]), *right = number(inputs[1]);
        if (left && right && left->is_finite() && right->is_finite() &&
            (function == Function::Atan2 ||
             (!left->is_negative() && !left->is_zero() && !right->is_negative() && !right->is_zero())))
            return make_number(Number::evaluate_binary(function, *left, *right,
                precision, execution, negate_result), execution);
    } else if (function == Function::Log) {
        const auto *base = number(inputs[1]);
        auto value = numeric_parts(inputs[0], execution);
        if (!value) return value.error();
        if (base && base->is_finite() && !base->is_negative() && !base->is_zero() &&
            value.value().real && value.value().real->is_finite()) {
            auto one = Number::integer(1, execution);
            if (!one) return one.error();
            auto order = base->compare(one.value(), execution);
            if (!order) return order.error();
            if (order.value() != 0) {
                const auto *argument = number(inputs[0]);
                if (argument && !argument->is_negative() && !argument->is_zero()) {
                    auto call = checked_compound(Kind::Call, {inputs[0], inputs[1]}, 0, 0, 0, execution, function);
                    if (!call) return call.error();
                    if (negate_result) call = unary(Kind::Negate, std::move(call).value(), 0, execution);
                    if (!call) return call.error();
                    auto rounded = round_closed_real(call.value(), precision, execution);
                    if (!rounded) return rounded.error();
                    if (rounded.value()) return std::move(*rounded.value());
                    return checked_compound(Kind::RoundResult, {std::move(call).value()}, 0, 0, precision, execution);
                }
                auto numerator = evaluate_call(Function::Ln, {inputs[0]}, precision, execution);
                if (!numerator) return numerator.error();
                auto denominator = make_number(base->evaluate(Function::Ln, precision, execution), execution);
                if (!denominator) return denominator.error();
                auto result = binary(Kind::Divide, std::move(numerator).value(),
                    std::move(denominator).value(), execution);
                if (!result || !negate_result) return result;
                return unary(Kind::Negate, std::move(result).value(), 0, execution);
            }
        }
    } else if (function != Function::Max && function != Function::Min) {
        const auto evaluate_real = [&](const Number &input) -> Outcome<std::optional<Expression>> {
            if (!real_numerical_applicable(function, input)) return std::optional<Expression>{};
            if (input.is_finite() && (function == Function::EllipticE || function == Function::EllipticK)) {
                auto one = Number::integer(1, execution);
                if (!one) return one.error();
                auto order = input.compare(one.value(), execution);
                if (!order) return order.error();
                if (order.value() > 0) return std::optional<Expression>{};
            }
            auto complex = input.requires_complex(function, execution);
            if (!complex) return complex.error();
            auto result = complex.value() ?
                make_complex(input.evaluate_principal(function, precision, execution, negate_result), execution) :
                make_number(input.evaluate(function, precision, execution, negate_result), execution);
            if (!result) {
                if (result.error().code == ErrorCode::Domain &&
                    (function == Function::LambertW || function == Function::LambertWMinusOne))
                    return std::optional<Expression>{};
                return result.error();
            }
            return std::optional<Expression>(std::move(result).value());
        };
        if (const auto *real = number(inputs[0])) {
            auto result = evaluate_real(*real);
            if (!result) return result.error();
            if (result.value()) return std::move(*result.value());
        } else {
            auto parts = numeric_parts(inputs[0], execution);
            if (!parts) return parts.error();
            if (parts.value().real && parts.value().imaginary) {
                if (real_only_numerical(function) && parts.value().imaginary->is_zero()) {
                    auto result = evaluate_real(*parts.value().real);
                    if (!result) return result.error();
                    if (result.value()) return std::move(*result.value());
                } else if (!real_only_numerical(function) && !symbolic_numerical(function)) {
                    return evaluate_complex_call(function, parts.value(), precision, execution, negate_result);
                }
            }
        }
    }
    auto call = checked_compound(Kind::Call, std::move(evaluated).value(), 0, 0, 0, execution, function);
    if (!call) return call.error();
    if (negate_result) call = unary(Kind::Negate, std::move(call).value(), 0, execution);
    if (!call) return call.error();
    return checked_compound(Kind::Approximate, {std::move(call).value()}, 0, 0, precision, execution);
}

Outcome<Expression> round_result(Expression value, std::int64_t precision, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    auto checked = measure(value, execution);
    if (!checked) return checked.error();
    auto policy = execution.decimal_context(precision);
    if (!policy) return policy.error();
    if (const auto *input = number(value))
        return make_number(input->approximate(precision, execution), execution);
    if (const auto *root = algebraic(value)) return root->approximate(precision, execution);
    auto direct = rounded_numeric_call(value, precision, execution);
    if (!direct) return direct.error();
    if (direct.value()) return std::move(*direct.value());
    auto simplified = semantics::simplify(value, execution.context());
    if (!simplified) return simplified.error();
    if (simplified.value().kind() == semantics::ResultKind::Value &&
        !same_structure(value, simplified.value().expression())) {
        value = simplified.value().expression();
        direct = rounded_numeric_call(value, precision, execution);
        if (!direct) return direct.error();
        if (direct.value()) return std::move(*direct.value());
    }
    if (value.quantity()) {
        const auto &data = *compound(*ExpressionAccess::get(value));
        auto coefficient = round_result(data.children[0], precision, execution);
        if (!coefficient) return coefficient.error();
        return checked_compound(Kind::Quantity, {std::move(coefficient).value()}, 0, 0, 0, execution, data.metadata);
    }
    auto parts = numeric_parts(value, execution);
    if (!parts) return parts.error();
    if (parts.value().real)
        return unary(Kind::Approximate, std::move(value), precision, execution);
    const auto shape = value.shape();
    if (value.kind() == Kind::Complex || value.kind() == Kind::Matrix ||
        value.kind() == Kind::Vector || value.kind() == Kind::Tensor || (shape && shape->kind == ShapeKind::Set)) {
        std::vector<Expression> children;
        children.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            auto child = value.child(i);
            if (!child) return child.error();
            auto result = round_result(std::move(child).value(), precision, execution);
            if (!result) return result.error();
            children.push_back(std::move(result).value());
        }
        return checked_compound(value.kind(), std::move(children), shape->rows, shape->cols, 0,
                                execution, compound(*ExpressionAccess::get(value))->metadata);
    }
    auto rounded = round_closed_real(value, precision, execution);
    if (!rounded) return rounded.error();
    if (rounded.value()) return std::move(*rounded.value());
    return checked_compound(Kind::RoundResult, {std::move(value)}, 0, 0, precision, execution);
}
} // namespace lmcas::detail
