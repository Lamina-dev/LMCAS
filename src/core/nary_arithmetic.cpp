#include "expression_internal.hpp"

namespace lmcas::detail {
namespace {

bool aggregate_operand(const Expression &value) {
    return value.quantity() || value.kind() == Kind::Vector ||
        value.kind() == Kind::Matrix || value.kind() == Kind::Tensor;
}

Outcome<bool> closed_operand(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    if (aggregate_operand(value)) {
        const auto &children = compound(*ExpressionAccess::get(value))->children;
        for (const auto &child : children) {
            auto closed = closed_operand(child, execution);
            if (!closed || !closed.value()) return closed;
        }
        return true;
    }
    auto parts = numeric_parts(value, execution);
    if (!parts) return parts.error();
    return parts.value().real != nullptr;
}

} // namespace

Outcome<Expression> evaluate_nary(Kind kind, Children children, Execution &execution) {
    if (kind != Kind::NaryAdd && kind != Kind::NaryMultiply)
        return Failure{ErrorCode::InvalidArgument, "invalid nary operation"};
    auto checked = execution.step(children.size());
    if (!checked) return checked.error();
    checked = execution.terms(children.size());
    if (!checked) return checked.error();
    std::int64_t precision = 0;
    bool closed = true;
    bool scalars = true;
    for (const auto &child : children) {
        checked = measure(child, execution);
        if (!checked) return checked.error();
        if (const auto *scalar = number(child)) {
            precision = std::max(precision, scalar->precision());
            continue;
        }
        auto parts = numeric_parts(child, execution);
        if (!parts) return parts.error();
        if (!parts.value().real) {
            scalars = false;
            if (aggregate_operand(child)) {
                auto operand = closed_operand(child, execution);
                if (!operand) return operand.error();
                closed = closed && operand.value();
            } else closed = false;
        }
        precision = std::max(precision, child.precision());
    }
    if (!closed)
        return make_compound(kind, std::move(children), 0, 0, 0, execution);
    if (children.empty())
        return make_number(Number::integer(kind == Kind::NaryAdd ? 0 : 1, execution), execution);
    if (children.size() == 1) return children[0];
    if (!scalars) {
        const auto operation = kind == Kind::NaryAdd ? Kind::Add : Kind::Multiply;
        auto result = children[0];
        for (std::size_t i = 1; i < children.size(); ++i) {
            auto combined = binary(operation, std::move(result), children[i], execution, precision);
            if (!combined) return combined.error();
            auto evaluated = evaluate_aggregate(std::move(combined).value(), execution, precision);
            if (!evaluated) return evaluated.error();
            result = std::move(evaluated).value();
        }
        return result;
    }

    const auto operation = kind == Kind::NaryAdd ? NumericBinary::Add : NumericBinary::Multiply;
    auto first = numeric_parts(children[0], execution);
    if (!first) return first.error();
    auto accumulated = first.value();
    std::optional<Number> real, zero;
    std::optional<std::array<Number, 2>> complex;
    for (std::size_t i = 1; i < children.size(); ++i) {
        auto next = numeric_parts(children[i], execution);
        if (!next) return next.error();
        const auto &operand = next.value();
        const bool infinite = !accumulated.real->is_finite() || !operand.real->is_finite();
        if (infinite || (!accumulated.imaginary && !operand.imaginary)) {
            if (infinite && ((accumulated.imaginary && !accumulated.imaginary->is_zero()) ||
                             (operand.imaginary && !operand.imaginary->is_zero())))
                return Failure{ErrorCode::Domain, "infinite arithmetic requires extended-real operands"};
            auto result = kind == Kind::NaryAdd ?
                Number::add(*accumulated.real, *operand.real, execution, precision) :
                Number::multiply(*accumulated.real, *operand.real, execution, precision);
            if (!result) return result.error();
            real.emplace(std::move(result).value());
            complex.reset();
            accumulated = {&*real, nullptr};
        } else {
            if ((!accumulated.imaginary || !operand.imaginary) && !zero) {
                auto value = Number::integer(0, execution);
                if (!value) return value.error();
                zero.emplace(std::move(value).value());
            }
            auto result = Number::complex_arithmetic(*accumulated.real,
                accumulated.imaginary ? *accumulated.imaginary : *zero,
                *operand.real, operand.imaginary ? *operand.imaginary : *zero,
                operation, execution, precision);
            if (!result) return result.error();
            complex.emplace(std::move(result).value());
            real.reset();
            accumulated = {&(*complex)[0], &(*complex)[1]};
        }
    }
    return complex ? make_complex(std::move(*complex), execution) :
                     make_number(std::move(*real), execution);
}

} // namespace lmcas::detail

namespace lmcas {

Outcome<Expression> add(std::vector<Expression> operands, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        if (operands.empty()) return detail::make_number(detail::Number::integer(0, execution), execution);
        auto checked = execution.terms(operands.size());
        if (!checked) return checked.error();
        return detail::make_compound(detail::Kind::NaryAdd, std::move(operands), 0, 0, 0, execution);
    });
}

Outcome<Expression> multiply(std::vector<Expression> operands, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        if (operands.empty()) return detail::make_number(detail::Number::integer(1, execution), execution);
        auto checked = execution.terms(operands.size());
        if (!checked) return checked.error();
        return detail::make_compound(detail::Kind::NaryMultiply, std::move(operands), 0, 0, 0, execution);
    });
}

} // namespace lmcas
