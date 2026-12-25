#include <lmcas/quantity.hpp>

#include "core/expression_internal.hpp"
#include "quantity_internal.hpp"
#include "semantics/piecewise_internal.hpp"

namespace lmcas {
namespace {
using detail::Execution;
using detail::Kind;
using detail::Number;
using units::Dimension;
using units::QuantityInfo;
using units::UnitDefinition;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

void require(Outcome<void> result) {
    if (!result) throw result.error();
}

template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    return detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Failure &failure) { return failure; }
    });
}

void input(const Expression &value, Execution &execution) {
    require(execution.step());
    require(detail::measure(value, execution));
}

bool one(const Expression &value, Execution &execution) {
    const auto unit = take(Number::integer(1, execution));
    return take(detail::number(value)->compare(unit, execution)) == 0;
}

Expression coefficient(const Expression &value) {
    return value.quantity() ? take(value.child(0)) : value;
}

Expression scaled(Expression value, const Expression &scale, Execution &execution,
                  std::int64_t participating_precision = 0) {
    if (one(scale, execution)) return value;
    auto result = take(detail::binary(Kind::Multiply, std::move(value), scale, execution, participating_precision));
    return take(detail::evaluate_aggregate(std::move(result), execution, participating_precision));
}

Expression make_quantity(Expression value, UnitDefinition unit, std::string label, Execution &execution,
                         bool preserve_display = false) {
    if (!preserve_display && unit.dimension().is_dimensionless())
        return scaled(std::move(value), unit.scale_to_base(), execution);
    auto info = std::make_shared<const QuantityInfo>(QuantityInfo{std::move(unit), std::move(label)});
    return take(detail::checked_compound(Kind::Quantity, detail::Children(std::move(value)),
        0, 0, 0, execution, std::move(info)));
}

void label_input(std::string_view label, Execution &execution) {
    require(execution.input_bytes(label.size()));
    require(execution.step(label.size()));
    if (label.empty()) throw Failure{ErrorCode::InvalidArgument, "resolved unit label is empty"};
}

std::string combined_label(std::string_view left, std::string_view right, bool dividing,
                           Execution &execution) {
    std::string result;
    auto append = [&](std::string_view part) {
        if (part.size() > execution.limits().max_input_bytes - result.size())
            throw Failure{ErrorCode::ResourceLimit, "quantity label byte budget exhausted"};
        require(execution.step(part.size()));
        result.append(part);
    };
    if (right.empty()) append(left);
    else if (left.empty() && !dividing) append(right);
    else {
        append(left.empty() ? std::string_view("1") : left);
        append(dividing ? "/" : "*");
        append(right);
    }
    return result;
}

std::string display_power_label(std::string_view label, const Expression &exponent, Execution &execution) {
    const auto *number = detail::number(exponent);
    if (!number || number->is_approximate() || !number->is_integer())
        throw Failure{ErrorCode::InvalidArgument, "display unit power requires an exact integer"};
    if (number->is_zero() || label == "1") return "1";
    std::string result;
    auto append = [&](std::string_view text) {
        if (text.size() > execution.limits().max_input_bytes - result.size())
            throw Failure{ErrorCode::ResourceLimit, "quantity label byte budget exhausted"};
        require(execution.step(text.size()));
        result.append(text);
    };
    if (label.find_first_of("()") != std::string_view::npos) {
        append("(");
        append(label);
        append(")^");
        append(take(number->display(execution)));
        return result;
    }
    const auto one = take(Number::integer(1, execution));
    std::size_t cursor = 0;
    bool dividing = false;
    while (cursor < label.size()) {
        const auto begin = cursor;
        while (cursor < label.size() && label[cursor] != '^' && label[cursor] != '*' && label[cursor] != '/')
            ++cursor;
        const auto name = label.substr(begin, cursor - begin);
        std::optional<Number> parsed_power;
        if (cursor < label.size() && label[cursor] == '^') {
            const auto start = ++cursor;
            if (cursor < label.size() && (label[cursor] == '+' || label[cursor] == '-')) ++cursor;
            while (cursor < label.size() && label[cursor] >= '0' && label[cursor] <= '9') ++cursor;
            parsed_power.emplace(take(Number::exact(label.substr(start, cursor - start), execution)));
        }
        auto power = take(Number::multiply(parsed_power ? *parsed_power : one, *number, execution));
        if (dividing) power = take(power.negate(execution));
        if (!power.is_zero() && name != "1") {
            if (!result.empty()) append("*");
            append(name);
            if (take(power.compare(one, execution)) != 0) {
                append("^");
                append(take(power.display(execution)));
            }
        }
        if (cursor < label.size()) dividing = label[cursor++] == '/';
    }
    if (result.empty()) append("1");
    return result;
}

Expression exact_point(const Expression &value, Execution &execution) {
    require(execution.step());
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    if (value.precision() == 0) return value;
    if (const auto *number = detail::number(value)) {
        if (!number->is_finite() || !number->is_approximate()) return value;
        return take(detail::make_number(number->exact_value(execution), execution));
    }
    if (value.kind() == Kind::Vector || value.kind() == Kind::Matrix || value.kind() == Kind::Tensor) {
        require(execution.terms(value.child_count()));
        std::vector<Expression> entries;
        entries.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i)
            entries.push_back(exact_point(take(value.child(i)), execution));
        return take(detail::rebuild_structure(value, std::move(entries), execution));
    }
    if (value.kind() == Kind::Complex) {
        auto real = take(value.child(0));
        auto imag = take(value.child(1));
        if (detail::number(real) && detail::number(imag))
            return take(detail::checked_compound(Kind::Complex,
                detail::Children(exact_point(real, execution), exact_point(imag, execution)),
                0, 0, 0, execution));
    }
    return value;
}
std::optional<Dimension> expression_dimension(const Expression &value, Execution &execution) {
    require(execution.step());
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    if (const auto *info = value.quantity()) {
        require(detail::validate_quantity_info(*info, execution));
        return info->unit.dimension();
    }
    if (value.kind() == Kind::Piecewise) {
        const auto &children = detail::compound(*detail::ExpressionAccess::get(value))->children;
        std::optional<Dimension> common;
        bool uncertain = false;
        for (std::size_t i = 0; i < children.size(); i += 2) {
            const bool fallback = i + 1 == children.size();
            auto truth = semantics::Verdict::Proven;
            try {
                if (!fallback) truth = take(detail::piecewise_condition(children[i + 1], execution));
                if (truth == semantics::Verdict::Disproven) continue;
                uncertain |= truth == semantics::Verdict::Undetermined;
                auto dimension = expression_dimension(children[i], execution);
                if (!dimension) return std::nullopt;
                if (common && take(units::compare(*common, *dimension, execution.context())) != 0)
                    return std::nullopt;
                if (!common) common = std::move(dimension);
            } catch (const Failure &failure) {
                if (uncertain && failure.code == ErrorCode::Domain) return std::nullopt;
                throw;
            }
            if (truth == semantics::Verdict::Proven) return common;
        }
        if (common) return common;
        throw Failure{ErrorCode::Domain, "piecewise has no matching branch"};
    }
    if (!detail::ExpressionAccess::get(value)->has_quantity) return Dimension{};
    const auto kind = value.kind();
    if (kind == Kind::Negate || kind == Kind::Approximate || kind == Kind::RoundResult)
        return expression_dimension(take(value.child(0)), execution);
    if (kind == Kind::Call && value.function()) {
        auto dimension = expression_dimension(take(value.child(0)), execution);
        if (!dimension) return std::nullopt;
        if (*value.function() == Function::Abs) return dimension;
        if (*value.function() == Function::Sqrt)
            return take(units::power(*dimension, take(exact("0.5", execution.context())), execution.context()));
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            if (i) dimension = expression_dimension(take(value.child(i)), execution);
            if (!dimension) return std::nullopt;
            if (!dimension->is_dimensionless())
                throw Failure{ErrorCode::Domain, "function requires a dimensionless argument"};
        }
        return Dimension{};
    }
    if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
        kind != Kind::Divide && kind != Kind::Power) return Dimension{};
    auto left = expression_dimension(take(value.child(0)), execution);
    auto right = expression_dimension(take(value.child(1)), execution);
    if (!left || !right) return std::nullopt;
    auto &context = execution.context();
    if (kind == Kind::Add || kind == Kind::Subtract) {
        if (take(units::compare(*left, *right, context)) != 0)
            throw Failure{ErrorCode::Domain, "quantity addition requires equal dimensions"};
        return left;
    }
    if (kind == Kind::Multiply) return take(units::multiply(*left, *right, context));
    if (kind == Kind::Divide) return take(units::divide(*left, *right, context));
    if (!right->is_dimensionless())
        throw Failure{ErrorCode::Domain, "quantity exponent must be dimensionless"};
    if (left->is_dimensionless()) return Dimension{};
    return take(units::power(*left, take(value.child(1)), context));
}
} // namespace

namespace units {
Outcome<Expression> quantity(Expression value, std::string_view unit, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        if (value.quantity()) return Failure{ErrorCode::InvalidArgument, "quantity already has a unit"};
        auto resolved = take(resolve(unit, context));
        return make_quantity(std::move(value), std::move(resolved), std::string(unit), execution);
    });
}

Outcome<Expression> quantity(Expression value, std::string display_unit, UnitDefinition unit, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        if (value.quantity()) return Failure{ErrorCode::InvalidArgument, "quantity already has a unit"};
        label_input(display_unit, execution);
        auto checked = take(definition(unit.dimension(), unit.scale_to_base(), context));
        return make_quantity(std::move(value), std::move(checked), std::move(display_unit), execution);
    });
}

Outcome<Expression> convert(Expression value, std::string_view unit, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        if (!value.quantity()) return Failure{ErrorCode::InvalidArgument, "unit conversion requires a quantity"};
        auto target = take(resolve(unit, context));
        auto factor = take(conversion_factor(value.quantity()->unit, target, context));
        return make_quantity(scaled(coefficient(value), factor, execution), std::move(target),
            std::string(unit), execution);
    });
}

Outcome<Expression> convert(Expression value, std::string display_unit, UnitDefinition unit, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        if (!value.quantity()) return Failure{ErrorCode::InvalidArgument, "unit conversion requires a quantity"};
        label_input(display_unit, execution);
        auto target = take(definition(unit.dimension(), unit.scale_to_base(), context));
        auto factor = take(conversion_factor(value.quantity()->unit, target, context));
        return make_quantity(scaled(coefficient(value), factor, execution), std::move(target),
            std::move(display_unit), execution);
    });
}

Outcome<Expression> display_quantity(Expression value, std::string_view unit, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        if (value.quantity()) return Failure{ErrorCode::InvalidArgument, "quantity already has a unit"};
        auto resolved = take(resolve_expression(unit, context));
        return make_quantity(std::move(value), std::move(resolved), std::string(unit), execution, true);
    });
}

Outcome<Expression> display_convert(Expression value, std::string_view unit, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        if (!value.quantity()) return Failure{ErrorCode::InvalidArgument, "unit conversion requires a quantity"};
        auto target = take(resolve_expression(unit, context));
        auto factor = take(conversion_factor(value.quantity()->unit, target, context));
        return make_quantity(scaled(coefficient(value), factor, execution), std::move(target),
            std::string(unit), execution, true);
    });
}

Outcome<Expression> display_arithmetic(
    DisplayOperation operation, Expression left, Expression right, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(left, execution);
        input(right, execution);
        const auto *a = left.quantity();
        const auto *b = right.quantity();
        if (!a || (operation != DisplayOperation::Power && !b))
            return Failure{ErrorCode::InvalidArgument, "display arithmetic requires quantities"};
        const auto x = coefficient(left);
        if (operation == DisplayOperation::Power) {
            if (b) return Failure{ErrorCode::InvalidArgument, "display unit power requires an exact integer"};
            auto unit = take(power(a->unit, right, context));
            auto label = display_power_label(a->display_unit, right, execution);
            auto value = take(detail::binary(Kind::Power, x, right, execution));
            return make_quantity(std::move(value), std::move(unit), std::move(label), execution, true);
        }
        const auto y = coefficient(right);
        if (operation == DisplayOperation::Add || operation == DisplayOperation::Subtract) {
            auto factor = take(conversion_factor(b->unit, a->unit, context));
            auto value = take(detail::binary(operation == DisplayOperation::Add ? Kind::Add : Kind::Subtract,
                x, scaled(y, factor, execution), execution));
            return make_quantity(std::move(value), a->unit, a->display_unit, execution, true);
        }
        if (operation != DisplayOperation::Multiply && operation != DisplayOperation::Divide)
            return Failure{ErrorCode::InvalidArgument, "invalid display arithmetic operation"};
        const bool dividing = operation == DisplayOperation::Divide;
        auto unit = take(dividing ? divide(a->unit, b->unit, context) : multiply(a->unit, b->unit, context));
        auto value = take(detail::binary(dividing ? Kind::Divide : Kind::Multiply, x, y, execution));
        auto right_label = dividing
            ? display_power_label(b->display_unit, take(integer(-1, context)), execution) : b->display_unit;
        auto label = a->display_unit == "1" ? std::move(right_label)
            : right_label == "1" ? a->display_unit
            : combined_label(a->display_unit, right_label, false, execution);
        return make_quantity(std::move(value), std::move(unit), std::move(label), execution, true);
    });
}

Outcome<Expression> strip_base(Expression value, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        const auto *info = value.quantity();
        if (!info) return value;
        return scaled(coefficient(value), info->unit.scale_to_base(), execution);
    });
}

Outcome<Expression> strip_display(Expression value, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        return coefficient(value);
    });
}

Outcome<std::optional<Dimension>> dimension_of(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Dimension>> {
        Execution execution(context);
        input(value, execution);
        return expression_dimension(value, execution);
    });
}

Outcome<std::string> dimension_text(const Dimension &value, Context &context) {
    return guarded([&]() -> Outcome<std::string> {
        Execution execution(context);
        take(compare(value, value, context));
        std::string result;
        auto append = [&](std::string_view part) {
            if (part.size() > execution.limits().max_input_bytes - result.size())
                throw Failure{ErrorCode::ResourceLimit, "dimension text byte budget exhausted"};
            require(execution.step(part.size()));
            result.append(part);
        };
        for (const auto &entry : value.powers()) {
            if (!result.empty()) append("*");
            append(entry.name);
            if (!one(entry.exponent, execution)) {
                append("^");
                const auto *number = detail::number(entry.exponent);
                const bool fraction = !number->is_integer();
                if (fraction) append("(");
                append(take(number->display(execution)));
                if (fraction) append(")");
            }
        }
        if (value.is_dimensionless()) append("1");
        return result;
    });
}
} // namespace units

namespace detail {
Outcome<void> validate_quantity_info(const QuantityInfo &value, Execution &execution) {
    return lmcas::guarded([&]() -> Outcome<void> {
        require(execution.input_bytes(value.display_unit.size()));
        require(execution.step(value.display_unit.size()));
        take(units::definition(value.unit.dimension(), value.unit.scale_to_base(), execution.context()));
        return {};
    });
}

Outcome<Expression> quantity_binary(Kind kind, const Expression &left, const Expression &right, Context &context,
                                    std::int64_t participating_precision) {
    return lmcas::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(left, execution);
        input(right, execution);
        const auto *a = left.quantity();
        const auto *b = right.quantity();
        const auto x = coefficient(left);
        const auto y = coefficient(right);
        const auto arithmetic = [&](Expression lhs, Expression rhs) {
            auto result = take(binary(kind, std::move(lhs), std::move(rhs), execution, participating_precision));
            return take(evaluate_aggregate(std::move(result), execution, participating_precision));
        };
        const Dimension empty;
        const auto &ad = a ? a->unit.dimension() : empty;
        const auto &bd = b ? b->unit.dimension() : empty;
        if (kind == Kind::Power) {
            if (!bd.is_dimensionless())
                return Failure{ErrorCode::Domain, "quantity exponent must be dimensionless"};
            auto exponent = b ? scaled(y, b->unit.scale_to_base(), execution) : y;
            if (ad.is_dimensionless())
                return binary(kind, a ? scaled(x, a->unit.scale_to_base(), execution) : x,
                    std::move(exponent), execution);
            const auto *number = detail::number(exponent);
            if (!number || !number->is_finite() || number->is_approximate())
                return Failure{ErrorCode::InvalidArgument, "quantity exponent must be an exact rational"};
            auto dimension = take(units::power(ad, exponent, context));
            auto base = a ? scaled(x, a->unit.scale_to_base(), execution) : x;
            auto result = take(binary(kind, std::move(base), std::move(exponent), execution));
            if (dimension.is_dimensionless()) return result;
            auto label = take(units::dimension_text(dimension, context));
            auto unit = take(units::definition(std::move(dimension), take(integer(1, context)), context));
            return make_quantity(std::move(result), std::move(unit), std::move(label), execution);
        }
        if (kind == Kind::Add || kind == Kind::Subtract) {
            if (take(units::compare(ad, bd, context)) != 0)
                return Failure{ErrorCode::Domain, "quantity addition requires equal dimensions"};
            if (!a || !b) return arithmetic(
                a ? scaled(x, a->unit.scale_to_base(), execution, participating_precision) : x,
                b ? scaled(y, b->unit.scale_to_base(), execution, participating_precision) : y);
            auto factor = take(units::conversion_factor(b->unit, a->unit, context));
            auto result = arithmetic(x, scaled(y, factor, execution, participating_precision));
            return make_quantity(std::move(result), a->unit, a->display_unit, execution);
        }
        if (kind != Kind::Multiply && kind != Kind::Divide)
            return Failure{ErrorCode::InvalidArgument, "invalid quantity operation"};
        const bool dividing = kind == Kind::Divide;
        auto result = arithmetic(x, y);
        if (!a && !b) return result;
        auto unit = a && b ? take(dividing ? units::divide(a->unit, b->unit, context)
                                         : units::multiply(a->unit, b->unit, context))
            : a ? a->unit : dividing ? take(units::power(b->unit, take(integer(-1, context)), context)) : b->unit;
        auto label = combined_label(a ? std::string_view(a->display_unit) : std::string_view{},
            b ? std::string_view(b->display_unit) : std::string_view{}, dividing, execution);
        return make_quantity(std::move(result), std::move(unit), std::move(label), execution);
    });
}

Outcome<Expression> quantity_negate(const Expression &value, Context &context) {
    return lmcas::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        auto result = take(unary(Kind::Negate, coefficient(value), 0, execution));
        if (!value.quantity()) return result;
        return make_quantity(std::move(result), value.quantity()->unit, value.quantity()->display_unit, execution);
    });
}

Outcome<Expression> quantity_comparison_value(const Expression &value, Context &context) {
    return lmcas::guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        input(value, execution);
        const auto *info = value.quantity();
        if (!info) return value;
        auto result = coefficient(value);
        if (one(info->unit.scale_to_base(), execution)) return result;
        return scaled(exact_point(result, execution), info->unit.scale_to_base(), execution);
    });
}
} // namespace detail
} // namespace lmcas
