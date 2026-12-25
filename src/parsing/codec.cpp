#include <lmcas/text.hpp>
#include "core/expression_internal.hpp"
#include "semantics/number_domains.hpp"
#include "units/quantity_internal.hpp"
#include "text_names.hpp"

#include <charconv>
#include <unordered_map>

namespace lmcas {
namespace {
constexpr std::string_view identifier = "LMCAS-GRAPH/1;";

Outcome<void> append(std::string &output, std::string_view text, detail::Execution &execution) {
    if (text.size() > std::numeric_limits<std::size_t>::max() - output.size())
        return Failure{ErrorCode::ResourceLimit, "text size overflow"};
    auto checked = execution.step(text.size());
    if (!checked) return checked.error();
    output.append(text);
    return {};
}
Outcome<void> frame(std::string &output, std::string_view text, detail::Execution &execution) {
    auto checked = append(output, std::to_string(text.size()), execution);
    if (!checked) return checked.error();
    checked = append(output, ":", execution);
    if (!checked) return checked.error();
    return append(output, text, execution);
}
Outcome<void> unsigned_frame(std::string &output, std::size_t value, detail::Execution &execution) {
    return frame(output, std::to_string(value), execution);
}
char tag(detail::Kind kind) {
    switch (kind) {
    case detail::Kind::Number: return 'N';
    case detail::Kind::Symbol: return 'S';
    case detail::Kind::Complex: return 'C';
    case detail::Kind::Vector: return 'V';
    case detail::Kind::Matrix: return 'M';
    case detail::Kind::Tensor: return 'X';
    case detail::Kind::Add: return '+';
    case detail::Kind::Subtract: return '-';
    case detail::Kind::Multiply: return '*';
    case detail::Kind::Divide: return '/';
    case detail::Kind::Power: return '^';
    case detail::Kind::Negate: return '~';
    case detail::Kind::Approximate: return 'A';
    case detail::Kind::RoundResult: return 'Q';
    case detail::Kind::Call: return 'F';
    case detail::Kind::Integral: return 'I';
    case detail::Kind::Derivative: return 'D';
    case detail::Kind::Limit: return 'T';
    case detail::Kind::Summation: return 'J';
    case detail::Kind::Product: return 'K';
    case detail::Kind::AlgebraicRoot: return 'B';
    case detail::Kind::FiniteSet: return 'E';
    case detail::Kind::Interval: return 'L';
    case detail::Kind::IntervalUnion: return 'W';
    case detail::Kind::NumberDomain: return 'G';
    case detail::Kind::Relation: return 'R';
    case detail::Kind::LogicalAnd: return '&';
    case detail::Kind::LogicalOr: return '|';
    case detail::Kind::LogicalNot: return '!';
    case detail::Kind::Membership: return 'H';
    case detail::Kind::LogicalImplies: return '>';
    case detail::Kind::Quantity: return 'Y';
    case detail::Kind::Piecewise: return 'P';
    case detail::Kind::Primitive: return 'O';
    case detail::Kind::Transform: return 't';
    case detail::Kind::Quantifier: return 'q';
    case detail::Kind::SetBuilder: return 'b';
    case detail::Kind::NaryAdd: return 'a';
    case detail::Kind::NaryMultiply: return 'm';
    }
    return '?';
}
Outcome<detail::Kind> kind_of(std::string_view text) {
    if (text.size() == 1) {
        switch (text[0]) {
        case 'N': return detail::Kind::Number;
        case 'S': return detail::Kind::Symbol;
        case 's': return detail::Kind::Symbol;
        case 'C': return detail::Kind::Complex;
        case 'V': return detail::Kind::Vector;
        case 'M': return detail::Kind::Matrix;
        case 'X': return detail::Kind::Tensor;
        case '+': return detail::Kind::Add;
        case '-': return detail::Kind::Subtract;
        case '*': return detail::Kind::Multiply;
        case '/': return detail::Kind::Divide;
        case '^': return detail::Kind::Power;
        case '~': return detail::Kind::Negate;
        case 'A': return detail::Kind::Approximate;
        case 'Q': return detail::Kind::RoundResult;
        case 'F': return detail::Kind::Call;
        case 'U': return detail::Kind::Call;
        case 'u': return detail::Kind::Call;
        case 'I': return detail::Kind::Integral;
        case 'D': return detail::Kind::Derivative;
        case 'T': return detail::Kind::Limit;
        case 'J': return detail::Kind::Summation;
        case 'K': return detail::Kind::Product;
        case 'B': return detail::Kind::AlgebraicRoot;
        case 'E': return detail::Kind::FiniteSet;
        case 'L': return detail::Kind::Interval;
        case 'W': return detail::Kind::IntervalUnion;
        case 'G': return detail::Kind::NumberDomain;
        case 'R': return detail::Kind::Relation;
        case '&': return detail::Kind::LogicalAnd;
        case '|': return detail::Kind::LogicalOr;
        case '!': return detail::Kind::LogicalNot;
        case 'H': return detail::Kind::Membership;
        case '>': return detail::Kind::LogicalImplies;
        case 'Y': return detail::Kind::Quantity;
        case 'P': return detail::Kind::Piecewise;
        case 'O': return detail::Kind::Primitive;
        case 't': return detail::Kind::Transform;
        case 'q': return detail::Kind::Quantifier;
        case 'b': return detail::Kind::SetBuilder;
        case 'a': return detail::Kind::NaryAdd;
        case 'm': return detail::Kind::NaryMultiply;
        }
    }
    return Failure{ErrorCode::CorruptEncoding, "unknown graph record tag"};
}

Outcome<void> quoted(std::string &output, std::string_view text, detail::Execution &execution) {
    auto checked = append(output, "\"", execution);
    if (!checked) return checked.error();
    constexpr char hex[] = "0123456789ABCDEF";
    for (const unsigned char ch : text) {
        if (ch == '"' || ch == '\\') {
            const char escaped[] = {'\\', static_cast<char>(ch)};
            checked = append(output, std::string_view(escaped, 2), execution);
        } else if (ch >= 0x20 && ch <= 0x7e) {
            const char printable = static_cast<char>(ch);
            checked = append(output, std::string_view(&printable, 1), execution);
        } else {
            const char escaped[] = {'\\', 'x', hex[ch >> 4], hex[ch & 15]};
            checked = append(output, std::string_view(escaped, 4), execution);
        }
        if (!checked) return checked.error();
    }
    return append(output, "\"", execution);
}

enum class Operand { Ordinary, RightFactor, Base, Exponent };

Outcome<void> show(const Expression &value, std::string &output, detail::Execution &execution,
                   DisplayStyle style, bool structural = false, Operand operand = Operand::Ordinary) {
    detail::Recursion recursion(execution);
    if (!recursion) return recursion.error();
    const auto &node = *detail::ExpressionAccess::get(value);
    if (const auto *num = detail::number(value)) {
        auto text = num->display(execution);
        if (!text) return text.error();
        if (style == DisplayStyle::WithPrecision && num->is_approximate())
            text.value() += "[p=" + std::to_string(num->precision()) + "]";
        const auto separator = structural || operand != Operand::Ordinary ?
            text.value().find('/') : std::string::npos;
        if (structural && separator != std::string::npos) {
            const std::string_view fraction = text.value();
            auto checked = append(output, "rational(", execution);
            if (!checked) return checked.error();
            checked = append(output, fraction.substr(0, separator), execution);
            if (!checked) return checked.error();
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
            checked = append(output, fraction.substr(separator + 1), execution);
            if (!checked) return checked.error();
            return append(output, ")", execution);
        }
        if (separator != std::string::npos || (operand == Operand::Base && text.value().front() == '-')) {
            auto checked = append(output, "(", execution);
            if (!checked) return checked.error();
            checked = append(output, text.value(), execution);
            if (!checked) return checked.error();
            return append(output, ")", execution);
        }
        return append(output, text.value(), execution);
    }
    if (node.kind == detail::Kind::Symbol) {
        const auto &name = std::get<std::string>(node.payload);
        const bool general = value.symbol_domain() == SymbolDomain::Value;
        if (!general && detail::identifier(name) && detail::text_constant(name) == detail::text_constants.size())
            return append(output, name, execution);
        auto checked = append(output, general ? "value_symbol(" : "symbol(", execution);
        if (!checked) return checked.error();
        checked = quoted(output, name, execution);
        if (!checked) return checked.error();
        return append(output, ")", execution);
    }
    const auto &data = *detail::compound(node);
    if (const auto *info = value.quantity()) {
        auto checked = append(output, "quantity(", execution);
        if (!checked) return checked.error();
        checked = show(data.children[0], output, execution, style, structural);
        if (!checked) return checked.error();
        checked = append(output, ",", execution);
        if (!checked) return checked.error();
        checked = quoted(output, info->display_unit, execution);
        if (!checked) return checked.error();
        checked = append(output, ",", execution);
        if (!checked) return checked.error();
        checked = show(info->unit.scale_to_base(), output, execution, style);
        if (!checked) return checked.error();
        for (const auto &power : info->unit.dimension().powers()) {
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
            checked = quoted(output, power.name, execution);
            if (!checked) return checked.error();
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
            checked = show(power.exponent, output, execution, style);
            if (!checked) return checked.error();
        }
        return append(output, ")", execution);
    }
    if (const auto *root = detail::algebraic(value)) {
        if (const auto &form = root->presentation())
            return show(*form, output, execution, style, structural, operand);
        auto checked = append(output, "algebraic_root(_root,", execution);
        if (!checked) return checked.error();
        checked = append(output, std::to_string(root->index()), execution);
        if (!checked) return checked.error();
        checked = append(output, ",(", execution);
        if (!checked) return checked.error();
        bool first = true;
        for (std::size_t i = 0; i < root->coefficients().size(); ++i) {
            const auto &coefficient = root->coefficients()[i];
            if (coefficient.number_properties()->zero) continue;
            if (!first) {
                checked = append(output, "+", execution);
                if (!checked) return checked.error();
            }
            first = false;
            checked = show(coefficient, output, execution, style);
            if (!checked) return checked.error();
            if (i) {
                checked = append(output, "*(_root^", execution);
                if (!checked) return checked.error();
                checked = append(output, std::to_string(i), execution);
                if (!checked) return checked.error();
                checked = append(output, ")", execution);
                if (!checked) return checked.error();
            }
        }
        return append(output, "))", execution);
    }
    if (node.kind == detail::Kind::NumberDomain) {
        auto checked = append(output, "number_domain(\"", execution);
        if (!checked) return checked.error();
        checked = append(output, detail::number_domain_names[static_cast<std::size_t>(*value.number_domain())], execution);
        if (!checked) return checked.error();
        return append(output, "\")", execution);
    }
    if (detail::is_binding(node.kind)) {
        const auto prefix = node.kind == detail::Kind::Integral ? "integral(" :
            node.kind == detail::Kind::Summation ? "sum(" :
            node.kind == detail::Kind::Product ? "product(" :
            node.kind == detail::Kind::Primitive ? "primitive(" :
            node.kind == detail::Kind::Transform ? "transform(" :
            node.kind == detail::Kind::Quantifier ? "quantifier(" :
            node.kind == detail::Kind::SetBuilder ? "set_builder(" :
            node.kind == detail::Kind::Limit ? "limit(" : "derivative(";
        auto checked = append(output, prefix, execution);
        if (!checked) return checked.error();
        if (node.kind == detail::Kind::Transform || node.kind == detail::Kind::Quantifier) {
            checked = quoted(output, node.kind == detail::Kind::Transform ?
                detail::transform_names[static_cast<std::size_t>(*value.transform_type())] :
                detail::quantifier_names[static_cast<std::size_t>(*value.quantifier_type())], execution);
            if (!checked) return checked.error();
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
        }
        if (node.kind == detail::Kind::Derivative || node.kind == detail::Kind::Limit ||
            node.kind == detail::Kind::Primitive) {
            checked = append(output, detail::binding_domain(data.metadata) == BindingDomain::Real ?
                "\"real\"," : "\"complex\",", execution);
            if (!checked) return checked.error();
        }
        if (node.kind == detail::Kind::Limit) {
            checked = quoted(output, detail::limit_direction_names[static_cast<std::size_t>(*value.limit_direction())], execution);
            if (!checked) return checked.error();
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
        }
        checked = show(*detail::binding_variable(value), output, execution, style);
        if (!checked) return checked.error();
        for (std::size_t index = 1; index <= data.children.size(); ++index) {
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
            checked = show(data.children[index == data.children.size() ? 0 : index], output, execution, style,
                structural || node.kind == detail::Kind::Primitive ||
                node.kind == detail::Kind::Transform || node.kind == detail::Kind::Quantifier ||
                node.kind == detail::Kind::SetBuilder);
            if (!checked) return checked.error();
        }
        return append(output, ")", execution);
    }
    const bool infix = node.kind >= detail::Kind::Add && node.kind <= detail::Kind::Power;
    std::string_view prefix = "(";
    switch (node.kind) {
    case detail::Kind::Complex: prefix = "complex("; break;
    case detail::Kind::Vector: prefix = "vector("; break;
    case detail::Kind::Matrix: prefix = "matrix("; break;
    case detail::Kind::Tensor: prefix = "tensor("; break;
    case detail::Kind::FiniteSet: prefix = "finite_set("; break;
    case detail::Kind::Interval: prefix = "interval("; break;
    case detail::Kind::IntervalUnion: prefix = "interval_union("; break;
    case detail::Kind::Negate: prefix = "(-"; break;
    case detail::Kind::Approximate: prefix = "approximate("; break;
    case detail::Kind::RoundResult: prefix = "round_result("; break;
    case detail::Kind::Relation: prefix = "relation("; break;
    case detail::Kind::LogicalAnd: prefix = "logical_and("; break;
    case detail::Kind::LogicalOr: prefix = "logical_or("; break;
    case detail::Kind::LogicalNot: prefix = "logical_not("; break;
    case detail::Kind::Membership: prefix = "membership("; break;
    case detail::Kind::LogicalImplies: prefix = "logical_implies("; break;
    case detail::Kind::Piecewise: prefix = "piecewise("; break;
    case detail::Kind::NaryAdd: prefix = "nary_add("; break;
    case detail::Kind::NaryMultiply: prefix = "nary_multiply("; break;
    default: break;
    }
    if (node.kind == detail::Kind::Call) {
        if (const auto *builtin = std::get_if<Function>(&data.metadata)) {
            auto checked = append(output, function_info(*builtin)->name, execution);
            if (!checked) return checked.error();
        } else {
            const auto &function = std::get<SymbolicFunction>(data.metadata);
            auto checked = append(output, function.result_domain() == SymbolDomain::Value ? "value_call(" : "call(", execution);
            if (!checked) return checked.error();
            checked = quoted(output, function.name(), execution);
            if (!checked) return checked.error();
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
            checked = append(output, std::to_string(function.arity()), execution);
            if (!checked) return checked.error();
            prefix = data.children.empty() ? "" : ",";
        }
    }
    auto checked = append(output, prefix, execution);
    if (!checked) return checked.error();
    if (node.kind == detail::Kind::Relation) {
        checked = quoted(output, detail::relation_names[static_cast<std::size_t>(*value.relation_op())], execution);
        if (!checked) return checked.error();
        checked = append(output, ",", execution);
        if (!checked) return checked.error();
    }
    if (node.kind == detail::Kind::Tensor) {
        checked = append(output, "vector(", execution);
        if (!checked) return checked.error();
        const auto &dimensions = *node.shape->dimensions;
        for (std::size_t i = 0; i < dimensions.size(); ++i) {
            if (i) {
                checked = append(output, ",", execution);
                if (!checked) return checked.error();
            }
            checked = append(output, std::to_string(dimensions[i]), execution);
            if (!checked) return checked.error();
        }
        checked = append(output, data.children.empty() ? ")" : "),", execution);
        if (!checked) return checked.error();
    }
    if (node.kind == detail::Kind::Matrix) {
        checked = append(output, std::to_string(node.shape->rows), execution);
        if (!checked) return checked.error();
        checked = append(output, ",", execution);
        if (!checked) return checked.error();
        checked = append(output, std::to_string(node.shape->cols), execution);
        if (!checked) return checked.error();
        if (!data.children.empty()) {
            checked = append(output, ",", execution);
            if (!checked) return checked.error();
        }
    }
    for (std::size_t i = 0; i < data.children.size(); ++i) {
        if (i != 0) {
            const char separator = infix ? tag(node.kind) : ',';
            checked = append(output, std::string_view(&separator, 1), execution);
            if (!checked) return checked.error();
        }
        const auto child_operand = node.kind == detail::Kind::Power ? (i ? Operand::Exponent : Operand::Base) :
            i && (node.kind == detail::Kind::Multiply || node.kind == detail::Kind::Divide) ?
                Operand::RightFactor : Operand::Ordinary;
        checked = show(data.children[i], output, execution, style, structural || node.kind == detail::Kind::Piecewise ||
            node.kind == detail::Kind::NaryAdd || node.kind == detail::Kind::NaryMultiply, child_operand);
        if (!checked) return checked.error();
    }
    if (node.kind == detail::Kind::Interval) {
        const auto closure = std::get<IntervalClosure>(data.metadata);
        checked = append(output, closure.lower_closed ? ",1" : ",0", execution);
        if (!checked) return checked.error();
        checked = append(output, closure.upper_closed ? ",1" : ",0", execution);
        if (!checked) return checked.error();
    }
    if (node.kind == detail::Kind::Approximate || node.kind == detail::Kind::RoundResult) {
        checked = append(output, ",", execution);
        if (!checked) return checked.error();
        checked = append(output, std::to_string(data.precision), execution);
        if (!checked) return checked.error();
    }
    return append(output, ")", execution);
}

class Frames {
public:
    explicit Frames(std::string_view text, std::size_t base = 0) : text_(text), base_(base) {}
    Failure error(const char *message) const { return {ErrorCode::CorruptEncoding, message, base_ + pos_}; }
    bool done() const { return pos_ == text_.size(); }
    std::size_t position() const { return base_ + pos_; }
    std::size_t remaining() const { return text_.size() - pos_; }
    Outcome<std::string_view> next() {
        const auto start = pos_;
        while (pos_ < text_.size() && text_[pos_] >= '0' && text_[pos_] <= '9') ++pos_;
        if (pos_ == start || pos_ == text_.size() || text_[pos_] != ':') return error("invalid frame length");
        auto length = unsigned_value(text_.substr(start, pos_ - start));
        if (!length) return length.error();
        ++pos_;
        if (length.value() > remaining()) return error("truncated frame");
        auto result = text_.substr(pos_, length.value());
        pos_ += length.value();
        return result;
    }
    Outcome<std::size_t> integer() {
        auto text = next();
        if (!text) return text.error();
        return unsigned_value(text.value());
    }
private:
    Outcome<std::size_t> unsigned_value(std::string_view text) const {
        if (text.empty() || (text.size() > 1 && text[0] == '0')) return error("noncanonical unsigned integer");
        std::size_t value = 0;
        const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
        if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) return error("invalid unsigned integer");
        return value;
    }
    std::string_view text_;
    std::size_t base_;
    std::size_t pos_ = 0;
};

Failure decode_failure(Failure failure, std::size_t offset) {
    if (failure.code == ErrorCode::InvalidArgument || failure.code == ErrorCode::Domain || failure.code == ErrorCode::UnknownName)
        failure.code = ErrorCode::CorruptEncoding;
    failure.offset += offset;
    return failure;
}
}

Outcome<std::string> display(const Expression &value, Context &context) {
    return display(value, context, DisplayStyle::Plain);
}

Outcome<std::string> display(const Expression &value, Context &context, DisplayStyle style) {
    return detail::guarded([&]() -> Outcome<std::string> {
        detail::Execution execution(context);
        auto checked = detail::measure(value, execution);
        if (!checked) return checked.error();
        std::string output;
        checked = show(value, output, execution, style);
        if (!checked) return checked.error();
        return output;
    });
}

Outcome<std::string> encode(const Expression &value, Context &context) {
    return detail::guarded([&]() -> Outcome<std::string> {
        detail::Execution execution(context);
        auto checked = detail::measure(value, execution);
        if (!checked) return checked.error();
        struct Visit { const detail::Node *node; std::size_t child = 0; };
        std::vector<Visit> stack{{detail::ExpressionAccess::get(value), 0}};
        std::vector<const detail::Node *> nodes;
        std::unordered_map<const detail::Node *, std::size_t> ids;
        while (!stack.empty()) {
            checked = execution.step();
            if (!checked) return checked.error();
            auto &visit = stack.back();
            const auto *data = detail::compound(*visit.node);
            if (data && visit.child < data->children.size()) {
                const auto *child = detail::ExpressionAccess::get(data->children[visit.child++]);
                if (ids.find(child) == ids.end()) stack.push_back({child, 0});
                continue;
            }
            ids.emplace(visit.node, nodes.size());
            nodes.push_back(visit.node);
            stack.pop_back();
        }
        std::string output;
        checked = append(output, identifier, execution);
        if (!checked) return checked.error();
        checked = unsigned_frame(output, nodes.size(), execution);
        if (!checked) return checked.error();
        for (const auto *node : nodes) {
            std::string record;
            const char code = node->kind == detail::Kind::Symbol && node->symbol_domain == SymbolDomain::Value ? 's' :
                node->kind == detail::Kind::Call && std::holds_alternative<SymbolicFunction>(detail::compound(*node)->metadata) ?
                    (std::get<SymbolicFunction>(detail::compound(*node)->metadata).result_domain() == SymbolDomain::Value ? 'u' : 'U') :
                tag(node->kind);
            checked = frame(record, std::string_view(&code, 1), execution);
            if (!checked) return checked.error();
            if (const auto *num = std::get_if<detail::Number>(&node->payload)) {
                auto payload = num->encode(execution);
                if (!payload) return payload.error();
                checked = frame(record, payload.value(), execution);
                if (!checked) return checked.error();
            } else if (const auto *name = std::get_if<std::string>(&node->payload)) {
                checked = frame(record, *name, execution);
                if (!checked) return checked.error();
            } else {
                const auto &data = *detail::compound(*node);
                if (node->kind == detail::Kind::Quantity) {
                    const auto &info = *std::get<detail::QuantityMetadata>(data.metadata);
                    checked = detail::validate_quantity_info(info, execution);
                    if (!checked) return checked.error();
                    checked = frame(record, info.display_unit, execution);
                    if (!checked) return checked.error();
                    auto scale = detail::number(info.unit.scale_to_base())->encode(execution);
                    if (!scale) return scale.error();
                    checked = frame(record, scale.value(), execution);
                    if (!checked) return checked.error();
                    checked = unsigned_frame(record, info.unit.dimension().powers().size(), execution);
                    if (!checked) return checked.error();
                    for (const auto &power : info.unit.dimension().powers()) {
                        checked = frame(record, power.name, execution);
                        if (!checked) return checked.error();
                        auto exponent = detail::number(power.exponent)->encode(execution);
                        if (!exponent) return exponent.error();
                        checked = frame(record, exponent.value(), execution);
                        if (!checked) return checked.error();
                    }
                }
                if (node->kind == detail::Kind::Relation) {
                    checked = frame(record,
                        detail::relation_names[static_cast<std::size_t>(std::get<RelationOp>(data.metadata))], execution);
                    if (!checked) return checked.error();
                }
                if (node->kind == detail::Kind::NumberDomain) {
                    const auto name = detail::number_domain_names[static_cast<std::size_t>(std::get<NumberDomain>(data.metadata))];
                    checked = frame(record, name, execution);
                    if (!checked) return checked.error();
                }
                if (node->kind == detail::Kind::Interval) {
                    const auto closure = std::get<IntervalClosure>(data.metadata);
                    checked = unsigned_frame(record, closure.lower_closed, execution);
                    if (!checked) return checked.error();
                    checked = unsigned_frame(record, closure.upper_closed, execution);
                    if (!checked) return checked.error();
                }
                if (node->kind == detail::Kind::AlgebraicRoot) {
                    const auto &root = std::get<detail::AlgebraicRoot>(data.metadata);
                    checked = unsigned_frame(record, root.index(), execution);
                    if (!checked) return checked.error();
                    checked = unsigned_frame(record, root.coefficients().size(), execution);
                    if (!checked) return checked.error();
                    for (const auto &coefficient : root.coefficients()) {
                        auto payload = detail::number(coefficient)->encode(execution);
                        if (!payload) return payload.error();
                        checked = frame(record, payload.value(), execution);
                        if (!checked) return checked.error();
                    }
                }
                if (node->kind == detail::Kind::Call) {
                    if (const auto *builtin = std::get_if<Function>(&data.metadata)) {
                        checked = frame(record, function_info(*builtin)->name, execution);
                        if (!checked) return checked.error();
                    } else {
                        const auto &function = std::get<SymbolicFunction>(data.metadata);
                        checked = frame(record, function.name(), execution);
                        if (!checked) return checked.error();
                        checked = unsigned_frame(record, function.arity(), execution);
                        if (!checked) return checked.error();
                    }
                }
                if (detail::is_binding(node->kind)) {
                    checked = frame(record, detail::binding_variable(data.metadata)->symbol_name(), execution);
                    if (!checked) return checked.error();
                    if (node->kind == detail::Kind::Transform || node->kind == detail::Kind::Quantifier) {
                        checked = frame(record, node->kind == detail::Kind::Transform ?
                            detail::transform_names[static_cast<std::size_t>(std::get<detail::TransformVariable>(data.metadata).type)] :
                            detail::quantifier_names[static_cast<std::size_t>(std::get<detail::QuantifiedVariable>(data.metadata).type)], execution);
                        if (!checked) return checked.error();
                    }
                    if (node->kind == detail::Kind::Derivative || node->kind == detail::Kind::Limit ||
                        node->kind == detail::Kind::Primitive) {
                        checked = frame(record, detail::binding_domain(data.metadata) == BindingDomain::Real ?
                            "real" : "complex", execution);
                        if (!checked) return checked.error();
                    }
                    if (node->kind == detail::Kind::Limit) {
                        checked = frame(record,
                            detail::limit_direction_names[static_cast<std::size_t>(std::get<detail::LimitVariable>(data.metadata).direction)], execution);
                        if (!checked) return checked.error();
                    }
                }
                if (node->kind == detail::Kind::Tensor) {
                    checked = unsigned_frame(record, node->shape->dimensions->size(), execution);
                    if (!checked) return checked.error();
                    for (auto dimension : *node->shape->dimensions) {
                        checked = unsigned_frame(record, dimension, execution);
                        if (!checked) return checked.error();
                    }
                }
                if (node->kind == detail::Kind::Matrix) {
                    checked = unsigned_frame(record, node->shape->rows, execution);
                    if (!checked) return checked.error();
                    checked = unsigned_frame(record, node->shape->cols, execution);
                    if (!checked) return checked.error();
                }
                if (node->kind == detail::Kind::Approximate || node->kind == detail::Kind::RoundResult) {
                    checked = unsigned_frame(record, static_cast<std::size_t>(data.precision), execution);
                    if (!checked) return checked.error();
                }
                checked = unsigned_frame(record, data.children.size(), execution);
                if (!checked) return checked.error();
                for (const auto &child : data.children) {
                    checked = unsigned_frame(record, ids.at(detail::ExpressionAccess::get(child)), execution);
                    if (!checked) return checked.error();
                }
            }
            checked = frame(output, record, execution);
            if (!checked) return checked.error();
        }
        checked = unsigned_frame(output, nodes.size() - 1, execution);
        if (!checked) return checked.error();
        return output;
    });
}

Outcome<Expression> decode(std::string_view text, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        auto checked = execution.input_bytes(text.size());
        if (!checked) return checked.error();
        checked = execution.step(text.size());
        if (!checked) return checked.error();
        if (text.substr(0, identifier.size()) != identifier)
            return Failure{ErrorCode::CorruptEncoding, "unrecognized graph encoding"};
        Frames input(text.substr(identifier.size()), identifier.size());
        auto count = input.integer();
        if (!count) return count.error();
        if (count.value() == 0 || count.value() > input.remaining() / 5)
            return input.error("invalid graph record count");
        checked = execution.nodes(count.value());
        if (!checked) return checked.error();
        std::vector<Expression> nodes;
        nodes.reserve(count.value());
        std::vector<std::vector<std::size_t>> edges;
        edges.reserve(count.value());
        for (std::size_t id = 0; id < count.value(); ++id) {
            checked = execution.step();
            if (!checked) return checked.error();
            auto record = input.next();
            if (!record) return record.error();
            const auto offset = static_cast<std::size_t>(record.value().data() - text.data());
            Frames fields(record.value(), offset);
            auto code = fields.next();
            if (!code) return code.error();
            auto kind = kind_of(code.value());
            if (!kind) return decode_failure(kind.error(), offset);
            std::vector<std::size_t> references;
            auto read_node = [&]() -> Outcome<Expression> {
                if (kind.value() == detail::Kind::Number || kind.value() == detail::Kind::Symbol) {
                    auto payload = fields.next();
                    if (!payload) return payload.error();
                    if (!fields.done()) return fields.error("trailing leaf metadata");
                    if (kind.value() == detail::Kind::Number)
                        return detail::make_number(detail::Number::decode(payload.value(), execution), execution);
                    return detail::make_symbol(payload.value(), execution,
                        code.value() == "s" ? SymbolDomain::Value : SymbolDomain::Complex);
                }
                std::size_t rows = 0, cols = 0;
                std::int64_t precision = 0;
                detail::CompoundMetadata metadata = Function::Sin;
                if (kind.value() == detail::Kind::Quantity) {
                    auto label = fields.next();
                    if (!label) return label.error();
                    auto payload = fields.next();
                    if (!payload) return payload.error();
                    auto scale = detail::make_number(detail::Number::decode(payload.value(), execution), execution);
                    if (!scale) return scale.error();
                    auto size = fields.integer();
                    if (!size) return size.error();
                    if (size.value() > fields.remaining() / 6) return fields.error("invalid quantity dimension count");
                    auto available = execution.nodes(size.value());
                    if (!available) return available.error();
                    std::vector<units::DimensionPower> powers;
                    powers.reserve(size.value());
                    for (std::size_t i = 0; i < size.value(); ++i) {
                        auto name = fields.next();
                        if (!name) return name.error();
                        auto encoded = fields.next();
                        if (!encoded) return encoded.error();
                        auto exponent = detail::make_number(detail::Number::decode(encoded.value(), execution), execution);
                        if (!exponent) return exponent.error();
                        powers.push_back({std::string(name.value()), std::move(exponent).value()});
                    }
                    auto dimension = units::dimension(std::move(powers), context);
                    if (!dimension) return dimension.error();
                    auto unit = units::definition(std::move(dimension).value(), std::move(scale).value(), context);
                    if (!unit) return unit.error();
                    metadata = std::make_shared<const units::QuantityInfo>(
                        units::QuantityInfo{std::move(unit).value(), std::string(label.value())});
                }
                if (kind.value() == detail::Kind::Relation) {
                    auto name = fields.next();
                    if (!name) return name.error();
                    const auto &names = detail::relation_names;
                    const auto found = std::find(names.begin(), names.end(), name.value());
                    if (found == names.end()) return fields.error("unknown relation operator");
                    metadata = static_cast<RelationOp>(found - names.begin());
                }
                if (kind.value() == detail::Kind::NumberDomain) {
                    auto name = fields.next();
                    if (!name) return name.error();
                    const auto &names = detail::number_domain_names;
                    const auto found = std::find(names.begin(), names.end(), name.value());
                    if (found == names.end()) return fields.error("unknown number domain");
                    metadata = static_cast<NumberDomain>(found - names.begin());
                }
                if (kind.value() == detail::Kind::Interval) {
                    auto lower = fields.integer();
                    if (!lower) return lower.error();
                    auto upper = fields.integer();
                    if (!upper) return upper.error();
                    if (lower.value() > 1 || upper.value() > 1) return fields.error("invalid interval openness");
                    metadata = IntervalClosure{lower.value() == 1, upper.value() == 1};
                }
                if (kind.value() == detail::Kind::AlgebraicRoot) {
                    auto index = fields.integer();
                    if (!index) return index.error();
                    auto size = fields.integer();
                    if (!size) return size.error();
                    if (size.value() > fields.remaining() / 3) return fields.error("invalid algebraic coefficient count");
                    auto available = execution.nodes(size.value());
                    if (!available) return available.error();
                    std::vector<Expression> coefficients;
                    coefficients.reserve(size.value());
                    for (std::size_t i = 0; i < size.value(); ++i) {
                        auto payload = fields.next();
                        if (!payload) return payload.error();
                        auto coefficient = detail::make_number(detail::Number::decode(payload.value(), execution), execution);
                        if (!coefficient) return coefficient.error();
                        coefficients.push_back(std::move(coefficient).value());
                    }
                    auto root = detail::AlgebraicRoot::create(std::move(coefficients), index.value(), execution);
                    if (!root) return root.error();
                    metadata = std::move(root).value();
                }
                if (detail::is_binding(kind.value())) {
                    auto name = fields.next();
                    if (!name) return name.error();
                    auto variable = detail::make_symbol(name.value(), execution,
                        kind.value() == detail::Kind::Quantifier || kind.value() == detail::Kind::SetBuilder ?
                            SymbolDomain::Value : SymbolDomain::Complex);
                    if (!variable) return variable.error();
                    BindingDomain domain = BindingDomain::Real;
                    if (kind.value() == detail::Kind::Derivative || kind.value() == detail::Kind::Limit ||
                        kind.value() == detail::Kind::Primitive) {
                        auto encoded_domain = fields.next();
                        if (!encoded_domain) return encoded_domain.error();
                        if (encoded_domain.value() == "complex") domain = BindingDomain::Complex;
                        else if (encoded_domain.value() != "real") return fields.error("invalid binding domain");
                    }
                    if (kind.value() == detail::Kind::Transform) {
                        auto type = fields.next();
                        if (!type) return type.error();
                        const auto &names = detail::transform_names;
                        const auto found = std::find(names.begin(), names.end(), type.value());
                        if (found == names.end()) return fields.error("invalid transform type");
                        metadata = detail::TransformVariable{std::move(variable).value(),
                            static_cast<TransformType>(found - names.begin())};
                    } else if (kind.value() == detail::Kind::Quantifier) {
                        auto type = fields.next();
                        if (!type) return type.error();
                        const auto &names = detail::quantifier_names;
                        const auto found = std::find(names.begin(), names.end(), type.value());
                        if (found == names.end()) return fields.error("invalid quantifier type");
                        metadata = detail::QuantifiedVariable{std::move(variable).value(),
                            static_cast<QuantifierType>(found - names.begin())};
                    } else if (kind.value() == detail::Kind::SetBuilder) {
                        metadata = detail::SetVariable{std::move(variable).value()};
                    } else if (kind.value() == detail::Kind::Limit) {
                        auto encoded_direction = fields.next();
                        if (!encoded_direction) return encoded_direction.error();
                        const auto found = std::find(detail::limit_direction_names.begin(), detail::limit_direction_names.end(),
                            encoded_direction.value());
                        if (found == detail::limit_direction_names.end()) return fields.error("invalid limit direction");
                        metadata = detail::LimitVariable{std::move(variable).value(), domain,
                            static_cast<LimitDirection>(found - detail::limit_direction_names.begin())};
                    } else if (kind.value() == detail::Kind::Summation || kind.value() == detail::Kind::Product) {
                        metadata = detail::IntegerBoundVariable{std::move(variable).value()};
                    } else metadata = domain == BindingDomain::Real ?
                        detail::CompoundMetadata(detail::BoundVariable{std::move(variable).value()}) :
                        detail::CompoundMetadata(detail::ComplexBoundVariable{std::move(variable).value()});
                }
                if (kind.value() == detail::Kind::Call) {
                    auto name = fields.next();
                    if (!name) return name.error();
                    if (code.value() == "U" || code.value() == "u") {
                        auto arity = fields.integer();
                        if (!arity) return arity.error();
                        auto declared = detail::make_symbolic_function(name.value(), arity.value(), execution,
                            code.value() == "u" ? SymbolDomain::Value : SymbolDomain::Complex);
                        if (!declared) return declared.error();
                        metadata = std::move(declared).value();
                    } else {
                        const auto found = find_function(name.value());
                        if (!found) return fields.error("unknown registered function");
                        metadata = *found;
                    }
                }
                if (kind.value() == detail::Kind::Tensor) {
                    auto rank = fields.integer();
                    if (!rank) return rank.error();
                    if (!rank.value() || rank.value() > fields.remaining() / 3)
                        return fields.error("invalid tensor rank");
                    auto available = execution.terms(rank.value());
                    if (!available) return available.error();
                    std::vector<std::size_t> dimensions;
                    dimensions.reserve(rank.value());
                    for (std::size_t i = 0; i < rank.value(); ++i) {
                        auto dimension = fields.integer();
                        if (!dimension) return dimension.error();
                        dimensions.push_back(dimension.value());
                    }
                    metadata = std::make_shared<const std::vector<std::size_t>>(std::move(dimensions));
                }
                if (kind.value() == detail::Kind::Matrix) {
                    auto row = fields.integer();
                    if (!row) return row.error();
                    auto col = fields.integer();
                    if (!col) return col.error();
                    rows = row.value(); cols = col.value();
                }
                if (kind.value() == detail::Kind::Approximate || kind.value() == detail::Kind::RoundResult) {
                    auto p = fields.integer();
                    if (!p) return p.error();
                    if (p.value() == 0 || p.value() > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()))
                        return fields.error("invalid approximate precision");
                    precision = static_cast<std::int64_t>(p.value());
                }
                auto size = fields.integer();
                if (!size) return size.error();
                if (size.value() > fields.remaining() / 3) return fields.error("invalid child count");
                auto available = execution.nodes(size.value());
                if (!available) return available.error();
                std::vector<Expression> children;
                children.reserve(size.value());
                references.reserve(size.value());
                for (std::size_t i = 0; i < size.value(); ++i) {
                    auto reference = fields.integer();
                    if (!reference) return reference.error();
                    if (reference.value() >= id) return fields.error("child must precede parent");
                    children.push_back(nodes[reference.value()]);
                    references.push_back(reference.value());
                }
                if (!fields.done()) return fields.error("trailing compound metadata");
                if (kind.value() == detail::Kind::Interval)
                    return detail::checked_compound(kind.value(), std::move(children), 0, 0, 0, execution, std::move(metadata));
                return detail::make_compound(kind.value(), std::move(children), rows, cols, precision, execution, std::move(metadata));
            };
            auto node = read_node();
            if (!node) {
                auto failure = node.error();
                if (failure.code != ErrorCode::CorruptEncoding) return decode_failure(failure, offset);
                return failure;
            }
            nodes.push_back(std::move(node).value());
            edges.push_back(std::move(references));
        }
        auto root = input.integer();
        if (!root) return root.error();
        if (root.value() != nodes.size() - 1 || !input.done()) return input.error("invalid root or trailing graph data");
        std::vector<bool> reachable(nodes.size(), false);
        reachable.back() = true;
        for (std::size_t i = nodes.size(); i-- > 0;) {
            if (!reachable[i]) return input.error("unreachable graph record");
            for (auto child : edges[i]) reachable[child] = true;
        }
        return std::move(nodes.back());
    });
}
} // namespace lmcas
