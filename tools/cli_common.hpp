#pragma once

#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>
#include <lmcas/numbers.hpp>
#include <charconv>
#include <initializer_list>
#include <utility>

namespace lmcas_cli {

template<class Integer>
Integer integer_argument(lmcas::Expression value, lmcas::Context &context) {
    auto parts = lmcas::numbers::rational_parts(std::move(value), context);
    if (!parts) throw parts.error();
    auto one = lmcas::integer(1, context);
    if (!one) throw one.error();
    auto integral = lmcas::numeric_equal(parts.value().denominator, one.value(), context);
    if (!integral) throw integral.error();
    if (!integral.value())
        throw lmcas::Failure{lmcas::ErrorCode::InvalidArgument, "control requires an integer stored value"};
    auto text = lmcas::display(parts.value().numerator, context);
    if (!text) throw text.error();
    Integer result = 0;
    const auto &digits = text.value();
    const auto parsed = std::from_chars(digits.data(), digits.data() + digits.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != digits.data() + digits.size())
        throw lmcas::Failure{lmcas::ErrorCode::InvalidArgument, "integer control is outside its machine range"};
    return result;
}

inline void append_property_name(std::string &output, lmcas::semantics::Property property) {
    const auto name = lmcas::semantics::property_name(property);
    for (std::size_t i = 0; i < name.size(); ++i) {
        const char letter = name[i];
        if (letter >= 'A' && letter <= 'Z') {
            if (i) output += '_';
            output += static_cast<char>(letter - 'A' + 'a');
        } else output += letter;
    }
}

inline std::vector<lmcas::Expression> vector_entries(const lmcas::Expression &value) {
    if (value.kind() != lmcas::ExpressionKind::Vector)
        throw lmcas::Failure{lmcas::ErrorCode::InvalidArgument, "command operand must be a vector"};
    std::vector<lmcas::Expression> entries;
    entries.reserve(value.child_count());
    for (std::size_t i = 0; i < value.child_count(); ++i) {
        auto entry = value.child(i);
        if (!entry) throw entry.error();
        entries.push_back(std::move(entry).value());
    }
    return entries;
}

inline std::string display_value(lmcas::Expression value, lmcas::Context &context, std::int64_t precision = 0) {
    if (precision) {
        auto rounded = lmcas::round_result(std::move(value), precision, context);
        if (!rounded) throw rounded.error();
        value = std::move(rounded).value();
    }
    auto text = lmcas::display(value, context);
    if (!text) throw text.error();
    return std::move(text).value();
}

inline std::string display_pending(std::string_view mode, const lmcas::Expression &input,
    std::initializer_list<std::pair<std::string_view, const std::optional<std::string_view> *>> arguments,
    lmcas::Context &context, std::int64_t precision = 0) {
    std::string output = "unevaluated(";
    if (precision) output += "approximate(";
    output += mode;
    output += '(';
    output += display_value(input, context);
    for (const auto &argument : arguments) {
        if (!*argument.second) continue;
        output += ',';
        output += argument.first;
        output += '=';
        output += **argument.second;
    }
    output += ')';
    if (precision) output += ',' + std::to_string(precision) + ')';
    return output + ')';
}

inline void condition(std::string &output, const lmcas::semantics::Condition &premise, lmcas::Context &context) {
    if (!premise.truth) output += '!';
    append_property_name(output, premise.property);
    output += '(';
    output += display_value(premise.subject, context);
    if (premise.scope) {
        output += ',';
        output += display_value(premise.scope->variable, context);
        output += ',';
        output += display_value(premise.scope->interval, context);
    }
    output += ')';
}

inline std::string conditional(std::string output, const std::vector<lmcas::semantics::Condition> &premises,
                               lmcas::Context &context) {
    if (premises.empty()) return output;
    output.insert(0, "conditional(");
    for (const auto &premise : premises) {
        output += ',';
        condition(output, premise, context);
    }
    output += ')';
    return output;
}

inline std::string format_result(std::string output, const lmcas::semantics::Result &value,
                                 lmcas::Context &context) {
    if (value.kind() != lmcas::semantics::ResultKind::Unevaluated)
        return conditional(std::move(output), value.conditions(), context);
    output.insert(0, "unevaluated(");
    for (const auto &premise : value.conditions()) {
        output += ',';
        condition(output, premise, context);
    }
    output += ')';
    return output;
}

inline std::string display_result(const lmcas::semantics::Result &value, lmcas::Context &context,
                                  std::int64_t precision = 0) {
    return format_result(display_value(value.expression(), context, precision), value, context);
}

} // namespace lmcas_cli
