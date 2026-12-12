#include <lmcas/text.hpp>
#include "semantic_tasks_internal.hpp"
#include <charconv>

namespace lmcas {
namespace {
using semantics::detail::take;
constexpr std::string_view identifier = "LMCAS-ASSUMPTIONS/2;";
constexpr std::array<std::string_view, 36> properties{
    "Defined", "Real", "Integer", "Nonzero", "Positive", "Nonnegative", "ExtendedReal", "Finite",
    "PrincipalLogInterior", "Rational", "Algebraic", "Transcendental", "Complex", "Natural",
    "PositiveInteger", "Negative", "Nonpositive", "Zero", "Divergent", "PositiveDefinite",
    "PositiveSemidefinite", "Truth", "Periodic", "Even", "Odd", "Bounded", "Unbounded",
    "Continuous", "Differentiable", "Increasing", "Decreasing", "Nondecreasing", "Nonincreasing",
    "NegativeDefinite", "NegativeSemidefinite", "Indefinite"
};

void frame(std::string &output, std::string_view value, detail::Execution &execution) {
    const auto size = std::to_string(value.size());
    take(execution.step(size.size()));
    take(execution.step(value.size()));
    take(execution.step());
    output.append(size);
    output.push_back(':');
    output.append(value);
}
std::size_t unsigned_value(std::string_view value) {
    if (value.empty() || (value.size() > 1 && value.front() == '0') || value.front() < '0' || value.front() > '9')
        throw Failure{ErrorCode::CorruptEncoding, "noncanonical assumption integer"};
    std::size_t result = 0;
    const auto parsed = std::from_chars(value.data(), value.data() + value.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size())
        throw Failure{ErrorCode::CorruptEncoding, "invalid assumption integer"};
    return result;
}
std::string_view unframe(std::string_view &source, detail::Execution &execution) {
    const auto separator = source.find(':');
    if (separator == std::string_view::npos)
        throw Failure{ErrorCode::CorruptEncoding, "missing assumption frame"};
    take(execution.step(separator + 1));
    const auto length = unsigned_value(source.substr(0, separator));
    source.remove_prefix(separator + 1);
    if (length > source.size()) throw Failure{ErrorCode::CorruptEncoding, "truncated assumption frame"};
    const auto result = source.substr(0, length);
    source.remove_prefix(length);
    return result;
}
} // namespace

std::string_view semantics::property_name(Property property) noexcept {
    const auto index = static_cast<std::size_t>(property);
    return index < properties.size() ? properties[index] : std::string_view{};
}
std::optional<semantics::Property> semantics::property_from_name(std::string_view name) noexcept {
    const auto matches = [&](std::string_view canonical) {
        std::size_t position = 0;
        for (const auto character : name) {
            if (character == '_') continue;
            if (position == canonical.size()) return false;
            const auto lower = [](char value) { return value >= 'A' && value <= 'Z' ? value + ('a' - 'A') : value; };
            if (lower(character) != lower(canonical[position++])) return false;
        }
        return position == canonical.size();
    };
    for (std::size_t index = 0; index < properties.size(); ++index)
        if (matches(properties[index])) return static_cast<Property>(index);
    if (matches("int")) return Property::Integer;
    if (matches("positiveint")) return Property::PositiveInteger;
    return {};
}

Outcome<std::string> Assumptions::encode(Context &context) const {
    return semantics::detail::checked([&]() -> Outcome<std::string> {
        detail::Execution execution(context);
        take(execution.step());
        take(execution.terms(layers_.size()));
        std::string output(identifier);
        frame(output, std::to_string(layers_.size()), execution);
        for (const auto &layer : layers_) {
            frame(output, std::to_string(layer.size()), execution);
            for (const auto &fact : layer) {
                const auto name = semantics::property_name(fact.property);
                if (name.empty()) return Failure{ErrorCode::InvalidArgument, "invalid semantic property"};
                frame(output, name, execution);
                frame(output, fact.truth ? "1" : "0", execution);
                frame(output, take(lmcas::encode(fact.subject, context)), execution);
                frame(output, fact.scope ? "1" : "0", execution);
                if (fact.scope) {
                    frame(output, take(lmcas::encode(fact.scope->variable, context)), execution);
                    frame(output, take(lmcas::encode(fact.scope->interval, context)), execution);
                }
            }
        }
        return output;
    });
}

Outcome<std::shared_ptr<const Assumptions>> Assumptions::decode(std::string_view source, Context &context) {
    return semantics::detail::checked([&]() -> Outcome<std::shared_ptr<const Assumptions>> {
        detail::Execution execution(context);
        take(execution.step());
        take(execution.input_bytes(source.size()));
        if (source.substr(0, identifier.size()) != identifier)
            return Failure{ErrorCode::CorruptEncoding, "unknown assumption encoding"};
        source.remove_prefix(identifier.size());
        const auto depth = unsigned_value(unframe(source, execution));
        take(execution.terms(depth));
        if (!depth || depth > source.size() / 3)
            return Failure{ErrorCode::CorruptEncoding, "invalid assumption scope count"};
        std::vector<std::vector<semantics::Condition>> layers;
        layers.reserve(depth);
        std::shared_ptr<const Assumptions> result;
        std::size_t total = 0;
        for (std::size_t level = 0; level < depth; ++level) {
            const auto count = unsigned_value(unframe(source, execution));
            if (count > execution.limits().max_expansion_terms - total)
                return Failure{ErrorCode::ResourceLimit, "semantic assumption budget exhausted"};
            total += count;
            if (count > source.size() / 9) return Failure{ErrorCode::CorruptEncoding, "truncated assumption records"};
            auto &facts = layers.emplace_back();
            facts.reserve(count);
            for (std::size_t i = 0; i < count; ++i) {
                const auto name = unframe(source, execution);
                const auto property = semantics::property_from_name(name);
                if (!property || semantics::property_name(*property) != name)
                    return Failure{ErrorCode::CorruptEncoding, "unknown assumption property"};
                const auto truth = unframe(source, execution);
                if (truth != "0" && truth != "1") return Failure{ErrorCode::CorruptEncoding, "invalid assumption truth bit"};
                auto subject = take(lmcas::decode(unframe(source, execution), context));
                semantics::Condition fact{std::move(subject), *property, truth == "1"};
                const auto scoped = unframe(source, execution);
                if (scoped != "0" && scoped != "1")
                    return Failure{ErrorCode::CorruptEncoding, "invalid assumption scope bit"};
                if (scoped == "1") {
                    auto variable = take(lmcas::decode(unframe(source, execution), context));
                    auto interval = take(lmcas::decode(unframe(source, execution), context));
                    fact.scope = semantics::FunctionalScope{std::move(variable), std::move(interval)};
                }
                facts.push_back(std::move(fact));
            }
            // Every restorable scope must be consistent, including currently hidden roots.
            result = take(from_layers(layers, context));
        }
        if (!source.empty()) return Failure{ErrorCode::CorruptEncoding, "trailing assumption encoding data"};
        return result;
    });
}
} // namespace lmcas
