#include <lmcas/units.hpp>

#include "core/expression_internal.hpp"
#include "units_internal.hpp"

namespace lmcas::units {
namespace {
using detail::Execution;
using detail::Number;
using detail::UnitAccess;
using detail::UnitRegistry;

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

void name_input(std::string_view name, Execution &execution, bool unit) {
    require(execution.input_bytes(name.size()));
    require(execution.step(name.size()));
    if (!unit) return;
    if (name.empty()) throw Failure{ErrorCode::InvalidArgument, "unit name is empty"};
    for (char character : name) {
        if (!((character >= 'a' && character <= 'z') || (character >= 'A' && character <= 'Z') ||
              (character >= '0' && character <= '9') || character == '_'))
            throw Failure{ErrorCode::InvalidArgument, "unit name is invalid"};
    }
}

const Number &rational_input(const Expression &value, Execution &execution) {
    require(execution.step());
    require(detail::measure(value, execution));
    const auto *number = detail::number(value);
    if (!number || !number->is_finite() || number->is_approximate())
        throw Failure{ErrorCode::InvalidArgument, "unit arithmetic requires an exact rational number"};
    require(number->check_exact(execution));
    return *number;
}

Expression number_result(Outcome<Number> value, Execution &execution) {
    return take(detail::make_number(std::move(value), execution));
}

void dimension_size(std::size_t count, Execution &execution) {
    require(execution.terms(count));
    if (count == std::numeric_limits<std::size_t>::max())
        throw Failure{ErrorCode::ResourceLimit, "dimension storage limit exceeded"};
    require(execution.nodes(count + 1));
}

void dimension_input(const Dimension &value, Execution &execution) {
    require(execution.step());
    dimension_size(value.powers().size(), execution);
    std::size_t bytes = 0;
    for (const auto &entry : value.powers()) {
        if (entry.name.size() > execution.limits().max_input_bytes - bytes)
            throw Failure{ErrorCode::ResourceLimit, "dimension name byte budget exhausted"};
        bytes += entry.name.size();
        require(execution.step(entry.name.size()));
        rational_input(entry.exponent, execution);
    }
}

void definition_input(const UnitDefinition &value, Execution &execution) {
    require(execution.step());
    if (!value.scale_to_base()) throw Failure{ErrorCode::InvalidArgument, "moved-from unit definition"};
    dimension_input(value.dimension(), execution);
    rational_input(value.scale_to_base(), execution);
    dimension_size(value.dimension().powers().size() + 1, execution);
}

Dimension canonical(std::vector<DimensionPower> powers, Execution &execution) {
    dimension_size(powers.size(), execution);
    std::size_t bytes = 0;
    for (auto &entry : powers) {
        if (entry.name.size() > execution.limits().max_input_bytes - bytes)
            throw Failure{ErrorCode::ResourceLimit, "dimension name byte budget exhausted"};
        bytes += entry.name.size();
        name_input(entry.name, execution, false);
        rational_input(entry.exponent, execution);
    }
    std::sort(powers.begin(), powers.end(), [&](const auto &left, const auto &right) {
        require(execution.step(std::min(left.name.size(), right.name.size()) + 1));
        return left.name < right.name;
    });
    std::size_t end = 0;
    for (std::size_t begin = 0; begin < powers.size();) {
        std::size_t next = begin + 1;
        while (next < powers.size() && powers[begin].name == powers[next].name) {
            require(execution.step());
            powers[begin].exponent = number_result(Number::add(*detail::number(powers[begin].exponent),
                *detail::number(powers[next].exponent), execution), execution);
            ++next;
        }
        if (!detail::number(powers[begin].exponent)->is_zero()) {
            if (end != begin) powers[end] = std::move(powers[begin]);
            ++end;
        }
        begin = next;
    }
    powers.erase(powers.begin() + static_cast<std::ptrdiff_t>(end), powers.end());
    require(execution.check());
    return UnitAccess::dimension(std::move(powers));
}

Dimension combine(const Dimension &left, const Dimension &right, bool dividing, Execution &execution) {
    if (right.is_dimensionless()) return left;
    if (left.is_dimensionless() && !dividing) return right;
    std::vector<DimensionPower> result;
    const auto &a = left.powers();
    const auto &b = right.powers();
    if (a.size() > result.max_size() - b.size())
        throw Failure{ErrorCode::ResourceLimit, "dimension storage limit exceeded"};
    result.reserve(a.size() + b.size());
    std::size_t i = 0, j = 0;
    std::size_t bytes = 0;
    auto append = [&](const std::string &name, Expression exponent) {
        if (detail::number(exponent)->is_zero()) return;
        dimension_size(result.size() + 1, execution);
        if (name.size() > execution.limits().max_input_bytes - bytes)
            throw Failure{ErrorCode::ResourceLimit, "dimension name byte budget exhausted"};
        bytes += name.size();
        result.push_back({name, std::move(exponent)});
    };
    while (i < a.size() || j < b.size()) {
        require(execution.step());
        if (j == b.size() || (i < a.size() && a[i].name < b[j].name)) {
            append(a[i].name, a[i].exponent);
            ++i;
        } else if (i == a.size() || b[j].name < a[i].name) {
            append(b[j].name, dividing ? number_result(detail::number(b[j].exponent)->negate(execution), execution)
                                      : b[j].exponent);
            ++j;
        } else {
            const auto &x = *detail::number(a[i].exponent);
            const auto &y = *detail::number(b[j].exponent);
            append(a[i].name, number_result(dividing ? Number::subtract(x, y, execution)
                                                    : Number::add(x, y, execution), execution));
            ++i;
            ++j;
        }
    }
    return UnitAccess::dimension(std::move(result));
}

Dimension raised(const Dimension &value, const Number &exponent, Execution &execution) {
    if (exponent.is_zero() || value.is_dimensionless()) return {};
    std::vector<DimensionPower> result;
    result.reserve(value.powers().size());
    for (const auto &entry : value.powers()) {
        require(execution.step());
        result.push_back({entry.name, number_result(Number::multiply(*detail::number(entry.exponent),
            exponent, execution), execution)});
    }
    return UnitAccess::dimension(std::move(result));
}

int dimension_order(const Dimension &left, const Dimension &right, Execution &execution) {
    const auto &a = left.powers();
    const auto &b = right.powers();
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
        require(execution.step(std::min(a[i].name.size(), b[i].name.size()) + 1));
        const auto order = a[i].name.compare(b[i].name);
        if (order) return order < 0 ? -1 : 1;
        const auto exponent = take(detail::number(a[i].exponent)->compare(*detail::number(b[i].exponent), execution));
        if (exponent) return exponent;
    }
    return a.size() < b.size() ? -1 : a.size() > b.size() ? 1 : 0;
}

struct Predefined {
    std::string_view name;
    std::string_view scale;
    int length = 0;
    int mass = 0;
    int time = 0;
    int current = 0;
    std::string_view other;
};

constexpr Predefined predefined[] = {
    {"1", "1", 0, 0, 0, 0, {}},
    {"m", "1", 1, 0, 0, 0, {}}, {"km", "1000", 1, 0, 0, 0, {}},
    {"cm", "0.01", 1, 0, 0, 0, {}}, {"mm", "0.001", 1, 0, 0, 0, {}},
    {"kg", "1", 0, 1, 0, 0, {}}, {"g", "0.001", 0, 1, 0, 0, {}},
    {"s", "1", 0, 0, 1, 0, {}}, {"min", "60", 0, 0, 1, 0, {}},
    {"h", "3600", 0, 0, 1, 0, {}}, {"A", "1", 0, 0, 0, 1, {}},
    {"K", "1", 0, 0, 0, 0, "K"}, {"mol", "1", 0, 0, 0, 0, "mol"},
    {"cd", "1", 0, 0, 0, 0, "cd"},
    {"N", "1", 1, 1, -2, 0, {}}, {"Pa", "1", -1, 1, -2, 0, {}},
    {"J", "1", 2, 1, -2, 0, {}}, {"C", "1", 0, 0, 1, 1, {}},
    {"F", "1", -2, -1, 4, 2, {}}, {"H", "1", 2, 1, -2, -2, {}}
};

const Predefined *builtin(std::string_view name, Execution &execution) {
    for (const auto &entry : predefined) {
        require(execution.step());
        if (entry.name == name) return &entry;
    }
    return nullptr;
}

UnitDefinition builtin_definition(const Predefined &entry, Execution &execution) {
    std::vector<DimensionPower> powers;
    auto append = [&](std::string_view name, int exponent) {
        if (!exponent) return;
        dimension_size(powers.size() + 1, execution);
        name_input(name, execution, false);
        powers.push_back({std::string(name), number_result(Number::integer(exponent, execution), execution)});
    };
    // Already in lexical order.
    append("A", entry.current);
    if (!entry.other.empty()) append(entry.other, 1);
    append("kg", entry.mass);
    append("m", entry.length);
    append("s", entry.time);
    auto dimension = UnitAccess::dimension(std::move(powers));
    auto scale = number_result(Number::exact(entry.scale, execution), execution);
    auto value = UnitAccess::definition(std::move(dimension), std::move(scale));
    definition_input(value, execution);
    return value;
}

void publish(std::string_view name, UnitDefinition value, Execution &execution) {
    auto &state = UnitAccess::registry(execution.context());
    const auto count = state ? state->entries.size() : 0;
    require(execution.terms(count + 1));
    std::string owned_name(name);
    if (state) {
        require(execution.check());
        state->entries.emplace(std::move(owned_name), std::move(value));
    } else {
        auto created = std::make_shared<UnitRegistry>();
        created->entries.emplace(std::move(owned_name), std::move(value));
        require(execution.check());
        state = std::move(created);
    }
}

UnitDefinition resolved(std::string_view name, Execution &execution) {
    require(execution.step());
    name_input(name, execution, true);
    const auto &state = UnitAccess::registry(execution.context());
    if (state) {
        const auto found = state->entries.find(name);
        if (found != state->entries.end()) return found->second;
    }
    const auto *entry = builtin(name, execution);
    if (!entry) throw Failure{ErrorCode::UnknownName, "unit is not declared"};
    return builtin_definition(*entry, execution);
}

class UnitParser {
public:
    UnitParser(std::string_view text, Execution &execution) : text_(text), execution_(execution) {}

    UnitDefinition parse() {
        require(execution_.input_bytes(text_.size()));
        require(execution_.step(text_.size()));
        auto result = product();
        if (cursor_ != text_.size())
            throw Failure{ErrorCode::InvalidArgument, "invalid unit expression", cursor_};
        return result;
    }

private:
    std::string_view text_;
    Execution &execution_;
    std::size_t cursor_ = 0;

    UnitDefinition factor() {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        require(execution_.step());
        auto value = [&]() {
            if (cursor_ < text_.size() && text_[cursor_] == '(') {
                ++cursor_;
                auto nested = product();
                if (cursor_ == text_.size() || text_[cursor_] != ')')
                    throw Failure{ErrorCode::InvalidArgument, "unclosed unit expression", cursor_};
                ++cursor_;
                return nested;
            }
            const auto begin = cursor_;
            while (cursor_ < text_.size()) {
                const auto c = text_[cursor_];
                if (!((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                      (c >= '0' && c <= '9') || c == '_')) break;
                ++cursor_;
            }
            if (begin == cursor_)
                throw Failure{ErrorCode::InvalidArgument, "expected unit name", cursor_};
            return resolved(text_.substr(begin, cursor_ - begin), execution_);
        }();
        if (cursor_ < text_.size() && text_[cursor_] == '^') {
            ++cursor_;
            const auto begin = cursor_;
            if (cursor_ < text_.size() && (text_[cursor_] == '+' || text_[cursor_] == '-')) ++cursor_;
            const auto digits = cursor_;
            while (cursor_ < text_.size() && text_[cursor_] >= '0' && text_[cursor_] <= '9') ++cursor_;
            if (cursor_ == digits)
                throw Failure{ErrorCode::InvalidArgument, "expected integer unit exponent", cursor_};
            auto exponent = take(exact(text_.substr(begin, cursor_ - begin), execution_.context()));
            value = take(power(value, std::move(exponent), execution_.context()));
        }
        return value;
    }

    UnitDefinition product() {
        auto value = factor();
        while (cursor_ < text_.size() && (text_[cursor_] == '*' || text_[cursor_] == '/')) {
            const bool dividing = text_[cursor_++] == '/';
            auto right = factor();
            value = take(dividing ? divide(value, right, execution_.context())
                                  : multiply(value, right, execution_.context()));
        }
        return value;
    }
};

} // namespace

const std::vector<DimensionPower> &Dimension::powers() const noexcept {
    static const std::vector<DimensionPower> empty;
    return powers_ ? *powers_ : empty;
}

Outcome<Dimension> dimension(std::vector<DimensionPower> powers, Context &context) {
    return guarded([&]() -> Outcome<Dimension> {
        Execution execution(context);
        require(execution.step());
        return canonical(std::move(powers), execution);
    });
}

Outcome<Dimension> base_dimension(std::string_view name, Context &context) {
    return guarded([&]() -> Outcome<Dimension> {
        Execution execution(context);
        require(execution.step());
        name_input(name, execution, false);
        dimension_size(1, execution);
        std::vector<DimensionPower> powers;
        powers.push_back({std::string(name), number_result(Number::integer(1, execution), execution)});
        return UnitAccess::dimension(std::move(powers));
    });
}

Outcome<Dimension> multiply(const Dimension &left, const Dimension &right, Context &context) {
    return guarded([&]() -> Outcome<Dimension> {
        Execution execution(context);
        dimension_input(left, execution);
        dimension_input(right, execution);
        return combine(left, right, false, execution);
    });
}

Outcome<Dimension> divide(const Dimension &left, const Dimension &right, Context &context) {
    return guarded([&]() -> Outcome<Dimension> {
        Execution execution(context);
        dimension_input(left, execution);
        dimension_input(right, execution);
        return combine(left, right, true, execution);
    });
}

Outcome<Dimension> power(const Dimension &value, Expression exponent, Context &context) {
    return guarded([&]() -> Outcome<Dimension> {
        Execution execution(context);
        dimension_input(value, execution);
        const auto &checked = rational_input(exponent, execution);
        return raised(value, checked, execution);
    });
}

bool same_structure(const Dimension &left, const Dimension &right) noexcept {
    const auto &a = left.powers();
    const auto &b = right.powers();
    if (&a == &b) return true;
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (a[i].name != b[i].name || !lmcas::same_structure(a[i].exponent, b[i].exponent)) return false;
    return true;
}

Outcome<int> compare(const Dimension &left, const Dimension &right, Context &context) {
    return guarded([&]() -> Outcome<int> {
        Execution execution(context);
        dimension_input(left, execution);
        dimension_input(right, execution);
        return dimension_order(left, right, execution);
    });
}

Outcome<UnitDefinition> definition(Dimension dimension, Expression scale_to_base, Context &context) {
    return guarded([&]() -> Outcome<UnitDefinition> {
        Execution execution(context);
        dimension_input(dimension, execution);
        const auto &scale = rational_input(scale_to_base, execution);
        if (scale.is_zero() || scale.is_negative())
            throw Failure{ErrorCode::InvalidArgument, "unit scale must be positive"};
        dimension_size(dimension.powers().size() + 1, execution);
        return UnitAccess::definition(std::move(dimension), std::move(scale_to_base));
    });
}

Outcome<UnitDefinition> multiply(const UnitDefinition &left, const UnitDefinition &right, Context &context) {
    return guarded([&]() -> Outcome<UnitDefinition> {
        Execution execution(context);
        definition_input(left, execution);
        definition_input(right, execution);
        auto dimension = combine(left.dimension(), right.dimension(), false, execution);
        auto scale = number_result(Number::multiply(*detail::number(left.scale_to_base()),
            *detail::number(right.scale_to_base()), execution), execution);
        dimension_size(dimension.powers().size() + 1, execution);
        return UnitAccess::definition(std::move(dimension), std::move(scale));
    });
}

Outcome<UnitDefinition> divide(const UnitDefinition &left, const UnitDefinition &right, Context &context) {
    return guarded([&]() -> Outcome<UnitDefinition> {
        Execution execution(context);
        definition_input(left, execution);
        definition_input(right, execution);
        auto dimension = combine(left.dimension(), right.dimension(), true, execution);
        auto scale = number_result(Number::divide(*detail::number(left.scale_to_base()),
            *detail::number(right.scale_to_base()), execution), execution);
        dimension_size(dimension.powers().size() + 1, execution);
        return UnitAccess::definition(std::move(dimension), std::move(scale));
    });
}

Outcome<UnitDefinition> power(const UnitDefinition &value, Expression exponent, Context &context) {
    return guarded([&]() -> Outcome<UnitDefinition> {
        Execution execution(context);
        definition_input(value, execution);
        const auto &checked = rational_input(exponent, execution);
        if (!checked.is_integer()) throw Failure{ErrorCode::InvalidArgument, "unit power requires an exact integer"};
        auto dimension = raised(value.dimension(), checked, execution);
        const auto &scale_number = *detail::number(value.scale_to_base());
        const auto one = take(Number::integer(1, execution));
        auto scale = scale_number.same_structure(one) ? value.scale_to_base()
            : number_result(Number::exact_integer_power(scale_number, checked, execution), execution);
        dimension_size(dimension.powers().size() + 1, execution);
        return UnitAccess::definition(std::move(dimension), std::move(scale));
    });
}

Outcome<void> declare_base(std::string_view name, Context &context) {
    return guarded([&]() -> Outcome<void> {
        Execution execution(context);
        require(execution.step());
        name_input(name, execution, true);
        const auto &state = UnitAccess::registry(context);
        if ((state && state->entries.find(name) != state->entries.end()) || builtin(name, execution))
            throw Failure{ErrorCode::InvalidArgument, "unit name is already declared"};
        auto dimension = take(base_dimension(name, context));
        auto value = UnitAccess::definition(std::move(dimension), number_result(Number::integer(1, execution), execution));
        definition_input(value, execution);
        publish(name, std::move(value), execution);
        return {};
    });
}

Outcome<void> declare_derived(std::string_view name, UnitDefinition value, Context &context) {
    return guarded([&]() -> Outcome<void> {
        Execution execution(context);
        require(execution.step());
        name_input(name, execution, true);
        definition_input(value, execution);
        auto &state = UnitAccess::registry(context);
        if (state && state->entries.find(name) != state->entries.end())
            throw Failure{ErrorCode::InvalidArgument, "unit name is already declared"};
        if (const auto *entry = builtin(name, execution)) {
            const auto expected = builtin_definition(*entry, execution);
            if (dimension_order(expected.dimension(), value.dimension(), execution) != 0 ||
                take(detail::number(expected.scale_to_base())->compare(*detail::number(value.scale_to_base()), execution)) != 0)
                throw Failure{ErrorCode::InvalidArgument, "unit name is already declared"};
        }
        publish(name, std::move(value), execution);
        return {};
    });
}

Outcome<UnitDefinition> resolve(std::string_view name, Context &context) {
    return guarded([&]() -> Outcome<UnitDefinition> {
        Execution execution(context);
        return resolved(name, execution);
    });
}

Outcome<UnitDefinition> resolve_expression(std::string_view expression, Context &context) {
    return guarded([&]() -> Outcome<UnitDefinition> {
        Execution execution(context);
        return UnitParser(expression, execution).parse();
    });
}

Outcome<Expression> conversion_factor(const UnitDefinition &source, const UnitDefinition &target, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        definition_input(source, execution);
        definition_input(target, execution);
        if (dimension_order(source.dimension(), target.dimension(), execution) != 0)
            throw Failure{ErrorCode::Domain, "unit conversion requires equal dimensions",
                          0, 0, FailureReason::DimensionMismatch};
        return number_result(Number::divide(*detail::number(source.scale_to_base()),
            *detail::number(target.scale_to_base()), execution), execution);
    });
}

Outcome<Expression> conversion_factor(std::string_view source, std::string_view target, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto from = resolved(source, execution);
        const auto to = resolved(target, execution);
        return conversion_factor(from, to, context);
    });
}

} // namespace lmcas::units
