#include <lmcas/rational.hpp>
#include <lmcas/text.hpp>

#include "core/expression_internal.hpp"

#include <map>

namespace lmcas::numbers {
namespace {
using detail::Execution;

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

bool zero(const Expression &value) noexcept {
    return value.number_properties()->zero;
}

Expression decimal_scale(std::uint64_t places, Context &context) {
    auto exponent = take(from_unsigned(places, context));
    return take(power(take(integer(10, context)), std::move(exponent), context));
}

void append(std::string &output, std::string_view text, Execution &execution) {
    if (text.size() > output.max_size() - output.size())
        throw Failure{ErrorCode::ResourceLimit, "decimal output size exceeded"};
    require(execution.input_bytes(output.size() + text.size()));
    require(execution.step(text.size()));
    output.append(text);
}

std::string expansion(RationalParts parts, bool repeating, Execution &execution) {
    auto &context = execution.context();
    const bool negative = parts.numerator.number_properties()->signbit && !zero(parts.numerator);
    if (negative) parts.numerator = take(negate(std::move(parts.numerator), context));
    auto division = take(divmod(std::move(parts.numerator), parts.denominator, context));
    std::string output;
    if (negative) append(output, "-", execution);
    append(output, take(display(division.quotient, context)), execution);
    if (zero(division.remainder)) return output;
    append(output, ".", execution);
    const auto ten = take(integer(10, context));
    const auto less = [&](const Expression &left, const Expression &right) {
        return take(numeric_compare(left, right, context)) < 0;
    };
    std::map<Expression, std::size_t, decltype(less)> seen(less);
    while (!zero(division.remainder)) {
        require(execution.step());
        if (repeating) {
            auto found = seen.lower_bound(division.remainder);
            if (found != seen.end() && !less(division.remainder, found->first)) {
                append(output, ")", execution);
                require(execution.input_bytes(output.size() + 1));
                require(execution.step(output.size() - found->second));
                output.insert(found->second, 1, '(');
                break;
            }
            require(execution.terms(seen.size() + 1));
            seen.emplace_hint(found, division.remainder, output.size());
        }
        auto scaled = take(multiply(std::move(division.remainder), ten, context));
        division = take(divmod(std::move(scaled), parts.denominator, context));
        append(output, take(display(division.quotient, context)), execution);
    }
    return output;
}

Expression truncated(RationalParts parts, std::int64_t places, Execution &execution) {
    auto &context = execution.context();
    if (zero(parts.numerator)) return std::move(parts.numerator);
    if (places == 0) return take(divmod(std::move(parts.numerator), std::move(parts.denominator), context)).quotient;
    const auto magnitude = places < 0 ? UINT64_C(0) - static_cast<std::uint64_t>(places)
                                     : static_cast<std::uint64_t>(places);
    if (places < 0) {
        // 10^k >= 2^k; a sufficiently coarse truncation needs no huge scale.
        if (magnitude >= take(bit_length(parts.numerator, context))) return take(integer(0, context));
    } else {
        const auto one = take(integer(1, context));
        if (take(numeric_equal(parts.denominator, one, context))) return std::move(parts.numerator);
    }
    auto scale = decimal_scale(magnitude, context);
    if (places > 0) {
        auto scaled = take(multiply(std::move(parts.numerator), scale, context));
        auto quotient = take(divmod(std::move(scaled), std::move(parts.denominator), context)).quotient;
        return take(rational(std::move(quotient), std::move(scale), context));
    }
    auto denominator = take(multiply(std::move(parts.denominator), scale, context));
    auto quotient = take(divmod(std::move(parts.numerator), std::move(denominator), context)).quotient;
    return take(multiply(std::move(quotient), std::move(scale), context));
}
} // namespace

Outcome<Expression> parse_rational(std::string_view text, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        require(execution.step());
        require(execution.input_bytes(text.size()));
        require(execution.step(text.size()));
        std::size_t pos = 0;
        const auto invalid = [&]() -> Failure {
            return {ErrorCode::InvalidArgument, "invalid rational literal", pos};
        };
        const auto sign = [&]() {
            if (pos < text.size() && (text[pos] == '+' || text[pos] == '-')) return text[pos++] == '-';
            return false;
        };
        const auto digits = [&]() {
            const auto begin = pos;
            while (pos < text.size() && text[pos] >= '0' && text[pos] <= '9') ++pos;
            return text.substr(begin, pos - begin);
        };
        const bool negative = sign();
        const auto begin = pos;
        const auto whole = digits();
        const bool point = pos < text.size() && text[pos] == '.';
        std::string_view fraction;
        if (point) {
            ++pos;
            fraction = digits();
        }
        const auto mantissa = text.substr(begin, pos - begin);
        std::string_view repeat;
        if (pos < text.size() && text[pos] == '(') {
            if (!point) throw invalid();
            ++pos;
            repeat = digits();
            if (repeat.empty() || pos == text.size() || text[pos] != ')') throw invalid();
            ++pos;
        }
        if (whole.empty() && fraction.empty()) throw invalid();
        bool exponent_negative = false;
        std::uint64_t exponent = 0;
        bool exponent_overflow = false;
        if (pos < text.size() && (text[pos] == 'e' || text[pos] == 'E')) {
            ++pos;
            exponent_negative = sign();
            const auto exponent_digits = digits();
            if (exponent_digits.empty()) throw invalid();
            for (const auto ch : exponent_digits) {
                require(execution.step());
                const auto digit = static_cast<unsigned>(ch - '0');
                if (exponent > (std::numeric_limits<std::uint64_t>::max() - digit) / 10)
                    exponent_overflow = true;
                if (!exponent_overflow) exponent = exponent * 10 + digit;
            }
        }
        if (pos != text.size()) throw invalid();
        auto result = take(exact(mantissa, context));
        if (!repeat.empty()) {
            auto numerator = take(exact(repeat, context));
            if (!zero(numerator)) {
                auto factor = take(subtract(decimal_scale(repeat.size(), context), take(integer(1, context)), context));
                auto denominator = take(multiply(std::move(factor), decimal_scale(fraction.size(), context), context));
                auto recurring = take(rational(std::move(numerator), std::move(denominator), context));
                result = take(add(std::move(result), std::move(recurring), context));
            }
        }
        if (!zero(result)) {
            if (exponent_overflow)
                throw Failure{ErrorCode::ResourceLimit, "rational exponent exceeds integer storage", pos};
            if (exponent != 0) {
                auto scale = decimal_scale(exponent, context);
                result = exponent_negative ? take(divide(std::move(result), std::move(scale), context))
                                           : take(multiply(std::move(result), std::move(scale), context));
            }
            if (negative) result = take(negate(std::move(result), context));
        }
        return result;
    });
}

Outcome<std::string> decimal_expansion(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::string> {
        Execution execution(context);
        return expansion(take(rational_parts(std::move(value), context)), true, execution);
    });
}

Outcome<std::string> decimal_expansion(Expression value, std::int64_t places, Context &context) {
    return guarded([&]() -> Outcome<std::string> {
        Execution execution(context);
        auto result = truncated(take(rational_parts(std::move(value), context)), places, execution);
        return expansion(take(rational_parts(std::move(result), context)), false, execution);
    });
}

Outcome<Expression> truncate_decimal(Expression value, std::int64_t places, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return truncated(take(rational_parts(std::move(value), context)), places, execution);
    });
}

} // namespace lmcas::numbers
