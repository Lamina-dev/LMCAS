#pragma once

#include "execution.hpp"

#include <lmcas/functions.hpp>
#include <array>
#include <lmmc/decimal.h>
#include <lmmc/numeric.h>
#include <cstdint>
#include <memory>
#include <string>
#include <optional>
#include <string_view>

namespace lmcas::detail {

enum class NumericBinary { Add, Subtract, Multiply, Divide };

struct ExtendedOperand { bool infinite; bool negative; bool zero; bool extended_real; };
enum class ExtendedResult { Finite, PositiveZero, NegativeZero, One, PositiveInfinity, NegativeInfinity, Undefined };
ExtendedResult extended_arithmetic(NumericBinary, ExtendedOperand, ExtendedOperand) noexcept;
enum class InfiniteFunctionValue { Undefined, Zero, PositiveInfinity, HalfPi, NegativeInfinity, One, NegativeOne, Two };
InfiniteFunctionValue infinite_function_value(Function, bool negative) noexcept;
class Number;
Outcome<ExtendedResult> extended_power_class(const Number &, const Number &, Execution &);

struct NumericCall {
    Execution &execution;
    std::optional<Failure> failure;
    lmmc_numeric_context_t context;

    NumericCall(std::int64_t precision, Execution &, bool negate_result = false);
    void check(lmmc_numeric_code_t, std::uint32_t status);
};

class Number {
public:
    Number(Number &&) noexcept = default;
    Number &operator=(Number &&) noexcept = default;
    Number(const Number &) = delete;
    Number &operator=(const Number &) = delete;
    ~Number() = default;

    static Outcome<Number> integer(std::int64_t, Execution &);
    static Outcome<Number> infinity(InfinitySign, Execution &);
    static Outcome<Number> unsigned_integer(std::uint64_t, Execution &);
    Outcome<Number> exact_integer(Execution &) const;
    Outcome<Number> exact_value(Execution &) const;
    Outcome<void> check_exact(Execution &) const;
    Outcome<std::array<Number, 2>> rational_parts(Execution &) const;
    static Outcome<std::array<Number, 2>> integer_divmod(const Number &, const Number &, Execution &);
    Outcome<Number> integer_sqrt(Execution &, bool *exact = nullptr) const;
    Outcome<std::optional<Number>> exact_square_root(Execution &) const;
    // Positive scale and integer radicand, such that sqrt(n) = scale * sqrt(radicand).
    Outcome<std::optional<std::array<Number, 2>>> square_factors(Execution &) const;
    static Outcome<Number> integer_gcd(const Number &, const Number &, Execution &);
    static Outcome<Number> integer_lcm(const Number &, const Number &, Execution &);
    static Outcome<Number> integer_power_mod(const Number &, const Number &, const Number &, Execution &);
    Outcome<Number> integer_shift(const Number &count, bool left, Execution &) const;
    Outcome<std::size_t> bit_length(Execution &) const;
    Outcome<std::size_t> trailing_zeros(Execution &) const;
    Outcome<std::optional<bool>> integer_prime(Execution &) const;
    static Outcome<Number> exact(std::string_view, Execution &);
    static Outcome<Number> stored_approximate(std::string_view, std::int64_t, Execution &);
    static Outcome<Number> from_binary64(double, Execution &);
    static Outcome<Number> from_binary64(double, std::int64_t, Execution &);
    static Outcome<Number> add(const Number &, const Number &, Execution &, std::int64_t participating_precision = 0);
    static Outcome<Number> subtract(const Number &, const Number &, Execution &);
    static Outcome<Number> multiply(const Number &, const Number &, Execution &, std::int64_t participating_precision = 0);
    static Outcome<Number> divide(const Number &, const Number &, Execution &);
    static Outcome<Number> extended_arithmetic(const Number &, const Number &, NumericBinary, Execution &,
                                              std::int64_t participating_precision = 0);
    static Outcome<Number> exact_integer_power(const Number &, const Number &, Execution &);
    static Outcome<Number> extended_power(const Number &, const Number &, Execution &,
                                         std::int64_t participating_precision = 0);
    static Outcome<std::array<Number, 2>> complex_arithmetic(
        const Number &, const Number &, const Number &, const Number &, NumericBinary, Execution &,
        std::int64_t participating_precision = 0);
    static Outcome<std::array<Number, 2>> complex_negate(const Number &, const Number &, Execution &,
                                                      std::int64_t participating_precision = 0);
    static Outcome<std::array<Number, 2>> complex_integer_power(
        const Number &, const Number &, const Number &, Execution &, std::int64_t participating_precision = 0);
    Outcome<bool> requires_complex(Function, Execution &) const;
    Outcome<Number> integer_image(Function, Execution &) const;
    static Outcome<Number> evaluate_binary(
        Function, const Number &, const Number &, std::int64_t, Execution &, bool negate_result = false);
    Outcome<Number> evaluate(Function, std::int64_t, Execution &, bool negate_result = false) const;
    Outcome<Number> evaluate_infinite(Function, std::int64_t, Execution &) const;
    Outcome<std::array<Number, 2>> evaluate_principal(Function, std::int64_t, Execution &,
                                                    bool negate_result = false) const;
    static Outcome<std::array<Number, 2>> evaluate_complex(
        Function, const Number &, const Number &, std::int64_t, Execution &, bool negate_result = false);
    Outcome<std::array<Number, 2>> real_power(const Number &, std::int64_t, Execution &) const;
    Outcome<Number> approximate(std::int64_t, Execution &, bool negate_result = false) const;
    Outcome<Number> rounding_probe(std::int64_t, std::uint32_t &flags, Execution &) const;
    static Outcome<Number> finish_probe(Number value, std::uint32_t flags, Execution &);
    Outcome<Number> negate(Execution &) const;
    Outcome<double> to_binary64(Execution &) const;
    Outcome<std::int64_t> to_i64(Execution &) const;
    Outcome<std::uint64_t> to_u64(Execution &) const;
    Outcome<int> compare(const Number &, Execution &) const;
    bool same_structure(const Number &) const noexcept;
    Outcome<int> compare_structure(const Number &, Execution &) const;
    std::uint64_t hash() const noexcept { return hash_; }
    bool is_integer() const noexcept { return integral_; }
    bool is_finite() const noexcept { return infinity_ == 0; }
    bool is_zero() const noexcept;
    bool is_exact_one() const noexcept { return is_finite() && !is_approximate() && !numerator_ && small_ == 1; }
    std::optional<std::uint64_t> small_unsigned() const noexcept {
        if (!is_finite() || is_approximate() || numerator_ || small_ < 0) return std::nullopt;
        return static_cast<std::uint64_t>(small_);
    }
    bool is_canonical() const noexcept { return is_finite() && !payload_; }
    bool is_negative() const noexcept;
    bool is_approximate() const noexcept { return precision_ != 0; }
    std::int64_t precision() const noexcept { return precision_; }
    Outcome<std::string> display(Execution &) const;
    Outcome<std::string> encode(Execution &) const;
    static Outcome<Number> decode(std::string_view, Execution &);

private:
    struct DeleteDecimal {
        void operator()(lmmc_decimal_t *value) const noexcept { lmmc_decimal_delete(value); }
    };
    using Decimal = std::unique_ptr<lmmc_decimal_t, DeleteDecimal>;
    Number() noexcept = default;
    friend struct NumberOps;
    friend struct NumberNumericAccess;

    // Exact fractions are reduced, with exponent-zero integers and positive denominator.
    // A null numerator denotes the inline integer; a null denominator denotes one.
    // payload preserves lexical cohorts, or the actual stored approximate value.
    std::int64_t small_ = 0;
    Decimal numerator_;
    Decimal denominator_;
    Decimal payload_;
    std::int64_t precision_ = 0;
    std::uint64_t hash_ = 0;
    bool integral_ = true;
    std::int8_t infinity_ = 0;
};

/* Private bridge: Decimal storage remains owned by Number, never by the SDK. */
struct NumberNumericAccess {
    using Decimal = Number::Decimal;
    struct Real {
        Decimal numerator, denominator;
        lmmc_numeric_real_view_t view() const noexcept { return {numerator.get(), denominator.get()}; }
    };
    static Real lower(const Number &, std::int64_t, Execution &);
    static Real lower(Expression, std::int64_t, Execution &, const char *domain_message);
    static Outcome<Decimal> materialize(const Number &, std::int64_t, Execution &);
    static Outcome<Number> import(const lmmc_decimal_t *, std::int64_t, Execution &);
    static Outcome<void> assign(lmmc_decimal_t *, const Number &, std::int64_t, Execution &);
};

} // namespace lmcas::detail
