#include "number.hpp"
#include "profile.hpp"

#include <lmmc/numeric.h>
#include <lmmc/decimal_binary64.h>
#include <lmmc/decimal_compare.h>
#include <lmmc/decimal_convert.h>
#include <lmmc/decimal_inspect.h>
#include <lmmc/decimal_integer.h>
#include <lmmc/decimal_quantum.h>
#include <lmmc/decimal_roots.h>

#include <algorithm>
#include <cassert>
#include <charconv>
#include <cstring>
#include <limits>
#include <new>
#include <optional>
#include <stdexcept>
#include <vector>

namespace lmcas::detail {
namespace {

template<class T, class F>
Outcome<T> guarded(F &&operation) {
    try { return operation(); }
    catch (const Failure &error) { return error; }
    catch (const std::bad_alloc &) {
        return Failure{ErrorCode::AllocationFailure, "number allocation failed"};
    }
    catch (const std::length_error &) {
        return Failure{ErrorCode::ResourceLimit, "number storage size exceeded"};
    }
}

void require(Outcome<void> result) {
    if (!result) throw result.error();
}

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

[[noreturn]] void resource() {
    throw Failure{ErrorCode::ResourceLimit, "number coefficient budget exhausted"};
}

void decimal_result(int ok, std::uint32_t status, Execution &execution) {
    execution.status(status);
    if (status & LMMC_DECIMAL_MALLOC_ERROR)
        throw Failure{ErrorCode::AllocationFailure, "decimal allocation failed", 0, status};
    if (status & LMMC_DECIMAL_CONVERSION_SYNTAX)
        throw Failure{ErrorCode::InvalidArgument, "invalid decimal text", 0, status};
    if (status & (LMMC_DECIMAL_OVERFLOW | LMMC_DECIMAL_UNDERFLOW))
        throw Failure{ErrorCode::NumericalRange, "decimal result outside numerical range", 0, status};
    if (!ok || (status & LMMC_DECIMAL_ERRORS))
        throw Failure{ErrorCode::Domain, "undefined number operation", 0, status};
}

std::size_t sum_size(std::size_t a, std::size_t b) {
    if (b > std::numeric_limits<std::size_t>::max() - a) resource();
    return a + b;
}

std::uint64_t mix(std::uint64_t hash, std::uint64_t value) noexcept {
    for (unsigned i = 0; i != 8; ++i) {
        hash = (hash ^ (value & 255)) * UINT64_C(1099511628211);
        value >>= 8;
    }
    return hash;
}

lmmc_numeric_function_t map_function(Function function) {
    switch (function) {
    case Function::Sin: return LMMC_NUMERIC_SIN;
    case Function::Cos: return LMMC_NUMERIC_COS;
    case Function::Exp: return LMMC_NUMERIC_EXP;
    case Function::Ln: return LMMC_NUMERIC_LN;
    case Function::Log10: return LMMC_NUMERIC_LOG10;
    case Function::Sqrt: return LMMC_NUMERIC_SQRT;
    case Function::Abs: return LMMC_NUMERIC_ABS;
    case Function::Asin: return LMMC_NUMERIC_ASIN;
    case Function::Acos: return LMMC_NUMERIC_ACOS;
    case Function::Atan: return LMMC_NUMERIC_ATAN;
    case Function::Tan: return LMMC_NUMERIC_TAN;
    case Function::Cot: return LMMC_NUMERIC_COT;
    case Function::Sec: return LMMC_NUMERIC_SEC;
    case Function::Csc: return LMMC_NUMERIC_CSC;
    case Function::Sinh: return LMMC_NUMERIC_SINH;
    case Function::Cosh: return LMMC_NUMERIC_COSH;
    case Function::Tanh: return LMMC_NUMERIC_TANH;
    case Function::Asinh: return LMMC_NUMERIC_ASINH;
    case Function::Acosh: return LMMC_NUMERIC_ACOSH;
    case Function::Atanh: return LMMC_NUMERIC_ATANH;
    case Function::Expm1: return LMMC_NUMERIC_EXPM1;
    case Function::Log1p: return LMMC_NUMERIC_LOG1P;
    case Function::Erf: return LMMC_NUMERIC_ERF;
    case Function::Erfc: return LMMC_NUMERIC_ERFC;
    case Function::Gamma: return LMMC_NUMERIC_GAMMA;
    case Function::LogGamma: return LMMC_NUMERIC_LOG_GAMMA;
    case Function::Digamma: return LMMC_NUMERIC_DIGAMMA;
    case Function::LambertW: return LMMC_NUMERIC_LAMBERT_W;
    case Function::LambertWMinusOne: return LMMC_NUMERIC_LAMBERT_W_MINUS_ONE;
    case Function::Si: return LMMC_NUMERIC_SI;
    case Function::Zeta: return LMMC_NUMERIC_ZETA;
    case Function::EllipticE: return LMMC_NUMERIC_ELLIPTIC_E;
    case Function::EllipticK: return LMMC_NUMERIC_ELLIPTIC_K;
    case Function::RealPart: case Function::ImagPart: case Function::Conjugate: case Function::Arg:
    case Function::Ei: case Function::Ci: case Function::Li:
    case Function::Beta: case Function::Atan2: case Function::Max: case Function::Min:
    case Function::Sign: case Function::Floor: case Function::Ceil: case Function::Round:
    case Function::Log: case Function::Remainder: break;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown numeric function"};
}

} // namespace

NumericCall::NumericCall(std::int64_t precision, Execution &owner, bool negate_result) : execution(owner) {
    if (!lmmc_numeric_context_init(&context, precision))
        throw Failure{ErrorCode::InvalidArgument, "invalid numeric precision"};
    context.decimal = take(execution.decimal_context(precision));
    if (negate_result) {
        if (context.decimal.round == LMMC_DECIMAL_ROUND_CEILING)
            context.decimal.round = LMMC_DECIMAL_ROUND_FLOOR;
        else if (context.decimal.round == LMMC_DECIMAL_ROUND_FLOOR)
            context.decimal.round = LMMC_DECIMAL_ROUND_CEILING;
    }
    context.max_coefficient_bits = execution.limits().max_integer_bits;
    context.work_user = this;
    context.charge = [](void *user, std::size_t steps) noexcept {
        auto &call = *static_cast<NumericCall *>(user);
        const auto result = call.execution.step(steps);
        if (result) return 1;
        call.failure = result.error();
        return 0;
    };
}

void NumericCall::check(lmmc_numeric_code_t code, std::uint32_t status) {
    execution.status(status);
    switch (code) {
    case LMMC_NUMERIC_OK: return;
    case LMMC_NUMERIC_INTERRUPTED:
        if (failure) throw *failure;
        throw Failure{ErrorCode::InternalInvariant, "numeric callback interrupted without failure", 0, status};
    case LMMC_NUMERIC_INVALID_ARGUMENT:
        throw Failure{ErrorCode::InvalidArgument, "invalid numeric argument", 0, status};
    case LMMC_NUMERIC_DOMAIN:
        throw Failure{ErrorCode::Domain, "undefined numeric operation", 0, status};
    case LMMC_NUMERIC_RESOURCE_LIMIT:
        throw Failure{ErrorCode::ResourceLimit, "numeric coefficient budget exhausted", 0, status};
    case LMMC_NUMERIC_ALLOCATION_FAILURE:
        throw Failure{ErrorCode::AllocationFailure, "numeric allocation failed", 0, status};
    case LMMC_NUMERIC_RANGE:
        throw Failure{ErrorCode::NumericalRange, "numeric result outside numerical range", 0, status};
    case LMMC_NUMERIC_NONCONVERGENCE:
        throw Failure{ErrorCode::Nonconvergence, "numeric operation did not converge", 0, status};
    case LMMC_NUMERIC_INTERNAL_INVARIANT:
        throw Failure{ErrorCode::InternalInvariant, "numeric invariant failed", 0, status};
    }
    throw Failure{ErrorCode::InternalInvariant, "unknown numeric result", 0, status};
}

ExtendedResult extended_arithmetic(NumericBinary operation, ExtendedOperand a, ExtendedOperand b) noexcept {
    if (!a.infinite && !b.infinite) return ExtendedResult::Finite;
    if (!a.extended_real || !b.extended_real) return ExtendedResult::Undefined;
    const bool negative = a.negative != b.negative;
    switch (operation) {
    case NumericBinary::Add:
    case NumericBinary::Subtract: {
        const bool right_negative = b.negative != (operation == NumericBinary::Subtract);
        if (a.infinite && b.infinite && a.negative != right_negative)
            return ExtendedResult::Undefined;
        return (a.infinite ? a.negative : right_negative) ?
            ExtendedResult::NegativeInfinity : ExtendedResult::PositiveInfinity;
    }
    case NumericBinary::Multiply:
        if (a.zero || b.zero) return ExtendedResult::Undefined;
        return negative ? ExtendedResult::NegativeInfinity : ExtendedResult::PositiveInfinity;
    case NumericBinary::Divide:
        if ((a.infinite && b.infinite) || b.zero) return ExtendedResult::Undefined;
        if (b.infinite) return negative ? ExtendedResult::NegativeZero : ExtendedResult::PositiveZero;
        return negative ? ExtendedResult::NegativeInfinity : ExtendedResult::PositiveInfinity;
    }
    return ExtendedResult::Undefined;
}

InfiniteFunctionValue infinite_function_value(Function function, bool negative) noexcept {
    switch (function) {
    case Function::RealPart:
    case Function::Conjugate:
    case Function::Floor:
    case Function::Ceil:
    case Function::Round:
        return negative ? InfiniteFunctionValue::NegativeInfinity : InfiniteFunctionValue::PositiveInfinity;
    case Function::ImagPart: return InfiniteFunctionValue::Zero;
    case Function::Arg: return InfiniteFunctionValue::Undefined;
    case Function::Abs: return InfiniteFunctionValue::PositiveInfinity;
    case Function::Exp: return negative ? InfiniteFunctionValue::Zero : InfiniteFunctionValue::PositiveInfinity;
    case Function::Ln:
    case Function::Log10:
    case Function::Sqrt:
    case Function::Acosh:
    case Function::Log1p:
    case Function::Gamma:
    case Function::LogGamma:
    case Function::Digamma:
    case Function::LambertW:
    case Function::Li:
        return negative ? InfiniteFunctionValue::Undefined : InfiniteFunctionValue::PositiveInfinity;
    case Function::Sin:
    case Function::Cos:
    case Function::Asin:
    case Function::Acos:
    case Function::Tan:
    case Function::Cot:
    case Function::Sec:
    case Function::Csc:
    case Function::Atanh:
    case Function::LambertWMinusOne:
    case Function::Beta:
    case Function::Atan2:
    case Function::Max:
    case Function::Min:
    case Function::Log:
    case Function::Remainder:
        return InfiniteFunctionValue::Undefined;
    case Function::Zeta: return negative ? InfiniteFunctionValue::Undefined : InfiniteFunctionValue::One;
    case Function::EllipticE:
        return negative ? InfiniteFunctionValue::PositiveInfinity : InfiniteFunctionValue::Undefined;
    case Function::EllipticK: return negative ? InfiniteFunctionValue::Zero : InfiniteFunctionValue::Undefined;
    case Function::Atan:
    case Function::Si: return InfiniteFunctionValue::HalfPi;
    case Function::Sinh:
    case Function::Asinh:
        return negative ? InfiniteFunctionValue::NegativeInfinity : InfiniteFunctionValue::PositiveInfinity;
    case Function::Cosh: return InfiniteFunctionValue::PositiveInfinity;
    case Function::Tanh:
    case Function::Erf:
    case Function::Sign: return negative ? InfiniteFunctionValue::NegativeOne : InfiniteFunctionValue::One;
    case Function::Erfc: return negative ? InfiniteFunctionValue::Two : InfiniteFunctionValue::Zero;
    case Function::Ei: return negative ? InfiniteFunctionValue::Zero : InfiniteFunctionValue::PositiveInfinity;
    case Function::Ci: return negative ? InfiniteFunctionValue::Undefined : InfiniteFunctionValue::Zero;
    case Function::Expm1: return negative ? InfiniteFunctionValue::NegativeOne : InfiniteFunctionValue::PositiveInfinity;
    }
    return InfiniteFunctionValue::Undefined;
}

struct NumberOps {
    using Decimal = Number::Decimal;
    struct Fraction { Decimal n; Decimal d; };
    enum class Op { Add, Subtract, Multiply, Divide };

    static Decimal make(Execution &execution) {
        LMCAS_PROFILE_COUNT(DecimalNew);
        require(execution.step());
        std::uint32_t status = 0;
        Decimal value(lmmc_decimal_new(nullptr, &status));
        decimal_result(value != nullptr, status, execution);
        return value;
    }

    // Decimal coefficient storage is bounded before exponent expansion. The
    // lower bound 3*(digits-1) permits at most a small constant slack; the exact
    // binary length is checked after construction, not a floating-point estimate.
    static void digits_budget(std::size_t digits, Execution &execution) {
        if (digits && digits - 1 > execution.limits().max_integer_bits / 3) resource();
        require(execution.check());
    }

    static void coefficient_budget(const lmmc_decimal_t *value, Execution &execution) {
        digits_budget(lmmc_decimal_digits(value), execution);
        require(execution.step());
        std::uint32_t status = 0;
        std::size_t bits = 0;
        const int ok = lmmc_decimal_coefficient_bits_q(&bits, value, &status);
        decimal_result(ok, status, execution);
        require(execution.integer_bits(std::max<std::size_t>(1, bits)));
    }

    static lmmc_decimal_context_t exact_context(std::size_t digits, Execution &execution) {
        digits_budget(digits, execution);
        if (digits > static_cast<std::uint64_t>(LMMC_DECIMAL_MAX_PRECISION)) resource();
        lmmc_decimal_context_t context;
        lmmc_decimal_context_init(&context, static_cast<std::int64_t>(std::max<std::size_t>(1, digits)));
        return context;
    }

    static lmmc_decimal_context_t working_context(std::int64_t precision, Execution &execution) {
        auto context = take(execution.decimal_context(precision));
        if (static_cast<std::uint64_t>(precision) > std::numeric_limits<std::size_t>::max()) resource();
        digits_budget(static_cast<std::size_t>(precision), execution);
        return context;
    }

    static Number infinite(bool negative, std::int64_t precision, Execution &execution) {
        require(execution.step());
        if (precision) working_context(precision, execution);
        Number result;
        result.infinity_ = negative ? -1 : 1;
        result.integral_ = false;
        result.precision_ = precision;
        result.hash_ = mix(mix(UINT64_C(0x494e46494e495459), negative ? 1 : 0),
                           static_cast<std::uint64_t>(precision));
        return result;
    }

    static Number extended(ExtendedResult value, std::int64_t precision, Execution &execution) {
        if (value == ExtendedResult::PositiveInfinity || value == ExtendedResult::NegativeInfinity)
            return infinite(value == ExtendedResult::NegativeInfinity, precision, execution);
        if (value == ExtendedResult::Undefined)
            throw Failure{ErrorCode::Domain, "undefined extended-real operation"};
        if (value == ExtendedResult::Finite)
            throw Failure{ErrorCode::InternalInvariant, "expected an extended-real result"};
        const auto integer = value == ExtendedResult::One ? 1 : 0;
        if (!precision) {
            auto result = take(Number::integer(integer, execution));
            if (value == ExtendedResult::NegativeZero) result.payload_ = parse("-0", execution);
            return result;
        }
        working_context(precision, execution);
        auto payload = value == ExtendedResult::NegativeZero ? parse("-0", execution) : small(integer, execution);
        return stored(std::move(payload), precision, execution);
    }

    static bool odd(const Number &number, Execution &execution) {
        const auto *value = number.payload_ ? number.payload_.get() : number.numerator_.get();
        if (!value) return number.small_ % 2 != 0;
        require(execution.step(lmmc_decimal_digits(value)));
        std::uint32_t status = 0;
        int result = 0;
        const int ok = lmmc_decimal_is_odd_q(&result, value, &status);
        decimal_result(ok, status, execution);
        return result != 0;
    }

    static Decimal small(std::int64_t value, Execution &execution) {
        auto result = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_set_i64_exact_q(result.get(), value, &status);
        decimal_result(ok, status, execution);
        return result;
    }

    static Decimal copy(const lmmc_decimal_t *value, Execution &execution) {
        LMCAS_PROFILE_COUNT(DecimalCopy);
        auto result = make(execution);
        require(execution.step(lmmc_decimal_digits(value)));
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_copy_q(result.get(), value, &status);
        decimal_result(ok, status, execution);
        return result;
    }

    static Decimal parse(std::string_view text, Execution &execution) {
        require(execution.step(text.size()));
        std::size_t digits = 0;
        for (char c : text) {
            if (c == 'e' || c == 'E') break;
            if (c >= '0' && c <= '9') ++digits;
        }
        digits_budget(digits, execution);
        auto result = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_set_text_exact_q(result.get(), text.data(), text.size(), &status);
        decimal_result(ok, status, execution);
        if (lmmc_decimal_kind(result.get()) != LMMC_DECIMAL_FINITE)
            throw Failure{ErrorCode::Domain, "number must be finite"};
        coefficient_budget(result.get(), execution);
        return result;
    }

    static std::string text(const lmmc_decimal_t *value, Execution &execution) {
        require(execution.step(lmmc_decimal_digits(value)));
        std::uint32_t status = 0;
        char *raw = lmmc_decimal_to_scientific(value, 1, nullptr, &status);
        decimal_result(raw != nullptr, status, execution);
        assert(raw != nullptr);
        struct Buffer {
            char *data;
            ~Buffer() { lmmc_decimal_buffer_free(data, nullptr); }
        } buffer{raw};
        return std::string(raw);
    }

    static Decimal rescale(const lmmc_decimal_t *value, std::int64_t exponent,
                           std::size_t digits, Execution &execution) {
        auto context = exact_context(digits, execution);
        require(execution.step(digits));
        auto result = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_rescale_q(result.get(), value, exponent, &context, &status);
        decimal_result(ok, status, execution);
        if (status & LMMC_DECIMAL_INEXACT)
            throw Failure{ErrorCode::InternalInvariant, "inexact integer rescaling"};
        return result;
    }

    static std::size_t division_work(std::size_t dividend, std::size_t divisor) {
        // Basecase division visits quotient positions, each across the divisor.
        const auto quotient = dividend >= divisor ? dividend - divisor + 1 : 1;
        if (divisor && quotient > std::numeric_limits<std::size_t>::max() / divisor) resource();
        return sum_size(dividend, quotient * divisor);
    }

    static Decimal binary(const lmmc_decimal_t *a, const lmmc_decimal_t *b,
                          Op op, Execution &execution) {
        const auto da = lmmc_decimal_digits(a), db = lmmc_decimal_digits(b);
        const auto digits = op == Op::Multiply ? sum_size(da, db) : sum_size(std::max(da, db), 1);
        auto context = exact_context(digits, execution);
        // Charge the schoolbook digit products at the call that performs them.
        // Decimal owns its internal workspace; Euclid and powering charge each
        // iteration separately rather than charging once at the public entry.
        const auto work = (op == Op::Add || op == Op::Subtract) ? digits :
            op == Op::Divide ? division_work(da, db) :
            (da && db > std::numeric_limits<std::size_t>::max() / da ?
             std::numeric_limits<std::size_t>::max() : da * db);
        require(execution.step(work));
        auto result = make(execution);
        std::uint32_t status = 0;
        int ok;
        switch (op) {
        case Op::Add: ok = lmmc_decimal_add_q(result.get(), a, b, &context, &status); break;
        case Op::Subtract: ok = lmmc_decimal_subtract_q(result.get(), a, b, &context, &status); break;
        case Op::Multiply: ok = lmmc_decimal_multiply_q(result.get(), a, b, &context, &status); break;
        case Op::Divide: ok = lmmc_decimal_divint_q(result.get(), a, b, &context, &status); break;
        default: throw Failure{ErrorCode::InternalInvariant, "invalid numeric operation"};
        }
        decimal_result(ok, status, execution);
        if (status & LMMC_DECIMAL_INEXACT)
            throw Failure{ErrorCode::InternalInvariant, "inexact rational intermediate"};
        coefficient_budget(result.get(), execution);
        return result;
    }

    static Decimal abs(const lmmc_decimal_t *value, Execution &execution) {
        auto result = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_copy_abs_q(result.get(), value, &status);
        decimal_result(ok, status, execution);
        return result;
    }

    static Decimal negative(const lmmc_decimal_t *value, Execution &execution) {
        auto result = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_copy_negate_q(result.get(), value, &status);
        decimal_result(ok, status, execution);
        return result;
    }
    static void negate_in_place(Decimal &value, Execution &execution) {
        require(execution.step(lmmc_decimal_digits(value.get())));
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_copy_negate_q(value.get(), value.get(), &status);
        decimal_result(ok, status, execution);
    }


    static Decimal gcd(const lmmc_decimal_t *a, const lmmc_decimal_t *b, Execution &execution) {
        LMCAS_PROFILE_SCOPE(NumberGcd);
        auto x = abs(a, execution), y = abs(b, execution);
        while (!lmmc_decimal_is_zero(y.get())) {
            auto context = exact_context(std::max(lmmc_decimal_digits(x.get()), lmmc_decimal_digits(y.get())), execution);
            const auto dx = lmmc_decimal_digits(x.get()), dy = lmmc_decimal_digits(y.get());
            require(execution.step(division_work(dx, dy)));
            auto remainder = make(execution);
            std::uint32_t status = 0;
            const int ok = lmmc_decimal_remainder_q(remainder.get(), x.get(), y.get(), &context, &status);
            decimal_result(ok, status, execution);
            x = std::move(y);
            y = std::move(remainder);
        }
        return x;
    }

    static Fraction fraction(const lmmc_decimal_t *value, Execution &execution) {
        LMCAS_PROFILE_COUNT(DecimalFraction);
        if (lmmc_decimal_kind(value) != LMMC_DECIMAL_FINITE)
            throw Failure{ErrorCode::Domain, "fraction must be finite"};
        if (lmmc_decimal_is_zero(value)) {
            auto zero = small(0, execution);
            if (lmmc_decimal_sign(value)) zero = negative(zero.get(), execution);
            return {std::move(zero), small(1, execution)};
        }
        const auto exponent = lmmc_decimal_exponent(value);
        const auto digits = lmmc_decimal_digits(value);
        if (exponent >= 0) {
            const auto size = sum_size(digits, static_cast<std::size_t>(exponent));
            return {rescale(value, 0, size, execution), small(1, execution)};
        }
        const auto places = static_cast<std::uint64_t>(-(exponent + 1)) + 1;
        if (places > std::numeric_limits<std::size_t>::max() - 1) resource();
        digits_budget(static_cast<std::size_t>(places) + 1, execution);
        // Parsing the coefficient separately avoids any context rounding.
        auto str = text(value, execution);
        const auto e = str.find_first_of("Ee");
        if (e != std::string::npos) str.resize(e);
        str.erase(std::remove(str.begin(), str.end(), '.'), str.end());
        auto n = parse(str, execution);
        auto power_text = std::string("1E+") + std::to_string(places);
        auto power = parse(power_text, execution);
        auto d = rescale(power.get(), 0, static_cast<std::size_t>(places) + 1, execution);
        return {std::move(n), std::move(d)};
    }

    static Fraction fraction(const Number &value, Execution &execution) {
        if (!value.is_finite()) throw Failure{ErrorCode::Domain, "fraction must be finite"};
        if (value.is_approximate()) return fraction(value.payload_.get(), execution);
        return {value.numerator_ ? copy(value.numerator_.get(), execution) : small(value.small_, execution),
                value.denominator_ ? copy(value.denominator_.get(), execution) : small(1, execution)};
    }

    static Number canonical(Fraction value, Execution &execution, bool reduced = false) {
        LMCAS_PROFILE_SCOPE(NumberCanonical);
        if (lmmc_decimal_is_zero(value.d.get()))
            throw Failure{ErrorCode::Domain, "division by zero"};
        if (lmmc_decimal_is_zero(value.n.get())) return take(Number::integer(0, execution));
        if (lmmc_decimal_sign(value.d.get())) {
            value.n = negative(value.n.get(), execution);
            value.d = negative(value.d.get(), execution);
        }
        std::uint32_t status = 0;
        std::int64_t denominator = 0;
        bool denominator_one = lmmc_decimal_get_i64_q(&denominator, value.d.get(), &status) && denominator == 1;
        if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(0, status, execution);
        if (!denominator_one && !reduced) {
            auto divisor = gcd(value.n.get(), value.d.get(), execution);
            value.n = binary(value.n.get(), divisor.get(), Op::Divide, execution);
            value.d = binary(value.d.get(), divisor.get(), Op::Divide, execution);
            status = 0;
            denominator_one = lmmc_decimal_get_i64_q(&denominator, value.d.get(), &status) && denominator == 1;
            if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(0, status, execution);
        }
        coefficient_budget(value.n.get(), execution);
        coefficient_budget(value.d.get(), execution);
        Number result;
        status = 0;
        std::int64_t numerator = 0;
        if (denominator_one && lmmc_decimal_get_i64_q(&numerator, value.n.get(), &status))
            return take(Number::integer(numerator, execution));
        if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(0, status, execution);
        result.numerator_ = std::move(value.n);
        if (!denominator_one) result.denominator_ = std::move(value.d);
        result.integral_ = denominator_one;
        result.hash_ = mix(lmmc_decimal_hash_representation(result.numerator_.get()),
            result.denominator_ ? lmmc_decimal_hash_representation(result.denominator_.get()) : 0);
        return result;
    }

    static Number stored(Decimal value, std::int64_t precision, Execution &execution) {
        if (lmmc_decimal_kind(value.get()) != LMMC_DECIMAL_FINITE)
            throw Failure{ErrorCode::Domain, "stored decimal must be finite"};
        working_context(precision, execution);
        coefficient_budget(value.get(), execution);
        Number result;
        std::uint32_t status = 0;
        int integral = 0;
        const int ok = lmmc_decimal_is_integer_q(&integral, value.get(), &status);
        decimal_result(ok, status, execution);
        result.integral_ = integral != 0;
        result.precision_ = precision;
        result.hash_ = mix(lmmc_decimal_hash_representation(value.get()), static_cast<std::uint64_t>(precision));
        result.payload_ = std::move(value);
        return result;
    }

    static Number rounded(Fraction value, std::int64_t precision, Execution &execution,
                          std::uint32_t *probe = nullptr) {
        auto context = working_context(precision, execution);
        require(execution.step(sum_size(static_cast<std::size_t>(precision),
            sum_size(lmmc_decimal_digits(value.n.get()), lmmc_decimal_digits(value.d.get())))));
        auto result = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_divide_q(result.get(), value.n.get(), value.d.get(), &context, &status);
        if (probe) {
            *probe = status;
            constexpr auto range = LMMC_DECIMAL_OVERFLOW | LMMC_DECIMAL_UNDERFLOW;
            const auto errors = status & (LMMC_DECIMAL_ERRORS & ~range);
            if (errors || (!ok && !(status & range))) decimal_result(ok, status, execution);
            if (lmmc_decimal_kind(result.get()) != LMMC_DECIMAL_FINITE)
                return infinite(lmmc_decimal_sign(result.get()) != 0, precision, execution);
        } else decimal_result(ok, status, execution);
        return stored(std::move(result), precision, execution);
    }

    static Fraction rational_binary(Fraction a, Fraction b, Op op, Execution &execution) {
        if (op == Op::Divide) {
            if (lmmc_decimal_is_zero(b.n.get())) throw Failure{ErrorCode::Domain, "division by zero"};
            std::swap(b.n, b.d);
        }
        if (op == Op::Multiply || op == Op::Divide) {
            // Cross-cancel before multiplication; cancelled factors never consume
            // the output coefficient budget.
            auto g = gcd(a.n.get(), b.d.get(), execution);
            a.n = binary(a.n.get(), g.get(), Op::Divide, execution);
            b.d = binary(b.d.get(), g.get(), Op::Divide, execution);
            g = gcd(b.n.get(), a.d.get(), execution);
            b.n = binary(b.n.get(), g.get(), Op::Divide, execution);
            a.d = binary(a.d.get(), g.get(), Op::Divide, execution);
            return {binary(a.n.get(), b.n.get(), Op::Multiply, execution),
                    binary(a.d.get(), b.d.get(), Op::Multiply, execution)};
        }
        auto g = gcd(a.d.get(), b.d.get(), execution);
        auto ad = binary(a.d.get(), g.get(), Op::Divide, execution);
        auto bd = binary(b.d.get(), g.get(), Op::Divide, execution);
        auto left = binary(a.n.get(), bd.get(), Op::Multiply, execution);
        auto right = binary(b.n.get(), ad.get(), Op::Multiply, execution);
        return {binary(left.get(), right.get(), op, execution),
                binary(ad.get(), b.d.get(), Op::Multiply, execution)};
    }

    static Number arithmetic(const Number &a, const Number &b, Op op, Execution &execution,
                             std::int64_t participating_precision = 0) {
        require(execution.step());
        const auto precision = std::max({participating_precision, a.precision_, b.precision_});
        if (!a.is_finite() || !b.is_finite()) {
            const auto special = extended_arithmetic(static_cast<NumericBinary>(op),
                {!a.is_finite(), a.is_negative(), a.is_zero(), true},
                {!b.is_finite(), b.is_negative(), b.is_zero(), true});
            return extended(special, precision, execution);
        }
        if (!precision && !a.numerator_ && !b.numerator_) {
            const auto x = a.small_, y = b.small_;
            constexpr auto min = std::numeric_limits<std::int64_t>::min();
            constexpr auto max = std::numeric_limits<std::int64_t>::max();
            if (op == Op::Add && !((y > 0 && x > max - y) || (y < 0 && x < min - y)))
                return take(Number::integer(x + y, execution));
            if (op == Op::Subtract && !((y < 0 && x > max + y) || (y > 0 && x < min + y)))
                return take(Number::integer(x - y, execution));
            if (op == Op::Multiply) {
                const auto ax = x < 0 ? std::uint64_t(-(x + 1)) + 1 : std::uint64_t(x);
                const auto ay = y < 0 ? std::uint64_t(-(y + 1)) + 1 : std::uint64_t(y);
                const bool negative = (x < 0) != (y < 0);
                const auto limit = std::uint64_t(max) + (negative ? 1 : 0);
                if (!ay || ax <= limit / ay) {
                    const auto product = ax * ay;
                    const auto value = negative && product ? -static_cast<std::int64_t>(product - 1) - 1 :
                        static_cast<std::int64_t>(product);
                    return take(Number::integer(value, execution));
                }
            }
            if (op == Op::Divide) {
                if (!y) throw Failure{ErrorCode::Domain, "division by zero"};
                if (!(x == min && y == -1) && x % y == 0)
                    return take(Number::integer(x / y, execution));
                // A non-integral quotient cannot have gcd 2^63. The one
                // overflow case, INT64_MIN / -1, has gcd 1.
                const auto divisor = static_cast<std::int64_t>(word_gcd(magnitude(x), magnitude(y), execution));
                return canonical({small(x / divisor, execution), small(y / divisor, execution)}, execution, true);
            }
        }
        if (!precision && !a.denominator_ && !b.denominator_ && op != Op::Divide) {
            Decimal at, bt;
            const auto *av = a.numerator_.get();
            const auto *bv = b.numerator_.get();
            if (!av) { at = small(a.small_, execution); av = at.get(); }
            if (!bv) { bt = small(b.small_, execution); bv = bt.get(); }
            return integer_result(binary(av, bv, op, execution), execution);
        }
        // Finite decimal operands go directly to Decimal's single rounding
        // boundary, preserving signed zeros and avoiding exponent expansion.
        if (precision && (a.payload_ || !a.denominator_) && (b.payload_ || !b.denominator_)) {
            Decimal at, bt;
            const auto *av = a.payload_ ? a.payload_.get() : a.numerator_.get();
            const auto *bv = b.payload_ ? b.payload_.get() : b.numerator_.get();
            if (!av) { at = small(a.small_, execution); av = at.get(); }
            if (!bv) { bt = small(b.small_, execution); bv = bt.get(); }
            auto context = working_context(precision, execution);
            const auto da = lmmc_decimal_digits(av), db = lmmc_decimal_digits(bv);
            if (db > std::numeric_limits<std::size_t>::max() / da) resource();
            require(execution.step(sum_size(da * db, static_cast<std::size_t>(precision))));
            auto result = make(execution);
            std::uint32_t status = 0;
            int ok;
            switch (op) {
            case Op::Add: ok = lmmc_decimal_add_q(result.get(), av, bv, &context, &status); break;
            case Op::Subtract: ok = lmmc_decimal_subtract_q(result.get(), av, bv, &context, &status); break;
            case Op::Multiply: ok = lmmc_decimal_multiply_q(result.get(), av, bv, &context, &status); break;
            case Op::Divide: ok = lmmc_decimal_divide_q(result.get(), av, bv, &context, &status); break;
            default: throw Failure{ErrorCode::InternalInvariant, "invalid numeric operation"};
            }
            decimal_result(ok, status, execution);
            return stored(std::move(result), precision, execution);
        }
        auto value = rational_binary(fraction(a, execution), fraction(b, execution), op, execution);
        if (precision && lmmc_decimal_is_zero(value.n.get()) &&
            (op == Op::Add || op == Op::Subtract) && execution.policy().rounding == Rounding::Floor)
            value.n = negative(value.n.get(), execution);
        return precision ? rounded(std::move(value), precision, execution) :
            canonical(std::move(value), execution, op == Op::Multiply || op == Op::Divide);
    }

    static lmmc_numeric_real_view_t view(const Number &number, Decimal &temporary, Execution &execution) {
        if (!number.is_finite()) throw Failure{ErrorCode::Domain, "numeric input must be finite"};
        const auto *input = number.is_approximate() ? number.payload_.get() : number.numerator_.get();
        if (!input) { temporary = small(number.small_, execution); input = temporary.get(); }
        return {input, number.denominator_.get()};
    }

    static Number received(lmmc_numeric_result_t result, NumericCall &call,
                           std::int64_t precision, Execution &execution, bool negate_result = false) {
        Decimal value(result.value);
        call.check(result.code, result.status);
        if (!value || lmmc_decimal_kind(value.get()) != LMMC_DECIMAL_FINITE)
            throw Failure{ErrorCode::InternalInvariant, "numeric task returned no finite value"};
        if (negate_result) negate_in_place(value, execution);
        return stored(std::move(value), precision, execution);
    }

    static std::array<Number, 2> received(lmmc_numeric_complex_result_t result, NumericCall &call,
                                         std::int64_t precision, Execution &execution, bool negate_result = false) {
        Decimal real(result.real), imag(result.imaginary);
        call.check(result.code, result.status);
        if (!real || !imag || lmmc_decimal_kind(real.get()) != LMMC_DECIMAL_FINITE ||
            lmmc_decimal_kind(imag.get()) != LMMC_DECIMAL_FINITE)
            throw Failure{ErrorCode::InternalInvariant, "numeric task returned no finite components"};
        if (negate_result) {
            negate_in_place(real, execution);
            negate_in_place(imag, execution);
        }
        return {stored(std::move(real), precision, execution), stored(std::move(imag), precision, execution)};
    }

    static std::array<Number, 2> complex(const Number &ar, const Number &ai,
                                       const Number &br, const Number &bi, NumericBinary operation,
                                       Execution &execution, std::int64_t participating_precision) {
        require(execution.step());
        const auto precision = std::max({participating_precision, ar.precision_, ai.precision_, br.precision_, bi.precision_});
        if (!ar.is_finite() || !ai.is_finite() || !br.is_finite() || !bi.is_finite())
            throw Failure{ErrorCode::Domain, "complex components must be finite"};
        const auto op = static_cast<Op>(operation);
        if (op == Op::Divide && br.is_zero() && bi.is_zero())
            throw Failure{ErrorCode::Domain, "division by zero"};
        if (!precision) {
            if (op == Op::Add || op == Op::Subtract)
                return {arithmetic(ar, br, op, execution), arithmetic(ai, bi, op, execution)};
            auto ac = rational_binary(fraction(ar, execution), fraction(br, execution), Op::Multiply, execution);
            auto bd = rational_binary(fraction(ai, execution), fraction(bi, execution), Op::Multiply, execution);
            auto ad = rational_binary(fraction(ar, execution), fraction(bi, execution), Op::Multiply, execution);
            auto bc = rational_binary(fraction(ai, execution), fraction(br, execution), Op::Multiply, execution);
            auto real = rational_binary(std::move(ac), std::move(bd), op == Op::Divide ? Op::Add : Op::Subtract, execution);
            auto imag = rational_binary(std::move(bc), std::move(ad), op == Op::Divide ? Op::Subtract : Op::Add, execution);
            if (op == Op::Divide) {
                auto cc = rational_binary(fraction(br, execution), fraction(br, execution), Op::Multiply, execution);
                auto dd = rational_binary(fraction(bi, execution), fraction(bi, execution), Op::Multiply, execution);
                auto divisor = canonical(rational_binary(std::move(cc), std::move(dd), Op::Add, execution), execution);
                real = rational_binary(std::move(real), fraction(divisor, execution), Op::Divide, execution);
                imag = rational_binary(std::move(imag), fraction(divisor, execution), Op::Divide, execution);
            }
            return {canonical(std::move(real), execution), canonical(std::move(imag), execution)};
        }
        NumericCall call(precision, execution);
        const std::array<const Number *, 4> numbers{&ar, &ai, &br, &bi};
        std::array<Decimal, 4> temporary;
        std::array<lmmc_numeric_real_view_t, 4> inputs;
        for (std::size_t i = 0; i != 4; ++i) inputs[i] = view(*numbers[i], temporary[i], execution);
        lmmc_numeric_binary_t numeric_op;
        switch (operation) {
        case NumericBinary::Add: numeric_op = LMMC_NUMERIC_ADD; break;
        case NumericBinary::Subtract: numeric_op = LMMC_NUMERIC_SUBTRACT; break;
        case NumericBinary::Multiply: numeric_op = LMMC_NUMERIC_MULTIPLY; break;
        case NumericBinary::Divide: numeric_op = LMMC_NUMERIC_DIVIDE; break;
        default: throw Failure{ErrorCode::InvalidArgument, "unknown complex operation"};
        }
        return received(lmmc_numeric_complex_arithmetic_q(numeric_op,
            inputs[0], inputs[1], inputs[2], inputs[3], &call.context), call, precision, execution);
    }

    static int order(const lmmc_decimal_t *a, const lmmc_decimal_t *b, Execution &execution) {
        require(execution.step(std::max(lmmc_decimal_digits(a), lmmc_decimal_digits(b))));
        std::uint32_t status = 0;
        int result = 0;
        const int ok = lmmc_decimal_order_q(&result, a, b, &status);
        decimal_result(ok, status, execution);
        if (result == 2) throw Failure{ErrorCode::Domain, "unordered number comparison"};
        return result;
    }

    static void integer_domain(const Number &value, Execution &execution) {
        require(execution.step());
        if (!value.is_finite() || !value.is_integer())
            throw Failure{ErrorCode::Domain, "number must be a finite integer"};
    }

    static std::uint64_t magnitude(std::int64_t value) noexcept {
        return value < 0 ? std::uint64_t(-(value + 1)) + 1 : std::uint64_t(value);
    }

    static std::uint64_t word_gcd(std::uint64_t x, std::uint64_t y, Execution &execution) {
        while (y) {
            require(execution.step());
            const auto remainder = x % y;
            x = y;
            y = remainder;
        }
        return x;
    }

    static const lmmc_decimal_t *integer_view(const Number &value, Decimal &temporary,
                                             Execution &execution) {
        const auto *input = value.is_approximate() ? value.payload_.get() : value.numerator_.get();
        if (!input) {
            temporary = small(value.small_, execution);
            return temporary.get();
        }
        const auto exponent = lmmc_decimal_exponent(input);
        if (exponent != 0) {
            auto digits = lmmc_decimal_digits(input);
            if (exponent > 0) {
                if (static_cast<std::uint64_t>(exponent) > std::numeric_limits<std::size_t>::max()) resource();
                digits = sum_size(digits, static_cast<std::size_t>(exponent));
            }
            temporary = rescale(input, 0, digits, execution);
            return temporary.get();
        }
        return input;
    }

    static Number integer_result(Decimal value, Execution &execution) {
        coefficient_budget(value.get(), execution);
        require(execution.step(lmmc_decimal_digits(value.get())));
        std::uint32_t status = 0;
        std::int64_t word = 0;
        if (lmmc_decimal_get_i64_q(&word, value.get(), &status))
            return take(Number::integer(word, execution));
        if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(0, status, execution);
        Number result;
        result.numerator_ = std::move(value);
        result.hash_ = mix(lmmc_decimal_hash_representation(result.numerator_.get()), 0);
        return result;
    }

    static std::optional<std::uint64_t> word(const Number &value, Execution &execution) {
        if (value.is_negative() && !value.is_zero()) return {};
        const auto *input = value.is_approximate() ? value.payload_.get() : value.numerator_.get();
        if (!input) return static_cast<std::uint64_t>(value.small_);
        require(execution.step(lmmc_decimal_digits(input)));
        std::uint64_t result = 0;
        std::uint32_t status = 0;
        if (lmmc_decimal_get_u64_q(&result, input, &status)) return result;
        if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(0, status, execution);
        return {};
    }

    static bool unit(const Number &value, Execution &execution) {
        if (!value.is_approximate())
            return !value.numerator_ && (value.small_ == 1 || value.small_ == -1);
        require(execution.step(lmmc_decimal_digits(value.payload_.get())));
        std::int64_t word = 0;
        std::uint32_t status = 0;
        if (lmmc_decimal_get_i64_q(&word, value.payload_.get(), &status)) return word == 1 || word == -1;
        if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(0, status, execution);
        return false;
    }

    struct BinaryDigits {
        std::uint16_t *data = nullptr;
        std::size_t size = 0;
        BinaryDigits(const lmmc_decimal_t *value, Execution &execution) {
            const auto digits = lmmc_decimal_digits(value);
            if (digits && digits > std::numeric_limits<std::size_t>::max() / digits) resource();
            require(execution.step(digits * digits));
            std::size_t capacity = 0;
            std::uint32_t status = 0;
            size = lmmc_decimal_export_u16_q(&data, &capacity, 65536, value, nullptr, &status);
            if (size == std::numeric_limits<std::size_t>::max()) {
                lmmc_decimal_buffer_free(data, nullptr);
                data = nullptr;
                decimal_result(0, status, execution);
            }
        }
        ~BinaryDigits() { lmmc_decimal_buffer_free(data, nullptr); }
        BinaryDigits(const BinaryDigits &) = delete;
        BinaryDigits &operator=(const BinaryDigits &) = delete;
    };

    static std::size_t word_bits(std::uint64_t value) noexcept {
        std::size_t bits = 0;
        while (value) { ++bits; value >>= 1; }
        return bits;
    }

    static Decimal remainder(const lmmc_decimal_t *a, const lmmc_decimal_t *modulus,
                             Execution &execution) {
        const auto da = lmmc_decimal_digits(a), dm = lmmc_decimal_digits(modulus);
        if (dm && da > std::numeric_limits<std::size_t>::max() / dm) resource();
        require(execution.step(da * dm));
        // The dividend can be a modular product with twice the output width.
        // Its workspace is bounded by the factors, not by the residue budget.
        const auto digits = std::max(da, dm);
        if (digits > static_cast<std::uint64_t>(LMMC_DECIMAL_MAX_PRECISION)) resource();
        lmmc_decimal_context_t context;
        lmmc_decimal_context_init(&context, static_cast<std::int64_t>(digits));
        auto result = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_remainder_q(result.get(), a, modulus, &context, &status);
        decimal_result(ok, status, execution);
        if (lmmc_decimal_sign(result.get()) && !lmmc_decimal_is_zero(result.get()))
            result = binary(result.get(), modulus, Op::Add, execution);
        coefficient_budget(result.get(), execution);
        return result;
    }

    static Decimal modular_product(const lmmc_decimal_t *a, const lmmc_decimal_t *b,
                                   const lmmc_decimal_t *modulus, Execution &execution) {
        const auto da = lmmc_decimal_digits(a), db = lmmc_decimal_digits(b);
        const auto digits = sum_size(da, db);
        if (digits > static_cast<std::uint64_t>(LMMC_DECIMAL_MAX_PRECISION) ||
            (db && da > std::numeric_limits<std::size_t>::max() / db)) resource();
        require(execution.step(da * db));
        lmmc_decimal_context_t context;
        lmmc_decimal_context_init(&context, static_cast<std::int64_t>(digits));
        auto product = make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_multiply_q(product.get(), a, b, &context, &status);
        decimal_result(ok, status, execution);
        return remainder(product.get(), modulus, execution);
    }

    static std::uint64_t modular_product(std::uint64_t a, std::uint64_t b,
                                         std::uint64_t modulus, Execution &execution) {
        std::uint64_t result = 0;
        while (b) {
            require(execution.step());
            if (b & 1) result = result >= modulus - a ? result - (modulus - a) : result + a;
            b >>= 1;
            if (b) a = a >= modulus - a ? a - (modulus - a) : a + a;
        }
        return result;
    }

    static std::uint64_t modular_power(std::uint64_t base, std::uint64_t exponent,
                                       std::uint64_t modulus, Execution &execution) {
        std::uint64_t result = 1 % modulus;
        base %= modulus;
        while (exponent) {
            require(execution.step());
            if (exponent & 1) result = modular_product(result, base, modulus, execution);
            exponent >>= 1;
            if (exponent) base = modular_product(base, base, modulus, execution);
        }
        return result;
    }

    static void frame(std::string &out, std::string_view field) {
        out += std::to_string(field.size());
        out += ':';
        out += field;
    }

    static std::string_view unframe(std::string_view &input) {
        const auto colon = input.find(':');
        if (colon == std::string_view::npos || colon == 0 || (colon > 1 && input[0] == '0'))
            throw Failure{ErrorCode::CorruptEncoding, "invalid number field length"};
        std::size_t count = 0;
        const auto converted = std::from_chars(input.data(), input.data() + colon, count);
        if (converted.ec != std::errc{} || converted.ptr != input.data() + colon || count > input.size() - colon - 1)
            throw Failure{ErrorCode::CorruptEncoding, "truncated number field"};
        const auto field = input.substr(colon + 1, count);
        input.remove_prefix(colon + 1 + count);
        return field;
    }
};

Outcome<NumberNumericAccess::Decimal> NumberNumericAccess::materialize(
    const Number &value, std::int64_t precision, Execution &execution) {
    return guarded<Decimal>([&] {
        NumberOps::working_context(precision, execution);
        if (!value.is_finite()) throw Failure{ErrorCode::Domain, "numeric algorithm input must be finite"};
        if (value.payload_) return NumberOps::copy(value.payload_.get(), execution);
        if (!value.denominator_)
            return value.numerator_ ? NumberOps::copy(value.numerator_.get(), execution) :
                NumberOps::small(value.small_, execution);
        auto rounded = take(value.approximate(precision, execution));
        return std::move(rounded.payload_);
    });
}

NumberNumericAccess::Real NumberNumericAccess::lower(
    const Number &number, std::int64_t precision, Execution &execution) {
    if (number.is_approximate() || number.is_integer())
        return {take(materialize(number, precision, execution)), {}};
    require(execution.step());
    if (!number.is_finite())
        throw Failure{ErrorCode::Domain, "exact stored value must be finite"};
    NumberOps::coefficient_budget(number.numerator_.get(), execution);
    NumberOps::coefficient_budget(number.denominator_.get(), execution);
    NumberOps::working_context(precision, execution);
    return {NumberOps::copy(number.numerator_.get(), execution),
            NumberOps::copy(number.denominator_.get(), execution)};
}

Outcome<Number> NumberNumericAccess::import(
    const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return guarded<Number>([&] {
        if (!value) throw Failure{ErrorCode::InternalInvariant, "numeric algorithm returned no value"};
        NumberOps::coefficient_budget(value, execution);
        return NumberOps::stored(NumberOps::copy(value, execution), precision, execution);
    });
}

Outcome<void> NumberNumericAccess::assign(
    lmmc_decimal_t *output, const Number &value, std::int64_t precision, Execution &execution) {
    return guarded<void>([&]() -> Outcome<void> {
        if (!value.is_finite()) return Failure{ErrorCode::Domain, "numeric callback must be finite"};
        Decimal temporary;
        const auto *input = value.payload_ ? value.payload_.get() : value.numerator_.get();
        if (value.denominator_ && !value.payload_) {
            temporary = take(materialize(value, precision, execution));
            input = temporary.get();
        }
        require(execution.step(input ? lmmc_decimal_digits(input) : 1));
        std::uint32_t status = 0;
        const int ok = input ? lmmc_decimal_copy_q(output, input, &status) :
            lmmc_decimal_set_i64_exact_q(output, value.small_, &status);
        decimal_result(ok, status, execution);
        return {};
    });
}

Outcome<Number> Number::integer(std::int64_t value, Execution &execution) {
    return guarded<Number>([&] {
        require(execution.step());
        const auto magnitude = value < 0 ? std::uint64_t(-(value + 1)) + 1 : std::uint64_t(value);
        auto remaining = magnitude;
        std::size_t bits = 0;
        while (remaining) { ++bits; remaining >>= 1; }
        require(execution.integer_bits(std::max<std::size_t>(bits, 1)));
        Number result;
        result.small_ = value;
        result.hash_ = mix(mix(UINT64_C(14695981039346656037), magnitude), value < 0 ? 1 : 0);
        return result;
    });
}

Outcome<Number> Number::infinity(InfinitySign sign, Execution &execution) {
    return guarded<Number>([&] {
        require(execution.check());
        if (sign != InfinitySign::Negative && sign != InfinitySign::Positive)
            throw Failure{ErrorCode::InvalidArgument, "infinity sign must be -1 or 1"};
        return NumberOps::infinite(sign == InfinitySign::Negative, 0, execution);
    });
}

Outcome<Number> Number::extended_arithmetic(const Number &a, const Number &b, NumericBinary operation,
                                            Execution &execution, std::int64_t participating_precision) {
    return guarded<Number>([&] {
        require(execution.step());
        const auto result = lmcas::detail::extended_arithmetic(operation,
            {!a.is_finite(), a.is_negative(), a.is_zero(), true},
            {!b.is_finite(), b.is_negative(), b.is_zero(), true});
        return NumberOps::extended(result,
            std::max({participating_precision, a.precision_, b.precision_}), execution);
    });
}

Outcome<ExtendedResult> extended_power_class(const Number &base, const Number &exponent, Execution &execution) {
    return guarded<ExtendedResult>([&] {
        require(execution.step());
        if (base.is_finite() && exponent.is_finite()) return ExtendedResult::Finite;
        if (!base.is_finite()) {
            if (base.is_negative() && (!exponent.is_finite() || !exponent.is_integer()))
                return ExtendedResult::Undefined;
            if (exponent.is_zero()) return ExtendedResult::One;
            const bool negative = base.is_negative() && NumberOps::odd(exponent, execution);
            if (exponent.is_negative())
                return negative ? ExtendedResult::NegativeZero : ExtendedResult::PositiveZero;
            return negative ? ExtendedResult::NegativeInfinity : ExtendedResult::PositiveInfinity;
        }
        if (base.is_zero())
            return exponent.is_negative() ? ExtendedResult::Undefined : ExtendedResult::PositiveZero;
        if (base.is_negative()) return ExtendedResult::Undefined;
        const auto one = take(Number::integer(1, execution));
        const auto order = take(base.compare(one, execution));
        if (!order) return ExtendedResult::One;
        return (order > 0) != exponent.is_negative() ?
            ExtendedResult::PositiveInfinity : ExtendedResult::PositiveZero;
    });
}

Outcome<Number> Number::extended_power(const Number &base, const Number &exponent, Execution &execution,
                                       std::int64_t participating_precision) {
    return guarded<Number>([&] {
        return NumberOps::extended(take(extended_power_class(base, exponent, execution)),
                                  std::max({participating_precision, base.precision_, exponent.precision_}), execution);
    });
}

Outcome<Number> Number::exact(std::string_view lexical, Execution &execution) {
    return guarded<Number>([&] {
        require(execution.input_bytes(lexical.size()));
        auto payload = NumberOps::parse(lexical, execution);
        auto result = NumberOps::canonical(NumberOps::fraction(payload.get(), execution), execution);
        result.payload_ = std::move(payload);
        return result;
    });
}

Outcome<Number> Number::stored_approximate(std::string_view payload, std::int64_t precision, Execution &execution) {
    return guarded<Number>([&] {
        require(execution.input_bytes(payload.size()));
        NumberOps::working_context(precision, execution);
        return NumberOps::stored(NumberOps::parse(payload, execution), precision, execution);
    });
}

Outcome<Number> Number::from_binary64(double value, Execution &execution) {
    return from_binary64(value, 15, execution);
}

Outcome<Number> Number::from_binary64(double value, std::int64_t precision, Execution &execution) {
    return guarded<Number>([&] {
        auto result = NumberOps::make(execution);
        require(execution.step(1074));
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_import_binary64_q(result.get(), value, &status);
        decimal_result(ok, status, execution);
        return NumberOps::stored(std::move(result), precision, execution);
    });
}

Outcome<Number> Number::add(const Number &a, const Number &b, Execution &execution, std::int64_t participating_precision) {
    LMCAS_PROFILE_SCOPE(NumberAdd);
    return guarded<Number>([&] { return NumberOps::arithmetic(a, b, NumberOps::Op::Add, execution, participating_precision); });
}
Outcome<Number> Number::subtract(const Number &a, const Number &b, Execution &execution) {
    LMCAS_PROFILE_SCOPE(NumberSubtract);
    return guarded<Number>([&] { return NumberOps::arithmetic(a, b, NumberOps::Op::Subtract, execution); });
}
Outcome<Number> Number::multiply(const Number &a, const Number &b, Execution &execution, std::int64_t participating_precision) {
    LMCAS_PROFILE_SCOPE(NumberMultiply);
    return guarded<Number>([&] { return NumberOps::arithmetic(a, b, NumberOps::Op::Multiply, execution, participating_precision); });
}
Outcome<Number> Number::divide(const Number &a, const Number &b, Execution &execution) {
    LMCAS_PROFILE_SCOPE(NumberDivide);
    return guarded<Number>([&] { return NumberOps::arithmetic(a, b, NumberOps::Op::Divide, execution); });
}

Outcome<Number> Number::approximate(std::int64_t precision, Execution &execution, bool negate_result) const {
    return guarded<Number>([&] {
        auto context = NumberOps::working_context(precision, execution);
        if (!is_finite()) return NumberOps::infinite(is_negative() != negate_result, precision, execution);
        if (!payload_) {
            auto value = NumberOps::fraction(*this, execution);
            if (negate_result) value.n = NumberOps::negative(value.n.get(), execution);
            return NumberOps::rounded(std::move(value), precision, execution);
        }
        auto result = NumberOps::make(execution);
        require(execution.step(lmmc_decimal_digits(payload_.get())));
        std::uint32_t status = 0;
        if (negate_result) {
            const int negative = lmmc_decimal_copy_negate_q(result.get(), payload_.get(), &status);
            decimal_result(negative, status, execution);
            status = 0;
        }
        const int ok = lmmc_decimal_finalize_q(result.get(),
            negate_result ? result.get() : payload_.get(), &context, &status);
        decimal_result(ok, status, execution);
        return NumberOps::stored(std::move(result), precision, execution);
    });
}

Outcome<Number> Number::rounding_probe(std::int64_t precision, std::uint32_t &flags,
                                       Execution &execution) const {
    return guarded<Number>([&] {
        return NumberOps::rounded(NumberOps::fraction(*this, execution), precision, execution, &flags);
    });
}

Outcome<Number> Number::finish_probe(Number value, std::uint32_t flags, Execution &execution) {
    return guarded<Number>([&] {
        decimal_result(1, flags | LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED, execution);
        return std::move(value);
    });
}

Outcome<bool> Number::requires_complex(Function function, Execution &execution) const {
    return guarded<bool>([&] {
        if (!is_finite()) return false;
        if (function == Function::Asin || function == Function::Acos || function == Function::Atanh) {
            const auto boundary = take(Number::integer(is_negative() ? -1 : 1, execution));
            const auto order = take(compare(boundary, execution));
            return is_negative() ? order < 0 : order > 0;
        }
        if (function == Function::Acosh || function == Function::Log1p) {
            const auto boundary = take(Number::integer(function == Function::Acosh ? 1 : -1, execution));
            return take(compare(boundary, execution)) < 0;
        }
        return is_negative() && !is_zero() &&
            (function == Function::Sqrt || function == Function::Ln || function == Function::Log10);
    });
}

Outcome<Number> Number::integer_image(Function function, Execution &execution) const {
    return guarded<Number>([&] {
        require(execution.step());
        if (function != Function::Sign && function != Function::Floor &&
            function != Function::Ceil && function != Function::Round)
            throw Failure{ErrorCode::InvalidArgument, "function must select an integer image"};
        if (!is_finite()) return take(evaluate_infinite(function, precision_, execution));
        if (is_approximate()) return take(evaluate(function, precision_, execution));
        if (function == Function::Sign)
            return take(integer(is_zero() ? 0 : is_negative() ? -1 : 1, execution));
        if (is_integer()) return take(exact_value(execution));
        NumberOps::coefficient_budget(numerator_.get(), execution);
        NumberOps::coefficient_budget(denominator_.get(), execution);
        const auto n = lmmc_decimal_digits(numerator_.get()), d = lmmc_decimal_digits(denominator_.get());
        require(execution.step(NumberOps::division_work(n, d)));
        auto context = NumberOps::exact_context(std::max(n, d), execution);
        auto quotient = NumberOps::make(execution), remainder = NumberOps::make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_divmod_q(quotient.get(), remainder.get(),
            numerator_.get(), denominator_.get(), &context, &status);
        decimal_result(ok, status, execution);
        bool adjust = !lmmc_decimal_is_zero(remainder.get()) &&
            ((function == Function::Floor && is_negative()) ||
             (function == Function::Ceil && !is_negative()));
        if (function == Function::Round) {
            auto twice = NumberOps::binary(remainder.get(), remainder.get(), NumberOps::Op::Add, execution);
            status = 0;
            const int absolute = lmmc_decimal_copy_abs_q(twice.get(), twice.get(), &status);
            decimal_result(absolute, status, execution);
            int order = 0;
            status = 0;
            const int compared = lmmc_decimal_order_q(&order, twice.get(), denominator_.get(), &status);
            decimal_result(compared, status, execution);
            adjust = order >= 0;
        }
        if (adjust) {
            auto unit = NumberOps::small(is_negative() ? -1 : 1, execution);
            quotient = NumberOps::binary(quotient.get(), unit.get(), NumberOps::Op::Add, execution);
        }
        return NumberOps::integer_result(std::move(quotient), execution);
    });
}

Outcome<Number> Number::evaluate_binary(Function function, const Number &left, const Number &right,
    std::int64_t precision, Execution &execution, bool negate_result) {
    return guarded<Number>([&] {
        NumericCall call(precision, execution, negate_result);
        NumberOps::Decimal left_temporary, right_temporary;
        const auto a = NumberOps::view(left, left_temporary, execution);
        const auto b = NumberOps::view(right, right_temporary, execution);
        if (function == Function::Beta)
            return NumberOps::received(lmmc_numeric_beta_q(a, b, &call.context),
                call, precision, execution, negate_result);
        if (function == Function::Atan2)
            return NumberOps::received(lmmc_numeric_arg_q(b, a, &call.context),
                call, precision, execution, negate_result);
        throw Failure{ErrorCode::InvalidArgument, "unknown binary numeric function"};
    });
}

Outcome<Number> Number::evaluate(Function function, std::int64_t precision, Execution &execution,
                                  bool negate_result) const {
    return guarded<Number>([&] {
        NumberOps::working_context(precision, execution);
        if (function == Function::Sign || function == Function::Floor ||
            function == Function::Ceil || function == Function::Round) {
            if (is_approximate() && is_finite() && function != Function::Sign) {
                auto context = NumberOps::working_context(precision, execution);
                const auto target = context;
                context.round = function == Function::Floor ? LMMC_DECIMAL_ROUND_FLOOR :
                    function == Function::Ceil ? LMMC_DECIMAL_ROUND_CEILING : LMMC_DECIMAL_ROUND_HALF_UP;
                require(execution.step(lmmc_decimal_digits(payload_.get())));
                auto result = NumberOps::make(execution);
                std::uint32_t status = 0;
                const int integral = lmmc_decimal_round_to_int_q(result.get(), payload_.get(), &context, &status);
                decimal_result(integral, status, execution);
                if (negate_result) {
                    status = 0;
                    const int negative = lmmc_decimal_copy_negate_q(result.get(), result.get(), &status);
                    decimal_result(negative, status, execution);
                }
                status = 0;
                const int finalized = lmmc_decimal_finalize_q(result.get(), result.get(), &target, &status);
                decimal_result(finalized, status, execution);
                return NumberOps::stored(std::move(result), precision, execution);
            }
            auto result = function == Function::Sign ?
                take(integer(is_zero() ? 0 : is_negative() ? -1 : 1, execution)) :
                take(integer_image(function, execution));
            return take(result.approximate(precision, execution, negate_result));
        }
        if (function == Function::RealPart || function == Function::Conjugate)
            return take(approximate(precision, execution, negate_result));
        if (function == Function::ImagPart) {
            auto zero = take(Number::integer(0, execution));
            return take(zero.approximate(precision, execution, negate_result));
        }
        if (function == Function::Arg) {
            const auto zero = take(Number::integer(0, execution));
            auto result = take(evaluate_complex(function, *this, zero, precision, execution, negate_result));
            return std::move(result[0]);
        }
        if (!is_finite() && function == Function::Si)
            return take(evaluate(Function::Atan, precision, execution, negate_result));
        if (!is_finite() && function != Function::Atan) {
            auto result = take(evaluate_infinite(function, precision, execution));
            return negate_result ? take(result.negate(execution)) : std::move(result);
        }
        NumericCall call(precision, execution, negate_result);
        const auto numeric_function = map_function(function);
        NumberOps::Decimal temporary;
        lmmc_numeric_real_view_t input;
        if (is_finite()) {
            input = NumberOps::view(*this, temporary, execution);
        } else {
            temporary = NumberOps::make(execution);
            const lmmc_decimal_triple_t triple{LMMC_DECIMAL_INFINITY, is_negative(), 0, 0, 0};
            std::uint32_t status = 0;
            const int ok = lmmc_decimal_from_triple_q(temporary.get(), &triple, &status);
            decimal_result(ok, status, execution);
            input = {temporary.get(), nullptr};
        }
        return NumberOps::received(lmmc_numeric_real_q(numeric_function, input, &call.context),
            call, precision, execution, negate_result);
    });
}

Outcome<Number> Number::evaluate_infinite(Function function, std::int64_t precision, Execution &execution) const {
    return guarded<Number>([&] {
        require(execution.step());
        if (is_finite()) throw Failure{ErrorCode::InvalidArgument, "number must be infinite"};
        const auto result = infinite_function_value(function, is_negative());
        if (result == InfiniteFunctionValue::HalfPi) return take(evaluate(Function::Atan, precision, execution));
        if (result == InfiniteFunctionValue::One || result == InfiniteFunctionValue::NegativeOne ||
            result == InfiniteFunctionValue::Two) {
            auto value = take(Number::integer(result == InfiniteFunctionValue::One ? 1 :
                result == InfiniteFunctionValue::Two ? 2 : -1, execution));
            return precision ? take(value.approximate(precision, execution)) : std::move(value);
        }
        return NumberOps::extended(result == InfiniteFunctionValue::Zero ? ExtendedResult::PositiveZero :
            result == InfiniteFunctionValue::PositiveInfinity ? ExtendedResult::PositiveInfinity :
            result == InfiniteFunctionValue::NegativeInfinity ? ExtendedResult::NegativeInfinity :
            ExtendedResult::Undefined, precision, execution);
    });
}

Outcome<std::array<Number, 2>> Number::evaluate_principal(
    Function function, std::int64_t precision, Execution &execution, bool negate_result) const {
    return guarded<std::array<Number, 2>>([&] {
        NumberOps::working_context(precision, execution);
        if (!is_finite()) {
            auto real = take(evaluate_infinite(function, precision, execution));
            return std::array<Number, 2>{negate_result ? take(real.negate(execution)) : std::move(real),
                NumberOps::extended(negate_result ? ExtendedResult::NegativeZero : ExtendedResult::PositiveZero,
                    precision, execution)};
        }
        NumericCall call(precision, execution, negate_result);
        NumberOps::Decimal temporary;
        const auto input = NumberOps::view(*this, temporary, execution);
        return NumberOps::received(lmmc_numeric_real_principal_q(map_function(function), input, &call.context),
            call, precision, execution, negate_result);
    });
}

Outcome<std::array<Number, 2>> Number::evaluate_complex(
    Function function, const Number &real, const Number &imaginary, std::int64_t precision,
    Execution &execution, bool negate_result) {
    return guarded<std::array<Number, 2>>([&] {
        NumberOps::working_context(precision, execution);
        if (function == Function::RealPart || function == Function::ImagPart) {
            const auto &component = function == Function::RealPart ? real : imaginary;
            auto result = take(component.approximate(precision, execution, negate_result));
            return std::array<Number, 2>{std::move(result),
                take(take(Number::integer(0, execution)).approximate(precision, execution))};
        }
        if (function == Function::Conjugate) {
            auto r = take(real.approximate(precision, execution, negate_result));
            auto i = take(imaginary.approximate(precision, execution, !negate_result));
            return std::array<Number, 2>{std::move(r), std::move(i)};
        }
        NumericCall call(precision, execution, negate_result);
        NumberOps::Decimal real_temporary, imaginary_temporary;
        const auto re = NumberOps::view(real, real_temporary, execution);
        const auto im = NumberOps::view(imaginary, imaginary_temporary, execution);
        if (function == Function::Arg)
            return std::array<Number, 2>{
                NumberOps::received(lmmc_numeric_arg_q(re, im, &call.context), call, precision, execution, negate_result),
                take(take(Number::integer(0, execution)).approximate(precision, execution))};
        return NumberOps::received(lmmc_numeric_complex_q(map_function(function), re, im, &call.context),
            call, precision, execution, negate_result);
    });
}

Outcome<std::array<Number, 2>> Number::real_power(
    const Number &exponent, std::int64_t precision, Execution &execution) const {
    return guarded<std::array<Number, 2>>([&] {
        NumberOps::working_context(precision, execution);
        if (!is_finite() || !exponent.is_finite())
            return std::array<Number, 2>{take(extended_power(*this, exponent, execution, precision)),
                NumberOps::extended(ExtendedResult::PositiveZero,
                    std::max({precision, precision_, exponent.precision_}), execution)};
        NumericCall call(precision, execution);
        NumberOps::Decimal base_temporary, exponent_temporary;
        const auto base = NumberOps::view(*this, base_temporary, execution);
        const auto power = NumberOps::view(exponent, exponent_temporary, execution);
        return NumberOps::received(lmmc_numeric_real_power_q(base, power, &call.context),
            call, precision, execution);
    });
}

Outcome<std::array<Number, 2>> Number::complex_arithmetic(
    const Number &ar, const Number &ai, const Number &br, const Number &bi,
    NumericBinary operation, Execution &execution, std::int64_t participating_precision) {
    return guarded<std::array<Number, 2>>([&] {
        return NumberOps::complex(ar, ai, br, bi, operation, execution, participating_precision);
    });
}

Outcome<std::array<Number, 2>> Number::complex_integer_power(
    const Number &real, const Number &imaginary, const Number &exponent,
    Execution &execution, std::int64_t participating_precision) {
    return guarded<std::array<Number, 2>>([&] {
        require(execution.step());
        const auto precision = std::max({participating_precision, real.precision_,
            imaginary.precision_, exponent.precision_});
        if (!real.is_finite() || !imaginary.is_finite() || !exponent.is_finite() || !exponent.is_integer())
            throw Failure{ErrorCode::Domain, "complex integer power requires finite components and an integer exponent"};
        if (real.is_zero() && imaginary.is_zero() && (exponent.is_zero() || exponent.is_negative())) {
            if (precision) decimal_result(0, LMMC_DECIMAL_INVALID_OPERATION, execution);
            throw Failure{ErrorCode::Domain, "undefined zero power"};
        }
        if (take(exponent.compare(take(integer(1, execution)), execution)) == 0) {
            if (precision) return std::array<Number, 2>{
                take(real.approximate(precision, execution)), take(imaginary.approximate(precision, execution))};
            return std::array<Number, 2>{take(real.exact_value(execution)), take(imaginary.exact_value(execution))};
        }
        auto power = take(exponent.exact_value(execution));
        if (power.is_negative()) power = take(power.negate(execution));
        auto factor = std::array<Number, 2>{take(real.exact_value(execution)), take(imaginary.exact_value(execution))};
        auto result = std::array<Number, 2>{take(integer(1, execution)), take(integer(0, execution))};
        if (exponent.is_negative())
            factor = NumberOps::complex(result[0], result[1], factor[0], factor[1], NumericBinary::Divide, execution, 0);
        const auto two = take(integer(2, execution));
        while (!power.is_zero()) {
            auto divided = take(integer_divmod(power, two, execution));
            if (!divided[1].is_zero())
                result = NumberOps::complex(result[0], result[1], factor[0], factor[1], NumericBinary::Multiply, execution, 0);
            power = std::move(divided[0]);
            if (!power.is_zero())
                factor = NumberOps::complex(factor[0], factor[1], factor[0], factor[1], NumericBinary::Multiply, execution, 0);
        }
        if (precision) {
            result[0] = take(result[0].approximate(precision, execution));
            result[1] = take(result[1].approximate(precision, execution));
        }
        return result;
    });
}

Outcome<std::array<Number, 2>> Number::complex_negate(
    const Number &real, const Number &imaginary, Execution &execution, std::int64_t participating_precision) {
    return guarded<std::array<Number, 2>>([&] {
        const auto precision = std::max({participating_precision, real.precision_, imaginary.precision_});
        if (!real.is_finite() || !imaginary.is_finite())
            throw Failure{ErrorCode::Domain, "complex components must be finite"};
        if (!precision) return std::array<Number, 2>{take(real.negate(execution)), take(imaginary.negate(execution))};
        NumericCall call(precision, execution);
        NumberOps::Decimal rt, it;
        const auto re = NumberOps::view(real, rt, execution), im = NumberOps::view(imaginary, it, execution);
        return NumberOps::received(lmmc_numeric_complex_negate_q(re, im, &call.context), call, precision, execution);
    });
}


Outcome<Number> Number::negate(Execution &execution) const {
    return guarded<Number>([&] {
        require(execution.step());
        if (!is_finite()) return NumberOps::infinite(!is_negative(), precision_, execution);
        if (is_approximate()) {
            auto result = NumberOps::negative(payload_.get(), execution);
            auto context = NumberOps::working_context(precision_, execution);
            require(execution.step(lmmc_decimal_digits(result.get())));
            std::uint32_t status = 0;
            const int ok = lmmc_decimal_finalize_q(result.get(), result.get(), &context, &status);
            decimal_result(ok, status, execution);
            return NumberOps::stored(std::move(result), precision_, execution);
        }
        if (!payload_ && !numerator_ && small_ != std::numeric_limits<std::int64_t>::min())
            return take(Number::integer(-small_, execution));
        auto value = NumberOps::fraction(*this, execution);
        value.n = NumberOps::negative(value.n.get(), execution);
        auto result = NumberOps::canonical(std::move(value), execution, true);
        if (payload_) result.payload_ = NumberOps::negative(payload_.get(), execution);
        return result;
    });
}

bool Number::is_zero() const noexcept {
    if (!is_finite()) return false;
    if (is_approximate()) return lmmc_decimal_is_zero(payload_.get()) != 0;
    return !numerator_ && small_ == 0;
}

bool Number::is_negative() const noexcept {
    if (!is_finite()) return infinity_ < 0;
    if (payload_) return lmmc_decimal_sign(payload_.get()) != 0;
    if (numerator_) return lmmc_decimal_sign(numerator_.get()) != 0;
    return small_ < 0;
}

bool Number::same_structure(const Number &other) const noexcept {
    if (precision_ != other.precision_ || hash_ != other.hash_) return false;
    if (!is_finite() || !other.is_finite()) return infinity_ == other.infinity_;
    if (is_approximate())
        return lmmc_decimal_same_representation(payload_.get(), other.payload_.get()) != 0;
    if (!numerator_ || !other.numerator_) return !numerator_ && !other.numerator_ && small_ == other.small_;
    if (static_cast<bool>(denominator_) != static_cast<bool>(other.denominator_)) return false;
    return lmmc_decimal_same_representation(numerator_.get(), other.numerator_.get()) &&
        (!denominator_ || lmmc_decimal_same_representation(denominator_.get(), other.denominator_.get()));
}

Outcome<int> Number::compare_structure(const Number &other, Execution &execution) const {
    return guarded<int>([&] {
        require(execution.step());
        if (precision_ != other.precision_) return precision_ < other.precision_ ? -1 : 1;
        if (infinity_ != other.infinity_) return infinity_ < other.infinity_ ? -1 : 1;
        if (!is_finite()) return 0;
        if (is_approximate()) {
            require(execution.step(sum_size(lmmc_decimal_digits(payload_.get()),
                                            lmmc_decimal_digits(other.payload_.get()))));
            int result = 0;
            std::uint32_t status = 0;
            const int ok = lmmc_decimal_compare_total_q(&result, payload_.get(), other.payload_.get(), &status);
            decimal_result(ok, status, execution);
            return result;
        }
        if (static_cast<bool>(numerator_) != static_cast<bool>(other.numerator_)) return numerator_ ? 1 : -1;
        if (!numerator_) return small_ < other.small_ ? -1 : small_ > other.small_ ? 1 : 0;
        const int numerator = NumberOps::order(numerator_.get(), other.numerator_.get(), execution);
        if (numerator) return numerator;
        if (static_cast<bool>(denominator_) != static_cast<bool>(other.denominator_)) return denominator_ ? 1 : -1;
        return denominator_ ? NumberOps::order(denominator_.get(), other.denominator_.get(), execution) : 0;
    });
}

Outcome<int> Number::compare(const Number &other, Execution &execution) const {
    LMCAS_PROFILE_SCOPE(NumberCompare);
    return guarded<int>([&] {
        require(execution.step());
        if (!is_finite() || !other.is_finite())
            return infinity_ < other.infinity_ ? -1 : infinity_ > other.infinity_ ? 1 : 0;
        if (same_structure(other)) return 0;
        if (is_zero()) return other.is_zero() ? 0 : other.is_negative() ? 1 : -1;
        if (other.is_zero()) return is_negative() ? -1 : 1;
        if (is_negative() != other.is_negative()) return is_negative() ? -1 : 1;
        if (!is_approximate() && !other.is_approximate() && !numerator_ && !other.numerator_)
            return small_ < other.small_ ? -1 : small_ > other.small_ ? 1 : 0;
        if ((payload_ || !denominator_) && (other.payload_ || !other.denominator_)) {
            NumberOps::Decimal left, right;
            const auto *a = payload_ ? payload_.get() : numerator_.get();
            const auto *b = other.payload_ ? other.payload_.get() : other.numerator_.get();
            if (!a) { left = NumberOps::small(small_, execution); a = left.get(); }
            if (!b) { right = NumberOps::small(other.small_, execution); b = right.get(); }
            return NumberOps::order(a, b, execution);
        }
        if (!is_approximate() && !other.is_approximate()) {
            NumberOps::Decimal at, bt;
            const auto a = NumberOps::view(*this, at, execution);
            const auto b = NumberOps::view(other, bt, execution);
            if (a.denominator && b.denominator &&
                lmmc_decimal_same_representation(a.denominator, b.denominator))
                return NumberOps::order(a.numerator, b.numerator, execution);
            const auto left = b.denominator ?
                NumberOps::binary(a.numerator, b.denominator, NumberOps::Op::Multiply, execution) : nullptr;
            const auto right = a.denominator ?
                NumberOps::binary(b.numerator, a.denominator, NumberOps::Op::Multiply, execution) : nullptr;
            return NumberOps::order(left ? left.get() : a.numerator, right ? right.get() : b.numerator, execution);
        }
        auto a = NumberOps::fraction(*this, execution), b = NumberOps::fraction(other, execution);
        auto left = NumberOps::binary(a.n.get(), b.d.get(), NumberOps::Op::Multiply, execution);
        auto right = NumberOps::binary(b.n.get(), a.d.get(), NumberOps::Op::Multiply, execution);
        return NumberOps::order(left.get(), right.get(), execution);
    });
}

Outcome<Number> Number::exact_integer_power(const Number &base, const Number &exponent, Execution &execution) {
    LMCAS_PROFILE_SCOPE(NumberExactPower);
    return guarded<Number>([&] {
        require(execution.step());
        if (!base.is_finite() || !exponent.is_finite()) return take(extended_power(base, exponent, execution));
        if (!exponent.is_integer()) throw Failure{ErrorCode::Domain, "power exponent must be an integer"};
        if (base.is_zero() && (exponent.is_zero() || exponent.is_negative()))
            throw Failure{ErrorCode::Domain, "undefined zero power"};
        if (!base.is_approximate() && !exponent.is_approximate() && !exponent.numerator_) {
            const auto magnitude = NumberOps::magnitude(exponent.small_);
            require(execution.integer_bits(std::max<std::size_t>(1, NumberOps::word_bits(magnitude))));
            if (!magnitude) return take(integer(1, execution));
            const auto raise = [&](Number factor) {
                auto remaining = magnitude;
                auto result = take(integer(1, execution));
                while (remaining) {
                    require(execution.step());
                    if (remaining & 1) result = take(multiply(result, factor, execution));
                    remaining >>= 1;
                    if (remaining) factor = take(multiply(factor, factor, execution));
                }
                return result;
            };
            if (base.is_integer() && !exponent.is_negative()) return raise(take(base.exact_value(execution)));
            // Powers of coprime integers remain coprime, including after inversion.
            auto parts = take(base.rational_parts(execution));
            if (exponent.is_negative()) std::swap(parts[0], parts[1]);
            const auto component = [&](Number value) {
                auto powered = raise(std::move(value));
                return powered.numerator_ ? std::move(powered.numerator_) : NumberOps::small(powered.small_, execution);
            };
            return NumberOps::canonical({component(std::move(parts[0])), component(std::move(parts[1]))}, execution, true);
        }
        NumberOps::Decimal exp;
        if (exponent.numerator_) {
            NumberOps::coefficient_budget(exponent.numerator_.get(), execution);
            exp = NumberOps::abs(exponent.numerator_.get(), execution);
        } else {
            const auto bits = static_cast<std::uint64_t>(exponent.small_);
            const auto magnitude = exponent.small_ < 0 ? UINT64_C(0) - bits : bits;
            exp = NumberOps::make(execution);
            std::uint32_t status = 0;
            const int ok = lmmc_decimal_set_u64_exact_q(exp.get(), magnitude, &status);
            decimal_result(ok, status, execution);
            NumberOps::coefficient_budget(exp.get(), execution);
        }
        auto two = NumberOps::small(2, execution);
        auto factor = NumberOps::fraction(base, execution);
        if (exponent.is_negative()) std::swap(factor.n, factor.d);
        auto result = NumberOps::Fraction{NumberOps::small(1, execution), NumberOps::small(1, execution)};
        while (!lmmc_decimal_is_zero(exp.get())) {
            require(execution.step(lmmc_decimal_digits(exp.get())));
            auto context = NumberOps::exact_context(lmmc_decimal_digits(exp.get()), execution);
            auto quotient = NumberOps::make(execution), remainder = NumberOps::make(execution);
            std::uint32_t status = 0;
            const int ok = lmmc_decimal_divmod_q(quotient.get(), remainder.get(), exp.get(), two.get(), &context, &status);
            decimal_result(ok, status, execution);
            if (!lmmc_decimal_is_zero(remainder.get())) {
                auto copy = NumberOps::Fraction{NumberOps::copy(factor.n.get(), execution), NumberOps::copy(factor.d.get(), execution)};
                result = NumberOps::rational_binary(std::move(result), std::move(copy), NumberOps::Op::Multiply, execution);
            }
            exp = std::move(quotient);
            if (!lmmc_decimal_is_zero(exp.get())) {
                auto copy = NumberOps::Fraction{NumberOps::copy(factor.n.get(), execution), NumberOps::copy(factor.d.get(), execution)};
                factor = NumberOps::rational_binary(std::move(factor), std::move(copy), NumberOps::Op::Multiply, execution);
            }
        }
        return NumberOps::canonical(std::move(result), execution);
    });
}

Outcome<std::int64_t> Number::to_i64(Execution &execution) const {
    return guarded<std::int64_t>([&] {
        require(execution.step());
        if (!integral_) throw Failure{ErrorCode::InvalidArgument, "number must be an integer"};
        const auto *value = is_approximate() ? payload_.get() : numerator_.get();
        if (!value) return small_;
        require(execution.step(lmmc_decimal_digits(value)));
        std::uint32_t status = 0;
        std::int64_t result = 0;
        const int ok = lmmc_decimal_get_i64_q(&result, value, &status);
        execution.status(status);
        if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(ok, status, execution);
        if (!ok) throw Failure{ErrorCode::NumericalRange, "integer outside signed 64-bit range", 0, status};
        return result;
    });
}

Outcome<std::uint64_t> Number::to_u64(Execution &execution) const {
    return guarded<std::uint64_t>([&] {
        require(execution.step());
        if (!integral_) throw Failure{ErrorCode::InvalidArgument, "number must be an integer"};
        const auto *value = is_approximate() ? payload_.get() : numerator_.get();
        if (!value) {
            if (small_ < 0) throw Failure{ErrorCode::NumericalRange, "integer outside unsigned 64-bit range"};
            return static_cast<std::uint64_t>(small_);
        }
        require(execution.step(lmmc_decimal_digits(value)));
        std::uint32_t status = 0;
        std::uint64_t result = 0;
        const int ok = lmmc_decimal_get_u64_q(&result, value, &status);
        execution.status(status);
        if (status & LMMC_DECIMAL_MALLOC_ERROR) decimal_result(ok, status, execution);
        if (!ok) throw Failure{ErrorCode::NumericalRange, "integer outside unsigned 64-bit range", 0, status};
        return result;
    });
}

Outcome<double> Number::to_binary64(Execution &execution) const {
    return guarded<double>([&] {
        require(execution.step());
        if (!is_finite()) return is_negative() ? -std::numeric_limits<double>::infinity() :
                                               std::numeric_limits<double>::infinity();
        if (payload_ || !denominator_) {
            NumberOps::Decimal temporary;
            const auto *value = payload_ ? payload_.get() : numerator_.get();
            if (!value) { temporary = NumberOps::small(small_, execution); value = temporary.get(); }
            require(execution.step(lmmc_decimal_digits(value)));
            std::uint32_t status = 0;
            double result;
            const int ok = lmmc_decimal_export_binary64_q(value, &result, &status);
            // Successful inexact subnormals are representable results.
            if (ok) {
                execution.status(status);
                return result;
            }
            decimal_result(ok, status, execution);
            throw Failure{ErrorCode::NumericalRange, "binary64 conversion failed"};
        }
        // Scale the exact ratio to a binary significand, then decide its one
        // rounding step from the integer remainder, including midpoint ties.
        const auto range_failure = [&](bool overflow) -> void {
            const auto status = (overflow ? LMMC_DECIMAL_OVERFLOW : LMMC_DECIMAL_UNDERFLOW) |
                                LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
            execution.status(status);
            throw Failure{ErrorCode::NumericalRange, "rational outside binary64 range", 0, status};
        };
        auto parts = take(rational_parts(execution));
        auto &numerator = parts[0];
        auto &denominator = parts[1];
        if (numerator.is_negative()) numerator = take(numerator.negate(execution));
        const auto numerator_bits = take(numerator.bit_length(execution));
        const auto denominator_bits = take(denominator.bit_length(execution));
        int exponent;
        if (numerator_bits >= denominator_bits) {
            const auto distance = numerator_bits - denominator_bits;
            if (distance > 1024) range_failure(true);
            exponent = static_cast<int>(distance);
        } else {
            const auto distance = denominator_bits - numerator_bits;
            if (distance > 1075) range_failure(false);
            exponent = -static_cast<int>(distance);
        }
        const auto shift = [&](const Number &value, int count) {
            return take(value.integer_shift(take(integer(count, execution)), true, execution));
        };
        // Subnormals share a fixed quantum, so they need no exponent refinement.
        if (exponent > -1022) {
            const int order = exponent > 0 ?
                take(numerator.compare(shift(denominator, exponent), execution)) :
                exponent < 0 ? take(shift(numerator, -exponent).compare(denominator, execution)) :
                               take(numerator.compare(denominator, execution));
            if (order < 0) --exponent;
        }
        if (exponent > 1023) range_failure(true);
        const int scale = exponent < -1022 ? 1074 : 52 - exponent;
        if (scale > 0) numerator = shift(numerator, scale);
        else if (scale < 0) denominator = shift(denominator, -scale);
        auto divided = take(integer_divmod(numerator, denominator, execution));
        auto significand = take(divided[0].to_u64(execution));
        std::uint32_t status = 0;
        if (!divided[1].is_zero()) {
            status = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
            const auto complement = take(subtract(denominator, divided[1], execution));
            const auto midpoint = take(divided[1].compare(complement, execution));
            if (midpoint > 0 || (midpoint == 0 && (significand & 1))) ++significand;
        }
        if (!significand) range_failure(false);
        std::uint64_t selected;
        if (exponent <= -1022) {
            selected = significand;
            if (significand < (UINT64_C(1) << 52)) {
                status |= LMMC_DECIMAL_SUBNORMAL;
                if (status & LMMC_DECIMAL_INEXACT) status |= LMMC_DECIMAL_UNDERFLOW;
            }
        } else {
            if (significand == (UINT64_C(1) << 53)) {
                significand >>= 1;
                ++exponent;
            }
            if (exponent > 1023) range_failure(true);
            selected = (static_cast<std::uint64_t>(exponent + 1023) << 52) |
                       (significand & UINT64_C(0x000fffffffffffff));
        }
        if (is_negative()) selected |= UINT64_C(0x8000000000000000);
        double result;
        std::memcpy(&result, &selected, sizeof(result));
        execution.status(status);
        return result;
    });
}

Outcome<std::string> Number::display(Execution &execution) const {
    return guarded<std::string>([&] {
        require(execution.step());
        if (!is_finite()) return std::string(is_negative() ? "infinity(-1)" : "infinity(1)");
        if (payload_) return NumberOps::text(payload_.get(), execution);
        if (!numerator_) return std::to_string(small_);
        auto result = NumberOps::text(numerator_.get(), execution);
        if (denominator_) {
            result += '/';
            result += NumberOps::text(denominator_.get(), execution);
        }
        return result;
    });
}

// Number records are N1I<len>:<signed integer>, N1D<len>:<scientific exact>,
// N1R<len>:<numerator><len>:<denominator>,
// N1A<len>:<positive precision><len>:<scientific payload>, or
// N1S<len>:<sign -1 or 1><len>:<nonnegative precision>. Lengths and integers
// have no leading zeros; Decimal text is its canonical scientific spelling.
// Rational fields are coprime exponent-zero integers, denominator > 1.
// Re-encoding after decoding validates all canonical constraints and cohorts.
Outcome<std::string> Number::encode(Execution &execution) const {
    return guarded<std::string>([&] {
        require(execution.step());
        std::string result = "N1";
        if (!is_finite()) {
            result += 'S';
            NumberOps::frame(result, is_negative() ? "-1" : "1");
            NumberOps::frame(result, std::to_string(precision_));
        } else if (is_approximate()) {
            result += 'A';
            NumberOps::frame(result, std::to_string(precision_));
            NumberOps::frame(result, NumberOps::text(payload_.get(), execution));
        } else if (payload_) {
            result += 'D';
            NumberOps::frame(result, NumberOps::text(payload_.get(), execution));
        } else if (denominator_) {
            result += 'R';
            NumberOps::frame(result, NumberOps::text(numerator_.get(), execution));
            NumberOps::frame(result, NumberOps::text(denominator_.get(), execution));
        } else {
            result += 'I';
            NumberOps::frame(result, numerator_ ? NumberOps::text(numerator_.get(), execution) : std::to_string(small_));
        }
        require(execution.step(result.size()));
        return result;
    });
}

Outcome<Number> Number::decode(std::string_view input, Execution &execution) {
    return guarded<Number>([&] {
        require(execution.input_bytes(input.size()));
        require(execution.step(input.size()));
        const auto original = input;
        if (input.size() < 3 || input.substr(0, 2) != "N1")
            throw Failure{ErrorCode::CorruptEncoding, "unknown number encoding"};
        const char kind = input[2];
        input.remove_prefix(3);
        Number result;
        try {
            if (kind == 'S') {
                const auto sign = NumberOps::unframe(input);
                if (sign != "-1" && sign != "1")
                    throw Failure{ErrorCode::CorruptEncoding, "invalid infinity sign"};
                const auto field = NumberOps::unframe(input);
                std::int64_t precision = 0;
                const auto parsed = std::from_chars(field.data(), field.data() + field.size(), precision);
                if (parsed.ec != std::errc{} || parsed.ptr != field.data() + field.size() || precision < 0)
                    throw Failure{ErrorCode::CorruptEncoding, "invalid stored precision"};
                result = NumberOps::infinite(sign == "-1", precision, execution);
            } else if (kind == 'A') {
                const auto field = NumberOps::unframe(input);
                std::int64_t precision = 0;
                const auto parsed = std::from_chars(field.data(), field.data() + field.size(), precision);
                if (parsed.ec != std::errc{} || parsed.ptr != field.data() + field.size() || precision <= 0)
                    throw Failure{ErrorCode::CorruptEncoding, "invalid stored precision"};
                result = take(stored_approximate(NumberOps::unframe(input), precision, execution));
            } else if (kind == 'D') {
                result = take(exact(NumberOps::unframe(input), execution));
            } else if (kind == 'I' || kind == 'R') {
                auto numerator = NumberOps::parse(NumberOps::unframe(input), execution);
                auto denominator = kind == 'R' ? NumberOps::parse(NumberOps::unframe(input), execution) : NumberOps::small(1, execution);
                if (lmmc_decimal_exponent(numerator.get()) != 0 || lmmc_decimal_exponent(denominator.get()) != 0)
                    throw Failure{ErrorCode::CorruptEncoding, "noninteger rational encoding"};
                result = NumberOps::canonical({std::move(numerator), std::move(denominator)}, execution);
            } else throw Failure{ErrorCode::CorruptEncoding, "unknown number record"};
        } catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain || failure.code == ErrorCode::InvalidArgument || failure.code == ErrorCode::NumericalRange)
                throw Failure{ErrorCode::CorruptEncoding, "invalid number record"};
            throw;
        }
        if (!input.empty() || take(result.encode(execution)) != original)
            throw Failure{ErrorCode::CorruptEncoding, "noncanonical number record"};
        return result;
    });
}

Outcome<Number> Number::unsigned_integer(std::uint64_t value, Execution &execution) {
    return guarded<Number>([&] {
        require(execution.step());
        if (value <= static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()))
            return take(integer(static_cast<std::int64_t>(value), execution));
        require(execution.integer_bits(NumberOps::word_bits(value)));
        auto result = NumberOps::make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_set_u64_exact_q(result.get(), value, &status);
        decimal_result(ok, status, execution);
        return NumberOps::integer_result(std::move(result), execution);
    });
}

Outcome<Number> Number::exact_integer(Execution &execution) const {
    return guarded<Number>([&] {
        NumberOps::integer_domain(*this, execution);
        if (!is_approximate() && !numerator_) return take(integer(small_, execution));
        if (is_zero()) return take(integer(0, execution));
        Decimal temporary;
        const auto *input = NumberOps::integer_view(*this, temporary, execution);
        return NumberOps::integer_result(temporary ? std::move(temporary) :
            NumberOps::copy(input, execution), execution);
    });
}
Outcome<Number> Number::exact_value(Execution &execution) const {
    return guarded<Number>([&] {
        require(execution.step());
        if (!is_finite()) throw Failure{ErrorCode::Domain, "exact stored value must be finite"};
        if (is_approximate()) return NumberOps::canonical(NumberOps::fraction(*this, execution), execution);
        if (!numerator_) return take(integer(small_, execution));
        NumberOps::coefficient_budget(numerator_.get(), execution);
        Number result;
        result.numerator_ = NumberOps::copy(numerator_.get(), execution);
        if (denominator_) {
            NumberOps::coefficient_budget(denominator_.get(), execution);
            result.denominator_ = NumberOps::copy(denominator_.get(), execution);
        }
        result.integral_ = integral_;
        result.hash_ = hash_;
        return result;
    });
}

Outcome<void> Number::check_exact(Execution &execution) const {
    return guarded<void>([&]() -> Outcome<void> {
        require(execution.step());
        if (!is_finite() || is_approximate())
            return Failure{ErrorCode::Domain, "number must be an exact finite rational"};
        if (!numerator_)
            return execution.integer_bits(std::max<std::size_t>(1, NumberOps::word_bits(NumberOps::magnitude(small_))));
        NumberOps::coefficient_budget(numerator_.get(), execution);
        if (denominator_) NumberOps::coefficient_budget(denominator_.get(), execution);
        return {};
    });
}


Outcome<std::array<Number, 2>> Number::rational_parts(Execution &execution) const {
    return guarded<std::array<Number, 2>>([&] {
        auto value = take(exact_value(execution));
        if (!value.denominator_)
            return std::array<Number, 2>{std::move(value), take(Number::integer(1, execution))};
        auto numerator = NumberOps::integer_result(std::move(value.numerator_), execution);
        auto denominator = NumberOps::integer_result(std::move(value.denominator_), execution);
        return std::array<Number, 2>{std::move(numerator), std::move(denominator)};
    });
}

Outcome<std::array<Number, 2>> Number::integer_divmod(
    const Number &a, const Number &b, Execution &execution) {
    return guarded<std::array<Number, 2>>([&] {
        NumberOps::integer_domain(a, execution);
        NumberOps::integer_domain(b, execution);
        if (b.is_zero()) throw Failure{ErrorCode::Domain, "division by zero"};
        if (a.is_zero())
            return std::array<Number, 2>{take(integer(0, execution)), take(integer(0, execution))};
        if (!a.is_approximate() && !b.is_approximate() && !a.numerator_ && !b.numerator_) {
            if (a.small_ == std::numeric_limits<std::int64_t>::min() && b.small_ == -1)
                return std::array<Number, 2>{take(unsigned_integer(UINT64_C(1) << 63, execution)),
                                              take(integer(0, execution))};
            return std::array<Number, 2>{take(integer(a.small_ / b.small_, execution)),
                                          take(integer(a.small_ % b.small_, execution))};
        }
        Decimal at, bt;
        const auto *av = NumberOps::integer_view(a, at, execution);
        const auto *bv = NumberOps::integer_view(b, bt, execution);
        const auto da = lmmc_decimal_digits(av), db = lmmc_decimal_digits(bv);
        require(execution.step(NumberOps::division_work(da, db)));
        auto context = NumberOps::exact_context(std::max(da, db), execution);
        auto quotient = NumberOps::make(execution), remainder = NumberOps::make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_divmod_q(quotient.get(), remainder.get(), av, bv, &context, &status);
        decimal_result(ok, status, execution);
        return std::array<Number, 2>{NumberOps::integer_result(std::move(quotient), execution),
                                      NumberOps::integer_result(std::move(remainder), execution)};
    });
}

Outcome<std::size_t> Number::bit_length(Execution &execution) const {
    return guarded<std::size_t>([&] {
        NumberOps::integer_domain(*this, execution);
        if (is_zero()) return std::size_t(0);
        if (!is_approximate() && !numerator_) return NumberOps::word_bits(NumberOps::magnitude(small_));
        Decimal temporary;
        const auto *input = NumberOps::integer_view(*this, temporary, execution);
        require(execution.step());
        std::size_t result = 0;
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_coefficient_bits_q(&result, input, &status);
        decimal_result(ok, status, execution);
        return result;
    });
}

Outcome<std::size_t> Number::trailing_zeros(Execution &execution) const {
    return guarded<std::size_t>([&] {
        NumberOps::integer_domain(*this, execution);
        if (is_zero()) return std::size_t(0);
        if (!is_approximate() && !numerator_) {
            auto value = NumberOps::magnitude(small_);
            std::size_t count = 0;
            while (!(value & 1)) { ++count; value >>= 1; }
            return count;
        }
        Decimal temporary;
        const auto *input = NumberOps::integer_view(*this, temporary, execution);
        NumberOps::BinaryDigits digits(input, execution);
        std::size_t index = 0;
        while (index < digits.size && !digits.data[index]) { require(execution.step()); ++index; }
        if (index == digits.size) return std::size_t(0);
        auto word = digits.data[index];
        std::size_t count = index * 16;
        while (!(word & 1)) { ++count; word >>= 1; }
        return count;
    });
}

Outcome<Number> Number::integer_shift(const Number &count, bool left, Execution &execution) const {
    return guarded<Number>([&] {
        NumberOps::integer_domain(*this, execution);
        NumberOps::integer_domain(count, execution);
        if (count.is_negative() && !count.is_zero())
            throw Failure{ErrorCode::Domain, "shift count must be nonnegative"};
        if (is_zero()) return take(integer(0, execution));
        const auto shift = NumberOps::word(count, execution);
        if (!shift || *shift > std::numeric_limits<std::size_t>::max()) {
            if (left) resource();
            return take(integer(0, execution));
        }
        if (!*shift) return take(exact_integer(execution));
        const auto bits = take(bit_length(execution));
        if (!left && *shift >= bits) return take(integer(0, execution));
        const auto amount = static_cast<std::size_t>(*shift);
        const auto result_bits = left ? sum_size(bits, amount) : bits - amount;
        require(execution.integer_bits(result_bits));
        if (!is_approximate() && !numerator_ && (!left || result_bits <= 63)) {
            const auto magnitude = NumberOps::magnitude(small_);
            const auto shifted = left ? magnitude << amount : magnitude >> amount;
            return take(integer(small_ < 0 ? -static_cast<std::int64_t>(shifted) :
                                static_cast<std::int64_t>(shifted), execution));
        }
        Decimal temporary;
        const auto *input = NumberOps::integer_view(*this, temporary, execution);
        NumberOps::BinaryDigits digits(input, execution);
        const auto size = result_bits / 16 + (result_bits % 16 != 0);
        require(execution.step(sum_size(digits.size, size)));
        std::vector<std::uint16_t> result(size, 0);
        const auto whole = amount / 16;
        const auto part = static_cast<unsigned>(amount % 16);
        if (left) {
            for (std::size_t i = 0; i < digits.size; ++i) {
                const auto word = static_cast<std::uint32_t>(digits.data[i]) << part;
                result[i + whole] |= static_cast<std::uint16_t>(word);
                if (i + whole + 1 < size) result[i + whole + 1] |= static_cast<std::uint16_t>(word >> 16);
            }
        } else {
            for (std::size_t i = 0; i < size; ++i) {
                std::uint32_t word = digits.data[i + whole];
                if (part && i + whole + 1 < digits.size)
                    word |= static_cast<std::uint32_t>(digits.data[i + whole + 1]) << 16;
                result[i] = static_cast<std::uint16_t>(word >> part);
            }
        }
        // ceil(bits*log10(2)) <= ceil(bits/3); allow one guard digit.
        const auto precision = sum_size(result_bits / 3, 1);
        auto context = NumberOps::exact_context(precision, execution);
        if (size && size > std::numeric_limits<std::size_t>::max() / size) resource();
        require(execution.step(size * size));
        auto decimal = NumberOps::make(execution);
        std::uint32_t status = 0;
        const int ok = lmmc_decimal_import_u16_q(decimal.get(), result.data(), size, is_negative() ? 1 : 0,
                                                65536, &context, &status);
        decimal_result(ok, status, execution);
        if (status & LMMC_DECIMAL_INEXACT)
            throw Failure{ErrorCode::InternalInvariant, "inexact binary integer import"};
        return NumberOps::integer_result(std::move(decimal), execution);
    });
}

Outcome<Number> Number::integer_sqrt(Execution &execution) const {
    return guarded<Number>([&] {
        NumberOps::integer_domain(*this, execution);
        if (is_negative() && !is_zero()) throw Failure{ErrorCode::Domain, "negative integer square root"};
        if (const auto word = NumberOps::word(*this, execution)) {
            std::uint64_t low = 0, high = std::min(*word, UINT64_C(0xffffffff));
            while (low < high) {
                require(execution.step());
                const auto middle = low + (high - low) / 2 + 1;
                if (middle <= *word / middle) low = middle;
                else high = middle - 1;
            }
            return take(unsigned_integer(low, execution));
        }
        const auto bits = take(bit_length(execution));
        auto one = take(integer(1, execution));
        auto count = take(unsigned_integer(bits / 2 + bits % 2, execution));
        auto root = take(one.integer_shift(count, true, execution));
        auto input = take(exact_integer(execution));
        for (;;) {
            require(execution.step());
            auto divided = take(integer_divmod(input, root, execution));
            auto sum = take(add(root, divided[0], execution));
            auto next = take(sum.integer_shift(one, false, execution));
            if (take(next.compare(root, execution)) >= 0) return root;
            root = std::move(next);
        }
    });
}

Outcome<std::optional<Number>> Number::exact_square_root(Execution &execution) const {
    return guarded<std::optional<Number>>([&]() -> std::optional<Number> {
        require(execution.step());
        if (!is_finite() || is_approximate() || is_negative()) return std::nullopt;
        const auto root_integer = [&](const Number &value) -> std::optional<Number> {
            if (!value.numerator_) {
                auto root = take(value.integer_sqrt(execution));
                if (take(take(multiply(root, root, execution)).compare(value, execution)) != 0)
                    return std::nullopt;
                return std::optional<Number>{std::move(root)};
            }
            Decimal temporary;
            const auto *input = NumberOps::integer_view(value, temporary, execution);
            const auto digits = lmmc_decimal_digits(input);
            require(execution.step(digits));
            auto context = NumberOps::exact_context(digits, execution);
            auto reduced = NumberOps::make(execution);
            std::uint32_t status = 0;
            const auto reduced_ok = lmmc_decimal_reduce_q(reduced.get(), input, &context, &status);
            decimal_result(reduced_ok, status, execution);
            const auto coefficient_digits = lmmc_decimal_digits(reduced.get());
            const auto exponent = lmmc_decimal_exponent(reduced.get());
            const auto root_digits = sum_size(coefficient_digits, static_cast<std::size_t>(exponent % 2));
            if (coefficient_digits && coefficient_digits > std::numeric_limits<std::size_t>::max() / coefficient_digits)
                resource();
            require(execution.step(coefficient_digits * coefficient_digits));
            context = NumberOps::exact_context(root_digits / 2 + root_digits % 2, execution);
            auto root = NumberOps::make(execution);
            status = 0;
            const auto ok = lmmc_decimal_sqrt_q(root.get(), reduced.get(), &context, &status);
            decimal_result(ok, status & ~(LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED), execution);
            if (status & LMMC_DECIMAL_INEXACT) return std::nullopt;
            const auto root_exponent = lmmc_decimal_exponent(root.get());
            if (root_exponent != 0)
                root = NumberOps::rescale(root.get(), 0,
                    sum_size(lmmc_decimal_digits(root.get()), static_cast<std::size_t>(root_exponent)), execution);
            return std::optional<Number>{NumberOps::integer_result(std::move(root), execution)};
        };
        if (is_integer()) return root_integer(*this);
        auto parts = take(rational_parts(execution));
        auto numerator = root_integer(parts[0]);
        if (!numerator) return std::nullopt;
        auto denominator = root_integer(parts[1]);
        if (!denominator) return std::nullopt;
        return std::optional<Number>{take(divide(*numerator, *denominator, execution))};
    });
}

Outcome<Number> Number::integer_gcd(const Number &a, const Number &b, Execution &execution) {
    return guarded<Number>([&] {
        NumberOps::integer_domain(a, execution);
        NumberOps::integer_domain(b, execution);
        if (NumberOps::unit(a, execution) || NumberOps::unit(b, execution))
            return take(integer(1, execution));
        if (a.is_zero() || b.is_zero()) {
            auto result = take((a.is_zero() ? b : a).exact_integer(execution));
            return result.is_negative() ? take(result.negate(execution)) : std::move(result);
        }
        if (!a.is_approximate() && !b.is_approximate() && !a.numerator_ && !b.numerator_)
            return take(unsigned_integer(NumberOps::word_gcd(NumberOps::magnitude(a.small_),
                NumberOps::magnitude(b.small_), execution), execution));
        Decimal at, bt;
        const auto *av = NumberOps::integer_view(a, at, execution);
        const auto *bv = NumberOps::integer_view(b, bt, execution);
        return NumberOps::integer_result(NumberOps::gcd(av, bv, execution), execution);
    });
}

Outcome<Number> Number::integer_lcm(const Number &a, const Number &b, Execution &execution) {
    return guarded<Number>([&] {
        NumberOps::integer_domain(a, execution);
        NumberOps::integer_domain(b, execution);
        if (a.is_zero() || b.is_zero()) return take(integer(0, execution));
        auto divisor = take(integer_gcd(a, b, execution));
        auto quotient = take(integer_divmod(a, divisor, execution));
        auto right = take(b.exact_integer(execution));
        auto result = take(multiply(quotient[0], right, execution));
        return result.is_negative() ? take(result.negate(execution)) : std::move(result);
    });
}

Outcome<Number> Number::integer_power_mod(
    const Number &base, const Number &exponent, const Number &modulus, Execution &execution) {
    return guarded<Number>([&] {
        NumberOps::integer_domain(base, execution);
        NumberOps::integer_domain(exponent, execution);
        NumberOps::integer_domain(modulus, execution);
        if ((exponent.is_negative() && !exponent.is_zero()) || modulus.is_negative() || modulus.is_zero())
            throw Failure{ErrorCode::Domain, "modular power requires a nonnegative exponent and positive modulus"};
        if (base.is_zero() && exponent.is_zero())
            throw Failure{ErrorCode::Domain, "undefined zero power"};
        auto one = take(integer(1, execution));
        if (NumberOps::unit(modulus, execution) || base.is_zero()) return take(integer(0, execution));
        if (exponent.is_zero()) return one;
        if (NumberOps::unit(base, execution)) {
            if (!base.is_negative()) return one;
            if (!NumberOps::odd(exponent, execution)) return one;
            auto exact_modulus = take(modulus.exact_integer(execution));
            return take(subtract(exact_modulus, one, execution));
        }
        const auto bw = NumberOps::word(base, execution);
        const auto ew = NumberOps::word(exponent, execution);
        const auto mw = NumberOps::word(modulus, execution);
        if (bw && ew && mw)
            return take(unsigned_integer(NumberOps::modular_power(*bw, *ew, *mw, execution), execution));
        Decimal bt, et, mt;
        const auto *bv = NumberOps::integer_view(base, bt, execution);
        const auto *mv = NumberOps::integer_view(modulus, mt, execution);
        auto factor = NumberOps::remainder(bv, mv, execution);
        if (lmmc_decimal_is_zero(factor.get())) return take(integer(0, execution));
        auto result = NumberOps::small(1, execution);
        if (NumberOps::order(factor.get(), result.get(), execution) == 0) return one;
        const auto *ev = NumberOps::integer_view(exponent, et, execution);
        NumberOps::BinaryDigits digits(ev, execution);
        for (std::size_t i = digits.size; i-- > 0;) {
            const auto width = i == digits.size - 1 ? NumberOps::word_bits(digits.data[i]) : 16;
            for (auto bit = width; bit-- > 0;) {
                require(execution.step());
                result = NumberOps::modular_product(result.get(), result.get(), mv, execution);
                if ((digits.data[i] >> bit) & 1)
                    result = NumberOps::modular_product(result.get(), factor.get(), mv, execution);
            }
        }
        return NumberOps::integer_result(std::move(result), execution);
    });
}

Outcome<std::optional<bool>> Number::integer_prime(Execution &execution) const {
    return guarded<std::optional<bool>>([&]() -> std::optional<bool> {
        NumberOps::integer_domain(*this, execution);
        if (is_negative() || is_zero()) return false;
        static constexpr std::uint64_t witnesses[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
        if (const auto word = NumberOps::word(*this, execution)) {
            require(execution.step());
            const bool prime = lmmc_decimal_is_prime_u64(*word) != 0;
            require(execution.step());
            return prime;
        }
        if (!NumberOps::odd(*this, execution)) return false;
        auto n = take(exact_integer(execution));
        auto one = take(integer(1, execution));
        auto previous = take(subtract(n, one, execution));
        const auto s = take(previous.trailing_zeros(execution));
        auto shift = take(unsigned_integer(s, execution));
        auto d = take(previous.integer_shift(shift, false, execution));
        auto two = take(integer(2, execution));
        for (const auto witness : witnesses) {
            require(execution.step());
            auto base = take(unsigned_integer(witness, execution));
            auto x = take(integer_power_mod(base, d, n, execution));
            if (take(x.compare(one, execution)) == 0 || take(x.compare(previous, execution)) == 0) continue;
            std::size_t r = 1;
            for (; r < s; ++r) {
                x = take(integer_power_mod(x, two, n, execution));
                if (take(x.compare(previous, execution)) == 0) break;
            }
            if (r == s) return false;
        }
        return {};
    });
}

} // namespace lmcas::detail
