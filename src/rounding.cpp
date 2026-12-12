#include "rounding_internal.hpp"
#include <lmcas/semantics.hpp>

#include <cmath>
#include <limits>

namespace lmcas::detail {
namespace {
struct Unsupported {};
struct Refine {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

using Endpoint = std::variant<const Number *, Number>;
const Number &number(const Endpoint &value) {
    if (const auto *borrowed = std::get_if<const Number *>(&value)) return **borrowed;
    return std::get<Number>(value);
}
struct Bounds {
    Endpoint lower;
    std::optional<Endpoint> upper;
    bool lower_open = false;
    bool upper_open = false;
    const Number &lo() const { return number(lower); }
    const Number &hi() const { return upper ? number(*upper) : lo(); }
    bool point() const noexcept { return !upper; }
};
Bounds point(Number value) { return {std::move(value), std::nullopt}; }
Bounds interval(Number lower, Number upper, bool lower_open = false, bool upper_open = false) {
    return {std::move(lower), Endpoint{std::move(upper)}, lower_open, upper_open};
}

NumericalPolicy work_policy(Rounding rounding) {
    NumericalPolicy policy;
    policy.rounding = rounding;
    return policy;
}

bool supported(const Expression &value, Execution &execution, bool allow_complex = false) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    if (const auto *input = detail::number(value)) return input->is_finite();
    if (const auto *root = algebraic(value)) return root->properties().real;
    const auto kind = value.kind();
    if (kind == ExpressionKind::Call) {
        if (!value.function()) return false;
        const auto argument = take(value.child(0));
        if (const auto *input = detail::number(argument); value.child_count() == 1 && input && !input->is_finite()) {
            const auto result = infinite_function_value(*value.function(), input->is_negative());
            return result == InfiniteFunctionValue::Zero || result == InfiniteFunctionValue::HalfPi ||
                result == InfiniteFunctionValue::One || result == InfiniteFunctionValue::NegativeOne ||
                result == InfiniteFunctionValue::Two;
        }
    } else if (kind != ExpressionKind::Negate && kind != ExpressionKind::Add && kind != ExpressionKind::Subtract &&
               kind != ExpressionKind::Multiply && kind != ExpressionKind::Divide && kind != ExpressionKind::Power &&
               (kind != ExpressionKind::Complex || !allow_complex)) return false;
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!supported(take(value.child(i)), execution, allow_complex)) return false;
    return true;
}

class Enclosure {
public:
    explicit Enclosure(Execution &execution)
        : execution_(execution), down_policy_(work_policy(Rounding::Floor)), up_policy_(work_policy(Rounding::Ceiling)),
          down_(execution.context(), down_policy_), up_(execution.context(), up_policy_),
          zero_(take(Number::integer(0, down_))), one_(take(Number::integer(1, down_))),
          minus_one_(take(Number::integer(-1, down_))) {}

    std::optional<Expression> round(const Expression &value, std::int64_t precision) {
        // Guard digits reduce refinement work; endpoint certificates decide acceptance.
        precision_ = precision + 16;
        if (!down_.decimal_context(precision_)) precision_ = precision;
        for (;;) {
            take(execution_.step());
            try {
                auto bounds = enclose_work(value);
                if (compare(bounds.lo(), bounds.hi()) == 0)
                    return take(make_number(bounds.lo().approximate(precision, execution_), execution_));
                std::uint32_t lower_flags = 0, upper_flags = 0;
                auto lower = take(bounds.lo().rounding_probe(precision, lower_flags, execution_));
                auto upper = take(bounds.hi().rounding_probe(precision, upper_flags, execution_));
                constexpr auto rounding = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
                if (compare(lower, upper) == 0 && lower.is_negative() == upper.is_negative() &&
                    ((lower_flags ^ upper_flags) & ~rounding) == 0 &&
                    (!lower.is_finite() || compare(lower, bounds.lo()) < 0 || compare(lower, bounds.hi()) > 0 ||
                        (bounds.lower_open && compare(lower, bounds.lo()) == 0) ||
                        (bounds.upper_open && compare(lower, bounds.hi()) == 0)))
                    return take(make_number(Number::finish_probe(
                        std::move(lower), lower_flags | upper_flags | rounding, execution_), execution_));
            } catch (const Refine &) {
                // A narrower enclosure resolves a domain boundary or rounding cell.
            }
            if (precision_ > std::numeric_limits<std::int64_t>::max() / 2)
                throw Failure{ErrorCode::ResourceLimit, "final rounding work precision exhausted"};
            precision_ *= 2;
            if (!down_.decimal_context(precision_))
                throw Failure{ErrorCode::ResourceLimit, "final rounding work precision exhausted"};
        }
    }

    int sign(const Expression &value) {
        precision_ = 16;
        for (;;) {
            take(execution_.step());
            take(down_.decimal_context(precision_));
            try {
                const auto bounds = enclose_work(value);
                const auto lower = compare(bounds.lo(), zero_);
                const auto upper = compare(bounds.hi(), zero_);
                if (lower > 0 || (lower == 0 && bounds.lower_open)) return 1;
                if (upper < 0 || (upper == 0 && bounds.upper_open)) return -1;
                if (lower == 0 && upper == 0) return 0;
            } catch (const Refine &) {
                // Refine until certified endpoints determine the sign.
            }
            if (precision_ > std::numeric_limits<std::int64_t>::max() / 2)
                throw Failure{ErrorCode::ResourceLimit, "sign enclosure precision exhausted"};
            precision_ *= 2;
        }
    }

    double binary64(const Expression &value) {
        precision_ = std::numeric_limits<double>::max_digits10;
        for (;;) {
            take(execution_.step());
            take(down_.decimal_context(precision_));
            try {
                auto bounds = enclose(value);
                if (!bounds.lo().is_finite() || !bounds.hi().is_finite())
                    throw Failure{ErrorCode::NumericalRange, "binary64 enclosure exceeds its numerical range"};
                if (compare(bounds.lo(), bounds.hi()) == 0)
                    return take(bounds.lo().to_binary64(execution_));
                auto lower = bounds.lo().to_binary64(down_);
                auto upper = bounds.hi().to_binary64(up_);
                for (const auto *result : {&lower, &upper})
                    if (!*result && result->error().code != ErrorCode::NumericalRange)
                        throw result->error();
                if (!lower && !upper && bounds.lo().is_negative() == bounds.hi().is_negative()) {
                    constexpr auto range = LMMC_DECIMAL_OVERFLOW | LMMC_DECIMAL_UNDERFLOW;
                    const auto flags = lower.error().numeric_status & range;
                    if (flags && flags == (upper.error().numeric_status & range)) {
                        execution_.status(lower.error().numeric_status | upper.error().numeric_status);
                        throw lower.error();
                    }
                }
                if (lower && upper && lower.value() == upper.value() &&
                    std::signbit(lower.value()) == std::signbit(upper.value())) {
                    auto candidate = take(Number::from_binary64(lower.value(), down_));
                    const auto low = compare(candidate, bounds.lo()), high = compare(candidate, bounds.hi());
                    if (low < 0 || high > 0 || (low == 0 && bounds.lower_open) ||
                        (high == 0 && bounds.upper_open)) {
                        auto flags = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
                        if (std::fpclassify(lower.value()) == FP_SUBNORMAL)
                            flags |= LMMC_DECIMAL_SUBNORMAL | LMMC_DECIMAL_UNDERFLOW;
                        execution_.status(flags);
                        return lower.value();
                    }
                }
            } catch (const Refine &) {
                // Only certified endpoints decide the binary rounding cell.
            }
            if (precision_ > std::numeric_limits<std::int64_t>::max() / 2)
                throw Failure{ErrorCode::ResourceLimit, "binary64 enclosure precision exhausted"};
            precision_ *= 2;
        }
    }

    std::array<Expression, 2> continuous(const Expression &value, const Expression &variable,
        const Expression &lower, const Expression &upper, std::int64_t precision) {
        precision_ = precision;
        take(execution_.decimal_context(precision));
        down_policy_ = up_policy_ = execution_.policy();
        down_policy_.rounding = Rounding::Floor;
        up_policy_.rounding = Rounding::Ceiling;
        auto a = enclose(lower), b = enclose(upper);
        variable_bounds_ = Bounds{&a.lo(), Endpoint{&b.hi()}};
        if (compare(variable_bounds_->lo(), variable_bounds_->hi()) > 0)
            throw Failure{ErrorCode::InvalidArgument, "reversed enclosure interval"};
        variable_ = &variable;
        // Direct enclosure preserves numerical range failures as execution errors.
        auto result = enclose(value);
        if (!result.lo().is_finite() || !result.hi().is_finite())
            throw Failure{ErrorCode::NumericalRange, "root enclosure exceeds its numerical range"};
        return {take(make_number(result.lo().exact_value(down_), execution_)),
                take(make_number(result.hi().exact_value(up_), execution_))};
    }

private:
    int compare(const Number &left, const Number &right) { return take(left.compare(right, down_)); }
    Bounds constant(const Number &value) { return {&value, std::nullopt}; }
    Number add(const Number &a, const Number &b) { return take(Number::add(a, b, down_)); }
    Number sub(const Number &a, const Number &b) { return take(Number::subtract(a, b, down_)); }
    Number mul(const Number &a, const Number &b) { return take(Number::multiply(a, b, down_)); }
    Number div(const Number &a, const Number &b) { return take(Number::divide(a, b, down_)); }
    Number neg(const Number &value) { return take(value.negate(down_)); }
    Number pow(const Number &base, const Number &exponent) {
        return take(Number::exact_integer_power(base, exponent, down_));
    }
    bool contains_zero(const Bounds &value) {
        return (value.lo().is_negative() || value.lo().is_zero()) && !value.hi().is_negative();
    }
    void nonzero(const Bounds &value) {
        if (value.lo().is_zero() && value.hi().is_zero())
            throw Failure{ErrorCode::Domain, "zero denominator in final rounding"};
        if (contains_zero(value)) throw Refine{};
    }
    Bounds negative(Bounds value) {
        if (value.point()) return point(neg(value.lo()));
        return interval(neg(value.hi()), neg(value.lo()), value.upper_open, value.lower_open);
    }
    Bounds product(Bounds a, Bounds b) {
        if ((a.point() && a.lo().is_zero()) || (b.point() && b.lo().is_zero())) return constant(zero_);
        if (a.point() && b.point()) return point(mul(a.lo(), b.lo()));
        if (a.point() || b.point()) {
            const auto &scalar = a.point() ? a.lo() : b.lo();
            const auto &varying = a.point() ? b : a;
            if (scalar.is_negative())
                return interval(mul(scalar, varying.hi()), mul(scalar, varying.lo()),
                    varying.upper_open, varying.lower_open);
            return interval(mul(scalar, varying.lo()), mul(scalar, varying.hi()),
                varying.lower_open, varying.upper_open);
        }
        const bool ap = !a.lo().is_negative(), an = a.hi().is_negative() || a.hi().is_zero();
        const bool bp = !b.lo().is_negative(), bn = b.hi().is_negative() || b.hi().is_zero();
        if (ap && bp) return interval(mul(a.lo(), b.lo()), mul(a.hi(), b.hi()));
        if (ap && bn) return interval(mul(a.hi(), b.lo()), mul(a.lo(), b.hi()));
        if (an && bp) return interval(mul(a.lo(), b.hi()), mul(a.hi(), b.lo()));
        if (an && bn) return interval(mul(a.hi(), b.hi()), mul(a.lo(), b.lo()));
        if (ap) return interval(mul(a.hi(), b.lo()), mul(a.hi(), b.hi()));
        if (an) return interval(mul(a.lo(), b.hi()), mul(a.lo(), b.lo()));
        if (bp) return interval(mul(a.lo(), b.hi()), mul(a.hi(), b.hi()));
        if (bn) return interval(mul(a.hi(), b.lo()), mul(a.lo(), b.lo()));
        auto lower = mul(a.lo(), b.hi()), other_lower = mul(a.hi(), b.lo());
        auto upper = mul(a.lo(), b.lo()), other_upper = mul(a.hi(), b.hi());
        if (compare(other_lower, lower) < 0) lower = std::move(other_lower);
        if (compare(other_upper, upper) > 0) upper = std::move(other_upper);
        return interval(std::move(lower), std::move(upper));
    }
    Bounds quotient(Bounds a, Bounds b) {
        nonzero(b);
        if (a.point() && b.point()) return point(div(a.lo(), b.lo()));
        if (b.point()) {
            if (b.lo().is_negative())
                return interval(div(a.hi(), b.lo()), div(a.lo(), b.lo()), a.upper_open, a.lower_open);
            return interval(div(a.lo(), b.lo()), div(a.hi(), b.lo()), a.lower_open, a.upper_open);
        }
        return product(std::move(a), interval(div(one_, b.hi()), div(one_, b.lo()), b.upper_open, b.lower_open));
    }
    Bounds integer_power(Bounds base, const Number &exponent) {
        if (exponent.is_zero()) { nonzero(base); return constant(one_); }
        if (exponent.is_negative()) {
            nonzero(base);
            const auto positive = neg(exponent);
            return quotient(constant(one_), integer_power(std::move(base), positive));
        }
        if (base.point()) return point(pow(base.lo(), exponent));
        const bool odd = take(exponent.trailing_zeros(down_)) == 0;
        if (odd || !base.lo().is_negative())
            return interval(pow(base.lo(), exponent), pow(base.hi(), exponent), base.lower_open, base.upper_open);
        if (base.hi().is_negative())
            return interval(pow(base.hi(), exponent), pow(base.lo(), exponent), base.upper_open, base.lower_open);
        auto magnitude = neg(base.lo());
        return {&zero_, Endpoint{pow(compare(magnitude, base.hi()) > 0 ? magnitude : base.hi(), exponent)}};
    }
    Bounds function(Function function, Bounds argument) {
        switch (function) {
        case Function::Arg:
            if (variable_ && contains_zero(argument)) throw Unsupported{};
            break;
        case Function::Zeta:
            if (!argument.point() && compare(argument.lo(), one_) <= 0) throw Unsupported{};
            break;
        case Function::EllipticE: case Function::EllipticK:
            if (compare(argument.hi(), one_) > 0) throw Unsupported{};
            break;
        case Function::Si:
            if (!argument.point()) throw Unsupported{};
            break;
        case Function::Ei: case Function::Ci: case Function::Li:
        case Function::Beta: case Function::Atan2: case Function::Log:
        case Function::Max: case Function::Min: throw Unsupported{};
        case Function::RealPart: case Function::Conjugate: return argument;
        case Function::ImagPart: return constant(zero_);
        case Function::Sign: {
            if (argument.lo().is_negative() && argument.hi().is_negative()) return constant(minus_one_);
            if (!argument.lo().is_negative() && !argument.lo().is_zero()) return constant(one_);
            if (argument.point() && argument.lo().is_zero()) return constant(zero_);
            throw Unsupported{};
        }
        case Function::Floor: case Function::Ceil: case Function::Round: {
            auto lower = take(argument.lo().integer_image(function, down_));
            auto upper = take(argument.hi().integer_image(function, up_));
            if (compare(lower, upper) != 0) throw Unsupported{};
            return point(std::move(lower));
        }
        case Function::Gamma: case Function::LogGamma: case Function::Digamma:
            if (function == Function::Gamma && argument.point()) break;
            if (function == Function::Gamma && argument.hi().is_negative() && !argument.hi().is_zero()) {
                // Gamma is not monotone between poles. Reflect to 2-x > 2,
                // where log Gamma increases, and certify the sine divisor.
                auto pi = this->function(Function::Acos, constant(minus_one_));
                auto factor = interval(sub(one_, argument.hi()), sub(one_, argument.lo()));
                auto shifted = interval(add(one_, factor.lo()), add(one_, factor.hi()));
                auto sine = this->function(Function::Sin, product({&pi.lo(), Endpoint{&pi.hi()}}, std::move(argument)));
                nonzero(sine);
                auto logarithm = this->function(Function::LogGamma, std::move(shifted));
                auto inverse = this->function(Function::Exp, negative(std::move(logarithm)));
                return product(quotient(std::move(pi), std::move(sine)), product(std::move(factor), std::move(inverse)));
            }
            if (argument.hi().is_negative() || argument.hi().is_zero()) throw Unsupported{};
            if (argument.lo().is_negative() || argument.lo().is_zero()) throw Refine{};
            if (function != Function::Digamma && !argument.point() &&
                compare(argument.hi(), one_) > 0 && compare(argument.lo(), add(one_, one_)) < 0)
                throw Unsupported{};
            break;
        case Function::LambertW: case Function::LambertWMinusOne:
            if (function == Function::LambertWMinusOne || argument.lo().is_negative()) {
                if (!argument.point()) throw Unsupported{};
                auto lower = argument.lo().evaluate(function, precision_, down_);
                if (!lower && lower.error().code == ErrorCode::Domain) throw Unsupported{};
                auto upper = argument.lo().evaluate(function, precision_, up_);
                return interval(take(take(std::move(lower)).exact_value(down_)),
                    take(take(std::move(upper)).exact_value(up_)));
            }
            break;
        default: break;
        }
        if (!argument.point() && (function == Function::Tan || function == Function::Cot ||
            function == Function::Sec || function == Function::Csc)) {
            if (function == Function::Sec || function == Function::Csc)
                return quotient(constant(one_), this->function(function == Function::Sec ? Function::Cos : Function::Sin,
                    std::move(argument)));
            Bounds borrowed{&argument.lo(), argument.upper ? std::optional<Endpoint>{&argument.hi()} : std::nullopt};
            auto sine = this->function(Function::Sin, std::move(borrowed));
            auto cosine = this->function(Function::Cos, std::move(argument));
            return function == Function::Tan ? quotient(std::move(sine), std::move(cosine)) :
                                               quotient(std::move(cosine), std::move(sine));
        }
        if (function == Function::Cosh && !argument.point() && contains_zero(argument)) {
            auto magnitude = neg(argument.lo());
            const auto &endpoint = compare(magnitude, argument.hi()) > 0 ? magnitude : argument.hi();
            auto upper = take(endpoint.evaluate(function, precision_, up_));
            return {&one_, Endpoint{take(upper.exact_value(up_))}};
        }
        if (function == Function::Acosh) {
            if (compare(argument.hi(), one_) < 0) throw Unsupported{};
            if (compare(argument.lo(), one_) < 0) throw Refine{};
        }
        if (function == Function::Atanh) {
            if (compare(argument.hi(), minus_one_) <= 0 || compare(argument.lo(), one_) >= 0) throw Unsupported{};
            if (compare(argument.lo(), minus_one_) <= 0 || compare(argument.hi(), one_) >= 0) throw Refine{};
        }
        if (function == Function::Log1p) {
            if (compare(argument.hi(), minus_one_) <= 0) throw Unsupported{};
            if (compare(argument.lo(), minus_one_) <= 0) throw Refine{};
        }
        if (function == Function::Abs) {
            if (!argument.lo().is_negative()) return argument;
            if (argument.hi().is_negative()) return negative(std::move(argument));
            auto magnitude = neg(argument.lo());
            if (compare(magnitude, argument.hi()) >= 0) return {&zero_, Endpoint{std::move(magnitude)}};
            return {&zero_, std::move(argument.upper)};
        }
        if (function == Function::Ln || function == Function::Log10) {
            if (argument.hi().is_negative()) throw Unsupported{};
            if (argument.lo().is_zero() && argument.hi().is_zero())
                throw Failure{ErrorCode::Domain, "logarithm of zero in final rounding"};
            if (argument.lo().is_negative() || argument.lo().is_zero()) throw Refine{};
        }
        if (function == Function::Sqrt) {
            if (argument.hi().is_negative()) throw Unsupported{};
            if (argument.lo().is_negative()) throw Refine{};
        }
        if (function == Function::Asin || function == Function::Acos) {
            if (compare(argument.hi(), minus_one_) < 0 || compare(argument.lo(), one_) > 0)
                throw Unsupported{};
            if (compare(argument.lo(), minus_one_) < 0 || compare(argument.hi(), one_) > 0)
                throw Refine{};
        }
        const bool trigonometric = function == Function::Sin || function == Function::Cos;
        const bool decreasing = function == Function::Acos || function == Function::Erfc ||
            function == Function::Zeta || function == Function::EllipticE ||
            ((function == Function::Gamma || function == Function::LogGamma) && compare(argument.hi(), one_) <= 0) ||
            (function == Function::Cosh && argument.hi().is_negative());
        auto lower = take((decreasing ? argument.hi() : argument.lo()).evaluate(function, precision_, down_));
        auto upper = take((trigonometric || decreasing ? argument.lo() : argument.hi()).evaluate(function, precision_, up_));
        lower = take(lower.exact_value(down_));
        upper = take(upper.exact_value(up_));
        if (trigonometric && !argument.point()) {
            // Both derivatives have magnitude at most one on the real line.
            const auto width = sub(argument.hi(), argument.lo());
            lower = sub(lower, width);
            upper = add(upper, width);
            Endpoint a = compare(lower, minus_one_) < 0 ? Endpoint{&minus_one_} : Endpoint{std::move(lower)};
            Endpoint b = compare(upper, one_) > 0 ? Endpoint{&one_} : Endpoint{std::move(upper)};
            return {std::move(a), std::move(b)};
        }
        if (function == Function::Sqrt) {
            if (compare(lower, upper) == 0) return point(std::move(lower));
            const bool lower_open = argument.lower_open || compare(mul(lower, lower), argument.lo()) < 0;
            const bool upper_open = argument.upper_open || compare(mul(upper, upper), argument.hi()) > 0;
            return interval(std::move(lower), std::move(upper), lower_open, upper_open);
        }
        return interval(std::move(lower), std::move(upper));
    }
    Bounds power(Bounds base, Bounds exponent) {
        if (exponent.point() && exponent.lo().is_integer()) return integer_power(std::move(base), exponent.lo());
        if (base.point() && exponent.point()) {
            auto lower = take(base.lo().real_power(exponent.lo(), precision_, down_));
            auto upper = take(base.lo().real_power(exponent.lo(), precision_, up_));
            if (!lower[1].is_zero() || !upper[1].is_zero()) throw Unsupported{};
            return interval(take(lower[0].exact_value(down_)), take(upper[0].exact_value(up_)));
        }
        if (base.hi().is_negative()) throw Unsupported{};
        if (base.lo().is_negative() || base.lo().is_zero()) throw Refine{};
        return function(Function::Exp, product(std::move(exponent), function(Function::Ln, std::move(base))));
    }
    Bounds enclose_work(const Expression &value) {
        try { return enclose(value); }
        catch (const Failure &failure) {
            if (failure.code == ErrorCode::NumericalRange)
                throw Failure{ErrorCode::ResourceLimit, "final rounding enclosure exceeds its work range"};
            throw;
        }
    }
    Bounds enclose(const Expression &value) {
        Recursion recursion(down_);
        if (!recursion) throw recursion.error();
        if (variable_) {
            take(execution_.step());
            if (value.kind() == ExpressionKind::Symbol && same_structure(value, *variable_))
                return {&variable_bounds_->lo(), Endpoint{&variable_bounds_->hi()}};
        }
        if (const auto *input = detail::number(value)) {
            if (!input->is_finite()) throw Unsupported{};
            return input->precision() ? point(take(input->exact_value(down_))) : constant(*input);
        }
        if (const auto *root = algebraic(value)) {
            if (!root->properties().real) throw Unsupported{};
            auto lower = take(root->approximate(precision_, down_));
            auto upper = take(root->approximate(precision_, up_));
            return interval(take(detail::number(lower)->exact_value(down_)), take(detail::number(upper)->exact_value(up_)));
        }
        const auto kind = value.kind();
        if (kind == ExpressionKind::Complex) {
            auto imaginary = enclose(take(value.child(1)));
            if (!imaginary.lo().is_zero() || !imaginary.hi().is_zero()) {
                if (!contains_zero(imaginary))
                    throw Failure{ErrorCode::Domain, "binary64 export requires a real scalar"};
                throw Refine{};
            }
            return enclose(take(value.child(0)));
        }
        if (kind == ExpressionKind::Call && value.function()) {
            const auto target = *value.function();
            if (target == Function::Max || target == Function::Min) {
                auto result = enclose(take(value.child(0)));
                for (std::size_t i = 1; i < value.child_count(); ++i) {
                    auto next = enclose(take(value.child(i)));
                    const bool maximum = target == Function::Max;
                    const bool lower = maximum ? compare(next.lo(), result.lo()) > 0 : compare(next.lo(), result.lo()) < 0;
                    const bool upper = maximum ? compare(next.hi(), result.hi()) > 0 : compare(next.hi(), result.hi()) < 0;
                    if (lower == upper) {
                        if (lower) result = std::move(next);
                    } else if (lower) {
                        if (!result.upper) result.upper = std::move(result.lower);
                        result.lower = std::move(next.lower);
                        result.lower_open = false;
                    } else {
                        result.upper = next.upper ? std::move(next.upper) : std::optional<Endpoint>{std::move(next.lower)};
                        result.upper_open = false;
                    }
                    result.lower_open = result.upper_open = false;
                }
                return result;
            }
            if (target == Function::Remainder) {
                auto a = enclose(take(value.child(0))), b = enclose(take(value.child(1)));
                Bounds left{&a.lo(), a.upper ? std::optional<Endpoint>{&a.hi()} : std::nullopt};
                Bounds right{&b.lo(), b.upper ? std::optional<Endpoint>{&b.hi()} : std::nullopt};
                auto ratio = quotient(std::move(left), std::move(right));
                auto lower = take(ratio.lo().integer_image(ratio.lo().is_negative() ? Function::Ceil : Function::Floor, down_));
                auto upper = take(ratio.hi().integer_image(ratio.hi().is_negative() ? Function::Ceil : Function::Floor, up_));
                if (compare(lower, upper) != 0) {
                    if (!value.precision()) {
                        auto quotient = take(lmcas::divide(take(value.child(0)), take(value.child(1)), execution_.context()));
                        auto simplified = take(semantics::simplify(quotient, execution_.context()));
                        if (simplified.conditions().empty()) {
                            const auto *integer = detail::number(simplified.expression());
                            if (integer && integer->is_finite() && integer->is_integer()) return constant(zero_);
                        }
                    }
                    throw Refine{};
                }
                if (lower.is_zero()) return a;
                auto multiple = product(point(std::move(lower)), std::move(b));
                if (a.point() && multiple.point()) return point(sub(a.lo(), multiple.lo()));
                return interval(sub(a.lo(), multiple.hi()), sub(a.hi(), multiple.lo()),
                    a.lower_open || multiple.upper_open, a.upper_open || multiple.lower_open);
            }
            if (target == Function::Log) {
                auto a = enclose(take(value.child(0))), b = enclose(take(value.child(1)));
                Bounds left{&a.lo(), a.upper ? std::optional<Endpoint>{&a.hi()} : std::nullopt};
                Bounds right{&b.lo(), b.upper ? std::optional<Endpoint>{&b.hi()} : std::nullopt};
                auto result = quotient(function(Function::Ln, std::move(left)), function(Function::Ln, std::move(right)));
                // A rational logarithm can lie exactly on a rounding boundary.
                // Directed logarithms alone cannot certify that equality.
                auto candidate = take(result.hi().approximate(precision_ > 8 ? precision_ - 8 : 1, down_));
                candidate = take(candidate.exact_value(down_));
                if (compare(candidate, result.lo()) >= 0 && compare(candidate, result.hi()) <= 0) {
                    if (a.point() && b.point()) {
                        auto ratio = take(candidate.rational_parts(down_));
                        if (compare(pow(a.lo(), ratio[1]), pow(b.lo(), ratio[0])) == 0)
                            return point(std::move(candidate));
                        throw Refine{};
                    }
                    throw Unsupported{};
                }
                return result;
            }
            if (target == Function::Beta || target == Function::Atan2) {
                auto a = enclose(take(value.child(0))), b = enclose(take(value.child(1)));
                if (target == Function::Beta) {
                    if (a.hi().is_negative() || a.hi().is_zero() || b.hi().is_negative() || b.hi().is_zero())
                        throw Unsupported{};
                    if (a.lo().is_negative() || a.lo().is_zero() || b.lo().is_negative() || b.lo().is_zero())
                        throw Refine{};
                } else if (!a.point() || !b.point()) throw Unsupported{};
                auto lower = take(Number::evaluate_binary(target,
                    target == Function::Beta ? a.hi() : a.lo(),
                    target == Function::Beta ? b.hi() : b.lo(), precision_, down_));
                auto upper = take(Number::evaluate_binary(target, a.lo(), b.lo(), precision_, up_));
                return interval(take(lower.exact_value(down_)), take(upper.exact_value(up_)));
            }
            if (value.child_count() != 1) throw Unsupported{};
            const auto argument = take(value.child(0));
            if (const auto *input = detail::number(argument); input && !input->is_finite())
                return function(*value.function(), constant(*input));
            return function(*value.function(), enclose(argument));
        }
        if (kind == ExpressionKind::Negate) return negative(enclose(take(value.child(0))));
        if (kind != ExpressionKind::Add && kind != ExpressionKind::Subtract && kind != ExpressionKind::Multiply &&
            kind != ExpressionKind::Divide && kind != ExpressionKind::Power) throw Unsupported{};
        auto left = enclose(take(value.child(0))), right = enclose(take(value.child(1)));
        if (kind == ExpressionKind::Multiply) return product(std::move(left), std::move(right));
        if (kind == ExpressionKind::Divide) return quotient(std::move(left), std::move(right));
        if (kind == ExpressionKind::Power) return power(std::move(left), std::move(right));
        if (kind == ExpressionKind::Add) {
            if (left.point() && right.point()) return point(add(left.lo(), right.lo()));
            return interval(add(left.lo(), right.lo()), add(left.hi(), right.hi()),
                left.lower_open || right.lower_open, left.upper_open || right.upper_open);
        }
        if (left.point() && right.point()) return point(sub(left.lo(), right.lo()));
        return interval(sub(left.lo(), right.hi()), sub(left.hi(), right.lo()),
            left.lower_open || right.upper_open, left.upper_open || right.lower_open);
    }

    Execution &execution_;
    NumericalPolicy down_policy_, up_policy_;
    Execution down_, up_;
    Number zero_, one_, minus_one_;
    std::int64_t precision_ = 0;
    const Expression *variable_ = nullptr;
    std::optional<Bounds> variable_bounds_;
};
} // namespace

Outcome<std::optional<Expression>> round_closed_real(
    const Expression &value, std::int64_t precision, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            if (!supported(value, execution)) return std::optional<Expression>{};
            return Enclosure(execution).round(value, precision);
        }
        catch (const Unsupported &) { return std::optional<Expression>{}; }
        catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::optional<int>> enclose_closed_real_sign(const Expression &value, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<int>> {
        try {
            if (!supported(value, execution)) return std::optional<int>{};
            return std::optional<int>{Enclosure(execution).sign(value)};
        } catch (const Unsupported &) { return std::optional<int>{}; }
        catch (const Failure &failure) { return failure; }
    });
}

Outcome<double> export_closed_real(const Expression &value, Execution &execution) {
    return guarded([&]() -> Outcome<double> {
        try {
            if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
                return Failure{ErrorCode::InvalidArgument, "binary64 export requires a real scalar"};
            const auto domain = take(semantics::query(value, semantics::Property::ExtendedReal, execution.context()));
            if (domain.verdict() == semantics::Verdict::Disproven && domain.conditions().empty())
                return Failure{ErrorCode::InvalidArgument, "binary64 export requires an extended-real scalar"};
            Expression input = value;
            // Resolve stored arithmetic boundaries before enclosing the result.
            // This includes ordered n-ary operations with participating precision.
            auto simplified = take(semantics::simplify(value, execution.context()));
            if (simplified.conditions().empty()) input = simplified.expression();
            if (const auto *real = take(numeric_real(input, execution))) {
                if (const auto *root = algebraic(*real)) return root->to_binary64(execution);
                const auto *number = detail::number(*real);
                return number->to_binary64(execution);
            }
            if (supported(input, execution, true)) return Enclosure(execution).binary64(input);
        } catch (const Unsupported &) {
        } catch (const Failure &failure) { return failure; }
        return Failure{ErrorCode::InvalidArgument, "binary64 export requires a supported closed real scalar"};
    });
}

Outcome<std::optional<std::array<Expression, 2>>> enclose_real_interval(
    const Expression &value, const Expression &variable,
    const Expression &lower, const Expression &upper,
    std::int64_t precision, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<std::array<Expression, 2>>> {
        try {
            take(execution.decimal_context(precision));
            for (const auto *input : {&value, &variable, &lower, &upper}) take(measure(*input, execution));
            if (variable.kind() != ExpressionKind::Symbol)
                return Failure{ErrorCode::InvalidArgument, "enclosure variable must be a Symbol"};
            return std::optional<std::array<Expression, 2>>(
                Enclosure(execution).continuous(value, variable, lower, upper, precision));
        } catch (const Unsupported &) { return std::optional<std::array<Expression, 2>>{}; }
        catch (const Refine &) { return std::optional<std::array<Expression, 2>>{}; }
        catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain || failure.code == ErrorCode::Nonconvergence)
                return std::optional<std::array<Expression, 2>>{};
            return failure;
        }
    });
}
} // namespace lmcas::detail
