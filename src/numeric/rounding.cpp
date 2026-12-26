#include "rounding_internal.hpp"
#include "elliptic_internal.hpp"
#include "semantics/piecewise_internal.hpp"
#include "semantics/internal.hpp"
#include "semantics/trig_polynomial.hpp"
#include <lmcas/algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/semantics.hpp>
#include <lmmc/decimal.h>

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
    bool irrational = false;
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

bool numeric_projection(Function target, const Expression &call, Execution &execution) {
    if ((target != Function::RealPart && target != Function::ImagPart) ||
        !call.function() || call.child_count() != 1 || call.precision()) return false;
    const auto parts = take(numeric_parts(take(call.child(0)), execution));
    return parts.real && parts.real->is_finite() && (!parts.imaginary || parts.imaginary->is_finite());
}

Expression selected_branch(const Expression &value, Execution &execution) {
    const auto selected = take(select_piecewise(value, execution));
    if (!selected) throw Unsupported{};
    return take(value.child(*selected));
}

enum class Input { Rational, Real, Complex };
bool supported(const Expression &value, Execution &execution, Input input = Input::Real) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    if (const auto *input = detail::number(value)) return input->is_finite();
    if (const auto *root = algebraic(value)) return input != Input::Rational && root->properties().real;
    const auto kind = value.kind();
    if (kind == Kind::Piecewise)
        return supported(selected_branch(value, execution), execution, input);
    if (kind == ExpressionKind::Call) {
        if (input == Input::Rational) return false;
        if (!value.function()) return false;
        const auto argument = take(value.child(0));
        if (numeric_projection(*value.function(), argument, execution)) return true;
        if (value.function() == Function::Arg && argument.kind() == Kind::Complex)
            return supported(take(argument.child(0)), execution, input) &&
                   supported(take(argument.child(1)), execution, input);
        if (const auto *input = detail::number(argument); value.child_count() == 1 && input && !input->is_finite()) {
            const auto result = infinite_function_value(*value.function(), input->is_negative());
            return result == InfiniteFunctionValue::Zero || result == InfiniteFunctionValue::HalfPi ||
                result == InfiniteFunctionValue::One || result == InfiniteFunctionValue::NegativeOne ||
                result == InfiniteFunctionValue::Two;
        }
    } else if (kind != ExpressionKind::Negate && kind != ExpressionKind::Add && kind != ExpressionKind::Subtract &&
               kind != ExpressionKind::Multiply && kind != ExpressionKind::Divide && kind != ExpressionKind::Power &&
               (kind != ExpressionKind::Complex || input != Input::Complex)) return false;
    if (input == Input::Rational && kind == Kind::Power) {
        const auto exponent = take(value.child(1));
        if (!detail::number(exponent) || !detail::number(exponent)->is_integer()) return false;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!supported(take(value.child(i)), execution, input)) return false;
    return true;
}

Expression simplified(const Expression &value, Execution &execution) {
    auto result = take(semantics::simplify(value, execution.context()));
    if (result.kind() != semantics::ResultKind::Value) throw Unsupported{};
    return result.expression();
}

// Use a common generator only for exact cancellation proofs. The enclosure
// must evaluate erfc directly to preserve its small positive tail.
Expression common_generators(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    auto &context = execution.context();
    if (value.function() == Function::Erfc && !value.precision()) {
        auto erf = take(apply(Function::Erf, take(value.child(0)), context));
        return take(subtract(take(integer(1, context)), std::move(erf), context));
    }
    if (value.kind() < Kind::Add || value.kind() > Kind::Negate) return value;
    const auto &operands = compound(*ExpressionAccess::get(value))->children;
    auto left = common_generators(operands[0], execution);
    if (value.kind() == Kind::Negate)
        return same_structure(left, operands[0]) ? value : take(negate(std::move(left), context));
    auto right = common_generators(operands[1], execution);
    if (same_structure(left, operands[0]) && same_structure(right, operands[1])) return value;
    return take(binary(value.kind(), std::move(left), std::move(right), execution));
}
Expression squared_magnitude(const Expression &z, Context &context) {
    const auto x = take(z.child(0)), y = take(z.child(1));
    return take(add(take(multiply(x, x, context)), take(multiply(y, y, context)), context));
}

Expression cartesian_exp(const Expression &z, Function f, Execution &execution) {
    auto &context = execution.context();
    if (z.kind() != Kind::Complex)
        return simplified(take(apply(f, z, context)), execution);
    const auto radius = take(apply(Function::Exp, take(z.child(0)), context));
    const auto angle = take(z.child(1));
    auto real = take(multiply(radius, take(apply(Function::Cos, angle, context)), context));
    if (f == Function::Expm1)
        real = take(subtract(std::move(real), take(integer(1, context)), context));
    auto imaginary = take(multiply(radius, take(apply(Function::Sin, angle, context)), context));
    return simplified(take(complex(std::move(real), std::move(imaginary), context)), execution);
}

// Keep the components symbolic until conjugate terms have cancelled. Independent
// enclosures of sin(x) and -sin(x) cannot certify an exactly zero sum.
std::optional<Expression> cartesian(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    if (value.kind() == Kind::Piecewise) return cartesian(selected_branch(value, execution), execution);
    if (!value.child_count() || algebraic(value)) return {};
    const auto &node = *compound(*ExpressionAccess::get(value));
    if (value.function() && value.child_count() == 1 && !value.precision()) {
        const auto *input = detail::number(node.children[0]);
        if (input && take(input->requires_complex(*value.function(), execution))) {
            auto &context = execution.context();
            return take(complex(take(apply(Function::RealPart, value, context)),
                take(apply(Function::ImagPart, value, context)), context));
        }
    }
    bool changed = false;
    auto children = take(map_children(node.children, [&](const Expression &child) -> Outcome<Expression> {
        auto form = cartesian(child, execution);
        if (!form) return child;
        changed = true;
        return std::move(*form);
    }));
    if (!changed) {
        if (value.kind() == Kind::Complex) return value;
        return {};
    }
    if (value.kind() == Kind::Power && !value.precision()) {
        auto &context = execution.context();
        const auto &base = children[0], &exponent = children[1];
        const auto *n = detail::number(exponent);
        // Integer powers have exact Cartesian projections. For other powers
        // establish the source domain before introducing the principal log.
        if ((!n || !n->is_integer()) &&
            take(semantics::query(value, semantics::Property::Finite, context)).verdict() == semantics::Verdict::Proven) {
            const auto nonzero = take(semantics::query(base, semantics::Property::Nonzero, context)).verdict();
            if (nonzero == semantics::Verdict::Disproven) return take(integer(0, context));
            if (nonzero != semantics::Verdict::Proven) throw Unsupported{};
            const bool pair = base.kind() == Kind::Complex;
            auto magnitude = pair ? squared_magnitude(base, context) : take(apply(Function::Abs, base, context));
            auto real = take(apply(Function::Ln, std::move(magnitude), context));
            if (pair) real = take(divide(std::move(real), take(integer(2, context)), context));
            auto logarithm = take(complex(std::move(real), take(apply(Function::Arg, base, context)), context));
            auto product = simplified(take(multiply(exponent, std::move(logarithm), context)), execution);
            return cartesian_exp(product, Function::Exp, execution);
        }
    }
    if (value.function() && children[0].kind() == Kind::Complex && !value.precision()) {
        auto &context = execution.context();
        const auto f = *value.function();
        if (f == Function::Exp || f == Function::Expm1)
            return cartesian_exp(children[0], f, execution);
        const auto x = take(children[0].child(0)), y = take(children[0].child(1));
        const auto components = [&](Expression re, Expression im) {
            return simplified(take(complex(std::move(re), std::move(im), context)), execution);
        };
        if ((f == Function::Abs || f == Function::Ln) && (!detail::number(x) || !detail::number(y))) {
            const auto norm = squared_magnitude(children[0], context);
            if (f == Function::Abs)
                return simplified(take(apply(Function::Sqrt, norm, context)), execution);
            auto real = take(divide(take(apply(Function::Ln, norm, context)), take(integer(2, context)), context));
            return components(std::move(real), take(apply(Function::Arg, children[0], context)));
        }
        if (f == Function::Sin || f == Function::Cos || f == Function::Sinh || f == Function::Cosh) {
            const bool hyperbolic = f == Function::Sinh || f == Function::Cosh;
            const auto &angle = hyperbolic ? y : x;
            const auto &scale = hyperbolic ? x : y;
            // Use the same sinh term on opposite sides of the real axis.
            const auto *n = detail::number(scale);
            const bool reflected = scale.kind() == Kind::Negate || (n && n->is_negative());
            const auto magnitude = reflected ? take(negate(scale, context)) : scale;
            const auto term = [&](Function circular, Function hyperbolic_function) {
                auto product = take(multiply(take(apply(circular, angle, context)),
                    take(apply(hyperbolic_function, magnitude, context)), context));
                if (reflected && hyperbolic_function == Function::Sinh)
                    return take(negate(std::move(product), context));
                return product;
            };
            if (f == Function::Sin)
                return components(term(Function::Sin, Function::Cosh), term(Function::Cos, Function::Sinh));
            if (f == Function::Sinh)
                return components(term(Function::Cos, Function::Sinh), term(Function::Sin, Function::Cosh));
            auto imaginary = term(Function::Sin, Function::Sinh);
            if (f == Function::Cos) imaginary = take(negate(std::move(imaginary), context));
            return components(term(Function::Cos, Function::Cosh), std::move(imaginary));
        }
    }
    return simplified(take(checked_compound(value.kind(), std::move(children), 0, 0, 0,
        execution, node.metadata)), execution);
}

std::optional<Number> rational_log(const Number &argument, const Number &base,
                                   const Number &one, Execution &execution) {
    const auto compare = [&](const Number &a, const Number &b) { return take(a.compare(b, execution)); };
    const int x = compare(argument, one), y = compare(base, one);
    if (!y) throw Failure{ErrorCode::Domain, "unit logarithm base"};
    if (!x) return take(Number::integer(0, execution));

    // For a rational logarithm the two positive rationals are powers of
    // one reduced fraction. Euclid on the exponents needs only exact
    // divisions of the two numerators and the two denominators.
    struct Factor {
        std::array<Number, 2> parts;
        std::size_t argument_power, base_power;
    };
    Factor a{take(argument.rational_parts(execution)), 1, 0};
    Factor b{take(base.rational_parts(execution)), 0, 1};
    if (x < 0) std::swap(a.parts[0], a.parts[1]);
    if (y < 0) std::swap(b.parts[0], b.parts[1]);
    for (;;) {
        const auto order = compare(a.parts[0], b.parts[0]);
        if (!order) {
            if (compare(a.parts[1], b.parts[1]) != 0) return std::nullopt;
            auto p = take(Number::unsigned_integer(a.argument_power + b.argument_power, execution));
            auto q = take(Number::unsigned_integer(a.base_power + b.base_power, execution));
            if (x != y) p = take(p.negate(execution));
            return take(Number::divide(p, q, execution));
        }
        if (order < 0) std::swap(a, b);
        // Remove several powers at once without ever raising a factor
        // beyond the larger input. Both numerators stay greater than one.
        const auto bits = take(a.parts[0].bit_length(execution)) - 1;
        const auto count = std::max<std::size_t>(1, bits / take(b.parts[0].bit_length(execution)));
        std::optional<Number> exponent;
        if (count > 1) exponent = take(Number::unsigned_integer(count, execution));
        for (std::size_t i = 0; i < 2; ++i) {
            if (i && compare(b.parts[i], one) == 0) continue;
            auto step = take(exponent ? Number::integer_divmod(a.parts[i],
                take(Number::exact_integer_power(b.parts[i], *exponent, execution)), execution) :
                Number::integer_divmod(a.parts[i], b.parts[i], execution));
            if (!step[1].is_zero()) return std::nullopt;
            a.parts[i] = std::move(step[0]);
        }
        if (compare(a.parts[0], a.parts[1]) <= 0) return std::nullopt;
        b.argument_power += count * a.argument_power;
        b.base_power += count * a.base_power;
    }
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
        bool collected = false;
        for (;;) {
            take(execution_.step());
            try {
                auto bounds = enclose_work(value);
                const int order = compare(bounds.lo(), bounds.hi());
                if (order > 0 || (!order && (bounds.lower_open || bounds.upper_open || bounds.irrational)))
                    throw Failure{ErrorCode::Nonconvergence, "inconsistent final rounding enclosure"};
                if (!order)
                    return take(make_number(bounds.lo().approximate(precision, execution_), execution_));
                std::uint32_t lower_flags = 0, upper_flags = 0;
                auto lower = take(bounds.lo().rounding_probe(precision, lower_flags, execution_));
                auto upper = take(bounds.hi().rounding_probe(precision, upper_flags, execution_));
                constexpr auto rounding = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
                const bool same_cell = compare(lower, upper) == 0 && lower.is_negative() == upper.is_negative() &&
                    ((lower_flags ^ upper_flags) & ~rounding) == 0;
                if (same_cell) {
                    // A common rounded value certifies the digits but not INEXACT.
                    const bool excluded = bounds.irrational || !lower.is_finite() || compare(lower, bounds.lo()) < 0 ||
                        compare(lower, bounds.hi()) > 0 || (bounds.lower_open && compare(lower, bounds.lo()) == 0) ||
                        (bounds.upper_open && compare(lower, bounds.hi()) == 0);
                    if (excluded)
                        return take(make_number(Number::finish_probe(
                            std::move(lower), lower_flags | upper_flags, execution_), execution_));
                }
                // An exact identity can remain inside shrinking bounds forever.
                // Test it only once, after enclosing the original domain. Otherwise
                // keep refining: a tiny correction may still decide INEXACT.
                if (!collected && (contains_zero(bounds) || same_cell) &&
                    value.kind() >= Kind::Add && value.kind() <= Kind::Negate &&
                    !supported(value, execution_, Input::Rational)) {
                    collected = true;
                    auto &context = execution_.context();
                    auto reduced = take(semantics::detail::collect_terms(common_generators(value, execution_), context));
                    if (!detail::number(reduced)) {
                        auto simple = take(semantics::simplify(reduced, context));
                        if (simple.conditions().empty()) reduced = simple.expression();
                    }
                    if (!detail::number(reduced)) reduced = take(algebra::expand(reduced, execution_.context())).expression();
                    if (const auto *result = detail::number(reduced))
                        return take(make_number(result->approximate(precision, execution_), execution_));
                    auto candidate = take(make_number((same_cell ? lower : zero_).exact_value(down_), down_));
                    // The original denominator has already been separated from zero.
                    if (value.kind() == Kind::Divide) {
                        auto product = take(multiply(candidate, take(value.child(1)), context));
                        auto residue = take(subtract(take(value.child(0)), std::move(product), context));
                        auto expanded = take(algebra::expand(residue, context));
                        auto difference = take(semantics::detail::collect_terms(expanded.expression(), context));
                        if (const auto *n = detail::number(difference); n && n->is_zero())
                            return take(make_number(detail::number(candidate)->approximate(precision, execution_), execution_));
                    }
                    if (semantics::detail::trig_identity(reduced, candidate, down_))
                        return take(make_number(detail::number(candidate)->approximate(precision, execution_), execution_));
                }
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

    std::optional<int> sign(const Expression &value, bool refine) {
        precision_ = refine ? 16 : std::max<std::int64_t>(16, execution_.policy().precision);
        for (;;) {
            take(execution_.step());
            take(down_.decimal_context(precision_));
            try {
                const auto bounds = enclose_work(value);
                const auto lower = compare(bounds.lo(), zero_);
                const auto upper = compare(bounds.hi(), zero_);
                if (lower > 0 || (lower == 0 && (bounds.lower_open || bounds.irrational))) return 1;
                if (upper < 0 || (upper == 0 && (bounds.upper_open || bounds.irrational))) return -1;
                if (lower == 0 && upper == 0) return 0;
            } catch (const Refine &) {
                // Refine until certified endpoints determine the sign.
            }
            if (!refine) return {};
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
                    if (bounds.irrational || low < 0 || high > 0 || (low == 0 && bounds.lower_open) ||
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
    Number directed_power(const Number &base, const Number &exponent, Execution &work) {
        auto result = take(base.real_power(exponent, precision_, work));
        if (!result[1].is_zero()) throw Unsupported{};
        return take(result[0].exact_value(work));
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
        return {neg(value.hi()), Endpoint{neg(value.lo())}, value.upper_open, value.lower_open, value.irrational};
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
    Bounds logarithm(Bounds a, Bounds b) {
        const bool points = a.point() && b.point();
        if (points && compare(a.lo(), zero_) > 0 && compare(b.lo(), zero_) > 0) {
            auto exact = rational_log(a.lo(), b.lo(), one_, down_);
            if (exact) return point(std::move(*exact));
        }
        auto result = quotient(function(Function::Ln, std::move(a)), function(Function::Ln, std::move(b)));
        // Failure of the exact divisions proves irrationality for rational
        // inputs, even when the rounded value is inside the enclosure.
        result.irrational = points;
        if (!points && !variable_) {
            // A non-point input can hide an identity that interval refinement
            // alone cannot prove. Keep the request rather than guess its flags.
            auto candidate = take(result.hi().approximate(precision_ > 8 ? precision_ - 8 : 1, down_));
            if (compare(candidate, result.lo()) >= 0 && compare(candidate, result.hi()) <= 0)
                throw Unsupported{};
        }
        return result;
    }
    std::optional<Bounds> log_quotient(const Expression &lhs, const Expression &rhs) {
        const auto term = [&](const Expression &value, const Number *&scale) -> const Expression & {
            if (value.kind() == Kind::Negate) {
                scale = &minus_one_;
                return compound(*ExpressionAccess::get(value))->children[0];
            }
            if (value.kind() == Kind::Multiply) {
                const auto &children = compound(*ExpressionAccess::get(value))->children;
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto *factor = detail::number(children[i]);
                    if (factor && factor->is_finite() && !factor->is_approximate()) {
                        scale = factor;
                        return children[1 - i];
                    }
                }
            }
            return value;
        };
        const Number *a = nullptr, *b = nullptr;
        const auto &left = term(lhs, a);
        const auto target = left.function();
        if (target != Function::Ln && target != Function::Log10 && target != Function::Log)
            return std::nullopt;
        const auto &right = term(rhs, b);
        if (target != right.function()) return std::nullopt;
        if (target == Function::Log) {
            const auto base = take(left.child(1));
            if (!take(structural_equal(base, take(right.child(1)), down_))) return std::nullopt;
            auto shared = enclose(base);
            if (!shared.point() || compare(shared.lo(), zero_) <= 0)
                nonzero(function(Function::Ln, std::move(shared)));
            else if (compare(shared.lo(), one_) == 0)
                throw Failure{ErrorCode::Domain, "unit logarithm base"};
        }
        auto result = logarithm(enclose(take(left.child(0))), enclose(take(right.child(0))));
        const bool irrational = result.irrational && (!a || !a->is_zero());
        if (a) result = product(constant(*a), std::move(result));
        if (b) result = quotient(std::move(result), constant(*b));
        result.irrational = irrational;
        return result;
    }
    Bounds integer_power(Bounds base, const Number &exponent) {
        if (exponent.is_zero()) { nonzero(base); return constant(one_); }
        if (exponent.is_negative()) {
            nonzero(base);
            const auto positive = neg(exponent);
            return quotient(constant(one_), integer_power(std::move(base), positive));
        }
        if (exponent.is_exact_one()) return base;
        if (base.point()) {
            // A reduced fraction stays reduced. Bound the width of each
            // coefficient before asking the exact kernel to expand it.
            const auto n = exponent.small_unsigned();
            const auto digits = static_cast<std::uint64_t>(precision_);
            if (n && *n <= digits) {
                const auto parts = NumberNumericAccess::lower(base.lo(), precision_, down_);
                if (lmmc_decimal_digits(parts.numerator.get()) <= digits / *n &&
                    (!parts.denominator || lmmc_decimal_digits(parts.denominator.get()) <= digits / *n))
                    return point(take(Number::exact_integer_power(base.lo(), exponent, down_)));
            }
            auto lower = directed_power(base.lo(), exponent, down_);
            auto upper = directed_power(base.lo(), exponent, up_);
            if (!compare(lower, upper)) return point(std::move(lower));
            return interval(std::move(lower), std::move(upper), true, true);
        }
        const bool odd = take(exponent.trailing_zeros(down_)) == 0;
        if (odd || !base.lo().is_negative())
            return interval(directed_power(base.lo(), exponent, down_), directed_power(base.hi(), exponent, up_),
                base.lower_open, base.upper_open);
        if (base.hi().is_negative())
            return interval(directed_power(base.hi(), exponent, down_), directed_power(base.lo(), exponent, up_),
                base.upper_open, base.lower_open);
        auto magnitude = neg(base.lo());
        const auto &maximum = compare(magnitude, base.hi()) > 0 ? magnitude : base.hi();
        return {&zero_, Endpoint{directed_power(maximum, exponent, up_)}};
    }
    Bounds bessel_j(const Bounds &order, const Bounds &argument) {
        if (!order.point() || !order.lo().is_integer()) throw Unsupported{};
        const auto &x = argument.lo();
        const auto widen = [&](Bounds bounds) {
            if (argument.point()) return bounds;
            // The integer-order integral representation gives |J_n'(x)| <= 1 on R.
            const auto width = sub(argument.hi(), x);
            return interval(sub(bounds.lo(), width), add(bounds.hi(), width));
        };
        if (x.is_zero()) return widen(constant(order.lo().is_zero() ? one_ : zero_));

        const auto absolute = take(make_number(order.lo().is_negative() ?
            order.lo().negate(down_) : order.lo().exact_integer(down_), down_));
        const auto &n = *detail::number(absolute);
        const auto half = div(x, add(one_, one_));
        const auto square = mul(half, half);
        auto term = take(Number::integer(1, down_));
        if (!n.is_zero()) {
            const auto factorial = take(numbers::factorial(absolute, execution_.context()));
            term = div(take(Number::exact_integer_power(half, n, down_)), *detail::number(factorial));
            if (order.lo().is_negative() && !take(n.trailing_zeros(down_))) term = neg(term);
        }
        auto sum = take(term.exact_value(down_));
        auto k = take(Number::integer(1, down_));
        for (;;) {
            take(execution_.step());
            const auto divisor = mul(k, add(n, k));
            term = neg(div(mul(term, square), divisor));
            auto next = add(sum, term);
            // DLMF 10.2.2. Once the absolute ratio falls below one it decreases
            // strictly, so the exact consecutive sums enclose the answer.
            if (compare(square, divisor) < 0 &&
                !compare(take(sum.approximate(precision_, down_)), take(next.approximate(precision_, down_)))) {
                if (term.is_negative()) std::swap(sum, next);
                return widen(interval(std::move(sum), std::move(next), true, true));
            }
            sum = std::move(next);
            k = add(k, one_);
        }
    }
    Bounds function(Function function, Bounds argument) {
        switch (function) {
        case Function::Arg:
            if (contains_zero(argument)) {
                if (variable_) throw Unsupported{};
                if (!argument.point()) throw Refine{};
            }
            break;
        case Function::Zeta:
            if (!argument.point() && compare(argument.lo(), one_) <= 0 &&
                (argument.lo().is_negative() || compare(argument.hi(), one_) >= 0)) throw Unsupported{};
            break;
        case Function::EllipticE: case Function::EllipticK:
            if (compare(argument.hi(), one_) > 0) throw Unsupported{};
            break;
        case Function::E1: case Function::Ci:
            if (argument.hi().is_negative()) throw Unsupported{};
            if (argument.lo().is_negative() || argument.lo().is_zero()) throw Refine{};
            break;
        case Function::Li:
            if (argument.hi().is_negative()) throw Unsupported{};
            if (argument.lo().is_negative() || argument.lo().is_zero() ||
                (compare(argument.lo(), one_) <= 0 && compare(argument.hi(), one_) >= 0)) throw Refine{};
            break;
        case Function::Ei:
            if (contains_zero(argument)) throw Refine{};
            break;
        case Function::Si:
            break;
        case Function::Beta: case Function::Atan2: case Function::Log:
        case Function::Factorial: case Function::Binomial: case Function::BesselJ:
        case Function::Rising: case Function::Falling:
        case Function::EllipticF: case Function::EllipticEIncomplete: case Function::EllipticPi: case Function::JacobiP:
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
            if (compare(lower, upper) != 0) throw Refine{};
            return point(std::move(lower));
        }
        case Function::Gamma: case Function::LogGamma: case Function::Digamma:
            if (function != Function::LogGamma && argument.point()) break;
            if (function == Function::Digamma && argument.hi().is_negative() && !argument.hi().is_zero()) {
                // psi'(x) = sum (x+k)^-2 > 0 on each interval between poles.
                const auto next = take(argument.lo().integer_image(Function::Ceil, down_));
                if (compare(next, argument.hi()) <= 0) throw Refine{};
                break;
            }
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
                const bool lower_branch = function == Function::LambertWMinusOne;
                auto lower = (lower_branch ? argument.hi() : argument.lo()).evaluate(function, precision_, down_);
                if (!lower && lower.error().code == ErrorCode::Domain) throw Unsupported{};
                if (!lower) throw lower.error();
                auto upper = (lower_branch ? argument.lo() : argument.hi()).evaluate(function, precision_, up_);
                if (!upper && upper.error().code == ErrorCode::Domain) throw Unsupported{};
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
        const bool bounded_slope = function == Function::Sin || function == Function::Cos ||
            function == Function::Si || function == Function::Ci;
        const bool decreasing = function == Function::Acos || function == Function::Erfc ||
            function == Function::Zeta || function == Function::EllipticE ||
            function == Function::E1 || (function == Function::Ei && argument.hi().is_negative()) ||
            (function == Function::Li && compare(argument.hi(), one_) < 0) ||
            ((function == Function::Gamma || function == Function::LogGamma) && compare(argument.hi(), one_) <= 0) ||
            (function == Function::Cosh && argument.hi().is_negative());
        auto lower = take((decreasing ? argument.hi() : argument.lo()).evaluate(function, precision_, down_));
        auto upper = take((bounded_slope || decreasing ? argument.lo() : argument.hi()).evaluate(function, precision_, up_));
        lower = take(lower.exact_value(down_));
        upper = take(upper.exact_value(up_));
        if (bounded_slope && !argument.point()) {
            // |Si'| <= 1, |Ci'| <= 1/x for x > 0.
            auto width = sub(argument.hi(), argument.lo());
            if (function == Function::Ci) width = div(width, argument.lo());
            lower = sub(lower, width);
            upper = add(upper, width);
            if (function == Function::Si || function == Function::Ci)
                return interval(std::move(lower), std::move(upper));
            Endpoint a = compare(lower, minus_one_) < 0 ? Endpoint{&minus_one_} : Endpoint{std::move(lower)};
            Endpoint b = compare(upper, one_) > 0 ? Endpoint{&one_} : Endpoint{std::move(upper)};
            // On [-1,1], cos can attain its upper bound 1 only at zero.
            const bool upper_open = function == Function::Cos && !contains_zero(argument) &&
                compare(argument.lo(), minus_one_) >= 0 && compare(argument.hi(), one_) <= 0 &&
                compare(number(b), one_) == 0;
            return {std::move(a), std::move(b), false, upper_open};
        }
        // At one exact argument, distinct directed results exclude both
        // endpoints. This matters when sin(x) rounds back to tiny x.
        if (argument.point()) {
            if (compare(lower, upper) == 0) return point(std::move(lower));
            return interval(std::move(lower), std::move(upper), true, true);
        }
        if ((function == Function::Cosh || function == Function::Exp) && !contains_zero(argument)) {
            const bool lower_open = compare(lower, one_) == 0;
            const bool upper_open = compare(upper, one_) == 0;
            return interval(std::move(lower), std::move(upper), lower_open, upper_open);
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
        if (base.point() && exponent.point())
            return interval(directed_power(base.lo(), exponent.lo(), down_),
                directed_power(base.lo(), exponent.lo(), up_));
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
        if (kind == Kind::Piecewise) {
            if (variable_) throw Unsupported{};
            return enclose(selected_branch(value, execution_));
        }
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
                    result.irrational = false;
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
            if (target == Function::Log)
                return logarithm(enclose(take(value.child(0))), enclose(take(value.child(1))));
            if (target == Function::EllipticF || target == Function::EllipticEIncomplete ||
                target == Function::EllipticPi) {
                auto phi = enclose(take(value.child(value.child_count() - 2)));
                auto m = enclose(take(value.child(value.child_count() - 1)));
                auto n = target == Function::EllipticPi ? enclose(take(value.child(0))) : constant(zero_);
                auto bounds = take(enclose_elliptic(target, phi.lo(), phi.hi(), m.lo(), m.hi(),
                    n.lo(), n.hi(), precision_, down_, up_));
                if (!bounds) throw Unsupported{};
                return interval(std::move((*bounds)[0]), std::move((*bounds)[1]));
            }
            if (target == Function::BesselJ)
                return bessel_j(enclose(take(value.child(0))), enclose(take(value.child(1))));
            if (target == Function::Atan2 ||
                (target == Function::Arg && take(value.child(0)).kind() == Kind::Complex)) {
                const bool polar = target == Function::Arg;
                const auto &pair = polar ? take(value.child(0)) : value;
                auto y = enclose(take(pair.child(polar ? 1 : 0)));
                auto x = enclose(take(pair.child(polar ? 0 : 1)));
                if ((!x.point() || !y.point()) && contains_zero(y) &&
                    (contains_zero(x) || (x.lo().is_negative() && !y.point()))) throw Refine{};
                // Off the cut, the gradient in (x,y) is (-y,x)/(x²+y²).
                const auto &xl = y.lo().is_negative() ? x.lo() : x.hi();
                const auto &xh = y.hi().is_negative() ? x.hi() : x.lo();
                auto lower = take(Number::evaluate_binary(Function::Atan2, xl.is_negative() ? y.hi() : y.lo(), xl, precision_, down_));
                auto upper = take(Number::evaluate_binary(Function::Atan2, xh.is_negative() ? y.lo() : y.hi(), xh, precision_, up_));
                return interval(take(lower.exact_value(down_)), take(upper.exact_value(up_)));
            }
            if (target == Function::Beta) {
                auto a = enclose(take(value.child(0))), b = enclose(take(value.child(1)));
                if (a.hi().is_negative() || a.hi().is_zero() || b.hi().is_negative() || b.hi().is_zero())
                    throw Unsupported{};
                if (a.lo().is_negative() || a.lo().is_zero() || b.lo().is_negative() || b.lo().is_zero())
                    throw Refine{};
                auto lower = take(Number::evaluate_binary(target, a.hi(), b.hi(), precision_, down_));
                auto upper = take(Number::evaluate_binary(target, a.lo(), b.lo(), precision_, up_));
                return interval(take(lower.exact_value(down_)), take(upper.exact_value(up_)));
            }
            if (value.child_count() != 1) throw Unsupported{};
            const auto argument = take(value.child(0));
            if (numeric_projection(target, argument, execution_)) {
                // Project the directed complex evaluations, not the input:
                // replacing an explicit signed zero by a real loses the bank.
                const auto &inputs = compound(*ExpressionAccess::get(argument))->children;
                const auto endpoint = [&](Execution &work) {
                    auto image = take(evaluate_call(*argument.function(), inputs, precision_, work));
                    auto parts = take(numeric_parts(image, work));
                    if (!parts.real) throw Unsupported{};
                    if (target == Function::RealPart) return take(parts.real->exact_value(work));
                    return parts.imaginary ? take(parts.imaginary->exact_value(work)) : take(Number::integer(0, work));
                };
                auto lower = endpoint(down_), upper = endpoint(up_);
                if (!compare(lower, upper)) return point(std::move(lower));
                return interval(std::move(lower), std::move(upper), true, true);
            }
            if (const auto *input = detail::number(argument); input && !input->is_finite())
                return function(*value.function(), constant(*input));
            return function(*value.function(), enclose(argument));
        }
        if (kind == ExpressionKind::Negate) return negative(enclose(take(value.child(0))));
        if (kind != ExpressionKind::Add && kind != ExpressionKind::Subtract && kind != ExpressionKind::Multiply &&
            kind != ExpressionKind::Divide && kind != ExpressionKind::Power) throw Unsupported{};
        const auto lhs = take(value.child(0)), rhs = take(value.child(1));
        if (kind == ExpressionKind::Divide) {
            auto result = log_quotient(lhs, rhs);
            if (result) return std::move(*result);
        }
        auto left = enclose(lhs);
        if ((kind == Kind::Subtract || kind == Kind::Divide) && same_structure(lhs, rhs)) {
            if (kind == Kind::Subtract) return constant(zero_);
            nonzero(left);
            return constant(one_);
        }
        auto right = enclose(rhs);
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

Outcome<std::optional<Expression>> exact_log_image(
    const Expression &argument, const Expression *base, Execution &execution) {
    const auto positive = [](const Number *n) {
        return n && n->is_finite() && !n->is_approximate() && !n->is_negative() && !n->is_zero();
    };
    const auto *x = detail::number(argument), *b = base ? detail::number(*base) : nullptr;
    if (!positive(x) || (base && !positive(b))) return std::optional<Expression>{};
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            const auto one = take(Number::integer(1, execution));
            auto result = b ? rational_log(*x, *b, one, execution) :
                rational_log(*x, take(Number::integer(10, execution)), one, execution);
            if (!result) return std::optional<Expression>{};
            return std::optional<Expression>{take(make_number(std::move(*result), execution))};
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::optional<Expression>> round_closed_real(
    const Expression &value, std::int64_t precision, Execution &execution, bool rational_only) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            if (!supported(value, execution, rational_only ? Input::Rational : Input::Real))
                return std::optional<Expression>{};
            return Enclosure(execution).round(value, precision);
        }
        catch (const Unsupported &) { return std::optional<Expression>{}; }
        catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::optional<Expression>> round_closed_complex(
    const Expression &value, std::int64_t precision, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            if (ExpressionAccess::get(value)->has_symbol || !supported(value, execution, Input::Complex))
                return std::optional<Expression>{};
            if (value.function() == Function::Ln && take(value.child(0)).function() == Function::Exp) {
                const auto z = take(take(value.child(0)).child(0));
                if (z.kind() == Kind::Complex) {
                    // Principal logarithm: reduce the phase to (-pi, pi].
                    auto &ctx = execution.context();
                    const auto pi = take(apply(Function::Acos, take(integer(-1, ctx)), ctx));
                    const auto turn = take(add(pi, pi, ctx));
                    const auto y = take(z.child(1));
                    const auto turns = take(apply(Function::Ceil, take(divide(take(subtract(y, pi, ctx)), turn, ctx)), ctx));
                    auto angle = take(subtract(y, take(multiply(turn, turns, ctx)), ctx));
                    auto result = take(complex(take(z.child(0)), std::move(angle), ctx));
                    return std::optional<Expression>{take(round_result(std::move(result), precision, execution))};
                }
            }
            auto form = cartesian(value, execution);
            if (!form) return std::optional<Expression>{};
            Enclosure enclosure(execution);
            if (supported(*form, execution)) return enclosure.round(*form, precision);
            const auto component = [&](Function target, std::size_t index) {
                if (form->kind() == Kind::Complex) return take(form->child(index));
                return simplified(take(apply(target, *form, execution.context())), execution);
            };
            auto re = component(Function::RealPart, 0), im = component(Function::ImagPart, 1);
            if (!supported(re, execution) || !supported(im, execution)) throw Unsupported{};
            auto real = enclosure.round(re, precision);
            auto imaginary = enclosure.round(im, precision);
            return std::optional<Expression>{take(complex(std::move(*real), std::move(*imaginary), execution.context()))};
        } catch (const Unsupported &) {
            return std::optional<Expression>{};
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::optional<int>> enclose_closed_real_sign(const Expression &value, Execution &execution, bool refine) {
    return guarded([&]() -> Outcome<std::optional<int>> {
        try {
            if (ExpressionAccess::get(value)->has_symbol || !supported(value, execution)) return std::optional<int>{};
            return Enclosure(execution).sign(value, refine);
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
            if (supported(input, execution, Input::Complex)) return Enclosure(execution).binary64(input);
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
