#include "core/expression_internal.hpp"
#include "semantics/internal.hpp"
#include "semantics/real_order.hpp"

namespace lmcas::detail {
namespace {
template<class T> T take(Outcome<T> value) {
    if (!value) throw value.error();
    return std::move(value).value();
}
void take(Outcome<void> value) { if (!value) throw value.error(); }

// Reflect a rational multiple of pi/2 into the first quadrant.
struct ReferenceAngle {
    Number numerator, denominator, half_turn;
    bool negative_sine, negative_cosine;
};

ReferenceAngle reference_angle(const Number &multiple, Execution &execution) {
    auto parts = take(multiple.rational_parts(execution));
    auto half = take(Number::add(parts[1], parts[1], execution));
    const auto period = take(Number::add(half, half, execution));
    auto division = take(Number::integer_divmod(parts[0], period, execution));
    auto r = std::move(division[1]);
    if (r.is_negative()) r = take(Number::add(r, period, execution));
    const bool negative_sine = take(r.compare(half, execution)) > 0;
    if (negative_sine) r = take(Number::subtract(period, r, execution));
    const bool negative_cosine = take(r.compare(parts[1], execution)) > 0;
    if (negative_cosine) r = take(Number::subtract(half, r, execution));
    return {std::move(r), std::move(parts[1]), std::move(half), negative_sine, negative_cosine};
}

std::optional<Number> inverse_half_pi_multiple(Function function, const Expression &argument,
    Execution &execution) {
    if (argument.precision()) return {};
    const auto *value = number(argument);
    if (!value) {
        const auto *node = ExpressionAccess::get(argument);
        if (node->has_quantity || node->has_approximation || !(argument.shape() == Shape{}) ||
            (function != Function::Asin && function != Function::Acos && function != Function::Atan))
            return {};
        if ((function == Function::Asin && argument.function() == Function::Sin) ||
            (function == Function::Acos && argument.function() == Function::Cos) ||
            (function == Function::Atan && argument.function() == Function::Tan)) {
            auto multiple = half_pi_multiple(take(argument.child(0)), execution);
            if (!multiple) return {};
            auto [r, denominator, half, negative_sine, negative_cosine] = reference_angle(*multiple, execution);
            if (function == Function::Atan && take(r.compare(denominator, execution)) == 0) return {};
            if (function == Function::Acos) {
                if (negative_cosine) r = take(Number::subtract(half, r, execution));
            } else if (negative_sine != (function == Function::Atan && negative_cosine)) {
                r = take(r.negate(execution));
            }
            return take(Number::divide(r, denominator, execution));
        }
        const auto square = take(binary(Kind::Multiply, argument, argument, execution));
        const auto normalized = take(normalize_real_value(square, execution));
        if (!normalized) return {};
        const auto *squared = number(*normalized);
        if (!squared) return {};
        const auto matches = [&](std::int64_t scale, std::int64_t target) {
            const auto scaled = take(Number::multiply(*squared, take(Number::integer(scale, execution)), execution));
            return take(scaled.compare(take(Number::integer(target, execution)), execution)) == 0;
        };
        std::int64_t numerator = 0, denominator = 1;
        // These are the inverse images of the exact forward sixth, quarter and third angles.
        if (function == Function::Atan) {
            if (matches(1, 3)) { numerator = 2; denominator = 3; }
            else if (matches(3, 1)) { numerator = 1; denominator = 3; }
        } else {
            if (matches(2, 1)) { numerator = 1; denominator = 2; }
            else if (matches(4, 3)) { numerator = 2; denominator = 3; }
        }
        if (numerator == 0) return {};
        const auto sign = take(certify_real_sign(argument, execution));
        if (!sign || *sign == 0) return {};
        auto multiple = take(Number::divide(take(Number::integer(numerator * *sign, execution)),
            take(Number::integer(denominator, execution)), execution));
        if (function == Function::Acos)
            multiple = take(Number::subtract(take(Number::integer(1, execution)), multiple, execution));
        return multiple;
    }
    if (value->is_approximate()) return {};
    if (function == Function::Atan || function == Function::Si) {
        if (!value->is_finite())
            return take(Number::integer(value->is_negative() ? -1 : 1, execution));
        if (function == Function::Si) return {};
    } else if (!value->is_finite()) return {};
    if (value->is_zero())
        return take(Number::integer(function == Function::Acos ? 1 : 0, execution));
    auto unit = take(Number::integer(value->is_negative() ? -1 : 1, execution));
    if (function == Function::Asin || function == Function::Acos) {
        const auto twice = take(Number::multiply(*value, take(Number::integer(2, execution)), execution));
        if (take(twice.compare(unit, execution)) == 0) {
            const auto numerator = function == Function::Asin ? std::move(unit) :
                take(Number::integer(value->is_negative() ? 4 : 2, execution));
            return take(Number::divide(numerator, take(Number::integer(3, execution)), execution));
        }
    }
    if (take(value->compare(unit, execution)) != 0) return {};
    if (function == Function::Acos)
        return take(Number::integer(value->is_negative() ? 2 : 0, execution));
    if (function == Function::Asin) return unit;
    return take(Number::divide(unit, take(Number::integer(2, execution)), execution));
}
} // namespace

std::optional<Number> half_pi_multiple(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (value.precision() != 0) return {};
    if (const auto *n = number(value)) {
        if (n->is_zero()) return take(Number::integer(0, execution));
        return {};
    }
    if (value.function() == Function::Acos || value.function() == Function::Asin ||
        value.function() == Function::Atan || value.function() == Function::Si)
        return inverse_half_pi_multiple(*value.function(), take(value.child(0)), execution);
    if (value.kind() == Kind::Negate) {
        auto factor = half_pi_multiple(take(value.child(0)), execution);
        if (factor) return take(factor->negate(execution));
        return {};
    }
    if (value.kind() != Kind::Add && value.kind() != Kind::Subtract &&
        value.kind() != Kind::Multiply && value.kind() != Kind::Divide) return {};
    const auto left = take(value.child(0)), right = take(value.child(1));
    if (value.kind() == Kind::Multiply) {
        const auto *scalar = number(left);
        const auto *angle = &right;
        if (!scalar) { scalar = number(right); angle = &left; }
        if (!scalar || !scalar->is_finite()) return {};
        auto factor = half_pi_multiple(*angle, execution);
        if (factor) return take(Number::multiply(*scalar, *factor, execution));
        return {};
    }
    if (value.kind() == Kind::Divide) {
        const auto *divisor = number(right);
        if (!divisor || !divisor->is_finite() || divisor->is_zero()) return {};
        auto factor = half_pi_multiple(left, execution);
        if (factor) return take(Number::divide(*factor, *divisor, execution));
        return {};
    }
    auto a = half_pi_multiple(left, execution);
    if (!a) return {};
    auto b = half_pi_multiple(right, execution);
    if (!b) return {};
    return take(value.kind() == Kind::Add ? Number::add(*a, *b, execution) :
                                          Number::subtract(*a, *b, execution));
}
namespace {

std::optional<Expression> pi_coefficient(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (value.precision()) return {};
    if (value.kind() == Kind::Call || value.kind() == Kind::Number) {
        auto half = half_pi_multiple(value, execution);
        if (!half) return {};
        return take(make_number(Number::divide(*half, take(Number::integer(2, execution)), execution), execution));
    }
    if (value.kind() == Kind::Negate) {
        auto coefficient = pi_coefficient(take(value.child(0)), execution);
        if (coefficient) return take(unary(Kind::Negate, std::move(*coefficient), 0, execution));
        return {};
    }
    if (value.kind() != Kind::Add && value.kind() != Kind::Subtract &&
        value.kind() != Kind::Multiply && value.kind() != Kind::Divide) return {};
    const auto left = take(value.child(0)), right = take(value.child(1));
    auto a = pi_coefficient(left, execution);
    if (value.kind() == Kind::Multiply) {
        if (a) return take(binary(Kind::Multiply, std::move(*a), right, execution));
        auto b = pi_coefficient(right, execution);
        if (b) return take(binary(Kind::Multiply, left, std::move(*b), execution));
        return {};
    }
    if (!a) return {};
    if (value.kind() == Kind::Divide)
        return take(binary(Kind::Divide, std::move(*a), right, execution));
    auto b = pi_coefficient(right, execution);
    if (!b) return {};
    return take(binary(value.kind(), std::move(*a), std::move(*b), execution));
}

std::optional<Number> additive_constant(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (const auto *n = number(value); n && n->is_finite() && !n->is_approximate())
        return take(n->exact_value(execution));
    if (value.kind() == Kind::Negate) {
        auto constant = additive_constant(take(value.child(0)), execution);
        if (constant) return take(constant->negate(execution));
        return {};
    }
    if (value.kind() != Kind::Add && value.kind() != Kind::Subtract) return {};
    auto a = additive_constant(take(value.child(0)), execution);
    auto b = additive_constant(take(value.child(1)), execution);
    if (!b) return a;
    if (!a) return value.kind() == Kind::Add ? std::move(b) :
        std::optional<Number>(take(b->negate(execution)));
    return take(value.kind() == Kind::Add ? Number::add(*a, *b, execution) :
                                          Number::subtract(*a, *b, execution));
}

CircularImage periodic_pi_image(Function function, const Expression &argument, Execution &execution) {
    auto coefficient = pi_coefficient(argument, execution);
    if (!coefficient) return {};
    auto &context = execution.context();
    const auto normalize = [&](const Expression &value) -> std::optional<Expression> {
        auto normalized = take(semantics::detail::polynomial_normal_form(value, context));
        for (const auto &condition : normalized.conditions()) {
            const auto proof = take(semantics::query(condition, context));
            if (!proof.conditions().empty() || proof.verdict() != semantics::Verdict::Proven)
                return {};
        }
        return normalized.expression();
    };
    auto normalized = normalize(*coefficient);
    if (!normalized) return {};
    auto constant = additive_constant(*normalized, execution);
    if (!constant) constant = take(Number::integer(0, execution));
    const auto offset = take(make_number(std::move(*constant), execution));
    const auto shift = take(binary(Kind::Subtract, *normalized, offset, execution));
    const auto period = take(make_number(Number::integer(
        function == Function::Tan || function == Function::Cot ? 1 : 2, execution), execution));
    auto turns = normalize(take(binary(Kind::Divide, shift, period, execution)));
    if (turns) {
        const auto integer = take(semantics::query(*turns, semantics::Property::Integer, context));
        if (integer.verdict() == semantics::Verdict::Proven && integer.conditions().empty()) {
            const auto minus_one = take(make_number(Number::integer(-1, execution), execution));
            const auto pi = take(make_call(Function::Acos, {minus_one}, execution));
            const auto phase = take(binary(Kind::Multiply, offset, pi, execution));
            auto image = take(circular_image(function, phase, execution));
            if (!image.value && !image.pole)
                image.value = take(make_call(function, {phase}, execution));
            return image;
        }
    }
    const auto integer = take(semantics::query(*normalized, semantics::Property::Integer, context));
    if (integer.verdict() != semantics::Verdict::Proven || !integer.conditions().empty()) return {};
    if (function == Function::Cot || function == Function::Csc) return CircularImage{{}, {}, true};
    if (function == Function::Sin || function == Function::Tan)
        return CircularImage{take(make_number(Number::integer(0, execution), execution)), 0, false};
    return CircularImage{take(binary(Kind::Power,
        take(make_number(Number::integer(-1, execution), execution)), *normalized, execution)), {}, false};
}
} // namespace

Outcome<CircularImage> circular_image(Function function, const Expression &argument, Execution &execution) {
    return guarded([&]() -> Outcome<CircularImage> {
        try {
            const auto *numeric = detail::number(argument);
            if (function == Function::Asin || function == Function::Atan ||
                (function == Function::Acos && (!numeric || numeric->is_zero() || !numeric->is_integer()))) {
                const auto multiple = inverse_half_pi_multiple(function, argument, execution);
                if (!multiple) return CircularImage{};
                if (multiple->is_zero())
                    return CircularImage{numeric ? argument : take(make_number(Number::integer(0, execution), execution)), 0, false};
                const auto pi = take(make_call(Function::Acos,
                    {take(make_number(Number::integer(-1, execution), execution))}, execution));
                auto coefficient = take(Number::divide(*multiple, take(Number::integer(2, execution)), execution));
                auto value = take(binary(Kind::Multiply,
                    take(make_number(std::move(coefficient), execution)), pi, execution));
                return CircularImage{std::move(value), multiple->is_negative() ? -1 : 1, false};
            }
            if (function != Function::Sin && function != Function::Cos && function != Function::Tan &&
                function != Function::Cot && function != Function::Sec && function != Function::Csc)
                return CircularImage{};
            auto multiple = half_pi_multiple(argument, execution);
            if (!multiple) return periodic_pi_image(function, argument, execution);
            if (const auto *n = number(argument); n && !n->is_approximate() && n->is_zero() &&
                (function == Function::Sin || function == Function::Tan))
                return CircularImage{argument, 0, false};
            const auto [r, denominator, half, negative_sine, negative_cosine] = reference_angle(*multiple, execution);
            const bool sine_zero = r.is_zero();
            const bool cosine_zero = take(r.compare(denominator, execution)) == 0;
            const int sine_sign = sine_zero ? 0 : negative_sine ? -1 : 1;
            const int cosine_sign = cosine_zero ? 0 : negative_cosine ? -1 : 1;
            CircularImage result;
            if (((function == Function::Tan || function == Function::Sec) && cosine_zero) ||
                ((function == Function::Cot || function == Function::Csc) && sine_zero)) {
                result.pole = true;
                return result;
            }
            result.sign = function == Function::Sin || function == Function::Csc ? sine_sign :
                function == Function::Cos || function == Function::Sec ? cosine_sign : sine_sign * cosine_sign;
            auto twice = take(Number::add(r, r, execution));
            const bool quarter = take(twice.compare(denominator, execution)) == 0;
            auto thrice = take(Number::add(twice, r, execution));
            const bool sixth = take(thrice.compare(denominator, execution)) == 0;
            const bool third = take(thrice.compare(half, execution)) == 0;
            if (!sine_zero && !cosine_zero && !quarter && !sixth && !third) return result;
            const auto integer = [&](std::int64_t n) { return take(make_number(Number::integer(n, execution), execution)); };
            if (quarter && (function == Function::Tan || function == Function::Cot)) {
                result.value = integer(*result.sign);
                return result;
            }
            const auto component = [&](bool sine) {
                if (sine_zero) return integer(sine ? 0 : 1);
                if (cosine_zero) return integer(sine ? 1 : 0);
                if ((sixth && sine) || (third && !sine))
                    return take(binary(Kind::Divide, integer(1), integer(2), execution));
                auto root = take(make_call(Function::Sqrt, {integer(quarter ? 2 : 3)}, execution));
                return take(binary(Kind::Divide, std::move(root), integer(2), execution));
            };
            Expression value = function == Function::Sin ? component(true) :
                function == Function::Cos ? component(false) :
                function == Function::Tan ? take(binary(Kind::Divide, component(true), component(false), execution)) :
                function == Function::Cot ? take(binary(Kind::Divide, component(false), component(true), execution)) :
                take(binary(Kind::Divide, integer(1), component(function == Function::Csc), execution));
            if (*result.sign < 0) value = take(unary(Kind::Negate, std::move(value), 0, execution));
            result.value = std::move(value);
            return result;
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<std::optional<Number>> circular_angle_combination(
    Kind kind, const Expression &left, const Expression &right, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Number>> {
        try {
            auto a = half_pi_multiple(left, execution);
            if (!a) return std::optional<Number>{};
            auto b = half_pi_multiple(right, execution);
            if (!b) return std::optional<Number>{};
            return std::optional<Number>(take(kind == Kind::Subtract ?
                Number::subtract(*a, *b, execution) : Number::add(*a, *b, execution)));
        } catch (const Failure &failure) {
            return failure;
        }
    });
}


Outcome<std::optional<Expression>> circular_product(
    const Expression &left, const Expression &right, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            take(execution.step());
            const auto a_function = left.function(), b_function = right.function();
            if (left.precision() || right.precision() ||
                (a_function != Function::Sin && a_function != Function::Cos) ||
                (b_function != Function::Sin && b_function != Function::Cos))
                return std::optional<Expression>{};
            const auto a = take(left.child(0)), b = take(right.child(0));
            const bool a_sin = a_function == Function::Sin, b_sin = b_function == Function::Sin;
            const auto sum = take(binary(Kind::Add, a, b, execution));
            const auto difference = take(binary(Kind::Subtract, a, b, execution));
            const auto function = a_sin == b_sin ? Function::Cos : Function::Sin;
            const auto plus = take(make_call(function, {sum}, execution));
            const auto minus = take(make_call(function, {difference}, execution));
            const auto numerator = a_sin && b_sin ? take(binary(Kind::Subtract, minus, plus, execution)) :
                !a_sin && b_sin ? take(binary(Kind::Subtract, plus, minus, execution)) :
                take(binary(Kind::Add, plus, minus, execution));
            const auto two = take(make_number(Number::integer(2, execution), execution));
            return std::optional<Expression>{take(binary(Kind::Divide, numerator, two, execution))};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace lmcas::detail
