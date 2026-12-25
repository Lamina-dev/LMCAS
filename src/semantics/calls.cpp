#include "reasoning.hpp"
#include <lmcas/algebra.hpp>
#include "numeric/rounding_internal.hpp"

namespace lmcas::semantics::detail {

std::optional<Expression> Reasoning::shifted_ratio(const Expression &a, const Expression &b,
    bool formal, std::vector<Condition> &conditions) {
    const auto recurrent = [](const Expression &value) {
        const auto f = value.kind() == Kind::Power ? take(value.child(0)).function() : value.function();
        return f == Function::Gamma || f == Function::Factorial || f == Function::Binomial ||
            f == Function::Rising || f == Function::Falling;
    };
    if ((a.kind() != Kind::Multiply && !recurrent(a)) || (b.kind() != Kind::Multiply && !recurrent(b))) return {};
    if (a.kind() == Kind::Multiply || b.kind() == Kind::Multiply) {
        if ((infer(a).values | infer(b).values) & infinite) return {};
        std::optional<Expression> top, bottom;
        const auto match = [&](auto &self, const Expression &x, const Expression &y) -> std::optional<Expression> {
            Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            take(execution_.step());
            const bool split_top = x.kind() == Kind::Multiply;
            if (!split_top && !recurrent(x)) return {};
            if (!split_top && y.kind() != Kind::Multiply) return shifted_ratio(x, y, formal, conditions);
            const auto &product = split_top ? x : y;
            for (std::size_t i = 0; i < 2; ++i) {
                const auto factor = take(product.child(i));
                auto ratio = split_top ? self(self, factor, y) : self(self, x, factor);
                if (!ratio) continue;
                auto &rest = split_top ? top : bottom;
                rest = numerator_product(take(product.child(1 - i)), rest);
                return ratio;
            }
            return {};
        };
        auto ratio = match(match, a, b);
        if (!ratio) return {};
        if (bottom) {
            if (!top) top = take(integer(1, context()));
            top = take(divide(std::move(*top), std::move(*bottom), context()));
        }
        return rewrite(numerator_product(std::move(*ratio), top), formal, conditions);
    }
    if (a.kind() == Kind::Power && b.kind() == Kind::Power) {
        const auto exponent = take(a.child(1));
        const auto x = take(a.child(0)), y = take(b.child(0));
        if (x.function() && x.function() == y.function() && same(exponent, take(b.child(1))) &&
            is(exponent, Property::PositiveInteger))
            if (auto ratio = shifted_ratio(x, y, formal, conditions))
                return take(power(std::move(*ratio), exponent, context()));
        return {};
    }
    const auto function = a.function();
    if (!function || function != b.function()) return {};
    const auto left = take(a.child(0)), right = take(b.child(0));
    const bool gamma = function == Function::Gamma;
    if (gamma && scale_coefficient(left) && scale_coefficient(right))
        return take(lmcas::detail::gamma_ratio(a, b, execution_));
    if (!formal && !is(a, Property::Finite) && !is(b, Property::Finite)) return {};
    const auto offset = [&](const Expression &x, const Expression &y) -> const Number * {
        const auto gap = take(subtract(x, y, context()));
        if (lmcas::detail::ExpressionAccess::get(gap)->intrinsically_finite && !value_binding(context())) {
            const auto compact = take(detail::collect_terms(gap, context()));
            if (const auto *number = scale_coefficient(compact))
                return number->is_integer() ? scale_coefficient(cached(compact).expression) : nullptr;
        }
        const auto *difference = expanded_hypothesis(gap);
        const auto *shift = difference ? scale_coefficient(*difference) : nullptr;
        return shift && shift->is_integer() ? shift : nullptr;
    };
    const auto *shift = offset(left, right);
    if (!shift) return {};
    std::optional<Expression> numerator, denominator;
    const auto accumulate = [&](const Expression &x, const Expression &y, const Number &delta, bool reciprocal) {
        if (delta.is_zero()) return;
        auto count = take(lmcas::detail::make_number(delta.is_negative() ?
            delta.negate(execution_) : delta.exact_value(execution_), execution_));
        auto &side = delta.is_negative() != reciprocal ? denominator : numerator;
        const auto &base = delta.is_negative() ? x : y;
        auto first = gamma ? base : take(add(base, take(integer(1, context())), context()));
        auto factors = take(apply(Function::Rising, {std::move(first), std::move(count)}, context()));
        side = side ? take(multiply(*side, std::move(factors), context())) : std::move(factors);
    };
    if (function == Function::Rising || function == Function::Falling) {
        const auto k = take(a.child(1)), j = take(b.child(1));
        const auto *step = offset(k, j);
        if (!step) return {};
        const auto one = take(integer(1, context()));
        if (function == Function::Rising) {
            accumulate(take(subtract(left, one, context())), take(subtract(right, one, context())), *shift, true);
            accumulate(take(subtract(take(add(left, k, context())), one, context())),
                       take(subtract(take(add(right, j, context())), one, context())),
                       take(Number::add(*shift, *step, execution_)), false);
        } else {
            accumulate(left, right, *shift, false);
            accumulate(take(subtract(left, k, context())), take(subtract(right, j, context())),
                       take(Number::subtract(*shift, *step, execution_)), true);
        }
        // Disjoint product intervals can introduce a gap in both products.
        // Cancelling across it is valid only away from its zeros.
        if (denominator && !is(*denominator, Property::Nonzero)) return {};
        if (!require_finite_nonzero(b, formal, conditions) || !require_finite(a, formal, conditions)) return {};
    } else if (function == Function::Binomial) {
        const auto k = take(a.child(1)), j = take(b.child(1));
        auto other = take(subtract(right, j, context()));
        auto bottom = j;
        const auto *step = offset(k, bottom);
        if (!step) {
            std::swap(bottom, other);
            step = offset(k, bottom);
        }
        if (!step || !require(b, Property::Nonzero, formal, conditions) ||
            !require(a, Property::Defined, formal, conditions)) return {};
        // Only the divisor needs to be inside its support. If k exceeds
        // the new top, the falling product for the complement crosses zero.
        accumulate(left, right, *shift, false);
        accumulate(k, bottom, *step, true);
        accumulate(take(subtract(left, k, context())), other,
            take(Number::subtract(*shift, *step, execution_)), true);
    } else {
        // Regularity at the lower argument excludes poles and zero factors
        // throughout its forward recurrence, including the other endpoint.
        const auto &lower = shift->is_negative() ? a : b;
        if (gamma) {
            if (!require_finite(lower, formal, conditions)) return {};
        } else if (!is(lower, Property::Defined) &&
                   !require(shift->is_negative() ? left : right, Property::Natural, formal, conditions)) return {};
        accumulate(left, right, *shift, false);
    }
    if (!numerator) numerator = take(integer(1, context()));
    if (!denominator) return numerator;
    return take(divide(std::move(*numerator), std::move(*denominator), context()));
}

Expression Reasoning::rewrite_call(const Expression &original, std::vector<Expression> children,
    bool formal, std::vector<Condition> &conditions) {
    const auto function = *original.function();
    if (children.empty() && (function == Function::RootOf || function == Function::Binomial ||
                             function == Function::BesselJ || function == Function::Rising ||
                             function == Function::Falling || function == Function::JacobiP ||
                             function == Function::EllipticF || function == Function::EllipticEIncomplete ||
                             function == Function::EllipticPi)) {
        const auto &arguments = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(original))->children;
        auto image = take(lmcas::detail::special_function_image(function, arguments, execution_));
        if (image) return std::move(*image);
        if (function != Function::Binomial) return original;
    }
    const auto child = [&](std::size_t i) {
        return children.empty() ? take(original.child(i)) : children[i];
    };
    const auto a = child(0);
    if (function == Function::Max || function == Function::Min) {
        auto best = a;
        std::size_t i = 1;
        for (; i < original.child_count(); ++i) {
            const auto next = child(i);
            if (same(best, next)) continue;
            if (!is(best, Property::Real) || !is(next, Property::Real)) break;
            const auto order = infer(take(subtract(best, next, context())));
            if (order.approximate) break;
            const bool maximum = function == Function::Max;
            if (order.is(maximum ? Property::Nonpositive : Property::Nonnegative)) best = next;
            else if (!order.is(maximum ? Property::Nonnegative : Property::Nonpositive)) break;
        }
        if (i == original.child_count() && require(best, Property::ExtendedReal, formal, conditions)) return best;
    } else {
        const auto b = child(1);
        if (function == Function::Rising || function == Function::Falling || function == Function::JacobiP ||
            function == Function::EllipticF || function == Function::EllipticEIncomplete || function == Function::EllipticPi)
            return take(apply(function, std::move(children), context()));
        if (function == Function::Binomial) {
            const auto call = children.empty() ? original : rebuild(original, std::move(children));
            if (call.function() != function) return call;
            if ((property_facts(call, Property::Zero).values & defined) == zero &&
                require(call, Property::Defined, formal, conditions)) return take(integer(0, context()));
            if ((number_is(b, 0) || same(a, b)) && require(call, Property::Defined, formal, conditions))
                return take(integer(1, context()));
            if (number_is(b, 1) && require(call, Property::Defined, formal, conditions)) return a;
            return call;
        }
        if (function == Function::Remainder) return take(lmcas::remainder(a, b, context()));
        if (function == Function::Log) {
            auto image = take(lmcas::detail::exact_log_image(a, &b, execution_));
            if (image) return std::move(*image);
            if ((number_is(a, 1) || same(a, b)) && require(original, Property::Defined, formal, conditions))
                return take(integer(number_is(a, 1) ? 0 : 1, context()));
        }
        if (function == Function::Beta && (number_is(a, 1) || number_is(b, 1)) &&
            is(original, Property::Defined))
            return take(divide(take(integer(1, context())), number_is(a, 1) ? b : a, context()));
        if (function == Function::Beta && scale_coefficient(a) && scale_coefficient(b) &&
            is(original, Property::Defined)) {
            const auto gamma = [&](const Expression &x) {
                return take(lmcas::detail::special_function_image(Function::Gamma, x, execution_));
            };
            auto ga = gamma(a), gb = gamma(b);
            if (ga && gb) {
                auto sum = take(add(a, b, context()));
                const auto properties = *sum.number_properties();
                if (properties.integer && (properties.signbit || properties.zero))
                    return take(integer(0, context())); // Both numerator factors are regular at this reciprocal-gamma zero.
                auto denominator = gamma(sum);
                if (denominator) {
                    // Cancel the common sqrt(pi) before multiplying by the integer gamma.
                    if (!denominator->number_properties()) {
                        auto ratio = take(divide(ga->number_properties() ? *gb : *ga, *denominator, context()));
                        return take(multiply(ga->number_properties() ? *ga : *gb, std::move(ratio), context()));
                    }
                    auto product = take(multiply(*ga, *gb, context()));
                    return rewrite(take(divide(std::move(product), *denominator, context())), formal, conditions);
                }
            }
        }
        if (function == Function::Atan2 && is(a, Property::Real) && is(b, Property::Real) &&
            is(original, Property::Defined)) {
            const auto properties = a.number_properties();
            if (properties && properties->zero && properties->signbit &&
                is(b, Property::Negative))
                return take(negate(take(apply(Function::Acos, take(integer(-1, context())), context())), context()));
            return rewrite(take(apply(Function::Arg, take(complex(b, a, context())), context())), formal, conditions);
        }
    }
    return children.empty() ? original : rebuild(original, std::move(children));
}

Expression Reasoning::rewrite_call(const Expression &original, const Expression &a, bool formal,
    std::vector<Condition> &conditions) {
    const auto function = *original.function();
    if (a.quantity()) return take(apply(function, a, context()));
    if (a.kind() == Kind::Complex && !a.precision() &&
        (function == Function::Sqrt || function == Function::Arg)) {
        const auto x = take(a.child(0));
        const auto side = take(a.child(1)).number_properties();
        if (side && side->zero && is(x, Property::Real)) {
            if (side->signbit && !is(x, Property::Nonnegative) && !is(x, Property::Negative))
                return same(a, take(original.child(0))) ? original : take(apply(function, a, context()));
            auto image = rewrite(take(apply(function, x, context())), formal, conditions);
            if (!side->signbit || !is(x, Property::Negative)) return image;
            if (function == Function::Arg) return take(negate(std::move(image), context()));
            return rewrite(take(apply(Function::Conjugate, std::move(image), context())), formal, conditions);
        }
    }
    const auto properties = a.number_properties();
    if (properties && !properties->finite) return take(apply(function, a, context()));
    const auto circular = take(lmcas::detail::circular_image(function, a, execution_));
    if (circular.pole) throw Failure{ErrorCode::Domain, "circular function has a pole"};
    if (circular.value) return *circular.value;
    const auto special = take(lmcas::detail::special_function_image(function, a, execution_));
    if (special) return *special;
    const bool is_zero = number_is(a, 0), is_one = number_is(a, 1);
    if (!a.precision()) {
        if ((function == Function::LambertW || function == Function::LambertWMinusOne) &&
            a.kind() == Kind::Multiply) {
            const auto left = take(a.child(0)), right = take(a.child(1));
            const auto &exponential = left.function() == Function::Exp ? left : right;
            const auto &t = left.function() == Function::Exp ? right : left;
            if (exponential.function() == Function::Exp && same(t, take(exponential.child(0))) &&
                is(t, Property::Real)) {
                const auto offset = take(add(t, take(integer(1, context())), context()));
                if (is(offset, function == Function::LambertW ? Property::Nonnegative : Property::Nonpositive))
                    return t;
            }
        }
        const auto inverse = a.function();
        const bool direct = (function == Function::Sin && inverse == Function::Asin) ||
            (function == Function::Cos && inverse == Function::Acos) ||
            (function == Function::Tan && inverse == Function::Atan && is(a, Property::Finite));
        const bool complementary = (function == Function::Sin && inverse == Function::Acos) ||
            (function == Function::Cos && inverse == Function::Asin);
        if (direct || complementary) {
            const auto inner = take(a.child(0));
            if (direct && is(inner, Property::Finite)) return inner;
            // Principal real inverse ranges fix the sign of the complementary root.
            if (complementary && is(a, Property::Real)) {
                const auto square = take(power(inner, take(integer(2, context())), context()));
                const auto radicand = take(subtract(take(integer(1, context())), square, context()));
                return rewrite(take(apply(Function::Sqrt, radicand, context())), formal, conditions);
            }
        }
    }
    const auto reflected_argument = [&]() -> std::optional<Expression> {
        if (a.kind() == Kind::Negate) return take(a.child(0));
        if (properties && !a.precision() && properties->signbit) return take(negate(a, context()));
        if (a.kind() == Kind::Multiply && !a.precision()) {
            for (std::size_t i = 0; i < 2; ++i) {
                const auto coefficient = take(a.child(i));
                const auto numeric = coefficient.number_properties();
                if (numeric && numeric->finite && numeric->signbit)
                    return take(multiply(take(negate(coefficient, context())), take(a.child(1 - i)), context()));
            }
        }
        return std::nullopt;
    };
    switch (function) {
    case Function::Erf:
    case Function::Si:
    case Function::Zeta:
    case Function::EllipticE:
    case Function::EllipticK:
    case Function::LambertW:
    case Function::Erfc:
    case Function::Gamma:
    case Function::LogGamma:
        break;
    case Function::Sign:
    case Function::Floor:
    case Function::Ceil:
    case Function::Round: {
        const auto parts = take(lmcas::detail::numeric_parts(a, execution_));
        if (parts.real && (!parts.imaginary || parts.imaginary->is_zero()))
            return take(lmcas::detail::make_number(parts.real->integer_image(function, execution_), execution_));
        if (function != Function::Sign && is(a, Property::Integer)) return a;
        if (function == Function::Sign) {
            if (is(a, Property::Zero)) return take(integer(0, context()));
            if (is(a, Property::Real) && is(a, Property::Positive)) return take(integer(1, context()));
            if (is(a, Property::Real) && is(a, Property::Negative)) return take(integer(-1, context()));
        }
        break;
    }
    case Function::Max:
    case Function::Min:
        if (require(a, Property::ExtendedReal, formal, conditions)) return a;
        break;
    case Function::Ei:
    case Function::E1:
    case Function::Ci:
    case Function::Li:
    case Function::Digamma:
    case Function::LambertWMinusOne:
    case Function::Beta:
    case Function::BesselJ:
    case Function::Factorial:
    case Function::Binomial:
    case Function::Rising:
    case Function::Falling:
    case Function::JacobiP:
    case Function::EllipticF:
    case Function::EllipticEIncomplete:
    case Function::EllipticPi:
    case Function::Atan2:
    case Function::Log:
    case Function::Remainder:
    case Function::RootOf:
        break;
    case Function::Asin:
    case Function::Tan:
    case Function::Sinh:
    case Function::Tanh:
    case Function::Asinh:
    case Function::Atanh:
    case Function::Expm1:
    case Function::Log1p:
        if (is_zero) return a;
        break;
    case Function::Atan:
        if (is_zero) return a;
        if (is(a, Property::Real))
            if (const auto magnitude = reflected_argument())
                return take(negate(take(apply(function, *magnitude, context())), context()));
        break;
    case Function::Acos:
    case Function::Acosh:
        if (is_one) return take(integer(0, context()));
        break;
    case Function::Sin:
        if (is_zero) return a;
        if (const auto magnitude = reflected_argument())
            return take(negate(take(apply(function, *magnitude, context())), context()));
        break;
    case Function::Cos:
    case Function::Cosh:
    case Function::Sec:
        if (is_zero) return take(integer(1, context()));
        if (function == Function::Cos && a.function() == Function::Abs &&
            is(take(a.child(0)), Property::Real))
            return take(apply(function, take(a.child(0)), context()));
        if (const auto magnitude = reflected_argument())
            return take(apply(function, *magnitude, context()));
        break;
    case Function::Cot:
    case Function::Csc:
        if (a.kind() == Kind::Negate)
            return take(negate(take(apply(function, {take(a.child(0))}, context())), context()));
        break;
    case Function::Exp:
        if (is_zero) return take(integer(1, context()));
        if (a.function() == Function::Ln) {
            const auto x = take(a.child(0));
            if (is(x, Property::Positive) || require_finite_nonzero(x, formal, conditions)) return x;
        }
        if (!a.precision()) {
            const auto logarithm = scale_basis(a);
            if (logarithm.function() == Function::Ln) {
                auto scale = proportional(a, logarithm);
                const auto x = take(logarithm.child(0));
                if (scale && require_finite_nonzero(x, formal, conditions))
                    return rewrite(take(power(x,
                        take(lmcas::detail::make_number(std::move(*scale), execution_)), context())),
                        formal, conditions);
            }
        }
        break;
    case Function::Ln:
    case Function::Log10:
        if (is_one) return take(integer(0, context()));
        if (function == Function::Log10 && number_is(a, 10)) return take(integer(1, context()));
        if (const auto *number = scale_coefficient(a);
            number && !number->is_zero() && !number->is_negative()) {
            const auto one = take(Number::integer(1, execution_));
            if (take(number->compare(one, execution_)) < 0) {
                // Orient positive rational arguments above one, without crossing the logarithm cut.
                const auto reciprocal = take(lmcas::detail::make_number(
                    take(Number::divide(one, *number, execution_)), execution_));
                return rewrite(take(negate(take(apply(function, reciprocal, context())), context())),
                    formal, conditions);
            }
        }
        if (function == Function::Ln && a.function() == Function::Exp) {
            const auto x = take(a.child(0));
            if (is(x, Property::Real)) return x;
        }
        break;
    case Function::Sqrt:
        if (is_zero || is_one) return a;
        if (auto root = numeric_sqrt(a, execution_)) return std::move(*root);
        if (auto root = product_sqrt(a, execution_)) return rewrite(*root, formal, conditions);
        if (const auto root = real_square_root(a)) return *root;
        if (is(a, Property::Real) && is(a, Property::Negative))
            return take(complex(take(integer(0, context())),
                take(apply(Function::Sqrt, take(negate(a, context())), context())), context()));
        if (a.kind() == Kind::Complex && !a.precision()) {
            const auto x = take(a.child(0)), y = take(a.child(1));
            const auto xp = x.number_properties(), yp = y.number_properties();
            if (xp && yp && xp->finite && yp->finite) {
                const auto magnitude = take(apply(Function::Abs, a, context()));
                const auto two = take(integer(2, context()));
                const auto component = [&](Expression twice_square) {
                    auto square = take(divide(std::move(twice_square), two, context()));
                    return rewrite(take(apply(Function::Sqrt, std::move(square), context())), formal, conditions);
                };
                auto real = component(take(add(magnitude, x, context())));
                auto imag = component(take(subtract(magnitude, x, context())));
                if (yp->signbit) imag = take(negate(std::move(imag), context()));
                return take(complex(std::move(real), std::move(imag), context()));
            }
        }
        break;
    case Function::RealPart:
    case Function::ImagPart:
    case Function::Conjugate: {
        if (is(a, Property::Real))
            return function == Function::ImagPart ? take(integer(0, context())) : a;
        if (a.kind() == Kind::Complex) {
            if (function == Function::RealPart) return take(a.child(0));
            if (function == Function::ImagPart) return take(a.child(1));
            return take(complex(take(a.child(0)), take(negate(take(a.child(1)), context())), context()));
        }
        if (function == Function::Conjugate && a.function() == Function::Conjugate)
            return take(a.child(0));
        if (function != Function::Conjugate && a.function() == Function::Ln && !a.precision()) {
            const auto z = take(a.child(0));
            if (require_finite_nonzero(z, formal, conditions)) {
                if (function == Function::ImagPart)
                    return rewrite(take(apply(Function::Arg, z, context())), formal, conditions);
                auto magnitude = rewrite(take(apply(Function::Abs, z, context())), formal, conditions);
                return rewrite(take(apply(Function::Ln, std::move(magnitude), context())), formal, conditions);
            }
        }
        if (!a.precision() && (a.kind() == Kind::Negate || a.kind() == Kind::Add || a.kind() == Kind::Subtract)) {
            std::vector<Expression> components;
            components.reserve(a.child_count());
            for (std::size_t i = 0; i < a.child_count(); ++i)
                components.push_back(take(apply(function, take(a.child(i)), context())));
            return rewrite(rebuild(a, std::move(components)), formal, conditions);
        }
        if (!a.precision() && (a.kind() == Kind::Multiply || a.kind() == Kind::Divide)) {
            const auto left = take(a.child(0)), right = take(a.child(1));
            if (function == Function::Conjugate)
                return rewrite(rebuild(a, {take(apply(function, left, context())),
                    take(apply(function, right, context()))}), formal, conditions);
            const auto ar = take(apply(Function::RealPart, left, context()));
            const auto ai = take(apply(Function::ImagPart, left, context()));
            const auto br = take(apply(Function::RealPart, right, context()));
            const auto bi = take(apply(Function::ImagPart, right, context()));
            const bool real_part = function == Function::RealPart;
            auto first = take(multiply(real_part ? ar : ai, br, context()));
            auto second = take(multiply(real_part ? ai : ar, bi, context()));
            auto numerator = (real_part == (a.kind() == Kind::Multiply)) ?
                take(subtract(first, second, context())) : take(add(first, second, context()));
            if (a.kind() == Kind::Divide) {
                const auto denominator = take(add(take(multiply(br, br, context())),
                    take(multiply(bi, bi, context())), context()));
                numerator = take(divide(numerator, denominator, context()));
            }
            return rewrite(numerator, formal, conditions);
        }
        if (!a.precision() && a.kind() == Kind::Power) {
            const auto exponent = take(a.child(1));
            const auto *number = lmcas::detail::number(exponent);
            if (number && number->is_finite() && number->is_integer() &&
                require_finite(a, formal, conditions)) {
                const auto base = take(a.child(0));
                if (function == Function::Conjugate)
                    return rewrite(take(power(take(apply(function, base, context())), exponent, context())), formal, conditions);
                auto remaining = take(number->exact_integer(execution_));
                const bool inverse = remaining.is_negative();
                if (inverse) remaining = take(remaining.negate(execution_));
                const auto one = take(integer(1, context())), two = take(integer(2, context()));
                auto factor = rewrite(take(complex(take(apply(Function::RealPart, base, context())),
                    take(apply(Function::ImagPart, base, context())), context())), formal, conditions);
                auto product = one;
                while (!remaining.is_zero()) {
                    take(execution_.step());
                    auto parts = take(lmcas::detail::Number::integer_divmod(
                        remaining, *lmcas::detail::number(two), execution_));
                    if (!parts[1].is_zero())
                        product = rewrite(take(multiply(product, factor, context())), formal, conditions);
                    remaining = std::move(parts[0]);
                    if (!remaining.is_zero())
                        factor = rewrite(take(multiply(factor, factor, context())), formal, conditions);
                }
                if (inverse) product = rewrite(take(divide(one, product, context())), formal, conditions);
                auto component = rewrite(take(apply(function, product, context())), formal, conditions);
                for (;;) {
                    const auto expanded = take(algebra::expand(component, context()));
                    auto normalized = rewrite(expanded.expression(), formal, conditions);
                    if (same(component, normalized)) return normalized;
                    component = std::move(normalized);
                }
            }
        }
        break;
    }
    case Function::Arg:
        if (is(a, Property::Positive)) return take(integer(0, context()));
        if (is(a, Property::Real) && is(a, Property::Negative))
            return take(apply(Function::Acos, take(integer(-1, context())), context()));
        if (a.kind() == Kind::Complex && !a.precision()) {
            const auto x = take(a.child(0)), y = take(a.child(1));
            const auto xf = infer(x), yf = infer(y);
            const auto pi = take(apply(Function::Acos, take(integer(-1, context())), context()));
            const bool negative_y = (yf.values & ~negative) == 0 ||
                (y.number_properties() && y.number_properties()->zero && y.number_properties()->signbit);
            if (xf.is(Property::Nonzero) && xf.is(Property::Real)) {
                auto angle = take(apply(Function::Atan, take(divide(y, x, context())), context()));
                if (xf.is(Property::Positive)) return rewrite(angle, formal, conditions);
                if ((xf.values & ~negative) == 0 &&
                    (yf.is(Property::Nonnegative) || negative_y))
                    return rewrite(negative_y ? take(subtract(angle, pi, context())) :
                        take(add(angle, pi, context())), formal, conditions);
            }
            if (xf.values == zero && yf.is(Property::Nonzero) &&
                (yf.is(Property::Positive) || negative_y)) {
                auto angle = take(divide(pi, take(integer(2, context())), context()));
                return negative_y ? take(negate(angle, context())) : angle;
            }
        }
        break;
    case Function::Abs:
        // Preserve a numeric zero's cohort: subsequent negation can select a cut bank.
        if (properties && properties->zero) return properties->signbit ? take(negate(a, context())) : a;
        if (is(a, Property::Nonnegative))
            return is(a, Property::Zero) ? take(integer(0, context())) : a;
        if (is(a, Property::Real) && is(a, Property::Nonpositive))
            return rewrite(take(negate(a, context())), formal, conditions);
        if (a.kind() == Kind::Complex && !a.precision()) {
            const auto real_part = take(a.child(0)), imaginary_part = take(a.child(1));
            const auto real_number = real_part.number_properties(), imaginary_number = imaginary_part.number_properties();
            if (real_number && imaginary_number && real_number->finite && imaginary_number->finite) {
                const auto squared = take(add(take(multiply(real_part, real_part, context())),
                    take(multiply(imaginary_part, imaginary_part, context())), context()));
                return rewrite(take(apply(Function::Sqrt, squared, context())), formal, conditions);
            }
        }
        break;
    }
    return same(a, take(original.child(0))) ? original : take(apply(function, {a}, context()));
}

} // namespace lmcas::semantics::detail
