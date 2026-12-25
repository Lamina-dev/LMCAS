#include "reasoning.hpp"
#include <lmcas/algebra.hpp>
#include "core/profile.hpp"

namespace lmcas::semantics::detail {

bool Reasoning::equal(const Expression &left, const Expression &right) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    if (same(left, right)) return true;
    const auto numeric = take(lmcas::detail::numeric_identity(left, right, execution_));
    if (numeric) return *numeric;
    if (left.kind() != right.kind() || !(left.shape() == right.shape()) ||
        !same_target(left, right) || left.child_count() != right.child_count()) return false;
    // Structural identity is the only symbolic theorem across rounding boundaries.
    if (infer(left).approximate || infer(right).approximate) return false;
    if (left.child_count() == 0) return false;
    if (const auto *variable = lmcas::detail::binding_variable(left)) {
        for (std::size_t i = 1; i < left.child_count(); ++i)
            if (!equal(take(left.child(i)), take(right.child(i)))) return false;
        lmcas::detail::AssumptionScope scope(context(), *variable, left.binding_scope()->domain);
        Reasoning body(context());
        return body.equal(take(left.child(0)), take(right.child(0)));
    }
    if (left.function() && special_cut(*left.function())) {
        const auto a = take(left.child(0)), b = take(right.child(0));
        if (a.kind() == Kind::Complex || b.kind() == Kind::Complex) {
            if (a.kind() != b.kind()) return false;
            const auto ai = take(a.child(1)).number_properties(), bi = take(b.child(1)).number_properties();
            if (ai && bi && ai->zero && bi->zero && ai->signbit != bi->signbit) return false;
        }
    }
    bool ordered = true;
    for (std::size_t i = 0; i < left.child_count(); ++i) {
        if (!equal(take(left.child(i)), take(right.child(i)))) { ordered = false; break; }
    }
    if (ordered) return true;
    if (left.shape() && left.shape()->kind == ShapeKind::Scalar &&
        (left.kind() == Kind::Add || left.kind() == Kind::Multiply))
        return equal(take(left.child(0)), take(right.child(1))) && equal(take(left.child(1)), take(right.child(0)));
    return false;
}

bool Reasoning::equal_scaled_terms(const Expression &left, const Expression &right) {
    const auto ratio = proportional(left, right);
    return ratio && take(ratio->compare(take(Number::integer(1, execution_)), execution_)) == 0;
}

bool Reasoning::same_target(const Expression &left, const Expression &right) {
    if (left.function() != right.function()) return false;
    const auto *left_variable = lmcas::detail::binding_variable(left);
    const auto *right_variable = lmcas::detail::binding_variable(right);
    if (left_variable || right_variable)
        return left_variable && right_variable && left.binding_scope()->domain == right.binding_scope()->domain &&
            left.limit_direction() == right.limit_direction() && left.transform_type() == right.transform_type() &&
            left.quantifier_type() == right.quantifier_type() && same(*left_variable, *right_variable);
    const auto *a = left.symbolic_function(), *b = right.symbolic_function();
    if (!a || !b) return a == b;
    if (a->arity() != b->arity() || a->name().size() != b->name().size()) return false;
    take(execution_.step(a->name().size()));
    return same_structure(*a, *b);
}

std::optional<Expression> Reasoning::cleared_numerator(const Expression &value) {
    // A pure imaginary value vanishes exactly when its imaginary part does.
    // Expose that component's denominators only for an exact, defined zero test.
    if (value.kind() == Kind::Complex && !value.precision() &&
        number_is(take(value.child(0)), 0) && is(value, Property::Finite))
        return cleared_numerator(take(value.child(1)));
    auto result = fraction_form(value, nullptr, true);
    if (!result) return std::nullopt;
    return std::move(result->numerator);
}

std::optional<detail::RationalExpression> Reasoning::rational_form(const Expression &value) {
    std::vector<Condition> conditions;
    auto result = fraction_form(value, &conditions);
    if (!result) return std::nullopt;
    return detail::RationalExpression{std::move(result->numerator),
        std::move(result->denominator), std::move(conditions)};
}

Expression Reasoning::fraction_binary(Kind kind, const Expression &left, const Expression &right) {
    if (can_fold(kind, left, right)) return fold(kind, left, right);
    // Fraction projection has already certified finite operands and the
    // integer-power domain. Do not restart inference for each cross product.
    return take(lmcas::detail::make_compound(kind, {left, right}, 0, 0, 0, execution_));
}

std::optional<Expression> Reasoning::denominator_product(std::optional<Expression> left,
    std::optional<Expression> right) {
    if (!left) return right;
    if (!right) return left;
    return fraction_binary(Kind::Multiply, *left, *right);
}

Expression Reasoning::numerator_product(Expression value, const std::optional<Expression> &factor) {
    return factor ? fraction_binary(Kind::Multiply, value, *factor) : std::move(value);
}

bool Reasoning::fraction_requirement(const Expression &value, Property property, std::vector<Condition> *conditions) {
    if (!conditions) return infer(value).is(property);
    return property == Property::Finite ? require_finite(value, true, *conditions) :
        require(value, property, true, *conditions);
}

std::optional<Reasoning::FractionForm> Reasoning::fraction_form(const Expression &value,
    std::vector<Condition> *conditions, bool elementary) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (elementary && !value.precision() && value.function() &&
        fraction_requirement(value, Property::Finite, conditions)) {
        const auto function = *value.function();
        const auto argument = take(value.child(0));
        const auto call = [&](Function f) { return take(apply(f, argument, context())); };
        switch (function) {
        case Function::Expm1:
            return FractionForm{take(subtract(call(Function::Exp), take(integer(1, context())), context())),
                std::nullopt};
        case Function::Log1p:
            return FractionForm{take(apply(Function::Ln,
                take(add(take(integer(1, context())), argument, context())), context())), std::nullopt};
        case Function::Atan: {
            // Expansion treats atan as an atom. Normalize the real argument
            // first, retaining the denominator rather than testing it for zero.
            if ((argument.kind() != Kind::Multiply && argument.kind() != Kind::Divide) ||
                !is(argument, Property::Real)) break;
            std::vector<Condition> pending;
            auto fraction = fraction_form(rewrite(argument, false, pending), nullptr);
            if (!fraction || !fraction->denominator) break;
            auto numerator = std::move(fraction->numerator);
            std::optional<Expression> exponent;
            auto divisor = strip_exponentials(*fraction->denominator, exponent);
            if (!exponent && exponential_count(numerator) < 2) break;
            if (exponent) {
                if (!is(*exponent, Property::Finite)) break;
                const auto reciprocal = take(apply(Function::Exp, take(negate(*exponent, context())), context()));
                numerator = take(multiply(numerator, reciprocal, context()));
            }
            if (divisor) numerator = take(divide(numerator, *divisor, context()));
            auto normalized = polynomial_normal_form(std::move(numerator), pending);
            if (!pending.empty() || same(normalized, argument)) break;
            return FractionForm{take(apply(function, normalized, context())), std::nullopt};
        }
        case Function::Sin:
        case Function::Cos: {
            if (argument.kind() != Kind::Multiply) break;
            const auto angle = scale_basis(argument);
            if (angle.function() != Function::Atan) break;
            const auto t = take(angle.child(0));
            if (!is(t, Property::Real) || !is(t, Property::Finite)) break;
            const auto scale = proportional(argument, angle);
            if (!scale || !scale->is_integer() || scale->is_zero()) break;
            auto doublings = take(scale->trailing_zeros(execution_));
            if (!doublings || take(scale->bit_length(execution_)) != doublings + 1) break;
            const auto two = take(integer(2, context())), one = take(integer(1, context()));

            // sin(2 atan t) and cos(2 atan t) share a strictly positive
            // denominator. Doubling the pair never divides by a cosine.
            const auto square = fraction_binary(Kind::Power, t, two);
            auto sine = fraction_binary(Kind::Multiply, two, t);
            auto cosine = fraction_binary(Kind::Subtract, one, square);
            auto denominator = fraction_binary(Kind::Add, one, square);
            while (--doublings) {
                const auto product = fraction_binary(Kind::Multiply, sine, cosine);
                cosine = fraction_binary(Kind::Subtract, fraction_binary(Kind::Power, cosine, two),
                    fraction_binary(Kind::Power, sine, two));
                sine = fraction_binary(Kind::Multiply, two, product);
                denominator = fraction_binary(Kind::Power, denominator, two);
            }
            if (function == Function::Cos) return FractionForm{std::move(cosine), std::move(denominator)};
            if (scale->is_negative()) sine = take(negate(sine, context()));
            return FractionForm{std::move(sine), std::move(denominator)};
        }
        case Function::Tan:
            return FractionForm{call(Function::Sin), call(Function::Cos)};
        case Function::Cot:
            return FractionForm{call(Function::Cos), call(Function::Sin)};
        case Function::Sec:
            return FractionForm{take(integer(1, context())), call(Function::Cos)};
        case Function::Csc:
            return FractionForm{take(integer(1, context())), call(Function::Sin)};
        case Function::Tanh:
            return fraction_form(take(divide(call(Function::Sinh), call(Function::Cosh), context())),
                conditions, true);
        case Function::Sinh:
        case Function::Cosh: {
            const auto positive = call(Function::Exp);
            const auto negative = take(apply(Function::Exp, take(negate(argument, context())), context()));
            return FractionForm{take(lmcas::detail::binary(
                function == Function::Sinh ? Kind::Subtract : Kind::Add,
                positive, negative, execution_)), take(integer(2, context()))};
        }
        case Function::Log10:
            return FractionForm{call(Function::Ln),
                take(apply(Function::Ln, take(integer(10, context())), context()))};
        case Function::Log:
            return FractionForm{call(Function::Ln),
                take(apply(Function::Ln, take(value.child(1)), context()))};
        default: break;
        }
    }
    const auto kind = value.kind();
    if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
        kind != Kind::Divide && kind != Kind::Negate && kind != Kind::Power) {
        if (!fraction_requirement(value, Property::Finite, conditions)) return std::nullopt;
        return FractionForm{value, std::nullopt};
    }
    const auto left = take(value.child(0));
    auto a = fraction_form(left, conditions, elementary);
    if (!a) return std::nullopt;
    if (kind == Kind::Negate) {
        return FractionForm{take(negate(std::move(a->numerator), context())), std::move(a->denominator)};
    }
    const auto right = take(value.child(1));
    if (kind == Kind::Power) {
        const auto exponent = right.number_properties();
        if (conditions && exponent && exponent->integer && !right.precision() && exponent->zero) {
            if (!fraction_requirement(left, Property::Finite, conditions) ||
                !fraction_requirement(left, Property::Nonzero, conditions)) return std::nullopt;
            return FractionForm{take(integer(1, context())), std::nullopt};
        }
        if (!exponent || !exponent->integer || right.precision() != 0 || exponent->zero) {
            if (!fraction_requirement(value, Property::Finite, conditions)) return std::nullopt;
            return FractionForm{value, std::nullopt};
        }
        if (!a->denominator && !exponent->signbit)
            return FractionForm{same(a->numerator, left) ? value :
                fraction_binary(Kind::Power, a->numerator, right), std::nullopt};
        if (exponent->signbit && !fraction_requirement(left, Property::Nonzero, conditions)) return std::nullopt;
        const auto magnitude = exponent->signbit ? take(negate(right, context())) : right;
        auto numerator = fraction_binary(Kind::Power, a->numerator, magnitude);
        std::optional<Expression> denominator;
        if (a->denominator) denominator = fraction_binary(Kind::Power, *a->denominator, magnitude);
        if (exponent->signbit)
            return FractionForm{denominator ? std::move(*denominator) : take(integer(1, context())),
                                std::move(numerator)};
        return FractionForm{std::move(numerator), std::move(denominator)};
    }
    auto b = fraction_form(right, conditions, elementary);
    if (!b) return std::nullopt;
    if (kind == Kind::Divide) {
        if (!fraction_requirement(right, Property::Finite, conditions) ||
            !fraction_requirement(right, Property::Nonzero, conditions)) return std::nullopt;
        auto numerator = numerator_product(std::move(a->numerator), b->denominator);
        auto denominator = denominator_product(std::move(a->denominator), std::move(b->numerator));
        return FractionForm{std::move(numerator), std::move(denominator)};
    }
    if (!a->denominator && !b->denominator)
        return FractionForm{same(a->numerator, left) && same(b->numerator, right) ? value :
            fraction_binary(kind, a->numerator, b->numerator), std::nullopt};
    if (kind == Kind::Multiply)
        return FractionForm{fraction_binary(kind, a->numerator, b->numerator),
                            denominator_product(std::move(a->denominator), std::move(b->denominator))};
    if (a->denominator && b->denominator && same(*a->denominator, *b->denominator))
        return FractionForm{fraction_binary(kind, a->numerator, b->numerator), std::move(a->denominator)};
    auto numerator = fraction_binary(kind, numerator_product(std::move(a->numerator), b->denominator),
                                    numerator_product(std::move(b->numerator), a->denominator));
    return FractionForm{std::move(numerator),
                        denominator_product(std::move(a->denominator), std::move(b->denominator))};
}

const Reasoning::Number *Reasoning::scale_coefficient(const Expression &value) {
    const auto *number = lmcas::detail::number(value);
    return number && number->is_finite() && !number->is_approximate() ? number : nullptr;
}

Expression Reasoning::scale_basis(Expression value) {
    for (;;) {
        take(execution_.step());
        if (value.kind() == Kind::Negate) {
            value = take(value.child(0));
        } else if (value.kind() == Kind::Multiply) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            if (scale_coefficient(left)) value = right;
            else if (scale_coefficient(right)) value = left;
            else break;
        } else if (value.kind() == Kind::Divide && scale_coefficient(take(value.child(1)))) {
            value = take(value.child(0));
        } else break;
    }
    return value;
}

std::optional<Reasoning::Number> Reasoning::proportional(const Expression &source, const Expression &target) {
    LMCAS_PROFILE_SCOPE(Proportional);
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    if (structural_hash(source) == structural_hash(target) && same(source, target))
        return take(Number::integer(1, execution_));
    if (source.kind() == Kind::Multiply && target.kind() == Kind::Multiply &&
        source.shape() == Shape{} && target.shape() == Shape{}) {
        const auto &left = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(source))->children;
        const auto &right = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(target))->children;
        if (structural_hash(left[0]) == structural_hash(right[1]) &&
            structural_hash(left[1]) == structural_hash(right[0]) &&
            same(left[0], right[1]) && same(left[1], right[0]))
            return take(Number::integer(1, execution_));
    }
    const auto *a = scale_coefficient(source), *b = scale_coefficient(target);
    if (a && b && !b->is_zero()) return take(Number::divide(*a, *b, execution_));
    if (source.kind() == Kind::Divide && target.kind() == Kind::Divide) {
        auto numerator = proportional(take(source.child(0)), take(target.child(0)));
        if (!numerator) return std::nullopt;
        auto denominator = proportional(take(source.child(1)), take(target.child(1)));
        if (denominator && !denominator->is_zero())
            return take(Number::divide(*numerator, *denominator, execution_));
        return std::nullopt;
    }
    if (source.kind() == Kind::Negate) {
        auto scale = proportional(take(source.child(0)), target);
        if (scale) return take(scale->negate(execution_));
        return std::nullopt;
    }
    if (target.kind() == Kind::Negate) {
        auto scale = proportional(source, take(target.child(0)));
        if (scale) return take(scale->negate(execution_));
        return std::nullopt;
    }
    for (bool reverse : {false, true}) {
        const auto &value = reverse ? target : source;
        if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide) continue;
        for (std::size_t i = 0; i < 2; ++i) {
            if (value.kind() == Kind::Divide && i == 0) continue;
            const auto coefficient = take(value.child(i));
            const auto *number = scale_coefficient(coefficient);
            if (!number || number->is_zero()) continue;
            const auto other = take(value.child(1 - i));
            auto scale = reverse ? proportional(source, other) : proportional(other, target);
            if (!scale) return std::nullopt;
            return (value.kind() == Kind::Divide) != reverse ?
                take(Number::divide(*scale, *number, execution_)) :
                take(Number::multiply(*scale, *number, execution_));
        }
    }
    if (source.kind() == target.kind() && (source.kind() == Kind::Add || source.kind() == Kind::Subtract)) {
        for (const bool reverse : {false, true}) {
            auto left = proportional(take(source.child(0)), take(target.child(reverse ? 1 : 0)));
            if (!left) continue;
            auto right = proportional(take(source.child(1)), take(target.child(reverse ? 0 : 1)));
            if (right && take(left->compare(*right, execution_)) == 0) {
                if (reverse && source.kind() == Kind::Subtract)
                    return take(left->negate(execution_));
                return left;
            }
        }
    }
    return std::nullopt;
}

Expression Reasoning::polynomial_normal_form(Expression value, std::vector<Condition> &conditions, bool zero_test) {
    for (;;) {
        auto numerator = zero_test ? cleared_numerator(value) : std::nullopt;
        const auto normalized_input = rewrite(numerator ? *numerator : value, true, conditions);
        const auto expanded = take(algebra::expand(normalized_input, context()));
        std::vector<Radical> radicals;
        auto normalized = rewrite(polynomial_identities(expanded.expression(), radicals), true, conditions);
        normalized = cancel_logarithms(normalized);
        if (same(value, normalized)) return normalized;
        const auto facts = structural_facts(normalized);
        if (facts.values == zero || facts.is(Property::Nonzero)) return normalized;
        value = std::move(normalized);
    }
}

PolynomialShape Reasoning::polynomial_shape(const Expression &value) {
    LMCAS_PROFILE_SCOPE(PolynomialShape);
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    auto &entry = cached(value);
    if (entry.polynomial_shape) return *entry.polynomial_shape;
    PolynomialShape shape{0, false, value.kind() == Kind::Piecewise};
    if (const auto number = value.number_properties()) {
        shape.constant = !number->zero;
    } else {
        if (value.function()) shape.functions = std::uint64_t{1} << (static_cast<unsigned>(*value.function()) % 64);
        std::optional<PolynomialShape> first;
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            const auto child = polynomial_shape(take(value.child(i)));
            shape.functions |= child.functions;
            shape.piecewise = shape.piecewise || child.piecewise;
            if (!i) first = child;
            if (value.kind() == Kind::Add || value.kind() == Kind::Subtract)
                shape.constant = shape.constant || child.constant;
            else if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide)
                shape.constant = i ? shape.constant && child.constant : child.constant;
        }
        if (first && (value.kind() == Kind::Power || value.kind() == Kind::Negate))
            shape.constant = first->constant;
    }
    entry.polynomial_shape = shape;
    return shape;
}

std::uint64_t Reasoning::residue_power(std::uint64_t base, std::uint64_t exponent) {
    std::uint64_t result = 1;
    while (exponent) {
        take(execution_.step());
        if (exponent & 1) result = result * base % residue_prime;
        exponent >>= 1;
        if (exponent) base = base * base % residue_prime;
    }
    return result;
}

std::uint64_t Reasoning::integer_residue(const Number &number, std::uint64_t modulus) {
    auto value = number.to_i64(execution_);
    if (!value) {
        if (value.error().code != ErrorCode::NumericalRange) throw value.error();
        auto parts = take(Number::integer_divmod(number, take(Number::unsigned_integer(modulus, execution_)),
                                                execution_));
        value = parts[1].to_i64(execution_);
    }
    const auto remainder = take(value) % static_cast<std::int64_t>(modulus);
    return static_cast<std::uint64_t>(remainder < 0 ?
        remainder + static_cast<std::int64_t>(modulus) : remainder);
}

std::optional<std::uint64_t> Reasoning::polynomial_residue(const Expression &value) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    auto &entry = cached(value);
    if (entry.residue_computed) return entry.polynomial_residue;
    entry.polynomial_residue = [&]() -> std::optional<std::uint64_t> {
        if (value.precision() || value.quantity()) return {};
        if (const auto *number = lmcas::detail::number(value)) {
            if (!number->is_finite()) return {};
            if (number->is_integer()) return integer_residue(*number, residue_prime);
            auto parts = take(number->rational_parts(execution_));
            const auto denominator = integer_residue(parts[1], residue_prime);
            if (!denominator) return {};
            return integer_residue(parts[0], residue_prime) *
                residue_power(denominator, residue_prime - 2) % residue_prime;
        }
        if (value.kind() == Kind::Symbol) return structural_hash(value) % residue_prime;
        // Expansion keeps function calls as atoms after expanding their arguments.
        if (value.function()) {
            if (value.function() == Function::Sqrt) {
                // Root arguments already have polynomial residues; their
                // algebraic relation is checked in the common radical basis.
                const auto argument = polynomial_residue(take(value.child(0)));
                if (!argument) return {};
                return ((static_cast<std::uint64_t>(Function::Sqrt) + 1) * 257 + *argument) % residue_prime;
            }
            if (value.child_count() == 1) {
                const auto argument = take(value.child(0));
                const auto *number = lmcas::detail::number(argument);
                if (number && number->is_finite() && !number->is_approximate())
                    return structural_hash(value) % residue_prime;
            }
            const auto *expanded = expanded_hypothesis(value);
            if (!expanded) return {};
            if (!expanded->function()) return polynomial_residue(*expanded);
            if (expanded->child_count() == 1 && lmcas::detail::number(take(expanded->child(0))))
                return structural_hash(*expanded) % residue_prime;
            auto residue = static_cast<std::uint64_t>(*expanded->function()) + 1;
            for (std::size_t i = 0; i < expanded->child_count(); ++i) {
                const auto child = polynomial_residue(take(expanded->child(i)));
                if (!child) return {};
                residue = (residue * 257 + *child) % residue_prime;
            }
            return residue;
        }
        const auto kind = value.kind();
        if (kind != Kind::Negate && (kind < Kind::Add || kind > Kind::Power)) return {};
        const auto left = polynomial_residue(take(value.child(0)));
        if (!left) return {};
        if (kind == Kind::Negate) return (residue_prime - *left) % residue_prime;
        if (kind == Kind::Power) {
            const auto exponent = take(value.child(1));
            const auto *number = lmcas::detail::number(exponent);
            if (!number || !number->is_finite() || !number->is_integer() || number->is_approximate())
                return {};
            if (!*left) return !number->is_zero() && !number->is_negative() ?
                std::optional<std::uint64_t>(0) : std::nullopt;
            return residue_power(*left, integer_residue(*number, residue_prime - 1));
        }
        const auto right = polynomial_residue(take(value.child(1)));
        if (!right) return {};
        switch (kind) {
        case Kind::Add: return (*left + *right) % residue_prime;
        case Kind::Subtract: return (*left + residue_prime - *right) % residue_prime;
        case Kind::Multiply: return *left * *right % residue_prime;
        case Kind::Divide:
            if (!*right) return {};
            return *left * residue_power(*right, residue_prime - 2) % residue_prime;
        default: return {};
        }
    }();
    entry.residue_computed = true;
    return entry.polynomial_residue;
}

} // namespace lmcas::semantics::detail
