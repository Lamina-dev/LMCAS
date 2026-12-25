#include "reasoning.hpp"

namespace lmcas::semantics::detail {

void Reasoning::append(std::vector<Condition> &conditions, const Expression &expression, Property property,
    bool truth, const std::optional<FunctionalScope> &scope) {
    const Condition candidate{expression, property, truth, scope};
    for (const auto &condition : conditions)
        if (take(detail::condition_equal(condition, candidate, execution_))) return;
    take(execution_.step());
    if (conditions.size() >= execution_.limits().max_expansion_terms)
        throw Failure{ErrorCode::ResourceLimit, "semantic condition budget exhausted"};
    std::size_t count = 0;
    for (const auto &condition : conditions) measure(condition, count);
    measure(candidate, count);
    conditions.push_back(candidate);
}

bool Reasoning::require(const Expression &expression, Property property, bool formal,
    std::vector<Condition> &conditions) {
    const auto proof = verdict(property_facts(expression, property).values, property);
    if (proof == Verdict::Proven) return true;
    if (proof == Verdict::Disproven || !formal) return false;
    append(conditions, expression, property);
    return true;
}

bool Reasoning::require_finite(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
    const auto values = property_facts(expression, Property::Finite).values;
    return require(expression, values & infinite ? Property::Finite : Property::Defined, formal, conditions);
}

bool Reasoning::require_finite_nonzero(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
    const auto values = property_facts(expression, Property::Finite).values;
    if (verdict(values, Property::Finite) == Verdict::Disproven) return false;
    return require(expression, Property::Nonzero, formal, conditions) &&
           (!(values & infinite) || require(expression, Property::Finite, formal, conditions));
}

Verdict Reasoning::positive_real_part(const Expression &expression) {
    const auto facts = infer(expression);
    if (facts.is(Property::Real)) return verdict(facts.values, Property::Positive);
    if (expression.kind() == Kind::Complex)
        return verdict(property_facts(take(expression.child(0)), Property::Positive).values, Property::Positive);
    return Verdict::Undetermined;
}

Facts Reasoning::call_facts(const Expression &expression) {
    const auto function = *expression.function();
    if (function == Function::JacobiP) {
        const auto degree = infer(take(expression.child(0)));
        const auto natural = positive_integer | zero;
        if (!(degree.values & natural)) return {undefined, degree.approximate};
        bool uncertain = degree.values & ~natural, approximate = degree.approximate, real_inputs = true;
        for (std::size_t i = 1; i < 4; ++i) {
            const auto child = infer(take(expression.child(i)));
            approximate |= child.approximate;
            if (!(child.values & finite)) return {undefined, approximate};
            uncertain |= (child.values & ~finite) != 0;
            real_inputs &= child.is(Property::Real);
        }
        return {(real_inputs ? real : finite) | (uncertain ? undefined : 0U), approximate};
    }
    if (function == Function::EllipticF || function == Function::EllipticEIncomplete ||
        function == Function::EllipticPi) {
        const auto amplitude = expression.child_count() - 2;
        const auto phi = infer(take(expression.child(amplitude)));
        bool approximate = phi.approximate, uncertain = !phi.is(Property::Real);
        if (!(phi.values & real)) return {undefined, approximate};
        for (std::size_t i = 0; i < expression.child_count(); ++i) {
            if (i == amplitude) continue;
            auto parameter = take(expression.child(i));
            const auto facts = infer(parameter);
            approximate |= facts.approximate;
            if (!(facts.values & real)) return {undefined, approximate};
            if (!facts.is(Property::Real)) uncertain = true;
            else if (phi.values != zero && !facts.is(Property::Nonpositive)) {
                const auto gap = fraction_binary(Kind::Subtract, take(integer(1, context())), parameter);
                if (!infer(gap).is(Property::Positive)) uncertain = true;
            }
        }
        return {(phi.values == zero ? zero : real) | (uncertain ? undefined : 0U), approximate};
    }
    if (function == Function::RootOf) {
        Facts result{finite, false};
        for (std::size_t i = 1; i < expression.child_count(); ++i) {
            const auto coefficient = infer(take(expression.child(i)));
            result.approximate = result.approximate || coefficient.approximate;
            if (!(coefficient.values & finite)) return {undefined, result.approximate};
            if (coefficient.values & ~finite) result.values |= undefined;
            if (i == 1 && !(coefficient.values & zero)) result.values &= ~zero;
        }
        return result;
    }
    if (function == Function::Max || function == Function::Min) {
        unsigned values = 0;
        bool approximate = false, invalid = false, uncertain = false;
        for (std::size_t i = 0; i < expression.child_count(); ++i) {
            const auto child = infer(take(expression.child(i)));
            approximate = approximate || child.approximate;
            values |= child.values & extended_real;
            invalid = invalid || !(child.values & extended_real);
            uncertain = uncertain || (child.values & ~extended_real);
        }
        return {invalid ? undefined : values | (uncertain ? undefined : 0U), approximate};
    }
    const auto left = take(expression.child(0)), right = take(expression.child(1));
    const auto a = infer(left), b = infer(right);
    const bool approximate = a.approximate || b.approximate;
    if (a.values == undefined || b.values == undefined) return {undefined, approximate};
    unsigned values = (a.values | b.values) & undefined;
    if (function == Function::BesselJ) {
        if (!(a.values & integral) || !(b.values & finite)) return {undefined, approximate};
        if ((a.values & ~integral) || (b.values & ~finite)) values |= undefined;
        if (b.values == zero) {
            if (a.values & zero) values |= positive_integer;
            if (a.values & (positive_integer | negative_integer)) values |= zero;
        } else values |= b.is(Property::Real) ? real : finite;
    } else if (function == Function::Rising || (function == Function::Falling && !a.is(Property::Natural))) {
        const auto natural = zero | positive_integer;
        if (!(a.values & finite) || !(b.values & natural)) return {undefined, approximate};
        if ((a.values & ~finite) || (b.values & ~natural)) values |= undefined;
        if (b.values == zero) values |= positive_integer;
        else if (function == Function::Rising && a.is(Property::Positive))
            values |= a.is(Property::Integer) ? positive_integer : positive;
        else if (function == Function::Rising && a.is(Property::Integer) && a.is(Property::Nonpositive) &&
                   left.number_properties() && right.number_properties())
            values |= take(numeric_compare(take(negate(left, context())), right, context())) < 0 ? zero : integral & ~zero;
        else if (a.is(Property::Integer)) values |= integral;
        else values |= a.is(Property::Real) ? real : finite;
    } else if (function == Function::Binomial || function == Function::Falling) {
        // For natural n, falling(n,k) = k! binomial(n,k) has the same sign and support.
        const auto natural = zero | positive_integer;
        if (!(a.values & natural) || !(b.values & natural)) return {undefined, approximate};
        if ((a.values | b.values) & ~natural) values |= undefined;
        if (left.number_properties() && right.number_properties())
            values |= take(numeric_compare(left, right, context())) < 0 ? zero : positive_integer;
        else if (b.values == zero || same(left, right)) values |= positive_integer;
        else if (approximate) values |= natural;
        else if (const auto order = shift_order(left, right)) values |= *order < 0 ? zero : positive_integer;
        else if (!a.is(Property::Natural) || !b.is(Property::Natural)) values |= natural;
        else {
            const auto difference = fraction_binary(Kind::Subtract, left, right);
            auto gap = infer(difference);
            if (!gap.is(Property::Nonnegative) && !gap.is(Property::Negative) &&
                (left.child_count() || right.child_count()))
                gap = infer(take(detail::collect_terms(difference, context())));
            values |= gap.is(Property::Nonnegative) ? positive_integer :
                gap.is(Property::Negative) ? zero : natural;
        }
    } else if (function == Function::Remainder) {
        if (!(a.values & real) || !(b.values & (real & ~zero))) return {undefined, approximate};
        values |= zero | (a.values & negative ? negative : 0U) | (a.values & positive ? positive : 0U);
        if (a.is(Property::Integer) && b.is(Property::Integer)) values &= integral;
        if ((a.values & ~real) || (b.values & ~(real & ~zero))) values |= undefined;
    } else if (function == Function::Atan2) {
        for (unsigned av = nonreal; av <= positive_infinity; av <<= 1U)
            for (unsigned bv = nonreal; bv <= positive_infinity; bv <<= 1U) {
                if (!(a.values & av) || !(b.values & bv)) continue;
                if (av == zero && bv == zero) {
                    const auto norm = take(add(take(multiply(left, left, context())),
                        take(multiply(right, right, context())), context()));
                    if (is(norm, Property::Nonzero)) continue;
                }
                if (!(av & extended_real) || !(bv & extended_real) || (av == zero && bv == zero))
                    values |= undefined;
                else if (bv == positive_infinity && (av & real)) values |= zero;
                else if (av & (negative | negative_infinity)) values |= negative;
                else if (av & (positive | positive_infinity)) values |= positive;
                else if (bv & (positive | positive_infinity)) values |= zero;
                else if (const auto properties = left.number_properties())
                    values |= properties->signbit ? negative : positive;
                else values |= negative | positive;
            }
    } else if (function == Function::Log) {
        if (!(b.values & positive) || number_is(right, 1)) return {undefined, approximate};
        const auto logarithm = call_facts(Function::Ln, left, a);
        values |= logarithm.values;
        if (values & real) {
            const unsigned signs = values & real;
            values &= ~real;
            if (signs & zero) values |= zero;
            if (signs & (negative | positive)) values |= real & ~zero;
        }
        const auto difference = take(subtract(right, take(integer(1, context())), context()));
        if (!b.is(Property::Positive) || !b.is(Property::Finite) ||
            !is(difference, Property::Nonzero)) values |= undefined;
        if (a.values & infinite) values |= undefined;
    } else if (function == Function::Beta) {
        if (a.is(Property::Positive) && a.is(Property::Real) &&
            b.is(Property::Positive) && b.is(Property::Real))
            values |= positive;
        else {
            const auto pole = [](Facts x, Facts y) {
                return (x.values == zero && y.is(Property::Positive) && y.is(Property::Real)) ||
                    (x.values == negative_integer && y.values == positive_fraction);
            };
            if (pole(a, b) || pole(b, a)) return {undefined, approximate};
            const bool regular_a = !(a.values & (undefined | zero | negative_integer | infinite));
            const bool regular_b = !(b.values & (undefined | zero | negative_integer | infinite));
            values |= a.is(Property::Real) && b.is(Property::Real) ? real : finite;
            if (!regular_a || !regular_b) values |= undefined;
        }
    } else {
        throw Failure{ErrorCode::InternalInvariant, "unexpected multiargument function"};
    }
    return {values, approximate};
}

Facts Reasoning::call_facts(Function function, const Expression &argument, Facts input) {
    const auto circular = take(lmcas::detail::circular_image(function, argument, execution_));
    if (circular.pole) return {undefined, input.approximate};
    if (circular.value) return infer(*circular.value);
    const auto special = function == Function::Factorial ? std::nullopt :
        take(lmcas::detail::special_function_image(function, argument, execution_));
    if (special) {
        auto result = infer(*special);
        result.approximate = result.approximate || input.approximate;
        return result;
    }
    if (function == Function::Sign || function == Function::Floor ||
        function == Function::Ceil || function == Function::Round) {
        const auto parts = take(lmcas::detail::numeric_parts(argument, execution_));
        if (parts.real && (!parts.imaginary || parts.imaginary->is_zero()) && parts.real->is_finite()) {
            const auto result = take(parts.real->integer_image(function, execution_));
            return {result.is_zero() ? zero : result.is_negative() ? negative_integer : positive_integer,
                    input.approximate};
        }
    }
    if (circular.sign)
        return {*circular.sign < 0 ? negative : *circular.sign > 0 ? positive : zero, input.approximate};
    if ((function == Function::Asin || function == Function::Acos) && input.is(Property::Real) &&
        !argument.number_properties() && !input.approximate) {
        const auto one = take(integer(1, context()));
        if (infer(take(subtract(one, argument, context()))).is(Property::Nonnegative) &&
            infer(take(add(one, argument, context()))).is(Property::Nonnegative))
            return {function == Function::Asin ? real : zero | positive, false};
    }
    if ((function == Function::Zeta || function == Function::EllipticE ||
         function == Function::EllipticK || function == Function::Li) && input.is(Property::Real)) {
        const auto x = argument.kind() == Kind::Complex ? take(argument.child(0)) : argument;
        const auto one = take(integer(1, context()));
        const auto offset = infer(take(subtract(x, one, context())));
        if (offset.values == zero)
            return {function == Function::EllipticE ? positive_integer : undefined, input.approximate};
        if (function == Function::Zeta && offset.is(Property::Nonzero)) {
            if (offset.is(Property::Positive)) return {positive, input.approximate};
            if (!input.is(Property::Nonnegative)) return {real, input.approximate};
            return {offset.is(Property::Negative) ? negative : negative | positive, input.approximate};
        }
        if (function == Function::Li && input.is(Property::Positive)) {
            if (offset.is(Property::Negative))
                return {argument.kind() == Kind::Complex ? nonreal : negative, input.approximate};
            if (offset.is(Property::Positive)) return {real, input.approximate};
        }
        if (function == Function::EllipticE || function == Function::EllipticK) {
            if (offset.is(Property::Positive)) return {nonreal, input.approximate};
            if (offset.is(Property::Negative)) return {positive, input.approximate};
            const auto complement = infer(take(subtract(one, x, context())));
            if (complement.is(Property::Positive) ||
                (function == Function::EllipticE && complement.is(Property::Nonnegative)))
                return {positive, input.approximate};
        }
    }
    if (function == Function::LambertW || function == Function::LambertWMinusOne) {
        if (const auto offset = lambert_offset_sign(function, argument, input)) {
            if (*offset == nonreal) return {nonreal, false};
            if (*offset == zero) return {negative_integer, false};
            if (function == Function::LambertWMinusOne) return {negative, false};
            const auto below = (*offset & zero) ? negative : negative_fraction;
            return {(input.values & zero) | ((input.values & negative) ? below : 0U) |
                ((input.values & positive) ? positive : 0U), false};
        }
    }
    unsigned values = input.values & undefined;
    const bool algebraic_argument = argument.kind() == Kind::Number || argument.kind() == Kind::AlgebraicRoot ||
        (argument.kind() == Kind::Complex && take(lmcas::detail::numeric_parts(argument, execution_)).real);
    for (unsigned category = nonreal; category <= positive_infinity; category <<= 1U) {
        if (!(input.values & category)) continue;
        if (category & infinite) {
            using Value = lmcas::detail::InfiniteFunctionValue;
            switch (lmcas::detail::infinite_function_value(function, category == negative_infinity)) {
            case Value::Undefined: values |= undefined; break;
            case Value::Zero: values |= zero; break;
            case Value::PositiveInfinity: values |= positive_infinity; break;
            case Value::NegativeInfinity: values |= negative_infinity; break;
            case Value::One: values |= positive_integer; break;
            case Value::Two: values |= positive_integer; break;
            case Value::NegativeOne: values |= negative_integer; break;
            case Value::HalfPi: values |= category == negative_infinity ? negative : positive; break;
            }
            continue;
        }
        const bool algebraic = algebraic_argument || (category & integral);
        switch (function) {
        case Function::Sin:
            values |= category == zero ? zero : category == nonreal ?
                (algebraic ? finite & ~zero : finite) : algebraic ? real & ~zero : real;
            break;
        case Function::Cos:
            values |= category == zero ? positive_integer : category == nonreal ?
                (algebraic ? finite & ~zero : finite) : algebraic ? real & ~zero : real;
            break;
        case Function::Tan:
        case Function::Cot:
        case Function::Sec:
        case Function::Csc:
            if (category == zero)
                values |= function == Function::Tan ? zero : function == Function::Sec ? positive_integer : undefined;
            else if (category == nonreal)
                values |= function == Function::Tan || function == Function::Cot ? nonreal : finite & ~zero;
            else values |= (algebraic ? 0U : undefined) |
                ((function == Function::Sec || function == Function::Csc || algebraic) ? real & ~zero : real);
            break;
        case Function::Sinh:
        case Function::Tanh:
        case Function::Asinh:
            if (category == zero) values |= zero;
            else if (category == nonreal)
                values |= function == Function::Asinh ? nonreal : algebraic ? finite & ~zero :
                    function == Function::Tanh ? finite | undefined : finite;
            else values |= category & negative ? negative : positive;
            break;
        case Function::Cosh:
            values |= category == zero ? positive_integer : category == nonreal ?
                (algebraic ? finite & ~zero : finite) : positive;
            break;
        case Function::Acosh:
            if (category == nonreal || (category & negative) || category == zero) values |= nonreal;
            else if (argument.number_properties()) {
                const auto order = take(numeric_compare(argument, take(integer(1, context())), context()));
                values |= order == 0 ? zero : order > 0 ? positive : nonreal;
            } else values |= finite;
            break;
        case Function::Atanh:
            if (category == zero) values |= zero;
            else if (category == nonreal) values |= nonreal;
            else if (argument.number_properties()) {
                const auto low = take(numeric_compare(argument, take(integer(-1, context())), context()));
                const auto high = take(numeric_compare(argument, take(integer(1, context())), context()));
                values |= low == 0 || high == 0 ? undefined : low < 0 || high > 0 ? nonreal :
                    category & negative ? negative : positive;
            } else values |= finite | ((category & integral) ? undefined : 0U);
            break;
        case Function::Expm1:
            values |= category == zero ? zero : category == nonreal ? finite :
                category & negative ? negative : positive;
            break;
        case Function::Log1p:
            if (category == zero) values |= zero;
            else if (category == nonreal) values |= nonreal;
            else if (category & positive) values |= positive;
            else if (argument.number_properties()) {
                const auto order = take(numeric_compare(argument, take(integer(-1, context())), context()));
                values |= order == 0 ? undefined : order < 0 ? nonreal : negative;
            } else values |= negative | nonreal | ((category & integral) ? undefined : 0U);
            break;
        case Function::Asin:
        case Function::Acos:
            if (category == zero) values |= function == Function::Asin ? zero : positive;
            else if (category == nonreal) values |= finite;
            else if (argument.number_properties()) {
                const auto low = take(numeric_compare(argument, take(integer(-1, context())), context()));
                const auto high = take(numeric_compare(argument, take(integer(1, context())), context()));
                if (low < 0 || high > 0) values |= nonreal;
                else if (function == Function::Asin) values |= category == zero ? zero : category & negative ? negative : positive;
                else values |= high == 0 ? zero : positive;
            } else values |= finite;
            break;
        case Function::Atan:
            if (category == nonreal) {
                const auto parts = take(lmcas::detail::numeric_parts(argument, execution_));
                if (parts.real && parts.imaginary) {
                    const auto one = take(Number::integer(1, execution_));
                    const auto minus_one = take(Number::integer(-1, execution_));
                    values |= parts.real->is_zero() &&
                        (take(parts.imaginary->compare(one, execution_)) == 0 ||
                         take(parts.imaginary->compare(minus_one, execution_)) == 0) ? undefined : finite;
                } else values |= undefined | finite;
            } else values |= category == zero ? zero : category & negative ? negative : positive;
            break;
        case Function::Exp:
            values |= category == zero ? positive_integer : category == nonreal ? finite & ~zero : positive;
            break;
        case Function::Ln:
        case Function::Log10:
            if (category == zero) values |= undefined;
            else if (category == nonreal || (category & negative)) values |= nonreal;
            else if (argument.number_properties()) {
                const auto comparison = take(numeric_compare(argument, take(integer(1, context())), context()));
                values |= comparison == 0 ? zero : comparison < 0 ? negative : positive;
            } else values |= real;
            break;
        case Function::Sqrt:
            values |= category == zero ? zero : category & positive ? positive : nonreal;
            break;
        case Function::Abs:
            values |= category == zero ? zero : category & integral ? positive_integer : positive;
            break;
        case Function::RealPart:
            values |= category == nonreal ? real : category;
            break;
        case Function::ImagPart:
            values |= category == nonreal ? real & ~zero : zero;
            break;
        case Function::Conjugate:
            values |= category;
            break;
        case Function::Arg:
            values |= category == zero ? undefined : category & positive ? zero :
                category & negative ? positive : real & ~zero;
            break;
        case Function::Erf:
        case Function::Si:
            values |= category == zero ? zero : category == nonreal ? finite :
                category & negative ? negative : positive;
            break;
        case Function::Zeta:
            if (category == nonreal) values |= finite;
            else if (category != positive_integer) values |= real;
            else if (argument.number_properties()) values |= number_is(argument, 1) ? undefined : positive;
            else values |= positive | undefined;
            break;
        case Function::EllipticE:
        case Function::EllipticK:
            if (category == nonreal) values |= finite;
            else if (category & (negative | zero)) values |= positive;
            else if (argument.number_properties()) {
                const auto order = take(numeric_compare(argument, take(integer(1, context())), context()));
                if (order > 0) values |= nonreal;
                else if (order == 0 && function == Function::EllipticK) values |= undefined;
                else values |= positive;
            } else values |= positive | nonreal | (function == Function::EllipticK ? undefined : 0U);
            break;
        case Function::Erfc:
            values |= category == nonreal ? finite : category == zero ? positive_integer : positive;
            break;
        case Function::Ei:
            values |= category == zero ? undefined : category == nonreal ? finite :
                category & negative ? (argument.kind() == Kind::Complex ? nonreal : negative) : real;
            break;
        case Function::E1:
            values |= category == zero ? undefined : category & negative ? nonreal :
                category == nonreal ? finite : positive;
            break;
        case Function::Ci:
            values |= category == zero ? undefined : category & negative ? nonreal :
                category == nonreal ? finite : real;
            break;
        case Function::Li:
            if (category == zero || number_is(argument, 1)) values |= undefined;
            else if (category & positive) {
                if (argument.kind() == Kind::Complex) values |= finite | undefined;
                else if (argument.number_properties()) values |= real;
                else {
                    const auto offset = infer(take(subtract(argument, take(integer(1, context())), context())));
                    if (offset.values == zero) values |= undefined;
                    else if (offset.is(Property::Nonzero)) values |= real;
                    else {
                        const auto logarithm = infer(take(apply(Function::Ln, argument, context())));
                        if (logarithm.values == zero) values |= undefined;
                        else values |= real | (logarithm.is(Property::Nonzero) ? 0U : undefined);
                    }
                }
            }
            else values |= finite;
            break;
        case Function::Gamma:
        case Function::LogGamma:
        case Function::Digamma:
            if (category == zero || category == negative_integer) values |= undefined;
            else if (function == Function::Gamma)
                values |= category & positive ? positive : category == negative_fraction ? real & ~zero : finite & ~zero;
            else if (function == Function::LogGamma)
                values |= category & positive ? (number_is(argument, 1) || number_is(argument, 2) ? zero : real) : finite;
            else values |= category == nonreal ? finite : real;
            break;
        case Function::LambertW:
            values |= category == zero ? zero : category == nonreal ? nonreal :
                category & positive ? positive : finite & ~zero;
            break;
        case Function::LambertWMinusOne:
            values |= category == zero ? undefined : category & (positive | nonreal) ? nonreal : finite & ~zero;
            break;
        case Function::Sign:
            values |= category == nonreal ? undefined : category == zero ? zero :
                category & negative ? negative_integer : positive_integer;
            break;
        case Function::Floor:
        case Function::Ceil:
        case Function::Round:
            if (category == nonreal) values |= undefined;
            else if (category & integral) values |= category;
            else if (category & negative)
                values |= negative_integer | (function == Function::Floor ? 0U : zero);
            else values |= positive_integer | (function == Function::Ceil ? 0U : zero);
            break;
        case Function::Factorial:
            values |= category == zero || category == positive_integer ? positive_integer : undefined;
            break;
        case Function::BesselJ:
        case Function::Binomial:
        case Function::Rising:
        case Function::Falling:
        case Function::JacobiP:
        case Function::EllipticF:
        case Function::EllipticEIncomplete:
        case Function::EllipticPi:
        case Function::Beta:
        case Function::Atan2:
        case Function::Max:
        case Function::Min:
        case Function::Log:
        case Function::Remainder:
        case Function::RootOf:
            throw Failure{ErrorCode::InternalInvariant, "unexpected unary function"};
        }
    }
    if ((values & undefined) && !input.approximate &&
        (function == Function::Tan || function == Function::Cot || function == Function::Sec ||
         function == Function::Csc || function == Function::Tanh)) {
        const auto denominator = take(apply(function == Function::Tanh ? Function::Cosh :
            function == Function::Cot || function == Function::Csc ? Function::Sin : Function::Cos,
            argument, context()));
        if (is(denominator, Property::Nonzero)) values &= ~undefined;
    }
    return {values, input.approximate};
}

} // namespace lmcas::semantics::detail
