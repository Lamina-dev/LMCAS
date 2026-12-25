#include "reasoning.hpp"
#include "relations_internal.hpp"
#include "units/quantity_internal.hpp"
#include "numeric/rounding_internal.hpp"
#include "core/profile.hpp"

namespace lmcas::semantics::detail {

bool Reasoning::has_approximation(const Expression &expression) {
    take(execution_.step());
    return lmcas::detail::ExpressionAccess::get(expression)->has_approximation;
}

Facts Reasoning::infer_value(const Expression &expression) {
    LMCAS_PROFILE_SCOPE(InferValue);
    const auto *node = lmcas::detail::ExpressionAccess::get(expression);
    if (expression.kind() == Kind::Piecewise) return piecewise_facts(expression);
    if (const auto *info = expression.quantity()) {
        take(lmcas::detail::validate_quantity_info(*info, execution_));
        return infer(take(expression.child(0)));
    }
    if (node->has_quantity) {
        auto dimension = units::dimension_of(expression, context());
        if (!dimension) {
            if (dimension.error().code == ErrorCode::Domain)
                return {undefined, expression.precision() != 0};
            throw dimension.error();
        }
        if (!dimension.value()) return {all, expression.precision() != 0};
    }
    const auto properties = expression.number_properties();
    if (properties) {
        unsigned values = zero;
        if (!properties->finite)
            values = properties->signbit ? negative_infinity : positive_infinity;
        else if (!properties->zero)
            values = properties->signbit ? (properties->integer ? negative_integer : negative_fraction)
                                         : (properties->integer ? positive_integer : positive_fraction);
        return {values, expression.precision() != 0};
    }
    if (const auto *root = lmcas::detail::algebraic(expression)) {
        const auto &facts = root->properties();
        if (!facts.real) return {nonreal, false};
        if (!facts.sign) return {zero, false};
        return {facts.sign < 0 ? (facts.integer ? negative_integer : negative_fraction) :
            (facts.integer ? positive_integer : positive_fraction), false};
    }
    if (expression.kind() == Kind::Symbol) {
        for (auto scope = lmcas::detail::AssumptionScope::current(context()); scope != scoped_facts_.base_scope(); scope = scope->parent())
            if (scope->variable() && same(expression, *scope->variable()))
                return {scope->domain() == BindingDomain::Integer ? integral :
                    scope->domain() == BindingDomain::Real ? real :
                    scope->domain() == BindingDomain::Value ? defined : finite, false};
        return {expression.symbol_domain() == SymbolDomain::Value ? defined : finite, false};
    }
    if (expression.kind() == Kind::NaryAdd || expression.kind() == Kind::NaryMultiply) {
        auto children = take(lmcas::detail::map_children(
            lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(expression))->children,
            [](const Expression &child) -> Outcome<Expression> { return child; }));
        auto result = take(lmcas::detail::evaluate_nary(expression.kind(), std::move(children), execution_));
        if (result.kind() != Kind::NaryAdd && result.kind() != Kind::NaryMultiply) return infer(result);
        bool finite_children = true, defined_children = true;
        for (std::size_t i = 0; i < expression.child_count(); ++i) {
            const auto child = infer(take(expression.child(i)));
            if (child.values == undefined) return {undefined, has_approximation(expression)};
            finite_children = finite_children && child.is(Property::Finite);
            defined_children = defined_children && child.is(Property::Defined);
        }
        return {finite_children ? finite :
            (defined_children && expression.shape() && expression.shape()->kind != ShapeKind::Scalar ? defined : all),
            has_approximation(expression)};
    }
    if (expression.kind() == Kind::Primitive) {
        const auto point = infer(take(expression.child(1)));
        const auto property = expression.binding_scope()->domain == BindingDomain::Real ?
            Property::Real : Property::Finite;
        if (verdict(point.values, property) == Verdict::Disproven)
            return {undefined, has_approximation(expression)};
        return {undefined | finite, has_approximation(expression)};
    }
    if (expression.binding_scope()) {
        // A visible premise can settle a structural query without running the task.
        if (scoped_facts_.structural()) return {all, has_approximation(expression)};
        if (expression.kind() != Kind::Quantifier) return binding_facts(expression);
    }
    if (expression.shape() && expression.shape()->kind == ShapeKind::Proposition) {
        const auto domain = take(lmcas::detail::proposition_defined(expression, context()));
        return {domain == Verdict::Proven ? defined : domain == Verdict::Disproven ? undefined : all,
                expression.kind() == Kind::Quantifier ? has_approximation(expression) : expression.precision() != 0};
    }
    if (expression.symbolic_function()) {
        Facts result{expression.symbolic_function()->result_domain() == SymbolDomain::Value ? all : undefined | finite, false};
        for (std::size_t i = 0; i < expression.child_count(); ++i) {
            const auto child = infer(take(expression.child(i)));
            result.approximate = result.approximate || child.approximate;
            if (child.values == undefined) result.values = undefined;
        }
        return result;
    }
    if (!expression.shape() || expression.shape()->kind != ShapeKind::Scalar) {
        unsigned values = expression.shape() ? defined : all;
        bool approximate = expression.precision() != 0;
        for (std::size_t i = 0; i < expression.child_count(); ++i) {
            const auto child = infer(take(expression.child(i)));
            approximate = approximate || child.approximate;
            if (child.values == undefined) values = undefined;
            else if (child.values & undefined) values |= undefined;
            if (expression.kind() == Kind::Interval) {
                const auto endpoint = verdict(child.values, Property::ExtendedReal);
                if (endpoint == Verdict::Disproven) values = undefined;
                else if (endpoint == Verdict::Undetermined) values |= undefined;
            }
            if (expression.kind() == Kind::Divide && i == 1) {
                const auto divisor = verdict(child.values, Property::Nonzero);
                if (divisor == Verdict::Disproven) values = undefined;
                else if (divisor == Verdict::Undetermined) values |= undefined;
            }
        }
        return {values, approximate};
    }
    const auto a_expression = take(expression.child(0));
    const auto a = infer(a_expression);
    if (expression.kind() == Kind::Call)
        return expression.child_count() == 1 && *expression.function() != Function::Max &&
            *expression.function() != Function::Min ? call_facts(*expression.function(), a_expression, a) :
            call_facts(expression);
    if (expression.kind() == Kind::Negate) {
        unsigned values = a.values & (undefined | nonreal | zero);
        if (a.values & negative_integer) values |= positive_integer;
        if (a.values & negative_fraction) values |= positive_fraction;
        if (a.values & positive_integer) values |= negative_integer;
        if (a.values & positive_fraction) values |= negative_fraction;
        if (a.values & negative_infinity) values |= positive_infinity;
        if (a.values & positive_infinity) values |= negative_infinity;
        return {values, a.approximate};
    }
    if (expression.kind() == Kind::Approximate || expression.kind() == Kind::RoundResult) {
        // Rounding may turn a nonzero value into zero or a fraction into an integer.
        unsigned values = a.values & (undefined | nonreal | zero | infinite);
        if (a.values & negative) values |= negative | zero;
        if (a.values & positive) values |= positive | zero;
        return {values, true};
    }
    const auto b_expression = take(expression.child(1));
    const auto b = infer(b_expression);
    if ((expression.kind() == Kind::Divide && b.values == zero) ||
        (expression.kind() == Kind::Power && a.values == zero &&
         (b.values & ~(zero | negative | undefined)) == 0))
        return {undefined, a.approximate || b.approximate};
    if (expression.kind() == Kind::Power) {
        const auto *base = lmcas::detail::number(a_expression);
        const auto *exponent = lmcas::detail::number(b_expression);
        if (base && exponent) {
            const auto result = take(lmcas::detail::extended_power_class(*base, *exponent, execution_));
            if (result != lmcas::detail::ExtendedResult::Finite)
                return {extended_values(result), a.approximate || b.approximate};
        }
    }
    if (!a.approximate && !b.approximate && !((a.values | b.values) & infinite) &&
        expression.kind() != Kind::Power && can_fold(expression.kind(), a_expression, b_expression))
        return infer(fold(expression.kind(), a_expression, b_expression));
    if (a.values == undefined || b.values == undefined) return {undefined, a.approximate || b.approximate};
    unsigned values = 0;
    if ((expression.kind() == Kind::Add || expression.kind() == Kind::Subtract ||
         expression.kind() == Kind::Multiply) &&
        (a.values & defined) == finite && (b.values & defined) == finite) {
        values = finite;
    } else {
        for (unsigned av = nonreal; av <= positive_infinity; av <<= 1U)
            if (a.values & av)
                for (unsigned bv = nonreal; bv <= positive_infinity; bv <<= 1U)
                    if (b.values & bv) values |= binary_values(expression.kind(), av, bv, a_expression, b_expression);
    }
    if ((a.values | b.values) & undefined) values |= undefined;
    const bool approximate = a.approximate || b.approximate;
    if (!approximate &&
        (expression.kind() == Kind::Subtract || expression.kind() == Kind::Divide) && same(a_expression, b_expression)) {
        values = a.values & (undefined | infinite) ? undefined : 0;
        if (expression.kind() == Kind::Subtract) {
            if (a.values & finite) values |= zero;
        } else {
            if (a.values & zero) values |= undefined;
            if (a.values & (finite & ~zero)) values |= positive_integer;
        }
    } else if (!approximate && expression.kind() == Kind::Subtract &&
               a.is(Property::Finite) && b.is(Property::Finite) &&
               (lmcas::detail::algebraic(a_expression) || lmcas::detail::algebraic(b_expression))) {
        // Numeric identity compares closed values, not symbolic inequivalence.
        const auto identity = take(lmcas::detail::numeric_identity(a_expression, b_expression, execution_));
        if (identity) values = *identity ? zero : values & ~zero;
    }
    if (!approximate && expression.kind() == Kind::Multiply && same(a_expression, b_expression) && a.is(Property::Real)) {
        values &= undefined;
        if (a.values & zero) values |= zero;
        if (a.values & (real & ~zero)) values |= a.is(Property::Integer) ? positive_integer : positive;
    }
    if (!approximate && (values & zero) && (values & ~zero) &&
        (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract) &&
        a.is(Property::Finite) && b.is(Property::Finite)) {
        // Factoring exposes the premises on both sides of a quadratic interval.
        if (const auto factored = square_difference(expression.kind(), a_expression, b_expression))
            values &= factored->values;
    }
    if (!approximate && expression.kind() == Kind::Subtract)
        if (const auto ordered = exponential_difference(a_expression, b_expression))
            values &= ordered->values;
    if (!approximate && (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract)) {
        const Expression *call = nullptr;
        if ((expression.kind() == Kind::Add && number_is(b_expression, 1)) ||
            (expression.kind() == Kind::Subtract && number_is(b_expression, -1)))
            call = &a_expression;
        else if (expression.kind() == Kind::Add && number_is(a_expression, 1))
            call = &b_expression;
        if (call && (call->function() == Function::LambertW || call->function() == Function::LambertWMinusOne)) {
            const auto argument = take(call->child(0));
            if (const auto sign = lambert_offset_sign(*call->function(), argument, infer(argument)))
                values &= *sign;
        }
    }
    if (!approximate && (expression.kind() == Kind::Add || expression.kind() == Kind::Subtract) &&
        (values & zero) && (values & ~zero) && a.is(Property::Real) && b.is(Property::Real)) {
        const auto angle = take(lmcas::detail::circular_angle_combination(
            expression.kind(), a_expression, b_expression, execution_));
        if (angle) values &= angle->is_zero() ? zero : angle->is_negative() ? negative : positive;
    }
    if (approximate && values != undefined && expression.kind() != Kind::Complex) {
        if (values & negative) values |= negative | zero;
        if (values & positive) values |= positive | zero;
        if (values & nonreal) values |= finite;
    }
    return {values, approximate};
}

std::optional<unsigned> Reasoning::lambert_offset_sign(Function function, const Expression &argument, Facts input) {
    if (input.approximate || !input.is(Property::Real)) return {};
    if (argument.kind() == Kind::Complex) {
        const auto ordinate = take(argument.child(1)).number_properties();
        if (!ordinate || !ordinate->zero) return {};
        if (function == Function::LambertWMinusOne && ordinate->signbit)
            return input.is(Property::Nonzero) ? std::optional<unsigned>(nonreal) : std::nullopt;
        return lambert_offset_sign(function, take(argument.child(0)), input);
    }
    if (function == Function::LambertW &&
        (input.values & ~(zero | positive)) == 0) return positive;
    if (function == Function::LambertWMinusOne &&
        !is(take(negate(argument, context())), Property::Positive)) return {};
    const auto edge = take(apply(Function::Exp, take(integer(-1, context())), context()));
    const auto distance = take(add(argument, edge, context()));
    const auto margin = infer(distance);
    const auto interior = function == Function::LambertW ? positive : negative;
    if (margin.is(Property::Positive)) return interior;
    if (margin.values == zero) return zero;
    if (margin.is(Property::Negative)) return nonreal;
    if (!scoped_facts_.structural() && !lmcas::detail::ExpressionAccess::get(argument)->has_symbol) {
        // An algebraic argument cannot coincide with -1/e. Other closed
        // expressions may represent the endpoint without simplifying to it.
        const bool algebraic = argument.kind() == Kind::Number || argument.kind() == Kind::AlgebraicRoot;
        const auto sign = take(lmcas::detail::enclose_closed_real_sign(distance, execution_, algebraic));
        if (sign) return *sign < 0 ? nonreal : *sign > 0 ? interior : zero;
    }
    if (margin.is(Property::Nonnegative)) return interior | zero;
    return {};
}

std::optional<Facts> Reasoning::exponential_difference(const Expression &a, const Expression &b) {
    if (a.function() != Function::Exp && b.function() != Function::Exp) return {};
    if (a.function() != Function::Exp && !number_is(a, 1)) return {};
    if (b.function() != Function::Exp && !number_is(b, 1)) return {};
    const auto left = a.function() == Function::Exp ? take(a.child(0)) : take(integer(0, context()));
    const auto right = b.function() == Function::Exp ? take(b.child(0)) : take(integer(0, context()));
    if (!is(left, Property::Real) || !is(right, Property::Real)) return {};
    const auto difference = infer(take(subtract(left, right, context())));
    unsigned signs = difference.values & zero;
    if (difference.values & negative) signs |= negative;
    if (difference.values & positive) signs |= positive;
    return Facts{signs, false};
}

std::optional<std::pair<Expression, Expression>> Reasoning::square_difference_bases(
    Kind kind, Expression a, Expression b) {
    LMCAS_PROFILE_SCOPE(SquareDifferenceBases);
    bool negative_a = false, negative_b = kind == Kind::Subtract;
    const auto root = [&](Expression term, bool &negative) -> std::optional<Expression> {
        if (term.kind() == Kind::Negate) {
            negative = !negative;
            term = take(term.child(0));
        } else if (term.kind() == Kind::Multiply) {
            const auto left = take(term.child(0)), right = take(term.child(1));
            if (number_is(left, -1) || number_is(right, -1)) {
                negative = !negative;
                term = number_is(left, -1) ? right : left;
            }
        }
        if (term.kind() == Kind::Power && number_is(take(term.child(1)), 2))
            return take(term.child(0));
        if (term.kind() == Kind::Power) {
            const auto exponent = take(term.child(1));
            const auto *number = lmcas::detail::number(exponent);
            if (number && number->is_integer() && number->is_finite() &&
                !number->is_approximate() && !number->is_negative() && !number->is_zero()) {
                auto halves = take(lmcas::detail::Number::integer_divmod(*number,
                    take(lmcas::detail::Number::integer(2, execution_)), execution_));
                if (halves[1].is_zero()) {
                    const auto half = take(lmcas::detail::make_number(std::move(halves[0]), execution_));
                    return take(lmcas::detail::binary(Kind::Power, take(term.child(0)), half, execution_));
                }
            }
        }
        if (term.kind() == Kind::Multiply && same(take(term.child(0)), take(term.child(1))))
            return take(term.child(0));
        if (const auto *number = lmcas::detail::number(term); number && number->is_finite()) {
            auto magnitude = number->is_negative() ? std::optional<lmcas::detail::Number>{take(number->negate(execution_))} :
                std::nullopt;
            negative = negative != number->is_negative();
            auto exact = take((magnitude ? *magnitude : *number).exact_square_root(execution_));
            if (exact) return take(lmcas::detail::make_number(std::move(*exact), execution_));
        }
        return {};
    };
    auto left = root(std::move(a), negative_a);
    if (!left) return {};
    auto right = root(std::move(b), negative_b);
    if (!right || negative_a == negative_b) return {};
    if (negative_a) std::swap(left, right);
    return std::make_pair(std::move(*left), std::move(*right));
}

std::optional<Facts> Reasoning::square_difference(Kind kind, Expression a, Expression b) {
    LMCAS_PROFILE_SCOPE(SquareDifference);
    const auto bases = square_difference_bases(kind, std::move(a), std::move(b));
    if (!bases) return {};
    const auto difference = take(lmcas::detail::make_compound(Kind::Subtract,
        {bases->first, bases->second}, 0, 0, 0, execution_));
    const auto sum = take(lmcas::detail::make_compound(Kind::Add,
        {bases->first, bases->second}, 0, 0, 0, execution_));
    return infer(take(lmcas::detail::make_compound(Kind::Multiply, {difference, sum}, 0, 0, 0, execution_)));
}

unsigned Reasoning::extended_values(lmcas::detail::ExtendedResult result) {
    using Result = lmcas::detail::ExtendedResult;
    switch (result) {
    case Result::PositiveZero:
    case Result::NegativeZero: return zero;
    case Result::One: return positive_integer;
    case Result::PositiveInfinity: return positive_infinity;
    case Result::NegativeInfinity: return negative_infinity;
    case Result::Undefined: return undefined;
    case Result::Finite: break;
    }
    throw Failure{ErrorCode::InternalInvariant, "expected extended arithmetic result"};
}

lmcas::detail::ExtendedOperand Reasoning::extended_operand(unsigned category) {
    return {static_cast<bool>(category & infinite),
            static_cast<bool>(category & (negative | negative_infinity)),
            category == zero, category != nonreal};
}

unsigned Reasoning::binary_values(Kind kind, unsigned a, unsigned b, const Expression &base,
    const Expression &exponent) {
    take(execution_.step());
    if ((a | b) & infinite) {
        using Binary = lmcas::detail::NumericBinary;
        std::optional<Binary> operation;
        switch (kind) {
        case Kind::Add: operation = Binary::Add; break;
        case Kind::Subtract: operation = Binary::Subtract; break;
        case Kind::Multiply: operation = Binary::Multiply; break;
        case Kind::Divide: operation = Binary::Divide; break;
        case Kind::Complex: return undefined;
        case Kind::Power:
            if (a & infinite) {
                if (const auto *number = lmcas::detail::number(exponent)) {
                    const auto endpoint = take(lmcas::detail::Number::infinity(
                        a == negative_infinity ? InfinitySign::Negative : InfinitySign::Positive, execution_));
                    return extended_values(take(lmcas::detail::extended_power_class(endpoint, *number, execution_)));
                }
            }
            if (b & infinite) {
                if (const auto *number = lmcas::detail::number(base)) {
                    const auto endpoint = take(lmcas::detail::Number::infinity(
                        b == negative_infinity ? InfinitySign::Negative : InfinitySign::Positive, execution_));
                    return extended_values(take(lmcas::detail::extended_power_class(*number, endpoint, execution_)));
                }
            }
            // An abstract finite base may lie on either side of one.
            return a == nonreal || b == nonreal ? undefined : undefined | extended_real;
        default: throw Failure{ErrorCode::InternalInvariant, "unexpected extended arithmetic kind"};
        }
        return extended_values(lmcas::detail::extended_arithmetic(*operation, extended_operand(a), extended_operand(b)));
    }
    switch (kind) {
    case Kind::Complex:
        if (a == nonreal || b == nonreal) return undefined;
        return b == zero ? a : nonreal;
    case Kind::Add:
    case Kind::Subtract: {
        if (kind == Kind::Subtract) b = opposite(b);
        if (a == zero) return b;
        if (b == zero) return a;
        if (a == nonreal && b == nonreal) return finite;
        if (a == nonreal || b == nonreal) return nonreal;
        const bool integers = (a & integral) && (b & integral);
        if ((a & negative) && (b & negative)) return integers ? negative_integer : negative;
        if ((a & positive) && (b & positive)) return integers ? positive_integer : positive;
        // Opposite nonzero integer signs: a unit cannot outweigh the other term.
        if (integers) {
            if (number_is(base, a == positive_integer ? 1 : -1)) return zero | b;
            if (number_is(exponent, (b == positive_integer) != (kind == Kind::Subtract) ? 1 : -1))
                return zero | a;
        }
        return integers ? integral : real;
    }
    case Kind::Multiply:
    case Kind::Divide: {
        if (kind == Kind::Divide && b == zero) return undefined;
        if (a == zero || b == zero) return zero;
        if (a == nonreal && b == nonreal) return finite & ~zero;
        if (a == nonreal || b == nonreal) return nonreal;
        const bool negative_result = static_cast<bool>(a & negative) != static_cast<bool>(b & negative);
        const bool integers = kind == Kind::Multiply && (a & integral) && (b & integral);
        return negative_result ? (integers ? negative_integer : negative) : (integers ? positive_integer : positive);
    }
    case Kind::Power: {
        if (a == zero) {
            if (b != nonreal) return b & positive ? zero : undefined;
            const auto allowed = positive_real_part(exponent);
            return allowed == Verdict::Proven ? zero :
                   allowed == Verdict::Disproven ? undefined : zero | undefined;
        }
        if (b == zero) return positive_integer;
        if (a == nonreal || b == nonreal) return finite & ~zero;
        if (a & positive) {
            if ((a & integral) && b == positive_integer) return positive_integer;
            return positive;
        }
        if (!(b & integral)) return nonreal;
        if (exponent.number_properties() && exponent.precision() == 0) {
            auto half = take(divide(exponent, take(integer(2, context())), context()));
            const auto half_properties = half.number_properties();
            if (half_properties && half_properties->integer)
                return (a & integral) && b == positive_integer ? positive_integer : positive;
            return (a & integral) && b == positive_integer ? negative_integer : negative;
        }
        return (a & integral) && b == positive_integer ? negative_integer | positive_integer : real & ~zero;
    }
    default: throw Failure{ErrorCode::InternalInvariant, "unexpected scalar arithmetic kind"};
    }
}

unsigned Reasoning::opposite(unsigned category) {
    if (category == negative_integer) return positive_integer;
    if (category == negative_fraction) return positive_fraction;
    if (category == positive_integer) return negative_integer;
    if (category == positive_fraction) return negative_fraction;
    if (category == negative_infinity) return positive_infinity;
    if (category == positive_infinity) return negative_infinity;
    return category;
}

} // namespace lmcas::semantics::detail
