#include "reasoning.hpp"
#include "algebra/algebraic_internal.hpp"
#include "units/quantity_internal.hpp"
#include "real_order.hpp"

namespace lmcas::semantics::detail {

Expression Reasoning::rewrite(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
    if (!scoped_facts_.active(context())) return Reasoning(context(), this).rewrite(expression, formal, conditions);
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    // Only unconditional rewrites in this reasoning scope are reusable.
    // Formal reductions may emit premises into a caller-owned list.
    if (formal || scoped_facts_.structural() || matching_hypothesis_ || numeric_hypotheses_ || !conditions.empty() ||
        !expression.child_count() || lmcas::detail::ExpressionAccess::get(expression)->has_approximation)
        return rewrite_value(expression, formal, conditions);
    auto &entry = cached(expression);
    if (entry.simplified) return *entry.simplified;
    auto result = rewrite_value(expression, formal, conditions);
    if (conditions.empty()) entry.simplified = result;
    return result;
}

Expression Reasoning::rewrite_value(const Expression &expression, bool formal, std::vector<Condition> &conditions) {
    if (expression.binding_scope())
        return scoped_facts_.structural() ? expression : rewrite_binding(expression, formal, conditions);
    const auto &node = *lmcas::detail::ExpressionAccess::get(expression);
    const auto algebraic = [&]() -> std::optional<Expression> {
        if (!node.has_algebraic || node.has_approximation || node.has_quantity || !(node.shape == Shape{}) ||
            expression.function() == Function::RootOf || (node.has_symbol && value_binding(context()))) return {};
        auto reduced = take(lmcas::detail::reduce_algebraic(expression, execution_));
        if (!reduced || (!formal && !reduced->conditions.empty())) return {};
        for (const auto &condition : reduced->conditions)
            append(conditions, condition.subject, condition.property, condition.truth, condition.scope);
        return std::move(reduced->expression);
    };
    if (expression.kind() == Kind::NaryAdd || expression.kind() == Kind::NaryMultiply) {
        if (auto result = algebraic()) return std::move(*result);
        auto children = take(lmcas::detail::map_children(
            lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(expression))->children,
            [&](const Expression &child) -> Outcome<Expression> { return rewrite(child, formal, conditions); }));
        auto result = take(lmcas::detail::evaluate_nary(expression.kind(), std::move(children), execution_));
        if ((result.kind() == Kind::NaryAdd || result.kind() == Kind::NaryMultiply) &&
            lmcas::detail::ExpressionAccess::get(result)->intrinsically_finite &&
            !result.precision() && !value_binding(context()))
            result = take(detail::collect_terms(result, context()));
        if (result.kind() != Kind::NaryAdd && result.kind() != Kind::NaryMultiply)
            return rewrite(result, formal, conditions);
        if (result.precision()) return result;
        auto folded = take(result.child(0));
        for (std::size_t i = 1; i < result.child_count(); ++i)
            folded = take(lmcas::detail::binary(result.kind() == Kind::NaryAdd ? Kind::Add : Kind::Multiply,
                std::move(folded), take(result.child(i)), execution_));
        return rewrite(folded, formal, conditions);
    }
    if (expression.kind() == Kind::Piecewise) {
        const auto selected = select_piecewise(expression);
        return selected ? rewrite(take(expression.child(*selected)), formal, conditions) : expression;
    }
    if (expression.kind() == Kind::RoundResult)
        return take(lmcas::detail::round_result(take(expression.child(0)), expression.precision(), execution_));
    auto facts = numeric_hypotheses_ && expression.kind() == Kind::Symbol
        ? infer(expression) : property_facts(expression, Property::Defined);
    if (facts.values & infinite) facts = infer(expression);
    if (facts.values == undefined) throw Failure{ErrorCode::Domain, "expression is undefined"};
    if (numeric_hypotheses_ && expression.kind() == Kind::Symbol) {
        if (facts.values == zero) return take(integer(0, context()));
        if (auto number = known_number(expression)) return std::move(*number);
    }
    if (expression.quantity()) {
        auto child = take(expression.child(0));
        auto value = rewrite(child, formal, conditions);
        return same(child, value) ? expression : rebuild(expression, {std::move(value)});
    }
    if (expression.shape() && expression.shape()->kind == ShapeKind::Proposition) return expression;
    if (const auto *root = lmcas::detail::algebraic(expression)) {
        if (take(root->is_rational(execution_))) return take(root->cartesian(execution_))[0];
        return expression;
    }
    // Declared rounding boundaries retain their evaluation order.
    if (expression.child_count() == 0) return expression;
    if (facts.approximate && expression.shape() && expression.shape()->kind == ShapeKind::Scalar)
        return take(lmcas::detail::evaluate_numeric(expression, expression.precision(), execution_));
    if (expression.shape() && expression.shape()->kind == ShapeKind::Scalar &&
        (facts.values == positive_infinity || facts.values == negative_infinity))
        return take(infinity(facts.values == negative_infinity ? InfinitySign::Negative : InfinitySign::Positive,
                             context()));
    if (auto result = algebraic()) return std::move(*result);
    // A symbolic prefix cannot be a closed quadratic surd.
    if (!facts.approximate && !node.has_symbol && node.shape == Shape{} && node.occurrences > 4 &&
        ((expression.kind() >= Kind::Add && expression.kind() <= Kind::Negate) ||
         expression.function() == Function::Sqrt)) {
        auto reduced = take(lmcas::detail::normalize_real_value(expression, execution_));
        if (reduced && expression.function() == Function::Sqrt &&
            (reduced->kind() == Kind::Add || reduced->kind() == Kind::Subtract))
            return rewrite(*reduced, formal, conditions);
        // Do not rationalize an equally compact quotient: its directed
        // enclosure can be much tighter than the expanded surd product.
        if (reduced && lmcas::detail::ExpressionAccess::get(*reduced)->occurrences < node.occurrences)
            return std::move(*reduced);
    }
    const auto &source = lmcas::detail::compound(node)->children;
    const bool aggregate = !node.shape || node.shape->kind != ShapeKind::Scalar;
    const bool multi_call = node.kind == Kind::Call && !expression.symbolic_function() && source.size() != 1;
    if (aggregate || expression.symbolic_function() || multi_call) {
        std::vector<Expression> children;
        if (aggregate || multi_call) take(execution_.terms(source.size()));
        for (std::size_t i = 0; i < source.size(); ++i) {
            const auto &child = source[i];
            auto result = rewrite(child, formal, conditions);
            if (children.empty() && !same(child, result)) {
                children.reserve(source.size());
                for (std::size_t j = 0; j < i; ++j) children.push_back(source[j]);
                children.push_back(std::move(result));
            } else if (!children.empty()) children.push_back(std::move(result));
        }
        if (multi_call && !aggregate) return rewrite_call(expression, std::move(children), formal, conditions);
        auto rebuilt = children.empty() ? expression : rebuild(expression, std::move(children));
        auto value = take(lmcas::detail::evaluate_aggregate(rebuilt, execution_));
        return same(value, rebuilt) ? std::move(rebuilt) : rewrite(value, formal, conditions);
    }
    if (node.kind == Kind::Multiply && !node.has_symbol && !node.has_approximation && facts.is(Property::Finite) &&
        (source[0].function() == Function::Sin || source[0].function() == Function::Cos) &&
        (source[1].function() == Function::Sin || source[1].function() == Function::Cos)) {
        auto product = take(lmcas::detail::circular_product(source[0], source[1], execution_));
        if (product && lmcas::detail::ExpressionAccess::get(*product)->occurrences < node.occurrences)
            return rewrite(*product, formal, conditions);
    }
    if (node.kind == Kind::Multiply && node.has_algebraic_factor && !expression.precision())
        if (auto combined = algebraic_product(expression, formal, conditions)) return std::move(*combined);
    if (node.kind == Kind::Call && special_cut(*expression.function()) && source[0].kind() == Kind::Complex) {
        // The real principal value and the two banks need not agree.
        const auto &parts = lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(source[0]))->children;
        const auto re = rewrite(parts[0], formal, conditions);
        const auto im = rewrite(parts[1], formal, conditions);
        return rewrite_call(expression, same(re, parts[0]) && same(im, parts[1]) ? source[0] :
            take(complex(re, im, context())), formal, conditions);
    }
    auto a = rewrite(source[0], formal, conditions);
    std::optional<Expression> right;
    if (source.size() != 1) right = rewrite(source[1], formal, conditions);
    if (node.kind == Kind::Power && source[0].kind() == Kind::Complex && a.kind() != Kind::Complex) {
        // A real base denotes the upper bank, but an explicit -0 selects the lower bank.
        const auto side = take(source[0].child(1));
        const auto sign = side.number_properties();
        if (sign && sign->zero && sign->signbit && !is(a, Property::Nonnegative) && !is(*right, Property::Integer))
            a = take(complex(std::move(a), side, context()));
    }
    return rewrite_scalar(expression, std::move(a), std::move(right), facts, formal, conditions);
}

Expression Reasoning::rewrite_scalar(const Expression &expression, Expression a,
    std::optional<Expression> right, Facts facts, bool formal, std::vector<Condition> &conditions) {
    if (expression.child_count() == 1) {
        if (expression.kind() == Kind::Negate) {
            if (a.quantity()) return take(lmcas::detail::quantity_negate(a, context()));
            if (a.kind() == Kind::Negate) return take(a.child(0));
            if (take(lmcas::detail::numeric_parts(a, execution_)).real) return take(negate(a, context()));
            if (!expression.precision() && !a.precision() && a.kind() == Kind::Subtract &&
                !lmcas::detail::ExpressionAccess::get(a)->has_quantity)
                return take(subtract(take(a.child(1)), take(a.child(0)), context()));
            if (a.kind() == Kind::Complex && !a.precision())
                return rewrite(take(complex(take(negate(take(a.child(0)), context())),
                    take(negate(take(a.child(1)), context())), context())), formal, conditions);
            return same(a, take(expression.child(0))) ? expression : take(negate(a, context()));
        }
        if (expression.kind() == Kind::Call) return rewrite_call(expression, a, formal, conditions);
        return expression;
    }
    auto b = std::move(*right);
    if (expression.kind() >= Kind::Add && expression.kind() <= Kind::Power &&
        (a.quantity() || b.quantity()))
        return take(lmcas::detail::quantity_binary(expression.kind(), a, b, context()));
    const auto operation = expression.kind();
    const bool complex_square = operation == Kind::Power && a.kind() == Kind::Complex && number_is(b, 2);
    if (!a.precision() && !b.precision() && (complex_square ||
        (operation >= Kind::Add && operation <= Kind::Divide &&
            (a.kind() == Kind::Complex || b.kind() == Kind::Complex))) &&
        !(take(lmcas::detail::numeric_parts(a, execution_)).real &&
            take(lmcas::detail::numeric_parts(b, execution_)).real) &&
        (a.kind() == Kind::Complex || is(a, Property::Real)) &&
        (b.kind() == Kind::Complex || is(b, Property::Real)) &&
        require_finite(a, formal, conditions) && require_finite(b, formal, conditions) &&
        (operation != Kind::Divide || require(b, Property::Nonzero, formal, conditions))) {
        const auto zero = take(integer(0, context()));
        const auto &right = complex_square ? a : b;
        const auto ar = a.kind() == Kind::Complex ? take(a.child(0)) : a;
        const auto ai = a.kind() == Kind::Complex ? take(a.child(1)) : zero;
        const auto br = right.kind() == Kind::Complex ? take(right.child(0)) : right;
        const auto bi = right.kind() == Kind::Complex ? take(right.child(1)) : zero;
        const auto op = [&](Kind kind, const Expression &left, const Expression &right) {
            return rewrite(take(lmcas::detail::binary(kind, left, right, execution_)), formal, conditions);
        };
        Expression real = zero, imag = zero;
        if (operation == Kind::Add || operation == Kind::Subtract) {
            real = op(operation, ar, br);
            imag = op(operation, ai, bi);
        } else {
            real = op(operation == Kind::Divide ? Kind::Add : Kind::Subtract,
                op(Kind::Multiply, ar, br), op(Kind::Multiply, ai, bi));
            imag = op(operation == Kind::Divide ? Kind::Subtract : Kind::Add,
                op(Kind::Multiply, ai, br), op(Kind::Multiply, ar, bi));
            if (operation == Kind::Divide) {
                const auto norm = op(Kind::Add, op(Kind::Multiply, br, br), op(Kind::Multiply, bi, bi));
                real = op(Kind::Divide, real, norm);
                imag = op(Kind::Divide, imag, norm);
            }
        }
        return rewrite(take(complex(std::move(real), std::move(imag), context())), formal, conditions);
    }
    const bool a_zero = number_is(a, 0), b_zero = number_is(b, 0);
    const bool a_one = number_is(a, 1), b_one = number_is(b, 1);
    const auto condition_count = conditions.size();
    switch (expression.kind()) {
    case Kind::Add:
        if (a_zero) return b;
        if (b_zero) return a;
        if (opposites(a, b) && require_finite(a, formal, conditions)) return take(integer(0, context()));
        if (!expression.precision() && !a.precision() && !b.precision()) {
            for (const bool reverse : {false, true}) {
                const auto &difference = reverse ? b : a;
                const auto &term = reverse ? a : b;
                if (difference.kind() == Kind::Subtract && same(take(difference.child(1)), term) &&
                    require_finite(term, formal, conditions))
                    return take(difference.child(0));
            }
        }
        if (trig_pair(a, b, formal, conditions)) return take(integer(1, context()));
        break;
    case Kind::Subtract:
        if (b_zero) return a;
        if (a_zero) return take(negate(b, context()));
        if (same(a, b) && require_finite(a, formal, conditions)) return take(integer(0, context()));
        if (!a.precision() && !b.precision() && a.kind() == Kind::Add) {
            const auto *right_number = lmcas::detail::number(b);
            if (right_number && right_number->is_finite()) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto constant = take(a.child(i));
                    const auto *number = lmcas::detail::number(constant);
                    if (!number || !number->is_finite()) continue;
                    auto combined = take(subtract(constant, b, context()));
                    return rewrite(take(add(take(a.child(1 - i)), std::move(combined), context())),
                        formal, conditions);
                }
            }
        }
        break;
    case Kind::Multiply:
        if (a_one) return b;
        if (b_one) return a;
        if (a_zero && require_finite(b, formal, conditions)) return a;
        if (b_zero && require_finite(a, formal, conditions)) return b;
        if (number_is(a, -1)) return take(negate(b, context()));
        if (number_is(b, -1)) return take(negate(a, context()));
        if (inverse_pair(a, b) && require_finite_nonzero(a, formal, conditions)) return take(integer(1, context()));
        if (inverse_pair(b, a) && require_finite_nonzero(b, formal, conditions)) return take(integer(1, context()));
        if (!lmcas::detail::ExpressionAccess::get(expression)->has_approximation) {
            if (a.function() == Function::Exp || b.function() == Function::Exp) {
                const auto &exponential = a.function() == Function::Exp ? a : b;
                const auto &factor = a.function() == Function::Exp ? b : a;
                if ((factor.function() == Function::LambertW || factor.function() == Function::LambertWMinusOne) &&
                    same(factor, take(exponential.child(0))) && is(factor, Property::Finite))
                    return take(factor.child(0));
            }
            for (std::size_t i = 0; i < 2; ++i) {
                const auto &fraction = i == 0 ? a : b;
                if (fraction.kind() != Kind::Divide || fraction.precision()) continue;
                const auto &factor = i == 0 ? b : a;
                const auto divisor = take(fraction.child(1));
                const auto numerator = take(fraction.child(0));
                if (same(factor, divisor) && require_finite_nonzero(divisor, formal, conditions) &&
                    require_finite(numerator, formal, conditions)) return numerator;
                if (factor.function() && factor.function() == divisor.function() &&
                    !(infer(numerator).values & infinite))
                    if (auto ratio = shifted_ratio(factor, divisor, formal, conditions))
                        return rewrite(take(multiply(numerator, std::move(*ratio), context())), formal, conditions);
                if (factor.kind() != Kind::Multiply) continue;
                for (std::size_t j = 0; j < 2; ++j) {
                    if (!same(take(factor.child(j)), divisor)) continue;
                    const auto rest = take(factor.child(1 - j));
                    if (require_finite_nonzero(divisor, formal, conditions) &&
                        require_finite(rest, formal, conditions) && require_finite(numerator, formal, conditions))
                        return rewrite(take(multiply(rest, numerator, context())), formal, conditions);
                }
            }
        }
        if (!a.precision() && !b.precision() &&
            ((a.function() == Function::Sign && b.function() == Function::Abs) ||
             (b.function() == Function::Sign && a.function() == Function::Abs))) {
            const auto argument = take(a.child(0));
            if (same(argument, take(b.child(0))) && is(argument, Property::Real))
                return argument;
        }
        if (a.function() == Function::Abs && same(a, b)) {
            const auto argument = take(a.child(0));
            if (is(argument, Property::Real))
                return take(power(argument, take(integer(2, context())), context()));
        }
        if (a.function() == Function::Sqrt && b.function() == Function::Sqrt) {
            const auto argument = take(a.child(0)), other = take(b.child(0));
            if (same(a, b) || (!matching_hypothesis_ && !a.precision() && !b.precision() &&
                same_polynomial(argument, other, lmcas::detail::AssumptionScope::current(context())))) {
                if (is(argument, Property::Nonnegative) || require_finite(argument, formal, conditions))
                    return argument;
            } else if (const auto left = argument.number_properties(), right = other.number_properties();
                left && right && left->finite && right->finite && !argument.precision() && !other.precision()) {
                auto root = take(apply(Function::Sqrt, take(multiply(argument, other, context())), context()));
                if (left->signbit && right->signbit) root = take(negate(std::move(root), context()));
                return root;
            } else if (is(argument, Property::Nonnegative) && is(other, Property::Nonnegative)) {
                return take(apply(Function::Sqrt, take(multiply(argument, other, context())), context()));
            }
        }
        if (a.function() == Function::Exp && b.function() == Function::Exp) {
            const auto argument = take(a.child(0)), other = take(b.child(0));
            if (opposites(argument, other) && require_finite(argument, formal, conditions))
                return take(integer(1, context()));
        }
        break;
    case Kind::Divide:
        if (b_one) return a;
        if (a_zero && require(b, Property::Nonzero, formal, conditions)) return a;
        if (same(a, b) && require_finite_nonzero(b, formal, conditions)) return take(integer(1, context()));
        if (!lmcas::detail::ExpressionAccess::get(expression)->has_approximation && expression.shape() == Shape{}) {
            if ((a.function() || a.kind() == Kind::Multiply || a.kind() == Kind::Power) &&
                (b.function() || b.kind() == Kind::Multiply || b.kind() == Kind::Power))
                if (auto ratio = shifted_ratio(a, b, formal, conditions)) return std::move(*ratio);
            if (auto quotient = radical_quotient(a, b, formal, conditions)) return std::move(*quotient);
        }
        if (a.kind() == Kind::Multiply) {
            const auto left = take(a.child(0)), right = take(a.child(1));
            if (same(left, b) && require_finite_nonzero(b, formal, conditions) &&
                require_finite(right, formal, conditions)) return right;
            if (same(right, b) && require_finite_nonzero(b, formal, conditions) &&
                require_finite(left, formal, conditions)) return left;
        }
        if (const auto divisor = b.number_properties();
            divisor && divisor->finite && !divisor->zero && !a.number_properties()) {
            const auto reciprocal = take(divide(take(integer(1, context())), b, context()));
            if (number_is(reciprocal, -1)) return take(negate(a, context()));
            return take(multiply(reciprocal, a, context()));
        }
        break;
    case Kind::Power:
        if (b_one) return a;
        if (b_zero && require(a, Property::Nonzero, formal, conditions)) return take(integer(1, context()));
        if (!a.precision() && !b.precision() && a.kind() == Kind::Negate) {
            const auto exponent = b.number_properties();
            if (exponent && exponent->finite && exponent->integer &&
                require_finite(a, formal, conditions)) {
                const auto sign = take(power(take(integer(-1, context())), b, context()));
                auto magnitude = rewrite(take(power(take(a.child(0)), b, context())), formal, conditions);
                return number_is(sign, 1) ? magnitude : take(negate(std::move(magnitude), context()));
            }
        }
        if (!a.precision() && !b.precision() && a.kind() == Kind::Multiply && number_is(b, 2)) {
            for (std::size_t i = 0; i < 2; ++i) {
                const auto coefficient = take(a.child(i));
                const auto *number = lmcas::detail::number(coefficient);
                if (!number || !number->is_finite() || number->is_approximate() || number->is_zero()) continue;
                if (!is(a, Property::Finite)) break;
                const auto factor = take(power(coefficient, b, context()));
                const auto magnitude = rewrite(take(power(take(a.child(1 - i)), b, context())), formal, conditions);
                return rewrite(take(multiply(factor, magnitude, context())), formal, conditions);
            }
        }
        if (!a.precision() && !b.precision() && a.kind() == Kind::Power) {
            const auto exponent = b.number_properties();
            const auto base = take(a.child(0)), inner = take(a.child(1));
            if ((is(inner, Property::Positive) && is(b, Property::PositiveInteger) &&
                 require_finite(base, formal, conditions)) ||
                (exponent && exponent->finite && exponent->integer &&
                 require_finite_nonzero(base, formal, conditions) && require_finite(inner, formal, conditions)))
                return rewrite(take(power(base, take(multiply(inner, b, context())), context())), formal, conditions);
        }
        if (!a.precision() && !b.precision() && a.kind() == Kind::Divide &&
            number_is(take(a.child(0)), 1)) {
            const auto exponent = b.number_properties();
            const auto divisor = take(a.child(1));
            if (exponent && exponent->finite && exponent->integer &&
                require_finite_nonzero(divisor, formal, conditions))
                return rewrite(take(power(divisor, take(negate(b, context())), context())), formal, conditions);
        }
        if (a_one && require(b, Property::Defined, formal, conditions)) return a;
        if (a_zero && (facts.values == zero || is(b, Property::Positive))) return a;
        if (const auto exponent = b.number_properties(); exponent && exponent->finite && !exponent->integer) {
            const auto doubled = take(add(b, b, context()));
            if (const auto integer = doubled.number_properties(); integer && integer->integer) {
                if (number_is(doubled, 1)) {
                    if (auto root = numeric_sqrt(a, execution_)) return std::move(*root);
                    if (auto root = product_sqrt(a, execution_)) return std::move(*root);
                }
                auto root = take(apply(Function::Sqrt, a, context()));
                return number_is(doubled, 1) ? root : take(power(root, doubled, context()));
            }
        }
        if (a.function() == Function::Sqrt) {
            const auto exponent = b.number_properties();
            if (exponent && exponent->finite && exponent->integer) {
                const auto x = take(a.child(0));
                if (require_finite(x, formal, conditions)) {
                    const auto two = take(integer(2, context()));
                    const auto half = take(divide(b, two, context()));
                    if (const auto integral = half.number_properties(); integral && integral->integer)
                        return number_is(half, 1) ? x : take(power(x, half, context()));
                    const auto reduced = take(divide(take(subtract(b, take(integer(1, context())), context())), two, context()));
                    const auto factor = number_is(reduced, 1) ? x : take(power(x, reduced, context()));
                    return take(multiply(a, factor, context()));
                }
            }
        }
        if (a.function() == Function::Sign && !a.precision() && !b.precision()) {
            const auto *exponent = lmcas::detail::number(b);
            const auto argument = take(a.child(0));
            if (exponent && exponent->is_finite() && exponent->is_integer() &&
                !exponent->is_negative() && !exponent->is_zero() && is(argument, Property::Real)) {
                if (integer_residue(*exponent, 2)) return a;
                if (is(argument, Property::Nonzero)) return take(integer(1, context()));
            }
        }
        if (a.function() == Function::Abs) {
            const auto exponent = b.number_properties();
            if (exponent && exponent->finite && exponent->integer) {
                const auto x = take(a.child(0));
                if (is(x, Property::Real)) {
                    const auto half = take(divide(b, take(integer(2, context())), context()));
                    if (const auto integral = half.number_properties(); integral && integral->integer)
                        return take(power(x, b, context()));
                    const auto reduced = take(subtract(b, take(integer(1, context())), context()));
                    return take(multiply(a, take(power(x, reduced, context())), context()));
                }
            }
        }
        break;
    case Kind::Complex:
        if (b_zero && require(a, Property::Real, formal, conditions)) return a;
        break;
    default: break;
    }
    conditions.erase(conditions.begin() + condition_count, conditions.end());
    if (can_fold(expression.kind(), a, b)) return fold(expression.kind(), a, b);
    if (same(a, take(expression.child(0))) && same(b, take(expression.child(1)))) return expression;
    return rebuild(expression, {std::move(a), std::move(b)});
}

bool Reasoning::can_fold(Kind kind, const Expression &a, const Expression &b) {
    if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
        kind != Kind::Divide && kind != Kind::Power) return false;
    const auto left = take(lmcas::detail::numeric_parts(a, execution_));
    const auto right = take(lmcas::detail::numeric_parts(b, execution_));
    if (!left.real || !right.real) return false;
    return kind != Kind::Power || ((!right.imaginary || right.imaginary->is_zero()) &&
        (right.real->is_integer() || !left.real->is_finite() || !right.real->is_finite()));
}

Expression Reasoning::fold(Kind kind, const Expression &a, const Expression &b) {
    switch (kind) {
    case Kind::Add: return take(add(a, b, context()));
    case Kind::Subtract: return take(subtract(a, b, context()));
    case Kind::Multiply: return take(multiply(a, b, context()));
    case Kind::Divide: return take(divide(a, b, context()));
    case Kind::Power: return take(power(a, b, context()));
    default: throw Failure{ErrorCode::InternalInvariant, "invalid numeric fold"};
    }
}

Expression Reasoning::rebuild(const Expression &original, std::vector<Expression> children) {
    take(execution_.step());
    const auto kind = original.kind();
    if (kind >= Kind::Add && kind <= Kind::Divide &&
        children[0].shape() == Shape{} && children[1].shape() == Shape{} &&
        !lmcas::detail::ExpressionAccess::get(children[0])->has_quantity &&
        !lmcas::detail::ExpressionAccess::get(children[1])->has_quantity &&
        !lmcas::detail::ExpressionAccess::get(children[0])->has_algebraic &&
        !lmcas::detail::ExpressionAccess::get(children[1])->has_algebraic &&
        !can_fold(kind, children[0], children[1])) {
        auto result = take(lmcas::detail::make_compound(kind,
            {std::move(children[0]), std::move(children[1])}, 0, 0, 0, execution_));
        // Rewriting proves operand domains before rebuilding the scalar.
        if (property_facts(result, Property::Defined).values == undefined)
            throw Failure{ErrorCode::Domain, "expression is undefined under the current assumptions"};
        return result;
    }
    switch (original.kind()) {
    case Kind::Add: return take(add(std::move(children[0]), std::move(children[1]), context()));
    case Kind::Subtract: return take(subtract(std::move(children[0]), std::move(children[1]), context()));
    case Kind::Multiply: return take(multiply(std::move(children[0]), std::move(children[1]), context()));
    case Kind::Divide: return take(divide(std::move(children[0]), std::move(children[1]), context()));
    case Kind::Power: return take(power(std::move(children[0]), std::move(children[1]), context()));
    case Kind::Complex: return take(complex(std::move(children[0]), std::move(children[1]), context()));
    case Kind::Negate: return take(negate(std::move(children[0]), context()));
    case Kind::Approximate: return take(approximate(std::move(children[0]), original.precision(), context()));
    case Kind::RoundResult:
        return take(lmcas::detail::round_result(std::move(children[0]), original.precision(), execution_));
    case Kind::Call:
        if (const auto *function = original.symbolic_function())
            return take(apply(*function, std::move(children), context()));
        return take(apply(*original.function(), std::move(children), context()));
    case Kind::Vector: return take(vector(std::move(children), context()));
    case Kind::Matrix: return take(matrix(original.shape()->rows, original.shape()->cols, std::move(children), context()));
    case Kind::Tensor:
    case Kind::Piecewise:
    case Kind::Relation:
    case Kind::LogicalAnd:
    case Kind::LogicalOr:
    case Kind::LogicalNot:
    case Kind::LogicalImplies:
    case Kind::NaryAdd:
    case Kind::NaryMultiply:
        return take(lmcas::detail::rebuild_structure(original, std::move(children), execution_));
    case Kind::FiniteSet:
        return take(lmcas::detail::checked_compound(Kind::FiniteSet, std::move(children), 0, 0, 0, execution_));
    case Kind::Interval:
    case Kind::IntervalUnion:
    case Kind::Quantity:
        return take(lmcas::detail::checked_compound(original.kind(), std::move(children), 0, 0, 0,
            execution_, lmcas::detail::compound(*lmcas::detail::ExpressionAccess::get(original))->metadata));
    default: throw Failure{ErrorCode::InternalInvariant, "cannot rebuild scalar leaf"};
    }
}

bool Reasoning::opposites(const Expression &a, const Expression &b) {
    return (a.kind() == Kind::Negate && same(take(a.child(0)), b)) ||
           (b.kind() == Kind::Negate && same(a, take(b.child(0))));
}

bool Reasoning::inverse_pair(const Expression &a, const Expression &b) {
    return (b.kind() == Kind::Power && same(a, take(b.child(0))) && number_is(take(b.child(1)), -1)) ||
           (b.kind() == Kind::Divide && number_is(take(b.child(0)), 1) && same(a, take(b.child(1))));
}

} // namespace lmcas::semantics::detail
