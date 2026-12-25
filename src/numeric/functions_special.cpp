#include "core/expression_internal.hpp"
#include <lmcas/numbers.hpp>
#include <lmcas/scalar_tasks.hpp>
#include <limits>

namespace lmcas::detail {
namespace {
template<class T> T take(Outcome<T> value) {
    if (!value) throw value.error();
    return std::move(value).value();
}
void take(Outcome<void> value) { if (!value) throw value.error(); }

struct ExponentialMonomial { Number coefficient; Number exponent; };

std::optional<ExponentialMonomial> exponential_monomial(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (value.precision()) return {};
    if (const auto *n = number(value)) {
        if (!n->is_finite()) return {};
        return ExponentialMonomial{take(n->exact_value(execution)), take(Number::integer(0, execution))};
    }
    if (value.function() == Function::Exp) {
        const auto argument = take(value.child(0));
        const auto *n = number(argument);
        if (!n || !n->is_finite()) return {};
        return ExponentialMonomial{take(Number::integer(1, execution)), take(n->exact_value(execution))};
    }
    if (value.kind() == Kind::Negate) {
        auto term = exponential_monomial(take(value.child(0)), execution);
        if (term) term->coefficient = take(term->coefficient.negate(execution));
        return term;
    }
    if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide && value.kind() != Kind::Power)
        return {};
    auto left = exponential_monomial(take(value.child(0)), execution);
    if (!left) return {};
    if (value.kind() == Kind::Power) {
        const auto power = take(value.child(1));
        const auto *n = number(power);
        if (!n || !n->is_finite() || !n->is_integer()) return {};
        left->coefficient = take(Number::exact_integer_power(left->coefficient, *n, execution));
        left->exponent = take(Number::multiply(left->exponent, *n, execution));
        return left;
    }
    auto right = exponential_monomial(take(value.child(1)), execution);
    if (!right) return {};
    if (value.kind() == Kind::Multiply) {
        left->coefficient = take(Number::multiply(left->coefficient, right->coefficient, execution));
        left->exponent = take(Number::add(left->exponent, right->exponent, execution));
    } else {
        left->coefficient = take(Number::divide(left->coefficient, right->coefficient, execution));
        left->exponent = take(Number::subtract(left->exponent, right->exponent, execution));
    }
    return left;
}

Number gamma_quotient(const Number &a, const Number &b, const Number &difference, Execution &execution) {
    const bool inverse = difference.is_negative();
    const auto &base = inverse ? a : b;
    if (base.is_integer() && (base.is_negative() || base.is_zero()))
        throw Failure{ErrorCode::Domain, "gamma has a pole"};
    const auto count = take(gamma_shift_count(difference, execution));
    if (!count) return take(Number::integer(1, execution));
    auto product = take(base.exact_value(execution));
    for (std::size_t i = 1; i < count; ++i) {
        take(execution.step());
        const auto factor = take(Number::add(base, take(Number::unsigned_integer(i, execution)), execution));
        product = take(Number::multiply(product, factor, execution));
    }
    if (inverse) return take(Number::divide(take(Number::integer(1, execution)), product, execution));
    return product;
}

bool sqrt_pi_factor(const Expression &value, const Number *&factor, Execution &execution) {
    const auto *root = &value;
    if (value.kind() == Kind::Multiply) {
        const auto &parts = compound(*ExpressionAccess::get(value))->children;
        factor = number(parts[0]);
        if (!factor || !factor->is_finite()) return false;
        root = &parts[1];
    }
    return root->function() == Function::Sqrt && take(exact_pi(take(root->child(0)), execution));
}
// [x^(2m)] (1 - x cot x) gives both 2*zeta(2m)/pi^(2m) and
// (-1)^m 2^(2m)*zeta(1-2m)/(2m-1)!. Use x f' + f = x^2 + f^2.
Expression integer_zeta(const Expression &degree, bool reflected, Execution &execution) {
    auto &context = execution.context();
    const auto n = take(numbers::to_uint64(degree, context));
    std::vector<Number> coefficients;
    if (!n || *n / 2 > coefficients.max_size())
        throw Failure{ErrorCode::ResourceLimit, "zeta order exceeds storage"};
    const auto order = static_cast<std::size_t>(*n / 2);
    take(execution.terms(order));
    take(execution.nodes(order));
    coefficients.reserve(order);
    for (std::size_t m = 1; m <= order; ++m) {
        take(execution.step(m));
        auto sum = take(Number::integer(m == 1, execution));
        for (std::size_t j = 1; j < m; ++j) {
            auto product = take(Number::multiply(coefficients[j - 1], coefficients[m - j - 1], execution));
            sum = take(Number::add(sum, product, execution));
        }
        auto denominator = take(Number::integer(static_cast<std::int64_t>(2 * m + 1), execution));
        coefficients.push_back(take(Number::divide(sum, denominator, execution)));
    }
    auto coefficient = take(make_number(std::move(coefficients.back()), execution));
    auto two = take(integer(2, context));
    if (reflected) {
        auto index = take(numbers::from_unsigned(*n - 1, context));
        auto factor = take(numbers::factorial(std::move(index), context));
        if (order % 2) factor = take(negate(std::move(factor), context));
        return take(divide(take(multiply(coefficient, factor, context)), take(power(two, degree, context)), context));
    }
    return take(multiply(take(divide(coefficient, two, context)),
        take(power(take(scalar::pi(context)), degree, context)), context));
}

} // namespace

Outcome<bool> exact_pi(const Expression &value, Execution &execution) {
    if (value.function() != Function::Acos || value.precision()) return false;
    const auto *n = number(compound(*ExpressionAccess::get(value))->children[0]);
    if (!n || !n->is_negative() || !n->is_integer()) return false;
    auto minus_one = Number::integer(-1, execution);
    if (!minus_one) return minus_one.error();
    return n->same_structure(minus_one.value());
}

Outcome<std::size_t> gamma_shift_count(const Number &shift, Execution &execution) {
    auto bits = shift.bit_length(execution);
    if (!bits) return bits.error();
    if (bits.value() > std::numeric_limits<std::size_t>::digits)
        return Failure{ErrorCode::ResourceLimit, "gamma shift exceeds iteration budget"};
    if (shift.is_negative() && !shift.is_zero()) {
        auto positive = shift.negate(execution);
        if (!positive) return positive.error();
        return gamma_shift_count(positive.value(), execution);
    }
    auto count = shift.to_u64(execution);
    if (!count) return count.error();
    auto checked = execution.terms(count.value());
    if (!checked) return checked.error();
    return static_cast<std::size_t>(count.value());
}

Outcome<std::optional<Expression>> gamma_ratio(
    const Expression &left, const Expression &right, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            if (ExpressionAccess::get(left)->has_approximation || ExpressionAccess::get(right)->has_approximation)
                return std::optional<Expression>{};
            if (left.function() == Function::Gamma && right.function() == Function::Gamma) {
                const auto *a = number(compound(*ExpressionAccess::get(left))->children[0]);
                const auto *b = number(compound(*ExpressionAccess::get(right))->children[0]);
                if (!a || !b || !a->is_finite() || !b->is_finite()) return std::optional<Expression>{};
                const auto difference = take(Number::subtract(*a, *b, execution));
                if (!difference.is_integer()) return std::optional<Expression>{};
                return std::optional<Expression>(take(make_number(
                    gamma_quotient(*a, *b, difference, execution), execution)));
            }
            const Number *a = nullptr, *b = nullptr;
            if (!sqrt_pi_factor(left, a, execution) || !sqrt_pi_factor(right, b, execution))
                return std::optional<Expression>{};
            auto one = take(Number::integer(1, execution));
            return std::optional<Expression>(take(make_number(Number::divide(
                a ? *a : one, b ? *b : one, execution), execution)));
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<std::optional<Expression>> special_function_image(
    Function function, const Expression &argument, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            if (function == Function::Factorial) {
                if (!take(numeric_parts(argument, execution)).real) return std::optional<Expression>{};
                return std::optional<Expression>(take(numbers::factorial(argument, execution.context())));
            }
            if (function == Function::Sign || function == Function::Floor ||
                function == Function::Ceil || function == Function::Round) {
                if (const auto *n = number(argument))
                    return std::optional<Expression>(take(make_number(n->integer_image(function, execution), execution)));
                return std::optional<Expression>{};
            }
            if (function != Function::Erf && function != Function::Erfc && function != Function::Si &&
                function != Function::Zeta && function != Function::EllipticE && function != Function::EllipticK &&
                function != Function::Gamma && function != Function::LogGamma &&
                function != Function::LambertW && function != Function::LambertWMinusOne)
                return std::optional<Expression>{};
            if (argument.precision()) return std::optional<Expression>{};
            const auto integer = [&](std::int64_t n) {
                return take(make_number(Number::integer(n, execution), execution));
            };
            if (const auto *n = number(argument); n && n->is_finite()) {
                if (function == Function::Zeta && n->is_integer()) {
                    auto one = take(Number::integer(1, execution));
                    if (n->is_zero())
                        return std::optional<Expression>(take(binary(Kind::Divide, integer(-1), integer(2), execution)));
                    if (take(n->compare(one, execution)) == 0)
                        throw Failure{ErrorCode::Domain, "zeta has a pole at one"};
                    const bool even = take(n->trailing_zeros(execution)) != 0;
                    if (n->is_negative() && even) return std::optional<Expression>(integer(0));
                    if (!n->is_negative() && !even) return std::optional<Expression>{};
                    auto degree = n->is_negative() ?
                        take(make_number(Number::subtract(one, *n, execution), execution)) : argument;
                    return std::optional<Expression>(integer_zeta(degree, n->is_negative(), execution));
                }
                if (function == Function::EllipticE || function == Function::EllipticK) {
                    if (n->is_zero()) return std::optional<Expression>(take(binary(Kind::Divide,
                        take(scalar::pi(execution.context())), integer(2), execution)));
                    if (take(n->compare(take(Number::integer(1, execution)), execution)) == 0) {
                        if (function == Function::EllipticK)
                            throw Failure{ErrorCode::Domain, "complete elliptic K diverges at one"};
                        return std::optional<Expression>(integer(1));
                    }
                }
                if (n->is_zero()) {
                    if (function == Function::Erf || function == Function::Si || function == Function::LambertW)
                        return std::optional<Expression>(integer(0));
                    if (function == Function::Erfc) return std::optional<Expression>(integer(1));
                }
                if (function == Function::Gamma || function == Function::LogGamma) {
                    const auto one = take(Number::integer(1, execution));
                    const auto two = take(Number::integer(2, execution));
                    if (take(n->compare(one, execution)) == 0 || take(n->compare(two, execution)) == 0)
                        return std::optional<Expression>(integer(function == Function::Gamma ? 1 : 0));
                    if (function == Function::Gamma) {
                        if (n->is_integer()) {
                            if (n->is_negative() || n->is_zero()) return std::optional<Expression>{};
                            auto index = take(Number::subtract(*n, one, execution));
                            take(gamma_shift_count(index, execution));
                            return std::optional<Expression>(take(numbers::factorial(
                                take(make_number(std::move(index), execution)), execution.context())));
                        }
                        const auto parts = take(n->rational_parts(execution));
                        if (take(parts[1].compare(two, execution)) != 0) return std::optional<Expression>{};
                        const auto half = take(Number::divide(one, two, execution));
                        const auto shift = take(Number::subtract(*n, half, execution));
                        auto pi = take(make_call(Function::Acos, {integer(-1)}, execution));
                        auto root = take(make_call(Function::Sqrt, {std::move(pi)}, execution));
                        if (shift.is_zero()) return std::optional<Expression>(std::move(root));
                        auto factor = take(make_number(gamma_quotient(*n, half, shift, execution), execution));
                        return std::optional<Expression>(take(binary(
                            Kind::Multiply, std::move(factor), std::move(root), execution)));
                    }
                }
            }
            if (function == Function::LambertW || function == Function::LambertWMinusOne) {
                auto term = exponential_monomial(argument, execution);
                if (term && take(term->coefficient.compare(term->exponent, execution)) == 0) {
                    // Each real inverse of t exp(t) is confined to its own side of -1.
                    const auto order = take(term->exponent.compare(take(Number::integer(-1, execution)), execution));
                    if (function == Function::LambertW ? order >= 0 : order <= 0)
                        return std::optional<Expression>(take(make_number(std::move(term->exponent), execution)));
                }
            }
            return std::optional<Expression>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
Outcome<std::optional<Expression>> special_function_image(
    Function function, const Children &arguments, Execution &execution) {
    if (function == Function::RootOf) return specialize_root(arguments, execution);
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            if (function == Function::JacobiP) {
                const auto *degree = number(arguments[0]);
                if (!degree) return std::optional<Expression>{};
                if (!degree->is_integer() || !degree->is_finite() || (degree->is_negative() && !degree->is_zero()))
                    return Failure{ErrorCode::Domain, "Jacobi degree must be a nonnegative integer"};
                auto &context = execution.context();
                const auto input = [&](const Expression &value) {
                    if (const auto *x = number(value); x && x->is_approximate())
                        return take(make_number(x->exact_value(execution), execution));
                    return value;
                };
                for (std::size_t i = 1; i < arguments.size(); ++i) {
                    if (!degree->is_zero() && ExpressionAccess::get(arguments[i])->has_symbol)
                        return std::optional<Expression>{};
                    auto finite = take(semantics::query(arguments[i], semantics::Property::Finite, context));
                    if (finite.verdict() == semantics::Verdict::Disproven)
                        return Failure{ErrorCode::Domain, "Jacobi parameters and argument must be finite"};
                    if (finite.verdict() != semantics::Verdict::Proven || !finite.conditions().empty())
                        return std::optional<Expression>{};
                }
                const auto n = take(gamma_shift_count(*degree, execution));
                const auto one = take(integer(1, context));
                if (!n) return std::optional<Expression>(one);
                const auto top = take(add(input(arguments[0]), input(arguments[1]), context));
                const auto sum = take(add(top, input(arguments[2]), context));
                const auto t = take(divide(take(subtract(input(arguments[3]), one, context)),
                                           take(integer(2, context)), context));
                // Descending Horner in (x-1)/2. Only positive integers divide
                // the coefficients, even at singular hypergeometric parameters.
                auto choose = one, result = one;
                for (std::size_t j = 1; j <= n; ++j) {
                    take(execution.step());
                    auto k = take(numbers::from_unsigned(n - j + 1, context));
                    auto factor = take(add(sum, k, context));
                    auto next = take(subtract(top, take(numbers::from_unsigned(j - 1, context)), context));
                    choose = take(divide(take(multiply(choose, next, context)),
                                         take(numbers::from_unsigned(j, context)), context));
                    auto ratio = take(divide(factor, k, context));
                    result = take(add(choose, take(multiply(take(multiply(ratio, t, context)), result, context)), context));
                }
                return std::optional<Expression>(std::move(result));
            }
            if (function == Function::EllipticF || function == Function::EllipticEIncomplete ||
                function == Function::EllipticPi) {
                const auto &phi = arguments[arguments.size() - 2];
                const auto &m = arguments[arguments.size() - 1];
                const auto zero = [](const Expression &x) { return number(x) && number(x)->is_zero(); };
                auto &context = execution.context();
                if (function == Function::EllipticPi && zero(arguments[0]))
                    return std::optional<Expression>(take(apply(Function::EllipticF, {phi, m}, context)));
                if (zero(phi) || (function != Function::EllipticPi && zero(m))) {
                    for (const auto &x : arguments) {
                        auto real = take(semantics::query(x, semantics::Property::Real, context));
                        if (real.verdict() != semantics::Verdict::Proven || !real.conditions().empty())
                            return std::optional<Expression>{};
                    }
                    return std::optional<Expression>(phi);
                }
                return std::optional<Expression>{};
            }
            if (function == Function::Rising || function == Function::Falling) {
                const auto *order = number(arguments[1]);
                if (!order) return std::optional<Expression>{};
                if (!order->is_finite() || !order->is_integer() || (order->is_negative() && !order->is_zero()))
                    return Failure{ErrorCode::Domain, "factorial order must be a nonnegative integer"};
                const auto &base = arguments[0];
                auto &context = execution.context();
                const auto finite = take(semantics::query(base, semantics::Property::Finite, context));
                if (finite.verdict() == semantics::Verdict::Disproven)
                    return Failure{ErrorCode::Domain, "factorial base must be finite"};
                if (finite.verdict() != semantics::Verdict::Proven || !finite.conditions().empty())
                    return std::optional<Expression>{};
                if (order->is_zero()) return std::optional<Expression>(take(integer(1, context)));
                const auto product = [&](auto &self, std::size_t first, std::size_t count) -> Expression {
                    Recursion recursion(execution);
                    if (!recursion) throw recursion.error();
                    take(execution.step());
                    if (count == 1) {
                        if (!first) return base;
                        const auto offset = take(numbers::from_unsigned(first, context));
                        return take(binary(function == Function::Rising ? Kind::Add : Kind::Subtract,
                            base, offset, execution));
                    }
                    const auto half = count / 2;
                    return take(binary(Kind::Multiply, self(self, first, half),
                        self(self, first + half, count - half), execution));
                };
                return std::optional<Expression>(product(product, 0, take(gamma_shift_count(*order, execution))));
            }
            if (function == Function::Binomial) {
                if (!take(numeric_parts(arguments[0], execution)).real ||
                    !take(numeric_parts(arguments[1], execution)).real) return std::optional<Expression>{};
                return std::optional<Expression>(take(numbers::combinations(
                    arguments[0], arguments[1], execution.context())));
            }
            if (function == Function::BesselJ) {
                const auto order = take(numeric_parts(arguments[0], execution));
                if (!order.real) return std::optional<Expression>{};
                if (!order.real->is_finite() || !order.real->is_integer() ||
                    (order.imaginary && !order.imaginary->is_zero()))
                    return Failure{ErrorCode::Domain, "Bessel J requires an integer order"};
                const auto x = take(numeric_parts(arguments[1], execution));
                if (!x.real || !x.real->is_zero() || (x.imaginary && !x.imaginary->is_zero()))
                    return std::optional<Expression>{};
                if (order.real->is_zero()) return std::optional<Expression>(take(integer(1, execution.context())));
                const bool negative = x.real->is_negative() != order.real->is_negative() &&
                    !take(order.real->trailing_zeros(execution));
                return std::optional<Expression>(take(make_number(
                    Number::exact(negative ? "-0" : "0", execution), execution)));
            }
            if (function == Function::Max || function == Function::Min) {
                if (!number(arguments[0])) return std::optional<Expression>{};
                std::size_t selected = 0;
                for (std::size_t i = 1; i < arguments.size(); ++i) {
                    take(execution.step());
                    const auto *candidate = number(arguments[i]);
                    if (!candidate) return std::optional<Expression>{};
                    const auto *current = number(arguments[selected]);
                    const int order = take(candidate->compare(*current, execution));
                    if ((function == Function::Max ? order > 0 : order < 0) ||
                        (order == 0 && candidate->is_zero() && current->is_zero() &&
                         candidate->is_negative() != current->is_negative() &&
                         (function == Function::Min) == candidate->is_negative()))
                        selected = i;
                }
                return std::optional<Expression>(arguments[selected]);
            }
            if (function != Function::Atan2)
                return arguments.size() == 1 ? special_function_image(function, arguments[0], execution) :
                    Outcome<std::optional<Expression>>(std::optional<Expression>{});
            const auto *y = number(arguments[0]), *x = number(arguments[1]);
            if (!y || !x) return std::optional<Expression>{};
            if (y->is_zero() && x->is_zero()) throw Failure{ErrorCode::Domain, "atan2 is undefined at the origin"};
            if (y->is_finite() && x->is_finite() && !y->is_zero() && !x->is_zero())
                return std::optional<Expression>{};
            if ((y->is_zero() || !x->is_finite()) && !x->is_negative() && y->is_finite())
                return std::optional<Expression>(take(make_number(
                    Number::exact(y->is_negative() ? "-0" : "0", execution), execution)));
            const auto integer = [&](std::int64_t n) {
                return take(make_number(Number::integer(n, execution), execution));
            };
            const std::int64_t numerator = !y->is_finite() && !x->is_finite() && x->is_negative() ? 3 : 1;
            const std::int64_t denominator = !y->is_finite() && !x->is_finite() ? 4 :
                !y->is_finite() || x->is_zero() ? 2 : 1;
            auto factor = take(binary(Kind::Divide, integer(y->is_negative() ? -numerator : numerator),
                integer(denominator), execution));
            auto pi = take(make_call(Function::Acos, {integer(-1)}, execution));
            return std::optional<Expression>(take(binary(Kind::Multiply, std::move(factor), std::move(pi), execution)));
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

} // namespace lmcas::detail
