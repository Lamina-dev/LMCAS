#pragma once

#include <lmcas/ideals.hpp>
#include <lmcas/numbers.hpp>

#include "expression_internal.hpp"

#include <algorithm>

namespace lmcas::algebra::sparse_detail {

using detail::Execution;
using detail::Recursion;
using Kind = ExpressionKind;
struct Unsupported {};
using Monomial = std::vector<Expression>;
struct Term { Monomial powers; Expression coefficient; };
using Polynomial = std::vector<Term>;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
inline void take(Outcome<void> result) { if (!result) throw result.error(); }

class SparseWork {
public:
    SparseWork(const std::vector<Expression> &variables, MonomialOrder order, Context &context)
        : execution_(context), variables_(variables), order_(order),
          zero_(take(integer(0, context))), one_(take(integer(1, context))) {
        switch (order) {
        case MonomialOrder::Lex: case MonomialOrder::GradedLex: case MonomialOrder::GradedReverseLex: break;
        default: throw Failure{ErrorCode::InvalidArgument, "invalid monomial order"};
        }
        storage(variables.size());
        for (std::size_t i = 0; i < variables.size(); ++i) {
            take(detail::measure(variables[i], execution_));
            if (variables[i].kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "ideal variables must be symbols"};
            for (std::size_t j = 0; j < i; ++j) {
                step();
                if (take(detail::structural_equal(variables[i], variables[j], execution_)))
                    throw Failure{ErrorCode::InvalidArgument, "duplicate ideal variable"};
            }
        }
    }
    Context &context() { return execution_.context(); }
    void step(std::size_t count = 1) { take(execution_.step(count)); }
    void storage(std::size_t size) {
        take(execution_.terms(size));
        take(execution_.nodes(size));
        take(execution_.step(size));
    }
    std::size_t sum(std::size_t a, std::size_t b) {
        step();
        if (a > std::numeric_limits<std::size_t>::max() - b)
            throw Failure{ErrorCode::ResourceLimit, "ideal storage overflow"};
        return a + b;
    }
    std::size_t product(std::size_t a, std::size_t b) {
        step();
        if (b && a > std::numeric_limits<std::size_t>::max() / b)
            throw Failure{ErrorCode::ResourceLimit, "ideal storage overflow"};
        return a * b;
    }
    bool zero(const Expression &value) { step(); return value.number_properties()->zero; }
    int compare(const Expression &a, const Expression &b) { return take(numeric_compare(a, b, context())); }
    Monomial identity() { storage(variables_.size()); return Monomial(variables_.size(), zero_); }
    Monomial copy(const Monomial &a) { storage(a.size()); return a; }
    Polynomial copy(const Polynomial &a) {
        storage(product(a.size(), sum(variables_.size(), 1)));
        return a;
    }
    Expression degree(const Monomial &a) {
        auto result = zero_;
        for (const auto &power : a) { step(); result = take(add(result, power, context())); }
        return result;
    }
    int compare(const Monomial &a, const Monomial &b) {
        step();
        if (order_ != MonomialOrder::Lex) {
            const auto comparison = compare(degree(a), degree(b));
            if (comparison) return comparison;
        }
        if (order_ == MonomialOrder::GradedReverseLex) {
            for (std::size_t i = a.size(); i > 0; --i) {
                step();
                const auto comparison = compare(a[i - 1], b[i - 1]);
                if (comparison) return -comparison;
            }
        } else {
            for (std::size_t i = 0; i < a.size(); ++i) {
                step();
                const auto comparison = compare(a[i], b[i]);
                if (comparison) return comparison;
            }
        }
        return 0;
    }
    bool divides(const Monomial &a, const Monomial &b) {
        for (std::size_t i = 0; i < a.size(); ++i) { step(); if (compare(a[i], b[i]) > 0) return false; }
        return true;
    }
    Monomial lcm(const Monomial &a, const Monomial &b) {
        auto result = copy(a);
        for (std::size_t i = 0; i < a.size(); ++i) { step(); if (compare(a[i], b[i]) < 0) result[i] = b[i]; }
        return result;
    }
    Monomial difference(const Monomial &a, const Monomial &b) {
        auto result = copy(a);
        for (std::size_t i = 0; i < a.size(); ++i) { step(); result[i] = take(subtract(a[i], b[i], context())); }
        return result;
    }
    void insert(Polynomial &polynomial, Monomial powers, Expression coefficient) {
        step();
        if (zero(coefficient)) return;
        const auto it = std::lower_bound(polynomial.begin(), polynomial.end(), powers,
            [&](const Term &term, const Monomial &value) { return compare(term.powers, value) > 0; });
        if (it != polynomial.end() && compare(powers, it->powers) == 0) {
            it->coefficient = take(add(it->coefficient, coefficient, context()));
            if (zero(it->coefficient)) {
                step(static_cast<std::size_t>(polynomial.end() - it));
                polynomial.erase(it);
            }
            return;
        }
        storage(product(sum(polynomial.size(), 1), sum(variables_.size(), 1)));
        polynomial.insert(it, Term{std::move(powers), std::move(coefficient)});
    }
    Polynomial constant(Expression coefficient) {
        Polynomial result;
        insert(result, identity(), std::move(coefficient));
        return result;
    }
    Polynomial multiply_polynomials(const Polynomial &a, const Polynomial &b) {
        Polynomial result;
        for (const auto &left : a) for (const auto &right : b) {
            step();
            auto powers = copy(left.powers);
            for (std::size_t i = 0; i < powers.size(); ++i) {
                step(); powers[i] = take(add(powers[i], right.powers[i], context()));
            }
            insert(result, std::move(powers), take(multiply(left.coefficient, right.coefficient, context())));
        }
        return result;
    }
    void exact_tree(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.precision() || value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult)
            throw Unsupported{};
        if (const auto properties = value.number_properties(); properties && !properties->finite) throw Unsupported{};
        for (std::size_t i = 0; i < value.child_count(); ++i) exact_tree(take(value.child(i)));
    }
    Polynomial input(const Expression &value) {
        take(detail::measure(value, execution_));
        exact_tree(value);
        return recognize(value);
    }
    Polynomial recognize(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.number_properties()) return constant(value);
        if (value.kind() == Kind::Symbol) {
            for (std::size_t i = 0; i < variables_.size(); ++i) {
                step();
                if (take(detail::structural_equal(value, variables_[i], execution_))) {
                    auto powers = identity(); powers[i] = one_;
                    Polynomial result; insert(result, std::move(powers), one_); return result;
                }
            }
            throw Unsupported{};
        }
        switch (value.kind()) {
        case Kind::NaryAdd: case Kind::NaryMultiply: {
            const bool product = value.kind() == Kind::NaryMultiply;
            if (!value.child_count()) return product ? constant(one_) : Polynomial{};
            auto result = recognize(take(value.child(0)));
            for (std::size_t i = 1; i < value.child_count(); ++i) {
                step();
                auto child = recognize(take(value.child(i)));
                if (product) result = multiply_polynomials(result, child);
                else for (auto &term : child) {
                    step();
                    insert(result, std::move(term.powers), std::move(term.coefficient));
                }
            }
            return result;
        }
        case Kind::Add: case Kind::Subtract: {
            auto left = recognize(take(value.child(0)));
            auto right = recognize(take(value.child(1)));
            for (auto &term : right) {
                step();
                insert(left, std::move(term.powers), value.kind() == Kind::Add ? term.coefficient :
                    take(negate(term.coefficient, context())));
            }
            return left;
        }
        case Kind::Negate: {
            auto result = recognize(take(value.child(0)));
            for (auto &term : result) { step(); term.coefficient = take(negate(term.coefficient, context())); }
            return result;
        }
        case Kind::Multiply: {
            auto left = recognize(take(value.child(0))), right = recognize(take(value.child(1)));
            return multiply_polynomials(left, right);
        }
        case Kind::Divide: {
            auto left = recognize(take(value.child(0))), right = recognize(take(value.child(1)));
            if (right.size() != 1 || !zero(degree(right.front().powers))) throw Unsupported{};
            for (auto &term : left) { step(); term.coefficient = take(divide(term.coefficient, right.front().coefficient, context())); }
            return left;
        }
        case Kind::Power: {
            auto exponent = take(value.child(1));
            const auto properties = exponent.number_properties();
            if (!properties || !properties->integer || properties->signbit) throw Unsupported{};
            auto base = recognize(take(value.child(0)));
            if (zero(exponent)) {
                if (take(semantics::query(take(value.child(0)), semantics::Property::Nonzero, context())).verdict() !=
                    semantics::Verdict::Proven) throw Unsupported{};
                return constant(one_);
            }
            if (base.empty()) return {};
            if (base.size() == 1) {
                for (auto &p : base.front().powers) { step(); p = take(multiply(p, exponent, context())); }
                if (compare(base.front().coefficient, one_) != 0)
                    base.front().coefficient = take(power(base.front().coefficient, exponent, context()));
                return base;
            }
            auto result = constant(one_);
            const auto two = take(integer(2, context()));
            while (!zero(exponent)) {
                step();
                auto division = take(numbers::divmod(exponent, two, context()));
                if (!zero(division.remainder)) result = multiply_polynomials(result, base);
                exponent = std::move(division.quotient);
                if (!zero(exponent)) base = multiply_polynomials(base, base);
            }
            return result;
        }
        default: throw Unsupported{};
        }
    }
    Monomial monomial(const Expression &value) {
        auto polynomial = input(value);
        if (polynomial.size() != 1 || compare(polynomial.front().coefficient, one_) != 0) throw Unsupported{};
        return std::move(polynomial.front().powers);
    }
    Expression binary(Kind kind, const Expression &a, const Expression &b) {
        if (!(a.shape() == Shape{}) || !(b.shape() == Shape{}) ||
            detail::ExpressionAccess::get(a)->has_quantity ||
            detail::ExpressionAccess::get(b)->has_quantity ||
            (take(detail::numeric_parts(a, execution_)).real &&
             take(detail::numeric_parts(b, execution_)).real))
            return take(detail::binary(kind, a, b, execution_));
        // Exact monomials retain the scalar ring domain during reconstruction.
        return take(detail::make_compound(kind, {a, b}, 0, 0, 0, execution_));
    }
    Expression expression(const Monomial &powers) {
        std::optional<Expression> result;
        for (std::size_t i = 0; i < powers.size(); ++i) {
            step();
            if (zero(powers[i])) continue;
            auto factor = compare(powers[i], one_) == 0 ? variables_[i] : binary(Kind::Power, variables_[i], powers[i]);
            if (result) result = binary(Kind::Multiply, *result, factor);
            else result = std::move(factor);
        }
        return result ? std::move(*result) : one_;
    }
    Expression expression(const Polynomial &polynomial, std::size_t begin, std::size_t end) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (begin == end) return zero_;
        if (end - begin == 1) {
            const auto &term = polynomial[begin];
            auto monomial = expression(term.powers);
            if (compare(term.coefficient, one_) == 0) return monomial;
            if (monomial.number_properties()) return term.coefficient;
            return binary(Kind::Multiply, term.coefficient, monomial);
        }
        const auto middle = begin + (end - begin) / 2;
        auto left = expression(polynomial, begin, middle);
        auto right = expression(polynomial, middle, end);
        return binary(Kind::Add, left, right);
    }
    Expression expression(const Polynomial &polynomial) {
        return expression(polynomial, 0, polynomial.size());
    }
    void output(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        output_nodes_ = sum(output_nodes_, 1);
        take(execution_.nodes(output_nodes_));
        for (std::size_t i = 0; i < value.child_count(); ++i) output(take(value.child(i)));
    }
    Polynomial remainder(Polynomial dividend, const std::vector<Polynomial> &basis,
                         std::size_t skip = std::numeric_limits<std::size_t>::max()) {
        Polynomial result;
        while (!dividend.empty()) {
            step();
            bool reduced = false;
            for (std::size_t i = 0; i < basis.size(); ++i) {
                step();
                const auto &divisor = basis[i];
                if (i == skip || divisor.empty() || !divides(divisor.front().powers, dividend.front().powers)) continue;
                auto shift = difference(dividend.front().powers, divisor.front().powers);
                auto scale = take(negate(take(divide(dividend.front().coefficient, divisor.front().coefficient, context())), context()));
                for (const auto &term : divisor) {
                    auto powers = copy(shift);
                    for (std::size_t j = 0; j < powers.size(); ++j) {
                        step(); powers[j] = take(add(powers[j], term.powers[j], context()));
                    }
                    insert(dividend, std::move(powers), take(multiply(scale, term.coefficient, context())));
                }
                reduced = true;
                break;
            }
            if (!reduced) {
                auto term = std::move(dividend.front());
                step(dividend.size());
                dividend.erase(dividend.begin());
                insert(result, std::move(term.powers), std::move(term.coefficient));
            }
        }
        return result;
    }
    std::optional<std::size_t> variable_index(const Expression &variable) {
        take(detail::measure(variable, execution_));
        if (variable.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "polynomial variable must be a symbol"};
        for (std::size_t i = 0; i < variables_.size(); ++i) {
            step();
            if (take(detail::structural_equal(variable, variables_[i], execution_))) return i;
        }
        return std::nullopt;
    }
    Polynomial quotient(Polynomial dividend, const Polynomial &divisor) {
        if (divisor.empty()) throw Failure{ErrorCode::Domain, "exact division by zero polynomial"};
        Polynomial result;
        while (!dividend.empty()) {
            step();
            if (!divides(divisor.front().powers, dividend.front().powers))
                throw Failure{ErrorCode::Domain, "polynomial division is not exact"};
            auto shift = difference(dividend.front().powers, divisor.front().powers);
            auto coefficient = take(divide(dividend.front().coefficient, divisor.front().coefficient, context()));
            auto scale = take(negate(coefficient, context()));
            for (const auto &term : divisor) {
                auto powers = copy(shift);
                for (std::size_t i = 0; i < powers.size(); ++i) {
                    step(); powers[i] = take(add(powers[i], term.powers[i], context()));
                }
                insert(dividend, std::move(powers), take(multiply(scale, term.coefficient, context())));
            }
            insert(result, std::move(shift), std::move(coefficient));
        }
        return result;
    }
    Expression content(const Polynomial &polynomial) {
        auto numerator = zero_, denominator = one_;
        for (const auto &term : polynomial) {
            step();
            auto parts = take(numbers::rational_parts(term.coefficient, context()));
            numerator = take(numbers::gcd(numerator, parts.numerator, context()));
            denominator = take(numbers::lcm(denominator, parts.denominator, context()));
        }
        return take(divide(numerator, denominator, context()));
    }
    Polynomial primitive(Polynomial polynomial) {
        if (polynomial.empty()) return polynomial;
        auto divisor = content(polynomial);
        if (polynomial.front().coefficient.number_properties()->signbit)
            divisor = take(negate(divisor, context()));
        for (auto &term : polynomial) {
            step(); term.coefficient = take(divide(term.coefficient, divisor, context()));
        }
        return polynomial;
    }
    void monic(Polynomial &polynomial) {
        if (polynomial.empty()) return;
        auto leading = polynomial.front().coefficient;
        for (auto &term : polynomial) { step(); term.coefficient = take(divide(term.coefficient, leading, context())); }
    }
protected:
    Execution execution_;
    const std::vector<Expression> &variables_;
    MonomialOrder order_;
    Expression zero_, one_;
    std::size_t output_nodes_ = 0;
};
template<class T, class F> Outcome<T> checked(F &&call) {
    return detail::guarded([&]() -> Outcome<T> {
        try { return call(); }
        catch (const Failure &failure) { return failure; }
    });
}
template<class T, class F> Outcome<std::optional<T>> recognized(F &&call) {
    return checked<std::optional<T>>([&]() -> std::optional<T> {
        try { return call(); }
        catch (const Unsupported &) { return std::nullopt; }
    });
}

} // namespace lmcas::algebra::sparse_detail
