#pragma once

#include <lmcas/polynomial.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/linear_algebra.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/solve.hpp>

#include "expression_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"

namespace lmcas::algebra::polynomial_detail {
using detail::Execution;
using detail::Recursion;
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Coefficients = std::vector<Expression>;

struct Unsupported {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
inline void take(Outcome<void> result) {
    if (!result) throw result.error();
}

struct Division {
    Coefficients quotient;
    Coefficients remainder;
    Expression multiplier;
};

class PolynomialWork {
public:
    PolynomialWork(Expression variable, CoefficientDomain domain, Context &context)
        : execution_(context), variable_(std::move(variable)), domain_(domain),
          zero_(take(integer(0, context))), one_(take(integer(1, context))) {
        take(detail::measure(variable_, execution_));
        if (variable_.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "polynomial variable must be a symbol"};
        switch (domain_) {
        case CoefficientDomain::Integer:
        case CoefficientDomain::Rational:
        case CoefficientDomain::Symbolic: break;
        default: throw Failure{ErrorCode::InvalidArgument, "invalid coefficient domain"};
        }
    }

    Context &context() { return execution_.context(); }
    const Expression &variable() const { return variable_; }
    const std::vector<Condition> &premises() const { return conditions_; }
    const Expression &zero() const { return zero_; }
    const Expression &one() const { return one_; }
    void step() { take(execution_.step()); }
    std::size_t sum(std::size_t a, std::size_t b) {
        step();
        if (a > std::numeric_limits<std::size_t>::max() - b)
            throw Failure{ErrorCode::ResourceLimit, "polynomial degree overflow"};
        return a + b;
    }
    std::size_t product(std::size_t a, std::size_t b) {
        step();
        if (b && a > std::numeric_limits<std::size_t>::max() / b)
            throw Failure{ErrorCode::ResourceLimit, "polynomial storage overflow"};
        return a * b;
    }
    void storage(std::size_t size) {
        take(execution_.terms(size));
        take(execution_.nodes(size));
        take(execution_.step(size));
    }
    Coefficients blank(std::size_t size) {
        storage(size);
        return Coefficients(size, zero_);
    }
    Coefficients copy(const Coefficients &values) {
        storage(values.size());
        return values;
    }
    void append(Condition condition) {
        step();
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) {
            if (proof.verdict() != Verdict::Proven)
                throw Failure{ErrorCode::Domain, "polynomial premise is false"};
            return;
        }
        for (const auto &old : conditions_) {
            step();
            if (take(semantics::detail::condition_equal(old, condition, execution_, false))) {
                if (old.truth != condition.truth)
                    throw Failure{ErrorCode::Domain, "polynomial premises conflict"};
                return;
            }
        }
        storage(sum(conditions_.size(), 1));
        conditions_.push_back(std::move(condition));
    }
    void require(const Expression &value, Property property) {
        if (property == Property::Nonzero) {
            if (const auto number = value.number_properties()) {
                if (number->zero) throw Failure{ErrorCode::Domain, "zero polynomial divisor"};
                return;
            }
        }
        append({value, property, true});
    }
    Expression result(semantics::Result value) {
        for (const auto &condition : value.conditions()) append(condition);
        return value.expression();
    }
    Expression normal(Expression value) {
        if (value.number_properties()) return value;
        auto simplified = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::formal_simplify(value, context()));
        }();
        value = result(std::move(simplified));
        if (domain_ != CoefficientDomain::Symbolic || value.number_properties()) return value;
        const auto fractional = [&](const auto &self, const Expression &term) -> bool {
            Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            switch (term.kind()) {
            case Kind::Divide: return true;
            case Kind::Negate: return self(self, take(term.child(0)));
            case Kind::Add: case Kind::Subtract: case Kind::Multiply:
            case Kind::NaryAdd: case Kind::NaryMultiply:
                for (std::size_t i = 0; i < term.child_count(); ++i)
                    if (self(self, take(term.child(i)))) return true;
                return false;
            case Kind::Power: {
                const auto properties = take(term.child(1)).number_properties();
                return properties && properties->integer &&
                    (properties->signbit || self(self, take(term.child(0))));
            }
            default: return false;
            }
        };
        if (!fractional(fractional, value) || take(detail::occurs_free(value, variable_, execution_))) return value;
        // Reduced coefficient fractions keep Euclidean remainders in a compact field representation.
        auto reduced = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(algebra::cancel(value, context()));
        }();
        return result(std::move(reduced));
    }
    bool is_zero(const Expression &value) {
        step();
        if (const auto properties = value.number_properties()) return properties->zero;
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(value, Property::Nonzero, context()));
        return proof.verdict() == Verdict::Disproven && proof.conditions().empty();
    }
    void trim(Coefficients &values) {
        while (!values.empty()) {
            step();
            values.back() = normal(std::move(values.back()));
            if (is_zero(values.back())) {
                values.pop_back();
                continue;
            }
            if (values.back().number_properties()) break;
            values.back() = expanded(std::move(values.back()));
            if (!is_zero(values.back())) break;
            values.pop_back();
        }
    }
    Expression expanded(Expression value) {
        auto expanded = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(expand(value, context()));
        }();
        return normal(result(std::move(expanded)));
    }
    void exact_tree(const Expression &value, bool rational = false) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.precision() != 0 || value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult)
            throw Unsupported{};
        if (const auto number = value.number_properties(); number && !number->finite) throw Unsupported{};
        if (rational) {
            switch (value.kind()) {
            case Kind::Number: case Kind::Symbol: rational = false; break;
            case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
            case Kind::NaryAdd: case Kind::NaryMultiply:
            case Kind::Negate: break;
            case Kind::Power: {
                const auto properties = take(value.child(1)).number_properties();
                if (properties && properties->integer) break;
                [[fallthrough]];
            }
            default:
                if (take(detail::occurs_free(value, variable_, execution_))) throw Unsupported{};
                rational = false;
            }
        }
        for (std::size_t i = 0; i < value.child_count(); ++i) exact_tree(take(value.child(i)), rational);
    }
    Expression coefficient(Expression value) {
        if (!(value.shape() == Shape{}) ||
            take(detail::occurs_free(value, variable_, execution_))) throw Unsupported{};
        value = normal(std::move(value));
        if (domain_ == CoefficientDomain::Symbolic) {
            require(value, Property::Finite);
            return value;
        }
        if (!value.number_properties()) throw Unsupported{};
        const auto properties = *value.number_properties();
        if (!properties.finite || (domain_ == CoefficientDomain::Integer && !properties.integer))
            throw Unsupported{};
        return value;
    }
    Coefficients input(const Expression &value) {
        take(detail::measure(value, execution_));
        exact_tree(value, true);
        return recognize(value);
    }
    Coefficients explicit_coefficients(Coefficients values) {
        storage(values.size());
        for (auto &value : values) {
            take(detail::measure(value, execution_));
            exact_tree(value);
            value = coefficient(std::move(value));
        }
        trim(values);
        return values;
    }
    Coefficients recognize(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (take(detail::structural_equal(value, variable_, execution_))) {
            auto values = blank(2);
            values[1] = one_;
            return values;
        }
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            auto scalar = coefficient(value);
            if (is_zero(scalar)) return {};
            storage(1);
            return {std::move(scalar)};
        }
        switch (value.kind()) {
        case Kind::Add:
        case Kind::NaryAdd:
        case Kind::Subtract: {
            auto left = recognize(take(value.child(0)));
            for (std::size_t i = 1; i < value.child_count(); ++i) {
                const auto right = recognize(take(value.child(i)));
                left = combined(std::move(left), right, value.kind() == Kind::Subtract);
            }
            return left;
        }
        case Kind::Negate: {
            auto values = recognize(take(value.child(0)));
            for (auto &entry : values) { step(); entry = normal(take(negate(entry, context()))); }
            return values;
        }
        case Kind::Multiply:
        case Kind::NaryMultiply: {
            auto values = recognize(take(value.child(0)));
            for (std::size_t i = 1; i < value.child_count(); ++i)
                values = convolution(values, recognize(take(value.child(i))));
            return values;
        }
        case Kind::Divide: {
            auto denominator = recognize(take(value.child(1)));
            if (denominator.empty()) throw Failure{ErrorCode::Domain, "zero polynomial divisor"};
            if (denominator.size() != 1) throw Unsupported{};
            auto numerator = recognize(take(value.child(0)));
            return scale_divide(std::move(numerator), denominator.front(), domain_);
        }
        case Kind::Power: {
            const auto exponent = take(value.child(1));
            const auto properties = exponent.number_properties();
            if (!properties || !properties->integer || properties->signbit) throw Unsupported{};
            const auto n = exponent_size(exponent);
            auto base = recognize(take(value.child(0)));
            if (!n) {
                const auto proof = take(semantics::query(take(value.child(0)), Property::Nonzero, context()));
                if (proof.verdict() != Verdict::Proven || !proof.conditions().empty())
                    throw Unsupported{};
                storage(1);
                return {one_};
            }
            if (base.empty()) return {};
            storage(sum(product(base.size() - 1, n), 1));
            Coefficients result{one_};
            auto remaining = n;
            while (remaining) {
                step();
                if (remaining & 1U) result = convolution(result, base);
                remaining >>= 1U;
                if (remaining) base = convolution(base, base);
            }
            return result;
        }
        default: throw Unsupported{};
        }
    }
    std::size_t exponent_size(Expression value) {
        if (take(numbers::bit_length(value, context())) > std::numeric_limits<std::size_t>::digits)
            throw Failure{ErrorCode::ResourceLimit, "polynomial degree overflow"};
        const auto two = take(integer(2, context()));
        std::size_t result = 0, bit = 0;
        while (!is_zero(value)) {
            step();
            auto division = take(numbers::divmod(value, two, context()));
            if (!is_zero(division.remainder)) result |= std::size_t{1} << bit;
            value = std::move(division.quotient);
            ++bit;
        }
        return result;
    }
    Coefficients combined(Coefficients left, const Coefficients &right, bool difference = false) {
        const auto size = std::max(left.size(), right.size());
        storage(size);
        left.resize(size, zero_);
        for (std::size_t i = 0; i < right.size(); ++i) {
            step();
            left[i] = normal(difference ? take(subtract(left[i], right[i], context())) :
                take(add(left[i], right[i], context())));
        }
        trim(left);
        return left;
    }
    Coefficients convolution(const Coefficients &left, const Coefficients &right) {
        if (left.empty() || right.empty()) return {};
        auto values = blank(sum(left.size(), right.size() - 1));
        for (std::size_t i = 0; i < left.size(); ++i) {
            step();
            if (is_zero(left[i])) continue;
            for (std::size_t j = 0; j < right.size(); ++j) {
                step();
                if (is_zero(right[j])) continue;
                auto term = take(multiply(left[i], right[j], context()));
                values[i + j] = normal(take(add(values[i + j], std::move(term), context())));
            }
        }
        trim(values);
        return values;
    }
    Coefficients scale_divide(Coefficients values, const Expression &divisor, CoefficientDomain domain) {
        require(divisor, Property::Nonzero);
        for (auto &value : values) {
            step();
            value = normal(take(divide(value, divisor, context())));
            if (domain == CoefficientDomain::Integer &&
                (!value.number_properties() || !value.number_properties()->integer)) throw Unsupported{};
        }
        trim(values);
        return values;
    }
    Division division(Coefficients dividend, const Coefficients &divisor, bool pseudo,
                      CoefficientDomain domain) {
        if (divisor.empty()) throw Failure{ErrorCode::Domain, "zero polynomial divisor"};
        require(divisor.back(), Property::Nonzero);
        if (dividend.size() < divisor.size()) return {{}, std::move(dividend), one_};
        auto quotient = blank(dividend.size() - divisor.size() + 1);
        auto multiplier = one_;
        while (!dividend.empty() && dividend.size() >= divisor.size()) {
            step();
            const auto shift = dividend.size() - divisor.size();
            auto leading = dividend.back();
            if (pseudo) {
                for (auto &entry : quotient) {
                    step(); entry = normal(take(multiply(entry, divisor.back(), context())));
                }
                for (auto &entry : dividend) {
                    step(); entry = normal(take(multiply(entry, divisor.back(), context())));
                }
                multiplier = normal(take(multiply(multiplier, divisor.back(), context())));
            } else {
                leading = normal(take(divide(leading, divisor.back(), context())));
                if (domain == CoefficientDomain::Integer &&
                    (!leading.number_properties() || !leading.number_properties()->integer)) throw Unsupported{};
            }
            quotient[shift] = normal(take(add(quotient[shift], leading, context())));
            // The leading terms cancel by construction, even when the field
            // coefficient normalizer cannot prove their syntactic equality.
            for (std::size_t j = 0; j + 1 < divisor.size(); ++j) {
                step();
                auto term = take(multiply(leading, divisor[j], context()));
                dividend[j + shift] = normal(take(subtract(dividend[j + shift], std::move(term), context())));
            }
            dividend.pop_back();
            trim(dividend);
        }
        trim(quotient);
        return {std::move(quotient), std::move(dividend), std::move(multiplier)};
    }
    Expression content(const Coefficients &values, CoefficientDomain domain) {
        if (values.empty()) return zero_;
        if (domain != CoefficientDomain::Integer) {
            require(values.back(), Property::Nonzero);
            return one_;
        }
        auto result = zero_;
        for (const auto &value : values) {
            step();
            result = take(numbers::gcd(result, value, context()));
            if (take(numeric_equal(result, one_, context()))) break;
        }
        return result;
    }
    Coefficients primitive(Coefficients values, CoefficientDomain domain) {
        if (values.empty()) return values;
        if (domain == CoefficientDomain::Symbolic) return values;
        if (domain == CoefficientDomain::Integer) {
            auto factor = content(values, domain);
            values = scale_divide(std::move(values), factor, domain);
        }
        if (take(numeric_compare(values.back(), zero_, context())) < 0)
            for (auto &value : values) { step(); value = take(negate(value, context())); }
        return values;
    }
    Coefficients monic(Coefficients values, CoefficientDomain domain) {
        if (values.empty()) return values;
        const auto leading = values.back();
        return scale_divide(std::move(values), leading, domain);
    }
    Coefficients gcd(Coefficients left, Coefficients right, CoefficientDomain domain) {
        auto factor = one_;
        if (domain == CoefficientDomain::Integer) {
            factor = take(numbers::gcd(content(left, domain), content(right, domain), context()));
            left = primitive(std::move(left), domain);
            right = primitive(std::move(right), domain);
        }
        // Fraction-free remainders keep symbolic field expressions small and
        // avoid introducing a denominator at every Euclidean elimination.
        while (!right.empty()) {
            step();
            if (domain != CoefficientDomain::Integer && right.size() == 1)
                return monic(std::move(right), domain);
            auto division = this->division(std::move(left), right, domain != CoefficientDomain::Rational, domain);
            left = std::move(right);
            right = std::move(division.remainder);
            if (domain == CoefficientDomain::Integer) right = primitive(std::move(right), domain);
        }
        if (domain != CoefficientDomain::Integer) return monic(std::move(left), domain);
        left = primitive(std::move(left), domain);
        for (auto &value : left) { step(); value = take(multiply(value, factor, context())); }
        return left;
    }
    Expression output(const Coefficients &values) {
        auto value = zero_;
        bool empty = true;
        for (std::size_t i = 0; i < values.size(); ++i) {
            step();
            if (is_zero(values[i])) continue;
            auto term = normal(values[i]);
            if (i) {
                auto monomial = i == 1 ? variable_ : take(power(variable_,
                    take(numbers::from_unsigned(i, context())), context()));
                term = term.number_properties() && take(numeric_equal(term, one_, context())) ?
                    std::move(monomial) : take(multiply(std::move(term), std::move(monomial), context()));
            }
            value = empty ? std::move(term) : take(add(std::move(value), std::move(term), context()));
            empty = false;
        }
        return value;
    }
    Expression evaluated(const Coefficients &values, const Expression &argument) {
        if (values.empty()) return zero_;
        auto result = values.back();
        for (std::size_t i = values.size() - 1; i != 0; --i) {
            step();
            result = normal(take(add(take(multiply(result, argument, context())), values[i - 1], context())));
        }
        return result;
    }
    // Homogeneous Horner evaluation gives q^degree * P(p/q) for integer P.
    std::pair<Expression, Expression> integer_evaluated(const Coefficients &values,
        const Expression &numerator, const Expression &divisor) {
        if (values.empty()) return {zero_, one_};
        auto value = values.back(), denominator = one_;
        const bool integral = take(numeric_equal(divisor, one_, context()));
        for (std::size_t i = values.size() - 1; i; --i) {
            step();
            value = take(multiply(value, numerator, context()));
            if (!integral) denominator = take(multiply(denominator, divisor, context()));
            if (!is_zero(values[i - 1]))
                value = take(add(value, integral ? values[i - 1] :
                    take(multiply(values[i - 1], denominator, context())), context()));
        }
        return {std::move(value), std::move(denominator)};
    }
    std::pair<Expression, Expression> integer_evaluated(const Coefficients &values, const Expression &argument) {
        const auto parts = take(numbers::rational_parts(argument, context()));
        return integer_evaluated(values, parts.numerator, parts.denominator);
    }
    int integer_sign_at(const Coefficients &values, const Expression &argument) {
        const auto value = integer_evaluated(values, argument);
        const auto properties = *value.first.number_properties();
        return properties.zero ? 0 : properties.signbit ? -1 : 1;
    }
    Coefficients differentiated(const Coefficients &values) {
        if (values.size() < 2) return {};
        storage(values.size() - 1);
        Coefficients result;
        result.reserve(values.size() - 1);
        for (std::size_t i = 1; i < values.size(); ++i) {
            step();
            result.push_back(normal(take(multiply(values[i], take(numbers::from_unsigned(i, context())), context()))));
        }
        trim(result);
        return result;
    }
    Coefficients square_free(Coefficients values) {
        if (values.size() < 2) return values;
        auto derivative = differentiated(values);
        auto factor = gcd(copy(values), std::move(derivative), domain_);
        auto division = this->division(std::move(values), factor, false, domain_);
        if (!division.remainder.empty())
            throw Failure{ErrorCode::InternalInvariant, "polynomial gcd did not divide its operand"};
        return domain_ == CoefficientDomain::Integer ? std::move(division.quotient) :
            monic(std::move(division.quotient), domain_);
    }
    Expression resultant(const Coefficients &left, const Coefficients &right) {
        if (left.empty() || right.empty()) return zero_;
        require(left.back(), Property::Nonzero);
        require(right.back(), Property::Nonzero);
        const auto m = left.size() - 1, n = right.size() - 1;
        if (!m) return n ? take(power(left.front(), take(numbers::from_unsigned(n, context())), context())) : one_;
        if (!n) return take(power(right.front(), take(numbers::from_unsigned(m, context())), context()));
        const auto size = sum(m, n);
        auto entries = blank(product(size, size));
        for (std::size_t row = 0; row < n; ++row) {
            step();
            for (std::size_t col = 0; col <= m; ++col) {
                step(); entries[row * size + row + col] = left[m - col];
            }
        }
        for (std::size_t row = 0; row < m; ++row) {
            step();
            for (std::size_t col = 0; col <= n; ++col) {
                step(); entries[(n + row) * size + row + col] = right[n - col];
            }
        }
        auto sylvester = take(matrix(size, size, std::move(entries), context()));
        auto determinant = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(linear_algebra::determinant(sylvester, context()));
        }();
        if (!determinant) throw Unsupported{};
        return expanded(std::move(*determinant));
    }
    std::vector<solve::PolynomialRoot> roots(Coefficients values, solve::RootDomain domain);
    template<class F>
    void square_free_factors(Coefficients values, F emit) {
        if (values.size() < 2) return;
        auto f = monic(std::move(values), CoefficientDomain::Rational);
        auto derivative = differentiated(f);
        auto repeated = gcd(copy(f), std::move(derivative), CoefficientDomain::Rational);
        auto remaining = division(std::move(f), repeated, false, CoefficientDomain::Rational).quotient;
        std::size_t multiplicity = 1;
        while (remaining.size() > 1) {
            step();
            auto common = gcd(copy(remaining), copy(repeated), CoefficientDomain::Rational);
            auto factor = division(std::move(remaining), common, false, CoefficientDomain::Rational).quotient;
            if (factor.size() > 1) emit(std::move(factor), multiplicity);
            remaining = std::move(common);
            repeated = division(std::move(repeated), remaining, false, CoefficientDomain::Rational).quotient;
            multiplicity = sum(multiplicity, 1);
        }
    }
    void measure_output(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        output_nodes_ = sum(output_nodes_, 1);
        take(execution_.nodes(output_nodes_));
        for (std::size_t i = 0; i < value.child_count(); ++i) measure_output(take(value.child(i)));
    }
    void measure_output(const Condition &condition) {
        take(semantics::detail::measure_condition(condition, execution_, output_nodes_));
    }
    std::vector<Condition> conditions() {
        for (const auto &condition : conditions_) measure_output(condition);
        std::vector<Condition> result;
        result.swap(conditions_);
        return result;
    }
    PolynomialValue value(Expression expression) {
        measure_output(expression);
        return {std::move(expression), conditions()};
    }

private:
    Execution execution_;
    Expression variable_;
    CoefficientDomain domain_;
    Expression zero_;
    Expression one_;
    std::vector<Condition> conditions_;
    std::size_t output_nodes_ = 0;
};

template<class T, class F>
Outcome<std::optional<T>> recognized(F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<T>> {
        try { return std::optional<T>(call()); }
        catch (const Unsupported &) { return std::optional<T>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::algebra::polynomial_detail
