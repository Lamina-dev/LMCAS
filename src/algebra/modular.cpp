#include <lmcas/modular.hpp>
#include <lmcas/numbers.hpp>

#include "core/expression_internal.hpp"

namespace lmcas::algebra {
namespace detail {
struct ResidueAccess {
    static Outcome<Residue> make(Expression value, Expression modulus, lmcas::detail::Execution &execution) {
        auto measured = execution.nodes(2);
        if (!measured) return measured.error();
        return Residue(std::move(value), std::move(modulus));
    }
};
} // namespace detail
namespace {
using lmcas::detail::Execution;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

void require(Outcome<void> result) {
    if (!result) throw result.error();
}

template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    return lmcas::detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Failure &failure) { return failure; }
    });
}

Expression integer_input(Expression value, Execution &execution) {
    require(execution.step());
    const auto parts = take(lmcas::detail::numeric_parts(value, execution));
    if (!parts.real) {
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::Domain, "integer input must be scalar"};
        throw Failure{ErrorCode::InvalidArgument, "integer input must be a closed numeric value"};
    }
    if ((parts.imaginary && !parts.imaginary->is_zero()) ||
        !parts.real->is_finite() || !parts.real->is_integer())
        throw Failure{ErrorCode::Domain, "input must be a finite real integer"};
    if (value.kind() == ExpressionKind::Number && value.precision() == 0) return value;
    return take(lmcas::detail::make_number(parts.real->exact_integer(execution), execution));
}

bool zero(const Expression &value) noexcept {
    return value.number_properties()->zero;
}

bool negative(const Expression &value) noexcept {
    const auto properties = *value.number_properties();
    return properties.signbit && !properties.zero;
}

void valid(const Residue &value, Execution &execution) {
    require(execution.step());
    if (!value.value() || !value.modulus())
        throw Failure{ErrorCode::InvalidArgument, "moved-from residue"};
}

void matching(const Residue &left, const Residue &right, Execution &execution) {
    valid(left, execution);
    valid(right, execution);
    if (take(numeric_compare(left.modulus(), right.modulus(), execution.context())) != 0)
        throw Failure{ErrorCode::Domain, "modular operands must have the same modulus"};
}

Expression canonical(Expression value, const Expression &modulus, Context &context) {
    auto remainder = take(numbers::divmod(std::move(value), modulus, context)).remainder;
    if (negative(remainder)) remainder = take(lmcas::add(std::move(remainder), modulus, context));
    return remainder;
}

std::vector<Expression> coefficients(const std::vector<Expression> &leading, Execution &execution) {
    require(execution.terms(leading.size()));
    std::vector<Expression> result;
    result.reserve(leading.size());
    for (const auto &coefficient : leading)
        result.push_back(integer_input(coefficient, execution));
    return result;
}

bool avoids_divisors(const Expression &prime, const std::vector<Expression> &leading,
                    Execution &execution) {
    for (const auto &coefficient : leading) {
        require(execution.step());
        if (zero(take(numbers::divmod(coefficient, prime, execution.context())).remainder)) return false;
    }
    return true;
}
} // namespace

Outcome<Residue> residue(Expression value, Expression modulus, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        value = integer_input(std::move(value), execution);
        modulus = integer_input(std::move(modulus), execution);
        if (zero(modulus) || negative(modulus))
            throw Failure{ErrorCode::Domain, "modulus must be positive"};
        require(execution.nodes(2));
        auto reduced = canonical(std::move(value), modulus, context);
        return detail::ResidueAccess::make(std::move(reduced), std::move(modulus), execution);
    });
}

Outcome<Residue> add(Residue left, Residue right, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        matching(left, right, execution);
        const auto distance = take(lmcas::subtract(left.modulus(), right.value(), context));
        auto result = take(numeric_compare(left.value(), distance, context)) >= 0
            ? take(lmcas::subtract(left.value(), distance, context))
            : take(lmcas::add(left.value(), right.value(), context));
        return detail::ResidueAccess::make(std::move(result), left.modulus(), execution);
    });
}

Outcome<Residue> subtract(Residue left, Residue right, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        matching(left, right, execution);
        auto result = take(numeric_compare(left.value(), right.value(), context)) >= 0
            ? take(lmcas::subtract(left.value(), right.value(), context))
            : take(lmcas::subtract(left.modulus(),
                take(lmcas::subtract(right.value(), left.value(), context)), context));
        return detail::ResidueAccess::make(std::move(result), left.modulus(), execution);
    });
}

Outcome<Residue> multiply(Residue left, Residue right, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        matching(left, right, execution);
        auto product = take(lmcas::multiply(left.value(), right.value(), context));
        auto result = canonical(std::move(product), left.modulus(), context);
        return detail::ResidueAccess::make(std::move(result), left.modulus(), execution);
    });
}

Outcome<Residue> divide(Residue left, Residue right, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        matching(left, right, execution);
        return multiply(std::move(left), take(inverse(std::move(right), context)), context);
    });
}

Outcome<Residue> negate(Residue value, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        valid(value, execution);
        if (zero(value.value())) return detail::ResidueAccess::make(value.value(), value.modulus(), execution);
        return detail::ResidueAccess::make(
            take(lmcas::subtract(value.modulus(), value.value(), context)), value.modulus(), execution);
    });
}

Outcome<Residue> inverse(Residue value, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        valid(value, execution);
        if (zero(value.value()))
            throw Failure{ErrorCode::Domain, "zero residue is not invertible"};
        auto result = take(extended_gcd(value.value(), value.modulus(), context));
        const auto one = take(integer(1, context));
        if (take(numeric_compare(result.gcd, one, context)) != 0)
            throw Failure{ErrorCode::Domain, "residue is not coprime to its modulus"};
        return detail::ResidueAccess::make(canonical(std::move(result.left), value.modulus(), context),
                                           value.modulus(), execution);
    });
}

Outcome<Residue> power(Residue value, Expression exponent, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        valid(value, execution);
        exponent = integer_input(std::move(exponent), execution);
        if (negative(exponent)) {
            value = take(inverse(std::move(value), context));
            exponent = take(lmcas::negate(std::move(exponent), context));
        }
        return detail::ResidueAccess::make(
            take(numbers::power_mod(value.value(), std::move(exponent), value.modulus(), context)),
            value.modulus(), execution);
    });
}

bool same_structure(const Residue &left, const Residue &right) noexcept {
    return lmcas::same_structure(left.modulus(), right.modulus()) &&
           lmcas::same_structure(left.value(), right.value());
}

Outcome<int> compare(Residue left, Residue right, Context &context) {
    return guarded([&]() -> Outcome<int> {
        Execution execution(context);
        valid(left, execution);
        valid(right, execution);
        const auto order = take(numeric_compare(left.modulus(), right.modulus(), context));
        return order != 0 ? order : take(numeric_compare(left.value(), right.value(), context));
    });
}

Outcome<Bezout> extended_gcd(Expression left, Expression right, Context &context) {
    return guarded([&]() -> Outcome<Bezout> {
        Execution execution(context);
        left = integer_input(std::move(left), execution);
        right = integer_input(std::move(right), execution);
        require(execution.nodes(3));
        const bool left_negative = negative(left), right_negative = negative(right);
        auto old_r = left_negative ? take(lmcas::negate(std::move(left), context)) : std::move(left);
        auto r = right_negative ? take(lmcas::negate(std::move(right), context)) : std::move(right);
        const auto zero_value = take(integer(0, context));
        const auto one = take(integer(1, context));
        auto old_s = one, s = zero_value, old_t = zero_value, t = one;
        while (!zero(r)) {
            require(execution.step());
            auto division = take(numbers::divmod(old_r, r, context));
            auto next_s = take(lmcas::subtract(old_s,
                take(lmcas::multiply(division.quotient, s, context)), context));
            auto next_t = take(lmcas::subtract(old_t,
                take(lmcas::multiply(division.quotient, t, context)), context));
            old_r = std::move(r);
            r = std::move(division.remainder);
            old_s = std::move(s);
            s = std::move(next_s);
            old_t = std::move(t);
            t = std::move(next_t);
        }
        if (left_negative) old_s = take(lmcas::negate(std::move(old_s), context));
        if (right_negative) old_t = take(lmcas::negate(std::move(old_t), context));
        return Bezout{std::move(old_r), std::move(old_s), std::move(old_t)};
    });
}

Outcome<Residue> crt(Residue left, Residue right, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        valid(left, execution);
        valid(right, execution);
        auto bezout = take(extended_gcd(left.modulus(), right.modulus(), context));
        if (take(numeric_compare(bezout.gcd, take(integer(1, context)), context)) != 0)
            throw Failure{ErrorCode::Domain, "CRT moduli must be coprime"};
        auto difference = take(lmcas::subtract(right.value(), left.value(), context));
        auto factor = canonical(take(lmcas::multiply(difference, bezout.left, context)), right.modulus(), context);
        auto modulus = take(lmcas::multiply(left.modulus(), right.modulus(), context));
        auto result = take(lmcas::add(left.value(),
            take(lmcas::multiply(left.modulus(), std::move(factor), context)), context));
        return detail::ResidueAccess::make(std::move(result), std::move(modulus), execution);
    });
}

Outcome<Residue> crt(const std::vector<Residue> &values, Context &context) {
    return guarded([&]() -> Outcome<Residue> {
        Execution execution(context);
        require(execution.step());
        require(execution.terms(values.size()));
        if (values.empty())
            throw Failure{ErrorCode::InvalidArgument, "CRT requires a nonempty residue list"};
        for (const auto &value : values) valid(value, execution);
        auto result = values.front();
        for (std::size_t i = 1; i < values.size(); ++i) {
            require(execution.step());
            result = take(crt(std::move(result), values[i], context));
        }
        require(execution.nodes(2));
        return result;
    });
}

Outcome<std::optional<Expression>> reconstruct_rational(Residue value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        Execution execution(context);
        valid(value, execution);
        const auto one = take(integer(1, context));
        const auto half = take(numbers::divmod(take(lmcas::subtract(value.modulus(), one, context)),
                                               take(integer(2, context)), context)).quotient;
        const auto bound = take(numbers::integer_sqrt(half, context));
        if (zero(bound)) return std::optional<Expression>{};
        auto old_r = value.modulus(), r = value.value();
        auto old_s = take(integer(0, context)), s = one;
        while (take(numeric_compare(r, bound, context)) > 0) {
            require(execution.step());
            auto division = take(numbers::divmod(old_r, r, context));
            auto next_s = take(lmcas::subtract(old_s,
                take(lmcas::multiply(division.quotient, s, context)), context));
            old_r = std::move(r);
            r = std::move(division.remainder);
            old_s = std::move(s);
            s = std::move(next_s);
        }
        // The Euclidean remainder is |n|; normalize the denominator's sign only
        // after the inclusive numerator bound has been established.
        if (negative(s)) {
            s = take(lmcas::negate(std::move(s), context));
            r = take(lmcas::negate(std::move(r), context));
        }
        if (zero(s) || take(numeric_compare(s, bound, context)) > 0 ||
            take(numeric_compare(take(numbers::gcd(r, s, context)), one, context)) != 0 ||
            take(numeric_compare(take(numbers::gcd(s, value.modulus(), context)), one, context)) != 0)
            return std::optional<Expression>{};
        const auto difference = take(lmcas::subtract(
            take(lmcas::multiply(value.value(), s, context)), r, context));
        if (!zero(take(numbers::divmod(difference, value.modulus(), context)).remainder))
            return std::optional<Expression>{};
        return std::optional<Expression>{take(rational(std::move(r), std::move(s), context))};
    });
}

Outcome<std::optional<std::uint64_t>> next_prime(std::uint64_t after, Context &context) {
    return guarded([&]() -> Outcome<std::optional<std::uint64_t>> {
        Execution execution(context);
        require(execution.step());
        if (after < 2) return std::optional<std::uint64_t>{2};
        constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
        if (after == maximum) return std::optional<std::uint64_t>{};
        require(execution.nodes(1));
        auto candidate = after + 1;
        if (candidate % 2 == 0) ++candidate;
        for (;;) {
            require(execution.step());
            const auto prime = take(lmcas::detail::Number::unsigned_integer(candidate, execution));
            if (take(prime.integer_prime(execution)).value_or(false))
                return std::optional<std::uint64_t>{candidate};
            if (candidate > maximum - 2) return std::optional<std::uint64_t>{};
            candidate += 2;
        }
    });
}

Outcome<bool> is_good_prime(std::uint64_t p, const std::vector<Expression> &leading, Context &context) {
    return guarded([&]() -> Outcome<bool> {
        Execution execution(context);
        require(execution.step());
        const auto inputs = coefficients(leading, execution);
        const auto prime = take(numbers::from_unsigned(p, context));
        if (take(numbers::is_prime(prime, context)).verdict() != semantics::Verdict::Proven) return false;
        return avoids_divisors(prime, inputs, execution);
    });
}

Outcome<std::vector<Expression>> good_primes(std::size_t count, const std::vector<Expression> &leading,
                                           std::uint64_t after, Context &context) {
    return guarded([&]() -> Outcome<std::vector<Expression>> {
        Execution execution(context);
        require(execution.step());
        if (count == 0) return std::vector<Expression>{};
        require(execution.nodes(count));
        require(execution.terms(count));
        const auto inputs = coefficients(leading, execution);
        for (const auto &coefficient : inputs) {
            require(execution.step());
            if (zero(coefficient))
                throw Failure{ErrorCode::Domain, "zero leading coefficient has no admissible prime"};
        }
        std::vector<Expression> result;
        result.reserve(count);
        while (result.size() < count) {
            require(execution.step());
            const auto candidate = take(next_prime(after, context));
            if (!candidate)
                throw Failure{ErrorCode::NumericalRange, "prime search exhausted the uint64 range"};
            after = *candidate;
            auto prime = take(numbers::from_unsigned(after, context));
            if (avoids_divisors(prime, inputs, execution)) result.push_back(std::move(prime));
        }
        return result;
    });
}

} // namespace lmcas::algebra
