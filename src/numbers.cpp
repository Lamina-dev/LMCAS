#include <lmcas/numbers.hpp>

#include "expression_internal.hpp"
#include "semantics_internal.hpp"
#include "real_order.hpp"

namespace lmcas::numbers {
namespace {
using detail::Execution;
using detail::Number;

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
    return detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Failure &failure) { return failure; }
    });
}

const Number &input(const Expression &value, Execution &execution) {
    require(execution.step());
    const auto parts = take(detail::numeric_parts(value, execution));
    if (!parts.real) {
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::Domain, "integer input must be scalar"};
        throw Failure{ErrorCode::InvalidArgument, "integer input must be a closed numeric value"};
    }
    if ((parts.imaginary && !parts.imaginary->is_zero()) ||
        !parts.real->is_finite() || !parts.real->is_integer())
        throw Failure{ErrorCode::Domain, "input must be a finite real integer"};
    return *parts.real;
}

bool concrete(const Expression &value, Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    require(execution.step());
    if (value.shape() && value.shape()->kind != ShapeKind::Scalar) return false;
    switch (value.kind()) {
    case ExpressionKind::Number: case ExpressionKind::AlgebraicRoot: return true;
    case ExpressionKind::Call:
        if (!value.function()) return false;
        break;
    case ExpressionKind::Complex: case ExpressionKind::Add: case ExpressionKind::Subtract:
    case ExpressionKind::Multiply: case ExpressionKind::Divide: case ExpressionKind::Power:
    case ExpressionKind::Negate: case ExpressionKind::Approximate: case ExpressionKind::RoundResult:
        break;
    default: return false;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!concrete(take(value.child(i)), execution)) return false;
    return true;
}

Expression resolve(Expression value, Execution &execution) {
    if (take(detail::numeric_parts(value, execution)).real) return value;
    auto simplified = take(semantics::simplify(value, execution.context()));
    if (simplified.conditions().empty()) value = simplified.expression();
    if (!take(detail::numeric_parts(value, execution)).real) {
        auto certified = take(detail::certify_real_value(value, execution));
        if (certified) value = std::move(*certified);
    }
    if (const auto *root = detail::algebraic(value); root && root->properties().integer)
        value = take(root->cartesian(execution))[0];
    return value;
}

const Number *machine_integer(Expression &value, Execution &execution) {
    require(execution.step());
    require(detail::measure(value, execution));
    if (value.shape() && value.shape()->kind != ShapeKind::Scalar)
        throw Failure{ErrorCode::Domain, "integer input must be scalar"};
    value = resolve(std::move(value), execution);
    const auto parts = take(detail::numeric_parts(value, execution));
    if (!parts.real) {
        const auto proof = take(semantics::query(value, semantics::Property::Integer, execution.context()));
        if (proof.verdict() == semantics::Verdict::Disproven && proof.conditions().empty())
            throw Failure{ErrorCode::Domain, "input must be a finite real integer"};
        return nullptr;
    }
    const auto &number = *parts.real;
    if ((parts.imaginary && !parts.imaginary->is_zero()) || !number.is_finite() || !number.is_integer())
        throw Failure{ErrorCode::Domain, "input must be a finite real integer"};
    require(execution.integer_bits(take(number.bit_length(execution))));
    return &number;
}

void nonnegative(const Number &value) {
    if (value.is_negative() && !value.is_zero())
        throw Failure{ErrorCode::Domain, "combinatorial arguments must be nonnegative"};
}

Number arrangements(const Number &total, const Number &selected, bool combinations, Execution &execution) {
    nonnegative(total);
    nonnegative(selected);
    const auto order = take(selected.compare(total, execution));
    if (order > 0) return take(Number::integer(0, execution));
    if (selected.is_zero() || (combinations && order == 0)) return take(Number::integer(1, execution));
    std::optional<Number> exact_total;
    const Number *n = &total;
    if (total.is_approximate()) {
        exact_total = take(total.exact_integer(execution));
        n = &*exact_total;
    }
    std::optional<Number> reduced;
    const Number *k = &selected;
    if (combinations) {
        reduced = take(selected.exact_integer(execution));
        auto complement = take(Number::subtract(*n, *reduced, execution));
        if (take(complement.compare(*reduced, execution)) < 0) reduced = std::move(complement);
        k = &*reduced;
    }
    auto one = take(Number::integer(1, execution));
    auto result = take(Number::integer(1, execution));
    auto index = take(Number::integer(0, execution));
    std::size_t iterations = 0;
    while (take(index.compare(*k, execution)) < 0) {
        require(execution.step());
        if (iterations == std::numeric_limits<std::size_t>::max())
            throw Failure{ErrorCode::ResourceLimit, "combinatorial iteration budget exhausted"};
        require(execution.terms(++iterations));
        auto factor = take(Number::subtract(*n, index, execution));
        index = take(Number::add(index, one, execution));
        if (combinations) {
            // Cancel the denominator before multiplying, so a fitting binomial
            // does not require a larger, subsequently cancelled intermediate.
            auto divisor = take(Number::integer_gcd(factor, index, execution));
            auto reduced_factor = take(Number::integer_divmod(factor, divisor, execution));
            auto reduced_index = take(Number::integer_divmod(index, divisor, execution));
            auto reduced_result = take(Number::integer_divmod(result, reduced_index[0], execution));
            if (!reduced_result[1].is_zero())
                throw Failure{ErrorCode::InternalInvariant, "nonintegral binomial recurrence"};
            result = take(Number::multiply(reduced_result[0], reduced_factor[0], execution));
        } else {
            result = take(Number::multiply(result, factor, execution));
        }
    }
    return result;
}
} // namespace

Outcome<Expression> from_unsigned(std::uint64_t value, Context &context) {
    Execution execution(context);
    return detail::make_number(Number::unsigned_integer(value, execution), execution);
}

Outcome<bool> is_concrete_scalar(Expression value, Context &context) {
    return guarded([&]() -> Outcome<bool> {
        Execution execution(context);
        require(detail::measure(value, execution));
        if (!concrete(value, execution)) return false;
        const auto finite = take(semantics::query(value, semantics::Property::Finite, context));
        if (finite.verdict() == semantics::Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "scalar must be finite"};
        return finite.verdict() == semantics::Verdict::Proven && finite.conditions().empty();
    });
}

Outcome<std::optional<std::int64_t>> to_int64(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<std::int64_t>> {
        Execution execution(context);
        const auto *number = machine_integer(value, execution);
        if (!number) return std::optional<std::int64_t>{};
        return std::optional<std::int64_t>{take(number->to_i64(execution))};
    });
}

Outcome<std::optional<std::uint64_t>> to_uint64(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::optional<std::uint64_t>> {
        Execution execution(context);
        const auto *number = machine_integer(value, execution);
        if (!number) return std::optional<std::uint64_t>{};
        return std::optional<std::uint64_t>{take(number->to_u64(execution))};
    });
}

Outcome<RationalParts> rational_parts(Expression value, Context &context) {
    return guarded([&]() -> Outcome<RationalParts> {
        Execution execution(context);
        require(detail::measure(value, execution));
        value = resolve(std::move(value), execution);
        if (const auto *root = detail::algebraic(value); root && take(root->is_rational(execution)))
            value = take(root->cartesian(execution))[0];
        const auto parts = take(detail::numeric_parts(value, execution));
        if (!parts.real)
            throw Failure{ErrorCode::InvalidArgument, "ratio input must be a closed numeric value"};
        if (!parts.real->is_finite() || (parts.imaginary && !parts.imaginary->is_zero()))
            throw Failure{ErrorCode::Domain, "ratio input must be finite and real"};
        require(execution.nodes(2));
        if (value.kind() == ExpressionKind::Number && value.precision() == 0 && parts.real->is_integer()) {
            require(execution.integer_bits(take(parts.real->bit_length(execution))));
            return RationalParts{std::move(value), take(integer(1, context))};
        }
        auto ratio = take(parts.real->rational_parts(execution));
        auto numerator = take(detail::make_number(std::move(ratio[0]), execution));
        auto denominator = take(detail::make_number(std::move(ratio[1]), execution));
        return RationalParts{std::move(numerator), std::move(denominator)};
    });
}

Outcome<IntegerDivision> divmod(Expression dividend, Expression divisor, Context &context) {
    return guarded([&]() -> Outcome<IntegerDivision> {
        Execution execution(context);
        const auto &a = input(dividend, execution);
        const auto &b = input(divisor, execution);
        auto result = take(Number::integer_divmod(a, b, execution));
        auto quotient = take(detail::make_number(std::move(result[0]), execution));
        auto remainder = take(detail::make_number(std::move(result[1]), execution));
        return IntegerDivision{std::move(quotient), std::move(remainder)};
    });
}

Outcome<Expression> integer_sqrt(Expression value, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        return detail::make_number(input(value, execution).integer_sqrt(execution), execution);
    });
}

Outcome<Expression> gcd(Expression left, Expression right, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &a = input(left, execution);
        const auto &b = input(right, execution);
        return detail::make_number(Number::integer_gcd(a, b, execution), execution);
    });
}

Outcome<Expression> lcm(Expression left, Expression right, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &a = input(left, execution);
        const auto &b = input(right, execution);
        return detail::make_number(Number::integer_lcm(a, b, execution), execution);
    });
}

Outcome<Expression> power_mod(Expression base, Expression exponent, Expression modulus, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &b = input(base, execution);
        const auto &e = input(exponent, execution);
        const auto &m = input(modulus, execution);
        return detail::make_number(Number::integer_power_mod(b, e, m, execution), execution);
    });
}

Outcome<Expression> shift_left(Expression value, Expression count, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(value, execution);
        const auto &shift = input(count, execution);
        return detail::make_number(n.integer_shift(shift, true, execution), execution);
    });
}

Outcome<Expression> shift_right(Expression value, Expression count, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(value, execution);
        const auto &shift = input(count, execution);
        return detail::make_number(n.integer_shift(shift, false, execution), execution);
    });
}

Outcome<std::size_t> bit_length(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::size_t> {
        Execution execution(context);
        return input(value, execution).bit_length(execution);
    });
}

Outcome<std::size_t> trailing_zeros(Expression value, Context &context) {
    return guarded([&]() -> Outcome<std::size_t> {
        Execution execution(context);
        return input(value, execution).trailing_zeros(execution);
    });
}

Outcome<bool> is_perfect_square(Expression value, Context &context) {
    return guarded([&]() -> Outcome<bool> {
        Execution execution(context);
        const auto &n = input(value, execution);
        if (n.is_negative() && !n.is_zero()) return false;
        auto root = take(n.integer_sqrt(execution));
        auto square = take(Number::multiply(root, root, execution));
        return take(square.compare(n, execution)) == 0;
    });
}

Outcome<semantics::Proof> is_prime(Expression value, Context &context) {
    return guarded([&]() -> Outcome<semantics::Proof> {
        Execution execution(context);
        const auto result = take(input(value, execution).integer_prime(execution));
        return semantics::detail::SemanticAccess::proof(!result ? semantics::Verdict::Undetermined :
            *result ? semantics::Verdict::Proven : semantics::Verdict::Disproven);
    });
}

Outcome<Expression> factorial(Expression value, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(value, execution);
        return detail::make_number(arrangements(n, n, false, execution), execution);
    });
}

Outcome<Expression> permutations(Expression total, Expression selected, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(total, execution);
        const auto &k = input(selected, execution);
        return detail::make_number(arrangements(n, k, false, execution), execution);
    });
}

Outcome<Expression> combinations(Expression total, Expression selected, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(total, execution);
        const auto &k = input(selected, execution);
        return detail::make_number(arrangements(n, k, true, execution), execution);
    });
}

Outcome<Expression> multinomial(Expression total, const std::vector<Expression> &groups, Context &context) {
    return guarded([&]() -> Outcome<Expression> {
        Execution execution(context);
        const auto &n = input(total, execution);
        nonnegative(n);
        require(execution.terms(groups.size()));
        // Historical multinomial accepts the empty product independently of n.
        if (groups.empty()) return detail::make_number(Number::integer(1, execution), execution);
        const Number *first = nullptr;
        std::optional<Number> sum;
        for (const auto &group : groups) {
            const auto &g = input(group, execution);
            nonnegative(g);
            if (g.is_zero()) continue;
            if (!first) { first = &g; continue; }
            if (!sum) sum = take(first->exact_integer(execution));
            auto exact = take(g.exact_integer(execution));
            *sum = take(Number::add(*sum, exact, execution));
        }
        if (!sum) {
            if (first ? take(first->compare(n, execution)) != 0 : !n.is_zero())
                throw Failure{ErrorCode::Domain, "multinomial groups must sum to the total"};
            return detail::make_number(Number::integer(1, execution), execution);
        }
        if (take(sum->compare(n, execution)) != 0)
            throw Failure{ErrorCode::Domain, "multinomial groups must sum to the total"};
        auto remaining = std::move(*sum);
        auto result = take(Number::integer(1, execution));
        for (const auto &group : groups) {
            const auto &g = input(group, execution);
            if (g.is_zero()) continue;
            if (take(g.compare(remaining, execution)) == 0) break;
            auto factor = arrangements(remaining, g, true, execution);
            result = take(Number::multiply(result, factor, execution));
            auto exact = take(g.exact_integer(execution));
            remaining = take(Number::subtract(remaining, exact, execution));
        }
        return detail::make_number(std::move(result), execution);
    });
}

} // namespace lmcas::numbers
