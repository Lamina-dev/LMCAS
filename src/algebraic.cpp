#include <lmcas/algebraic.hpp>
#include <lmcas/numbers.hpp>

#include "algebraic_data.hpp"
#include "expression_internal.hpp"
#include "root_isolation.hpp"

#include <cmath>
#include <mutex>

namespace lmcas::detail {
namespace {
using namespace algebra::root_detail;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::take;
using Domain = algebra::CoefficientDomain;

PolynomialWork work(Context &context) {
    return PolynomialWork(take(symbol("_root", context)), Domain::Rational, context);
}
Expression exact_value(const Expression &value, Execution &execution) {
    const auto *input = number(value);
    if (!input || !input->is_finite())
        throw Failure{ErrorCode::InvalidArgument, "algebraic coordinate requires a finite numeric real value"};
    return take(make_number(input->exact_value(execution), execution));
}
bool point(const RealRootInterval &root, Context &context) {
    Execution execution(context);
    take(execution.step());
    return same_structure(root.lower, root.upper);
}
int compare_rational(RealRootInterval root, const Expression &value, Execution &execution) {
    if (const auto *input = number(value); input && !input->is_finite())
        return input->is_negative() ? 1 : -1;
    const auto rational = exact_value(value, execution);
    auto &context = execution.context();
    if (point(root, context)) return take(numeric_compare(root.lower, rational, context));
    if (take(numeric_compare(rational, root.lower, context)) <= 0) return 1;
    if (take(numeric_compare(rational, root.upper, context)) >= 0) return -1;
    auto arithmetic = work(context);
    const auto &polynomial = defining_polynomial(root);
    const auto sign = arithmetic.integer_sign_at(polynomial, rational);
    if (!sign) return 0;
    auto lower_sign = arithmetic.integer_sign_at(polynomial, root.lower);
    if (!lower_sign)
        lower_sign = arithmetic.integer_sign_at(arithmetic.differentiated(polynomial), root.lower);
    return sign == lower_sign ? 1 : -1;
}
bool contains(const RealRootInterval &root, const Expression &value, Context &context) {
    const auto lower = take(numeric_compare(value, root.lower, context));
    const auto upper = take(numeric_compare(value, root.upper, context));
    return point(root, context) ? lower == 0 : lower > 0 && upper < 0;
}
bool exact_root(const RealRootInterval &root, const Expression &candidate, PolynomialWork &arithmetic) {
    return contains(root, candidate, arithmetic.context()) &&
        arithmetic.integer_sign_at(defining_polynomial(root), candidate) == 0;
}
Expression floor_rational(const Expression &value, Context &context) {
    auto parts = take(numbers::rational_parts(value, context));
    auto division = take(numbers::divmod(parts.numerator, parts.denominator, context));
    if (parts.numerator.number_properties()->signbit && !division.remainder.number_properties()->zero)
        return take(subtract(division.quotient, take(integer(1, context)), context));
    return division.quotient;
}
AlgebraicProperties properties(RealRootInterval &root, Execution &execution) {
    auto arithmetic = work(execution.context());
    const int sign = compare_rational(root, arithmetic.zero(), execution);
    if (sign == 0) {
        root.lower = arithmetic.zero(); root.upper = arithmetic.zero();
        return {true, true, 0};
    }
    while (!point(root, execution.context()) &&
           take(numeric_compare(take(subtract(root.upper, root.lower, execution.context())),
                                arithmetic.one(), execution.context())) > 0) {
        arithmetic.step();
        refine_real_root(root, execution.context());
    }
    if (point(root, execution.context())) return {true, root.lower.number_properties()->integer, sign};
    auto candidate = take(add(floor_rational(root.lower, execution.context()), arithmetic.one(), execution.context()));
    if (exact_root(root, candidate, arithmetic)) {
        root.lower = candidate; root.upper = candidate;
        return {true, true, sign};
    }
    return {true, false, sign};
}
bool resolve_rational(RealRootInterval &root, PolynomialWork &arithmetic) {
    auto &context = arithmetic.context();
    const auto &polynomial = defining_polynomial(root);
    auto bound = polynomial.back();
    if (bound.number_properties()->signbit) bound = take(negate(bound, context));
    const auto width = take(subtract(root.upper, root.lower, context));
    auto lower = root.lower, upper = root.upper;
    bool reciprocal = false;
    if (take(numeric_compare(take(multiply(width, take(multiply(bound, bound, context)), context)),
                             arithmetic.one(), context)) >= 0) {
        std::size_t first = 0;
        while (arithmetic.is_zero(polynomial[first])) { arithmetic.step(); ++first; }
        bound = polynomial[first];
        if (bound.number_properties()->signbit) bound = take(negate(bound, context));
        // Reversing the nonzero-root polynomial bounds the rational numerator.
        // The cross-product test also certifies that both endpoints share a sign.
        if (take(numeric_compare(take(multiply(width, take(multiply(bound, bound, context)), context)),
                                 take(multiply(lower, upper, context)), context)) >= 0) return false;
        lower = take(divide(arithmetic.one(), root.upper, context));
        upper = take(divide(arithmetic.one(), root.lower, context));
        reciprocal = true;
    }
    auto midpoint = take(divide(take(add(lower, upper, context)), take(integer(2, context)), context));
    const bool negative = midpoint.number_properties()->signbit;
    if (negative) midpoint = take(negate(midpoint, context));
    auto parts = take(numbers::rational_parts(midpoint, context));
    auto p0 = arithmetic.zero(), p1 = arithmetic.one();
    auto q0 = arithmetic.one(), q1 = arithmetic.zero();
    // The rational-root theorem bounds q by the primitive leading coefficient.
    // At width < 1/A^2, a rational root is a midpoint convergent (Legendre).
    while (!arithmetic.is_zero(parts.denominator)) {
        arithmetic.step();
        auto divided = take(numbers::divmod(parts.numerator, parts.denominator, context));
        auto p = take(add(take(multiply(divided.quotient, p1, context)), p0, context));
        auto q = take(add(take(multiply(divided.quotient, q1, context)), q0, context));
        if (take(numeric_compare(q, bound, context)) > 0) break;
        if (!reciprocal || !arithmetic.is_zero(p)) {
            auto candidate = reciprocal ? take(divide(q, p, context)) : take(divide(p, q, context));
            if (negative) candidate = take(negate(candidate, context));
            if (exact_root(root, candidate, arithmetic)) {
                root.lower = candidate; root.upper = candidate;
                return true;
            }
        }
        p0 = std::move(p1); p1 = std::move(p);
        q0 = std::move(q1); q1 = std::move(q);
        parts.numerator = std::move(parts.denominator);
        parts.denominator = std::move(divided.remainder);
    }
    return true;
}

Number rounded(RealRootInterval root, std::int64_t precision, Execution &execution) {
    auto arithmetic = work(execution.context());
    arithmetic.storage(defining_polynomial(root).size());
    const auto two = take(integer(2, execution.context()));
    (void)properties(root, execution);
    bool rational_resolved = false;
    for (;;) {
        arithmetic.step();
        if (!rational_resolved) rational_resolved = resolve_rational(root, arithmetic);
        if (point(root, execution.context())) return take(number(root.lower)->approximate(precision, execution));
        std::uint32_t lower_flags = 0, upper_flags = 0;
        auto lower = take(number(root.lower)->rounding_probe(precision, lower_flags, execution));
        auto upper = take(number(root.upper)->rounding_probe(precision, upper_flags, execution));
        if (!rational_resolved) {
            std::optional<Expression> a, b;
            if (lower.is_finite()) a = take(make_number(lower.exact_value(execution), execution));
            if (upper.is_finite()) b = take(make_number(upper.exact_value(execution), execution));
            for (const auto *candidate : {&a, &b})
                if (*candidate && exact_root(root, **candidate, arithmetic))
                    return take(number(**candidate)->approximate(precision, execution));
            if (a && b) {
                auto midpoint = take(divide(take(add(*a, *b, execution.context())), two, execution.context()));
                if (exact_root(root, midpoint, arithmetic))
                    return take(number(midpoint)->approximate(precision, execution));
            }
        }
        constexpr auto rounding = LMMC_DECIMAL_INEXACT | LMMC_DECIMAL_ROUNDED;
        if (take(lower.compare(upper, execution)) == 0 &&
            lower.is_negative() == upper.is_negative() &&
            ((lower_flags ^ upper_flags) & ~rounding) == 0)
            return take(Number::finish_probe(std::move(lower), lower_flags | upper_flags, execution));
        refine_real_root(root, execution.context());
    }
}
} // namespace

Outcome<AlgebraicRoot> AlgebraicRoot::create(std::vector<Expression> coefficients,
                                            std::size_t index, Execution &execution) {
    return guarded([&]() -> Outcome<AlgebraicRoot> {
        try {
            auto arithmetic = work(execution.context());
            arithmetic.storage(coefficients.size());
            for (auto &coefficient : coefficients) {
                arithmetic.step();
                take(measure(coefficient, execution));
                const auto *value = number(coefficient);
                if (!value || !value->is_finite() || value->is_approximate())
                    return Failure{ErrorCode::InvalidArgument, "algebraic coefficients must be exact rationals"};
                coefficient = take(make_number(value->exact_value(execution), execution));
            }
            arithmetic.trim(coefficients);
            if (coefficients.size() < 2)
                return Failure{ErrorCode::InvalidArgument, "algebraic root requires a nonconstant polynomial"};
            coefficients = arithmetic.square_free(std::move(coefficients));
            if (index >= coefficients.size() - 1)
                return Failure{ErrorCode::InvalidArgument, "algebraic root index out of range"};
            std::uint64_t hash = index;
            for (const auto &coefficient : coefficients) {
                arithmetic.step();
                hash ^= structural_hash(coefficient) + UINT64_C(0x9e3779b97f4a7c15) + (hash << 6) + (hash >> 2);
            }
            AlgebraicProperties facts{false, false, 0};
            std::optional<RealRootInterval> real;
            if (index < real_root_count(coefficients, execution.context())) {
                auto roots = isolate_real_roots(coefficients, execution.context());
                real = std::move(roots[index]);
                facts = detail::properties(*real, execution);
            }
            return AlgebraicRoot(std::make_shared<const AlgebraicRootData>(
                std::make_shared<const AlgebraicPolynomial>(std::move(coefficients)),
                index, hash, facts, std::move(real)));
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::vector<Expression>> AlgebraicRoot::create_batch(std::vector<Expression> coefficients,
                                                             bool real_only, Execution &execution) {
    return guarded([&]() -> Outcome<std::vector<Expression>> {
        try {
            auto arithmetic = work(execution.context());
            arithmetic.storage(coefficients.size());
            auto real = isolate_real_roots(coefficients, execution.context());
            const auto count = real_only ? real.size() : coefficients.size() - 1;
            arithmetic.storage(count);
            std::vector<Expression> result;
            result.reserve(count);
            auto polynomial = std::make_shared<const AlgebraicPolynomial>(std::move(coefficients));
            for (std::size_t index = 0; index < count; ++index) {
                arithmetic.step();
                AlgebraicProperties facts{false, false, 0};
                std::optional<RealRootInterval> interval;
                if (index < real.size()) {
                    interval = std::move(real[index]);
                    facts = detail::properties(*interval, execution);
                    // Continued fractions decide rationality after sufficient
                    // refinement, without enumerating divisors of huge integers.
                    while (!point(*interval, execution.context()) && !resolve_rational(*interval, arithmetic)) {
                        arithmetic.step();
                        refine_real_root(*interval, execution.context());
                    }
                    if (point(*interval, execution.context())) {
                        result.push_back(interval->lower);
                        continue;
                    }
                }
                std::uint64_t hash = index;
                for (const auto &coefficient : polynomial->coefficients) {
                    arithmetic.step();
                    hash ^= structural_hash(coefficient) + UINT64_C(0x9e3779b97f4a7c15) + (hash << 6) + (hash >> 2);
                }
                auto root = AlgebraicRoot(std::make_shared<const AlgebraicRootData>(
                    polynomial, index, hash, facts, std::move(interval), false));
                result.push_back(take(make_compound(
                    ExpressionKind::AlgebraicRoot, {}, 0, 0, 0, execution, std::move(root))));
            }
            return result;
        } catch (const Failure &failure) { return failure; }
    });
}
Expression AlgebraicRoot::real_value(RealRootInterval interval, Execution &execution) {
    auto arithmetic = work(execution.context());
    const auto facts = detail::properties(interval, execution);
    while (!point(interval, execution.context()) && !resolve_rational(interval, arithmetic)) {
        arithmetic.step();
        refine_real_root(interval, execution.context());
    }
    if (point(interval, execution.context())) return interval.lower;
    const auto &defining = defining_polynomial(interval);
    auto coefficients = arithmetic.scale_divide(arithmetic.copy(defining), defining.back(), Domain::Rational);
    std::uint64_t hash = interval.ordinal;
    for (const auto &coefficient : coefficients) {
        arithmetic.step();
        hash ^= structural_hash(coefficient) + UINT64_C(0x9e3779b97f4a7c15) + (hash << 6) + (hash >> 2);
    }
    auto root = AlgebraicRoot(std::make_shared<const AlgebraicRootData>(
        std::make_shared<const AlgebraicPolynomial>(std::move(coefficients)),
        interval.ordinal, hash, facts, std::move(interval), false));
    return take(make_compound(ExpressionKind::AlgebraicRoot, {}, 0, 0, 0, execution, std::move(root)));
}
Outcome<std::array<Expression, 2>> AlgebraicRoot::cartesian(Execution &execution) const {
    return guarded([&]() -> Outcome<std::array<Expression, 2>> {
        try {
            auto arithmetic = work(execution.context());
            const auto coordinate = [&](RealRootInterval interval) {
                return real_value(std::move(interval), execution);
            };
            if (data_->real) return std::array<Expression, 2>{coordinate(*data_->real), arithmetic.zero()};
            const auto &interval = data_->complex_interval(execution.context());
            return std::array<Expression, 2>{coordinate(interval.real), coordinate(interval.imaginary)};
        } catch (const Failure &failure) { return failure; }
    });
}
const std::vector<Expression> &AlgebraicRoot::coefficients() const noexcept { return data_->polynomial->coefficients; }
std::size_t AlgebraicRoot::index() const noexcept { return data_->index; }
std::uint64_t AlgebraicRoot::hash() const noexcept { return data_->hash; }
const AlgebraicProperties &AlgebraicRoot::properties() const noexcept { return data_->properties; }
Outcome<bool> AlgebraicRoot::is_rational(Execution &execution) const {
    return guarded([&]() -> Outcome<bool> {
        try {
            take(execution.step());
            std::lock_guard<std::mutex> lock(data_->rationality_mutex);
            take(execution.step());
            if (data_->rationality) return *data_->rationality;
            if (point(*data_->real, execution.context())) {
                data_->rationality = true;
                return true;
            }
            auto arithmetic = work(execution.context());
            arithmetic.storage(coefficients().size());
            auto root = *data_->real;
            while (!point(root, execution.context()) && !resolve_rational(root, arithmetic)) {
                arithmetic.step();
                refine_real_root(root, execution.context());
            }
            const bool rational = point(root, execution.context());
            // Publish only completed evidence; failures leave the query retryable.
            data_->rationality = rational;
            return rational;
        } catch (const Failure &failure) { return failure; }
    });
}
bool AlgebraicRoot::same(const AlgebraicRoot &other) const noexcept {
    if (data_ == other.data_) return true;
    if (index() != other.index() || hash() != other.hash() || coefficients().size() != other.coefficients().size()) return false;
    for (std::size_t i = 0; i < coefficients().size(); ++i)
        if (!same_structure(coefficients()[i], other.coefficients()[i])) return false;
    return true;
}
Outcome<bool> AlgebraicRoot::same(const AlgebraicRoot &other, Execution &execution) const noexcept {
    auto checked = execution.step(coefficients().size());
    if (!checked) return checked.error();
    return same(other);
}
const AlgebraicRoot *algebraic(const Expression &value) noexcept {
    const auto *node = ExpressionAccess::get(value);
    return node && node->kind == Kind::AlgebraicRoot ?
        std::get_if<AlgebraicRoot>(&compound(*node)->metadata) : nullptr;
}
Outcome<Expression> AlgebraicRoot::approximate(std::int64_t precision, Execution &execution) const {
    return guarded([&]() -> Outcome<Expression> {
        try {
            take(execution.step());
            take(execution.decimal_context(precision));
            if (data_->real) return make_number(rounded(*data_->real, precision, execution), execution);
            const auto &root = data_->complex_interval(execution.context());
            auto real = rounded(root.real, precision, execution);
            auto imaginary = rounded(root.imaginary, precision, execution);
            return make_complex(std::array<Number, 2>{std::move(real), std::move(imaginary)}, execution);
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<int> AlgebraicRoot::compare(const AlgebraicRoot &other, Execution &execution) const {
    return guarded([&]() -> Outcome<int> {
        try {
            take(execution.step());
            if (!data_->real || !other.data_->real)
                return Failure{ErrorCode::InvalidArgument, "numeric comparison requires real algebraic values"};
            if (take(same(other, execution))) return 0;
            return compare_real_roots(*data_->real, *other.data_->real, execution.context());
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<int> AlgebraicRoot::compare(const Expression &rational, Execution &execution) const {
    return guarded([&]() -> Outcome<int> {
        try {
            take(execution.step());
            if (!data_->real)
                return Failure{ErrorCode::InvalidArgument, "numeric comparison requires real algebraic values"};
            if (const auto *root = algebraic(rational)) return compare(*root, execution);
            return compare_rational(*data_->real, rational, execution);
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::optional<bool>> AlgebraicRoot::equal(const Expression &other, Execution &execution) const {
    return guarded([&]() -> Outcome<std::optional<bool>> {
        try {
            take(execution.step());
            const auto *root = algebraic(other);
            if (root) {
                if (take(same(*root, execution))) return std::optional<bool>{true};
                if (properties().real != root->properties().real) return std::optional<bool>{false};
                if (properties().real) return std::optional<bool>{take(compare(*root, execution)) == 0};
                const auto &left = data_->complex_interval(execution.context());
                const auto &right = root->data_->complex_interval(execution.context());
                return std::optional<bool>{
                    compare_real_roots(left.real, right.real, execution.context()) == 0 &&
                    compare_real_roots(left.imaginary, right.imaginary, execution.context()) == 0};
            }
            const Expression *real = &other, *imaginary = nullptr;
            if (other.kind() == Kind::Complex) {
                const auto &children = compound(*ExpressionAccess::get(other))->children;
                real = take(numeric_real(children[0], execution));
                imaginary = take(numeric_real(children[1], execution));
                if (!real || !imaginary) return std::optional<bool>{};
            } else if (!number(other)) return std::optional<bool>{};
            if (number(*real) && !number(*real)->is_finite()) return std::optional<bool>{false};
            const bool is_real = !imaginary || (number(*imaginary) ? number(*imaginary)->is_zero() :
                algebraic(*imaginary)->properties().sign == 0);
            if (is_real != properties().real) return std::optional<bool>{false};
            const auto coordinate_order = [&](const RealRootInterval &coordinate, const Expression &value) {
                if (const auto *selected = algebraic(value))
                    return compare_real_roots(coordinate, *selected->data_->real, execution.context());
                return compare_rational(coordinate, value, execution);
            };
            if (is_real) return std::optional<bool>{coordinate_order(*data_->real, *real) == 0};
            const auto &value = data_->complex_interval(execution.context());
            return std::optional<bool>{coordinate_order(value.real, *real) == 0 &&
                coordinate_order(value.imaginary, *imaginary) == 0};
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<double> AlgebraicRoot::to_binary64(Execution &execution) const {
    return guarded([&]() -> Outcome<double> {
        try {
            take(execution.step());
            if (!data_->real) return Failure{ErrorCode::InvalidArgument, "binary64 export requires a real algebraic value"};
            auto root = *data_->real;
            auto arithmetic = work(execution.context());
            for (;;) {
                arithmetic.step();
                if (point(root, execution.context())) return number(root.lower)->to_binary64(execution);
                auto a = number(root.lower)->to_binary64(execution);
                auto b = number(root.upper)->to_binary64(execution);
                if ((!a && a.error().code != ErrorCode::NumericalRange) ||
                    (!b && b.error().code != ErrorCode::NumericalRange)) return !a ? a.error() : b.error();
                if (a && b) {
                    if (a.value() == b.value() && std::signbit(a.value()) == std::signbit(b.value())) return a.value();
                    auto left = take(make_number(take(Number::from_binary64(a.value(), execution)).exact_value(execution), execution));
                    auto right = take(make_number(take(Number::from_binary64(b.value(), execution)).exact_value(execution), execution));
                    auto midpoint = take(divide(take(add(left, right, execution.context())),
                        take(integer(2, execution.context())), execution.context()));
                    if (exact_root(root, midpoint, arithmetic)) return number(midpoint)->to_binary64(execution);
                } else if (!a && !b && root.lower.number_properties()->signbit == root.upper.number_properties()->signbit)
                    return a.error();
                refine_real_root(root, execution.context());
            }
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::detail

namespace lmcas::algebra {
Outcome<std::optional<Expression>> algebraic_root(Expression polynomial, Expression variable,
                                                  std::size_t index, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            polynomial_detail::PolynomialWork work(variable, CoefficientDomain::Rational, context);
            detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
            auto coefficients = work.input(polynomial);
            detail::Execution execution(context);
            auto root = polynomial_detail::take(detail::AlgebraicRoot::create(std::move(coefficients), index, execution));
            return std::optional<Expression>{polynomial_detail::take(detail::make_compound(
                ExpressionKind::AlgebraicRoot, {}, 0, 0, 0, execution, std::move(root)))};
        } catch (const polynomial_detail::Unsupported &) { return std::optional<Expression>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::algebra
