#include <lmcas/algebra.hpp>
#include <lmcas/algebraic.hpp>
#include <lmcas/factorization.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/sets.hpp>

#include "algebraic_data.hpp"
#include "algebraic_internal.hpp"
#include "core/expression_internal.hpp"
#include "prime_field.hpp"
#include "root_isolation.hpp"

#include <lmcas/modular.hpp>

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
bool excludes_rationals(const RealRootInterval &root, PolynomialWork &work) {
    using algebra::polynomial_detail::PrimeField;
    const auto &p = defining_polynomial(root);
    // A rational root survives every degree-preserving reduction. Test
    // all residues at once with the same gcd used for square-free proofs.
    // Keep X^q-X within the input degree and charge at most one residue
    // per bit of the denominator bound across all probes.
    auto remaining = take(numbers::bit_length(p.back(), work.context()));
    std::uint64_t after = 1;
    while (after + 1 < p.size() && after < remaining) {
        auto q = take(algebra::next_prime(after, work.context()));
        if (!q || *q >= p.size() || *q > remaining || *q >= (1u << 31)) break;
        after = *q;
        remaining -= *q;
        PrimeField field(static_cast<PrimeField::Word>(*q), work.context());
        PrimeField::Vector image;
        if (!field.project(p, image)) continue;
        PrimeField::Vector residues(*q + 1);
        residues[1] = field.p - 1;
        residues.back() = 1;
        if (field.coprime(std::move(image), std::move(residues))) return true;
    }
    return false;
}

bool resolve_rational(RealRootInterval &root, PolynomialWork &arithmetic) {
    auto &context = arithmetic.context();
    if (point(root, context)) return true;
    const auto &polynomial = defining_polynomial(root);
    // For a rational root r of a primitive integer polynomial, lc*r is
    // an integer. An open interval of scaled width <= 1 has at most one.
    auto bound = polynomial.back();
    if (bound.number_properties()->signbit) bound = take(negate(bound, context));
    const auto width = take(subtract(root.upper, root.lower, context));
    auto lower = root.lower;
    const bool reciprocal = take(numeric_compare(take(multiply(width, bound, context)),
                                                 arithmetic.one(), context)) > 0;
    if (reciprocal) {
        std::size_t first = 0;
        while (arithmetic.is_zero(polynomial[first])) { arithmetic.step(); ++first; }
        bound = polynomial[first];
        if (bound.number_properties()->signbit) bound = take(negate(bound, context));
        // The same grid for 1/r can be coarser. The inequality also
        // guarantees that the interval does not cross zero.
        if (take(numeric_compare(take(multiply(width, bound, context)),
                                 take(multiply(root.lower, root.upper, context)), context)) > 0) return false;
        lower = take(divide(arithmetic.one(), root.upper, context));
    }
    auto k = take(add(floor_rational(take(multiply(lower, bound, context)), context), arithmetic.one(), context));
    if (reciprocal && arithmetic.is_zero(k)) return true;
    auto candidate = reciprocal ? take(divide(bound, k, context)) : take(divide(k, bound, context));
    if (exact_root(root, candidate, arithmetic)) {
        root.lower = candidate;
        root.upper = std::move(candidate);
    }
    return true;
}

// The Sturm polynomial is primitive with positive leading coefficient. Its
// real ordinals select the minus and plus signs, even for roots of like sign.
struct QuadraticForm {
    Expression center, offset, denominator;
};

QuadraticForm quadratic_form(const Polynomial &p, Execution &execution) {
    auto &context = execution.context();
    auto center = take(negate(p[1], context));
    auto denominator = take(add(p[2], p[2], context));
    auto radicand = take(subtract(take(multiply(p[1], p[1], context)),
        take(multiply(denominator, take(add(p[0], p[0], context)), context)), context));
    auto factors = take(number(radicand)->square_factors(execution));
    auto scale = factors ? take(make_number(std::move((*factors)[0]), execution)) : take(integer(1, context));
    if (factors) {
        radicand = take(make_number(std::move((*factors)[1]), execution));
        if (number(radicand)->is_exact_one()) return {center, scale, denominator};
        const auto common = take(numbers::gcd(scale, take(numbers::gcd(center, denominator, context)), context));
        if (!number(common)->is_exact_one()) {
            center = take(divide(center, common, context));
            scale = take(divide(scale, common, context));
            denominator = take(divide(denominator, common, context));
        }
    }
    auto offset = take(apply(Function::Sqrt, std::move(radicand), context));
    if (!number(scale)->is_exact_one()) offset = take(multiply(std::move(scale), std::move(offset), context));
    return {std::move(center), std::move(offset), std::move(denominator)};
}

std::optional<Expression> simple_form(const RealRootInterval &root, Execution &execution,
                                      std::optional<QuadraticForm> &quadratic) {
    const auto &p = defining_polynomial(root);
    if (p.size() > 3) return std::nullopt;
    auto &context = execution.context();
    if (point(root, context)) return root.lower;
    if (!quadratic) quadratic = quadratic_form(p, execution);
    const auto &[center, offset, denominator] = *quadratic;
    auto value = center.number_properties()->zero ?
        (root.ordinal ? offset : take(negate(offset, context))) :
        (root.ordinal ? take(add(center, offset, context)) : take(subtract(center, offset, context)));
    if (!number(denominator)->is_exact_one()) value = take(divide(std::move(value), denominator, context));
    return value;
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

Outcome<std::size_t> root_index(const Children &arguments, Execution &execution) {
    const auto *value = number(arguments[0]);
    if (!value || !value->is_integer() || value->is_approximate() || value->is_negative())
        return Failure{ErrorCode::InvalidArgument, "root index must be an exact nonnegative integer"};
    auto index = value->to_u64(execution);
    if (!index) return index.error();
    if (index.value() >= arguments.size() - 1)
        return Failure{ErrorCode::InvalidArgument, "root index exceeds polynomial degree"};
    return static_cast<std::size_t>(index.value());
}

Outcome<std::optional<Expression>> specialize_root(const Children &arguments, Execution &execution) {
    return algebra::polynomial_detail::recognized<Expression>([&] {
        auto index = take(root_index(arguments, execution));
        if (arguments.size() == 2 && ExpressionAccess::get(arguments[1])->intrinsically_finite)
            return take(negate(arguments[1], execution.context()));
        for (std::size_t i = 1; i < arguments.size(); ++i) {
            take(execution.step());
            const auto *value = number(arguments[i]);
            if (!value) throw algebra::polynomial_detail::Unsupported{};
            if (!value->is_finite()) throw Failure{ErrorCode::Domain, "root coefficients must be finite"};
        }
        auto arithmetic = work(execution.context());
        auto coefficients = arithmetic.blank(arguments.size());
        for (std::size_t i = 1; i < arguments.size(); ++i)
            coefficients[i - 1] = exact_value(arguments[i], execution);
        coefficients.back() = arithmetic.one();
        for (auto &root : arithmetic.roots(std::move(coefficients), solve::RootDomain::Complex)) {
            if (index < root.multiplicity) return std::move(root.value);
            index -= root.multiplicity;
        }
        throw Failure{ErrorCode::InternalInvariant, "incomplete polynomial root decomposition"};
    });
}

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
            std::optional<Expression> form;
            if (index < real_root_count(coefficients, execution.context())) {
                auto roots = isolate_real_roots(coefficients, execution.context(), true);
                real = std::move(roots[index]);
                facts = detail::properties(*real, execution);
                std::optional<QuadraticForm> quadratic;
                form = simple_form(*real, execution, quadratic);
            }
            return AlgebraicRoot(std::make_shared<const AlgebraicRootData>(
                std::make_shared<const AlgebraicPolynomial>(std::move(coefficients)),
                index, hash, facts, std::move(real), std::nullopt, std::move(form)));
        } catch (const Failure &failure) { return failure; }
    });
}
Outcome<std::vector<Expression>> AlgebraicRoot::create_batch(std::vector<Expression> coefficients,
                                                             bool real_only, Execution &execution) {
    return guarded([&]() -> Outcome<std::vector<Expression>> {
        try {
            auto arithmetic = work(execution.context());
            arithmetic.storage(coefficients.size());
            auto real = isolate_real_roots(coefficients, execution.context(), true);
            const auto count = real_only ? real.size() : coefficients.size() - 1;
            arithmetic.storage(count);
            std::vector<Expression> result;
            result.reserve(count);
            auto polynomial = std::make_shared<const AlgebraicPolynomial>(std::move(coefficients));
            std::optional<QuadraticForm> quadratic;
            std::optional<bool> irrational;
            for (std::size_t index = 0; index < count; ++index) {
                arithmetic.step();
                AlgebraicProperties facts{false, false, 0};
                std::optional<RealRootInterval> interval;
                std::optional<Expression> form;
                if (index < real.size()) {
                    interval = std::move(real[index]);
                    facts = detail::properties(*interval, execution);
                    if (!irrational) irrational = !point(*interval, execution.context()) &&
                        excludes_rationals(*interval, arithmetic);
                    while (!*irrational && !resolve_rational(*interval, arithmetic)) {
                        arithmetic.step();
                        refine_real_root(*interval, execution.context());
                    }
                    if (point(*interval, execution.context())) {
                        result.push_back(interval->lower);
                        continue;
                    }
                    form = simple_form(*interval, execution, quadratic);
                }
                std::uint64_t hash = index;
                for (const auto &coefficient : polynomial->coefficients) {
                    arithmetic.step();
                    hash ^= structural_hash(coefficient) + UINT64_C(0x9e3779b97f4a7c15) + (hash << 6) + (hash >> 2);
                }
                auto root = AlgebraicRoot(std::make_shared<const AlgebraicRootData>(
                    polynomial, index, hash, facts, std::move(interval), false, std::move(form)));
                result.push_back(take(make_compound(
                    ExpressionKind::AlgebraicRoot, {}, 0, 0, 0, execution, std::move(root))));
            }
            return result;
        } catch (const Failure &failure) { return failure; }
    });
}
Expression AlgebraicRoot::real_value(RealRootInterval interval, Execution &execution,
                                     std::unique_ptr<const AlgebraicImage> image) {
    auto arithmetic = work(execution.context());
    const auto facts = detail::properties(interval, execution);
    while (!resolve_rational(interval, arithmetic)) {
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
    std::optional<QuadraticForm> quadratic;
    auto form = simple_form(interval, execution, quadratic);
    auto root = AlgebraicRoot(std::make_shared<const AlgebraicRootData>(
        std::make_shared<const AlgebraicPolynomial>(std::move(coefficients)),
        interval.ordinal, hash, facts, std::move(interval), false, std::move(form), std::move(image)));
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
const RealRootInterval &AlgebraicRoot::real_interval() const noexcept { return *data_->real; }
const AlgebraicImage *AlgebraicRoot::image() const noexcept { return data_->image.get(); }
const std::optional<Expression> &AlgebraicRoot::presentation() const noexcept { return data_->presentation; }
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
            while (!resolve_rational(root, arithmetic)) {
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
namespace {
using polynomial_detail::PolynomialWork;
using polynomial_detail::Unsupported;
using polynomial_detail::take;

Expression closed_real(const Expression &value, lmcas::detail::Execution &execution) {
    take(lmcas::detail::measure(value, execution));
    const auto &node = *lmcas::detail::ExpressionAccess::get(value);
    if (node.has_symbol || node.has_approximation || node.has_quantity || !(node.shape == Shape{}))
        throw Unsupported{};
    auto reduced = take(lmcas::detail::reduce_algebraic(value, execution));
    if (!reduced || !reduced->conditions.empty()) throw Unsupported{};
    const auto *root = lmcas::detail::algebraic(reduced->expression);
    if (root && !root->properties().real)
        throw Failure{ErrorCode::Domain, "algebraic value must be real"};
    if (!root && !lmcas::detail::number(reduced->expression)) throw Unsupported{};
    return std::move(reduced->expression);
}
} // namespace

Outcome<std::optional<OrderedRealRoots>> ordered_real_roots(
    Expression equation, Expression variable, std::vector<semantics::Condition> inherited, Context &context) {
    return polynomial_detail::recognized<OrderedRealRoots>([&] {
        lmcas::detail::Execution execution(context);
        take(lmcas::detail::measure(equation, execution));
        if (lmcas::detail::ExpressionAccess::get(equation)->has_approximation) throw Unsupported{};
        auto solved = take(solve::equation(std::move(equation), variable, solve::RootDomain::Real,
            std::move(inherited), context));
        PolynomialWork work(variable, CoefficientDomain::Rational, context);
        OrderedRealRoots result{{}, std::move(solved.conditions)};
        auto &values = result.values;
        if (const auto *points = std::get_if<std::vector<solve::SolutionPoint>>(&solved.solutions)) {
            work.storage(points->size());
            values.reserve(points->size());
            for (const auto &point : *points) {
                if (!point.conditions.empty()) throw Unsupported{};
                values.push_back(closed_real(point.value, execution));
            }
        } else {
            const auto &answer = std::get<solve::EquationRegion>(solved.solutions);
            const auto &region = answer.region;
            if (region.predicate || !region.restrictions.empty() || !region.branches.empty() ||
                !answer.families.empty() || region.domain.kind() != ExpressionKind::IntervalUnion)
                throw Unsupported{};
            work.storage(region.domain.child_count());
            values.reserve(region.domain.child_count());
            for (std::size_t i = 0; i < region.domain.child_count(); ++i) {
                const auto interval = take(region.domain.child(i));
                const auto closure = interval.interval_closure();
                if (!closure || !closure->lower_closed || !closure->upper_closed) throw Unsupported{};
                const auto lower = take(interval.child(0)), upper = take(interval.child(1));
                auto point = closed_real(lower, execution);
                if (!take(lmcas::detail::structural_equal(lower, upper, execution)) &&
                    take(numeric_compare(point, closed_real(upper, execution), context)) != 0) throw Unsupported{};
                values.push_back(std::move(point));
            }
        }
        std::sort(values.begin(), values.end(), [&](const Expression &a, const Expression &b) {
            return take(numeric_compare(a, b, context)) < 0;
        });
        values.erase(std::unique(values.begin(), values.end(), [&](const Expression &a, const Expression &b) {
            return take(numeric_compare(a, b, context)) == 0;
        }), values.end());
        for (const auto &value : values) work.measure_output(value);
        for (const auto &condition : result.conditions) work.measure_output(condition);
        return result;
    });
}

Outcome<std::optional<RealAlgebraicIsolation>> isolate_algebraic(
    Expression value, Expression variable, Context &context) {
    return polynomial_detail::recognized<RealAlgebraicIsolation>([&] {
        lmcas::detail::Execution execution(context);
        PolynomialWork work(variable, CoefficientDomain::Rational, context);
        const auto selected = closed_real(value, execution);
        lmcas::detail::AssumptionScope scope(context, variable, BindingDomain::Real);
        const auto output = [&](Expression polynomial, Expression lower, Expression upper) {
            auto interval = take(sets::interval(std::move(lower), std::move(upper), false, false, context));
            work.measure_output(polynomial);
            work.measure_output(interval);
            return RealAlgebraicIsolation{std::move(polynomial), std::move(interval)};
        };
        const auto *root = lmcas::detail::algebraic(selected);
        if (!root) {
            return output(take(subtract(variable, selected, context)),
                take(subtract(selected, work.one(), context)), take(add(selected, work.one(), context)));
        }
        // The stored isolating interval selects one factor of a reducible defining polynomial.
        const auto &coefficients = root->coefficients();
        const auto &interval = root->real_interval();
        auto polynomial = work.output(coefficients);
        if (coefficients.size() > 3) {
            auto factors = take(factor_polynomial(polynomial, variable, context));
            if (!factors || factors->completeness != FactorizationCompleteness::Complete)
                throw Unsupported{};
            for (auto &factor : factors->factorization.factors) {
                work.step();
                if (root_detail::real_root_count(work.input(factor.expression),
                        interval.lower, interval.upper, context) == 1)
                    return output(std::move(factor.expression), interval.lower, interval.upper);
            }
            throw Failure{ErrorCode::InternalInvariant, "no factor contains selected algebraic root"};
        }
        return output(std::move(polynomial), interval.lower, interval.upper);
    });
}

Outcome<std::optional<Expression>> algebraic_root(Expression polynomial, Expression variable,
                                                  std::size_t index, Context &context) {
    return lmcas::detail::guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            polynomial_detail::PolynomialWork work(variable, CoefficientDomain::Rational, context);
            lmcas::detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
            auto coefficients = work.input(polynomial);
            lmcas::detail::Execution execution(context);
            auto root = polynomial_detail::take(lmcas::detail::AlgebraicRoot::create(std::move(coefficients), index, execution));
            return std::optional<Expression>{polynomial_detail::take(lmcas::detail::make_compound(
                ExpressionKind::AlgebraicRoot, {}, 0, 0, 0, execution, std::move(root)))};
        } catch (const polynomial_detail::Unsupported &) { return std::optional<Expression>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::algebra
