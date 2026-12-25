#include "algebraic_data.hpp"
#include "algebraic_internal.hpp"
#include "core/expression_internal.hpp"
#include "polynomial_resultant.hpp"

#include <algorithm>
#include <numeric>

namespace lmcas::detail {
namespace {
using namespace algebra::root_detail;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::RingPolynomial;
using algebra::polynomial_detail::take;
using Domain = algebra::CoefficientDomain;

struct Bounds { Expression lower, upper; };
struct Box { Bounds real, imaginary; };

bool point(const Bounds &value) { return same_structure(value.lower, value.upper); }
bool nonnegative(const Expression &value) {
    const auto properties = value.number_properties();
    return !properties->signbit || properties->zero;
}
bool nonpositive(const Expression &value) {
    const auto properties = value.number_properties();
    return properties->signbit || properties->zero;
}
Bounds scalar(const Expression &value) { return {value, value}; }
Bounds sum(const Bounds &a, const Bounds &b, bool subtracting, PolynomialWork &work) {
    const auto lower = subtracting ? take(subtract(a.lower, b.upper, work.context())) :
        take(add(a.lower, b.lower, work.context()));
    if (point(a) && point(b)) return scalar(lower);
    return {lower, subtracting ? take(subtract(a.upper, b.lower, work.context())) :
                                take(add(a.upper, b.upper, work.context()))};
}
Bounds product(const Bounds &a, const Bounds &b, PolynomialWork &work) {
    const auto mul = [&](const Expression &x, const Expression &y) { return take(multiply(x, y, work.context())); };
    if (point(a) && point(b)) return scalar(mul(a.lower, b.lower));
    if (nonnegative(a.lower)) {
        if (nonnegative(b.lower)) return {mul(a.lower, b.lower), mul(a.upper, b.upper)};
        if (nonpositive(b.upper)) return {mul(a.upper, b.lower), mul(a.lower, b.upper)};
        return {mul(a.upper, b.lower), mul(a.upper, b.upper)};
    }
    if (nonpositive(a.upper)) {
        if (nonnegative(b.lower)) return {mul(a.lower, b.upper), mul(a.upper, b.lower)};
        if (nonpositive(b.upper)) return {mul(a.upper, b.upper), mul(a.lower, b.lower)};
        return {mul(a.lower, b.upper), mul(a.lower, b.lower)};
    }
    if (nonnegative(b.lower)) return {mul(a.lower, b.upper), mul(a.upper, b.upper)};
    if (nonpositive(b.upper)) return {mul(a.upper, b.lower), mul(a.lower, b.lower)};
    auto lower = mul(a.lower, b.upper), other_lower = mul(a.upper, b.lower);
    auto upper = mul(a.lower, b.lower), other_upper = mul(a.upper, b.upper);
    if (take(numeric_compare(other_lower, lower, work.context())) < 0) lower = std::move(other_lower);
    if (take(numeric_compare(other_upper, upper, work.context())) > 0) upper = std::move(other_upper);
    return {std::move(lower), std::move(upper)};
}
bool zero(const Bounds &value) {
    return value.lower.number_properties()->zero && value.upper.number_properties()->zero;
}
Bounds square(const Bounds &value, PolynomialWork &work) {
    if (nonnegative(value.lower) || nonpositive(value.upper)) return product(value, value, work);
    auto left = take(multiply(value.lower, value.lower, work.context()));
    auto right = take(multiply(value.upper, value.upper, work.context()));
    return {work.zero(), take(numeric_compare(left, right, work.context())) > 0 ? std::move(left) : std::move(right)};
}
Box product(const Box &a, const Box &b, PolynomialWork &work) {
    if (zero(a.imaginary) && zero(b.imaginary))
        return {product(a.real, b.real, work), scalar(work.zero())};
    return {sum(product(a.real, b.real, work), product(a.imaginary, b.imaginary, work), true, work),
            sum(product(a.real, b.imaginary, work), product(a.imaginary, b.real, work), false, work)};
}
Box polynomial_box(const Polynomial &polynomial, const Box &argument, PolynomialWork &work) {
    if (polynomial.empty()) return {scalar(work.zero()), scalar(work.zero())};
    Box result{scalar(polynomial.back()), scalar(work.zero())};
    for (std::size_t i = polynomial.size() - 1; i; --i) {
        work.step();
        result = product(result, argument, work);
        if (!work.is_zero(polynomial[i - 1])) result.real = sum(result.real, scalar(polynomial[i - 1]), false, work);
    }
    return result;
}
std::optional<Box> quotient(const Box &a, const Box &b, PolynomialWork &work) {
    if (zero(b.imaginary) && point(b.real)) {
        if (work.is_zero(b.real.lower)) return std::nullopt;
        const auto inverse = scalar(take(divide(work.one(), b.real.lower, work.context())));
        return Box{product(a.real, inverse, work), product(a.imaginary, inverse, work)};
    }
    const auto denominator = sum(square(b.real, work), square(b.imaginary, work), false, work);
    if (nonpositive(denominator.lower)) return std::nullopt;
    const Bounds inverse{take(divide(work.one(), denominator.upper, work.context())),
                         take(divide(work.one(), denominator.lower, work.context()))};
    return Box{product(sum(product(a.real, b.real, work), product(a.imaginary, b.imaginary, work), false, work), inverse, work),
               product(sum(product(a.imaginary, b.real, work), product(a.real, b.imaginary, work), true, work), inverse, work)};
}
Box box(const RealRootInterval &root, PolynomialWork &work) {
    return {{root.lower, root.upper}, scalar(work.zero())};
}
Box box(const RootInterval &root, PolynomialWork &work) {
    if (const auto *real = std::get_if<RealRootInterval>(&root)) return box(*real, work);
    const auto &complex = std::get<ComplexRootInterval>(root);
    return {{complex.real.lower, complex.real.upper}, {complex.imaginary.lower, complex.imaginary.upper}};
}
void refine(RealRootInterval &root, PolynomialWork &work) {
    if (!same_structure(root.lower, root.upper)) refine_real_root(root, work.context());
}
void refine(RootInterval &root, PolynomialWork &work) {
    if (auto *real = std::get_if<RealRootInterval>(&root)) refine(*real, work);
    else {
        auto &complex = std::get<ComplexRootInterval>(root);
        refine(complex.real, work);
        refine(complex.imaginary, work);
    }
}
bool overlaps(const Bounds &a, const Bounds &b, PolynomialWork &work) {
    return take(numeric_compare(a.lower, b.upper, work.context())) <= 0 &&
           take(numeric_compare(b.lower, a.upper, work.context())) <= 0;
}
template<class Root, class Image, class Refine>
std::size_t select_root(std::vector<Root> &roots, Image &&image, Refine &&refine_input, PolynomialWork &work) {
    work.storage(roots.size());
    std::vector<std::size_t> candidates(roots.size());
    std::iota(candidates.begin(), candidates.end(), std::size_t{0});
    for (;;) {
        work.step();
        const auto bounds = image();
        if (bounds) {
            std::size_t count = 0;
            for (const auto index : candidates) {
                work.step();
                const auto candidate = box(roots[index], work);
                if (overlaps(bounds->real, candidate.real, work) && overlaps(bounds->imaginary, candidate.imaginary, work))
                    candidates[count++] = index;
            }
            candidates.resize(count);
            if (count == 1) return candidates[0];
            if (!count) throw Failure{ErrorCode::InternalInvariant, "algebraic image has no certified root"};
            for (const auto index : candidates) refine(roots[index], work);
        }
        refine_input();
    }
}
RootInterval interval(const AlgebraicRootData &root, Context &context) {
    if (root.real) return *root.real;
    return root.complex_interval(context);
}
RingPolynomial constants(const Polynomial &polynomial, PolynomialWork &work) {
    work.storage(polynomial.size());
    RingPolynomial result(polynomial.size());
    for (std::size_t i = 0; i < polynomial.size(); ++i) {
        work.step();
        if (!work.is_zero(polynomial[i])) result[i] = {polynomial[i]};
    }
    return result;
}
void trim(RingPolynomial &polynomial, PolynomialWork &work) {
    while (!polynomial.empty() && polynomial.back().empty()) { work.step(); polynomial.pop_back(); }
}
Polynomial image_polynomial(const Polynomial &defining, const Polynomial &numerator,
                            const Polynomial &denominator, PolynomialWork &work) {
    if (denominator.size() == 1 && numerator.size() == 2) {
        const auto offset = take(divide(numerator[0], denominator[0], work.context()));
        const auto scale = take(divide(numerator[1], denominator[0], work.context()));
        const Polynomial linear{take(negate(offset, work.context())), work.one()};
        Polynomial result{defining.back()};
        auto factor = work.one();
        for (std::size_t i = defining.size() - 1; i; --i) {
            work.step();
            result = work.convolution(result, linear);
            factor = take(multiply(factor, scale, work.context()));
            result[0] = take(add(result[0], take(multiply(defining[i - 1], factor, work.context())), work.context()));
        }
        return work.square_free(std::move(result));
    }
    const auto size = std::max(numerator.size(), denominator.size());
    work.storage(size);
    RingPolynomial relation(size);
    for (std::size_t i = 0; i < size; ++i) {
        work.step();
        const auto a = i < numerator.size() ? numerator[i] : work.zero();
        const auto b = i < denominator.size() ? denominator[i] : work.zero();
        if (!work.is_zero(b)) relation[i] = {take(negate(a, work.context())), b};
        else if (!work.is_zero(a)) relation[i] = {take(negate(a, work.context()))};
    }
    trim(relation, work);
    return work.square_free(algebra::polynomial_detail::ring_resultant(constants(defining, work), relation, work));
}
Polynomial binary_polynomial(Kind operation, const Polynomial &left, const Polynomial &right, PolynomialWork &work) {
    const auto degree = right.size() - 1;
    work.storage(right.size());
    RingPolynomial relation(right.size());
    if (operation == Kind::Multiply) {
        for (std::size_t i = 0; i <= degree; ++i) {
            work.step();
            if (work.is_zero(right[i])) continue;
            auto &coefficient = relation[degree - i];
            coefficient = work.blank(work.sum(i, 1));
            coefficient[i] = right[i];
        }
    } else {
        for (std::size_t i = 0; i <= degree; ++i) {
            work.step();
            if (work.is_zero(right[i])) continue;
            auto binomial = work.one();
            for (std::size_t j = 0; j <= i; ++j) {
                work.step();
                auto &coefficient = relation[j];
                if (coefficient.size() <= i - j) {
                    const auto size = work.sum(i - j, 1);
                    work.storage(size);
                    coefficient.resize(size, work.zero());
                }
                auto value = take(multiply(right[i], binomial, work.context()));
                if (((operation == Kind::Subtract ? i : 0) + j) & 1U) value = take(negate(value, work.context()));
                coefficient[i - j] = std::move(value);
                if (j < i) binomial = take(divide(take(multiply(binomial,
                    take(numbers::from_unsigned(i - j, work.context())), work.context())),
                    take(numbers::from_unsigned(j + 1, work.context())), work.context()));
            }
        }
    }
    trim(relation, work);
    return work.square_free(algebra::polynomial_detail::ring_resultant(constants(left, work), relation, work));
}
} // namespace

Expression AlgebraicRoot::isolated_value(std::shared_ptr<const AlgebraicPolynomial> polynomial,
                                         std::size_t index, Execution &execution,
                                         std::unique_ptr<const AlgebraicImage> image) {
    if (const auto *real = std::get_if<RealRootInterval>(&(*polynomial->roots)[index]))
        return real_value(*real, execution, std::move(image));
    std::uint64_t hash = index;
    for (const auto &coefficient : polynomial->coefficients) {
        take(execution.step());
        hash ^= structural_hash(coefficient) + UINT64_C(0x9e3779b97f4a7c15) + (hash << 6) + (hash >> 2);
    }
    auto root = AlgebraicRoot(std::make_shared<const AlgebraicRootData>(std::move(polynomial), index, hash,
        AlgebraicProperties{false, false, 0}, std::nullopt, false, std::nullopt, std::move(image)));
    return take(make_compound(Kind::AlgebraicRoot, {}, 0, 0, 0, execution, std::move(root)));
}

Outcome<Expression> AlgebraicRoot::conjugate(Execution &execution) const {
    return guarded([&]() -> Outcome<Expression> {
        try {
            const auto &real = data_->complex_interval(execution.context()).real;
            const auto &roots = *data_->polynomial->roots;
            // Conjugation reverses the block with this exact real coordinate.
            const auto in_block = [&](std::size_t i) {
                take(execution.step());
                const auto *other = std::get_if<ComplexRootInterval>(&roots[i]);
                return other && compare_real_roots(real, other->real, execution.context()) == 0;
            };
            auto first = index(), last = index();
            while (first && in_block(first - 1)) --first;
            while (last + 1 < roots.size() && in_block(last + 1)) ++last;
            return isolated_value(data_->polynomial, first + (last - index()), execution);
        } catch (const Failure &failure) { return failure; }
    });
}

bool AlgebraicRoot::vanishes(const std::vector<Expression> &polynomial, Execution &execution) const {
    if (polynomial.empty()) return true;
    if (polynomial.size() == 1) return polynomial.front().number_properties()->zero;
    PolynomialWork work(take(symbol("_root_operation", execution.context())), Domain::Rational, execution.context());
    auto common = work.gcd(work.copy(polynomial), work.copy(coefficients()), Domain::Rational);
    if (common.size() < 2) return false;
    const auto roots = take(create_batch(std::move(common), properties().real, execution));
    for (const auto &root : roots) {
        work.step();
        const auto same = take(equal(root, execution));
        if (!same) throw Failure{ErrorCode::InternalInvariant, "algebraic root equality is undecided"};
        if (*same) return true;
    }
    return false;
}

Outcome<bool> AlgebraicRoot::polynomial_zero(const std::vector<Expression> &polynomial, Execution &execution) const {
    return guarded([&]() -> Outcome<bool> {
        try { return vanishes(polynomial, execution); }
        catch (const Failure &failure) { return failure; }
    });
}

Outcome<Expression> AlgebraicRoot::rational_function(std::vector<Expression> numerator,
    std::vector<Expression> denominator, Execution &execution) const {
    return guarded([&]() -> Outcome<Expression> {
        try {
            PolynomialWork work(take(symbol("_root_operation", execution.context())), Domain::Rational, execution.context());
            numerator = work.explicit_coefficients(std::move(numerator));
            denominator = work.explicit_coefficients(std::move(denominator));
            if (vanishes(denominator, execution)) return Failure{ErrorCode::Domain, "zero algebraic denominator"};
            numerator = work.division(std::move(numerator), coefficients(), false, Domain::Rational).remainder;
            denominator = work.division(std::move(denominator), coefficients(), false, Domain::Rational).remainder;
            if (vanishes(numerator, execution)) return work.zero();
            if (denominator.size() > 1) {
                const auto common = work.gcd(work.copy(numerator), work.copy(denominator), Domain::Rational);
                if (common.size() > 1) {
                    numerator = work.division(std::move(numerator), common, false, Domain::Rational).quotient;
                    denominator = work.division(std::move(denominator), common, false, Domain::Rational).quotient;
                }
            }
            if (numerator.size() == 1 && denominator.size() == 1)
                return take(divide(numerator[0], denominator[0], execution.context()));
            auto defining = image_polynomial(coefficients(), numerator, denominator, work);
            auto input = interval(*data_, execution.context());
            const auto image = [&] {
                const auto argument = box(input, work);
                return quotient(polynomial_box(numerator, argument, work), polynomial_box(denominator, argument, work), work);
            };
            const auto refine_input = [&] { refine(input, work); };
            const auto witness = [&] {
                auto source = take(make_compound(Kind::AlgebraicRoot, {}, 0, 0, 0, execution, *this));
                return std::make_unique<AlgebraicImage>(AlgebraicImage{
                    std::move(source), std::move(numerator), std::move(denominator)});
            };
            if (properties().real) {
                auto roots = isolate_real_roots(defining, execution.context());
                const auto index = select_root(roots, image, refine_input, work);
                return real_value(std::move(roots[index]), execution, witness());
            }
            auto roots = isolate_roots(defining, execution.context());
            const auto index = select_root(roots, image, refine_input, work);
            auto polynomial = std::make_shared<AlgebraicPolynomial>(std::move(defining));
            polynomial->roots = std::move(roots);
            return isolated_value(std::move(polynomial), index, execution, witness());
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<Expression> AlgebraicRoot::binary(Kind operation, const Expression &left,
    const Expression &right, Execution &execution) {
    return guarded([&]() -> Outcome<Expression> {
        try {
            take(execution.step());
            if (operation != Kind::Add && operation != Kind::Subtract && operation != Kind::Multiply && operation != Kind::Divide)
                return Failure{ErrorCode::InvalidArgument, "unsupported algebraic field operation"};
            const auto *a = algebraic(left), *b = algebraic(right);
            const auto *an = number(left), *bn = number(right);
            if ((!a && (!an || !an->is_finite() || an->is_approximate())) ||
                (!b && (!bn || !bn->is_finite() || bn->is_approximate())))
                return Failure{ErrorCode::InvalidArgument, "algebraic arithmetic requires exact closed operands"};
            if (a && a->data_->real && same_structure(a->data_->real->lower, a->data_->real->upper))
                return binary(operation, a->data_->real->lower, right, execution);
            if (b && b->data_->real && same_structure(b->data_->real->lower, b->data_->real->upper))
                return binary(operation, left, b->data_->real->lower, execution);
            if (!a && !b) return detail::binary(operation, left, right, execution);
            if ((a && a->image()) || (b && b->image())) {
                auto input = take(detail::binary(operation, left, right, execution));
                if (auto value = take(selected_root_image(input, execution))) return *value;
            }
            const auto zero = take(integer(0, execution.context())), one = take(integer(1, execution.context()));
            if (!a) {
                if (operation == Kind::Add) return b->rational_function({left, one}, {one}, execution);
                if (operation == Kind::Subtract) return b->rational_function({left, take(negate(one, execution.context()))}, {one}, execution);
                if (operation == Kind::Multiply) return b->rational_function({zero, left}, {one}, execution);
                return b->rational_function({left}, {zero, one}, execution);
            }
            if (!b) {
                if (operation == Kind::Add) return a->rational_function({right, one}, {one}, execution);
                if (operation == Kind::Subtract) return a->rational_function({take(negate(right, execution.context())), one}, {one}, execution);
                if (operation == Kind::Multiply) return a->rational_function({zero, right}, {one}, execution);
                return a->rational_function({zero, one}, {right}, execution);
            }
            const auto same = take(a->equal(right, execution));
            if (!same) return Failure{ErrorCode::InternalInvariant, "algebraic root equality is undecided"};
            if (*same) {
                if (operation == Kind::Subtract) return zero;
                if (operation == Kind::Add) return a->rational_function({zero, take(integer(2, execution.context()))}, {one}, execution);
                if (operation == Kind::Multiply) return a->rational_function({zero, zero, one}, {one}, execution);
                if (a->properties().real && a->properties().sign == 0)
                    return Failure{ErrorCode::Domain, "zero algebraic denominator"};
                return one;
            }
            if (operation == Kind::Divide) {
                const auto inverse = take(b->rational_function({one}, {zero, one}, execution));
                return binary(Kind::Multiply, left, inverse, execution);
            }
            PolynomialWork work(take(symbol("_root_operation", execution.context())), Domain::Rational, execution.context());
            auto defining = binary_polynomial(operation, a->coefficients(), b->coefficients(), work);
            auto ai = interval(*a->data_, execution.context()), bi = interval(*b->data_, execution.context());
            const auto image = [&]() -> std::optional<Box> {
                const auto av = box(ai, work), bv = box(bi, work);
                if (operation == Kind::Multiply) return product(av, bv, work);
                return Box{sum(av.real, bv.real, operation == Kind::Subtract, work),
                           sum(av.imaginary, bv.imaginary, operation == Kind::Subtract, work)};
            };
            const auto refine_input = [&] { refine(ai, work); refine(bi, work); };
            if (a->properties().real && b->properties().real) {
                auto roots = isolate_real_roots(defining, execution.context());
                const auto index = select_root(roots, image, refine_input, work);
                return real_value(std::move(roots[index]), execution);
            }
            auto roots = isolate_roots(defining, execution.context());
            const auto index = select_root(roots, image, refine_input, work);
            auto polynomial = std::make_shared<AlgebraicPolynomial>(std::move(defining));
            polynomial->roots = std::move(roots);
            return isolated_value(std::move(polynomial), index, execution);
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::detail
