#include "algebraic_internal.hpp"
#include <lmcas/functions.hpp>
#include "polynomial_internal.hpp"
#include <unordered_map>

namespace lmcas::detail {
namespace {
using namespace algebra::polynomial_detail;
using Domain = algebra::CoefficientDomain;

struct Fraction {
    Coefficients numerator;
    std::optional<Coefficients> denominator;
};
class Reduction {
public:
    explicit Reduction(Execution &execution)
        : execution_(execution), work_(take(symbol("_root", execution.context())), Domain::Rational, execution.context()) {}

    void inspect(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (value.precision()) throw Unsupported{};
        if (const auto *root = algebraic(value)) {
            if (root_ && !take(root_->same(*root, execution_))) throw Unsupported{};
            if (!root_) { root_ = root; variable_ = value; }
            return;
        }
        if (const auto *number = detail::number(value)) {
            if (!number->is_finite()) throw Unsupported{};
            return;
        }
        switch (value.kind()) {
        case Kind::Add: case Kind::Subtract: case Kind::Multiply:
        case Kind::Divide: case Kind::Power: case Kind::Negate: break;
        default: throw Unsupported{};
        }
        for (std::size_t i = 0; i < value.child_count(); ++i) inspect(take(value.child(i)));
    }
    Coefficients remainder(Coefficients value) {
        return work_.division(std::move(value), root_->coefficients(), false, Domain::Rational).remainder;
    }
    std::optional<Coefficients> denominator_product(
        std::optional<Coefficients> left, std::optional<Coefficients> right) {
        if (!left) return right;
        if (!right) return left;
        return remainder(work_.convolution(*left, *right));
    }
    Coefficients numerator_product(Coefficients value, const std::optional<Coefficients> &factor) {
        return factor ? remainder(work_.convolution(value, *factor)) : std::move(value);
    }
    void exclude(const Coefficients &value) {
        if (value.empty()) throw Failure{ErrorCode::Domain, "zero algebraic divisor"};
        if (value.size() == 1) return;
        work_.storage(work_.sum(holes_.size(), 1));
        holes_.push_back(work_.copy(value));
    }
    Fraction fraction(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (algebraic(value)) return {remainder({work_.zero(), work_.one()}), std::nullopt};
        if (value.number_properties())
            return {value.number_properties()->zero ? Coefficients{} : Coefficients{value}, std::nullopt};
        auto a = fraction(take(value.child(0)));
        if (value.kind() == Kind::Negate) {
            for (auto &coefficient : a.numerator) {
                work_.step();
                coefficient = take(negate(coefficient, execution_.context()));
            }
            return a;
        }
        const auto right = take(value.child(1));
        if (value.kind() == Kind::Power) {
            const auto properties = right.number_properties();
            if (!properties || !properties->integer) throw Unsupported{};
            if (properties->zero) {
                exclude(a.numerator);
                return {{work_.one()}, std::nullopt};
            }
            auto exponent = right;
            if (properties->signbit) {
                exclude(a.numerator);
                auto numerator = a.denominator ? std::move(*a.denominator) : Coefficients{work_.one()};
                a.denominator = std::move(a.numerator);
                a.numerator = std::move(numerator);
                exponent = take(negate(exponent, execution_.context()));
            }
            Fraction result{{work_.one()}, std::nullopt};
            const auto two = take(integer(2, execution_.context()));
            while (!work_.is_zero(exponent)) {
                work_.step();
                auto divided = take(numbers::divmod(exponent, two, execution_.context()));
                if (!work_.is_zero(divided.remainder)) {
                    result.numerator = remainder(work_.convolution(result.numerator, a.numerator));
                    if (a.denominator)
                        result.denominator = result.denominator ?
                            remainder(work_.convolution(*result.denominator, *a.denominator)) : work_.copy(*a.denominator);
                }
                exponent = std::move(divided.quotient);
                if (!work_.is_zero(exponent)) {
                    a.numerator = remainder(work_.convolution(a.numerator, a.numerator));
                    if (a.denominator) a.denominator = remainder(work_.convolution(*a.denominator, *a.denominator));
                }
            }
            return result;
        }
        auto b = fraction(right);
        switch (value.kind()) {
        case Kind::Add: case Kind::Subtract: {
            auto numerator = remainder(work_.combined(
                numerator_product(std::move(a.numerator), b.denominator),
                numerator_product(std::move(b.numerator), a.denominator), value.kind() == Kind::Subtract));
            return {std::move(numerator), denominator_product(std::move(a.denominator), std::move(b.denominator))};
        }
        case Kind::Multiply:
            return {remainder(work_.convolution(a.numerator, b.numerator)),
                    denominator_product(std::move(a.denominator), std::move(b.denominator))};
        case Kind::Divide: {
            exclude(b.numerator);
            auto numerator = numerator_product(std::move(a.numerator), b.denominator);
            return {std::move(numerator), denominator_product(std::move(a.denominator), std::move(b.numerator))};
        }
        default: throw Unsupported{};
        }
    }
    Expression run(const Expression &value) {
        auto result = fraction(value);
        for (const auto &hole : holes_) {
            work_.step();
            if (take(root_->polynomial_zero(hole, execution_)))
                throw Failure{ErrorCode::Domain, "zero algebraic divisor"};
        }
        if (!result.denominator) {
            if (result.numerator.empty()) return work_.zero();
            if (result.numerator.size() == 1) return result.numerator[0];
            if (result.numerator.size() == 2 && work_.is_zero(result.numerator[0]) &&
                take(numeric_equal(result.numerator[1], work_.one(), execution_.context()))) return *variable_;
        }
        return take(root_->rational_function(std::move(result.numerator),
            result.denominator ? std::move(*result.denominator) : Coefficients{work_.one()}, execution_));
    }
    bool has_root() const noexcept { return root_ != nullptr; }

private:
    Execution &execution_;
    PolynomialWork work_;
    const AlgebraicRoot *root_ = nullptr;
    std::optional<Expression> variable_;
    std::vector<Coefficients> holes_;
};

class ClosedField {
public:
    explicit ClosedField(Execution &execution)
        : execution_(execution), zero_(take(integer(0, execution.context()))),
          one_(take(integer(1, execution.context()))) {}

    Expression normal(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.precision()) throw Unsupported{};
        if (const auto *number = detail::number(value)) {
            if (!number->is_finite()) throw Unsupported{};
            return value;
        }
        if (const auto *root = algebraic(value)) {
            if (root->properties().integer) return take(root->cartesian(execution_))[0];
            return value;
        }
        const auto *key = ExpressionAccess::get(value);
        const auto cached = cache_.find(key);
        if (cached != cache_.end()) return cached->second;
        auto result = compound(value);
        cache_.emplace(key, result);
        return result;
    }

private:
    Context &context() { return execution_.context(); }
    Expression imaginary_unit() {
        if (!imaginary_unit_) {
            auto root = take(AlgebraicRoot::create({one_, zero_, one_}, 1, execution_));
            imaginary_unit_ = take(make_compound(Kind::AlgebraicRoot, {}, 0, 0, 0, execution_, std::move(root)));
        }
        return *imaginary_unit_;
    }
    Expression compound(const Expression &value) {
        const auto kind = value.kind();
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply && kind != Kind::Divide &&
            kind != Kind::Power && kind != Kind::Negate && kind != Kind::Complex && kind != Kind::Call)
            throw Unsupported{};
        auto a = normal(take(value.child(0)));
        if (kind == Kind::Negate)
            return take(AlgebraicRoot::binary(Kind::Multiply, take(integer(-1, context())), a, execution_));
        if (kind == Kind::Call) {
            if (value.function() != Function::Sqrt || !detail::number(a)) throw Unsupported{};
            if (a.number_properties()->zero) return zero_;
            auto roots = take(AlgebraicRoot::create_batch(
                {take(negate(a, context())), zero_, one_}, !a.number_properties()->signbit, execution_));
            if (roots.empty()) throw Failure{ErrorCode::InternalInvariant, "quadratic radical has no roots"};
            return std::move(roots.back());
        }
        auto b = normal(take(value.child(1)));
        if (kind == Kind::Complex) {
            if ((algebraic(a) && !algebraic(a)->properties().real) ||
                (algebraic(b) && !algebraic(b)->properties().real))
                throw Failure{ErrorCode::Domain, "complex coordinates must be real"};
            if (detail::number(b) && b.number_properties()->zero) return a;
            auto imaginary = take(AlgebraicRoot::binary(Kind::Multiply, b, imaginary_unit(), execution_));
            if (detail::number(a) && a.number_properties()->zero) return imaginary;
            return take(AlgebraicRoot::binary(Kind::Add, a, imaginary, execution_));
        }
        if (kind == Kind::Power) {
            if (!b.number_properties() || !b.number_properties()->integer) throw Unsupported{};
            auto powered = take(power(std::move(a), std::move(b), context()));
            if (detail::number(powered)) return powered;
            Reduction reduction(execution_);
            reduction.inspect(powered);
            if (!reduction.has_root()) throw Unsupported{};
            return reduction.run(powered);
        }
        return take(AlgebraicRoot::binary(kind, a, b, execution_));
    }

    Execution &execution_;
    Expression zero_, one_;
    std::optional<Expression> imaginary_unit_;
    std::unordered_map<const Node *, Expression> cache_;
};
} // namespace

Outcome<std::optional<Expression>> reduce_algebraic(const Expression &value, Execution &execution) {
    return guarded([&]() -> Outcome<std::optional<Expression>> {
        try {
            try {
                Reduction reduction(execution);
                reduction.inspect(value);
                if (!reduction.has_root()) return std::optional<Expression>{};
                return std::optional<Expression>{reduction.run(value)};
            } catch (const Unsupported &) {
                return std::optional<Expression>{ClosedField(execution).normal(value)};
            }
        } catch (const Unsupported &) { return std::optional<Expression>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::detail
