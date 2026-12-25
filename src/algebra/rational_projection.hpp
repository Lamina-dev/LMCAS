#pragma once

#include "polynomial_internal.hpp"

namespace lmcas::algebra::polynomial_detail {
struct Fraction {
    Coefficients numerator;
    Coefficients denominator;
};

inline bool changes_sign_at(const solve::PolynomialRoot &root) {
    return (root.multiplicity & 1U) != 0;
}

/* Projection retains every original divisor, including cancelled poles and
 * zero-power holes. A nonzero polynomial has only finitely many real zeros. */
class RationalProjection {
public:
    RationalProjection(Expression variable, Context &context, CoefficientDomain domain = CoefficientDomain::Rational)
        : work_(variable, domain, context),
          execution_(context), variable_(std::move(variable)) {}

    Fraction input(const Expression &value) {
        take(detail::measure(value, execution_));
        work_.exact_tree(value, true);
        return recognize(value);
    }

    PolynomialWork &work() { return work_; }
    const std::vector<Coefficients> &holes() const { return holes_; }

protected:
    Coefficients one() {
        work_.storage(1);
        return {work_.one()};
    }

    bool identical(const Coefficients &left, const Coefficients &right) {
        if (left.size() != right.size()) return false;
        for (std::size_t i = 0; i < left.size(); ++i) {
            work_.step();
            if (!take(detail::structural_equal(left[i], right[i], execution_))) return false;
        }
        return true;
    }

    void exclude(const Coefficients &values) {
        if (values.empty()) throw Failure{ErrorCode::Domain, "zero rational function divisor"};
        if (values.size() == 1) return;
        for (const auto &hole : holes_) {
            work_.step();
            if (identical(hole, values)) return;
        }
        work_.storage(work_.sum(holes_.size(), 1));
        holes_.push_back(work_.copy(values));
    }

    Coefficients powered(Coefficients base, std::size_t exponent) {
        if (base.empty()) return {};
        if (exponent == 1) return base;
        if (base.size() == 1) {
            base.front() = take(power(base.front(), take(numbers::from_unsigned(exponent, work_.context())),
                work_.context()));
            return base;
        }
        work_.storage(work_.sum(work_.product(base.size() - 1, exponent), 1));
        auto result = one();
        while (exponent) {
            work_.step();
            if (exponent & 1U) result = work_.convolution(result, base);
            exponent >>= 1U;
            if (exponent) base = work_.convolution(base, base);
        }
        return result;
    }

    Fraction recognize(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (!take(detail::occurs_free(value, variable_, execution_)))
            return {work_.recognize(value), one()};
        switch (value.kind()) {
        case Kind::Number:
        case Kind::Symbol:
            return {work_.recognize(value), one()};
        case Kind::Negate: {
            auto result = recognize(take(value.child(0)));
            for (auto &coefficient : result.numerator) {
                work_.step();
                coefficient = take(negate(coefficient, work_.context()));
            }
            return result;
        }
        case Kind::Power: {
            auto exponent = take(value.child(1));
            const auto properties = exponent.number_properties();
            if (!properties || !properties->integer) throw Unsupported{};
            auto base = recognize(take(value.child(0)));
            if (properties->zero || properties->signbit) exclude(base.numerator);
            if (properties->zero) return {one(), one()};
            if (base.numerator.empty()) return {{}, one()};
            if (base.numerator.size() == 1 && base.denominator.size() == 1) {
                auto scalar = take(divide(base.numerator.front(), base.denominator.front(), work_.context()));
                scalar = take(power(std::move(scalar), std::move(exponent), work_.context()));
                return {work_.recognize(scalar), one()};
            }
            if (properties->signbit) {
                exponent = take(negate(std::move(exponent), work_.context()));
                std::swap(base.numerator, base.denominator);
            }
            const auto n = work_.exponent_size(std::move(exponent));
            return {powered(std::move(base.numerator), n), powered(std::move(base.denominator), n)};
        }
        case Kind::Add:
        case Kind::NaryAdd:
        case Kind::NaryMultiply:
        case Kind::Subtract:
        case Kind::Multiply:
        case Kind::Divide: {
            auto left = recognize(take(value.child(0)));
            for (std::size_t i = 1; i < value.child_count(); ++i) {
                auto right = recognize(take(value.child(i)));
                if (value.kind() == Kind::Divide) {
                    // The divisor's original poles remain holes after taking its reciprocal.
                    exclude(right.numerator);
                    std::swap(right.numerator, right.denominator);
                }
                if (value.kind() == Kind::Add || value.kind() == Kind::NaryAdd || value.kind() == Kind::Subtract)
                    left.numerator = work_.combined(work_.convolution(left.numerator, right.denominator),
                        work_.convolution(right.numerator, left.denominator), value.kind() == Kind::Subtract);
                else
                    left.numerator = work_.convolution(left.numerator, right.numerator);
                left.denominator = work_.convolution(left.denominator, right.denominator);
            }
            return left;
        }
        default: throw Unsupported{};
        }
    }

    PolynomialWork work_;
    detail::Execution execution_;
    Expression variable_;
    std::vector<Coefficients> holes_;
};
} // namespace lmcas::algebra::polynomial_detail
