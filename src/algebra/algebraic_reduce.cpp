#include "algebraic_internal.hpp"
#include <lmcas/functions.hpp>
#include "polynomial_internal.hpp"
#include <algorithm>
#include <set>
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
        : execution_(execution), work_(take(symbol("_root", execution.context())), Domain::Symbolic, execution.context()) {}

    bool inspect(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (value.precision()) throw Unsupported{};
        if (!ExpressionAccess::get(value)->has_algebraic) return true;
        if (algebraic(value) || value.function() == Function::RootOf) {
            const auto *leaf = algebraic(value);
            const auto &source = leaf && leaf->image() ? leaf->image()->source : value;
            if (variable_ && !take(structural_equal(*variable_, source, execution_))) return false;
            if (!variable_) {
                root_ = algebraic(source);
                variable_ = source;
            }
            ++occurrences_;
            return true;
        }
        switch (value.kind()) {
        case Kind::Add: case Kind::Subtract: case Kind::Multiply:
        case Kind::NaryAdd: case Kind::NaryMultiply:
        case Kind::Divide: case Kind::Negate: break;
        case Kind::Power: powered_ = true; break;
        default: throw Unsupported{};
        }
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (!inspect(take(value.child(i)))) return false;
        return true;
    }
    Expression coefficient(const Expression &value) {
        if (const auto *number = detail::number(value)) {
            if (!number->is_finite()) throw Unsupported{};
            return value;
        }
        if (root_ || !(value.shape() == Shape{})) throw Unsupported{};
        if (!ExpressionAccess::get(value)->intrinsically_finite) {
            if (value.kind() == Kind::Divide) work_.require(take(value.child(1)), Property::Nonzero);
            AssumptionScope scope(execution_.context(), work_.premises());
            work_.require(value, Property::Finite);
        }
        return work_.normal(value);
    }
    void defining_polynomial() {
        if (root_) return;
        sheet_ = work_.blank(variable_->child_count());
        for (std::size_t i = 1; i < sheet_.size(); ++i)
            sheet_[i - 1] = coefficient(take(variable_->child(i)));
        sheet_.back() = work_.one();
    }
    std::size_t sheet_index(const Expression &term, std::size_t degree) {
        if (root_) {
            const auto *other = algebraic(term);
            if (!other || other->coefficients().size() != degree + 1) throw Unsupported{};
            for (std::size_t i = 0; i < degree; ++i)
                if (!take(structural_equal(root_->coefficients()[i], other->coefficients()[i], execution_)))
                    throw Unsupported{};
            return other->index();
        }
        if (term.function() != Function::RootOf || term.child_count() != degree + 1) throw Unsupported{};
        const auto &arguments = detail::compound(*ExpressionAccess::get(term))->children;
        for (std::size_t i = 1; i <= degree; ++i)
            if (!take(structural_equal(take(variable_->child(i)), arguments[i], execution_))) throw Unsupported{};
        return take(root_index(arguments, execution_));
    }
    Expression vieta(const Expression &value) {
        // Every square-free product of k distinct sheets must occur exactly once.
        const auto degree = root_ ? root_->coefficients().size() - 1 : variable_->child_count() - 1;
        std::set<std::vector<std::size_t>> terms;
        std::vector<std::size_t> indices;
        const auto visit = [&](const auto &self, const Expression &term, bool sum) -> void {
            Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            work_.step();
            if (sum ? term.kind() == Kind::Add || term.kind() == Kind::NaryAdd :
                      term.kind() == Kind::Multiply || term.kind() == Kind::NaryMultiply) {
                for (std::size_t i = 0; i < term.child_count(); ++i) self(self, take(term.child(i)), sum);
            } else if (sum) {
                indices.clear();
                self(self, term, false);
                if (!terms.empty() && indices.size() != terms.begin()->size()) throw Unsupported{};
                std::sort(indices.begin(), indices.end());
                if (std::adjacent_find(indices.begin(), indices.end()) != indices.end()) throw Unsupported{};
                work_.storage(work_.sum(terms.size(), 1));
                if (!terms.insert(indices).second) throw Unsupported{};
            } else {
                if (indices.size() == degree) throw Unsupported{};
                indices.push_back(sheet_index(term, degree));
            }
        };
        visit(visit, value, true);
        const auto k = indices.size();
        std::size_t count = 1;
        for (std::size_t i = 1; i <= std::min(k, degree - k); ++i) {
            count = work_.product(count, degree - i + 1) / i;
            if (count > terms.size()) throw Unsupported{};
        }
        if (count != terms.size()) throw Unsupported{};
        defining_polynomial();
        const auto &c = (root_ ? root_->coefficients() : sheet_)[degree - k];
        return k % 2 ? take(negate(c, execution_.context())) : c;
    }
    Coefficients remainder(Coefficients value) {
        const auto &modulus = root_ ? root_->coefficients() : sheet_;
        if (value.size() < modulus.size()) return value;
        reduced_ = true;
        return work_.division(std::move(value), modulus, false, Domain::Symbolic).remainder;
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
    void exclude(const Coefficients &value, const Expression &divisor) {
        if (value.empty()) throw Failure{ErrorCode::Domain, "zero algebraic divisor"};
        // A nonzero remainder can vanish on a proper factor of the modulus.
        if (!root_) work_.require(value.size() == 1 ? value[0] : divisor, Property::Nonzero);
        else if (value.size() > 1 && take(root_->polynomial_zero(value, execution_)))
            throw Failure{ErrorCode::Domain, "zero algebraic divisor"};
    }
    Fraction fraction(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        work_.step();
        if (const auto *leaf = algebraic(value); leaf && leaf->image()) {
            const auto &image = *leaf->image();
            Fraction result{work_.copy(image.numerator), std::nullopt};
            if (image.denominator.size() != 1 || !number(image.denominator.front())->is_exact_one())
                result.denominator = work_.copy(image.denominator);
            return result;
        }
        if (algebraic(value) || value.function() == Function::RootOf)
            return {remainder({work_.zero(), work_.one()}), std::nullopt};
        if (!ExpressionAccess::get(value)->has_algebraic) {
            auto c = coefficient(value);
            if (work_.is_zero(c)) return {};
            return {{std::move(c)}, std::nullopt};
        }
        const auto &children = detail::compound(*ExpressionAccess::get(value))->children;
        auto a = fraction(children[0]);
        if (value.kind() == Kind::Negate) {
            for (auto &coefficient : a.numerator) {
                work_.step();
                coefficient = take(negate(coefficient, execution_.context()));
            }
            return a;
        }
        if (value.kind() == Kind::Power) {
            const auto &right = children[1];
            const auto properties = right.number_properties();
            if (!properties || !properties->integer) throw Unsupported{};
            if (properties->zero) {
                exclude(a.numerator, children[0]);
                return {{work_.one()}, std::nullopt};
            }
            auto exponent = right;
            if (properties->signbit) {
                exclude(a.numerator, children[0]);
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
        for (std::size_t i = 1; i < children.size(); ++i) {
            auto b = fraction(children[i]);
            if (value.kind() == Kind::Divide) {
                exclude(b.numerator, children[i]);
                a.numerator = numerator_product(std::move(a.numerator), b.denominator);
                a.denominator = denominator_product(std::move(a.denominator), std::move(b.numerator));
                return a;
            }
            if (value.kind() == Kind::Multiply || value.kind() == Kind::NaryMultiply)
                a.numerator = remainder(work_.convolution(a.numerator, b.numerator));
            else
                a.numerator = work_.combined(numerator_product(std::move(a.numerator), b.denominator),
                    numerator_product(std::move(b.numerator), a.denominator), value.kind() == Kind::Subtract);
            a.denominator = denominator_product(std::move(a.denominator), std::move(b.denominator));
        }
        return a;
    }
    bool zero(const Expression &value) {
        if (!inspect(value) || !root_) throw Unsupported{};
        // Each divisor was checked at the selected root before cancellation.
        auto result = fraction(value);
        return take(root_->polynomial_zero(result.numerator, execution_));
    }
    Expression square_root(Coefficients values) {
        if (values.empty()) return work_.zero();
        if (values.size() % 2 == 0 || number(values.back())->is_negative()) throw Unsupported{};
        auto leading = take(number(values.back())->exact_square_root(execution_));
        if (!leading) throw Unsupported{};
        auto result = take(make_number(std::move(*leading), execution_));
        work_.square_free_factors(std::move(values), [&](const Coefficients &factor, std::size_t count) {
            if (count % 2) throw Unsupported{};
            auto term = work_.output(factor, *variable_);
            if (count > 2)
                term = take(power(term, take(numbers::from_unsigned(count / 2, work_.context())), work_.context()));
            result = take(multiply(result, term, work_.context()));
        });
        return result;
    }
    Expression residue(const Expression &value, bool radical) {
        if (!inspect(value) || !root_) throw Unsupported{};
        auto result = fraction(value);
        if (take(root_->polynomial_zero(result.numerator, execution_))) return work_.zero();
        if (result.denominator && result.denominator->size() == 1) {
            const auto &scale = result.denominator->front();
            if (!number(scale)->is_exact_one())
                result.numerator = work_.scale_divide(std::move(result.numerator), scale, Domain::Rational);
            result.denominator.reset();
        }
        // A square in Q[t] supplies both signs at the selected root. Failure
        // to find one says nothing about squares in the extension.
        const auto evaluate = [&](Coefficients &p) {
            return radical ? square_root(std::move(p)) : work_.output(p, *variable_);
        };
        auto numerator = evaluate(result.numerator);
        if (!result.denominator) return numerator;
        return take(divide(numerator, evaluate(*result.denominator), work_.context()));
    }
    Expression run(const Expression &value) {
        if (!inspect(value)) return vieta(value);
        if (!variable_) throw Unsupported{};
        // Without powers, neither half of the fraction can exceed the leaf count.
        if (!root_ && !powered_ && occurrences_ < variable_->child_count() - 1) throw Unsupported{};
        defining_polynomial();
        auto result = fraction(value);
        if (!root_) {
            if (!reduced_) throw Unsupported{};
            if (result.numerator.empty()) return work_.zero();
            if (result.denominator) {
                if (result.denominator->size() == 1)
                    result.numerator = work_.scale_divide(std::move(result.numerator),
                        result.denominator->front(), Domain::Symbolic);
                else if (work_.combined(work_.copy(result.numerator), *result.denominator, true).empty())
                    return work_.one();
                else throw Unsupported{};
            }
            return work_.output(result.numerator, *variable_);
        }
        if (!result.denominator) {
            if (result.numerator.empty()) return work_.zero();
            if (result.numerator.size() == 1) return result.numerator[0];
            if (result.numerator.size() == 2 && work_.is_zero(result.numerator[0]) &&
                take(numeric_equal(result.numerator[1], work_.one(), execution_.context()))) {
                if (take(root_->is_rational(execution_))) return take(root_->cartesian(execution_))[0];
                return *variable_;
            }
        }
        return take(root_->rational_function(std::move(result.numerator),
            result.denominator ? std::move(*result.denominator) : Coefficients{work_.one()}, execution_));
    }
    std::vector<Condition> conditions() { return work_.conditions(); }

private:
    Execution &execution_;
    PolynomialWork work_;
    const AlgebraicRoot *root_ = nullptr;
    std::optional<Expression> variable_;
    Coefficients sheet_;
    std::size_t occurrences_ = 0;
    bool powered_ = false;
    bool reduced_ = false;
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
            if (take(root->is_rational(execution_))) return take(root->cartesian(execution_))[0];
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
        if (kind == Kind::NaryAdd || kind == Kind::NaryMultiply) {
            const auto operation = kind == Kind::NaryAdd ? Kind::Add : Kind::Multiply;
            auto result = normal(take(value.child(0)));
            for (std::size_t i = 1; i < value.child_count(); ++i)
                result = take(AlgebraicRoot::binary(operation, result, normal(take(value.child(i))), execution_));
            return result;
        }
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply && kind != Kind::Divide &&
            kind != Kind::Power && kind != Kind::Negate && kind != Kind::Complex && kind != Kind::Call)
            throw Unsupported{};
        if (kind == Kind::Call && value.function() != Function::Sqrt &&
            value.function() != Function::Conjugate) throw Unsupported{};
        auto a = normal(take(value.child(0)));
        if (kind == Kind::Negate)
            return take(AlgebraicRoot::binary(Kind::Multiply, take(integer(-1, context())), a, execution_));
        if (kind == Kind::Call) {
            if (value.function() == Function::Conjugate) {
                const auto *root = algebraic(a);
                if (!root || root->properties().real) return a;
                return take(root->conjugate(execution_));
            }
            if (!detail::number(a)) throw Unsupported{};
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

Outcome<std::optional<bool>> selected_root_zero(const Expression &value, Execution &execution) {
    const auto &node = *ExpressionAccess::get(value);
    if (!node.has_algebraic || node.has_symbol || node.has_approximation ||
        node.has_quantity || !(node.shape == Shape{})) return std::optional<bool>{};
    return recognized<bool>([&] { return Reduction(execution).zero(value); });
}

Outcome<std::optional<Expression>> selected_root_image(const Expression &value, Execution &execution) {
    return recognized<Expression>([&] { return Reduction(execution).run(value); });
}

Outcome<std::optional<Expression>> selected_root_residue(const Expression &value, Execution &execution) {
    return recognized<Expression>([&] { return Reduction(execution).residue(value, false); });
}

Outcome<std::optional<Expression>> selected_root_square_root(const Expression &value, Execution &execution) {
    return recognized<Expression>([&] { return Reduction(execution).residue(value, true); });
}

Outcome<std::optional<algebra::PolynomialValue>> reduce_algebraic(const Expression &value, Execution &execution) {
    return recognized<algebra::PolynomialValue>([&]() -> algebra::PolynomialValue {
        try {
            Reduction reduction(execution);
            return {reduction.run(value), reduction.conditions()};
        } catch (const Unsupported &) {
            if (ExpressionAccess::get(value)->has_symbol) throw;
            return {ClosedField(execution).normal(value), {}};
        }
    });
}
} // namespace lmcas::detail
