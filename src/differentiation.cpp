#include <lmcas/calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/polynomial.hpp>

#include "expression_internal.hpp"
#include "differentiation_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"
#include "piecewise_internal.hpp"

namespace lmcas::calculus {
namespace {
using detail::Execution;
using detail::Recursion;
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

struct Unresolved {};
struct RadicalBoundary {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

class Differentiation {
public:
    Differentiation(Context &context, const Expression &variable, Expression point, BindingDomain domain,
                    bool conditional, bool real_valued = false)
        : execution_(context), variable_(variable), point_(std::move(point)), domain_(domain),
          replacement_(take(rule(variable_, point_, context))), zero_(take(integer(0, context))),
          one_(take(integer(1, context))), conditional_(conditional), real_valued_(real_valued) {}

    Result run(Expression body) {
        if (domain_ == BindingDomain::Real && !conditional_ && formal_call(body)) conditional_ = true;
        require(point_, domain_ == BindingDomain::Real ? Property::Real : Property::Finite);
        // A bare f'(a) is already in formal derivative form.
        if (body.symbolic_function() && body.child_count() == 1 &&
            same_structure(take(body.child(0)), variable_)) throw Unresolved{};
        if (real_valued_) {
            real_source(body);
        } else {
            detail::AssumptionScope scope(context(), variable_, domain_);
            body = simplified(body);
        }
        const auto premises = conditions_.size();
        auto value = [&] {
            try { return diff(body); }
            catch (const RadicalBoundary &) {
                // A corner of an inner radical need not survive composition.
                conditions_.erase(conditions_.begin() + premises, conditions_.end());
                if (!real_valued_ && !real_path(body)) throw Unresolved{};
                return difference_quotient(body);
            }
        }();
        if (conditional_ && !real_valued_) {
            detail::AssumptionScope scope(context(), conditions_);
            value = simplified(value);
        }
        if (real_valued_ && !value.number_properties() &&
            value.shape() && value.shape()->kind == ShapeKind::Scalar) {
            detail::AssumptionScope scope(context(), conditions_);
            for (;;) {
                const auto identities = take(semantics::detail::polynomial_normal_form(value, context()));
                for (const auto &condition : identities.conditions()) assume(condition);
                const auto normalized = take(algebra::cancel(identities.expression(), context()));
                for (const auto &condition : normalized.conditions()) assume(condition);
                auto next = simplified(normalized.expression());
                if (same_structure(value, next)) break;
                value = std::move(next);
            }
            if (value.kind() == Kind::Divide) {
                const auto numerator = take(value.child(0));
                const auto properties = numerator.number_properties();
                if (properties && properties->finite && !properties->zero && !numerator.precision() &&
                    !same_structure(numerator, one_)) {
                    const auto denominator = arithmetic(Kind::Divide, take(value.child(1)), numerator);
                    const auto expanded = take(algebra::expand(denominator, context()));
                    for (const auto &condition : expanded.conditions()) assume(condition);
                    value = arithmetic(Kind::Divide, one_, simplified(expanded.expression()));
                }
            }
        }
        if (real_valued_) {
            const auto source = at(body);
            const auto query = [&](const Expression &image) {
                detail::AssumptionScope scope(context(), conditions_);
                return take(semantics::query(image, Property::Real, context()));
            };
            // Whole-expression premises are output obligations, not facts for
            // constructing their own branch derivatives or normal forms.
            const auto source_real = query(source), value_real = query(value);
            const auto accept = [&](const Expression &image, const semantics::Proof &result) {
                if (!conditional_ && !result.conditions().empty()) throw Unresolved{};
                if (result.verdict() == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "derivative is outside its domain"};
                for (const auto &condition : result.conditions()) assume(condition);
                if (result.verdict() == Verdict::Undetermined) {
                    if (!conditional_) throw Unresolved{};
                    assume(image, Property::Real);
                }
            };
            accept(source, source_real);
            accept(value, value_real);
        }
        take(detail::measure(value, execution_));
        auto count = detail::ExpressionAccess::get(value)->occurrences;
        for (const auto &condition : conditions_) {
            take(execution_.step());
            take(semantics::detail::measure_condition(condition, execution_, count));
        }
        const auto kind = conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return Access::result(kind, std::move(value), std::move(conditions_));
    }

private:
    Context &context() { return execution_.context(); }
    Expression simplified(const Expression &value) {
        if (real_valued_) {
            detail::AssumptionScope scope(context(), conditions_);
            const auto result = take(semantics::simplify(value, context()));
            return result.kind() == ResultKind::Value ? result.expression() : value;
        }
        auto result = take(semantics::simplify(value, context()));
        return result.kind() == ResultKind::Value ? result.expression() : value;
    }
    bool formal_call(const Expression &value) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.binding_scope()) return false;
        if (value.symbolic_function())
            return value.child_count() == 1 && value.shape() == Shape{} &&
                take(detail::occurs_free(value, variable_, execution_));
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (formal_call(take(value.child(i)))) return true;
        return false;
    }
    Expression at(const Expression &value) {
        if (detail::ExpressionAccess::get(variable_) == detail::ExpressionAccess::get(point_))
            return real_valued_ ? simplified(value) : value;
        return simplified(take(substitute(value, replacement_, context())));
    }
    Verdict proof(const Expression &value, Property property) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::query(value, property, context()));
        }();
        if (!result.conditions().empty() && !conditional_) return Verdict::Undetermined;
        for (const auto &condition : result.conditions()) {
            bool found = false;
            for (const auto &existing : conditions_) {
                if (take(semantics::detail::condition_equal(existing, condition, execution_))) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                take(execution_.terms(conditions_.size() + 1));
                conditions_.push_back(condition);
            }
        }
        return result.verdict();
    }
    void assume(semantics::Condition condition) {
        for (const auto &existing : conditions_)
            if (take(semantics::detail::condition_equal(existing, condition, execution_))) return;
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(std::move(condition));
    }
    void assume(const Expression &value, Property property) {
        assume(semantics::Condition{value, property});
    }
    void require(const Expression &value, Property property) {
        const auto verdict = proof(value, property);
        if (verdict == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "derivative is outside its domain"};
        if (verdict == Verdict::Undetermined) {
            if (!conditional_) throw Unresolved{};
            assume(value, property);
        }
    }
    bool zero(const Expression &value) {
        return proof(value, Property::Nonzero) == Verdict::Disproven;
    }
    bool real_path(const Expression &value) {
        if (domain_ != BindingDomain::Real) return false;
        detail::AssumptionScope scope(context(), variable_, domain_);
        return proof(value, Property::Real) == Verdict::Proven;
    }
    void logarithmic_region(const Expression &argument, const Expression &value, bool real_axis = true) {
        if (real_valued_ && real_axis) {
            require(value, Property::Positive);
            return;
        }
        require(value, Property::Nonzero);
        if (real_axis && real_path(argument)) return;
        const auto interior = proof(value, Property::PrincipalLogInterior);
        if (interior == Verdict::Proven) return;
        if (conditional_ && interior == Verdict::Undetermined) assume(value, Property::PrincipalLogInterior);
        else throw Unresolved{};
    }
    Expression arithmetic(Kind kind, Expression left, Expression right) {
        const auto a = left.number_properties(), b = right.number_properties();
        if (conditional_ && !real_valued_ && left.shape() == Shape{} && right.shape() == Shape{} &&
            !left.quantity() && !right.quantity() && !left.precision() && !right.precision() &&
            !(a && b)) {
            const bool zero_or_one = (a && (a->zero || same_structure(left, one_))) ||
                (b && (b->zero || same_structure(right, one_)));
            if (kind == Kind::Multiply && same_structure(left, right)) {
                kind = Kind::Power;
                right = take(integer(2, context()));
            }
            auto value = take(detail::make_compound(kind,
                detail::Children(std::move(left), std::move(right)), 0, 0, 0, execution_));
            if (zero_or_one) {
                detail::AssumptionScope scope(context(), conditions_);
                return simplified(value);
            }
            return value;
        }
        return simplified(take(detail::binary(kind, std::move(left), std::move(right), execution_)));
    }
    Expression function(Function target, Expression argument) {
        const bool deferred = conditional_ && !real_valued_ && argument.shape() == Shape{} &&
            !argument.quantity() && !argument.precision() && !argument.number_properties();
        auto value = take(apply(target, std::move(argument), context()));
        return deferred ? value : simplified(value);
    }
    Expression negative(Expression value) {
        if (conditional_ && !real_valued_ && value.shape() == Shape{} &&
            !value.quantity() && !value.precision() && !value.number_properties())
            return take(detail::make_compound(Kind::Negate,
                detail::Children(std::move(value)), 0, 0, 0, execution_));
        return take(negate(std::move(value), context()));
    }

    void positive_region(const Expression &value) {
        const auto verdict = proof(value, Property::Positive);
        if (verdict == Verdict::Proven) return;
        if (conditional_ && verdict == Verdict::Undetermined) assume(value, Property::Positive);
        else throw Unresolved{};
    }

    Expression circular_radicand(const Expression &argument, const Expression &point) {
        if (real_valued_ && (argument.function() == Function::Sin ||
            argument.function() == Function::Cos) && argument.child_count() == 1 &&
            real_path(take(argument.child(0)))) {
            const auto complement = function(argument.function() == Function::Sin ?
                Function::Cos : Function::Sin, at(take(argument.child(0))));
            return arithmetic(Kind::Power, complement, take(integer(2, context())));
        }
        return arithmetic(Kind::Subtract, one_, arithmetic(Kind::Multiply, point, point));
    }

    void real_source(const Expression &value, bool real_value = true) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.binding_scope()) throw Unresolved{};
        if (value.kind() == Kind::Piecewise) return;
        if (real_value && value.kind() == Kind::Symbol &&
            !same_structure(value, variable_)) require(value, Property::Real);
        if (real_value && value.kind() == Kind::Complex) {
            detail::AssumptionScope scope(context(), variable_, domain_);
            if (!zero(take(value.child(1)))) throw Unresolved{};
        }
        const bool projection = value.function() == Function::Abs ||
            value.function() == Function::RealPart || value.function() == Function::ImagPart ||
            value.function() == Function::Arg;
        if (!real_value && value.kind() == Kind::Call && value.function() && !real_path(value)) {
            const auto count = conditions_.size();
            try {
                real_source(value, true);
                return;
            } catch (const Unresolved &) {
                conditions_.erase(conditions_.begin() + count, conditions_.end());
                throw;
            } catch (const Failure &failure) {
                conditions_.erase(conditions_.begin() + count, conditions_.end());
                if (failure.code == ErrorCode::Domain) throw Unresolved{};
                throw;
            }
        }
        const bool real_operands = value.kind() == Kind::Complex || (real_value && !projection);
        for (std::size_t i = 0; i < value.child_count(); ++i)
            real_source(take(value.child(i)), real_operands);
        if (value.kind() == Kind::Divide)
            require(at(take(value.child(1))), Property::Nonzero);
        if (value.kind() == Kind::Power) {
            const auto exponent = take(value.child(1));
            const auto properties = exponent.number_properties();
            if (properties && properties->integer && !exponent.precision()) {
                if (properties->zero || properties->signbit)
                    require(at(take(value.child(0))), Property::Nonzero);
            } else {
                const auto base = take(value.child(0)), point = at(base);
                const auto zero_power = [&] {
                    if (!zero(point) || proof(arithmetic(Kind::Subtract, at(exponent), one_),
                        Property::Positive) != Verdict::Proven) return false;
                    detail::AssumptionScope premises(context(), conditions_);
                    detail::AssumptionScope scope(context(), variable_, domain_);
                    const auto nonnegative = take(semantics::query(base, Property::Nonnegative, context()));
                    return nonnegative.verdict() == Verdict::Proven && nonnegative.conditions().empty();
                }();
                if (!zero_power) require(point, Property::Positive);
            }
        }
        if (value.kind() != Kind::Call || !value.function()) return;
        const auto argument = take(value.child(0)), point = at(argument);
        switch (*value.function()) {
        case Function::Ln: case Function::Log10:
            require(point, Property::Positive);
            break;
        case Function::Log1p:
            require(arithmetic(Kind::Add, one_, point), Property::Positive);
            break;
        case Function::Sqrt:
            require(point, Property::Nonnegative);
            break;
        case Function::Asin: case Function::Acos:
            require(point, Property::Real);
            require(circular_radicand(argument, point), Property::Nonnegative);
            break;
        case Function::Acosh:
            require(arithmetic(Kind::Subtract, point, one_), Property::Nonnegative);
            break;
        case Function::Atanh:
            require(arithmetic(Kind::Subtract, one_,
                arithmetic(Kind::Multiply, point, point)), Property::Positive);
            break;
        case Function::Log:
            require(point, Property::Positive);
            require(at(take(value.child(1))), Property::Positive);
            require(arithmetic(Kind::Subtract, at(take(value.child(1))), one_), Property::Nonzero);
            break;
        default: break;
        }
    }

    Expression binary_function(const Expression &value) {
        if (*value.function() != Function::Atan2 && *value.function() != Function::Log &&
            *value.function() != Function::Beta) throw Unresolved{};
        const auto left = take(value.child(0)), right = take(value.child(1));
        if (*value.function() == Function::Atan2 && !real_valued_ && (!real_path(left) || !real_path(right)))
            throw Unresolved{};
        if (*value.function() == Function::Log && !real_valued_ &&
            take(detail::occurs_free(right, variable_, execution_)) && !real_path(right))
            throw Unresolved{};
        const auto a = at(left), b = at(right), da = diff(left), db = diff(right);
        switch (*value.function()) {
        case Function::Atan2: {
            const auto denominator = arithmetic(Kind::Add,
                arithmetic(Kind::Multiply, a, a), arithmetic(Kind::Multiply, b, b));
            require(denominator, Property::Nonzero);
            // The real argument is smooth on y != 0 or x > 0.
            if (proof(a, Property::Nonzero) != Verdict::Proven && proof(b, Property::Positive) != Verdict::Proven) {
                const auto off_axis = take(relations::relation(RelationOp::NotEqual, a, zero_, context()));
                const auto right_half_plane = take(relations::relation(RelationOp::Greater, b, zero_, context()));
                const auto smooth = take(relations::logical_or(off_axis, right_half_plane, context()));
                const auto verdict = proof(smooth, Property::Truth);
                if (verdict != Verdict::Proven) {
                    if (conditional_ && verdict == Verdict::Undetermined) assume(smooth, Property::Truth);
                    else throw Unresolved{};
                }
            }
            return arithmetic(Kind::Divide, arithmetic(Kind::Subtract,
                arithmetic(Kind::Multiply, b, da), arithmetic(Kind::Multiply, a, db)), denominator);
        }
        case Function::Log: {
            positive_region(b);
            require(arithmetic(Kind::Subtract, b, one_), Property::Nonzero);
            logarithmic_region(left, a);
            const auto logarithm = function(Function::Ln, b);
            const auto first = arithmetic(Kind::Divide, da, arithmetic(Kind::Multiply, a, logarithm));
            if (zero(db)) return first;
            return arithmetic(Kind::Subtract, first, arithmetic(Kind::Divide,
                arithmetic(Kind::Multiply, function(Function::Ln, a), db),
                arithmetic(Kind::Multiply, b, arithmetic(Kind::Multiply, logarithm, logarithm))));
        }
        case Function::Beta: {
            positive_region(a);
            positive_region(b);
            const auto common = function(Function::Digamma, arithmetic(Kind::Add, a, b));
            const auto change = arithmetic(Kind::Add,
                arithmetic(Kind::Multiply, da, arithmetic(Kind::Subtract, function(Function::Digamma, a), common)),
                arithmetic(Kind::Multiply, db, arithmetic(Kind::Subtract, function(Function::Digamma, b), common)));
            return arithmetic(Kind::Multiply, at(value), change);
        }
        default: throw Unresolved{};
        }
    }

    Expression absolute(const Expression &argument, const Expression &value, const Expression &change) {
        if (zero(change)) return zero_;
        if (domain_ == BindingDomain::Complex) {
            if (proof(change, Property::Nonzero) == Verdict::Proven)
                throw Failure{ErrorCode::Domain, "absolute value has no complex derivative here"};
            throw Unresolved{};
        }
        if (zero(value)) {
            if (proof(change, Property::Nonzero) == Verdict::Proven)
                throw Failure{ErrorCode::Domain, "absolute value has a corner here"};
            throw Unresolved{};
        }
        require(value, Property::Nonzero);
        if (real_path(argument))
            return arithmetic(Kind::Multiply, function(Function::Sign, value), change);
        auto numerator = arithmetic(Kind::Add,
            arithmetic(Kind::Multiply, function(Function::RealPart, value),
                function(Function::RealPart, change)),
            arithmetic(Kind::Multiply, function(Function::ImagPart, value),
                function(Function::ImagPart, change)));
        return arithmetic(Kind::Divide, std::move(numerator), function(Function::Abs, value));
    }

    std::optional<Expression> absolute_product(const Expression &multiplier, const Expression &factor) {
        if (factor.kind() != Kind::Call || factor.function() != Function::Abs ||
            factor.child_count() != 1 || domain_ != BindingDomain::Real)
            return std::nullopt;
        const auto argument = take(factor.child(0));
        if (!real_path(argument) || zero(argument)) return std::nullopt;
        const auto scale = [&]() -> std::optional<Expression> {
            detail::AssumptionScope variable_scope(context(), variable_, domain_);
            detail::AssumptionScope scope(context(), conditions_);
            const auto quotient = [&](const Expression &numerator, const Expression &denominator) {
                const auto value = take(detail::binary(Kind::Divide, numerator, denominator, execution_));
                return take(semantics::formal_simplify(value, context())).expression();
            };
            const auto certified = [&](const Expression &candidate) {
                if (!real_path(candidate)) return false;
                // Search quotients introduce no premises. Certify the identity
                // without dividing by the absolute-value argument.
                const auto identity = take(semantics::equivalent(multiplier,
                    arithmetic(Kind::Multiply, candidate, argument), context()));
                return identity.verdict() == Verdict::Proven && identity.conditions().empty();
            };
            if (multiplier.kind() == Kind::Power &&
                take(detail::structural_equal(take(multiplier.child(0)), argument, execution_))) {
                const auto exponent = take(multiplier.child(1));
                const auto properties = exponent.number_properties();
                if (properties && properties->finite && properties->integer && !properties->signbit &&
                    !properties->zero && !exponent.precision()) {
                    const auto degree = arithmetic(Kind::Subtract, exponent, one_);
                    auto candidate = zero(degree) ? one_ : arithmetic(Kind::Power, argument, degree);
                    if (certified(candidate)) return candidate;
                }
            }
            auto candidate = quotient(multiplier, argument);
            if (certified(candidate)) return candidate;
            try {
                // Proportional affine sums need not cancel as a quotient.
                // Search at the symbolic coordinate, never at the task's point.
                Differentiation search(context(), variable_, variable_, domain_, false);
                const auto change = search.diff(argument);
                if (zero(change)) return std::nullopt;
                candidate = quotient(search.diff(multiplier), change);
                if (certified(candidate)) return candidate;
            } catch (const Unresolved &) {}
            return std::nullopt;
        }();
        if (!scale) return std::nullopt;
        const auto change = diff(argument), scale_change = diff(*scale);
        const auto point = at(argument), scale_point = at(*scale);
        const auto magnitude = function(Function::Abs, point);
        return arithmetic(Kind::Add,
            arithmetic(Kind::Multiply, scale_change, arithmetic(Kind::Multiply, point, magnitude)),
            arithmetic(Kind::Multiply, take(integer(2, context())),
                arithmetic(Kind::Multiply, scale_point, arithmetic(Kind::Multiply, magnitude, change))));
    }

    Expression power_derivative(const Expression &base, const Expression &exponent) {
        const auto a = at(base), b = at(exponent);
        const auto da = diff(base), db = diff(exponent);
        const auto *number = detail::number(exponent);
        if (number && number->is_integer()) {
            if (number->is_zero() || number->is_negative()) require(a, Property::Nonzero);
            if (number->is_zero()) return zero_;
            if (take(number->compare(*detail::number(one_), execution_)) == 0) return da;
            return arithmetic(Kind::Multiply, arithmetic(Kind::Multiply, b,
                arithmetic(Kind::Power, a, arithmetic(Kind::Subtract, b, one_))), da);
        }
        if (zero(a) && proof(arithmetic(Kind::Subtract, b, one_), Property::Positive) == Verdict::Proven)
            return zero_;
        // Interior analyticity supplies the chain rule for principal powers.
        // A branch-boundary point needs a separate differentiability proof.
        logarithmic_region(base, a);
        if (zero(db)) {
            return arithmetic(Kind::Multiply, arithmetic(Kind::Multiply, b,
                arithmetic(Kind::Power, a, arithmetic(Kind::Subtract, b, one_))), da);
        }
        return arithmetic(Kind::Multiply, arithmetic(Kind::Power, a, b),
            arithmetic(Kind::Add, arithmetic(Kind::Multiply, db, function(Function::Ln, a)),
                arithmetic(Kind::Divide, arithmetic(Kind::Multiply, b, da), a)));
    }

    Expression inverse_circular(Function target, const Expression &argument,
        const Expression &point, const Expression &change) {
        const auto square = arithmetic(Kind::Multiply, point, point);
        if (target == Function::Atan) {
            const auto denominator = arithmetic(Kind::Add, one_, square);
            require(denominator, Property::Nonzero);
            if (real_valued_) require(point, Property::Real);
            else if (proof(point, Property::Real) != Verdict::Proven && !real_path(argument)) {
                const auto imaginary = take(complex(zero_, one_, context()));
                const auto product = arithmetic(Kind::Multiply, imaginary, point);
                logarithmic_region(argument, arithmetic(Kind::Add, one_, product));
                logarithmic_region(argument, arithmetic(Kind::Subtract, one_, product));
            }
            return arithmetic(Kind::Divide, change, denominator);
        }
        const auto radicand = circular_radicand(argument, point);
        if (real_valued_) {
            require(point, Property::Real);
            if (radicand.kind() == Kind::Power &&
                same_structure(take(radicand.child(1)), take(integer(2, context()))))
                require(take(radicand.child(0)), Property::Nonzero);
            else require(radicand, Property::Positive);
            const auto value = arithmetic(Kind::Divide, change, function(Function::Sqrt, radicand));
            return target == Function::Acos ? negative(value) : value;
        }
        if (zero(radicand)) throw Unresolved{};
        Expression value = zero_;
        if (real_path(argument) && proof(radicand, Property::Nonnegative) == Verdict::Disproven) {
            const auto positive = proof(point, Property::Positive);
            if (positive == Verdict::Undetermined) throw Unresolved{};
            auto imaginary = arithmetic(Kind::Divide, change, function(Function::Sqrt, negative(radicand)));
            if ((positive == Verdict::Disproven) != (target == Function::Acos))
                imaginary = negative(std::move(imaginary));
            return take(complex(zero_, std::move(imaginary), context()));
        } else {
            logarithmic_region(argument, arithmetic(Kind::Subtract, one_, point), false);
            logarithmic_region(argument, arithmetic(Kind::Add, one_, point), false);
            require(radicand, Property::Nonzero);
            value = arithmetic(Kind::Divide, change, function(Function::Sqrt, radicand));
        }
        return target == Function::Acos ? negative(std::move(value)) : value;
    }

    Expression inverse_hyperbolic(Function target, const Expression &argument,
        const Expression &point, const Expression &change) {
        const auto plus = arithmetic(Kind::Add, one_, point);
        if (target == Function::Acosh) {
            const auto minus = arithmetic(Kind::Subtract, point, one_);
            if (zero(minus) || zero(plus)) throw Unresolved{};
            logarithmic_region(argument, minus);
            logarithmic_region(argument, plus);
            return arithmetic(Kind::Divide, change, arithmetic(Kind::Multiply,
                function(Function::Sqrt, minus), function(Function::Sqrt, plus)));
        }
        const auto square = arithmetic(Kind::Multiply, point, point);
        if (target == Function::Atanh) {
            const auto minus = arithmetic(Kind::Subtract, one_, point);
            if (real_valued_)
                require(arithmetic(Kind::Subtract, one_, square), Property::Positive);
            logarithmic_region(argument, plus);
            logarithmic_region(argument, minus);
            return arithmetic(Kind::Divide, change, arithmetic(Kind::Subtract, one_, square));
        }
        const auto radicand = arithmetic(Kind::Add, one_, square);
        if (zero(radicand)) throw Unresolved{};
        if (real_valued_) require(point, Property::Real);
        else if (!real_path(argument)) {
            const auto imaginary = take(complex(zero_, one_, context()));
            const auto product = arithmetic(Kind::Multiply, imaginary, point);
            logarithmic_region(argument, arithmetic(Kind::Add, one_, product), false);
            logarithmic_region(argument, arithmetic(Kind::Subtract, one_, product), false);
        }
        return arithmetic(Kind::Divide, change, function(Function::Sqrt, radicand));
    }

    void project(const std::vector<semantics::Condition> &premises, const Expression &guard) {
        for (auto premise : premises) {
            take(execution_.step());
            if (premise.scope && take(detail::occurs_free(guard, premise.scope->variable, execution_))) {
                const auto fresh = take(detail::fresh_variable("__derivative_scope",
                    {&guard, &premise.subject, &premise.scope->interval}, execution_));
                premise.subject = take(substitute(premise.subject,
                    take(rule(premise.scope->variable, fresh, context())), context()));
                premise.scope->variable = fresh;
            }
            const auto implied = [&] {
                detail::AssumptionScope declared(context(), conditions_);
                const auto defined = take(semantics::query(guard, Property::Defined, context()));
                if (defined.verdict() != Verdict::Proven || !defined.conditions().empty()) return false;
                const auto truth = take(semantics::query(guard, Property::Truth, context()));
                if (truth.verdict() == Verdict::Disproven && truth.conditions().empty()) return true;
                const std::vector<semantics::Condition> region{{guard, Property::Truth}};
                detail::AssumptionScope selected(context(), region);
                const auto proof = take(semantics::query(premise, context()));
                return proof.verdict() == Verdict::Proven && proof.conditions().empty();
            }();
            if (implied) continue;
            const auto neutral = [&] {
                if (premise.property == Property::Truth)
                    return take(relations::relation(premise.truth ? RelationOp::Equal : RelationOp::NotEqual,
                        zero_, zero_, context()));
                const auto accepts = [&](const Expression &value) {
                    auto candidate = premise;
                    candidate.subject = value;
                    detail::AssumptionScope scope(context(), conditions_);
                    const auto proof = take(semantics::query(candidate, context()));
                    return proof.verdict() == Verdict::Proven && proof.conditions().empty();
                };
                for (const auto *value : {&zero_, &one_}) if (accepts(*value)) return *value;
                const auto minus_one = negative(one_);
                if (accepts(minus_one)) return minus_one;
                throw Unresolved{};
            }();
            premise.subject = take(detail::make_compound(Kind::Piecewise,
                detail::Children(std::vector<Expression>{premise.subject, guard, neutral}), 0, 0, 0, execution_));
            assume(std::move(premise));
        }
    }

    std::optional<Expression> piecewise_structure(const Expression &body) {
        if (domain_ != BindingDomain::Real ||
            !take(detail::occurs_free(point_, variable_, execution_))) return std::nullopt;
        std::vector<Expression> boundaries;
        const auto collect = [&](const auto &self, const Expression &test) -> bool {
            take(execution_.step());
            Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            if (!take(detail::occurs_free(test, variable_, execution_))) return true;
            if (test.kind() == Kind::LogicalNot) return self(self, take(test.child(0)));
            if (test.kind() == Kind::LogicalAnd || test.kind() == Kind::LogicalOr ||
                test.kind() == Kind::LogicalImplies)
                return self(self, take(test.child(0))) && self(self, take(test.child(1)));
            if (test.kind() != Kind::Relation) return false;
            const auto difference = take(detail::binary(Kind::Subtract,
                take(test.child(0)), take(test.child(1)), execution_));
            const auto coefficients = take(algebra::coefficients(
                difference, variable_, algebra::CoefficientDomain::Symbolic, context()));
            if (!coefficients || coefficients->coefficients.size() > 2) return false;
            const auto proven = [&](const semantics::Condition &condition) {
                detail::AssumptionScope scope(context(), conditions_);
                const auto result = take(semantics::query(condition, context()));
                return result.verdict() == Verdict::Proven && result.conditions().empty();
            };
            for (const auto &condition : coefficients->conditions)
                if (!proven(condition)) return false;
            if (coefficients->coefficients.size() < 2) return true;
            const auto &slope = coefficients->coefficients[1];
            if (!proven({slope, Property::Nonzero})) return false;
            const auto boundary = arithmetic(Kind::Divide,
                negative(coefficients->coefficients[0]), slope);
            if (!proven({boundary, Property::Real})) return false;
            for (const auto &existing : boundaries)
                if (take(detail::structural_equal(existing, boundary, execution_))) return true;
            take(execution_.terms(boundaries.size() + 1));
            boundaries.push_back(boundary);
            return true;
        };
        for (std::size_t i = 1; i < body.child_count(); i += 2)
            if (!collect(collect, take(body.child(i)))) return std::nullopt;

        struct Contact {
            Expression guard;
            Result derivative;
        };
        std::vector<Contact> contacts;
        std::vector<Expression> excluded;
        std::vector<std::pair<Expression, Expression>> candidates;
        std::vector<semantics::Condition> open;
        auto open_guard = take(relations::relation(RelationOp::Equal, zero_, zero_, context()));
        for (const auto &boundary : boundaries) {
            const auto distance = arithmetic(Kind::Subtract, point_, boundary);
            const auto result = [&] {
                detail::AssumptionScope scope(context(), conditions_);
                return take(semantics::query(distance, Property::Nonzero, context()));
            }();
            if (result.conditions().empty() && result.verdict() == Verdict::Disproven) {
                detail::AssumptionScope scope(context(), conditions_);
                Differentiation worker(context(), variable_, boundary, domain_, conditional_, real_valued_);
                const auto contact = worker.run(body);
                for (const auto &condition : contact.conditions()) assume(condition);
                return contact.expression();
            }
            const auto guard = take(relations::relation(RelationOp::NotEqual, point_, boundary, context()));
            open_guard = take(relations::logical_and(open_guard, guard, context()));
            take(execution_.terms(open.size() + 1));
            open.push_back({distance, Property::Nonzero});
            if (result.conditions().empty() && result.verdict() == Verdict::Proven) continue;
            take(execution_.terms(candidates.size() + 1));
            candidates.emplace_back(boundary, distance);
        }
        for (const auto &candidate : candidates) {
            const auto &boundary = candidate.first, &distance = candidate.second;
            try {
                detail::AssumptionScope scope(context(), conditions_);
                Differentiation worker(context(), variable_, boundary, domain_, conditional_, real_valued_);
                auto result = worker.run(body);
                take(execution_.terms(contacts.size() + 1));
                contacts.push_back({take(relations::relation(
                    RelationOp::Equal, point_, boundary, context())), std::move(result)});
            } catch (const Unresolved &) {
                return std::nullopt;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                if (!conditional_) throw Unresolved{};
                take(execution_.terms(excluded.size() + 1));
                excluded.push_back(distance);
            }
        }

        // Freeze selectors only on their open cells. Each contact uses the
        // original function's difference quotient, not a branch extension.
        const auto open_truth = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::query(open_guard, Property::Truth, context()));
        }();
        std::optional<Result> result;
        if (open_truth.verdict() != Verdict::Disproven || !open_truth.conditions().empty()) {
            const auto local = take(detail::fresh_variable("__derivative_branch",
                {&body, &point_}, execution_));
            const auto replacement = take(rule(variable_, local, context()));
            std::vector<Expression> children;
            take(execution_.terms(body.child_count()));
            children.reserve(body.child_count());
            for (std::size_t i = 0; i < body.child_count(); ++i)
                children.push_back(i % 2 ? at(take(body.child(i))) :
                    take(substitute(take(body.child(i)), replacement, context())));
            const auto fixed = take(detail::rebuild_structure(body, detail::Children(std::move(children)), execution_));
            {
                detail::AssumptionScope scope(context(), conditions_);
                detail::AssumptionScope selected(context(), open);
                Differentiation worker(context(), local, point_, domain_, conditional_, real_valued_);
                result = worker.run(fixed);
            }
            if (open_truth.verdict() == Verdict::Proven && open_truth.conditions().empty())
                for (const auto &condition : result->conditions()) assume(condition);
            else project(result->conditions(), open_guard);
        }
        for (const auto &distance : excluded) assume(distance, Property::Nonzero);
        if (contacts.empty()) {
            if (!result) throw Failure{ErrorCode::Domain, "piecewise derivative does not exist"};
            return result->expression();
        }
        std::vector<Expression> values;
        take(execution_.terms(contacts.size() * 2 + (result ? 1 : 0)));
        for (const auto &contact : contacts) {
            project(contact.derivative.conditions(), contact.guard);
            values.push_back(contact.derivative.expression());
            values.push_back(contact.guard);
        }
        if (result) values.push_back(result->expression());
        return take(detail::make_compound(Kind::Piecewise,
            detail::Children(std::move(values)), 0, 0, 0, execution_));
    }

    Expression piecewise_derivative(const Expression &body) {
        bool fixed = true;
        for (std::size_t i = 1; i < body.child_count(); i += 2)
            if (take(detail::occurs_free(take(body.child(i)), variable_, execution_))) { fixed = false; break; }
        if (fixed) {
            const auto selected = take(detail::select_piecewise(body, execution_));
            if (selected) return diff(take(body.child(*selected)));
            std::vector<semantics::Condition> path;
            auto guard = take(relations::relation(RelationOp::Equal, zero_, zero_, context()));
            const auto branch = [&](const Expression &value, const Expression &selected_guard,
                                    const std::vector<semantics::Condition> &premises) {
                const auto result = [&] {
                    detail::AssumptionScope declared(context(), conditions_);
                    detail::AssumptionScope selected(context(), premises);
                    semantics::detail::ScopedFacts facts(context());
                    Differentiation worker(context(), variable_, point_, domain_, conditional_, real_valued_);
                    return worker.run(value);
                }();
                project(result.conditions(), selected_guard);
                return result.expression();
            };
            std::vector<Expression> values;
            for (std::size_t i = 0; i + 1 < body.child_count(); i += 2) {
                take(execution_.step());
                const auto test = take(body.child(i + 1));
                Differentiation predicate(context(), variable_, point_, domain_, conditional_, real_valued_);
                const auto truth = [&] {
                    detail::AssumptionScope declared(context(), conditions_);
                    detail::AssumptionScope selected(context(), path);
                    semantics::detail::ScopedFacts facts(context());
                    predicate.require(test, Property::Defined);
                    return predicate.proof(test, Property::Truth);
                }();
                project(predicate.conditions_, guard);
                if (truth != Verdict::Disproven) {
                    path.push_back({test, Property::Truth});
                    const auto selected_guard = take(relations::logical_and(guard, test, context()));
                    auto value = branch(take(body.child(i)), selected_guard, path);
                    path.pop_back();
                    if (truth == Verdict::Proven) {
                        if (values.empty()) return value;
                        values.push_back(std::move(value));
                        return take(detail::rebuild_structure(body, detail::Children(std::move(values)), execution_));
                    }
                    if (values.empty()) {
                        take(execution_.terms(body.child_count()));
                        values.reserve(body.child_count());
                    }
                    values.push_back(std::move(value));
                    values.push_back(test);
                }
                path.push_back({test, Property::Truth, false});
                guard = take(relations::logical_and(guard, take(relations::logical_not(test, context())), context()));
            }
            if (body.child_count() % 2) {
                auto value = branch(take(body.child(body.child_count() - 1)), guard, path);
                if (values.empty()) return value;
                values.push_back(std::move(value));
            }
            if (values.empty()) throw Unresolved{};
            return take(detail::rebuild_structure(body, detail::Children(std::move(values)), execution_));
        }
        if (auto result = piecewise_structure(body)) return std::move(*result);
        return difference_quotient(body);
    }

    Expression difference_quotient(const Expression &body) {
        const auto shape = body.shape();
        if (domain_ != BindingDomain::Real || (shape && shape->kind != ShapeKind::Scalar)) throw Unresolved{};
        const auto value = at(body);
        require(value, Property::Finite);
        const auto local = [&] {
            if (!take(detail::occurs_free(point_, variable_, execution_))) return variable_;
            detail::AssumptionScope scope(context(), conditions_);
            return take(detail::fresh_variable(variable_.symbol_name(), {&body, &point_}, execution_));
        }();
        const auto replaced = same_structure(local, variable_) ? body :
            take(substitute(body, take(rule(variable_, local, context())), context()));
        auto numerator = take(detail::make_compound(Kind::Subtract, {replaced, value}, 0, 0, 0, execution_));
        auto denominator = take(detail::make_compound(Kind::Subtract, {local, point_}, 0, 0, 0, execution_));
        auto quotient = take(detail::make_compound(Kind::Divide,
            {std::move(numerator), std::move(denominator)}, 0, 0, 0, execution_));
        auto input = take(lmcas::limit(std::move(quotient),
            {local, point_, BindingDomain::Real, LimitDirection::Both}, context()));
        auto limit = take(calculus::limit(std::move(input), context()));
        const auto *result = std::get_if<Result>(&limit);
        if (!result) throw Failure{ErrorCode::Domain, "derivative does not exist"};
        if (result->kind() == ResultKind::Unevaluated ||
            (result->kind() == ResultKind::Conditional && !conditional_)) throw Unresolved{};
        for (const auto &condition : result->conditions()) assume(condition);
        require(result->expression(), Property::Finite);
        return result->expression();
    }

    void local_require(const Expression &value, Property property) {
        const auto verdict = proof(value, property);
        if (verdict == Verdict::Proven) return;
        if (conditional_ && verdict == Verdict::Undetermined) assume(value, property);
        else throw Unresolved{};
    }

    void continuous(const Expression &value) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.kind() == Kind::Primitive) {
            const auto argument = take(value.child(1));
            continuous(argument);
            primitive_continuous(value, at(argument));
            return;
        }
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            local_require(value, Property::Finite);
            return;
        }
        if (value.precision() != 0) throw Unresolved{};
        if (value.kind() == Kind::Symbol) return;
        if (value.kind() == Kind::Negate) {
            continuous(take(value.child(0)));
            return;
        }
        if (value.kind() == Kind::Complex && domain_ == BindingDomain::Real) {
            const auto real = take(value.child(0)), imaginary = take(value.child(1));
            if (!real_path(real) || !real_path(imaginary)) throw Unresolved{};
            continuous(real);
            continuous(imaginary);
            return;
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract ||
            value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
            continuous(take(value.child(0)));
            continuous(take(value.child(1)));
            if (value.kind() == Kind::Divide) local_require(at(take(value.child(1))), Property::Nonzero);
            return;
        }
        if (value.kind() == Kind::Power) {
            const auto base = take(value.child(0)), exponent = take(value.child(1));
            continuous(base);
            continuous(exponent);
            const auto properties = exponent.number_properties();
            if (properties && properties->integer && exponent.precision() == 0) {
                if (properties->zero || properties->signbit) local_require(at(base), Property::Nonzero);
            } else {
                local_require(at(base), Property::PrincipalLogInterior);
            }
            return;
        }
        if (value.kind() == Kind::Call && value.function() && value.child_count() == 1) {
            const auto argument = take(value.child(0));
            switch (*value.function()) {
            case Function::Sin: case Function::Cos: case Function::Exp: case Function::Expm1:
            case Function::Sinh: case Function::Cosh: case Function::Erf: case Function::Erfc:
                continuous(argument);
                return;
            case Function::Ln: case Function::Log10: case Function::Sqrt:
                continuous(argument);
                if (real_path(argument)) local_require(at(argument), Property::Positive);
                else local_require(at(argument), Property::PrincipalLogInterior);
                return;
            case Function::Abs: case Function::Conjugate: case Function::RealPart: case Function::ImagPart:
                if (domain_ != BindingDomain::Real) throw Unresolved{};
                continuous(argument);
                return;
            default: break;
            }
        }
        if (domain_ == BindingDomain::Real) {
            detail::AssumptionScope scope(context(), conditions_);
            const auto result = take(calculus::continuity_at(value, variable_, point_, context()));
            if (result && *result == Continuity::Continuous) return;
        }
        throw Unresolved{};
    }

    void primitive_continuous(const Expression &value, const Expression &point) {
        const auto *bound = detail::binding_variable(value);
        const auto body = take(value.child(0));
        if ((!same_structure(*bound, variable_) &&
             take(detail::occurs_free(body, variable_, execution_))) || value.precision() != 0)
            throw Unresolved{};
        const auto domain = value.binding_scope()->domain;
        if (domain == BindingDomain::Real && domain_ != BindingDomain::Real) throw Unresolved{};
        local_require(point, domain == BindingDomain::Real ? Property::Real : Property::Finite);
        const auto local = take(detail::fresh_variable(bound->symbol_name(), {&value, &point, &variable_}, execution_));
        const auto integrand = take(substitute(body, take(rule(*bound, local, context())), context()));
        Differentiation proof(context(), local, point, domain, conditional_, real_valued_);
        {
            detail::AssumptionScope scope(context(), conditions_);
            proof.continuous(integrand);
        }
        for (const auto &condition : proof.conditions_) {
            take(execution_.terms(conditions_.size() + 1));
            conditions_.push_back(condition);
        }
    }

    Expression primitive_derivative(const Expression &value) {
        const auto argument = take(value.child(1)), point = at(argument);
        primitive_continuous(value, point);
        // Local continuity certifies a finite image, including nested primitives
        // whose global definedness deliberately remains unknown.
        const auto image = simplified(take(substitute(take(value.child(0)),
            take(rule(*detail::binding_variable(value), point, context())), context())));
        return arithmetic(Kind::Multiply, image, diff(argument));
    }

    Expression diff(const Expression &value) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.kind() == Kind::Piecewise) return piecewise_derivative(value);
        if (value.quantity()) {
            auto coefficient = diff(take(value.child(0)));
            return take(detail::rebuild_structure(value, {std::move(coefficient)}, execution_));
        }
        if (value.kind() == Kind::Vector || value.kind() == Kind::Matrix || value.kind() == Kind::Tensor) {
            std::vector<Expression> children;
            children.reserve(value.child_count());
            for (std::size_t i = 0; i < value.child_count(); ++i) children.push_back(diff(take(value.child(i))));
            return take(detail::rebuild_structure(value, std::move(children), execution_));
        }
        if (value.kind() == Kind::Primitive) return primitive_derivative(value);
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            require(value, Property::Finite);
            return zero_;
        }
        if (value.precision() != 0) throw Unresolved{};
        if (value.kind() == Kind::Symbol) return one_;
        if (value.kind() == Kind::Negate) return negative(diff(take(value.child(0))));
        if (value.kind() == Kind::Complex) {
            const auto real = take(value.child(0)), imaginary = take(value.child(1));
            if (domain_ == BindingDomain::Complex) {
                detail::AssumptionScope scope(context(), variable_, domain_);
                for (const auto &part : {real, imaginary}) {
                    const auto result = take(semantics::query(part, Property::Real, context()));
                    if (result.verdict() != Verdict::Proven || !result.conditions().empty()) throw Unresolved{};
                }
            }
            return take(complex(diff(real), diff(imaginary), context()));
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract)
            return arithmetic(value.kind(), diff(take(value.child(0))), diff(take(value.child(1))));
        if (value.kind() == Kind::Multiply) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            if (auto result = absolute_product(left, right)) return std::move(*result);
            if (auto result = absolute_product(right, left)) return std::move(*result);
            return arithmetic(Kind::Add, arithmetic(Kind::Multiply, diff(left), at(right)),
                arithmetic(Kind::Multiply, at(left), diff(right)));
        }
        if (value.kind() == Kind::Divide) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            const auto denominator = at(right);
            require(denominator, Property::Nonzero);
            return arithmetic(Kind::Divide,
                arithmetic(Kind::Subtract, arithmetic(Kind::Multiply, diff(left), denominator),
                    arithmetic(Kind::Multiply, at(left), diff(right))),
                arithmetic(Kind::Multiply, denominator, denominator));
        }
        if (value.kind() == Kind::Power)
            return power_derivative(take(value.child(0)), take(value.child(1)));
        if (domain_ == BindingDomain::Real && value.symbolic_function() &&
            value.child_count() == 1 && value.shape() == Shape{}) {
            const auto argument = take(value.child(0));
            const auto change = diff(argument), point = at(argument);
            if (!real_valued_ && !real_path(argument)) throw Unresolved{};
            require(point, Property::Real);
            require(change, Property::Real);
            require(at(value), Property::Real);
            const auto body = take(apply(*value.symbolic_function(), {variable_}, context()));
            const auto slope = take(derivative(body, {variable_, point, domain_}, context()));
            // A finite real value of this binder asserts differentiability
            // at the argument, not on a guessed interval around it.
            require(slope, Property::Real);
            return arithmetic(Kind::Multiply, slope, change);
        }
        if (value.kind() == Kind::Call && value.function()) {
            if (value.child_count() != 1) return binary_function(value);
            const auto argument = take(value.child(0));
            if (*value.function() == Function::Ln && argument.function() == Function::Abs &&
                domain_ == BindingDomain::Real) {
                const auto inner = take(argument.child(0));
                const auto change = diff(inner), point = at(inner);
                require(point, Property::Nonzero);
                return function(Function::RealPart, arithmetic(Kind::Divide, change, point));
            }
            if (*value.function() == Function::Sign) {
                if (!real_path(argument)) throw Unresolved{};
                const auto point = at(argument);
                if (zero(point)) {
                    detail::AssumptionScope scope(context(), conditions_);
                    const auto continuity = take(calculus::continuity_at(value, variable_, point_, context()));
                    // Continuity gives a locally constant real sign-valued image.
                    if (continuity && *continuity == Continuity::Continuous) return zero_;
                    if (continuity) throw Failure{ErrorCode::Domain, "derivative is outside its domain"};
                    throw Unresolved{};
                }
                require(point, Property::Nonzero);
                continuous(argument);
                return zero_;
            }
            const auto change = diff(argument), point = at(argument);
            switch (*value.function()) {
            case Function::Sin: return arithmetic(Kind::Multiply, function(Function::Cos, point), change);
            case Function::Cos: return negative(arithmetic(Kind::Multiply, function(Function::Sin, point), change));
            case Function::Exp: return arithmetic(Kind::Multiply, function(Function::Exp, point), change);
            case Function::Expm1: return arithmetic(Kind::Multiply, function(Function::Exp, point), change);
            case Function::Sinh: return arithmetic(Kind::Multiply, function(Function::Cosh, point), change);
            case Function::Cosh: return arithmetic(Kind::Multiply, function(Function::Sinh, point), change);
            case Function::Erf:
            case Function::Erfc: {
                const auto numerator = arithmetic(Kind::Multiply, take(integer(2, context())),
                    arithmetic(Kind::Multiply, function(Function::Exp,
                        negative(arithmetic(Kind::Multiply, point, point))), change));
                auto result = arithmetic(Kind::Divide, numerator,
                    function(Function::Sqrt, function(Function::Acos, take(integer(-1, context())))));
                return *value.function() == Function::Erfc ? negative(std::move(result)) : result;
            }
            case Function::Si:
                if (zero(point)) return change;
                require(point, Property::Nonzero);
                return arithmetic(Kind::Divide,
                    arithmetic(Kind::Multiply, function(Function::Sin, point), change), point);
            case Function::Ei:
            case Function::Ci:
                logarithmic_region(argument, point, *value.function() == Function::Ei);
                return arithmetic(Kind::Divide, arithmetic(Kind::Multiply,
                    function(*value.function() == Function::Ei ? Function::Exp : Function::Cos, point), change), point);
            case Function::Li: {
                if (real_path(argument)) positive_region(point);
                else logarithmic_region(argument, point, false);
                const auto logarithm = function(Function::Ln, point);
                if (real_path(argument)) require(logarithm, Property::Nonzero);
                else logarithmic_region(argument, logarithm, false);
                return arithmetic(Kind::Divide, change, logarithm);
            }
            case Function::Gamma:
            case Function::LogGamma: {
                positive_region(point);
                auto result = arithmetic(Kind::Multiply, function(Function::Digamma, point), change);
                if (*value.function() == Function::Gamma)
                    result = arithmetic(Kind::Multiply, function(Function::Gamma, point), result);
                return result;
            }
            case Function::LambertW:
            case Function::LambertWMinusOne: {
                const auto target = *value.function();
                if (target == Function::LambertW && zero(point)) return change;
                const auto shifted = arithmetic(Kind::Add, point, function(Function::Exp, negative(one_)));
                if (real_path(argument)) {
                    positive_region(shifted);
                    if (target == Function::LambertWMinusOne) positive_region(negative(point));
                } else {
                    if (target == Function::LambertWMinusOne) throw Unresolved{};
                    logarithmic_region(argument, shifted, false);
                }
                const auto w = function(target, point);
                return arithmetic(Kind::Divide,
                    arithmetic(Kind::Multiply, function(Function::Exp, negative(w)), change),
                    arithmetic(Kind::Add, one_, w));
            }
            case Function::EllipticE:
            case Function::EllipticK: {
                const bool first = *value.function() == Function::EllipticK;
                if (zero(point)) {
                    const auto pi = function(Function::Acos, negative(one_));
                    return arithmetic(Kind::Multiply, change,
                        arithmetic(Kind::Divide, pi, take(integer(first ? 8 : -8, context()))));
                }
                const auto complement = arithmetic(Kind::Subtract, one_, point);
                if (real_valued_) require(complement, Property::Positive);
                else logarithmic_region(argument, complement, false);
                require(point, Property::Nonzero);
                auto denominator = arithmetic(Kind::Multiply, take(integer(2, context())), point);
                auto k = function(Function::EllipticK, point);
                if (first) {
                    k = arithmetic(Kind::Multiply, complement, k);
                    denominator = arithmetic(Kind::Multiply, denominator, complement);
                }
                const auto numerator = arithmetic(Kind::Subtract, function(Function::EllipticE, point), k);
                return arithmetic(Kind::Multiply, change, arithmetic(Kind::Divide, numerator, denominator));
            }
            case Function::Zeta:
            case Function::Digamma:
            case Function::Max:
            case Function::Min:
            case Function::Sign:
            case Function::Floor:
            case Function::Ceil:
            case Function::Round:
            case Function::Beta:
            case Function::Atan2:
            case Function::Remainder:
            case Function::Log: throw Unresolved{};
            case Function::Tan:
            case Function::Cot:
            case Function::Sec:
            case Function::Csc:
            case Function::Tanh: {
                const auto target = *value.function();
                const bool sine = target == Function::Cot || target == Function::Csc;
                const auto denominator = function(target == Function::Tanh ? Function::Cosh :
                    sine ? Function::Sin : Function::Cos, point);
                require(denominator, Property::Nonzero);
                auto numerator = change;
                if (target == Function::Sec)
                    numerator = arithmetic(Kind::Multiply, numerator, function(Function::Sin, point));
                else if (target == Function::Csc)
                    numerator = arithmetic(Kind::Multiply, numerator, function(Function::Cos, point));
                if (sine) numerator = negative(std::move(numerator));
                return arithmetic(Kind::Divide, std::move(numerator),
                    arithmetic(Kind::Multiply, denominator, denominator));
            }
            case Function::Asinh:
            case Function::Acosh:
            case Function::Atanh: return inverse_hyperbolic(*value.function(), argument, point, change);
            case Function::Log1p: {
                const auto shifted = arithmetic(Kind::Add, one_, point);
                logarithmic_region(argument, shifted);
                return arithmetic(Kind::Divide, change, shifted);
            }
            case Function::Abs: return absolute(argument, point, change);
            case Function::RealPart:
            case Function::ImagPart:
            case Function::Conjugate:
            case Function::Arg: {
                const auto target = *value.function();
                if (target == Function::Arg) logarithmic_region(argument, point, false);
                if (zero(change)) return zero_;
                if (domain_ == BindingDomain::Complex) {
                    if (proof(change, Property::Nonzero) == Verdict::Proven)
                        throw Failure{ErrorCode::Domain, "complex projection has no complex derivative here"};
                    throw Unresolved{};
                }
                return target == Function::Arg ?
                    function(Function::ImagPart, arithmetic(Kind::Divide, change, point)) :
                    function(target, change);
            }
            case Function::Asin:
            case Function::Acos:
            case Function::Atan: return inverse_circular(*value.function(), argument, point, change);
            case Function::Ln:
                logarithmic_region(argument, point);
                return arithmetic(Kind::Divide, change, point);
            case Function::Log10:
                logarithmic_region(argument, point);
                return arithmetic(Kind::Divide, change,
                    arithmetic(Kind::Multiply, point, function(Function::Ln, take(integer(10, context())))));
            case Function::Sqrt:
                if (zero(point)) {
                    if (domain_ == BindingDomain::Real) throw RadicalBoundary{};
                    throw Unresolved{};
                }
                logarithmic_region(argument, point);
                return arithmetic(Kind::Divide, change,
                    arithmetic(Kind::Multiply, take(integer(2, context())), function(Function::Sqrt, point)));
            }
        }
        throw Unresolved{};
    }

    Execution execution_;
    const Expression &variable_;
    Expression point_;
    BindingDomain domain_;
    Rule replacement_;
    Expression zero_, one_;
    bool conditional_;
    bool real_valued_;
    std::vector<semantics::Condition> conditions_;
};

Outcome<Result> differentiate_input(Expression input, Context &context, bool conditional,
                                  bool real_valued = false) {
    return detail::guarded([&]() -> Outcome<Result> {
        try {
            Execution execution(context);
            take(detail::measure(input, execution));
            if (input.kind() != Kind::Derivative)
                return Failure{ErrorCode::InvalidArgument, "differentiation requires a Derivative expression"};
            if (real_valued && input.binding_scope()->domain != BindingDomain::Real)
                return Failure{ErrorCode::InvalidArgument, "real differentiation requires a real coordinate"};
            const auto *variable = detail::binding_variable(input);
            Recursion recursion(execution);
            if (!recursion) return recursion.error();
            return Differentiation(context, *variable, take(input.child(1)),
                input.binding_scope()->domain, conditional, real_valued).run(take(input.child(0)));
        } catch (const Unresolved &) {
            return Access::result(ResultKind::Unevaluated, std::move(input), {});
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<Result> differentiate_value(Expression value, Expression variable, Context &context, bool conditional) {
    if (!variable || variable.kind() != Kind::Symbol)
        return Failure{ErrorCode::InvalidArgument, "differentiation variable must be a symbol"};
    auto real = semantics::query(variable, Property::Real, context);
    if (!real) return real.error();
    const auto domain = real.value().verdict() == Verdict::Proven && real.value().conditions().empty() ?
        BindingDomain::Real : BindingDomain::Complex;
    auto input = derivative(std::move(value), {variable, variable, domain}, context);
    if (!input) return input.error();
    return differentiate_input(std::move(input).value(), context, conditional);
}
} // namespace

Outcome<Result> differentiate(Expression input, Context &context) {
    return differentiate_input(std::move(input), context, false);
}

Outcome<Result> differentiate(Expression value, Expression variable, Context &context) {
    return differentiate_value(std::move(value), std::move(variable), context, false);
}
} // namespace lmcas::calculus

namespace lmcas::detail {
Outcome<semantics::Result> differentiate_with_conditions(
    Expression derivative, Context &context) {
    return calculus::differentiate_input(std::move(derivative), context, true);
}

Outcome<semantics::Result> differentiate_real_with_conditions(
    Expression derivative, Context &context) {
    return calculus::differentiate_input(std::move(derivative), context, true, true);
}

Outcome<semantics::Result> differentiate_with_conditions(
    Expression value, Expression variable, Context &context) {
    return calculus::differentiate_value(std::move(value), std::move(variable), context, true);
}
} // namespace lmcas::detail
