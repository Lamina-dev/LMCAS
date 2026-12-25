#include <lmcas/calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/polynomial.hpp>

#include "core/expression_internal.hpp"
#include "differentiation_internal.hpp"
#include "limits/internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
#include "semantics/piecewise_internal.hpp"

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
enum class Mode { Direct, Conditional, RealValued };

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
    Differentiation(Context &context, DifferentiationPoint coordinate, Mode mode)
        : execution_(context), variable_(std::move(coordinate.variable)), point_(std::move(coordinate.at)),
          domain_(coordinate.domain), replacement_(take(rule(variable_, point_, context))),
          zero_(take(integer(0, context))), one_(take(integer(1, context))), mode_(mode) {}

    Result run(Expression body) {
        if (domain_ == BindingDomain::Real && mode_ == Mode::Direct && needs_conditions(body))
            mode_ = Mode::Conditional;
        require(point_, domain_ == BindingDomain::Real ? Property::Real : Property::Finite);
        // A bare f'(a) is already in formal derivative form.
        if (body.symbolic_function() && body.child_count() == 1 &&
            same_structure(take(body.child(0)), variable_)) throw Unresolved{};
        if (real_valued()) {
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
                if (!real_valued() && !real_path(body)) throw Unresolved{};
                return difference_quotient(body);
            }
        }();
        if (mode_ == Mode::Conditional) {
            detail::AssumptionScope scope(context(), conditions_);
            value = simplified(value);
        }
        if (real_valued() && !value.number_properties() &&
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
        if (real_valued()) {
            const auto source = at(body);
            const auto query = [&](const Expression &image) {
                detail::AssumptionScope scope(context(), conditions_);
                return take(semantics::query(image, Property::Real, context()));
            };
            // Whole-expression premises are output obligations, not facts for
            // constructing their own branch derivatives or normal forms.
            const auto source_real = query(source), value_real = query(value);
            const auto accept = [&](const Expression &image, const semantics::Proof &result) {
                if (result.verdict() == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "derivative is outside its domain"};
                for (const auto &condition : result.conditions()) assume(condition);
                if (result.verdict() == Verdict::Undetermined) assume(image, Property::Real);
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
    bool conditional() const { return mode_ != Mode::Direct; }
    bool real_valued() const { return mode_ == Mode::RealValued; }
    Expression simplified(const Expression &value) {
        const auto result = [&] {
            if (!real_valued()) return take(semantics::simplify(value, context()));
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::simplify(value, context()));
        }();
        // A reduced chain product can still contain a held inner primitive.
        return result.conditions().empty() ? result.expression() : value;
    }
    bool needs_conditions(const Expression &value) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.binding_scope()) return false;
        if (same_structure(variable_, point_) && (value.function() == Function::EllipticF ||
            value.function() == Function::EllipticEIncomplete || value.function() == Function::EllipticPi))
            return take(detail::occurs_free(value, variable_, execution_));
        if (value.symbolic_function())
            return value.child_count() == 1 && value.shape() == Shape{} &&
                take(detail::occurs_free(value, variable_, execution_));
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (needs_conditions(take(value.child(i)))) return true;
        return false;
    }
    Expression at(const Expression &value) {
        if (detail::ExpressionAccess::get(variable_) == detail::ExpressionAccess::get(point_))
            return real_valued() ? simplified(value) : value;
        return simplified(take(substitute(value, replacement_, context())));
    }
    Verdict proof(const Expression &value, Property property) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::query(value, property, context()));
        }();
        if (!result.conditions().empty() && !conditional()) return Verdict::Undetermined;
        for (const auto &condition : result.conditions()) assume(condition);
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
    void require(const Expression &value, Property property, bool retain = false) {
        const auto verdict = proof(value, property);
        if (verdict == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "derivative is outside its domain"};
        if (verdict == Verdict::Undetermined) {
            if (!conditional() && !retain) throw Unresolved{};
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
    bool real_germ(const Expression &argument) {
        if (real_valued() || real_path(argument)) return true;
        if (domain_ != BindingDomain::Real) return false;
        // A strict sign at the evaluation point also holds on an open real interval.
        for (auto sign : {Property::Positive, Property::Negative}) {
            if (proof(point_, sign) != Verdict::Proven) continue;
            detail::AssumptionScope coordinate(context(), variable_, domain_);
            const std::vector<semantics::Condition> interval{{variable_, sign}};
            detail::AssumptionScope region(context(), interval);
            return proof(argument, Property::Real) == Verdict::Proven;
        }
        return false;
    }
    void logarithmic_region(const Expression &argument, const Expression &value, bool real_axis = true) {
        if (real_valued() && real_axis) {
            require(value, Property::Positive);
            return;
        }
        require(value, Property::Nonzero);
        if (real_axis && real_path(argument)) return;
        const auto interior = proof(value, Property::PrincipalLogInterior);
        if (interior == Verdict::Proven) return;
        if (conditional() && interior == Verdict::Undetermined) assume(value, Property::PrincipalLogInterior);
        else throw Unresolved{};
    }
    Expression arithmetic(Kind kind, Expression left, Expression right) {
        const auto a = left.number_properties(), b = right.number_properties();
        if (mode_ == Mode::Conditional && left.shape() == Shape{} && right.shape() == Shape{} &&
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
        const bool deferred = mode_ == Mode::Conditional && argument.shape() == Shape{} &&
            !argument.quantity() && !argument.precision() && !argument.number_properties();
        auto value = take(apply(target, std::move(argument), context()));
        return deferred ? value : simplified(value);
    }
    Expression negative(Expression value) {
        if (mode_ == Mode::Conditional && value.shape() == Shape{} &&
            !value.quantity() && !value.precision() && !value.number_properties())
            return take(detail::make_compound(Kind::Negate,
                detail::Children(std::move(value)), 0, 0, 0, execution_));
        return take(negate(std::move(value), context()));
    }

    bool same_operand(const Expression &left, const Expression &right) {
        return structural_hash(left) == structural_hash(right) &&
            take(detail::structural_equal(left, right, execution_));
    }

    Expression circular_radicand(const Expression &argument, const Expression &point) {
        if (real_valued() && (argument.function() == Function::Sin ||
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
        case Function::Log: {
            require(point, Property::Positive);
            const auto base = take(value.child(1));
            require(at(base), Property::Positive);
            require(arithmetic(Kind::Subtract, at(base), one_), Property::Nonzero);
            break;
        }
        default: break;
        }
    }

    Expression bessel_derivative(const Expression &value, const Expression *factor = nullptr) {
        const auto order = take(value.child(0)), argument = take(value.child(1));
        if (take(detail::occurs_free(order, variable_, execution_))) throw Unresolved{};
        require(order, Property::Integer, true);
        const auto point = at(argument), change = diff(argument);
        const auto coefficient = factor ? at(*factor) : one_;
        const auto df = factor ? diff(*factor) : zero_;
        detail::AssumptionScope scope(context(), conditions_);
        const auto scaled = factor ? arithmetic(Kind::Multiply, coefficient, change) : change;
        const auto shifted = [&](Kind direction) {
            return take(apply(Function::BesselJ, {arithmetic(direction, order, one_), point}, context()));
        };
        // DLMF 10.6.1-2. Collect the product rule before introducing any
        // division by the argument, so the recurrence also holds at zero.
        if (factor && proof(order, Property::Nonzero) == Verdict::Proven) {
            const auto left = arithmetic(Kind::Multiply, point, df);
            const auto right = arithmetic(Kind::Multiply, order, scaled);
            if (same_operand(left, right))
                return arithmetic(Kind::Multiply, scaled, shifted(Kind::Subtract));
            if (same_operand(left, negative(right)))
                return negative(arithmetic(Kind::Multiply, scaled, shifted(Kind::Add)));
        }
        const auto upper = shifted(Kind::Add);
        const auto slope = zero(order) ? negative(upper) :
            arithmetic(Kind::Divide, arithmetic(Kind::Subtract, shifted(Kind::Subtract), upper),
                take(integer(2, context())));
        auto result = arithmetic(Kind::Multiply, scaled, slope);
        if (!factor) return result;
        return arithmetic(Kind::Add, arithmetic(Kind::Multiply, df, at(value)), std::move(result));
    }

    Expression jacobi_derivative(const Expression &value) {
        const auto degree = take(value.child(0));
        if (take(detail::occurs_free(degree, variable_, execution_))) throw Unresolved{};
        if (zero(degree)) {
            require(at(value), Property::Finite, true);
            return zero_;
        }
        require(degree, Property::PositiveInteger, true);
        const auto alpha = take(value.child(1)), beta = take(value.child(2)), argument = take(value.child(3));
        const auto da = diff(alpha), db = diff(beta), dx = diff(argument);
        const auto a = at(alpha), b = at(beta), x = at(argument);
        const auto two = take(integer(2, context()));
        const auto shifted = [&](const Expression &j) {
            return take(apply(Function::JacobiP, {arithmetic(Kind::Subtract, degree, j),
                arithmetic(Kind::Add, a, j), arithmetic(Kind::Add, b, j), x}, context()));
        };
        detail::AssumptionScope scope(context(), conditions_);
        const bool vary_a = !zero(da), vary_b = !zero(db);
        auto result = zero_;
        if (!zero(dx)) {
            const auto scale = arithmetic(Kind::Add, arithmetic(Kind::Add, degree, one_),
                arithmetic(Kind::Add, a, b));
            result = arithmetic(Kind::Multiply, arithmetic(Kind::Divide,
                arithmetic(Kind::Multiply, dx, scale), two), shifted(one_));
        }
        if (!vary_a && !vary_b) return result;

        // P_n is [t^n] (1+(x+1)t/2)^(n+a) (1+(x-1)t/2)^(n+b).
        // Differentiating the powers gives log series with no parameter poles.
        const auto *number = detail::number(degree);
        if (!number || degree.precision()) throw Unresolved{};
        const auto count = take(number->to_u64(execution_));
        if (count > execution_.limits().max_expansion_terms)
            throw Failure{ErrorCode::ResourceLimit, "Jacobi derivative exceeds term budget"};
        const auto plus = vary_a ? arithmetic(Kind::Divide, arithmetic(Kind::Add, x, one_), two) : zero_;
        const auto minus = vary_b ? arithmetic(Kind::Divide, arithmetic(Kind::Subtract, x, one_), two) : zero_;
        for (std::uint64_t i = 1; i <= count; ++i) {
            take(execution_.step());
            const auto j = take(integer(static_cast<std::int64_t>(i), context()));
            const auto left = vary_a ? arithmetic(Kind::Multiply, da, arithmetic(Kind::Power, plus, j)) : zero_;
            const auto right = vary_b ? arithmetic(Kind::Multiply, db, arithmetic(Kind::Power, minus, j)) : zero_;
            const auto coefficient = arithmetic(Kind::Divide, arithmetic(Kind::Add, left, right), j);
            result = arithmetic(i % 2 ? Kind::Add : Kind::Subtract, result,
                arithmetic(Kind::Multiply, coefficient, i == count ? one_ : shifted(j)));
        }
        return result;
    }

    void real_elliptic_argument(const Expression &argument) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (real_germ(argument)) return;
        // An amplitude can be real on a radical chart without being real on
        // the entire axis. Retain the open chart in the derivative's domain.
        const auto target = argument.function();
        if (target == Function::Sqrt || target == Function::Atan ||
            target == Function::Asin || target == Function::Acos) {
            const auto inner = take(argument.child(0));
            real_elliptic_argument(inner);
            if (target == Function::Sqrt) require(at(inner), Property::Positive, true);
            if (target == Function::Asin || target == Function::Acos)
                require(circular_radicand(inner, at(inner)), Property::Positive, true);
            return;
        }
        const auto kind = argument.kind();
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply &&
            kind != Kind::Divide && kind != Kind::Negate) throw Unresolved{};
        for (std::size_t i = 0; i < argument.child_count(); ++i)
            real_elliptic_argument(take(argument.child(i)));
        if (kind == Kind::Divide) require(at(take(argument.child(1))), Property::Nonzero, true);
    }

    void elliptic_domain(const Expression &value) {
        if (domain_ != BindingDomain::Real) throw Unresolved{};
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            const auto argument = take(value.child(i));
            if (take(detail::occurs_free(argument, variable_, execution_)))
                real_elliptic_argument(argument);
        }
        // Endpoint positivity alone does not rule out a pole earlier on the path.
        require(at(value), Property::Finite, true);
    }

    Expression elliptic_derivative(const Expression &value) {
        elliptic_domain(value);
        const auto target = *value.function();
        const bool third = target == Function::EllipticPi;
        const auto amplitude = take(value.child(third ? 1 : 0)), parameter = take(value.child(third ? 2 : 1));
        const auto characteristic = third ? take(value.child(0)) : zero_;
        const auto dphi = diff(amplitude), dm = diff(parameter), dn = third ? diff(characteristic) : zero_;
        const auto phi = at(amplitude), m = at(parameter), n = third ? at(characteristic) : zero_;
        if (zero(phi)) return dphi;
        const auto add = [&](const Expression &a, const Expression &b) { return arithmetic(Kind::Add, a, b); };
        const auto sub = [&](const Expression &a, const Expression &b) { return arithmetic(Kind::Subtract, a, b); };
        const auto mul = [&](const Expression &a, const Expression &b) { return arithmetic(Kind::Multiply, a, b); };
        const auto div = [&](const Expression &a, const Expression &b) { return arithmetic(Kind::Divide, a, b); };
        const auto two = take(integer(2, context()));
        const auto sine = function(Function::Sin, phi);
        const auto square = arithmetic(Kind::Power, sine, two);
        const auto radicand = sub(one_, mul(m, square));
        const auto root = function(Function::Sqrt, radicand);
        const auto pole = third && n.number_properties() && n.number_properties()->signbit ?
            add(one_, mul(negative(n), square)) : third ? sub(one_, mul(n, square)) : one_;
        auto result = zero(dphi) ? zero_ : target == Function::EllipticEIncomplete ?
            mul(dphi, root) : div(dphi, third ? mul(pole, root) : root);
        const bool vary_m = !zero(dm), vary_n = third && !zero(dn);
        if (!vary_m && !vary_n) return result;

        const auto first = [&] { return take(apply(Function::EllipticF, {phi, m}, context())); };
        const auto second = [&] { return take(apply(Function::EllipticEIncomplete, {phi, m}, context())); };
        const auto diagonal = [&] { return take(apply(Function::EllipticPi, {m, phi, m}, context())); };
        const auto boundary = [&] { return mul(sine, function(Function::Cos, phi)); };
        const auto moment = [&] { return div(sub(phi, boundary()), two); };
        if (!third) {
            const bool f = target == Function::EllipticF;
            if (zero(m)) return add(result, mul(f ? dm : negative(dm), div(moment(), two)));
            local_require(m, Property::Nonzero);
            const auto numerator = f ? sub(diagonal(), first()) : sub(second(), first());
            return add(result, mul(dm, div(numerator, mul(two, m))));
        }

        const auto gap = sub(m, n);
        const auto pi = at(value);
        if (zero(gap)) {
            // At n=m the two partial integrands coincide up to a factor of two.
            const auto slope = [&] {
                if (zero(m)) return moment();
                const auto offset = sub(m, one_);
                if (zero(offset))
                    return div(sub(div(boundary(), mul(mul(radicand, radicand), root)), pi),
                        take(integer(4, context())));
                local_require(m, Property::Nonzero);
                local_require(offset, Property::Nonzero);
                const auto correction = div(mul(m, boundary()), mul(radicand, root));
                return div(add(sub(first(), mul(add(one_, m), pi)), correction),
                    mul(take(integer(3, context())), mul(m, offset)));
            }();
            return add(result, mul(add(dn, div(dm, two)), slope));
        }
        local_require(gap, Property::Nonzero);
        if (vary_m) result = add(result, mul(dm, div(sub(diagonal(), pi), mul(two, gap))));
        if (!vary_n) return result;
        if (zero(n)) return add(result, mul(dn, div(sub(first(), second()), m)));
        const auto offset = sub(n, one_);
        if (zero(offset)) {
            const auto correction = div(mul(boundary(), root), mul(pole, pole));
            const auto numerator = add(sub(mul(m, first()), mul(add(one_, m), pi)), correction);
            return add(result, mul(dn, div(numerator, mul(take(integer(3, context())), sub(one_, m)))));
        }
        local_require(n, Property::Nonzero);
        local_require(offset, Property::Nonzero);
        const auto nn = mul(n, n);
        const auto correction = div(mul(nn, mul(boundary(), root)), pole);
        const auto numerator = add(add(mul(n, second()), mul(gap, first())),
            sub(mul(sub(nn, m), pi), correction));
        return add(result, mul(dn, div(numerator, mul(mul(two, n), mul(offset, gap)))));
    }

    Expression binary_function(const Expression &value) {
        if (*value.function() != Function::Atan2 && *value.function() != Function::Log &&
            *value.function() != Function::Beta) throw Unresolved{};
        const auto left = take(value.child(0)), right = take(value.child(1));
        if (*value.function() == Function::Atan2 && !real_valued() && (!real_path(left) || !real_path(right)))
            throw Unresolved{};
        if (*value.function() == Function::Log && !real_valued() &&
            take(detail::occurs_free(right, variable_, execution_)) && !real_path(right))
            throw Unresolved{};
        const bool same = same_operand(left, right);
        const auto a = at(left), b = same ? a : at(right);
        const auto premises = conditions_.size();
        const auto da = diff(left), db = same && premises == conditions_.size() ? da : diff(right);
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
                    if (conditional() && verdict == Verdict::Undetermined) assume(smooth, Property::Truth);
                    else throw Unresolved{};
                }
            }
            return arithmetic(Kind::Divide, arithmetic(Kind::Subtract,
                arithmetic(Kind::Multiply, b, da), arithmetic(Kind::Multiply, a, db)), denominator);
        }
        case Function::Log: {
            local_require(b, Property::Positive);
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
            local_require(a, Property::Positive);
            local_require(b, Property::Positive);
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
                Differentiation search(context(), {variable_, variable_, domain_}, Mode::Direct);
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
        const auto *number = detail::number(exponent);
        const bool same = !number && same_operand(base, exponent);
        const auto a = at(base), b = same ? a : at(exponent);
        const auto premises = conditions_.size();
        const auto da = diff(base);
        if (number && number->is_integer()) {
            if (number->is_zero() || number->is_negative()) require(a, Property::Nonzero);
            if (number->is_zero()) return zero_;
            if (take(number->compare(*detail::number(one_), execution_)) == 0) return da;
            return arithmetic(Kind::Multiply, arithmetic(Kind::Multiply, b,
                arithmetic(Kind::Power, a, arithmetic(Kind::Subtract, b, one_))), da);
        }
        const auto db = same && premises == conditions_.size() ? da : diff(exponent);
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
            if (real_valued()) require(point, Property::Real);
            else if (proof(point, Property::Real) != Verdict::Proven && !real_path(argument)) {
                const auto imaginary = take(complex(zero_, one_, context()));
                const auto product = arithmetic(Kind::Multiply, imaginary, point);
                logarithmic_region(argument, arithmetic(Kind::Add, one_, product));
                logarithmic_region(argument, arithmetic(Kind::Subtract, one_, product));
            }
            return arithmetic(Kind::Divide, change, denominator);
        }
        const auto radicand = circular_radicand(argument, point);
        if (real_valued()) {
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
            if (real_valued())
                require(arithmetic(Kind::Subtract, one_, square), Property::Positive);
            logarithmic_region(argument, plus);
            logarithmic_region(argument, minus);
            return arithmetic(Kind::Divide, change, arithmetic(Kind::Subtract, one_, square));
        }
        const auto radicand = arithmetic(Kind::Add, one_, square);
        if (zero(radicand)) throw Unresolved{};
        if (real_valued()) require(point, Property::Real);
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
        const auto at_boundary = [&](const Expression &boundary) {
            detail::AssumptionScope scope(context(), conditions_);
            return Differentiation(context(), {variable_, boundary, domain_}, mode_).run(body);
        };
        for (const auto &boundary : boundaries) {
            const auto distance = arithmetic(Kind::Subtract, point_, boundary);
            const auto result = [&] {
                detail::AssumptionScope scope(context(), conditions_);
                return take(semantics::query(distance, Property::Nonzero, context()));
            }();
            if (result.conditions().empty() && result.verdict() == Verdict::Disproven) {
                const auto contact = at_boundary(boundary);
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
                auto result = at_boundary(boundary);
                take(execution_.terms(contacts.size() + 1));
                contacts.push_back({take(relations::relation(
                    RelationOp::Equal, point_, boundary, context())), std::move(result)});
            } catch (const Unresolved &) {
                return std::nullopt;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                if (!conditional()) throw Unresolved{};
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
                result = Differentiation(context(), {local, point_, domain_}, mode_).run(fixed);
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
            const auto on_path = [&](auto operation) {
                detail::AssumptionScope declared(context(), conditions_);
                detail::AssumptionScope selected(context(), path);
                semantics::detail::ScopedFacts facts(context());
                return operation();
            };
            const auto branch = [&](const Expression &value, const Expression &selected_guard) {
                const auto result = on_path([&] {
                    return Differentiation(context(), {variable_, point_, domain_}, mode_).run(value);
                });
                project(result.conditions(), selected_guard);
                return result.expression();
            };
            std::vector<Expression> values;
            for (std::size_t i = 0; i + 1 < body.child_count(); i += 2) {
                take(execution_.step());
                const auto test = take(body.child(i + 1));
                Differentiation predicate(context(), {variable_, point_, domain_}, mode_);
                const auto truth = on_path([&] {
                    predicate.require(test, Property::Defined);
                    return predicate.proof(test, Property::Truth);
                });
                project(predicate.conditions_, guard);
                if (truth != Verdict::Disproven) {
                    path.push_back({test, Property::Truth});
                    const auto selected_guard = take(relations::logical_and(guard, test, context()));
                    auto value = branch(take(body.child(i)), selected_guard);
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
                auto value = branch(take(body.child(body.child_count() - 1)), guard);
                if (values.empty()) return value;
                values.push_back(std::move(value));
            }
            if (values.empty()) throw Unresolved{};
            return take(detail::rebuild_structure(body, detail::Children(std::move(values)), execution_));
        }
        if (auto result = piecewise_structure(body)) return std::move(*result);
        if (domain_ == BindingDomain::Real && body.shape() == Shape{} &&
            !take(detail::occurs_free(point_, variable_, execution_))) {
            const auto select = [&](LimitDirection side) {
                detail::AssumptionScope declared(context(), conditions_);
                detail::AssumptionScope local(context(), variable_, domain_);
                return take(detail::select_piecewise_near(body, {variable_, point_, domain_, side}, context()));
            };
            const auto left = select(LimitDirection::FromBelow);
            const auto right = select(LimitDirection::FromAbove);
            if (left && right) {
                const auto a = take(body.child(*left));
                if (*left == *right) return difference_quotient(a, at(body));
                const auto b = take(body.child(*right));
                if (auto slope = contact(body, a, b)) return std::move(*slope);
            }
        }
        return difference_quotient(body);
    }

    std::optional<Expression> contact(const Expression &body, const Expression &left, const Expression &right) {
        // Smooth extensions give the two jets. A singular extension instead
        // needs the original difference quotient, including its point value.
        const auto slope = [&](const Expression &branch) -> std::optional<Expression> {
            detail::AssumptionScope declared(context(), conditions_);
            try {
                const auto result = Differentiation(context(), {variable_, point_, domain_},
                    real_valued() ? Mode::RealValued : Mode::Direct).run(branch);
                if (result.conditions().empty()) return result.expression();
            } catch (const Unresolved &) {
                return std::nullopt;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
            return std::nullopt;
        };
        const auto a = slope(left);
        if (!a) return std::nullopt;
        const auto b = slope(right);
        if (!b) return std::nullopt;
        const auto value = at(body);
        require(value, Property::Finite);
        const auto match = [&](const Expression &x, const Expression &y) {
            if (same_operand(x, y)) return;
            const auto difference = arithmetic(Kind::Subtract, x, y);
            const auto unequal = proof(difference, Property::Nonzero);
            if (unequal == Verdict::Proven)
                throw Failure{ErrorCode::Domain, "piecewise derivative does not exist"};
            if (unequal == Verdict::Undetermined) {
                if (!conditional()) throw Unresolved{};
                assume(difference, Property::Zero);
            }
        };
        match(at(left), value);
        match(at(right), value);
        match(*a, *b);
        return *a;
    }

    Expression difference_quotient(const Expression &body) {
        return difference_quotient(body, at(body));
    }

    Expression difference_quotient(const Expression &body, const Expression &value) {
        const auto shape = body.shape();
        if (domain_ != BindingDomain::Real || (shape && shape->kind != ShapeKind::Scalar)) throw Unresolved{};
        require(value, Property::Finite);
        const auto local = [&] {
            if (!take(detail::occurs_free(point_, variable_, execution_))) return variable_;
            detail::AssumptionScope scope(context(), conditions_);
            return take(detail::fresh_variable(variable_.symbol_name(), {&body, &point_}, execution_));
        }();
        const auto replaced = same_structure(local, variable_) ? body :
            take(substitute(body, take(rule(variable_, local, context())), context()));
        auto numerator = same_structure(value, zero_) ? replaced :
            take(detail::make_compound(Kind::Subtract, {replaced, value}, 0, 0, 0, execution_));
        auto denominator = same_structure(point_, zero_) ? local :
            take(detail::make_compound(Kind::Subtract, {local, point_}, 0, 0, 0, execution_));
        auto quotient = take(detail::make_compound(Kind::Divide,
            {std::move(numerator), std::move(denominator)}, 0, 0, 0, execution_));
        auto input = take(lmcas::limit(std::move(quotient),
            {local, point_, BindingDomain::Real, LimitDirection::Both}, context()));
        auto limit = take(calculus::limit(std::move(input), context()));
        const auto *result = std::get_if<Result>(&limit);
        if (!result) throw Failure{ErrorCode::Domain, "derivative does not exist"};
        if (result->kind() == ResultKind::Unevaluated ||
            (result->kind() == ResultKind::Conditional && !conditional())) throw Unresolved{};
        for (const auto &condition : result->conditions()) assume(condition);
        require(result->expression(), Property::Finite);
        return result->expression();
    }

    void local_require(const Expression &value, Property property) {
        const auto verdict = proof(value, property);
        if (verdict == Verdict::Proven) return;
        if (conditional() && verdict == Verdict::Undetermined) assume(value, property);
        else throw Unresolved{};
    }

    void continuous(const Expression &value) {
        take(execution_.step());
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (value.kind() == Kind::Primitive) {
            const auto argument = take(value.child(1));
            continuous(argument);
            continuous_integrand(value, at(argument));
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
        if (value.function() == Function::EllipticF || value.function() == Function::EllipticEIncomplete ||
            value.function() == Function::EllipticPi) {
            elliptic_domain(value);
            for (std::size_t i = 0; i < value.child_count(); ++i) continuous(take(value.child(i)));
            return;
        }
        if (value.function() == Function::JacobiP) {
            const auto degree = take(value.child(0));
            if (take(detail::occurs_free(degree, variable_, execution_))) throw Unresolved{};
            require(degree, Property::Natural);
            for (std::size_t i = 1; i < value.child_count(); ++i) continuous(take(value.child(i)));
            return;
        }
        if (value.function() == Function::BesselJ) {
            const auto order = take(value.child(0));
            if (take(detail::occurs_free(order, variable_, execution_))) throw Unresolved{};
            require(order, Property::Integer);
            continuous(take(value.child(1)));
            return;
        }
        if (value.kind() == Kind::Call && value.function() && value.child_count() == 1) {
            const auto argument = take(value.child(0));
            switch (*value.function()) {
            case Function::Sin: case Function::Cos: case Function::Exp: case Function::Expm1:
            case Function::Sinh: case Function::Cosh: case Function::Erf: case Function::Erfc:
            case Function::Si:
                continuous(argument);
                return;
            case Function::Gamma: case Function::Digamma: case Function::Zeta:
                continuous(argument);
                local_require(at(value), Property::Finite);
                return;
            case Function::Ei: case Function::E1: case Function::Ci:
                continuous(argument);
                local_require(at(argument), *value.function() == Function::Ei && real_germ(argument)
                    ? Property::Nonzero : Property::PrincipalLogInterior);
                return;
            case Function::Li: {
                continuous(argument);
                const auto point = at(argument);
                const auto offset = arithmetic(Kind::Subtract, point, one_);
                if (real_path(argument)) {
                    local_require(point, Property::Positive);
                    local_require(offset, Property::Nonzero);
                } else local_require(offset, Property::PrincipalLogInterior);
                return;
            }
            case Function::EllipticE: case Function::EllipticK:
                continuous(argument);
                local_require(arithmetic(Kind::Subtract, one_, at(argument)), Property::PrincipalLogInterior);
                return;
            case Function::LambertW: case Function::LambertWMinusOne: {
                continuous(argument);
                const auto point = at(argument);
                const bool lower = *value.function() == Function::LambertWMinusOne;
                if (lower && !real_path(argument))
                    local_require(point, Property::PrincipalLogInterior);
                else {
                    if (lower) local_require(negative(point), Property::Positive);
                    local_require(arithmetic(Kind::Add, point, function(Function::Exp, negative(one_))),
                        Property::PrincipalLogInterior);
                }
                return;
            }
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

    Expression continuous_integrand(const Expression &value, const Expression &point) {
        const auto *bound = detail::binding_variable(value);
        auto body = take(value.child(0));
        if ((!same_structure(*bound, variable_) &&
             take(detail::occurs_free(body, variable_, execution_))) || value.precision() != 0)
            throw Unresolved{};
        const auto domain = value.binding_scope()->domain;
        if (domain == BindingDomain::Real && domain_ != BindingDomain::Real) throw Unresolved{};
        local_require(point, domain == BindingDomain::Real ? Property::Real : Property::Finite);
        const auto local = take(detail::fresh_variable(bound->symbol_name(), {&value, &point, &variable_}, execution_));
        const auto integrand = take(substitute(body, take(rule(*bound, local, context())), context()));
        Differentiation proof(context(), {local, point, domain}, mode_);
        {
            detail::AssumptionScope scope(context(), conditions_);
            proof.continuous(integrand);
        }
        for (auto &condition : proof.conditions_) assume(std::move(condition));
        return body;
    }

    Expression primitive_derivative(const Expression &value) {
        const auto argument = take(value.child(1)), point = at(argument);
        auto body = continuous_integrand(value, point);
        // Local continuity certifies a finite image, including nested primitives
        // whose global definedness deliberately remains unknown.
        const auto image = simplified(take(substitute(std::move(body),
            take(rule(*detail::binding_variable(value), point, context())), context())));
        return arithmetic(Kind::Multiply, image, diff(argument));
    }

    Expression trigamma(const Expression &point) {
        using detail::Number;
        const auto *n = detail::number(point);
        if (!n || !n->is_finite() || point.precision()) throw Unresolved{};
        const auto one = take(Number::integer(1, execution_));
        const auto two = take(Number::integer(2, execution_));
        if (n->is_integer()) {
            if (n->is_negative() || n->is_zero()) throw Failure{ErrorCode::Domain, "digamma has a pole"};
        } else if (take(take(n->rational_parts(execution_))[1].compare(two, execution_)) != 0) {
            throw Unresolved{};
        }
        // DLMF 5.15.1, 5.15.3, 5.15.5: start at 1 or 1/2.
        auto base = take(Number::divide(one, n->is_integer() ? one : two, execution_));
        const auto shift = take(Number::subtract(*n, base, execution_));
        const auto count = take(detail::gamma_shift_count(shift, execution_));
        if (shift.is_negative()) base = take(n->exact_value(execution_));
        auto offset = take(Number::integer(0, execution_));
        for (std::size_t k = 0; k < count; ++k) {
            take(execution_.step());
            const auto square = take(Number::multiply(base, base, execution_));
            const auto term = take(Number::divide(one, square, execution_));
            offset = take(Number::add(offset, term, execution_));
            base = take(Number::add(base, one, execution_));
        }
        const auto pi = function(Function::Acos, negative(one_));
        const auto initial = arithmetic(Kind::Divide, arithmetic(Kind::Multiply, pi, pi),
            take(integer(n->is_integer() ? 6 : 2, context())));
        return arithmetic(shift.is_negative() ? Kind::Add : Kind::Subtract, initial,
            take(detail::make_number(std::move(offset), execution_)));
    }

    Expression zeta_slope(const Expression &point) {
        const auto *n = detail::number(point);
        if (!n || !n->is_finite() || point.precision() || !n->is_integer()) throw Unresolved{};
        if (same_structure(point, one_)) throw Failure{ErrorCode::Domain, "zeta has a pole at one"};
        const auto twos = n->is_zero() ? 0 : take(n->trailing_zeros(execution_));
        if (!n->is_zero() && (!n->is_negative() || !twos)) throw Unresolved{};
        const auto two = take(integer(2, context()));
        const auto period = arithmetic(Kind::Multiply, two, function(Function::Acos, negative(one_)));
        if (n->is_zero())
            return negative(arithmetic(Kind::Divide, function(Function::Ln, period), two));
        // Differentiate the sine factor in the functional equation at a trivial zero.
        const auto degree = negative(point);
        const auto reflected = arithmetic(Kind::Add, one_, degree);
        auto numerator = arithmetic(Kind::Multiply, function(Function::Gamma, reflected),
            function(Function::Zeta, reflected));
        if (twos == 1) numerator = negative(numerator);
        return arithmetic(Kind::Divide, numerator, arithmetic(Kind::Multiply, two,
            arithmetic(Kind::Power, period, degree)));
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
            const auto &entries = detail::compound(*detail::ExpressionAccess::get(value))->children;
            auto premises = conditions_.size();
            for (std::size_t i = 0; i < entries.size(); ++i) {
                if (i && premises == conditions_.size() && same_operand(entries[i], entries[i - 1])) {
                    children.push_back(children.back());
                } else {
                    premises = conditions_.size();
                    children.push_back(diff(entries[i]));
                }
            }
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
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            if (!same_operand(left, right)) return arithmetic(value.kind(), diff(left), diff(right));
            const auto premises = conditions_.size();
            const auto change = diff(left);
            return arithmetic(value.kind(), change, premises == conditions_.size() ? change : diff(right));
        }
        if (value.kind() == Kind::Multiply) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            if (left.function() == Function::BesselJ && take(detail::occurs_free(left, variable_, execution_)))
                return bessel_derivative(left, &right);
            if (right.function() == Function::BesselJ && take(detail::occurs_free(right, variable_, execution_)))
                return bessel_derivative(right, &left);
            // u Si(u) has a regular derivative even where sin(u)/u is removable.
            if (left.function() == Function::Si || right.function() == Function::Si) {
                const auto &si = left.function() == Function::Si ? left : right;
                const auto &u = left.function() == Function::Si ? right : left;
                if (take(detail::structural_equal(u, take(si.child(0)), execution_))) {
                    const auto point = at(u);
                    return arithmetic(Kind::Multiply, diff(u), arithmetic(Kind::Add,
                        function(Function::Si, point), function(Function::Sin, point)));
                }
            }
            if (auto result = absolute_product(left, right)) return std::move(*result);
            if (auto result = absolute_product(right, left)) return std::move(*result);
            if (same_operand(left, right)) {
                const auto premises = conditions_.size();
                const auto change = diff(left), point = at(left);
                const auto other = premises == conditions_.size() ? change : diff(right);
                return arithmetic(Kind::Add, arithmetic(Kind::Multiply, change, point),
                    arithmetic(Kind::Multiply, point, other));
            }
            return arithmetic(Kind::Add, arithmetic(Kind::Multiply, diff(left), at(right)),
                arithmetic(Kind::Multiply, at(left), diff(right)));
        }
        if (value.kind() == Kind::Divide) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            const auto denominator = at(right);
            // The free coordinate of a symbolic real derivative retains the
            // quotient's excluded points, including holes lost by cancellation.
            require(denominator, Property::Nonzero,
                domain_ == BindingDomain::Real && same_structure(variable_, point_));
            const auto numerator = [&] {
                if (!same_operand(left, right))
                    return arithmetic(Kind::Subtract, arithmetic(Kind::Multiply, diff(left), denominator),
                        arithmetic(Kind::Multiply, at(left), diff(right)));
                const auto premises = conditions_.size();
                const auto change = diff(right);
                const auto other = premises == conditions_.size() ? change : diff(left);
                return arithmetic(Kind::Subtract, arithmetic(Kind::Multiply, other, denominator),
                    arithmetic(Kind::Multiply, denominator, change));
            }();
            return arithmetic(Kind::Divide, numerator, arithmetic(Kind::Multiply, denominator, denominator));
        }
        if (value.kind() == Kind::Power)
            return power_derivative(take(value.child(0)), take(value.child(1)));
        if (domain_ == BindingDomain::Real && value.symbolic_function() &&
            value.child_count() == 1 && value.shape() == Shape{}) {
            const auto argument = take(value.child(0));
            const auto change = diff(argument), point = at(argument);
            if (!real_valued() && !real_path(argument)) throw Unresolved{};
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
            if (*value.function() == Function::RootOf) {
                const auto root = at(value);
                auto partial = zero_;
                auto slope = take(integer(static_cast<std::int64_t>(value.child_count() - 1), context()));
                for (std::size_t i = value.child_count() - 1; i; --i) {
                    const auto coefficient = take(value.child(i));
                    partial = arithmetic(Kind::Add, arithmetic(Kind::Multiply, partial, root), diff(coefficient));
                    if (i > 1) {
                        auto degree = take(integer(static_cast<std::int64_t>(i - 1), context()));
                        slope = arithmetic(Kind::Add, arithmetic(Kind::Multiply, slope, root),
                            arithmetic(Kind::Multiply, degree, at(coefficient)));
                    }
                }
                const auto regular = proof(slope, Property::Nonzero);
                if (regular == Verdict::Disproven) throw Unresolved{};
                if (regular == Verdict::Undetermined) assume(slope, Property::Nonzero);
                return arithmetic(Kind::Divide, negative(partial), slope);
            }
            if (*value.function() == Function::BesselJ) return bessel_derivative(value);
            if (*value.function() == Function::JacobiP) return jacobi_derivative(value);
            if (*value.function() == Function::EllipticF || *value.function() == Function::EllipticEIncomplete ||
                *value.function() == Function::EllipticPi) return elliptic_derivative(value);
            if (value.child_count() != 1) return binary_function(value);
            const auto argument = take(value.child(0));
            if (*value.function() == Function::Ln && argument.function() == Function::Abs &&
                domain_ == BindingDomain::Real) {
                const auto inner = take(argument.child(0));
                if (inner.function() == Function::Gamma && real_path(take(inner.child(0)))) {
                    const auto u = take(inner.child(0)), point = at(u);
                    require(function(Function::Gamma, point), Property::Defined);
                    return arithmetic(Kind::Multiply, function(Function::Digamma, point), diff(u));
                }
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
            case Function::E1:
                logarithmic_region(argument, point, false);
                return arithmetic(Kind::Divide, arithmetic(Kind::Multiply,
                    function(Function::Exp, negative(point)), negative(change)), point);
            case Function::Ei:
            case Function::Ci:
                if (*value.function() == Function::Ei && real_germ(argument))
                    require(point, Property::Nonzero);
                else logarithmic_region(argument, point, false);
                return arithmetic(Kind::Divide, arithmetic(Kind::Multiply,
                    function(*value.function() == Function::Ei ? Function::Exp : Function::Cos, point), change), point);
            case Function::Li: {
                if (real_path(argument)) local_require(point, Property::Positive);
                else logarithmic_region(argument, point, false);
                const auto logarithm = function(Function::Ln, point);
                if (real_path(argument)) require(logarithm, Property::Nonzero);
                else logarithmic_region(argument, logarithm, false);
                return arithmetic(Kind::Divide, change, logarithm);
            }
            case Function::LogGamma:
                local_require(point, Property::Positive);
                return arithmetic(Kind::Multiply, function(Function::Digamma, point), change);
            case Function::Gamma: {
                const auto gamma = function(Function::Gamma, point);
                require(gamma, Property::Defined);
                return arithmetic(Kind::Multiply, gamma,
                    arithmetic(Kind::Multiply, function(Function::Digamma, point), change));
            }
            case Function::LambertW:
            case Function::LambertWMinusOne: {
                const auto target = *value.function();
                if (target == Function::LambertW && zero(point)) return change;
                const auto shifted = arithmetic(Kind::Add, point, function(Function::Exp, negative(one_)));
                if (real_path(argument)) {
                    local_require(shifted, Property::Positive);
                    if (target == Function::LambertWMinusOne) local_require(negative(point), Property::Positive);
                } else {
                    logarithmic_region(argument, target == Function::LambertWMinusOne ? point : shifted, false);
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
                if (real_valued()) require(complement, Property::Positive);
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
            case Function::Zeta: return arithmetic(Kind::Multiply, zeta_slope(point), change);
            case Function::Digamma: return arithmetic(Kind::Multiply, trigamma(point), change);
            case Function::Max:
            case Function::Min:
            case Function::Sign:
            case Function::Floor:
            case Function::Ceil:
            case Function::Round:
            case Function::Beta:
            case Function::BesselJ:
            case Function::JacobiP:
            case Function::EllipticF:
            case Function::EllipticEIncomplete:
            case Function::EllipticPi:
            case Function::Factorial:
            case Function::Binomial:
            case Function::Rising:
            case Function::Falling:
            case Function::Atan2:
            case Function::Remainder:
            case Function::RootOf:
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
    Expression variable_, point_;
    BindingDomain domain_;
    Rule replacement_;
    Expression zero_, one_;
    Mode mode_;
    std::vector<semantics::Condition> conditions_;
};

Outcome<Result> differentiate_input(Expression input, Context &context, Mode mode) {
    return detail::guarded([&]() -> Outcome<Result> {
        try {
            Execution execution(context);
            take(detail::measure(input, execution));
            if (input.kind() != Kind::Derivative)
                return Failure{ErrorCode::InvalidArgument, "differentiation requires a Derivative expression"};
            if (mode == Mode::RealValued && input.binding_scope()->domain != BindingDomain::Real)
                return Failure{ErrorCode::InvalidArgument, "real differentiation requires a real coordinate"};
            const auto *variable = detail::binding_variable(input);
            Recursion recursion(execution);
            if (!recursion) return recursion.error();
            return Differentiation(context, {*variable, take(input.child(1)), input.binding_scope()->domain},
                mode).run(take(input.child(0)));
        } catch (const Unresolved &) {
            return Access::result(ResultKind::Unevaluated, std::move(input), {});
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<Result> differentiate_value(Expression value, Expression variable, Context &context, Mode mode) {
    if (!variable || variable.kind() != Kind::Symbol)
        return Failure{ErrorCode::InvalidArgument, "differentiation variable must be a symbol"};
    auto real = semantics::query(variable, Property::Real, context);
    if (!real) return real.error();
    const auto domain = real.value().verdict() == Verdict::Proven && real.value().conditions().empty() ?
        BindingDomain::Real : BindingDomain::Complex;
    auto input = derivative(std::move(value), {variable, variable, domain}, context);
    if (!input) return input.error();
    return differentiate_input(std::move(input).value(), context, mode);
}
} // namespace

Outcome<Result> differentiate(Expression input, Context &context) {
    return differentiate_input(std::move(input), context, Mode::Direct);
}

Outcome<Result> differentiate(Expression value, Expression variable, Context &context) {
    return differentiate_value(std::move(value), std::move(variable), context, Mode::Direct);
}
} // namespace lmcas::calculus

namespace lmcas::detail {
Outcome<semantics::Result> differentiate_with_conditions(
    Expression derivative, Context &context) {
    return calculus::differentiate_input(std::move(derivative), context, calculus::Mode::Conditional);
}

Outcome<semantics::Result> differentiate_real_with_conditions(
    Expression derivative, Context &context) {
    return calculus::differentiate_input(std::move(derivative), context, calculus::Mode::RealValued);
}

Outcome<semantics::Result> differentiate_with_conditions(
    Expression value, Expression variable, Context &context) {
    return calculus::differentiate_value(std::move(value), std::move(variable), context, calculus::Mode::Conditional);
}
} // namespace lmcas::detail
