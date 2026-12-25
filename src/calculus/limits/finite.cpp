#include "internal.hpp"
#include "calculus/series/internal.hpp"
#include <lmcas/expansions.hpp>

#include "core/expression_internal.hpp"
#include "semantics/internal.hpp"
#include "semantics/piecewise_internal.hpp"
#include "semantics/scope.hpp"
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/multivariate_factor.hpp>

#include <map>
#include <optional>

namespace lmcas::detail {
namespace {
using relations::relation;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

struct Undecided {};
struct MoreTerms { std::optional<Expression> remainder; };
struct NoLimit {};

/* On a real side t > 0. Terms are t^power * log(t)^logarithms, ordered
 * by dominance. A remainder r means O(t^r * (1+|log(t)|)^m) for some
 * finite m, not an identity. Complex germs never contain log(t) or
 * fractional powers: their remainder is uniform on a punctured disk. */
struct Monomial {
    Expression power;
    std::size_t logarithms = 0;
};
struct MonomialOrder {
    Execution *execution;
    bool operator()(const Monomial &a, const Monomial &b) const {
        const auto order = take(number(a.power)->compare(*number(b.power), *execution));
        return order != 0 ? order < 0 : a.logarithms > b.logarithms;
    }
};
struct Series {
    explicit Series(Execution &execution) : terms(MonomialOrder{&execution}) {}
    std::map<Monomial, Expression, MonomialOrder> terms;
    std::optional<Expression> remainder;
};

class Expansion {
public:
    Expansion(const LimitPoint &point, int side, Expression cutoff, Execution &execution)
        : point_(point), side_(side), cutoff_(std::move(cutoff)), execution_(execution),
          zero_(integer(0)), one_(integer(1)) {}

    std::size_t select(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        const auto &children = compound(*ExpressionAccess::get(value))->children;
        for (std::size_t i = 0; i + 1 < children.size(); i += 2) {
            const auto truth = eventual(children[i + 1]);
            if (truth == Verdict::Undetermined) throw Undecided{};
            if (truth == Verdict::Proven) return i;
        }
        if (children.size() % 2) return children.size() - 1;
        throw Failure{ErrorCode::Domain, "piecewise has no branch near the limit"};
    }

    Verdict eventual(const Expression &condition) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (condition.kind() == Kind::Piecewise) return eventual(take(condition.child(select(condition))));
        if (!take(occurs_free(condition, point_.variable, execution_)))
            return take(piecewise_condition(condition, execution_));
        if (!condition.shape()) return Verdict::Undetermined;
        if (condition.shape()->kind != ShapeKind::Proposition)
            throw Failure{ErrorCode::Domain, "piecewise condition is not a proposition"};
        const auto opposite = [](Verdict value) {
            return value == Verdict::Undetermined ? value :
                value == Verdict::Proven ? Verdict::Disproven : Verdict::Proven;
        };
        const auto &args = compound(*ExpressionAccess::get(condition))->children;
        if (condition.kind() == Kind::LogicalNot) return opposite(eventual(args[0]));
        if (condition.kind() == Kind::LogicalAnd || condition.kind() == Kind::LogicalOr ||
            condition.kind() == Kind::LogicalImplies) {
            auto left = eventual(args[0]);
            if (condition.kind() == Kind::LogicalImplies) left = opposite(left);
            const bool conjunction = condition.kind() == Kind::LogicalAnd;
            if (left == (conjunction ? Verdict::Disproven : Verdict::Proven)) return left;
            if (left == Verdict::Undetermined) return left;
            return eventual(args[1]);
        }
        if (condition.kind() != Kind::Relation) return Verdict::Undetermined;
        if (!args[0].shape() || !args[1].shape() ||
            args[0].shape()->kind != ShapeKind::Scalar || args[1].shape()->kind != ShapeKind::Scalar)
            return Verdict::Undetermined;
        if (take(limit_has_rounding(condition, execution_))) return Verdict::Undetermined;
        const auto operation = *condition.relation_op();
        const bool equality = operation == RelationOp::Equal || operation == RelationOp::NotEqual;
        if (point_.domain == BindingDomain::Complex && !equality) return Verdict::Undetermined;
        const auto difference_expression = take(binary(Kind::Subtract, args[0], args[1], execution_));
        auto difference = [&] {
            if (!equality) return expand(difference_expression);
            // Equality admits complex operands even along a real variable path.
            const LimitPoint complex_point{point_.variable, point_.at, BindingDomain::Complex, LimitDirection::Both};
            Expansion complex_expansion(complex_point, side_, cutoff_, execution_);
            try {
                return complex_expansion.expand(difference_expression);
            } catch (const Undecided &) {
                if (point_.domain != BindingDomain::Real) throw;
            }
            try {
                return expand(difference_expression);
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                throw Undecided{};
            }
        }();
        int sign = 0;
        if (difference.terms.empty()) {
            if (difference.remainder) throw MoreTerms{};
        } else {
            const auto &[monomial, coefficient] = leading(difference);
            if (equality) {
                if (query(coefficient, Property::Nonzero) != Verdict::Proven) return Verdict::Undetermined;
                sign = 1;
            } else {
                sign = sign_of(coefficient);
                if (monomial.logarithms % 2 != 0) sign = -sign;
            }
        }
        bool truth = false;
        switch (operation) {
        case RelationOp::Equal: truth = sign == 0; break;
        case RelationOp::NotEqual: truth = sign != 0; break;
        case RelationOp::Less: truth = sign < 0; break;
        case RelationOp::LessEqual: truth = sign <= 0; break;
        case RelationOp::Greater: truth = sign > 0; break;
        case RelationOp::GreaterEqual: truth = sign >= 0; break;
        }
        return truth ? Verdict::Proven : Verdict::Disproven;
    }

    Expression continuous(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.kind() == Kind::Piecewise) return continuous(take(value.child(select(value))));
        if (const auto properties = value.number_properties(); properties && !properties->finite)
            return value;
        if (value.precision() && take(occurs_free(value, point_.variable, execution_))) throw Undecided{};
        if (take(structural_equal(value, point_.variable, execution_))) return point_.at;
        if (!take(occurs_free(value, point_.variable, execution_))) return constant_value(value);
        const auto *node = compound(*ExpressionAccess::get(value));
        if (!node) throw Undecided{};
        const auto &children = node->children;
        switch (value.kind()) {
        case Kind::Negate: return negative(continuous(children[0]));
        case Kind::Add:
        case Kind::Subtract:
        case Kind::Multiply:
            return arithmetic(value.kind(), continuous(children[0]), continuous(children[1]));
        case Kind::Divide: {
            const auto a = continuous(children[0]), b = continuous(children[1]);
            if (query(b, Property::Nonzero) != Verdict::Proven) throw Undecided{};
            return arithmetic(Kind::Divide, a, b);
        }
        case Kind::Power: {
            const auto a = continuous(children[0]), b = continuous(children[1]);
            if (!take(occurs_free(children[1], point_.variable, execution_))) {
                if (const auto *n = number(b); n && n->is_integer()) {
                    if ((n->is_zero() || n->is_negative()) && query(a, Property::Nonzero) != Verdict::Proven)
                        throw Undecided{};
                    return arithmetic(Kind::Power, a, b);
                }
            }
            const auto property = point_.domain == BindingDomain::Real ? Property::Positive : Property::PrincipalLogInterior;
            if (query(a, property) != Verdict::Proven) throw Undecided{};
            return constant_power(a, b);
        }
        case Kind::Call: {
            if (value.symbolic_function()) throw Undecided{};
            const auto target = *value.function();
            if (target == Function::Max || target == Function::Min) {
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                std::vector<Expression> arguments;
                arguments.reserve(children.size());
                for (const auto &child : children) {
                    require(child, Property::ExtendedReal);
                    auto argument = continuous(child);
                    require(argument, Property::ExtendedReal);
                    arguments.push_back(std::move(argument));
                }
                return simplify(take(make_call(target, Children(std::move(arguments)), execution_)));
            }
            if (target == Function::Beta || target == Function::Log || target == Function::Atan2) {
                const auto a = continuous(children[0]), b = continuous(children[1]);
                if (target == Function::Beta) {
                    if (!regular_gamma(a) || !regular_gamma(b)) throw Undecided{};
                } else if (target == Function::Log) {
                    if (query(b, Property::Positive) != Verdict::Proven ||
                        query(arithmetic(Kind::Subtract, b, one_), Property::Nonzero) != Verdict::Proven ||
                        query(a, point_.domain == BindingDomain::Real ?
                            Property::Positive : Property::PrincipalLogInterior) != Verdict::Proven)
                        throw Undecided{};
                    require(children[1], Property::Real);
                } else {
                    if (point_.domain != BindingDomain::Real) throw Undecided{};
                    require(children[0], Property::ExtendedReal);
                    require(children[1], Property::ExtendedReal);
                    const auto ay = a.number_properties(), bx = b.number_properties();
                    if (ay && !ay->finite && query(b, Property::Real) == Verdict::Proven)
                        return simplify(take(make_call(target, Children(a, b), execution_)));
                    require(a, Property::Real);
                    require(b, Property::ExtendedReal);
                    const bool positive_x = (bx && !bx->finite && !bx->signbit) ||
                        query(b, Property::Positive) == Verdict::Proven;
                    const bool negative_x = (bx && !bx->finite && bx->signbit) ||
                        query(negative(b), Property::Positive) == Verdict::Proven;
                    // The negative x-axis is a cut, not a continuity point.
                    if (query(a, Property::Nonzero) != Verdict::Proven &&
                        !positive_x) {
                        if (!is_zero(a) || !negative_x)
                            throw Undecided{};
                        const auto above = eventual(take(relation(RelationOp::Greater, children[0], zero_, context())));
                        const auto below = eventual(take(relation(RelationOp::Less, children[0], zero_, context())));
                        if (above != Verdict::Proven && below != Verdict::Proven) throw Undecided{};
                        const auto pi = call(Function::Acos, integer(-1));
                        return below == Verdict::Proven ? negative(pi) : pi;
                    }
                }
                return simplify(take(make_call(target, Children(a, b), execution_)));
            }
            if (children.size() != 1) throw Undecided{};
            const auto a = continuous(children[0]);
            switch (*value.function()) {
            case Function::RealPart:
            case Function::ImagPart:
            case Function::Conjugate: break;
            case Function::Arg:
                if (!(point_.domain == BindingDomain::Real &&
                    query(children[0], Property::Real) == Verdict::Proven &&
                    query(a, Property::Nonzero) == Verdict::Proven))
                    require(a, Property::PrincipalLogInterior);
                break;
            case Function::Ln:
            case Function::Log10:
            case Function::Sqrt: {
                if (*value.function() == Function::Sqrt && point_.domain == BindingDomain::Complex && is_zero(a))
                    return zero_;
                const auto property = point_.domain == BindingDomain::Real ? Property::Positive : Property::PrincipalLogInterior;
                if (query(a, property) != Verdict::Proven) throw Undecided{};
                break;
            }
            case Function::Asin:
            case Function::Acos: {
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                require(arithmetic(Kind::Subtract, one_, arithmetic(Kind::Multiply, a, a)), Property::Positive);
                break;
            }
            case Function::Atan:
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                require(a, Property::Real);
                break;
            case Function::Tan:
            case Function::Sec:
                require(call(Function::Cos, a), Property::Nonzero);
                break;
            case Function::Cot:
            case Function::Csc:
                require(call(Function::Sin, a), Property::Nonzero);
                break;
            case Function::Tanh:
                require(call(Function::Cosh, a), Property::Nonzero);
                break;
            case Function::Log1p:
                if (query(arithmetic(Kind::Add, one_, a), point_.domain == BindingDomain::Real ?
                    Property::Positive : Property::PrincipalLogInterior) != Verdict::Proven) throw Undecided{};
                break;
            case Function::Atanh:
                if (query(arithmetic(Kind::Add, one_, a), point_.domain == BindingDomain::Real ?
                    Property::Positive : Property::PrincipalLogInterior) != Verdict::Proven ||
                    query(arithmetic(Kind::Subtract, one_, a), point_.domain == BindingDomain::Real ?
                    Property::Positive : Property::PrincipalLogInterior) != Verdict::Proven) throw Undecided{};
                break;
            case Function::Acosh:
                if (query(arithmetic(Kind::Subtract, a, one_), point_.domain == BindingDomain::Real ?
                    Property::Positive : Property::PrincipalLogInterior) != Verdict::Proven ||
                    query(arithmetic(Kind::Add, a, one_), point_.domain == BindingDomain::Real ?
                    Property::Positive : Property::PrincipalLogInterior) != Verdict::Proven) throw Undecided{};
                break;
            case Function::Asinh:
                if (point_.domain == BindingDomain::Complex) {
                    const auto imaginary = take(complex(zero_, one_, context()));
                    const auto product = arithmetic(Kind::Multiply, imaginary, a);
                    require(arithmetic(Kind::Add, one_, product), Property::PrincipalLogInterior);
                    require(arithmetic(Kind::Subtract, one_, product), Property::PrincipalLogInterior);
                }
                break;
            case Function::Expm1:
            case Function::Sinh:
            case Function::Cosh:
            case Function::Abs:
            case Function::Sin:
            case Function::Cos:
            case Function::Erf:
            case Function::Erfc:
            case Function::Si:
            case Function::Exp: break;
            case Function::Gamma:
            case Function::Digamma:
                if (!regular_gamma(a)) throw Undecided{};
                break;
            case Function::LogGamma:
            case Function::E1:
            case Function::Ci:
                if (query(a, point_.domain == BindingDomain::Real ?
                    Property::Positive : Property::PrincipalLogInterior) != Verdict::Proven) throw Undecided{};
                break;
            case Function::Ei:
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                require(a, Property::Real);
                if (query(a, Property::Nonzero) != Verdict::Proven) throw Undecided{};
                break;
            case Function::Li:
                if (point_.domain != BindingDomain::Real ||
                    query(a, Property::Positive) != Verdict::Proven ||
                    query(arithmetic(Kind::Subtract, a, one_), Property::Nonzero) != Verdict::Proven)
                    throw Undecided{};
                break;
            case Function::LambertW:
            case Function::LambertWMinusOne: {
                if (target == Function::LambertW && (is_zero(a) || query(a, Property::Positive) == Verdict::Proven))
                    break;
                if (target == Function::LambertWMinusOne &&
                    (point_.domain != BindingDomain::Real || query(negative(a), Property::Positive) != Verdict::Proven))
                    throw Undecided{};
                const auto edge = call(Function::Exp, integer(-1));
                const auto margin = arithmetic(Kind::Add, a, edge);
                if (query(margin, Property::Positive) == Verdict::Proven) break;
                if (point_.domain != BindingDomain::Real || !is_zero(margin)) throw Undecided{};
                const auto nearby = arithmetic(Kind::Add, children[0], edge);
                if (eventual(take(relation(RelationOp::GreaterEqual, nearby, zero_, context()))) != Verdict::Proven)
                    throw Undecided{};
                break;
            }
            case Function::Sign:
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                require(children[0], Property::Real);
                if (query(a, Property::Nonzero) != Verdict::Proven) {
                    if (!is_zero(a)) throw Undecided{};
                    if (eventual(take(relation(RelationOp::Greater, children[0], zero_, context()))) == Verdict::Proven)
                        return one_;
                    if (eventual(take(relation(RelationOp::Less, children[0], zero_, context()))) == Verdict::Proven)
                        return integer(-1);
                    throw Undecided{};
                }
                break;
            case Function::Floor:
            case Function::Ceil:
            case Function::Round: {
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                require(children[0], Property::Real);
                const bool nearest = target == Function::Round;
                if (nearest && query(a, Property::Integer) == Verdict::Proven) break;
                const auto jump = query(nearest ? arithmetic(Kind::Multiply, integer(2), a) : a, Property::Integer);
                if (jump == Verdict::Disproven) break;
                if (jump != Verdict::Proven) throw Undecided{};
                const auto above = eventual(take(relation(RelationOp::Greater, children[0], a, context())));
                const auto below = eventual(take(relation(RelationOp::Less, children[0], a, context())));
                if (above != Verdict::Proven && below != Verdict::Proven) throw Undecided{};
                if (!nearest) return arithmetic(Kind::Add, a,
                    integer(target == Function::Floor ? (below == Verdict::Proven ? -1 : 0) :
                        (above == Verdict::Proven ? 1 : 0)));
                const auto offset = arithmetic(Kind::Divide, integer(above == Verdict::Proven ? 1 : -1), integer(4));
                return call(target, arithmetic(Kind::Add, a, offset));
            }
            default: throw Undecided{};
            }
            return call(*value.function(), a);
        }
        default: throw Undecided{};
        }
    }

    Series expand(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.kind() == Kind::Piecewise) return expand(take(value.child(select(value))));
        if (value.precision() && take(occurs_free(value, point_.variable, execution_))) throw Undecided{};
        if (take(structural_equal(value, point_.variable, execution_))) {
            auto result = constant(point_.at);
            insert(result, {one_, 0}, integer(side_));
            return result;
        }
        if (!take(occurs_free(value, point_.variable, execution_))) return constant(value);
        const auto *node = compound(*ExpressionAccess::get(value));
        if (!node) throw Undecided{};
        const auto &children = node->children;
        switch (value.kind()) {
        case Kind::Negate: return scale(expand(children[0]), integer(-1));
        case Kind::Complex: {
            if (point_.domain != BindingDomain::Complex) throw Undecided{};
            for (const auto &child : children) {
                const auto real = take(semantics::query(child, Property::Real, context()));
                if (real.verdict() != Verdict::Proven || !real.conditions().empty()) throw Undecided{};
            }
            return sum(expand(children[0]),
                scale(expand(children[1]), take(lmcas::complex(zero_, one_, context()))), false);
        }
        case Kind::Add: return sum(expand(children[0]), expand(children[1]), false);
        case Kind::Subtract: {
            auto a = expand(children[0]), b = expand(children[1]);
            if (take(structural_equal(children[0], children[1], execution_))) return Series(execution_);
            const auto identity = take(semantics::equivalent(children[0], children[1], context()));
            if (identity.verdict() == Verdict::Proven && identity.conditions().empty()) return Series(execution_);
            return sum(std::move(a), b, true);
        }
        case Kind::Multiply: return product(expand(children[0]), expand(children[1]));
        case Kind::Divide: {
            auto a = expand(children[0]), b = expand(children[1]);
            return quotient(std::move(a), std::move(b));
        }
        case Kind::Power: {
            auto a = expand(children[0]);
            auto b = expand(children[1]);
            if (!b.remainder && (b.terms.empty() ||
                (b.terms.size() == 1 && compare(b.terms.begin()->first.power, zero_) == 0 &&
                 b.terms.begin()->first.logarithms == 0))) {
                const auto exponent = constant_term(b);
                if (const auto *n = number(exponent); n && n->is_finite()) {
                    if (n->is_integer()) return integer_power(std::move(a), *n);
                    return binomial(a, exponent);
                }
            }
            if (a.terms.empty() && !a.remainder) {
                const auto &[monomial, coefficient] = leading(b);
                if (point_.domain == BindingDomain::Complex &&
                    (compare(monomial.power, zero_) != 0 || monomial.logarithms != 0 ||
                     query(coefficient, Property::Real) != Verdict::Proven))
                    throw Undecided{};
                auto sign = sign_of(coefficient);
                if (monomial.logarithms % 2 != 0) sign = -sign;
                if (sign < 0) throw Failure{ErrorCode::Domain, "zero base has a negative exponent near the limit"};
                return Series(execution_);
            }
            return exponential(product(b, logarithm(a)));
        }
        case Kind::Call:
            if (value.symbolic_function()) throw Undecided{};
            switch (*value.function()) {
            case Function::Sin:
            case Function::Cos: return analytic(*value.function(), expand(children[0]));
            case Function::Sinh:
            case Function::Cosh: return analytic(*value.function(), expand(children[0]));
            case Function::Tan:
            case Function::Cot:
            case Function::Sec:
            case Function::Csc:
            case Function::Tanh: {
                const auto target = *value.function();
                auto argument = expand(children[0]);
                const bool sine = target == Function::Cot || target == Function::Csc;
                auto denominator = analytic(target == Function::Tanh ? Function::Cosh :
                    sine ? Function::Sin : Function::Cos, argument);
                auto numerator = target == Function::Sec || target == Function::Csc ? unit() :
                    analytic(target == Function::Tanh ? Function::Sinh :
                        sine ? Function::Cos : Function::Sin, std::move(argument));
                return quotient(std::move(numerator), std::move(denominator));
            }
            case Function::Expm1: return sum(exponential(expand(children[0])), unit(), true);
            case Function::Log1p: return logarithm(sum(unit(), expand(children[0]), false));
            case Function::Asinh:
            case Function::Acosh:
            case Function::Atanh: return inverse_hyperbolic(*value.function(), expand(children[0]));
            case Function::Exp: return exponential(expand(children[0]));
            case Function::Ln: return logarithm(expand(children[0]));
            case Function::Log10:
                return scale(logarithm(expand(children[0])),
                             arithmetic(Kind::Divide, one_, call(Function::Ln, integer(10))));
            case Function::Sqrt: return binomial(expand(children[0]), arithmetic(Kind::Divide, one_, integer(2)));
            case Function::Abs: return absolute(expand(children[0]));
            case Function::Sign: return constant(continuous(value));
            case Function::RealPart:
            case Function::ImagPart:
            case Function::Conjugate:
            case Function::Arg: throw Undecided{};
            case Function::Atan: return inverse_tangent(expand(children[0]));
            case Function::Erf: case Function::Erfc: case Function::Si:
            case Function::LambertW: case Function::EllipticK: case Function::EllipticE:
                return analytic(*value.function(), expand(children[0]), true);
            case Function::Ei: case Function::E1: case Function::Ci: {
                auto argument = expand(children[0]);
                small(argument);
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                const auto &[monomial, coefficient] = leading(argument);
                if (monomial.logarithms || query(coefficient, Property::Positive) != Verdict::Proven)
                    throw Undecided{};
                auto log = logarithm(argument);
                return sum(analytic(*value.function(), std::move(argument), true), log,
                    *value.function() == Function::E1);
            }
            case Function::Asin:
            case Function::Acos: throw Undecided{};
            default: throw Undecided{};
            }
            break;
        default: break;
        }
        throw Undecided{};
    }

    Expression limit(const Expression &body, std::vector<Condition> &conditions) {
        try { return continuous(body); }
        catch (const Undecided &) {}
        conditions_ = &conditions;
        const auto series = expand(body);
        if (series.remainder && compare(*series.remainder, zero_) <= 0) throw MoreTerms{series.remainder};
        AssumptionScope scope(context(), conditions);
        for (const auto &[monomial, coefficient] : series.terms) {
            const auto order = compare(monomial.power, zero_);
            if (order > 0) return zero_;
            if (order == 0 && monomial.logarithms == 0) return coefficient;
            const auto nonzero = query(coefficient, Property::Nonzero);
            if (nonzero == Verdict::Disproven) continue;
            if (nonzero == Verdict::Undetermined) {
                const auto vanishes = take(semantics::equivalent(coefficient, zero_, context()));
                if (vanishes.verdict() == Verdict::Proven && vanishes.conditions().empty()) continue;
                throw Undecided{};
            }
            if (point_.domain == BindingDomain::Complex) throw NoLimit{};
            auto sign = sign_of(coefficient);
            if (monomial.logarithms % 2 != 0) sign = -sign;
            return take(infinity(sign < 0 ? InfinitySign::Negative : InfinitySign::Positive, context()));
        }
        return zero_;
    }

    PowerLogGrowth growth(const Series &series) {
        PowerLogGrowth result;
        result.integrable = series.terms.empty() ?
            (!series.remainder || compare(*series.remainder, integer(-1)) > 0) :
            compare(series.terms.begin()->first.power, integer(-1)) > 0;
        if (series.terms.empty()) {
            if (series.remainder && compare(*series.remainder, zero_) <= 0) throw MoreTerms{};
            return result;
        }
        const auto &[monomial, coefficient] = *series.terms.begin();
        const auto order = compare(monomial.power, zero_);
        if (point_.domain == BindingDomain::Complex || order > 0 ||
            (order == 0 && monomial.logarithms <= 1)) return result;
        try {
            auto sign = sign_of(coefficient);
            if (monomial.logarithms % 2 != 0) sign = -sign;
            result.power_divergence = sign < 0 ? InfinitySign::Negative : InfinitySign::Positive;
        } catch (const Undecided &) {}
        return result;
    }

private:
    Context &context() { return execution_.context(); }
    Expression integer(std::int64_t value) { return take(make_number(Number::integer(value, execution_), execution_)); }
    int compare(const Expression &a, const Expression &b) {
        return take(number(a)->compare(*number(b), execution_));
    }
    Verdict query(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    }
    void require(const Expression &value, Property property) {
        const auto verdict = query(value, property);
        if (verdict == Verdict::Proven) return;
        if (verdict == Verdict::Disproven &&
            (property == Property::Defined || property == Property::Real || property == Property::Positive))
            throw Failure{ErrorCode::Domain, "limit has no neighborhood in the requested domain"};
        throw Undecided{};
    }
    Expression simplify(Expression value) {
        auto result = take(semantics::simplify(value, context()));
        if (!result.conditions().empty()) throw Undecided{};
        return result.expression();
    }
    bool is_zero(const Expression &value) {
        if (const auto *n = number(value)) return n->is_zero();
        return query(value, Property::Nonzero) == Verdict::Disproven;
    }
    bool regular_gamma(const Expression &value) {
        auto result = make_call(Function::Gamma, Children(value), execution_);
        if (!result) {
            if (result.error().code == ErrorCode::Domain) return false;
            throw result.error();
        }
        return query(result.value(), Property::Finite) == Verdict::Proven;
    }
    Expression arithmetic(Kind kind, const Expression &a, const Expression &b) {
        auto value = take(binary(kind, a, b, execution_));
        if (number(value)) return value;
        if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::Multiply) {
            auto expanded = take(algebra::expand(value, context()));
            if (expanded.conditions().empty()) value = expanded.expression();
        }
        return simplify(std::move(value));
    }
    Expression negative(const Expression &a) {
        return simplify(take(unary(Kind::Negate, a, 0, execution_)));
    }
    Expression call(Function function, const Expression &argument) {
        if (function == Function::Abs) {
            const auto parts = take(numeric_parts(argument, execution_));
            if (parts.real && parts.imaginary) {
                auto real = take(Number::multiply(*parts.real, *parts.real, execution_));
                auto imaginary = take(Number::multiply(*parts.imaginary, *parts.imaginary, execution_));
                auto norm = take(make_number(Number::add(real, imaginary, execution_), execution_));
                return call(Function::Sqrt, norm);
            }
        }
        return simplify(take(make_call(function, Children(argument), execution_)));
    }
    Expression constant_power(const Expression &base, const Expression &exponent) {
        if (const auto *n = number(exponent); n && n->is_finite() && !n->is_integer()) {
            auto parts = take(n->rational_parts(execution_));
            auto two = take(Number::integer(2, execution_));
            if (take(parts[1].compare(two, execution_)) == 0) {
                auto numerator = take(make_number(std::move(parts[0]), execution_));
                return arithmetic(Kind::Power, call(Function::Sqrt, base), numerator);
            }
        }
        return arithmetic(Kind::Power, base, exponent);
    }
    int sign_of(const Expression &value) {
        if (const auto *n = number(value)) {
            if (n->is_zero()) throw Undecided{};
            return n->is_negative() ? -1 : 1;
        }
        require(value, Property::Real);
        if (query(value, Property::Positive) == Verdict::Proven) return 1;
        if (query(value, Property::Nonnegative) == Verdict::Disproven) return -1;
        throw Undecided{};
    }
    void real_constants(const Expression &value) {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        require(value, Property::Real);
        if (const auto *node = compound(*ExpressionAccess::get(value))) {
            if (value.kind() == Kind::Call && value.function() && node->children.size() == 1) {
                const auto properties = node->children[0].number_properties();
                // A finite real endpoint value, such as atan(+infinity), is
                // a real constant even though its argument is extended real.
                if (properties && !properties->finite) return;
            }
            // A real-valued cancellation must not hide a complex continuation.
            if (value.kind() == Kind::Call || value.kind() == Kind::Power ||
                value.kind() == Kind::Add || value.kind() == Kind::Subtract ||
                value.kind() == Kind::Multiply || value.kind() == Kind::Divide || value.kind() == Kind::Negate)
                for (const auto &child : node->children) real_constants(child);
        }
    }
    Expression constant_value(const Expression &value) {
        if (!value.shape()) throw Undecided{};
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::Domain, "limit branch is not scalar"};
        require(value, Property::Defined);
        require(value, Property::Finite);
        if (point_.domain == BindingDomain::Real) real_constants(value);
        return number(value) ? value : simplify(value);
    }
    Series constant(const Expression &value) {
        auto coefficient = constant_value(value);
        Series result(execution_);
        insert(result, {zero_, 0}, std::move(coefficient));
        return result;
    }
    Expression constant_term(const Series &series) {
        const auto found = series.terms.find({zero_, 0});
        return found == series.terms.end() ? zero_ : found->second;
    }
    std::optional<Expression> order(const Series &series) {
        if (!series.terms.empty()) return series.terms.begin()->first.power;
        return series.remainder;
    }
    void lower(std::optional<Expression> &bound, const Expression &candidate) {
        if (!bound || compare(candidate, *bound) < 0) bound = candidate;
    }
    void truncate(Series &series, const Expression &bound) {
        lower(series.remainder, bound);
        for (auto i = series.terms.begin(); i != series.terms.end();) {
            take(execution_.step());
            if (compare(i->first.power, *series.remainder) >= 0) i = series.terms.erase(i);
            else ++i;
        }
    }
    void insert(Series &series, Monomial monomial, Expression coefficient) {
        take(execution_.step());
        if (is_zero(coefficient)) return;
        if (series.remainder && compare(monomial.power, *series.remainder) >= 0) return;
        if (compare(monomial.power, cutoff_) >= 0) {
            truncate(series, monomial.power);
            return;
        }
        const auto found = series.terms.find(monomial);
        if (found != series.terms.end()) {
            auto combined = arithmetic(Kind::Add, found->second, coefficient);
            if (is_zero(combined)) series.terms.erase(found);
            else found->second = std::move(combined);
        } else {
            take(execution_.terms(series.terms.size() + 1));
            series.terms.emplace(std::move(monomial), std::move(coefficient));
        }
    }
    Series sum(Series a, const Series &b, bool subtract) {
        if (b.remainder) truncate(a, *b.remainder);
        for (const auto &[monomial, coefficient] : b.terms)
            insert(a, monomial, subtract ? negative(coefficient) : coefficient);
        return a;
    }
    Series scale(const Series &a, const Expression &coefficient, const Expression *shift = nullptr) {
        Series result(execution_);
        if (is_zero(coefficient)) return result;
        if (a.remainder)
            result.remainder = shift ? arithmetic(Kind::Add, *a.remainder, *shift) : *a.remainder;
        for (const auto &[monomial, value] : a.terms)
            insert(result, {shift ? arithmetic(Kind::Add, monomial.power, *shift) : monomial.power,
                            monomial.logarithms}, arithmetic(Kind::Multiply, value, coefficient));
        return result;
    }
    Series product(const Series &a, const Series &b) {
        Series result(execution_);
        const auto av = order(a), bv = order(b);
        if (!av || !bv) return result;
        if (a.remainder) lower(result.remainder, arithmetic(Kind::Add, *a.remainder, *bv));
        if (b.remainder) lower(result.remainder, arithmetic(Kind::Add, *b.remainder, *av));
        for (const auto &[ak, ac] : a.terms) {
            for (const auto &[bk, bc] : b.terms) {
                take(execution_.step());
                if (bk.logarithms > std::numeric_limits<std::size_t>::max() - ak.logarithms)
                    throw Failure{ErrorCode::ResourceLimit, "limit logarithm degree exceeds addressable storage"};
                insert(result, {arithmetic(Kind::Add, ak.power, bk.power), ak.logarithms + bk.logarithms},
                       arithmetic(Kind::Multiply, ac, bc));
            }
        }
        return result;
    }
    const std::pair<const Monomial, Expression> &leading(const Series &series) {
        if (series.terms.empty()) {
            if (series.remainder) throw MoreTerms{};
            throw Failure{ErrorCode::Domain, "limit denominator is identically zero"};
        }
        const auto &term = *series.terms.begin();
        require(term.second, Property::Nonzero);
        return term;
    }
    Expression accuracy(const Series &series) {
        auto result = cutoff_;
        if (series.remainder && compare(*series.remainder, result) < 0) result = *series.remainder;
        if (compare(result, zero_) <= 0) throw MoreTerms{};
        return result;
    }
    void small(const Series &series) {
        const auto bound = order(series);
        if (bound && compare(*bound, zero_) <= 0) {
            if (series.terms.empty()) throw MoreTerms{};
            throw Undecided{};
        }
    }
    bool reaches(const Series &series, const Expression &bound) {
        const auto value = order(series);
        return !value || compare(*value, bound) >= 0;
    }
    Series unit() {
        Series result(execution_);
        insert(result, {zero_, 0}, one_);
        return result;
    }
    Series integer_power(Series base, const Number &exponent) {
        if (exponent.is_zero()) {
            leading(base); // 0^0 is not assigned a value on the punctured domain.
            return unit();
        }
        auto count = take(exponent.is_negative() ? exponent.negate(execution_) : exponent.exact_integer(execution_));
        if (exponent.is_negative()) base = quotient(unit(), std::move(base));
        auto result = unit();
        auto two = take(Number::integer(2, execution_));
        while (!count.is_zero()) {
            take(execution_.step());
            auto parts = take(Number::integer_divmod(count, two, execution_));
            if (!parts[1].is_zero()) result = product(result, base);
            count = std::move(parts[0]);
            if (!count.is_zero()) base = product(base, base);
        }
        return result;
    }
    // Powers and nonzero rational content don't affect the exceptional set.
    // Keep the primitive factors so opposite sides impose the same premise.
    Expression nonzero_witness(const Expression &coefficient) {
        if (take(limit_has_rounding(coefficient, execution_))) throw Undecided{};
        const auto variables = take(free_variables(coefficient, context()));
        if (variables.empty()) throw Undecided{};
        auto factors = take(algebra::factor_multivariate(
            coefficient, variables, algebra::MonomialOrder::Lex, context()));
        if (!factors) return coefficient;
        if (is_zero(factors->coefficient)) return zero_;
        auto witness = std::move(factors->remaining_cofactor);
        for (const auto &factor : factors->factors) {
            take(execution_.step());
            if (query(factor.expression, Property::Nonzero) == Verdict::Proven) continue;
            witness = take(binary(Kind::Multiply, std::move(witness), factor.expression, execution_));
        }
        return simplify(std::move(witness));
    }
    Series quotient(Series numerator, Series denominator) {
        while (!denominator.terms.empty()) {
            auto lead = denominator.terms.begin();
            const auto coefficient = lead->second;
            if (number(coefficient)) break;
            if (lead->first.logarithms) throw Undecided{};
            if (query(coefficient, Property::Nonzero) != Verdict::Proven) {
                const auto witness = nonzero_witness(coefficient);
                const auto nonzero = query(witness, Property::Nonzero);
                if (nonzero == Verdict::Disproven) {
                    denominator.terms.erase(lead);
                    continue;
                }
                if (nonzero == Verdict::Undetermined) {
                    if (!conditions_ || query(coefficient, Property::Finite) != Verdict::Proven)
                        throw Undecided{};
                    const auto known = [&] {
                        AssumptionScope scope(context(), *conditions_);
                        return query(witness, Property::Nonzero);
                    }();
                    if (known == Verdict::Disproven) {
                        denominator.terms.erase(lead);
                        continue;
                    }
                    if (known == Verdict::Undetermined) {
                        take(execution_.terms(conditions_->size() + 1));
                        conditions_->push_back({witness, Property::Nonzero});
                    }
                }
            }
            // Divide before expanding the reciprocal: otherwise distributing a
            // polynomial times its inverse can obscure exact cancellation.
            const std::vector<Condition> premise{{coefficient, Property::Nonzero}};
            AssumptionScope scope(context(), premise);
            semantics::detail::ScopedFacts facts(context());
            for (auto &term : numerator.terms) {
                take(execution_.step());
                auto ratio = arithmetic(Kind::Divide, term.second, coefficient);
                if (!number(ratio) && !number(term.second)) {
                    const auto reduced = take(algebra::cancel(ratio, context()));
                    if (reduced.conditions().empty()) ratio = simplify(reduced.expression());
                }
                term.second = std::move(ratio);
            }
            lead->second = one_;
            for (++lead; lead != denominator.terms.end(); ++lead)
                lead->second = arithmetic(Kind::Divide, lead->second, coefficient);
            return product(numerator, binomial(denominator, integer(-1)));
        }
        return product(numerator, binomial(denominator, integer(-1)));
    }
    Series binomial(const Series &base, const Expression &exponent) {
        if (base.terms.empty() && !base.remainder && compare(exponent, zero_) > 0)
            return Series(execution_);
        const auto &[monomial, coefficient] = leading(base);
        if (monomial.logarithms != 0) throw Undecided{};
        const auto *p = number(exponent);
        if (!p || !p->is_finite()) throw Undecided{};
        if (!p->is_integer()) {
            if (point_.domain == BindingDomain::Real) require(coefficient, Property::Positive);
            else {
                if (compare(monomial.power, zero_) != 0) throw Undecided{};
                require(coefficient, Property::PrincipalLogInterior);
            }
        }
        const auto shift = negative(monomial.power);
        auto u = scale(base, arithmetic(Kind::Divide, one_, coefficient), &shift);
        u = sum(std::move(u), unit(), true);
        small(u);
        const auto output_order = arithmetic(Kind::Multiply, monomial.power, exponent);
        const auto factor = constant_power(coefficient, exponent);
        if (u.terms.empty() && !u.remainder) return scale(unit(), factor, &output_order);
        const auto bound = accuracy(u);
        auto result = unit(), term = unit();
        auto binomial_coefficient = one_, n = zero_;
        for (;;) {
            take(execution_.step());
            term = product(term, u);
            if (reaches(term, bound)) break;
            binomial_coefficient = arithmetic(Kind::Divide,
                arithmetic(Kind::Multiply, binomial_coefficient, arithmetic(Kind::Subtract, exponent, n)),
                arithmetic(Kind::Add, n, one_));
            n = arithmetic(Kind::Add, n, one_);
            if (is_zero(binomial_coefficient)) return scale(result, factor, &output_order);
            result = sum(std::move(result), scale(term, binomial_coefficient), false);
        }
        truncate(result, bound);
        return scale(result, factor, &output_order);
    }
    Series logarithm(const Series &base) {
        const auto &[monomial, coefficient] = leading(base);
        if (monomial.logarithms != 0) throw Undecided{};
        if (point_.domain == BindingDomain::Real) require(coefficient, Property::Positive);
        else {
            if (compare(monomial.power, zero_) != 0) throw Undecided{};
            require(coefficient, Property::PrincipalLogInterior);
        }
        const auto shift = negative(monomial.power);
        auto u = sum(scale(base, arithmetic(Kind::Divide, one_, coefficient), &shift), unit(), true);
        small(u);
        Series result(execution_);
        insert(result, {zero_, 0}, call(Function::Ln, coefficient));
        insert(result, {zero_, 1}, monomial.power);
        if (u.terms.empty() && !u.remainder) return result;
        const auto bound = accuracy(u);
        auto term = unit();
        auto n = one_;
        bool positive = true;
        for (;;) {
            take(execution_.step());
            term = product(term, u);
            if (reaches(term, bound)) break;
            result = sum(std::move(result), scale(term, arithmetic(Kind::Divide, positive ? one_ : integer(-1), n)), false);
            n = arithmetic(Kind::Add, n, one_);
            positive = !positive;
        }
        truncate(result, bound);
        return result;
    }
    Series inverse_tangent(Series argument) {
        if (!argument.terms.empty()) {
            const auto &[monomial, coefficient] = *argument.terms.begin();
            if (compare(monomial.power, zero_) < 0 ||
                (compare(monomial.power, zero_) == 0 && monomial.logarithms != 0)) {
                if (point_.domain != BindingDomain::Real) throw Undecided{};
                require(coefficient, Property::Nonzero);
                require(coefficient, Property::Real);
                auto sign = call(Function::Sign, coefficient);
                if (monomial.logarithms % 2 != 0) sign = negative(sign);
                const auto half_pi = arithmetic(Kind::Divide, call(Function::Acos, integer(-1)), integer(2));
                return sum(constant(arithmetic(Kind::Multiply, sign, half_pi)),
                    inverse_tangent(binomial(argument, integer(-1))), true);
            }
        }
        const auto center = constant_term(argument);
        argument.terms.erase({zero_, 0});
        small(argument);
        auto result = constant(call(Function::Atan, center));
        if (argument.terms.empty() && !argument.remainder) return result;
        const auto denominator = arithmetic(Kind::Add, one_, arithmetic(Kind::Multiply, center, center));
        require(denominator, Property::Nonzero);
        const auto twice_center = arithmetic(Kind::Multiply, integer(2), center);
        auto previous = zero_;
        auto coefficient = arithmetic(Kind::Divide, one_, denominator);
        auto term = unit();
        auto n = one_;
        const auto bound = accuracy(argument);
        for (;;) {
            take(execution_.step());
            term = product(term, argument);
            if (reaches(term, bound)) break;
            result = sum(std::move(result), scale(term, arithmetic(Kind::Divide, coefficient, n)), false);
            const auto next = negative(arithmetic(Kind::Divide,
                arithmetic(Kind::Add, arithmetic(Kind::Multiply, twice_center, coefficient), previous),
                denominator));
            previous = std::move(coefficient);
            coefficient = next;
            n = arithmetic(Kind::Add, n, one_);
        }
        truncate(result, bound);
        return result;
    }

    Series inverse_hyperbolic(Function function, const Series &argument) {
        const auto half = arithmetic(Kind::Divide, one_, integer(2));
        if (function == Function::Atanh)
            return scale(sum(logarithm(sum(unit(), argument, false)),
                logarithm(sum(unit(), argument, true)), true), half);
        if (function == Function::Acosh) {
            auto roots = product(binomial(sum(argument, unit(), true), half),
                binomial(sum(argument, unit(), false), half));
            return logarithm(sum(argument, roots, false));
        }
        if (point_.domain == BindingDomain::Complex) {
            const auto center = constant_term(argument);
            const auto imaginary = take(complex(zero_, one_, context()));
            const auto product = arithmetic(Kind::Multiply, imaginary, center);
            require(arithmetic(Kind::Add, one_, product), Property::PrincipalLogInterior);
            require(arithmetic(Kind::Subtract, one_, product), Property::PrincipalLogInterior);
        }
        auto root = binomial(sum(unit(), product(argument, argument), false), half);
        return logarithm(sum(argument, root, false));
    }

    Series exponential(Series argument) {
        const auto logarithm = argument.terms.find({zero_, 1});
        if (logarithm == argument.terms.end()) return analytic(Function::Exp, std::move(argument));
        const auto exponent = logarithm->second;
        const auto *n = number(exponent);
        if (!n || !n->is_finite() || n->is_approximate()) throw Undecided{};
        argument.terms.erase(logarithm);
        return scale(analytic(Function::Exp, std::move(argument)), one_, &exponent);
    }
    Series analytic(Function function, Series argument, bool at_zero = false) {
        const auto center = constant_term(argument);
        argument.terms.erase({zero_, 0});
        small(argument);
        std::optional<analysis::series_detail::SpecialSeries> special;
        if (at_zero) {
            if (!is_zero(center)) throw Undecided{};
            special.emplace(function, context());
        }
        const auto at_center = special ? special->next() : call(function, center);
        Series result(execution_);
        insert(result, {zero_, 0}, at_center);
        if (argument.terms.empty() && !argument.remainder) return result;
        const auto bound = accuracy(argument);
        auto term = unit();
        auto factorial = one_, n = zero_;
        unsigned cycle = 0;
        std::optional<Expression> other;
        for (;;) {
            take(execution_.step());
            term = product(term, argument);
            if (reaches(term, bound)) break;
            if (special) {
                result = sum(std::move(result), scale(term, special->next()), false);
                continue;
            }
            n = arithmetic(Kind::Add, n, one_);
            factorial = arithmetic(Kind::Multiply, factorial, n);
            cycle = (cycle + 1) % 4;
            auto derivative = at_center;
            if (function == Function::Sinh || function == Function::Cosh) {
                if (cycle % 2 != 0) {
                    if (!other) other = call(function == Function::Sinh ? Function::Cosh : Function::Sinh, center);
                    derivative = *other;
                }
            } else if (function != Function::Exp) {
                if (cycle % 2 != 0) {
                    if (!other) other = call(function == Function::Sin ? Function::Cos : Function::Sin, center);
                    derivative = *other;
                }
                if (cycle == 2 || (function == Function::Sin ? cycle == 3 : cycle == 1))
                    derivative = negative(derivative);
            }
            result = sum(std::move(result), scale(term, arithmetic(Kind::Divide, derivative, factorial)), false);
        }
        truncate(result, bound);
        return result;
    }
    Series absolute(const Series &argument) {
        if (point_.domain == BindingDomain::Complex) throw Undecided{};
        if (argument.terms.empty() && !argument.remainder) return argument;
        if (argument.terms.size() == 1 && !argument.remainder) {
            const auto &[monomial, coefficient] = *argument.terms.begin();
            Series result(execution_);
            auto magnitude = call(Function::Abs, coefficient);
            if (monomial.logarithms % 2 != 0) magnitude = negative(magnitude);
            insert(result, monomial, std::move(magnitude));
            return result;
        }
        const auto &[monomial, coefficient] = leading(argument);
        auto sign = sign_of(coefficient);
        if (monomial.logarithms % 2 != 0) sign = -sign;
        return scale(argument, integer(sign));
    }

    const LimitPoint &point_;
    int side_;
    Expression cutoff_;
    Execution &execution_;
    Expression zero_, one_;
    std::vector<Condition> *conditions_ = nullptr;
};

Expression side_limit(const Expression &body, const LimitPoint &point, int side, Execution &execution,
                      std::vector<Condition> &conditions) {
    const auto previous = conditions.size();
    auto cutoff = take(make_number(Number::integer(1, execution), execution));
    for (;;) {
        take(execution.step());
        try {
            return Expansion(point, side, cutoff, execution).limit(body, conditions);
        } catch (const MoreTerms &more) {
            conditions.erase(conditions.begin() + previous, conditions.end());
            // A pole shifts the unknown tail to the left. Recover that
            // loss in addition to growing the original window.
            cutoff = take(binary(Kind::Add, cutoff, cutoff, execution));
            if (more.remainder)
                cutoff = take(binary(Kind::Subtract, cutoff, *more.remainder, execution));
        }
    }
}
} // namespace

Outcome<std::optional<calculus::LimitResult>> finite_limit(
    const Expression &body, const LimitPoint &point, Context &context) {
    return guarded([&]() -> Outcome<std::optional<calculus::LimitResult>> {
        std::vector<Condition> conditions;
        try {
            Execution execution(context);
            take(execution.check());
            take(measure(body, execution));
            take(measure(point.at, execution));
            if (point.domain == BindingDomain::Complex && point.direction != LimitDirection::Both)
                return std::optional<calculus::LimitResult>{};
            if (take(limit_has_rounding(point.at, execution)) && take(occurs_free(body, point.variable, execution)))
                return std::optional<calculus::LimitResult>{};
            semantics::detail::ScopedFacts facts(context);
            auto result = side_limit(body, point, point.direction == LimitDirection::FromBelow ? -1 : 1,
                                     execution, conditions);
            if (point.domain == BindingDomain::Real && point.direction == LimitDirection::Both) {
                const auto left = side_limit(body, point, -1, execution, conditions);
                AssumptionScope scope(context, conditions);
                const auto equal = take(numeric_identity(result, left, execution));
                if (equal && !*equal) throw NoLimit{};
                if (!equal) {
                    auto difference = take(binary(Kind::Subtract, result, left, execution));
                    auto expanded = take(algebra::expand(difference, context));
                    if (expanded.conditions().empty()) difference = expanded.expression();
                    const auto proof = take(semantics::query(difference, Property::Nonzero, context));
                    if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) throw NoLimit{};
                    if (proof.verdict() != Verdict::Disproven || !proof.conditions().empty()) {
                        const auto equivalent = take(semantics::equivalent(result, left, context));
                        if (equivalent.verdict() != Verdict::Proven || !equivalent.conditions().empty())
                            return std::optional<calculus::LimitResult>{};
                    }
                }
            }
            take(measure(result, execution));
            if (take(occurs_free(result, point.variable, execution)))
                throw Failure{ErrorCode::InternalInvariant, "limit result retains its local variable"};
            const auto kind = conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
            return std::optional<calculus::LimitResult>{Access::result(kind, std::move(result), std::move(conditions))};
        } catch (const NoLimit &) {
            if (!conditions.empty()) return std::optional<calculus::LimitResult>{};
            return std::optional<calculus::LimitResult>{calculus::LimitDoesNotExist{}};
        } catch (const Undecided &) {
            if (point.domain == BindingDomain::Complex) {
                auto germ = analysis::laurent_series(body, point.variable, point.at, 0, 0, context);
                if (!germ) return germ.error();
                if (germ.value() && germ.value()->conditions.empty() &&
                    germ.value()->singularity == analysis::LaurentSingularity::Pole)
                    return std::optional<calculus::LimitResult>{calculus::LimitDoesNotExist{}};
                if (germ.value() && (germ.value()->singularity == analysis::LaurentSingularity::Regular ||
                    germ.value()->singularity == analysis::LaurentSingularity::Removable)) {
                    auto &expansion = *germ.value();
                    const auto kind = expansion.conditions.empty() ? semantics::ResultKind::Value :
                        semantics::ResultKind::Conditional;
                    return std::optional<calculus::LimitResult>{Access::result(kind,
                        std::move(expansion.value), std::move(expansion.conditions))};
                }
            }
            return std::optional<calculus::LimitResult>{};
        } catch (const Failure &failure) {
            if (!conditions.empty() && failure.code == ErrorCode::Domain)
                return std::optional<calculus::LimitResult>{};
            return failure;
        }
    });
}

Outcome<std::optional<std::size_t>> select_piecewise_near(
    const Expression &body, const LimitPoint &point, Context &context) {
    return guarded([&]() -> Outcome<std::optional<std::size_t>> {
        try {
            Execution execution(context);
            Recursion recursion(execution);
            if (!recursion) return recursion.error();
            take(measure(body, execution));
            take(measure(point.at, execution));
            if (body.kind() != Kind::Piecewise)
                return Failure{ErrorCode::InvalidArgument, "eventual selection requires a Piecewise expression"};
            if (point.domain == BindingDomain::Complex && point.direction != LimitDirection::Both)
                return std::optional<std::size_t>{};
            if (const auto properties = point.at.number_properties(); properties && !properties->finite) {
                if (point.domain != BindingDomain::Real) return std::optional<std::size_t>{};
                auto reciprocal = take(divide(take(lmcas::integer(properties->signbit ? -1 : 1, context)),
                    point.variable, context));
                auto transformed = take(substitute(body, take(rule(point.variable, reciprocal, context)), context));
                return select_piecewise_near(transformed,
                    {point.variable, take(lmcas::integer(0, context)), BindingDomain::Real, LimitDirection::FromAbove}, context);
            }
            if (take(limit_has_rounding(point.at, execution))) return std::optional<std::size_t>{};
            const auto side = [&](int direction) {
                auto cutoff = take(lmcas::integer(1, context));
                for (;;) {
                    take(execution.step());
                    try {
                        Expansion expansion(point, direction, cutoff, execution);
                        return expansion.select(body);
                    } catch (const MoreTerms &) {
                        cutoff = take(binary(Kind::Add, cutoff, cutoff, execution));
                    }
                }
            };
            const auto selected = side(point.direction == LimitDirection::FromBelow ? -1 : 1);
            if (point.domain == BindingDomain::Real && point.direction == LimitDirection::Both && selected != side(-1))
                return std::optional<std::size_t>{};
            return std::optional<std::size_t>{selected};
        } catch (const Undecided &) { return std::optional<std::size_t>{}; }
        catch (const NoLimit &) { return std::optional<std::size_t>{}; }
        catch (const Failure &failure) { return failure; }
    });
}

Outcome<Verdict> predicate_near(
    const Expression &predicate, const LimitPoint &point, Context &context) {
    return guarded([&]() -> Outcome<Verdict> {
        try {
            Execution execution(context);
            Recursion recursion(execution);
            if (!recursion) return recursion.error();
            take(measure(predicate, execution));
            take(measure(point.at, execution));
            if (point.domain == BindingDomain::Complex && point.direction != LimitDirection::Both)
                return Verdict::Undetermined;
            if (const auto properties = point.at.number_properties(); properties && !properties->finite) {
                if (point.domain != BindingDomain::Real) return Verdict::Undetermined;
                auto reciprocal = take(divide(take(lmcas::integer(properties->signbit ? -1 : 1, context)),
                    point.variable, context));
                auto transformed = take(substitute(predicate, take(rule(point.variable, reciprocal, context)), context));
                return predicate_near(transformed,
                    {point.variable, take(lmcas::integer(0, context)), BindingDomain::Real, LimitDirection::FromAbove}, context);
            }
            if (take(limit_has_rounding(point.at, execution))) return Verdict::Undetermined;
            const auto side = [&](int direction) {
                auto cutoff = take(lmcas::integer(1, context));
                for (;;) {
                    take(execution.step());
                    try {
                        Expansion expansion(point, direction, cutoff, execution);
                        return expansion.eventual(predicate);
                    } catch (const MoreTerms &) {
                        cutoff = take(binary(Kind::Add, cutoff, cutoff, execution));
                    }
                }
            };
            const auto truth = side(point.direction == LimitDirection::FromBelow ? -1 : 1);
            if (point.domain == BindingDomain::Real && point.direction == LimitDirection::Both && truth != side(-1))
                return Verdict::Undetermined;
            return truth;
        } catch (const Undecided &) { return Verdict::Undetermined; }
        catch (const NoLimit &) { return Verdict::Undetermined; }
        catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::optional<PowerLogGrowth>> power_log_growth(
    const Expression &body, const LimitPoint &point, Context &context) {
    return guarded([&]() -> Outcome<std::optional<PowerLogGrowth>> {
        try {
            Execution execution(context);
            take(execution.check());
            take(measure(body, execution));
            take(measure(point.at, execution));
            if (take(limit_has_rounding(point.at, execution)) ||
                (point.domain == BindingDomain::Complex && point.direction != LimitDirection::Both))
                return std::optional<PowerLogGrowth>{};
            const auto side = [&](int direction) {
                auto cutoff = take(make_number(Number::integer(1, execution), execution));
                for (;;) {
                    take(execution.step());
                    try {
                        Expansion expansion(point, direction, cutoff, execution);
                        return expansion.growth(expansion.expand(body));
                    } catch (const MoreTerms &) {
                        cutoff = take(binary(Kind::Add, cutoff, cutoff, execution));
                    }
                }
            };
            auto result = side(point.direction == LimitDirection::FromBelow ? -1 : 1);
            if (point.domain == BindingDomain::Real && point.direction == LimitDirection::Both &&
                side(-1).power_divergence != result.power_divergence)
                result.power_divergence.reset();
            return std::optional<PowerLogGrowth>{result};
        } catch (const Undecided &) {
            return std::optional<PowerLogGrowth>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace lmcas::detail
