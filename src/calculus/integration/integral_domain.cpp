#include "integral_internal.hpp"
#include "calculus/limits/internal.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
#include "semantics/real_order.hpp"

#include <lmcas/inequalities.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>

namespace lmcas::calculus::integral_detail {
namespace {
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

class IntervalProof {
public:
    IntervalProof(Expression variable, Expression lower, Expression upper, Context &context)
        : execution_(context), variable_(std::move(variable)), lower_(std::move(lower)), upper_(std::move(upper)) {}

    semantics::Proof run(const Condition &condition) {
        take(execution_.check());
        take(semantics::detail::measure_condition(condition, execution_));
        take(detail::measure(variable_, execution_));
        take(detail::measure(lower_, execution_));
        take(detail::measure(upper_, execution_));
        if (variable_.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "interval premise variable must be a symbol"};
        for (const auto *endpoint : {&lower_, &upper_}) {
            const auto shape = endpoint->shape();
            if (shape && shape->kind != ShapeKind::Scalar)
                throw Failure{ErrorCode::InvalidArgument, "interval premise endpoint must be scalar"};
            for (const auto property : {Property::Real, Property::Finite}) {
                const auto proof = take(semantics::query(*endpoint, property, context()));
                if (proof.verdict() == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "interval premise requires finite real bounds"};
                if (proof.verdict() == Verdict::Undetermined) return Access::proof(Verdict::Undetermined);
                append(proof.conditions());
            }
        }
        if (condition.scope) {
            if (take(semantics::detail::condition_occurs_free(condition, variable_, execution_)))
                return Access::proof(Verdict::Undetermined);
            const auto proof = take(semantics::query(condition, context()));
            append(proof.conditions());
            std::size_t nodes = 0;
            for (const auto &premise : conditions_)
                take(semantics::detail::measure_condition(premise, execution_, nodes));
            return Access::proof(proof.verdict(), std::move(conditions_));
        }
        auto subject = condition.subject;
        if (take(detail::occurs_free(subject, variable_, execution_))) {
            auto local = take(detail::fresh_variable(variable_.symbol_name(), {&subject, &lower_, &upper_}, execution_));
            subject = take(substitute(subject, take(rule(variable_, local, context())), context()));
            variable_ = std::move(local);
        }
        detail::AssumptionScope scope(context(), variable_);
        const auto verdict = certify(subject, condition.property, condition.truth);
        std::size_t nodes = 0;
        for (const auto &premise : conditions_) {
            take(semantics::detail::measure_condition(premise, execution_, nodes));
        }
        return Access::proof(verdict, std::move(conditions_));
    }

private:
    Context &context() { return execution_.context(); }
    void append(const std::vector<Condition> &conditions) {
        for (const auto &condition : conditions) {
            bool found = false;
            for (const auto &previous : conditions_) {
                take(execution_.step());
                if (take(semantics::detail::condition_equal(previous, condition, execution_))) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                take(execution_.terms(conditions_.size() + 1));
                conditions_.push_back(condition);
            }
        }
    }
    bool usable(const semantics::Proof &proof) {
        if (proof.verdict() == Verdict::Undetermined) return false;
        for (const auto &condition : proof.conditions())
            if (take(semantics::detail::condition_occurs_free(condition, variable_, execution_))) return false;
        append(proof.conditions());
        return true;
    }
    std::optional<Expression> interval() {
        if (interval_) return interval_;
        auto order = take(detail::compare_real_values(lower_, upper_, execution_));
        if (!order) return std::nullopt;
        interval_ = take(sets::interval(*order > 0 ? upper_ : lower_, *order > 0 ? lower_ : upper_, true, true, context()));
        return interval_;
    }
    std::optional<Verdict> rational(const Expression &subject, Property property, bool truth) {
        using Relation = solve::InequalityRelation;
        std::optional<Expression> set;
        std::vector<Condition> premises;
        const auto region = [&](Relation relation) -> std::optional<Expression> {
            auto result = take(solve::rational_inequality(subject, variable_, relation, context()));
            if (!result) return {};
            premises = std::move(result->conditions);
            return std::move(result->intervals);
        };
        if (property == Property::Positive) set = region(truth ? Relation::Greater : Relation::LessEqual);
        else if (property == Property::Nonnegative) set = region(truth ? Relation::GreaterEqual : Relation::Less);
        else if (property == Property::Nonzero || (truth && (property == Property::Defined ||
                 property == Property::Finite || property == Property::Real))) {
            const bool zero = property == Property::Nonzero && !truth;
            auto positive = region(zero || property != Property::Nonzero ? Relation::GreaterEqual : Relation::Greater);
            if (!positive) return std::nullopt;
            auto negative = region(zero ? Relation::LessEqual : Relation::Less);
            if (!negative) return std::nullopt;
            set = take(zero ? sets::intersect(*positive, *negative, context()) : sets::unite(*positive, *negative, context()));
        } else return std::nullopt;
        if (!set) return std::nullopt;
        auto domain = interval();
        if (!domain) return std::nullopt;
        const auto proof = take(sets::subset(*domain, *set, context()));
        if (!usable(proof)) return std::nullopt;
        append(premises);
        return proof.verdict();
    }
    bool nonnegative_polynomial(const Expression &subject) {
        const auto span = take(subtract(upper_, lower_, context()));
        const auto affine = take(add(lower_, take(multiply(span, variable_, context())), context()));
        auto transformed = take(substitute(subject, take(rule(variable_, affine, context())), context()));
        auto coefficients = take(algebra::coefficients(std::move(transformed), variable_,
            algebra::CoefficientDomain::Symbolic, context()));
        if (!coefficients) return false;
        const auto previous = conditions_.size();
        const bool proven = [&] {
            for (const auto &condition : coefficients->conditions)
                if (take(semantics::detail::condition_occurs_free(condition, variable_, execution_))) return false;
            append(coefficients->conditions);
            detail::AssumptionScope scope(context(), conditions_);
            const auto &values = coefficients->coefficients;
            if (values.empty()) return true;
            const auto degree = values.size() - 1;
            const auto one = take(integer(1, context()));
            // Bernstein basis functions are nonnegative and sum to one on [0,1].
            for (std::size_t k = 0; k <= degree; ++k) {
                take(execution_.step());
                auto coefficient = values[0], ratio = one;
                for (std::size_t i = 1; i <= k; ++i) {
                    take(execution_.step());
                    ratio = take(multiply(ratio, take(divide(
                        take(numbers::from_unsigned(k - i + 1, context())),
                        take(numbers::from_unsigned(degree - i + 1, context())), context())), context()));
                    coefficient = take(add(coefficient, take(multiply(values[i], ratio, context())), context()));
                }
                const auto reduced = take(semantics::detail::polynomial_normal_form(coefficient, context()));
                for (const auto &condition : reduced.conditions())
                    if (take(semantics::detail::condition_occurs_free(condition, variable_, execution_))) return false;
                append(reduced.conditions());
                const auto proof = take(semantics::query(reduced.expression(), Property::Nonnegative, context()));
                if (proof.verdict() != Verdict::Proven || !usable(proof)) return false;
            }
            return true;
        }();
        if (!proven) conditions_.erase(conditions_.begin() + previous, conditions_.end());
        return proven;
    }
    bool holds(const Expression &value, Property property, bool truth = true) {
        return certify(value, property, truth) == Verdict::Proven;
    }
    Verdict certify(const Expression &subject, Property property, bool truth) {
        take(execution_.step());
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        const auto global = take(semantics::query(subject, property, context()));
        if (usable(global)) {
            if (truth) return global.verdict();
            return global.verdict() == Verdict::Proven ? Verdict::Disproven : Verdict::Proven;
        }
        if (!take(detail::occurs_free(subject, variable_, execution_))) return Verdict::Undetermined;
        if (const auto proof = rational(subject, property, truth)) return *proof;
        if (truth && property == Property::Nonnegative && nonnegative_polynomial(subject)) return Verdict::Proven;
        if (!truth || (property != Property::Defined && property != Property::Finite && property != Property::Real))
            return Verdict::Undetermined;
        if (subject.binding_scope()) return Verdict::Undetermined;
        const auto child = [&](std::size_t index) { return take(subject.child(index)); };
        bool certified = false;
        switch (subject.kind()) {
        case Kind::Negate:
            certified = holds(child(0), property);
            break;
        case Kind::Add: case Kind::Subtract: case Kind::Multiply:
            certified = holds(child(0), property) && holds(child(1), property);
            break;
        case Kind::Divide:
            certified = holds(child(0), property) && holds(child(1), property) && holds(child(1), Property::Nonzero);
            break;
        case Kind::Power: {
            const auto base = child(0), exponent = child(1);
            const auto *number = detail::number(exponent);
            if (number && number->precision() == 0 && number->is_integer())
                certified = holds(base, property) && ((!number->is_negative() && !number->is_zero()) || holds(base, Property::Nonzero));
            break;
        }
        case Kind::Complex:
            certified = holds(child(0), Property::Real) && holds(child(1), Property::Real) &&
                (property != Property::Real || holds(child(1), Property::Nonzero, false));
            break;
        case Kind::Call: {
            const auto function = subject.function();
            if (!function) break;
            if (*function == Function::Max || *function == Function::Min) {
                certified = true;
                for (std::size_t i = 0; i < subject.child_count(); ++i)
                    if (!holds(child(i), Property::Real)) { certified = false; break; }
                break;
            }
            if (*function == Function::Beta || *function == Function::Log || *function == Function::Atan2) {
                const auto a = child(0), b = child(1);
                if (!holds(a, Property::Real) || !holds(b, Property::Real)) break;
                if (*function == Function::Beta)
                    certified = holds(a, Property::Positive) && holds(b, Property::Positive);
                else if (*function == Function::Log)
                    certified = holds(a, Property::Positive) && holds(b, Property::Positive) &&
                        holds(take(subtract(b, take(integer(1, context())), context())), Property::Nonzero);
                else certified = holds(a, Property::Nonzero) || holds(b, Property::Nonzero);
                break;
            }
            if (subject.child_count() != 1) break;
            const auto argument = child(0);
            if (*function == Function::RealPart || *function == Function::ImagPart || *function == Function::Conjugate) {
                certified = holds(argument, property == Property::Real && *function == Function::Conjugate ?
                    Property::Real : Property::Finite);
                break;
            }
            if (*function == Function::Arg) {
                certified = holds(argument, Property::Finite) && holds(argument, Property::Nonzero);
                break;
            }
            if (!holds(argument, Property::Real)) break;
            switch (*function) {
            case Function::Sqrt:
                certified = property != Property::Real || holds(argument, Property::Nonnegative);
                break;
            case Function::Ln: case Function::Log10:
                certified = holds(argument, property == Property::Real ? Property::Positive : Property::Nonzero);
                break;
            case Function::Abs: case Function::Sin: case Function::Cos: case Function::Exp:
            case Function::Sinh: case Function::Cosh: case Function::Tanh: case Function::Asinh:
            case Function::Erf: case Function::Erfc: case Function::Si: case Function::Sign:
            case Function::Floor: case Function::Ceil: case Function::Round:
            case Function::Atan: case Function::Expm1:
                certified = true;
                break;
            case Function::Gamma: case Function::LogGamma: case Function::Digamma:
            case Function::E1:
            case Function::Ci:
                certified = holds(argument, Property::Positive);
                break;
            case Function::Ei:
                certified = holds(argument, Property::Nonzero);
                break;
            case Function::Li:
                certified = holds(argument, Property::Positive) &&
                    holds(take(subtract(argument, take(integer(1, context())), context())), Property::Nonzero);
                break;
            case Function::Zeta:
                certified = holds(take(subtract(argument, take(integer(1, context())), context())), Property::Nonzero);
                break;
            case Function::EllipticE: case Function::EllipticK:
                certified = holds(take(subtract(take(integer(1, context())), argument, context())),
                    *function == Function::EllipticE ? Property::Nonnegative : Property::Positive);
                break;
            case Function::LambertW: case Function::LambertWMinusOne:
                certified = (*function == Function::LambertW || holds(argument, Property::Negative)) &&
                    (holds(argument, Property::Nonnegative) || holds(take(add(argument,
                        take(apply(Function::Exp, take(integer(-1, context())), context())), context())),
                        Property::Nonnegative));
                break;
            default: break;
            }
            break;
        }
        default: break;
        }
        return certified ? Verdict::Proven : Verdict::Undetermined;
    }

    detail::Execution execution_;
    Expression variable_, lower_, upper_;
    std::optional<Expression> interval_;
    std::vector<Condition> conditions_;
};

std::optional<Expression> predicate(const Condition &condition, Context &context) {
    if (condition.property == Property::Truth) return condition.subject;
    RelationOp op;
    switch (condition.property) {
    case Property::Nonzero: op = RelationOp::NotEqual; break;
    case Property::Zero: op = RelationOp::Equal; break;
    case Property::Positive: op = RelationOp::Greater; break;
    case Property::Negative: op = RelationOp::Less; break;
    case Property::Nonnegative: op = RelationOp::GreaterEqual; break;
    case Property::Nonpositive: op = RelationOp::LessEqual; break;
    default: return std::nullopt;
    }
    return take(relations::relation(op, condition.subject, take(integer(0, context)), context));
}

Verdict near(Condition condition, LimitPoint point, detail::Execution &execution) {
    auto &context = execution.context();
    const auto local = take(detail::fresh_variable(point.variable.symbol_name(),
        {&condition.subject, &point.at}, execution));
    condition = take(semantics::substitute(std::move(condition), take(rule(point.variable, local, context)), context));
    point.variable = local;
    detail::AssumptionScope coordinate(context, local, point.domain);
    const auto proof = take(semantics::query(condition, context));
    if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) return proof.verdict();
    const auto test = predicate(condition, context);
    if (!test) return Verdict::Undetermined;
    const auto side = [&](LimitDirection direction) {
        point.direction = direction;
        const auto verdict = take(detail::predicate_near(*test, point, context));
        if (condition.truth || verdict == Verdict::Undetermined) return verdict;
        return verdict == Verdict::Proven ? Verdict::Disproven : Verdict::Proven;
    };
    if (point.direction != LimitDirection::Both || point.domain != BindingDomain::Real)
        return side(point.direction);
    const auto left = side(LimitDirection::FromBelow);
    const auto right = side(LimitDirection::FromAbove);
    if (left == Verdict::Disproven || right == Verdict::Disproven) return Verdict::Disproven;
    return left == right ? left : Verdict::Undetermined;
}
} // namespace

Outcome<semantics::Proof> condition_on_interval(const Condition &condition,
    const IntegrationDomain &domain, Context &context) {
    return detail::guarded([&]() -> Outcome<semantics::Proof> {
        try {
            return IntervalProof(domain.variable, domain.lower, domain.upper, context).run(condition);
        } catch (const Failure &failure) { return failure; }
    });
}

} // namespace lmcas::calculus::integral_detail

namespace lmcas::calculus {
Outcome<std::optional<std::vector<semantics::Condition>>> bound_conditions(
    const std::vector<semantics::Condition> &conditions,
    const std::variant<IntegrationDomain, LimitPoint> &domain, Context &context) {
    using namespace integral_detail;
    using Pending = std::optional<std::vector<semantics::Condition>>;
    return detail::guarded([&]() -> Outcome<Pending> {
        try {
            detail::Execution execution(context);
            const auto &variable = std::visit([](const auto &d) -> const Expression & { return d.variable; }, domain);
            if (variable.kind() != Kind::Symbol)
                return Failure{ErrorCode::InvalidArgument, "expected a bound variable"};
            Pending outer(std::in_place);
            bool unresolved = false;
            const auto require_open = [&](const semantics::Proof &proof) {
                if (proof.verdict() == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "outside the integrand domain on an open interval"};
                if (proof.verdict() == Verdict::Undetermined) unresolved = true;
                else outer->insert(outer->end(), proof.conditions().begin(), proof.conditions().end());
            };
            for (const auto &condition : conditions) {
                if (!take(semantics::detail::condition_occurs_free(condition, variable, execution))) {
                    outer->push_back(condition);
                    continue;
                }
                if (condition.scope) {
                    unresolved = true;
                    continue;
                }
                if (const auto *point = std::get_if<LimitPoint>(&domain)) {
                    const auto verdict = near(condition, *point, execution);
                    if (verdict == Verdict::Disproven)
                        return Failure{ErrorCode::Domain, "outside the domain on the requested approach"};
                    unresolved |= verdict != Verdict::Proven;
                    continue;
                }
                const auto &interval = std::get<IntegrationDomain>(domain);
                const auto proof = take(condition_on_open_interval(condition, interval, context));
                if (proof.verdict() == Verdict::Proven) {
                    require_open(proof);
                    continue;
                }
                // A removable hole splits the domain. Integrability of the actual
                // body, including any poles, is still checked by integrate().
                const auto test = predicate(condition, context);
                const auto parts = take(partition_real_integrand(test ? *test : condition.subject, interval, context));
                if (!parts) {
                    unresolved = true;
                    continue;
                }
                if (parts->size() == 1) {
                    require_open(proof);
                    continue;
                }
                for (const auto &part : *parts)
                    require_open(take(condition_on_open_interval(condition,
                        {variable, part.lower, part.upper}, context)));
            }
            if (unresolved) return Pending{};
            return outer;
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::calculus
