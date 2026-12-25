#include "tasks_internal.hpp"
#include "trig_polynomial.hpp"
#include <lmcas/polynomial.hpp>
#include <lmcas/rules.hpp>

namespace lmcas::semantics {
namespace {
using detail::take;
using Kind = ExpressionKind;
struct Evidence {
    Verdict verdict = Verdict::Undetermined;
    std::optional<Expression> period;
    std::vector<Condition> conditions;
};

class Periods {
public:
    Periods(const Expression &variable, Context &context) : variable_(variable), execution_(context) {}
    // An even outer operation only requires the shifted value to agree up to sign.
    Evidence infer(const Expression &value, bool up_to_sign = false) {
        lmcas::detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!value.shape() || value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "periodicity requires a scalar expression"};
        if (value.symbolic_function()) {
            std::optional<Evidence> declared;
            detail::each_fact(execution_, [&](const Condition &fact) {
                if (declared || fact.property != Property::Periodic || !fact.truth || fact.scope) return;
                auto declaration = take(detail::period_declaration(fact.subject, context()));
                if (!same_structure(*value.symbolic_function(), *declaration.application.symbolic_function())) return;
                if (!same_structure(variable_, declaration.coordinate) &&
                    (take(lmcas::detail::occurs_free(declaration.application, variable_, execution_)) ||
                     take(lmcas::detail::occurs_free(declaration.shift, variable_, execution_)))) return;
                const auto renamed = take(substitute(declaration.application,
                    take(rule(declaration.coordinate, variable_, context())), context()));
                if (!take(lmcas::detail::structural_equal(value, renamed, execution_))) return;
                Evidence result{Verdict::Proven, {}, std::move(declaration.conditions)};
                result.period = normalized(take(apply(Function::Abs, declaration.shift, context())), result.conditions);
                declared = std::move(result);
            });
            if (declared) return std::move(*declared);
        }
        if (!take(lmcas::detail::occurs_free(value, variable_, execution_))) {
            Evidence result;
            if (!require(value, Property::Finite, result.conditions))
                return {Verdict::Disproven, {}, std::move(result.conditions)};
            result.verdict = Verdict::Proven;
            return result;
        }
        if (value.precision()) return {};
        if (value.kind() == Kind::Negate) return infer(take(value.child(0)), up_to_sign);
        if (value.function() && value.child_count() == 1) {
            const auto function = *value.function();
            const auto argument = take(value.child(0));
            if (function == Function::Sin || function == Function::Cos || function == Function::Tan ||
                function == Function::Cot || function == Function::Sec || function == Function::Csc) {
                auto result = affine(argument, function, up_to_sign);
                if (result.verdict != Verdict::Undetermined) return result;
            }
            const bool even = function == Function::Abs || function == Function::Cos ||
                function == Function::Sec || function == Function::Cosh;
            const bool odd = function == Function::Sin || function == Function::Tan ||
                function == Function::Cot || function == Function::Csc ||
                function == Function::Sinh || function == Function::Tanh;
            auto inner = infer(argument, even || (up_to_sign && odd));
            if (inner.verdict == Verdict::Proven) return inner;
            if (function == Function::Atan || function == Function::Exp) {
                auto form = take(algebra::coefficients(argument, variable_, algebra::CoefficientDomain::Symbolic, context()));
                if (form && form->coefficients.size() == 2) {
                    Evidence result{Verdict::Disproven, {}, std::move(form->conditions)};
                    if (independent_conditions(result.conditions) &&
                        require(form->coefficients[0], Property::Real, result.conditions) &&
                        require(form->coefficients[1], Property::Real, result.conditions) &&
                        require(form->coefficients[1], Property::Nonzero, result.conditions)) return result;
                }
            }
            return {};
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract || value.kind() == Kind::Multiply ||
            value.kind() == Kind::NaryAdd || value.kind() == Kind::NaryMultiply) {
            if (auto angle = detail::fundamental_angle(value, variable_, up_to_sign, execution_)) {
                auto result = affine(*angle, Function::Sin, false);
                if (result.verdict != Verdict::Undetermined) return result;
            }
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract || value.kind() == Kind::Multiply ||
            value.kind() == Kind::Divide || value.kind() == Kind::Power) {
            const auto a = take(value.child(0)), b = take(value.child(1));
            const bool product = value.kind() == Kind::Multiply || value.kind() == Kind::Divide;
            bool ignore_sign = product && up_to_sign;
            if (value.kind() == Kind::Power && a.child_count()) {
                const auto parity = take(query(b, up_to_sign ? Property::Integer : Property::Even, context()));
                ignore_sign = parity.verdict() == Verdict::Proven && parity.conditions().empty();
            }
            auto left = infer(a, ignore_sign), right = infer(b, product && up_to_sign);
            if (left.verdict == Verdict::Proven && right.verdict == Verdict::Proven) {
                Evidence result{Verdict::Proven, {}, std::move(left.conditions)};
                append(result.conditions, right.conditions);
                if (!left.period) result.period = std::move(right.period);
                else if (!right.period) result.period = std::move(left.period);
                else {
                    auto ratio = normalized(take(divide(*left.period, *right.period, context())), result.conditions);
                    const auto *number = lmcas::detail::number(ratio);
                    if (!number || !number->is_finite() || number->is_zero() || number->is_negative()) return {};
                    auto parts = take(number->rational_parts(execution_));
                    const auto multiplier = take(lmcas::detail::make_number(std::move(parts[1]), execution_));
                    result.period = normalized(take(multiply(*left.period, multiplier, context())), result.conditions);
                }
                return result;
            }
        }
        auto polynomial = take(algebra::coefficients(value, variable_, algebra::CoefficientDomain::Symbolic, context()));
        if (polynomial && polynomial->coefficients.size() > 1) {
            Evidence result{Verdict::Disproven, {}, std::move(polynomial->conditions)};
            if (independent_conditions(result.conditions) &&
                require(polynomial->coefficients.back(), Property::Nonzero, result.conditions)) return result;
        } else if (polynomial) {
            Evidence result{Verdict::Proven, {}, std::move(polynomial->conditions)};
            if (!independent_conditions(result.conditions)) return {};
            if (polynomial->coefficients.empty() ||
                require(polynomial->coefficients.front(), Property::Finite, result.conditions)) return result;
        }
        return {};
    }
private:
    Context &context() { return execution_.context(); }
    bool independent_conditions(const std::vector<Condition> &conditions) {
        for (const auto &condition : conditions)
            if (take(detail::condition_occurs_free(condition, variable_, execution_))) return false;
        return true;
    }
    void append(std::vector<Condition> &conditions, const std::vector<Condition> &extra) {
        for (const auto &condition : extra) {
            bool found = false;
            for (const auto &existing : conditions) {
                take(execution_.step());
                if (take(detail::condition_equal(existing, condition, execution_))) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                take(execution_.terms(conditions.size() + 1));
                conditions.push_back(condition);
            }
        }
    }
    bool require(const Expression &value, Property property, std::vector<Condition> &conditions) {
        const auto proof = take(query(value, property, context()));
        append(conditions, proof.conditions());
        if (proof.verdict() == Verdict::Disproven) return false;
        if (proof.verdict() == Verdict::Undetermined) append(conditions, {{value, property, true}});
        return true;
    }
    Expression normalized(Expression value, std::vector<Condition> &conditions) {
        const auto result = take(simplify(value, context()));
        append(conditions, result.conditions());
        return result.expression();
    }
    Evidence affine(const Expression &argument, Function function, bool up_to_sign) {
        auto form = take(algebra::coefficients(argument, variable_, algebra::CoefficientDomain::Symbolic, context()));
        if (!form || form->coefficients.size() > 2) return {};
        Evidence result{Verdict::Proven, {}, std::move(form->conditions)};
        if (!independent_conditions(result.conditions)) return {};
        const auto zero = take(integer(0, context()));
        auto slope = form->coefficients.size() == 2 ? form->coefficients[1] : zero;
        const auto offset = form->coefficients.empty() ? zero : form->coefficients[0];
        slope = normalized(slope, result.conditions);
        if (!require(slope, Property::Real, result.conditions) || !require(offset, Property::Real, result.conditions)) return {};
        const auto nonzero = take(query(slope, Property::Nonzero, context()));
        if (nonzero.verdict() == Verdict::Disproven) {
            append(result.conditions, nonzero.conditions());
            const auto constant = take(apply(function, offset, context()));
            if (!require(constant, Property::Finite, result.conditions)) return {};
            return result;
        }
        if (!require(slope, Property::Nonzero, result.conditions)) return {};
        auto numerator = take(apply(Function::Acos, take(integer(-1, context())), context()));
        if (!up_to_sign && function != Function::Tan && function != Function::Cot)
            numerator = take(multiply(take(integer(2, context())), numerator, context()));
        const auto magnitude = take(apply(Function::Abs, slope, context()));
        result.period = normalized(take(divide(numerator, magnitude, context())), result.conditions);
        return result;
    }
    const Expression &variable_;
    lmcas::detail::Execution execution_;
};
} // namespace

Outcome<Periodicity> periodicity(const Expression &expression, const Expression &variable, Context &context) {
    return detail::checked([&]() -> Outcome<Periodicity> {
        lmcas::detail::Execution execution(context);
        take(execution.step());
        take(lmcas::detail::measure(expression, execution));
        take(lmcas::detail::measure(variable, execution));
        if (variable.kind() != Kind::Symbol)
            return Failure{ErrorCode::InvalidArgument, "periodicity variable must be a symbol"};
        lmcas::detail::AssumptionScope coordinate(context, variable, BindingDomain::Real);
        detail::ScopedFacts facts(context);
        const auto defined = take(query(expression, Property::Defined, context));
        if (defined.verdict() == Verdict::Disproven && defined.conditions().empty())
            return Failure{ErrorCode::Domain, "periodicity of an undefined expression"};
        auto result = Periods(variable, context).infer(expression);
        std::size_t nodes = 0;
        if (result.period) {
            take(lmcas::detail::measure(*result.period, execution));
            nodes = lmcas::detail::ExpressionAccess::get(*result.period)->occurrences;
        }
        for (const auto &condition : result.conditions)
            take(detail::measure_condition(condition, execution, nodes));
        return Periodicity{detail::SemanticAccess::proof(result.verdict, std::move(result.conditions)), std::move(result.period)};
    });
}
} // namespace lmcas::semantics

namespace lmcas::semantics::detail {
Outcome<Expression> period_coordinate(const Expression &value, Context &context) {
    return checked([&]() -> Outcome<Expression> {
        lmcas::detail::Execution execution(context);
        if (value.kind() != ExpressionKind::Relation || value.relation_op() != RelationOp::Equal)
            return Failure{ErrorCode::InvalidArgument, "periodic declaration requires a functional equality"};
        const auto left = take(value.child(0)), right = take(value.child(1));
        if (!left.symbolic_function() || !right.symbolic_function() ||
            !same_structure(*left.symbolic_function(), *right.symbolic_function()))
            return Failure{ErrorCode::InvalidArgument, "periodic declaration requires the same declared function"};
        std::optional<Expression> result;
        for (unsigned orientation = 0; orientation < 2; ++orientation) {
            const auto &application = orientation ? right : left;
            const auto &shifted = orientation ? left : right;
            for (std::size_t i = 0; i < application.child_count(); ++i) {
                take(execution.step());
                const auto coordinate = take(application.child(i)), target = take(shifted.child(i));
                if (coordinate.kind() != ExpressionKind::Symbol ||
                    take(lmcas::detail::structural_equal(coordinate, target, execution)) ||
                    !take(lmcas::detail::occurs_free(target, coordinate, execution))) continue;
                if (result && !take(lmcas::detail::structural_equal(*result, coordinate, execution)))
                    return Failure{ErrorCode::InvalidArgument, "periodic declaration has ambiguous coordinates"};
                result = coordinate;
            }
        }
        if (!result) return Failure{ErrorCode::InvalidArgument, "periodic declaration must identify one shifted coordinate"};
        return std::move(*result);
    });
}

Outcome<PeriodDeclaration> period_declaration(const Expression &value, Context &context) {
    return checked([&]() -> Outcome<PeriodDeclaration> {
        lmcas::detail::Execution execution(context);
        take(execution.step());
        if (value.kind() != ExpressionKind::Relation || value.relation_op() != RelationOp::Equal)
            return Failure{ErrorCode::InvalidArgument, "periodic declaration requires a functional equality"};
        const auto left = take(value.child(0)), right = take(value.child(1));
        if (!left.symbolic_function() || !right.symbolic_function() ||
            !same_structure(*left.symbolic_function(), *right.symbolic_function()))
            return Failure{ErrorCode::InvalidArgument, "periodic declaration requires the same declared function"};
        std::optional<PeriodDeclaration> result;
        for (unsigned orientation = 0; orientation < 2; ++orientation) {
            const auto &application = orientation ? right : left;
            const auto &shifted = orientation ? left : right;
            for (std::size_t i = 0; i < application.child_count(); ++i) {
                take(execution.step());
                const auto coordinate = take(application.child(i));
                if (coordinate.kind() != ExpressionKind::Symbol) continue;
                const auto target = take(shifted.child(i));
                if (take(lmcas::detail::structural_equal(coordinate, target, execution))) continue;
                auto form = take(algebra::coefficients(target, coordinate, algebra::CoefficientDomain::Symbolic, context));
                if (!form || form->coefficients.size() != 2 || !form->conditions.empty()) continue;
                const auto one = take(integer(1, context));
                const auto slope = take(equivalent(form->coefficients[1], one, context));
                if (slope.verdict() != Verdict::Proven || !slope.conditions().empty()) continue;
                auto shift = form->coefficients[0];
                if (take(lmcas::detail::occurs_free(shift, coordinate, execution))) continue;
                const auto replacement = take(rule(coordinate, take(add(coordinate, shift, context)), context));
                const auto translated = take(substitute(application, replacement, context));
                std::vector<Condition> conditions;
                bool matches = true;
                for (std::size_t j = 0; j < application.child_count(); ++j) {
                    const auto proof = take(equivalent(take(translated.child(j)), take(shifted.child(j)), context));
                    if (proof.verdict() != Verdict::Proven || !proof.conditions().empty()) {
                        matches = false;
                        break;
                    }
                }
                if (!matches) continue;
                for (const auto property : {Property::Real, Property::Nonzero}) {
                    const auto proof = take(query(shift, property, context));
                    if (proof.verdict() == Verdict::Disproven)
                        return Failure{ErrorCode::InvalidArgument, "period must be a nonzero finite real value"};
                    conditions.insert(conditions.end(), proof.conditions().begin(), proof.conditions().end());
                    if (proof.verdict() == Verdict::Undetermined) conditions.push_back({shift, property, true});
                }
                if (result) {
                    if (!take(lmcas::detail::structural_equal(result->coordinate, coordinate, execution)))
                        return Failure{ErrorCode::InvalidArgument, "periodic declaration has ambiguous coordinates"};
                } else result = PeriodDeclaration{coordinate, application, std::move(shift), std::move(conditions)};
            }
        }
        if (!result) return Failure{ErrorCode::InvalidArgument, "periodic declaration must identify one shifted coordinate"};
        return std::move(*result);
    });
}
} // namespace lmcas::semantics::detail
