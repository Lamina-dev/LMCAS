#include <lmcas/calculus.hpp>
#include <lmcas/inequalities.hpp>
#include <lmcas/rules.hpp>

#include "differentiation_internal.hpp"
#include "core/expression_internal.hpp"
#include "semantics/guarded_conditions.hpp"
#include "semantics/piecewise_internal.hpp"
#include "semantics/reasoning.hpp"
#include "calculus/integration/primitive.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

namespace lmcas::calculus {
namespace {
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

using primitive_detail::take;

bool calculus_call(Kind kind) {
    return kind == Kind::Derivative || kind == Kind::Primitive ||
        kind == Kind::Integral || kind == Kind::Limit;
}

class Evaluation {
public:
    explicit Evaluation(Context &context) : execution_(context) {}

    Result run(Expression input) {
        take(detail::measure(input, execution_));
        validate(input);
        bool pending = false;
        const bool primitive = input.kind() == Kind::Primitive;
        auto value = evaluate(std::move(input), pending);
        if (!pending && value.shape() == Shape{} && !(primitive && real_primitive_)) {
            const auto kind = value.kind();
            if (kind == Kind::Divide || kind == Kind::Multiply || kind == Kind::Add ||
                kind == Kind::Subtract || kind == Kind::NaryAdd || kind == Kind::Negate) {
                std::vector<Condition> premises;
                auto reduced = [&] {
                    detail::AssumptionScope scope(context(), conditions_);
                    return semantics::detail::Reasoning(context()).real_radical_form(value, premises);
                }();
                if (reduced) {
                    for (auto &premise : premises) append(std::move(premise));
                    return finish(std::move(*reduced));
                }
            }
            append({value, Property::ExtendedReal});
        }
        return finish(std::move(value));
    }

private:
    Context &context() { return execution_.context(); }

    void validate(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (calculus_call(value.kind()) && value.binding_scope()->domain != BindingDomain::Real)
            throw Failure{ErrorCode::InvalidArgument, "real evaluation requires real calculus coordinates"};
        for (std::size_t i = 0; i < value.child_count(); ++i) validate(take(value.child(i)));
    }

    bool unresolved(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.kind() == Kind::Derivative) {
            const auto body = take(value.child(0));
            if (body.symbolic_function() && body.child_count() == 1 &&
                same_structure(take(body.child(0)), *detail::binding_variable(value))) {
                detail::AssumptionScope scope(context(), conditions_);
                const auto slope = take(semantics::query(value, Property::Real, context()));
                if (slope.verdict() == Verdict::Proven && slope.conditions().empty()) return false;
            }
        }
        if (calculus_call(value.kind())) return true;
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (unresolved(take(value.child(i)))) return true;
        return false;
    }

    void append(Condition condition) {
        const auto proof = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::query(condition, context()));
        }();
        if (proof.conditions().empty()) {
            if (proof.verdict() == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "real evaluation premise is false"};
            if (proof.verdict() == Verdict::Proven) return;
        }
        for (const auto &old : conditions_) {
            take(execution_.step());
            if (take(semantics::detail::condition_equal(old, condition, execution_))) return;
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(std::move(condition));
    }

    Expression accept(Result result) {
        for (const auto &condition : result.conditions()) append(condition);
        return result.expression();
    }

    Result dispatch(const Expression &input) {
        switch (input.kind()) {
        case Kind::Derivative:
            return take(detail::differentiate_real_with_conditions(input, context()));
        case Kind::Primitive: {
            const auto *variable = detail::binding_variable(input);
            const auto body = take(input.child(input.binding_scope()->body_child));
            const auto point = take(input.child(1));
            const auto at = take(detail::structural_equal(*variable, point, execution_)) ? body :
                take(lmcas::substitute(body, take(rule(*variable, point, context())), context()));
            const auto real = take(semantics::query(at, Property::Real, context()));
            if (real.verdict() == Verdict::Disproven && real.conditions().empty())
                throw Failure{ErrorCode::Domain, "primitive integrand is outside the real domain"};
            auto result = take(primitive_detail::evaluate_primitive(input, context()));
            real_primitive_ = result.real;
            return std::move(result.value);
        }
        case Kind::Integral:
            return take(integrate(input, context()));
        case Kind::Limit: {
            auto result = take(limit(input, context()));
            if (auto *value = std::get_if<Result>(&result)) return std::move(*value);
            throw Failure{ErrorCode::Domain, "limit does not exist"};
        }
        default:
            return take(semantics::simplify(input, context()));
        }
    }

    Expression binder(Expression input) {
        const auto *variable = detail::binding_variable(input);
        const auto body_index = input.binding_scope()->body_child;
        {
            detail::AssumptionScope coordinate(context(), *variable, BindingDomain::Real);
            const auto real = take(semantics::query(take(input.child(body_index)), Property::Real, context()));
            if (real.verdict() == Verdict::Disproven && real.conditions().empty())
                throw Failure{ErrorCode::Domain, "real evaluation requires a real-valued function"};
        }
        // Limits and integrals can determine a whole expression before its inner
        // obligations; in particular an integral average need not have a primitive.
        std::optional<Result> first;
        if (input.kind() == Kind::Limit || input.kind() == Kind::Integral) {
            first = [&] {
                detail::AssumptionScope scope(context(), conditions_);
                return dispatch(input);
            }();
            if (first->kind() != ResultKind::Unevaluated) return accept(std::move(*first));
            if (!unresolved(take(input.child(body_index)))) return accept(std::move(*first));
        }

        Evaluation local(context());
        auto body = [&] {
            detail::AssumptionScope coordinate(context(), *variable, BindingDomain::Real);
            auto original = take(input.child(body_index));
            bool pending = false;
            return local.finish(unresolved(original) ?
                local.evaluate(std::move(original), pending) : std::move(original));
        }();
        std::vector<Condition> premises;
        premises.reserve(body.conditions().size());
        const bool at_point = input.kind() == Kind::Derivative || input.kind() == Kind::Primitive;
        for (auto condition : body.conditions()) {
            if (at_point) {
                const auto replacement = take(rule(*variable, take(input.child(1)), context()));
                condition = take(semantics::substitute(std::move(condition), replacement, context()));
            } else if (take(semantics::detail::condition_occurs_free(condition, *variable, execution_))) {
                // Coordinate premises belong to a neighborhood or interval.
                // Its binder remains the owner until that obligation is discharged.
                return first ? accept(std::move(*first)) : input;
            }
            premises.push_back(std::move(condition));
        }
        const bool changed = !take(detail::structural_equal(
            take(input.child(body_index)), body.expression(), execution_));
        const auto premise_count = conditions_.size();
        for (auto &condition : premises) append(std::move(condition));
        if (first && !changed && conditions_.size() == premise_count) return accept(std::move(*first));
        auto rebuilt = input;
        if (changed) {
            const auto *compound = detail::compound(*detail::ExpressionAccess::get(input));
            std::size_t index = 0;
            auto children = take(detail::map_children(compound->children, [&](const Expression &child) -> Outcome<Expression> {
                return index++ == body_index ? body.expression() : child;
            }));
            rebuilt = take(detail::rebuild_structure(input, std::move(children), execution_));
        }
        detail::AssumptionScope scope(context(), conditions_);
        return accept(dispatch(rebuilt));
    }

    Expression piecewise(Expression value, bool &pending) {
        detail::AssumptionScope premises(context(), conditions_);
        const auto selected = take(detail::select_piecewise(value, execution_));
        if (selected) return evaluate(take(value.child(*selected)), pending);
        std::vector<PiecewiseBranch> branches;
        std::optional<Expression> otherwise, path;
        std::vector<Condition> facts;
        const auto conjunction = [&](Expression predicate) {
            return path ? take(relations::logical_and(*path, std::move(predicate), context())) :
                std::move(predicate);
        };
        const auto branch = [&](const Expression &body, const Expression &guard) {
            Result result = [&] {
                detail::AssumptionScope scope(context(), facts);
                Evaluation local(context());
                try {
                    return local.run(body);
                } catch (const Failure &failure) {
                    if (failure.code != ErrorCode::Domain) throw;
                    return Access::result(ResultKind::Unevaluated, body, {});
                }
            }();
            std::vector<Condition> guarded;
            guarded.reserve(result.conditions().size());
            const auto zero = take(integer(0, context())), one = take(integer(1, context()));
            for (auto condition : result.conditions()) {
                auto premise = take(semantics::detail::guarded_condition(
                    std::move(condition), guard, zero, one, context()));
                if (!premise) {
                    pending |= unresolved(body);
                    return body;
                }
                guarded.push_back(std::move(*premise));
            }
            for (auto &condition : guarded) append(std::move(condition));
            pending |= unresolved(result.expression());
            return result.expression();
        };
        for (std::size_t i = 0; i + 1 < value.child_count(); i += 2) {
            const auto predicate = take(value.child(i + 1));
            const auto truth = [&] {
                detail::AssumptionScope scope(context(), facts);
                return take(detail::piecewise_condition(predicate, execution_));
            }();
            if (truth != Verdict::Disproven) {
                const auto guard = conjunction(predicate);
                facts.push_back({predicate, Property::Truth});
                auto result = branch(take(value.child(i)), guard);
                facts.pop_back();
                if (truth == Verdict::Proven) {
                    if (branches.empty()) return result;
                    otherwise = std::move(result);
                    break;
                }
                branches.push_back({std::move(result), predicate});
            }
            path = conjunction(take(relations::logical_not(predicate, context())));
            facts.push_back({predicate, Property::Truth, false});
        }
        if (!otherwise && value.child_count() % 2)
            otherwise = branch(take(value.child(value.child_count() - 1)), *path);
        if (branches.empty()) {
            if (otherwise) return std::move(*otherwise);
            throw Failure{ErrorCode::Domain, "piecewise has no matching branch"};
        }
        return take(lmcas::piecewise(std::move(branches), std::move(otherwise), context()));
    }

    Expression evaluate(Expression value, bool &pending) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.kind() == Kind::Piecewise) return piecewise(std::move(value), pending);
        if (calculus_call(value.kind())) {
            auto result = binder(std::move(value));
            pending = unresolved(result);
            return result;
        }
        if (value.binding_scope()) {
            pending = unresolved(value);
            return value;
        }
        const auto *compound = detail::compound(*detail::ExpressionAccess::get(value));
        if (compound && !compound->children.empty()) {
            bool changed = false;
            auto children = take(detail::map_children(compound->children, [&](const Expression &child) -> Outcome<Expression> {
                bool child_pending = false;
                auto result = evaluate(child, child_pending);
                pending |= child_pending;
                changed |= detail::ExpressionAccess::get(child) != detail::ExpressionAccess::get(result);
                return result;
            }));
            if (changed) value = take(detail::rebuild_structure(value, std::move(children), execution_));
        }
        if (pending) return value;
        detail::AssumptionScope scope(context(), conditions_);
        return accept(take(semantics::simplify(value, context())));
    }

    Result finish(Expression value) {
        take(detail::measure(value, execution_));
        auto count = detail::ExpressionAccess::get(value)->occurrences;
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, count));
        const auto kind = unresolved(value) ? ResultKind::Unevaluated :
            conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return Access::result(kind, std::move(value), std::move(conditions_));
    }

    detail::Execution execution_;
    bool real_primitive_ = false;
    std::vector<Condition> conditions_;
};
} // namespace

Outcome<Result> evaluate_real(Expression input, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> {
        try {
            return Evaluation(context).run(std::move(input));
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace lmcas::calculus

namespace lmcas::solve {
namespace {
using calculus::primitive_detail::take;
using Kind = ExpressionKind;

bool domain_constraints(const Expression &value, const Expression &variable,
    std::vector<Inequality> &constraints, detail::Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (auto n = value.number_properties()) return n->finite;
    if (value.kind() == Kind::Symbol) return take(detail::structural_equal(value, variable, execution));
    if (value.binding_scope() || value.precision()) return false;
    auto &context = execution.context();
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!domain_constraints(take(value.child(i)), variable, constraints, execution)) return false;

    const auto require = [&](Expression term, InequalityRelation relation) {
        take(execution.terms(1));
        constraints.push_back({std::move(term), relation});
    };
    const auto nonzero = [&](Expression term) {
        if (term.function() == Function::Sqrt) term = take(term.child(0));
        else if (term.kind() == Kind::Subtract) {
            const auto a = take(term.child(0)), b = take(term.child(1));
            // Both radicands are already restricted. Squaring is injective
            // on the two nonnegative square roots.
            if (a.function() == Function::Sqrt && b.function() == Function::Sqrt)
                term = take(subtract(take(a.child(0)), take(b.child(0)), context));
        }
        require(take(power(term, take(integer(2, context)), context)), InequalityRelation::Greater);
    };
    switch (value.kind()) {
    case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Negate:
    case Kind::NaryAdd: case Kind::NaryMultiply: return true;
    case Kind::Divide:
        nonzero(take(value.child(1)));
        return true;
    case Kind::Power: {
        const auto exponent = take(value.child(1)).number_properties();
        if (!exponent || !exponent->integer) return false;
        if (exponent->signbit || exponent->zero) nonzero(take(value.child(0)));
        return true;
    }
    case Kind::Call: break;
    default: return false;
    }
    if (!value.function()) return false;
    switch (*value.function()) {
    case Function::Abs: case Function::Exp: case Function::Sin: case Function::Cos:
    case Function::Atan: case Function::Sinh: case Function::Cosh: case Function::Tanh:
    case Function::Floor: case Function::Ceil: case Function::Sign: return true;
    case Function::Sqrt:
        require(take(value.child(0)), InequalityRelation::GreaterEqual);
        return true;
    case Function::Ln: case Function::Log10: case Function::Log:
        require(take(value.child(0)), InequalityRelation::Greater);
        if (value.function() == Function::Log) {
            auto base = take(value.child(1));
            require(base, InequalityRelation::Greater);
            nonzero(take(subtract(base, take(integer(1, context)), context)));
        }
        return true;
    default: return false;
    }
}
} // namespace

Outcome<std::optional<SolutionRegion>> real_domain(Expression formula, const Expression &variable,
    std::vector<semantics::Condition> &premises, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<SolutionRegion>> {
        try {
            detail::Execution execution(context);
            take(detail::measure(formula, execution));
            if (!variable || variable.kind() != Kind::Symbol)
                return Failure{ErrorCode::InvalidArgument, "real domain requires a variable"};
            std::vector<Inequality> constraints;
            if (!domain_constraints(formula, variable, constraints, execution))
                return std::optional<SolutionRegion>{};
            return std::optional<SolutionRegion>{
                take(inequality_region(constraints, variable, nullptr, premises, context))};
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::solve
