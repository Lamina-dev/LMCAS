#include <lmcas/algebra.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>

#include "semantics/piecewise_internal.hpp"
#include "semantics/guarded_conditions.hpp"
#include "calculus/limits/internal.hpp"
#include "primitive.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
#include "core/profile.hpp"

namespace lmcas::calculus {
namespace {
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using primitive_detail::EvaluatedPrimitive;
using primitive_detail::PrimitiveForm;
using primitive_detail::PrimitiveParts;
using primitive_detail::RealPrimitiveWork;
using primitive_detail::Unsupported;
using primitive_detail::take;

class PrimitiveEvaluation {
public:
    PrimitiveEvaluation(Context &context, Expression variable, BindingDomain domain)
        : execution_(context), variable_(std::move(variable)), domain_(domain),
          zero_(take(integer(0, context))), one_(take(integer(1, context))) {}

    EvaluatedPrimitive run(const Expression &input) {
        const auto body = take(input.child(0)), point = take(input.child(1));
        const auto point_domain = domain_ == BindingDomain::Real ? Property::Real : Property::Finite;
        if (take(semantics::query(point, point_domain, context())).verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "primitive argument is outside its binding domain"};
        const bool identity = same(point, variable_);
        std::optional<Rule> replacement;
        if (!identity) replacement = take(rule(variable_, point, context()));
        const auto at_point = identity ? body : take(substitute(body, *replacement, context()));
        if (take(semantics::query(at_point, Property::Defined, context())).verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "primitive integrand is undefined at its argument"};
        Expression output = input;
        bool real, preserve;
        {
            detail::AssumptionScope scope(context(), variable_, domain_);
            root_ = &scope;
            auto result = integrate(body);
            real = result.real;
            preserve = identity && result.parts.form == PrimitiveForm::Preserve;
            output = finish(std::move(result.parts));
        }
        if (same(output, input) && conditions_.empty())
            return {publish(std::move(output))};
        // Ambient facts can be shadowed by the binder; reuse only unscoped premises.
        if (identity && !context().assumptions() &&
            !detail::AssumptionScope::current(context()) &&
            !semantics::detail::ScopedFacts::current(context())) {
            auto local_conditions = std::move(conditions_);
            conditions_.clear();
            require(point, point_domain);
            take(execution_.terms(conditions_.size() + local_conditions.size()));
            conditions_.reserve(conditions_.size() + local_conditions.size());
            for (auto &condition : local_conditions) conditions_.push_back(std::move(condition));
            return {publish(preserve ? std::move(output) : normal(std::move(output))), real};
        }
        if (replacement) output = take(substitute(std::move(output), *replacement, context()));
        auto local_conditions = std::move(conditions_);
        conditions_.clear();
        require(point, domain_ == BindingDomain::Real ? Property::Real : Property::Finite);
        try {
            for (auto &condition : local_conditions) {
                if (replacement) condition = take(semantics::substitute(std::move(condition), *replacement, context()));
                append(std::move(condition));
            }
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
            conditions_.clear();
            return {publish(input)};
        }
        return {publish(preserve ? std::move(output) : normal(std::move(output))), real};
    }

private:
    struct Integrated {
        PrimitiveParts parts;
        bool real = false;
    };

    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    bool same(const Expression &left, const Expression &right) {
        return take(detail::structural_equal(left, right, execution_));
    }
    bool depends(const Expression &value) {
        return take(detail::occurs_free(value, variable_, execution_));
    }
    void append(Condition condition) {
        step();
        const auto verdict = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            const auto proof = take(semantics::query(condition, context()));
            return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
        }();
        if (verdict != Verdict::Undetermined) {
            if (verdict == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "primitive domain condition is false"};
            return;
        }
        for (const auto &old : conditions_) {
            if (!take(semantics::detail::condition_equal(old, condition, execution_, false))) continue;
            if (old.truth != condition.truth)
                throw Failure{ErrorCode::Domain, "primitive domain conditions conflict"};
            return;
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(std::move(condition));
    }
    void require(const Expression &value, Property property) { append({value, property, true}); }
    Expression normal(Expression value) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::simplify(value, context()));
        }();
        for (const auto &condition : result.conditions()) append(condition);
        return result.expression();
    }
    Expression arithmetic(Kind kind, Expression left, Expression right) {
        // Rechecking each algebraic logarithm here expands an already certified field trace.
        if (detail::ExpressionAccess::get(left)->has_algebraic || detail::ExpressionAccess::get(right)->has_algebraic)
            return take(detail::make_compound(kind, {std::move(left), std::move(right)}, 0, 0, 0, execution_));
        return normal(take(detail::binary(kind, std::move(left), std::move(right), execution_)));
    }
    Expression negative(Expression value) {
        if (detail::ExpressionAccess::get(value)->has_algebraic)
            return take(detail::make_compound(Kind::Negate, std::move(value), 0, 0, 0, execution_));
        return normal(take(negate(std::move(value), context())));
    }
    Expression partial_sum(Kind kind, Expression left, Expression right) {
        if (kind == Kind::Subtract && !left.precision() && PrimitiveParts::zero(left))
            return negative(std::move(right));
        if (kind == Kind::Subtract && left.kind() == Kind::Add && same(take(left.child(0)), right))
            return take(left.child(1));
        return arithmetic(kind, std::move(left), std::move(right));
    }
    Expression residual(Kind kind, Expression left, Expression right) {
        if (kind == Kind::Subtract && !left.precision() && same(left, right)) {
            detail::AssumptionScope scope(context(), conditions_);
            const auto proof = take(semantics::query(left, Property::Finite, context()));
            if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return zero_;
        }
        auto value = take(detail::make_compound(kind, {std::move(left), std::move(right)}, 0, 0, 0, execution_));
        if (value.precision()) return value;
        const auto reduced = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::detail::polynomial_normal_form(value, context()));
        }();
        for (const auto &condition : reduced.conditions()) append(condition);
        return reduced.expression();
    }
    Expression held(Expression value) {
        return take(lmcas::primitive(std::move(value), {variable_, variable_, domain_}, context()));
    }
    Expression finish(PrimitiveParts parts) {
        if (PrimitiveParts::zero(parts.remainder)) return std::move(parts.primitive);
        auto remainder = held(std::move(parts.remainder));
        return PrimitiveParts::zero(parts.primitive) ? std::move(remainder) :
            arithmetic(Kind::Add, std::move(parts.primitive), std::move(remainder));
    }
    bool unresolved(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.kind() == Kind::Primitive) return true;
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (unresolved(take(value.child(i)))) return true;
        return false;
    }
    Result publish(Expression value) {
        take(detail::measure(value, execution_));
        auto count = detail::ExpressionAccess::get(value)->occurrences;
        for (const auto &condition : conditions_) {
            step();
            take(semantics::detail::measure_condition(condition, execution_, count));
        }
        const auto kind = unresolved(value) ? ResultKind::Unevaluated :
            conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions_));
    }

    struct Coefficients {
        std::vector<Rule> restore;
        std::vector<Condition> facts;
    };
    Expression lift(const Expression &value, const Expression &source, Coefficients &coefficients) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (!value.precision() || value.binding_scope()) return value;
        if (value.kind() == Kind::Approximate || value.kind() == Kind::RoundResult) throw Unsupported{};
        if (const auto *number = detail::number(value)) {
            if (!number->is_finite()) throw Failure{ErrorCode::Domain, "primitive coefficient must be finite"};
            for (const auto &replacement : coefficients.restore)
                if (same(replacement.right(), value)) return replacement.left();
            const auto name = "primitive_coefficient" + std::to_string(coefficients.restore.size());
            auto parameter = take(detail::fresh_variable(name, {&source, &variable_}, execution_));
            take(execution_.terms(coefficients.restore.size() + 1));
            coefficients.restore.push_back(take(rule(parameter, value, context())));
            const auto actual = take(detail::make_number(number->exact_value(execution_), execution_));
            coefficients.facts.push_back({parameter, Property::Real, true});
            coefficients.facts.push_back({parameter, Property::Integer, number->is_integer()});
            coefficients.facts.push_back({parameter, Property::Nonzero, !number->is_zero()});
            if (!number->is_zero())
                coefficients.facts.push_back({parameter, Property::Positive, !number->is_negative()});
            coefficients.facts.push_back({
                take(subtract(parameter, actual, context())), Property::Nonzero, false});
            take(execution_.terms(coefficients.facts.size()));
            return parameter;
        }
        const auto *node = detail::ExpressionAccess::get(value);
        const auto &children = std::get<detail::Compound>(node->payload).children;
        auto mapped = take(detail::map_children(children, [&](const Expression &child) -> Outcome<Expression> {
            return lift(child, source, coefficients);
        }));
        return take(detail::rebuild_structure(value, std::move(mapped), execution_));
    }
    Expression restore(Expression value, const Coefficients &coefficients) {
        return coefficients.restore.empty() ? std::move(value) :
            normal(take(substitute(std::move(value), coefficients.restore, context())));
    }
    std::optional<Integrated> candidate(const Expression &value, bool whole_only = false) {
        LMCAS_PROFILE_SCOPE(PrimitiveCandidate);
        if (domain_ != BindingDomain::Real) return {};
        Coefficients coefficients;
        const auto condition_count = conditions_.size();
        try {
            auto input = lift(value, value, coefficients);
            RealPrimitiveWork work(context());
            std::optional<PrimitiveParts> parts;
            {
                detail::AssumptionScope existing(context(), conditions_);
                detail::AssumptionScope lifted(context(), coefficients.facts);
                if (whole_only) {
                    work.variable(variable_);
                    parts = work.whole_primitive(input, variable_);
                    if (!parts) return {};
                } else parts = work.primitive_parts(input, variable_);
            }
            if (!coefficients.restore.empty()) parts->form = PrimitiveForm::Simplify;
            parts->primitive = restore(std::move(parts->primitive), coefficients);
            if (!coefficients.restore.empty())
                parts->remainder = take(substitute(std::move(parts->remainder), coefficients.restore, context()));
            if (value.precision() && !parts->primitive.precision() && !PrimitiveParts::zero(parts->primitive)) {
                // A participating unit retains precision while integer exponents stay exact.
                auto unit = take(approximate(one_, value.precision(), context()));
                parts->primitive = arithmetic(Kind::Multiply, std::move(unit), std::move(parts->primitive));
            }
            if (parts->stalled()) throw Unsupported{};
            if (coefficients.restore.empty()) {
                auto conditions = work.release_conditions();
                take(execution_.terms(conditions_.size() + conditions.size()));
                conditions_.reserve(conditions_.size() + conditions.size());
                for (auto &condition : conditions) conditions_.push_back(std::move(condition));
                // The real chart applies unchanged only before coefficient restoration.
                return Integrated{std::move(*parts), true};
            }
            for (auto condition : work.release_conditions()) {
                condition = take(semantics::substitute(std::move(condition), coefficients.restore, context()));
                if (!condition.scope) condition.subject = normal(std::move(condition.subject));
                append(std::move(condition));
            }
            return Integrated{std::move(*parts)};
        } catch (const Unsupported &) {
            conditions_.erase(conditions_.begin() + condition_count, conditions_.end());
            return {};
        } catch (const Failure &failure) {
            conditions_.erase(conditions_.begin() + condition_count, conditions_.end());
            // Candidate real-domain premises select a local formula; the
            // public task also carries complex-valued and unresolved inputs.
            if (failure.code == ErrorCode::Domain) return {};
            throw;
        }
    }

    Expression conjunction(const std::optional<Expression> &path, Expression predicate) {
        return path ? take(relations::logical_and(*path, std::move(predicate), context())) : std::move(predicate);
    }
    Expression branch(const Expression &value, const Expression &guard) {
        const auto count = conditions_.size();
        std::optional<Expression> result;
        try {
            const std::vector<Condition> selected{{guard, Property::Truth}};
            {
                detail::AssumptionScope scope(context(), selected);
                result = finish(integrate(value).parts);
            }
            std::vector<Condition> local;
            local.reserve(conditions_.size() - count);
            for (std::size_t i = count; i < conditions_.size(); ++i)
                local.push_back(std::move(conditions_[i]));
            conditions_.erase(conditions_.begin() + count, conditions_.end());
            for (auto &condition : local) {
                auto guarded = take(semantics::detail::guarded_condition(
                    std::move(condition), guard, zero_, one_, context()));
                if (!guarded) throw Unsupported{};
                append(std::move(*guarded));
            }
        } catch (const Unsupported &) {
            conditions_.erase(conditions_.begin() + count, conditions_.end());
            return held(value);
        } catch (const Failure &failure) {
            conditions_.erase(conditions_.begin() + count, conditions_.end());
            if (failure.code == ErrorCode::Domain) return held(value);
            throw;
        }
        return std::move(*result);
    }
    std::optional<Expression> piecewise_join(const Expression &source,
        Expression first, Expression otherwise) {
        if (unresolved(first) || unresolved(otherwise)) return {};
        const auto predicate = take(source.child(1));
        if (predicate.kind() != Kind::Relation ||
            predicate.relation_op() == RelationOp::Equal ||
            predicate.relation_op() == RelationOp::NotEqual) return {};
        const auto difference = take(subtract(take(predicate.child(0)), take(predicate.child(1)), context()));
        const auto coefficients = take(algebra::coefficients(
            difference, variable_, algebra::CoefficientDomain::Symbolic, context()));
        if (!coefficients || coefficients->coefficients.size() != 2) return {};
        const auto proven = [&](const Condition &condition) {
            const auto proof = take(semantics::query(condition, context()));
            return proof.verdict() == Verdict::Proven && proof.conditions().empty();
        };
        for (const auto &condition : coefficients->conditions)
            if (!proven(condition)) return {};
        const auto &slope = coefficients->coefficients[1];
        if (!proven({slope, Property::Nonzero})) return {};
        const auto boundary = arithmetic(Kind::Divide, negative(coefficients->coefficients[0]), slope);
        if (!proven({boundary, Property::Real})) return {};
        const auto defined = [&] {
            const auto point = take(relations::relation(RelationOp::Equal, variable_, boundary, context()));
            const std::vector<Condition> point_condition{{point, Property::Truth}};
            detail::AssumptionScope at_boundary(context(), point_condition);
            return take(semantics::query(source, Property::Defined, context()));
        }();
        if (!defined.conditions().empty() || defined.verdict() == Verdict::Undetermined) return {};
        if (defined.verdict() == Verdict::Proven) {
            const auto continuity = take(continuity_at(source, variable_, boundary, context()));
            if (!continuity || *continuity != Continuity::Continuous) return {};
            const auto below = take(detail::predicate_near(predicate,
                {variable_, boundary, domain_, LimitDirection::FromBelow}, context()));
            const auto above = take(detail::predicate_near(predicate,
                {variable_, boundary, domain_, LimitDirection::FromAbove}, context()));
            if (!((below == Verdict::Proven && above == Verdict::Disproven) ||
                  (below == Verdict::Disproven && above == Verdict::Proven))) return {};
            const auto endpoint = [&](const Expression &body, LimitDirection side) -> std::optional<Expression> {
                const auto result = take(limit(take(lmcas::limit(
                    body, {variable_, boundary, domain_, side}, context())), context()));
                const auto *value = std::get_if<Result>(&result);
                if (!value || value->kind() != ResultKind::Value || !value->conditions().empty() ||
                    !proven({value->expression(), Property::Finite})) return {};
                return value->expression();
            };
            const auto left = endpoint(first, below == Verdict::Proven ?
                LimitDirection::FromBelow : LimitDirection::FromAbove);
            const auto right = endpoint(otherwise, below == Verdict::Proven ?
                LimitDirection::FromAbove : LimitDirection::FromBelow);
            if (!left || !right) return {};
            otherwise = arithmetic(Kind::Add, std::move(otherwise),
                arithmetic(Kind::Subtract, *left, *right));
        }
        return take(piecewise({{std::move(first), predicate}}, std::move(otherwise), context()));
    }
    Integrated piecewise_primitive(const Expression &value) {
        const auto selected = take(detail::select_piecewise(value, execution_));
        if (selected) return integrate(take(value.child(*selected)));
        bool moving = false;
        for (std::size_t i = 1; i < value.child_count(); i += 2)
            moving |= depends(take(value.child(i)));
        if (moving) {
            if (domain_ != BindingDomain::Real || value.child_count() != 3) return {{zero_, value}};
            const auto count = conditions_.size();
            try {
                const auto predicate = take(value.child(1));
                auto first = branch(take(value.child(0)), predicate);
                auto otherwise = branch(take(value.child(2)), take(relations::logical_not(predicate, context())));
                if (auto joined = piecewise_join(value, std::move(first), std::move(otherwise)))
                    return {{std::move(*joined), zero_}};
            } catch (const Unsupported &) {
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
            conditions_.erase(conditions_.begin() + count, conditions_.end());
            return {{zero_, value}};
        }
        std::vector<PiecewiseBranch> branches;
        std::vector<Condition> facts;
        std::optional<Expression> otherwise, path;
        const auto pairs = value.child_count() / 2;
        take(execution_.terms(pairs));
        branches.reserve(pairs);
        for (std::size_t i = 0; i < pairs; ++i) {
            step();
            const auto predicate = take(value.child(2 * i + 1));
            const auto truth = [&] {
                detail::AssumptionScope scope(context(), facts);
                return take(detail::piecewise_condition(predicate, execution_));
            }();
            if (truth != Verdict::Disproven) {
                auto guard = conjunction(path, predicate);
                auto result = branch(take(value.child(2 * i)), guard);
                if (truth == Verdict::Proven) {
                    if (branches.empty()) return {{std::move(result), zero_}};
                    otherwise = std::move(result);
                    return {{take(piecewise(std::move(branches), std::move(otherwise), context())), zero_}};
                }
                branches.push_back({std::move(result), predicate});
            }
            path = conjunction(path, take(relations::logical_not(predicate, context())));
            facts.push_back({predicate, Property::Truth, false});
        }
        if (value.child_count() % 2) {
            const auto fallback = take(value.child(value.child_count() - 1));
            otherwise = path ? branch(fallback, *path) : finish(integrate(fallback).parts);
        }
        if (branches.empty()) {
            if (otherwise) return {{std::move(*otherwise), zero_}};
            throw Failure{ErrorCode::Domain, "primitive piecewise has no active branch"};
        }
        return {{take(piecewise(std::move(branches), std::move(otherwise), context())), zero_}};
    }
    Integrated integrate(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.kind() == Kind::Piecewise) return piecewise_primitive(value);
        if (value.shape() && value.shape()->kind != ShapeKind::Scalar) throw Unsupported{};
        if (take(semantics::query(value, Property::Defined, context())).verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "primitive integrand is undefined"};
        if (!depends(value)) {
            require(value, Property::Finite);
            return {{arithmetic(Kind::Multiply, value, variable_), zero_},
                domain_ == BindingDomain::Real && value.number_properties().has_value()};
        }
        if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
            const auto left = take(value.child(0)), right = take(value.child(1));
            const bool left_constant = !depends(left), right_constant = !depends(right);
            if (right_constant || (left_constant && value.kind() == Kind::Multiply)) {
                const auto &coefficient = right_constant ? right : left;
                require(coefficient, Property::Finite);
                if (value.kind() == Kind::Divide) require(coefficient, Property::Nonzero);
                auto result = integrate(right_constant ? left : right);
                auto &parts = result.parts;
                if (parts.stalled()) return {{zero_, value}};
                if (!detail::ExpressionAccess::get(parts.primitive)->has_algebraic)
                    parts.form = PrimitiveForm::Simplify;
                if (parts.primitive.precision() || !PrimitiveParts::zero(parts.primitive))
                    parts.primitive = right_constant ?
                        arithmetic(value.kind(), std::move(parts.primitive), coefficient) :
                        arithmetic(value.kind(), coefficient, std::move(parts.primitive));
                parts.scale_remainder(value.kind(), coefficient, right_constant, execution_);
                result.real = result.real && coefficient.number_properties().has_value();
                return result;
            }
        }
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
            if (auto result = candidate(value, true)) return std::move(*result);
            auto left = integrate(take(value.child(0))), right = integrate(take(value.child(1)));
            left.parts.accumulate(std::move(right.parts), value.kind(), execution_,
                [&](Expression a, Expression b) { return partial_sum(value.kind(), std::move(a), std::move(b)); },
                [&](Expression a, Expression b) { return residual(value.kind(), std::move(a), std::move(b)); });
            if (left.parts.stalled()) return {{zero_, value}};
            left.real = left.real && right.real;
            return left;
        }
        if (value.kind() == Kind::Negate) {
            auto result = integrate(take(value.child(0)));
            if (result.parts.stalled()) return {{zero_, value}};
            result.parts.primitive = negative(std::move(result.parts.primitive));
            result.parts.negate_remainder(execution_);
            return result;
        }
        const bool shared = detail::AssumptionScope::current(context()) == root_;
        if (shared && previous_ && previous_->conditions == conditions_.size() && same(previous_->input, value))
            return previous_->result;
        auto result = candidate(value);
        if (!result) result = Integrated{{zero_, value}};
        if (shared) previous_ = Decomposition{value, *result, conditions_.size()};
        return std::move(*result);
    }

    struct Decomposition {
        Expression input;
        Integrated result;
        std::size_t conditions;
    };
    const detail::AssumptionScope *root_ = nullptr;
    std::optional<Decomposition> previous_;
    detail::Execution execution_;
    Expression variable_;
    BindingDomain domain_;
    Expression zero_;
    Expression one_;
    std::vector<Condition> conditions_;
};
} // namespace

Outcome<EvaluatedPrimitive> primitive_detail::evaluate_primitive(Expression input, Context &context) {
    return detail::guarded([&]() -> Outcome<EvaluatedPrimitive> {
        try {
            detail::Execution execution(context);
            take(detail::measure(input, execution));
            if (input.kind() != Kind::Primitive)
                return Failure{ErrorCode::InvalidArgument, "antiderivative requires a Primitive expression"};
            if (input.shape() && input.shape()->kind != ShapeKind::Scalar)
                return Failure{ErrorCode::InvalidArgument, "antiderivative requires a scalar expression"};
            const auto binding = *input.binding_scope();
            auto variable = take(symbol(binding.variable, context));
            PrimitiveEvaluation work(context, std::move(variable), binding.domain);
            return work.run(input);
        } catch (const Unsupported &) {
            return EvaluatedPrimitive{semantics::detail::SemanticAccess::result(ResultKind::Unevaluated, input, {})};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<Result> antiderivative(Expression input, Context &context) {
    auto result = primitive_detail::evaluate_primitive(std::move(input), context);
    if (!result) return result.error();
    return std::move(result).value().value;
}

Outcome<Result> antiderivative(Expression value, Expression variable, Context &context) {
    auto input = lmcas::primitive(std::move(value), {variable, variable, BindingDomain::Real}, context);
    if (!input) return input.error();
    return antiderivative(std::move(input).value(), context);
}
} // namespace lmcas::calculus
