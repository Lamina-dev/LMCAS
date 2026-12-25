#include <lmcas/relations.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/collections.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/rules.hpp>

#include "core/expression_internal.hpp"
#include "equations/inequalities_internal.hpp"
#include "real_order.hpp"
#include "relations_internal.hpp"
#include "internal.hpp"
#include "units/quantity_internal.hpp"
#include "piecewise_internal.hpp"
#include "scope.hpp"

namespace lmcas {
namespace {
using detail::Execution;
using detail::Kind;
using semantics::Property;
using semantics::Verdict;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
Verdict verdict(bool value) { return value ? Verdict::Proven : Verdict::Disproven; }
Verdict opposite(Verdict value) {
    return value == Verdict::Undetermined ? value : verdict(value == Verdict::Disproven);
}
Verdict conjunction(Verdict left, Verdict right) {
    if (left == Verdict::Disproven || right == Verdict::Disproven) return Verdict::Disproven;
    if (left == Verdict::Undetermined || right == Verdict::Undetermined) return Verdict::Undetermined;
    return Verdict::Proven;
}
bool ordered(RelationOp operation) {
    return operation != RelationOp::Equal && operation != RelationOp::NotEqual;
}
const detail::Children &children(const Expression &value) {
    return detail::compound(*detail::ExpressionAccess::get(value))->children;
}

template<class T, class F> Outcome<T> checked(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<T> {
        try {
            Execution execution(context);
            take(execution.step());
            return call(execution);
        } catch (const Failure &failure) { return failure; }
    });
}

class Reasoning {
public:
    explicit Reasoning(Execution &execution) : facts_(execution.context()), execution_(execution) {}

    Verdict defined(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.kind() == Kind::Quantifier) {
            try { return quantified(value, true); }
            catch (const Failure &failure) {
                if (failure.code == ErrorCode::Domain) return Verdict::Disproven;
                throw;
            }
        }
        if (value.kind() == Kind::Piecewise) {
            auto selected = detail::select_piecewise(value, execution_);
            if (!selected) {
                if (selected.error().code == ErrorCode::Domain) return Verdict::Disproven;
                throw selected.error();
            }
            if (!selected.value()) return Verdict::Undetermined;
            return defined(take(value.child(*selected.value())));
        }
        if (!value.shape()) return Verdict::Undetermined;
        if (value.shape()->kind != ShapeKind::Proposition)
            throw Failure{ErrorCode::InvalidArgument, "proposition required"};
        const auto &args = children(value);
        if (value.kind() == Kind::Membership) {
            if (args[1].kind() == Kind::FiniteSet) return Verdict::Proven;
            if (args[1].kind() == Kind::SetBuilder) {
                const auto &parts = children(args[1]);
                const auto member = take(sets::contains(parts[1], args[0], context())).verdict();
                if (member != Verdict::Proven) return opposite(member);
                const auto bound = take(substitute(parts[0], take(rule(*detail::binding_variable(args[1]),
                    args[0], context())), context()));
                return query(bound, Property::Defined);
            }
            if (const auto domain = args[1].number_domain();
                domain && (*domain == NumberDomain::Expressions || *domain == NumberDomain::NumericExpressions ||
                           (args[0].shape() && args[0].shape()->kind != ShapeKind::Scalar)))
                return Verdict::Proven;
        }
        Verdict result = Verdict::Proven;
        if (value.kind() == Kind::LogicalNot) return query(args[0], Property::Defined);
        if (value.kind() == Kind::LogicalAnd || value.kind() == Kind::LogicalOr ||
            value.kind() == Kind::LogicalImplies) {
            const auto left_domain = query(args[0], Property::Defined);
            if (left_domain == Verdict::Disproven) return left_domain;
            if (left_domain == Verdict::Proven) {
                const auto left = truth(args[0]);
                if (((value.kind() == Kind::LogicalAnd || value.kind() == Kind::LogicalImplies) &&
                     left == Verdict::Disproven) ||
                    (value.kind() == Kind::LogicalOr && left == Verdict::Proven))
                    return Verdict::Proven;
                if (left != Verdict::Undetermined) return query(args[1], Property::Defined);
            }
            return query(args[1], Property::Defined) == Verdict::Proven ?
                left_domain : Verdict::Undetermined;
        }
        for (const auto &arg : args)
            result = conjunction(result, query(arg, Property::Defined));
        if (result == Verdict::Disproven) return result;
        if (value.kind() == Kind::Relation && ordered(*value.relation_op())) {
            if (detail::ExpressionAccess::get(args[0])->has_quantity ||
                detail::ExpressionAccess::get(args[1])->has_quantity) {
                const auto left_dimension = take(units::dimension_of(args[0], context()));
                const auto right_dimension = take(units::dimension_of(args[1], context()));
                if (!left_dimension || !right_dimension) return Verdict::Undetermined;
                if (take(units::compare(*left_dimension, *right_dimension, context())) != 0)
                    return Verdict::Disproven;
            }
            for (const auto &arg : args)
                result = conjunction(result, query(arg, Property::ExtendedReal));
        } else if (value.kind() == Kind::Membership &&
                   (args[1].kind() == Kind::Interval || args[1].kind() == Kind::IntervalUnion)) {
            if (!args[0].shape()) return Verdict::Undetermined;
            if (args[0].shape()->kind != ShapeKind::Scalar) return Verdict::Disproven;
            result = conjunction(result, query(args[0], Property::ExtendedReal));
        }
        return result;
    }

    Verdict truth(const Expression &value) {
        const auto declared = take(semantics::detail::assumed_truth(value, context()));
        const auto inferred = truth_value(value);
        if (!declared) return inferred;
        if (value.kind() == Kind::Relation && ordered(*value.relation_op()) &&
            inferred == Verdict::Undetermined && defined(value) != Verdict::Proven) return inferred;
        const auto asserted = verdict(*declared);
        if (inferred != Verdict::Undetermined && inferred != asserted)
            throw Failure{ErrorCode::ConflictingRules, "contradictory proposition hypotheses"};
        return asserted;
    }
    Verdict predicate_truth(const Expression &value) {
        if (const auto boolean = take(detail::boolean_value(value, execution_))) return verdict(*boolean);
        if (value.shape() && value.shape()->kind == ShapeKind::Scalar) {
            const auto simplified = take(semantics::simplify(value, context()));
            if (simplified.kind() != semantics::ResultKind::Value) return Verdict::Undetermined;
            if (const auto boolean = take(detail::boolean_value(simplified.expression(), execution_)))
                return verdict(*boolean);
            if (detail::number(simplified.expression()))
                throw Failure{ErrorCode::Domain, "numeric predicate must be zero or one"};
            return Verdict::Undetermined;
        }
        return truth(value);
    }

    Verdict truth_value(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (value.kind() == Kind::Quantifier) return quantified(value, false);
        if (value.kind() == Kind::Piecewise) {
            const auto selected = take(detail::select_piecewise(value, execution_));
            return selected ? truth(take(value.child(*selected))) : Verdict::Undetermined;
        }
        if (!value.shape()) return Verdict::Undetermined;
        if (value.shape()->kind != ShapeKind::Proposition)
            throw Failure{ErrorCode::InvalidArgument, "proposition required"};
        const auto &args = children(value);
        if (value.kind() == Kind::LogicalNot) return opposite(truth(args[0]));
        if (value.kind() == Kind::LogicalAnd || value.kind() == Kind::LogicalOr ||
            value.kind() == Kind::LogicalImplies) {
            const auto left = truth(args[0]);
            if (value.kind() == Kind::LogicalAnd && left == Verdict::Disproven) return left;
            if (value.kind() == Kind::LogicalImplies && left == Verdict::Disproven) return Verdict::Proven;
            if (value.kind() == Kind::LogicalOr && left == Verdict::Proven) return left;
            if (left == Verdict::Undetermined &&
                (query(args[0], Property::Defined) != Verdict::Proven ||
                 query(args[1], Property::Defined) != Verdict::Proven))
                return Verdict::Undetermined;
            const auto right = truth(args[1]);
            if (value.kind() == Kind::LogicalImplies)
                return opposite(conjunction(left, opposite(right)));
            return value.kind() == Kind::LogicalAnd ? conjunction(left, right) :
                opposite(conjunction(opposite(left), opposite(right)));
        }
        const auto domain = defined(value);
        if (domain == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "proposition has an undefined operand or domain"};
        if (domain == Verdict::Undetermined) return domain;
        switch (value.kind()) {
        case Kind::Relation: {
            const auto operation = *value.relation_op();
            if (!ordered(operation)) {
                const auto result = equal(args[0], args[1]);
                return operation == RelationOp::Equal ? result : opposite(result);
            }
            return compare(args[0], args[1], operation);
        }
        case Kind::Membership: return contains(args[1], args[0]);
        default: break;
        }
        throw Failure{ErrorCode::InvalidArgument, "proposition required"};
    }

    Verdict compare(const Expression &left, const Expression &right, RelationOp operation) {
        const auto order = take(detail::compare_real_values(left, right, execution_));
        if (!order) {
            if (query(left, Property::Finite) != Verdict::Proven ||
                query(right, Property::Finite) != Verdict::Proven) return Verdict::Undetermined;
            const bool reverse = operation == RelationOp::Less || operation == RelationOp::LessEqual;
            const auto property = operation == RelationOp::Less || operation == RelationOp::Greater ?
                Property::Positive : Property::Nonnegative;
            return difference_property(reverse ? right : left, reverse ? left : right, property);
        }
        switch (operation) {
        case RelationOp::Less: return verdict(*order < 0);
        case RelationOp::LessEqual: return verdict(*order <= 0);
        case RelationOp::Greater: return verdict(*order > 0);
        case RelationOp::GreaterEqual: return verdict(*order >= 0);
        default: throw Failure{ErrorCode::InternalInvariant, "ordered relation required"};
        }
    }
private:
    Verdict quantified(const Expression &value, bool defined_only) {
        const auto &args = children(value);
        const auto &variable = *detail::binding_variable(value);
        const bool universal = value.quantifier_type() == QuantifierType::ForAll;
        auto domain = args[1];
        if (domain.kind() == Kind::SetBuilder) {
            auto normalized = take(sets::normalize(domain, context()));
            if (normalized) domain = std::move(*normalized);
        }
        if (domain.kind() == Kind::FiniteSet) {
            bool unknown = false;
            for (const auto &element : children(domain)) {
                take(execution_.step());
                const auto predicate = take(substitute(args[0],
                    take(rule(variable, element, context())), context()));
                const auto decision = predicate_truth(predicate);
                if (defined_only) {
                    const auto valid = detail::number(predicate) ? Verdict::Proven : defined(predicate);
                    if (valid == Verdict::Disproven) return valid;
                    unknown = unknown || valid == Verdict::Undetermined;
                } else unknown = unknown || decision == Verdict::Undetermined;
                if ((universal && decision == Verdict::Disproven) ||
                    (!universal && decision == Verdict::Proven))
                    return defined_only ? (unknown ? Verdict::Undetermined : Verdict::Proven) : decision;
            }
            if (unknown) return Verdict::Undetermined;
            return defined_only ? Verdict::Proven : verdict(universal);
        }
        if (domain.number_domain() == NumberDomain::Reals || domain.kind() == Kind::Interval ||
            domain.kind() == Kind::IntervalUnion) {
            auto decision = take(solve::inequality_detail::real_quantifier(value, defined_only, context()));
            if (decision) return *decision;
        }
        Verdict predicate;
        Verdict valid;
        {
            detail::AssumptionScope scope(context(), variable, BindingDomain::Value);
            predicate = predicate_truth(args[0]);
            valid = detail::number(args[0]) ? Verdict::Proven : defined(args[0]);
        }
        if (valid == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "quantifier predicate is undefined"};
        if (defined_only) return valid;
        if ((universal && predicate == Verdict::Proven) ||
            (!universal && predicate == Verdict::Disproven)) return predicate;
        if (predicate == Verdict::Undetermined) return predicate;
        const auto empty = take(sets::is_empty(domain, context())).verdict();
        if (empty == Verdict::Proven) return verdict(universal);
        if (empty == Verdict::Disproven) return predicate;
        return Verdict::Undetermined;
    }
    Verdict difference_property(const Expression &left, const Expression &right, Property property) {
        const auto difference = take(detail::binary(Kind::Subtract, left, right, execution_));
        auto result = query(difference, property);
        if (result != Verdict::Undetermined) return result;
        auto simplified = take(semantics::simplify(difference, context()));
        if (simplified.conditions().empty()) {
            result = query(simplified.expression(), property);
            if (result != Verdict::Undetermined) return result;
        }
        if (difference.precision() != 0) return Verdict::Undetermined;
        auto expanded = take(algebra::expand(difference, context()));
        if (!expanded.conditions().empty()) return Verdict::Undetermined;
        simplified = take(semantics::simplify(expanded.expression(), context()));
        return simplified.conditions().empty() ? query(simplified.expression(), property) : Verdict::Undetermined;
    }
    Context &context() { return execution_.context(); }
    Verdict query(const Expression &value, Property property) {
        return take(semantics::query(value, property, context())).verdict();
    }
    // Structural identity is decisive even for held, partial expressions.
    Verdict contains(const Expression &set, const Expression &value) {
        take(execution_.step());
        if (set.kind() != Kind::FiniteSet)
            return take(sets::contains(set, value, context())).verdict();
        if (take(collections::contains(set, value, context()))) return Verdict::Proven;
        Verdict result = Verdict::Disproven;
        for (const auto &member : children(set)) {
            const auto match = equal(member, value);
            if (match == Verdict::Proven) return match;
            if (match == Verdict::Undetermined) result = match;
        }
        return result;
    }
    Verdict finite_subset(const Expression &left, const Expression &right) {
        Verdict result = Verdict::Proven;
        for (const auto &member : children(left)) {
            const auto match = contains(right, member);
            if (match == Verdict::Disproven) return match;
            result = conjunction(result, match);
        }
        return result;
    }
    Verdict interval_finite_equal(const Expression &intervals, const Expression &finite) {
        const auto normalized = take(sets::normalize(intervals, context()));
        if (!normalized) return Verdict::Undetermined;
        Verdict result = Verdict::Proven;
        for (const auto &interval : children(*normalized)) {
            take(execution_.step());
            const auto &bounds = children(interval);
            const auto order = take(detail::compare_real_values(bounds[0], bounds[1], execution_));
            if (!order) return Verdict::Undetermined;
            // A nondegenerate real interval has infinitely many distinct points.
            if (*order != 0) return Verdict::Disproven;
            result = conjunction(result, contains(finite, bounds[0]));
        }
        if (result == Verdict::Disproven) return result;
        for (const auto &member : children(finite)) {
            if (!member.shape()) {
                result = Verdict::Undetermined;
                continue;
            }
            if (member.shape()->kind != ShapeKind::Scalar) return Verdict::Disproven;
            const auto real = query(member, Property::ExtendedReal);
            if (real == Verdict::Disproven) return Verdict::Disproven;
            if (real == Verdict::Undetermined) result = Verdict::Undetermined;
            else result = conjunction(result, contains(*normalized, member));
        }
        return result;
    }
    Verdict set_equal(const Expression &left, const Expression &right) {
        if (left.kind() == Kind::SetBuilder || right.kind() == Kind::SetBuilder)
            return Verdict::Undetermined;
        const auto a = left.number_domain(), b = right.number_domain();
        if (a || b) {
            if (a && b) return verdict(*a == *b);
            const auto domain = a ? *a : *b;
            const auto &other = a ? right : left;
            if (other.kind() == Kind::FiniteSet || domain != NumberDomain::Reals)
                return Verdict::Disproven;
            return take(sets::is_entire_line(other, context())).verdict();
        }
        const bool a_finite = left.kind() == Kind::FiniteSet, b_finite = right.kind() == Kind::FiniteSet;
        if (a_finite && b_finite) {
            const auto forward = finite_subset(left, right);
            if (forward == Verdict::Disproven) return forward;
            return conjunction(forward, finite_subset(right, left));
        }
        if (a_finite || b_finite)
            return interval_finite_equal(a_finite ? right : left, a_finite ? left : right);
        if (left.kind() == Kind::Interval && right.kind() == Kind::Interval &&
            left.interval_closure() == right.interval_closure()) {
            const auto &left_bounds = children(left), &right_bounds = children(right);
            if (equal(left_bounds[0], right_bounds[0]) == Verdict::Proven &&
                equal(left_bounds[1], right_bounds[1]) == Verdict::Proven) return Verdict::Proven;
        }
        const auto forward = take(sets::subset(left, right, context())).verdict();
        if (forward == Verdict::Disproven) return forward;
        return conjunction(forward, take(sets::subset(right, left, context())).verdict());
    }
    Verdict equal(const Expression &left, const Expression &right) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (left.shape() && right.shape() && !(left.shape() == right.shape())) return Verdict::Disproven;
        if (left.quantity() || right.quantity()) {
            const auto a = take(units::dimension_of(left, context()));
            const auto b = take(units::dimension_of(right, context()));
            if (!a || !b) return Verdict::Undetermined;
            if (take(units::compare(*a, *b, context())) != 0) return Verdict::Disproven;
            return equal(take(detail::quantity_comparison_value(left, context())),
                         take(detail::quantity_comparison_value(right, context())));
        }
        if (take(detail::structural_equal(left, right, execution_))) return Verdict::Proven;
        if (!left.shape() || !right.shape()) return Verdict::Undetermined;
        switch (left.shape()->kind) {
        case ShapeKind::Set: return set_equal(left, right);
        case ShapeKind::Vector:
        case ShapeKind::Matrix:
        case ShapeKind::Tensor: {
            if ((left.kind() != Kind::Vector && left.kind() != Kind::Matrix && left.kind() != Kind::Tensor) ||
                (right.kind() != Kind::Vector && right.kind() != Kind::Matrix && right.kind() != Kind::Tensor)) {
                const auto a = take(semantics::simplify(left, context()));
                const auto b = take(semantics::simplify(right, context()));
                if (a.conditions().empty() && b.conditions().empty() &&
                    (a.expression().kind() == Kind::Vector || a.expression().kind() == Kind::Matrix || a.expression().kind() == Kind::Tensor) &&
                    (b.expression().kind() == Kind::Vector || b.expression().kind() == Kind::Matrix || b.expression().kind() == Kind::Tensor))
                    return equal(a.expression(), b.expression());
                const auto proof = take(semantics::equivalent(left, right, context()));
                return proof.verdict() == Verdict::Proven && proof.conditions().empty() ?
                    Verdict::Proven : Verdict::Undetermined;
            }
            Verdict result = Verdict::Proven;
            const auto &a = children(left), &b = children(right);
            for (std::size_t i = 0; i < a.size(); ++i) {
                result = conjunction(result, equal(a[i], b[i]));
                if (result == Verdict::Disproven) return result;
            }
            return result;
        }
        case ShapeKind::Proposition: {
            const auto a = truth(left), b = truth(right);
            if (a == Verdict::Undetermined || b == Verdict::Undetermined) return Verdict::Undetermined;
            return verdict(a == b);
        }
        case ShapeKind::Scalar: break;
        }
        const auto numeric = take(detail::numeric_identity(left, right, execution_));
        if (numeric) return verdict(*numeric);
        auto a = take(semantics::simplify(left, context()));
        auto b = take(semantics::simplify(right, context()));
        const auto &av = a.conditions().empty() ? a.expression() : left;
        const auto &bv = b.conditions().empty() ? b.expression() : right;
        const auto simplified_numeric = take(detail::numeric_identity(av, bv, execution_));
        if (simplified_numeric) return verdict(*simplified_numeric);
        if (query(av, Property::ExtendedReal) == Verdict::Proven &&
            query(bv, Property::ExtendedReal) == Verdict::Proven) {
            const auto order = take(detail::compare_real_values(av, bv, execution_));
            if (order) return verdict(*order == 0);
        }
        const auto proof = take(semantics::equivalent(left, right, context()));
        if (proof.verdict() == Verdict::Proven && proof.conditions().empty()) return Verdict::Proven;
        // Pointwise inequality follows from a nonzero difference on the
        // operands' actual finite domain.
        if (query(av, Property::Finite) == Verdict::Proven && query(bv, Property::Finite) == Verdict::Proven) {
            const auto nonzero = difference_property(av, bv, Property::Nonzero);
            if (nonzero != Verdict::Undetermined) return opposite(nonzero);
        }
        return Verdict::Undetermined;
    }
    semantics::detail::ScopedFacts facts_;
    Execution &execution_;
};
} // namespace

namespace detail {
Outcome<semantics::Verdict> predicate_truth(const Expression &expression, Context &context) {
    return checked<Verdict>(context, [&](Execution &execution) {
        take(measure(expression, execution));
        return Reasoning(execution).predicate_truth(expression);
    });
}
Outcome<semantics::Verdict> proposition_defined(const Expression &expression, Context &context) {
    return checked<Verdict>(context, [&](Execution &execution) {
        take(measure(expression, execution));
        return Reasoning(execution).defined(expression);
    });
}
Outcome<semantics::Verdict> ordered_relation_truth(const Expression &left, const Expression &right,
    RelationOp operation, Context &context) {
    return checked<Verdict>(context, [&](Execution &execution) {
        return Reasoning(execution).compare(left, right, operation);
    });
}
} // namespace detail

namespace relations {
Outcome<Expression> relation(RelationOp operation, Expression left, Expression right, Context &context) {
    return checked<Expression>(context, [&](Execution &execution) {
        take(detail::measure(left, execution));
        take(detail::measure(right, execution));
        if (operation == RelationOp::Equal || operation == RelationOp::NotEqual) {
            const auto a = left.shape(), b = right.shape();
            if (a && b && a->kind != b->kind)
                throw Failure{ErrorCode::InvalidArgument, "equality requires compatible mathematical shapes"};
        }
        return take(detail::checked_compound(Kind::Relation, {std::move(left), std::move(right)},
            0, 0, 0, execution, operation));
    });
}
Outcome<Expression> logical_and(Expression left, Expression right, Context &context) {
    return checked<Expression>(context, [&](Execution &execution) {
        return take(detail::checked_compound(Kind::LogicalAnd, {std::move(left), std::move(right)}, 0, 0, 0, execution));
    });
}
Outcome<Expression> logical_or(Expression left, Expression right, Context &context) {
    return checked<Expression>(context, [&](Execution &execution) {
        return take(detail::checked_compound(Kind::LogicalOr, {std::move(left), std::move(right)}, 0, 0, 0, execution));
    });
}
Outcome<Expression> logical_implies(Expression left, Expression right, Context &context) {
    return checked<Expression>(context, [&](Execution &execution) {
        return take(detail::checked_compound(Kind::LogicalImplies, {std::move(left), std::move(right)}, 0, 0, 0, execution));
    });
}
Outcome<Expression> logical_not(Expression value, Context &context) {
    return checked<Expression>(context, [&](Execution &execution) {
        return take(detail::checked_compound(Kind::LogicalNot, {std::move(value)}, 0, 0, 0, execution));
    });
}
Outcome<Expression> membership(Expression element, Expression set, Context &context) {
    return checked<Expression>(context, [&](Execution &execution) {
        return take(detail::checked_compound(Kind::Membership, {std::move(element), std::move(set)}, 0, 0, 0, execution));
    });
}
Outcome<semantics::Proof> truth(Expression proposition, Context &context) {
    return checked<semantics::Proof>(context, [&](Execution &execution) {
        take(detail::measure(proposition, execution));
        return semantics::detail::SemanticAccess::proof(Reasoning(execution).truth(proposition));
    });
}
} // namespace relations
} // namespace lmcas
