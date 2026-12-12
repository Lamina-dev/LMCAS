#pragma once

#include "semantic_tasks_internal.hpp"
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>

namespace lmcas::semantics::detail {

/* The inactive branch must satisfy the entire premise, including its polarity.
 * Quantified functional declarations cannot be guarded by a pointwise predicate;
 * false definedness has no total public expression witness. An absent result
 * leaves the caller's mathematical task held rather than dropping its premise. */
inline Outcome<std::optional<Condition>> guarded_condition(
    Condition condition, const Expression &guard, const Expression &zero,
    const Expression &one, Context &context) {
    return checked([&]() -> Outcome<std::optional<Condition>> {
        if (condition.scope) return std::optional<Condition>{};
        if (condition.property == Property::Truth) {
            auto proposition = condition.truth ? std::move(condition.subject) :
                take(relations::logical_not(std::move(condition.subject), context));
            return std::optional<Condition>{Condition{take(relations::logical_implies(
                guard, std::move(proposition), context)), Property::Truth, true}};
        }
        const auto integer = [&](std::int64_t value) {
            return value == 0 ? zero : value == 1 ? one : take(lmcas::integer(value, context));
        };
        auto witness = [&]() -> std::optional<Expression> {
            switch (condition.property) {
            case Property::Defined:
                if (!condition.truth) return {};
                return integer(0);
            case Property::Nonzero: case Property::Positive: case Property::PrincipalLogInterior:
            case Property::PositiveInteger:
                return integer(condition.truth ? 1 : 0);
            case Property::Nonnegative: case Property::Natural:
                return integer(condition.truth ? 0 : -1);
            case Property::Integer:
                return condition.truth ? integer(0) : take(divide(integer(1), integer(2), context));
            case Property::Even:
                return integer(condition.truth ? 0 : 1);
            case Property::Odd:
                return integer(condition.truth ? 1 : 0);
            case Property::Bounded:
                return condition.truth ? integer(0) : take(infinity(InfinitySign::Positive, context));
            case Property::Unbounded:
                return condition.truth ? take(infinity(InfinitySign::Positive, context)) : integer(0);
            case Property::Real: case Property::ExtendedReal: case Property::Rational:
                return condition.truth ? integer(0) : take(complex(integer(0), integer(1), context));
            case Property::Finite: case Property::Complex:
                return condition.truth ? integer(0) : take(infinity(InfinitySign::Positive, context));
            case Property::Algebraic:
                return condition.truth ? integer(0) : take(apply(Function::Exp, integer(1), context));
            case Property::Transcendental:
                return condition.truth ? take(apply(Function::Exp, integer(1), context)) : integer(0);
            case Property::Negative:
                return integer(condition.truth ? -1 : 0);
            case Property::Nonpositive: case Property::Zero:
                return integer(condition.truth ? 0 : 1);
            case Property::Divergent:
                return condition.truth ? take(infinity(InfinitySign::Positive, context)) : integer(0);
            case Property::PositiveDefinite: case Property::PositiveSemidefinite:
            case Property::NegativeDefinite: case Property::NegativeSemidefinite:
            case Property::Indefinite: {
                const auto shape = condition.subject.shape();
                if (!shape || shape->kind != ShapeKind::Matrix || !shape->rows || !shape->cols ||
                    (condition.truth && shape->rows != shape->cols)) return {};
                const auto limit = context.budget().max_output_nodes;
                if (!limit || shape->rows > (limit - 1) / shape->cols)
                    throw Failure{ErrorCode::ResourceLimit, "guarded matrix premise exceeds the node budget"};
                std::vector<Expression> entries(shape->rows * shape->cols, zero);
                const bool negative = condition.property == Property::NegativeDefinite ||
                    condition.property == Property::NegativeSemidefinite;
                const auto diagonal = integer(condition.truth != negative ? 1 : -1);
                for (std::size_t i = 0; i < shape->rows && i < shape->cols; ++i)
                    entries[i * shape->cols + i] = diagonal;
                if (condition.property == Property::Indefinite) {
                    if (condition.truth && shape->rows < 2) return {};
                    if (condition.truth) entries[0] = integer(-1);
                }
                return take(matrix(shape->rows, shape->cols, std::move(entries), context));
            }
            case Property::Truth: case Property::Periodic:
            case Property::Continuous: case Property::Differentiable:
            case Property::Increasing: case Property::Decreasing:
            case Property::Nondecreasing: case Property::Nonincreasing:
                return {};
            }
            throw Failure{ErrorCode::InvalidArgument, "unknown guarded condition property"};
        }();
        if (!witness) return std::optional<Condition>{};
        const auto proof = take(query(*witness, condition.property, context));
        if (proof.verdict() != (condition.truth ? Verdict::Proven : Verdict::Disproven) ||
            !proof.conditions().empty()) return std::optional<Condition>{};
        condition.subject = take(piecewise(
            {{std::move(condition.subject), guard}}, std::move(*witness), context));
        return std::optional<Condition>{std::move(condition)};
    });
}

} // namespace lmcas::semantics::detail
