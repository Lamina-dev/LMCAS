#pragma once

#include <lmcas/inequalities.hpp>
#include <lmcas/sets.hpp>
#include "algebra/polynomial_internal.hpp"

namespace lmcas::solve::inequality_detail {

Outcome<std::optional<semantics::Verdict>> real_quantifier(const Expression &value,
    bool defined_only, Context &context);
Outcome<std::optional<Expression>> real_builder(const Expression &value, Context &context);

Outcome<std::optional<std::vector<IntervalCase>>> guarded_fibers(
    const std::vector<Inequality> &inputs, const Expression &variable, const std::vector<Expression> &parameters,
    const Conditions &restrictions, Context &context);

inline bool satisfies(int sign, InequalityRelation relation, bool nonzero = false) {
    if (nonzero) return sign != 0;
    switch (relation) {
    case InequalityRelation::Greater: return sign > 0;
    case InequalityRelation::GreaterEqual: return sign >= 0;
    case InequalityRelation::Less: return sign < 0;
    case InequalityRelation::LessEqual: return sign <= 0;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid inequality relation"};
}

inline Expression resolved(std::optional<Expression> set) {
    if (!set) throw algebra::polynomial_detail::Unsupported{};
    return std::move(*set);
}

inline Expression ray(Expression root, bool above, bool closed, Context &context) {
    using algebra::polynomial_detail::take;
    auto edge = take(infinity(above ? InfinitySign::Positive : InfinitySign::Negative, context));
    return above ? take(sets::interval(std::move(root), std::move(edge), closed, false, context)) :
        take(sets::interval(std::move(edge), std::move(root), false, closed, context));
}

inline Expression entire_line(Context &context) {
    using algebra::polynomial_detail::take;
    auto lower = take(infinity(InfinitySign::Negative, context));
    return take(sets::interval_union({ray(std::move(lower), true, false, context)}, context));
}

} // namespace lmcas::solve::inequality_detail
