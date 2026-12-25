#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>

#include "core/expression_internal.hpp"
#include "piecewise_internal.hpp"

namespace lmcas {
Outcome<Expression> piecewise(std::vector<PiecewiseBranch> branches,
    std::optional<Expression> otherwise, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        auto checked = execution.step();
        if (!checked) return checked.error();
        if (branches.empty()) return Failure{ErrorCode::InvalidArgument, "piecewise requires a branch"};
        const auto extra = otherwise ? 1U : 0U;
        if (execution.limits().max_output_nodes < extra ||
            branches.size() > (execution.limits().max_output_nodes - extra) / 2)
            return Failure{ErrorCode::ResourceLimit, "piecewise occurrence budget exhausted"};
        checked = execution.terms(branches.size());
        if (!checked) return checked.error();
        std::vector<Expression> children;
        children.reserve(branches.size() * 2 + extra);
        for (auto &branch : branches) {
            children.push_back(std::move(branch.value));
            children.push_back(std::move(branch.condition));
        }
        if (otherwise) children.push_back(std::move(*otherwise));
        return detail::make_compound(ExpressionKind::Piecewise, std::move(children), 0, 0, 0, execution);
    });
}

namespace detail {
Outcome<semantics::Verdict> piecewise_condition(const Expression &condition, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    auto checked = execution.step();
    if (!checked) return checked.error();
    if (condition.kind() == ExpressionKind::Piecewise) {
        auto selected = select_piecewise(condition, execution);
        if (!selected) return selected.error();
        if (!selected.value()) return semantics::Verdict::Undetermined;
        auto child = condition.child(*selected.value());
        if (!child) return child.error();
        return piecewise_condition(child.value(), execution);
    }
    if (!condition.shape()) return semantics::Verdict::Undetermined;
    if (condition.shape()->kind != ShapeKind::Proposition)
        return Failure{ErrorCode::Domain, "piecewise condition is not a proposition"};
    auto result = relations::truth(condition, execution.context());
    if (!result) return result.error();
    return result.value().conditions().empty() ? result.value().verdict() : semantics::Verdict::Undetermined;
}

Outcome<std::optional<std::size_t>> select_piecewise(const Expression &value, Execution &execution) {
    Recursion recursion(execution);
    if (!recursion) return recursion.error();
    auto checked = measure(value, execution);
    if (!checked) return checked.error();
    if (value.kind() != ExpressionKind::Piecewise)
        return Failure{ErrorCode::InvalidArgument, "piecewise selection requires a Piecewise expression"};
    const auto &children = compound(*ExpressionAccess::get(value))->children;
    for (std::size_t i = 0; i + 1 < children.size(); i += 2) {
        auto condition = piecewise_condition(children[i + 1], execution);
        if (!condition) return condition.error();
        if (condition.value() == semantics::Verdict::Undetermined) return std::optional<std::size_t>{};
        if (condition.value() == semantics::Verdict::Proven) return std::optional<std::size_t>{i};
    }
    if (children.size() % 2) return std::optional<std::size_t>{children.size() - 1};
    return Failure{ErrorCode::Domain, "piecewise has no matching branch"};
}
} // namespace detail
} // namespace lmcas
