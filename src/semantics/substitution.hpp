#pragma once

#include <lmcas/ode_solution.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/solution_set.hpp>

namespace lmcas::detail {
// Only the rule selected at a node contributes premises, including inside conditions.
struct Substitution {
    const Rule *entries;
    std::size_t count;
    unsigned char *used = nullptr;

    void mark(const Rule *rule) const {
        if (used) used[rule - entries] = 1;
    }

    LMCAS_KERNEL_API Outcome<Expression> apply(Expression value, Context &context) const;
    LMCAS_KERNEL_API Outcome<std::vector<semantics::Condition>> specialize(
        const std::vector<semantics::Condition> &conditions, Context &context) const;
};
} // namespace lmcas::detail

namespace lmcas::solve {
// Empty optional means the alternatives cannot be represented by one guard.
LMCAS_KERNEL_API Outcome<std::optional<SolutionSet>> specialize(
    const SolutionSet &set, const lmcas::detail::Substitution &rules, Context &context);
} // namespace lmcas::solve

namespace lmcas::ode {
LMCAS_KERNEL_API Outcome<SymbolicSolution> specialize(
    const SymbolicSolution &solution, const lmcas::detail::Substitution &rules, Context &context);
}
