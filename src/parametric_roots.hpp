#pragma once

#include <lmcas/semantics.hpp>
#include <lmcas/parametric_system.hpp>
#include <lmcas/solve.hpp>

namespace lmcas::linear_algebra { struct RankCase; }

namespace lmcas::solve::parametric_detail {
struct RootCase {
    std::vector<semantics::Condition> conditions;
    std::vector<Expression> roots;
};
/* Ascending coefficients of degree 1–3, with a proved nonzero leading coefficient. */
Outcome<std::vector<RootCase>> radical_roots(const std::vector<Expression> &coefficients,
    const std::vector<semantics::Condition> &conditions, Context &context);
/* The variables are already bound in the requested domain by polynomial_system. */
Outcome<std::optional<ParametricSystemSolutions>> components(
    const std::vector<Expression> &basis, const std::vector<Expression> &variables,
    RootDomain domain, std::vector<semantics::Condition> constraints, Context &context);
/* Continue row reduction on the undecided trailing coefficient block. */
Outcome<std::vector<linear_algebra::RankCase>> pivot_ranks(std::vector<std::vector<Expression>> matrix,
    std::vector<semantics::Condition> conditions, Context &context);
}
