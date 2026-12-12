#pragma once

#include <lmcas/expression.hpp>

namespace lmcas {

struct PiecewiseBranch {
    Expression value;
    Expression condition;
};

/* Branches are ordered. Construction retains unselected values and predicates;
 * evaluation visits predicates only until the first true or undecided one. */
LMCAS_KERNEL_API Outcome<Expression> piecewise(std::vector<PiecewiseBranch> branches,
    std::optional<Expression> otherwise, Context &context);

} // namespace lmcas
