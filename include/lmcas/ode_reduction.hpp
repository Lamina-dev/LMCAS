#pragma once

#include <lmcas/ode_first_order.hpp>

namespace lmcas::ode {

/* Real y'' = rhs(y,v), v = y'. Supply either no data or both y and y' at
 * point. Each branch gives y(x) on a connected open interval satisfying its
 * conditions (containing point for initial data). A missing result means
 * the reduction did not yield an explicit family, not nonexistence. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<ExplicitSolution>>> reduce_autonomous(
    Expression rhs, Expression x, Expression y, Expression v, Context &context,
    std::optional<Expression> point = {}, const std::vector<Expression> &data = {});

} // namespace lmcas::ode
