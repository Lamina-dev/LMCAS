#pragma once

#include <lmcas/solve.hpp>
#include <lmcas/parametric_system.hpp>

namespace lmcas::solve {

struct PolynomialSystemSolutions {
    std::vector<std::vector<Expression>> values;
    std::vector<semantics::Condition> conditions;
    std::vector<ParametricCase> components;
};

/* Scalar entries denote zero; additional propositions restrict the solution
 * set for this call. Rows follow the distinct Symbol variables in input order.
 * The answer is the union of values and all component rows. An unchanged
 * coordinate in a component ranges over the requested domain, subject to the
 * component's conditions. Global conditions apply to the whole union. Original
 * poles remain excluded. Empty optional means no complete answer is known. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialSystemSolutions>> polynomial_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    RootDomain domain, Context &context);

} // namespace lmcas::solve
