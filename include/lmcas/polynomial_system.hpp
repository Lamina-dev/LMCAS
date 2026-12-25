#pragma once

#include <lmcas/solution_set.hpp>
#include <lmcas/parametric_system.hpp>

namespace lmcas::solve {

struct PolynomialSystemSolutions {
    std::vector<std::vector<Expression>> values;
    std::vector<semantics::Condition> conditions;
    std::vector<ParametricCase> components;
    std::vector<Expression> parameters{};
    // Orders indexed by the last coordinate when it parametrizes the quotient.
    std::vector<PolynomialRoot> orders{};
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

struct SystemCase {
    SolutionSet solutions;
    Conditions guards;
    Conditions premises{};
};
struct SystemSolutions {
    std::vector<SystemCase> cases;
    Conditions conditions;
};

/** Ordinary solve returns the union as one set of ordered vectors. With
 * explicit coefficient parameters, piecewise can also retain empty strata.
 * A residual retains the input predicate and the complete binding order. */
LMCAS_KERNEL_API Outcome<SystemSolutions> system_solutions(
    const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    NumberDomain domain, std::optional<std::vector<Expression>> parameters, bool piecewise,
    Conditions inherited, Context &context);

struct FiniteSystemSolutions {
    std::vector<ParametricCase> cases;
    Conditions conditions;
};
enum class FiniteSystemIssue { Unresolved, ParametricComponents, FreeCoordinate };
using FiniteSystemResult = std::variant<FiniteSystemSolutions, FiniteSystemIssue>;

/* Finite complex systems retain global premises even when no rows survive.
 * Case conditions guard only their own rows. Guarded points are finite;
 * components with free coordinates are not. Unless polynomial_only,
 * unresolved scalar systems may use parameter cases. */
LMCAS_KERNEL_API Outcome<FiniteSystemResult> finite_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &variables,
    bool polynomial_only, Conditions inherited, Context &context);

} // namespace lmcas::solve
