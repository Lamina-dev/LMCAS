#pragma once

#include <lmcas/transcendental.hpp>

#include <variant>

namespace lmcas::solve {

enum class RootDomain { Real, Complex };

struct PolynomialRoot { Expression value; std::size_t multiplicity; };
struct FinitePolynomialSolutions {
    std::vector<PolynomialRoot> roots;
    std::vector<semantics::Condition> conditions;
};
struct AllPolynomialSolutions {
    RootDomain domain;
    std::vector<semantics::Condition> conditions;
};
struct NoPolynomialSolutions { std::vector<semantics::Condition> conditions; };
using PolynomialSolutions = std::variant<FinitePolynomialSolutions, AllPolynomialSolutions, NoPolynomialSolutions>;

inline const std::vector<semantics::Condition> &conditions(const PolynomialSolutions &solutions) {
    return std::visit([](const auto &item) -> const auto & { return item.conditions; }, solutions);
}
inline std::vector<semantics::Condition> conditions(PolynomialSolutions &&solutions) {
    return std::visit([](auto &item) { return std::move(item.conditions); }, solutions);
}

/* Complete exact Q[variable] solutions under the returned coefficient
 * conditions, including for zero and constant polynomials. Unsupported
 * syntax/coefficient rings return empty optional, not NoPolynomialSolutions.
 * Zero gives All in the requested domain. Execution failures remain failures.
 * Roots follow increasing square-free-component multiplicity, then canonical
 * index: increasing real roots first, nonreal roots lexicographically by their
 * exact real and imaginary coordinates. Rational roots and quadratic roots
 * with rational coordinates are ordinary Number/Complex values; remaining
 * roots are controlled AlgebraicRoot literals, without a degree cutoff. */
LMCAS_KERNEL_API Outcome<std::optional<PolynomialSolutions>> polynomial(Expression expression, Expression variable,
    RootDomain domain, Context &context);

using Conditions = std::vector<semantics::Condition>;

/** Restrictions bind the unknowns. Premises qualify the whole solution set,
 * including a proved empty set. */
struct SolutionConditions {
    Conditions restrictions;
    Conditions premises;
};

/** Separate inherited premises and active coordinate restrictions. Bound
 * coordinates of functional and periodic conditions are not free variables. */
LMCAS_KERNEL_API Outcome<SolutionConditions> solution_conditions(const std::vector<Expression> &variables,
    bool real, Conditions inherited, Context &context);

/** Merge distinct premises without changing their order or polarity. */
LMCAS_KERNEL_API Outcome<void> append_conditions(Conditions &result, Conditions conditions, Context &context);

/** Substitute a row simultaneously into restrictions. False rejects the row;
 * unknown conditions, including those on free coordinates, remain local guards. */
LMCAS_KERNEL_API Outcome<bool> constrain(const std::vector<Expression> &variables,
    const std::vector<Expression> &values, const Conditions &restrictions, Conditions &guards, Context &context);

/** Convert a condition to a pointwise predicate when the expression language
 * can represent it, including its polarity. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> condition_predicate(
    const semantics::Condition &condition, Context &context);

/** Conjoin representable restrictions and return the remainder. With interval
 * branches, retain all restrictions separately so they apply to every branch. */
LMCAS_KERNEL_API Outcome<Conditions> predicate_restrictions(Expression &predicate,
    Conditions restrictions, bool has_branches, Context &context);

/** One isolated solution. Zero multiplicity means the order is unknown. */
struct SolutionPoint {
    Expression value;
    std::size_t multiplicity;
    Conditions conditions;
};

/** The variable binds the region's predicate and restrictions. Each family's
 * integer parameters bind only that family's value and conditions. A predicate
 * without families retains an unresolved equation, not a proof of emptiness. */
struct EquationRegion {
    Expression variable;
    SolutionRegion region;
    std::vector<RealSolutionFamily> families;
};

struct EquationSolutions {
    std::variant<std::vector<SolutionPoint>, EquationRegion> solutions;
    Conditions conditions;
};

/** Solve an equality or the zero set of a scalar. An omitted domain selects
 * the real line unless the variable is explicitly complex and not known real.
 * Inherited conditions can restrict roots or qualify the result globally.
 * An empty point list proves no solutions. An undefined input fails with
 * Domain; cancellation and resource failures are not mathematical results. */
LMCAS_KERNEL_API Outcome<EquationSolutions> equation(Expression expression, Expression variable,
    std::optional<RootDomain> domain, Conditions inherited, Context &context);

} // namespace lmcas::solve
