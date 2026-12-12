#pragma once

#include <lmcas/semantics.hpp>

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

} // namespace lmcas::solve
