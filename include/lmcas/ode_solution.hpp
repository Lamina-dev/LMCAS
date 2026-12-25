#pragma once

#include <lmcas/ode_first_order.hpp>
#include <lmcas/transforms.hpp>

namespace lmcas::ode {

/* The ith symbol multiplies the ith basis element. Display bindings are
 * separate from the restrictions on the underlying family. */
struct LinearSolution {
    LinearFamily family;
    std::vector<Expression> parameters;
    std::optional<analysis::Transform> transform{};
};

/* A symbol names the free level. A non-symbol fixes the level and no
 * longer represents an arbitrary integration constant. */
struct ImplicitSolution {
    FirstIntegral family;
    Expression level;
};

using SymbolicSolution = std::variant<LinearSolution, ImplicitSolution, ExplicitSolution,
    std::vector<ExplicitSolution>, std::vector<InitialCurve>, IntegratingFactor,
    InconsistentInitialData>;

/* Simultaneous substitution specializes the family and its parameter map.
 * A false premise removes only its own alternative. */
LMCAS_KERNEL_API Outcome<SymbolicSolution> specialize(const SymbolicSolution &solution,
    const Rule &replacement, Context &context);
LMCAS_KERNEL_API Outcome<SymbolicSolution> specialize(const SymbolicSolution &solution,
    const std::vector<Rule> &replacements, Context &context);

} // namespace lmcas::ode
