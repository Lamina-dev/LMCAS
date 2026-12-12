#pragma once

#include <lmcas/rules.hpp>
#include <lmcas/semantics.hpp>

namespace lmcas::algebra {

enum class AlgebraizationPolicy { PolynomialAtoms, DependentCalls };

struct Algebraization {
    std::vector<Expression> expressions;
    std::vector<Expression> variables;
    std::vector<Rule> restoration;
    std::vector<Expression> zero_relations;
    std::vector<semantics::Condition> conditions;
};

/* PolynomialAtoms extends the declared ring with undeclared symbols and finite
 * scalar atoms. DependentCalls collects calls depending freely on a declared
 * variable, in preorder including nested calls; binders remain whole.
 *
 * Restoration rules map fresh symbols to their original expressions and use
 * the ordinary simultaneous substitute task. Conditions retain the domain of
 * promoted atoms. Each zero_relation is a known identity after restoration;
 * the resulting formal ring describes the selected atoms, with further
 * functional identities adjudicated by their mathematical owners.
 *
 * Inputs use exact scalar graphs. Approximate/nonfinite trees return empty
 * optional. DependentCalls may leave coefficients outside Q[variables]; use
 * multivariate_polynomial to recognize the resulting ring explicitly. */
LMCAS_KERNEL_API Outcome<std::optional<Algebraization>> algebraize(
    const std::vector<Expression> &expressions, const std::vector<Expression> &variables,
    AlgebraizationPolicy policy, Context &context);

} // namespace lmcas::algebra
