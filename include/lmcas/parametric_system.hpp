#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::solve {

struct ParametricCase {
    std::vector<semantics::Condition> conditions;
    std::vector<std::vector<Expression>> values;
};
struct ParametricSystemSolutions { std::vector<ParametricCase> cases; };

/** Substitute simultaneous coordinate assignments into each branch, retaining
 * local guards. Returns false if a retained row has a free coordinate. */
LMCAS_KERNEL_API Outcome<bool> restrict_cases(std::vector<ParametricCase> &cases,
    const std::vector<Expression> &variables, const std::vector<semantics::Condition> &restrictions,
    bool keep_empty, Context &context);

/* Equations denote zero over complex scalars. Coordinates follow the distinct
 * Symbol unknowns; an unchanged unknown is a free coordinate. Conditions may
 * constrain parameters or free coordinates and retain original poles. Cases
 * with equal premises are combined; overlapping cases denote their union.
 * An empty values list certifies no solutions on that case. Empty optional
 * means no complete answer is known, never a certificate of no solutions.
 * Linear systems retain free coordinates. Triangular symbolic polynomials
 * use radical formulas through degree three; rational polynomial systems also use
 * exact arbitrary-degree roots, elimination and factorization into components. */
LMCAS_KERNEL_API Outcome<std::optional<ParametricSystemSolutions>> parametric_system(
    const std::vector<Expression> &equations, const std::vector<Expression> &unknowns,
    const std::vector<Expression> &parameters, Context &context);

/* Union of every applicable case. An undecided potentially applicable case
 * prevents an unconditional projection; an engaged empty list certifies none. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<std::vector<Expression>>>> select_parametric_cases(
    const ParametricSystemSolutions &solutions, Context &context);

} // namespace lmcas::solve
