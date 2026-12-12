#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::solve {

enum class InequalityRelation { Greater, GreaterEqual, Less, LessEqual };
struct Inequality { Expression expression; InequalityRelation relation; };

struct IntervalCase {
    Expression intervals;
    std::vector<semantics::Condition> conditions;
};
/* Solve expression relation 0 over the finite real line for an exact rational
 * function in the declared Symbol variable. Denominator holes and zero/negative
 * power domains survive cancellation. Results are normalized IntervalUnion
 * expressions, including proved empty and entire-line values, with the
 * coefficient premises. Unsupported inputs return empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<IntervalCase>> rational_inequality(Expression expression,
    Expression variable, InequalityRelation relation, Context &context);
/* Conjunction in one declared variable; the empty conjunction is the real line. */
LMCAS_KERNEL_API Outcome<std::optional<IntervalCase>> inequalities(const std::vector<Inequality> &conditions,
    Expression variable, Context &context);

/* Exact parameter polynomials: constants, rational nonzero-slope affine forms
 * and a parameter coefficient times variable^2. Each case carries its finite
 * real parameter/domain premises and sign branch, including nonzero guards
 * for cancelled divisors and zero powers. Cases cover the supported parameter
 * domain; undefined parameter values activate no case. Unsupported forms
 * return empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<IntervalCase>>> parametric_inequality(
    Expression expression, Expression variable, const std::vector<Expression> &parameters,
    InequalityRelation relation, Context &context);

} // namespace lmcas::solve
