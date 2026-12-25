#pragma once

#include <lmcas/inequalities.hpp>
#include <variant>

namespace lmcas::solve {

/* Integer parameters bind the value and its conditions. With no parameters,
 * the branch is one point. The result describes a set of distinct real roots. */
struct RealSolutionFamily {
    Expression value;
    std::vector<Expression> integer_parameters;
    std::vector<semantics::Condition> conditions;
    /* Order at an isolated point; zero means no order was certified. */
    std::size_t multiplicity = 0;
};
struct RealSolutionFamilies { std::vector<RealSolutionFamily> values; };
struct RealPreimage {
    Expression variable;
    Expression predicate;
};
struct AllRealSolutions { std::vector<semantics::Condition> conditions; };
struct NoRealSolutions { std::vector<semantics::Condition> conditions; };
using RealSolutions = std::variant<RealSolutionFamilies, RealPreimage, AllRealSolutions, NoRealSolutions, IntervalCase>;

/* Solves expression = 0, or a supplied equality, over the real line. Every
 * result describes the complete original-domain set. IntervalCase holds a
 * normalized union of real intervals. All, empty and interval results retain
 * coefficient premises. RealPreimage retains the original predicate when
 * explicit inversion is unresolved; its variable binds that predicate.
 * Execution failures remain outside the solution set. */
LMCAS_KERNEL_API Outcome<RealSolutions> transcendental(
    Expression expression, Expression variable, Context &context);

} // namespace lmcas::solve
