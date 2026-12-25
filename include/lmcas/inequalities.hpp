#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::solve {

enum class InequalityRelation { Greater, GreaterEqual, Less, LessEqual };
struct Inequality { Expression expression; InequalityRelation relation; };

struct FloorCell {
    Expression lower, upper, value;
    bool lower_closed, upper_closed;
};
/** Periodic rational linear combinations of floor(m*x+b) with rational m,b.
 * Cells partition [0,T), where T is the last upper bound. They repeat after
 * translation by k*T, including singleton cells at coincident jumps. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<FloorCell>>> floor_partition(
    Expression formula, Expression variable, Context &context);

struct IntervalCase {
    Expression intervals;
    std::vector<semantics::Condition> conditions;
};

/** A predicate, when present, binds the coordinate over domain. Residual
 * restrictions apply to all branches, including conditional empty branches. */
struct SolutionRegion {
    Expression domain;
    std::optional<Expression> predicate;
    std::vector<semantics::Condition> restrictions;
    std::vector<IntervalCase> branches;
};

/** Intersect representable coordinate restrictions with the domain and its
 * branches, leaving unresolved conditions in restrictions. */
LMCAS_KERNEL_API Outcome<void> restrict_domain(const Expression &variable, Expression &domain,
    std::vector<semantics::Condition> &restrictions, std::vector<semantics::Condition> &premises,
    std::vector<IntervalCase> &branches, Context &context);

/** Solve a conjunction with inherited operand conditions. An explicit
 * parameter list requests a partition into conditional interval sets. */
LMCAS_KERNEL_API Outcome<SolutionRegion> inequality_region(const std::vector<Inequality> &inputs,
    const Expression &variable, const std::vector<Expression> *parameters,
    std::vector<semantics::Condition> &premises, Context &context);

/** Real domain of the original formula, requiring every intermediate operation
 * to be defined and finite real. Unsupported operations return empty optional.
 * Inherited conditions are partitioned as in inequality_region. */
LMCAS_KERNEL_API Outcome<std::optional<SolutionRegion>> real_domain(Expression formula,
    const Expression &variable, std::vector<semantics::Condition> &premises, Context &context);

/* Solve expression relation 0 over the finite real line for an exact rational
 * function in the declared Symbol variable. Denominator holes and zero/negative
 * power domains survive cancellation. Results are normalized IntervalUnion
 * expressions, including proved empty and entire-line values, with the
 * coefficient premises. Unsupported inputs return empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<IntervalCase>> rational_inequality(Expression expression,
    Expression variable, InequalityRelation relation, Context &context);
/** Conjunction in one real variable. Includes rational functions, absolute
 * values, isolated square roots and logarithms and bounded tangent branches
 * with exact circular angles. The empty conjunction is the real line. */
LMCAS_KERNEL_API Outcome<std::optional<IntervalCase>> inequalities(const std::vector<Inequality> &conditions,
    Expression variable, Context &context);

/* Exact affine and quadratic families, including degree drops, and rational
 * expressions with representable endpoints. Each case carries its finite
 * real parameter/domain premises and sign branch, including nonzero guards
 * for cancelled divisors and zero powers. Cases cover the supported parameter
 * domain; undefined parameter values activate no case. Unsupported forms
 * return empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<IntervalCase>>> parametric_inequality(
    Expression expression, Expression variable, const std::vector<Expression> &parameters,
    InequalityRelation relation, Context &context);

/** Exact image of a rational function on R or an interval set. Original
 * divisor holes, inherited restrictions and endpoint openness apply before
 * taking the image. */
LMCAS_KERNEL_API Outcome<std::optional<IntervalCase>> rational_range(
    Expression expression, Expression variable, Expression domain, Context &context,
    std::vector<semantics::Condition> inherited = {});

/** Invert an exact affine or quadratic polynomial on one monotone real
 * interval. The returned conditions include membership of target in the
 * image. Ambiguous branches and unproved ranges return empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> inverse_branch(
    Expression expression, Expression variable, Expression domain, Expression target, Context &context);

/** Solve a conjunction of real inequalities with moving roots and poles.
 * Parameter cells are interval sets for one parameter or polynomial sign
 * conditions for several. Symbolic endpoints require linear or quadratic
 * roots. Empty optional means no complete partition was found. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<IntervalCase>>> parametric_inequalities(
    const std::vector<Inequality> &inputs, Expression variable,
    const std::vector<Expression> &parameters, Context &context);

/** Intersect guarded interval unions with a fixed real interval set. Refine
 * the parameter partition where symbolic bounds cross fixed endpoints. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<IntervalCase>>> intersect_cases(
    const std::vector<IntervalCase> &cases, Expression domain, Context &context);

/** Project a Boolean combination of rational relations onto one real parameter.
 * Inner real quantifiers are eliminated before the outer projection.
 * ForAll requires truth on the entire real line, including definedness there.
 * Exists requires a nonempty real solution set. Inherited restrictions on
 * either coordinate are part of the predicate, not external premises. */
LMCAS_KERNEL_API Outcome<std::optional<IntervalCase>> parameter_values(
    Expression predicate, Expression variable, Expression parameter, QuantifierType quantifier, Context &context,
    std::vector<semantics::Condition> inherited = {});
LMCAS_KERNEL_API Outcome<std::optional<IntervalCase>> parameter_values(
    Inequality input, Expression variable, Expression parameter, QuantifierType quantifier, Context &context,
    std::vector<semantics::Condition> inherited = {});

} // namespace lmcas::solve
