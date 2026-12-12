#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::sets {

/* Z, Q, finite R, finite C and all expression values share the expression graph. */
LMCAS_KERNEL_API Outcome<Expression> number_domain(NumberDomain domain, Context &context);

/* Real intervals preserve their endpoint expressions and openness. Known
 * non-real endpoints fail; symbolic endpoints retain their domain obligations.
 * Infinite endpoints must be open. Unions accept intervals and interval unions. */
LMCAS_KERNEL_API Outcome<Expression> interval(Expression lower, Expression upper,
    bool lower_closed, bool upper_closed, Context &context);
LMCAS_KERNEL_API Outcome<Expression> interval_union(std::vector<Expression> intervals, Context &context);

/* Normalization sorts by certified real value, removes empty intervals and
 * merges overlapping/touching intervals exactly. Empty optional means endpoint
 * validity or ordering remains unproved. The empty IntervalUnion is proved empty.
 * Execution failures retain their typed error. Set operations use this contract. */
/* Also filters finite-domain set builders, preserving arbitrary element shapes;
 * undecidable predicates leave normalization unproved. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> normalize(Expression set, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> unite(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> intersect(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> difference(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> symmetric_difference(Expression left, Expression right, Context &context);
/* Complement is relative to the finite real line. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> complement(Expression set, Context &context);
/* Domain membership uses mathematical values, including stored approximate
 * payloads. Subset also accepts domains, finite sets and real interval sets
 * against a number domain. Nondegenerate intervals contain irrational values;
 * singleton intervals use the endpoint's exact domain membership. */
LMCAS_KERNEL_API Outcome<semantics::Proof> contains(Expression set, Expression value, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Proof> subset(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Proof> is_empty(Expression set, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Proof> is_entire_line(Expression set, Context &context);

} // namespace lmcas::sets
