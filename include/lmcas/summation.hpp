#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas {

struct IntegerRange {
    Expression variable;
    Expression lower;
    Expression upper;
};

/* The integer variable binds only the body. Inclusive bounds keep their outer
 * scope. Construction preserves the graph; analysis tasks evaluate it. */
LMCAS_KERNEL_API Outcome<Expression> summation(Expression body, IntegerRange range, Context &context);
LMCAS_KERNEL_API Outcome<Expression> product(Expression body, IntegerRange range, Context &context);

namespace analysis {
/* Finite integer ranges use empty identities 0 and 1 when upper < lower.
 * Exact geometric sums admit a single infinite endpoint. Positive integer
 * tails of reciprocal even powers are summed in terms of pi.
 * Unrecognized symbolic or infinite ranges retain their complete scoped graph.
 * Conditional results state the integer-bound and coefficient premises. */
LMCAS_KERNEL_API Outcome<semantics::Result> sum(Expression summation, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> product(Expression product, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> sum(Expression body, IntegerRange range, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> product(Expression body, IntegerRange range, Context &context);
} // namespace analysis

} // namespace lmcas
