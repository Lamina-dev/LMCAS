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
/** Sum over j of coefficients[j] * F(n+j,k) equals the forward difference
 * in k of certificate * F(n,k). This is an identity of terms; evaluating
 * a definite sum additionally requires endpoint and support checks. */
struct Telescoper {
    std::vector<Expression> coefficients;
    Expression certificate;
};
LMCAS_KERNEL_API Outcome<std::optional<Telescoper>> zeilberger(
    const Expression &body, const Expression &index, const Expression &parameter, Context &context);

/** Bind summand premises over the included integers. An empty optional
 * means a restriction cannot be expressed as a predicate on the range. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<semantics::Condition>>> range_conditions(
    const std::vector<semantics::Condition> &conditions, const IntegerRange &range, Context &context);

/* Finite integer ranges use empty identities 0 and 1 when upper < lower.
 * Exact polynomial-weighted geometric sums admit a single infinite endpoint.
 * Rational sums and products telescope across integer shifts of polynomial
 * factors over Q, including at one infinite endpoint. Original divisors
 * must be nonzero on the range. Positive tails of reciprocal powers use zeta.
 * Unrecognized symbolic or infinite ranges retain their complete scoped graph.
 * Conditional results state the integer-bound and coefficient premises. */
LMCAS_KERNEL_API Outcome<semantics::Result> sum(Expression summation, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> product(Expression product, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> sum(Expression body, IntegerRange range, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> product(Expression body, IntegerRange range, Context &context);
} // namespace analysis

} // namespace lmcas
