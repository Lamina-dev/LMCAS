#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::collections {

/* Finite expression sets use same_structure identities, including approximate
 * precision, quantum and signed zero. Children have a canonical structural
 * order; copying an Expression shares its immutable set and member storage.
 * Approximation, substitution and simplification rebuild and deduplicate the
 * resulting members. Mathematical membership is a separate semantic query. */
LMCAS_KERNEL_API Outcome<Expression> finite_set(std::vector<Expression> elements, Context &context);
LMCAS_KERNEL_API Outcome<bool> contains(Expression set, Expression value, Context &context);
LMCAS_KERNEL_API Outcome<bool> subset(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> unite(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> intersect(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> difference(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> symmetric_difference(Expression left, Expression right, Context &context);

} // namespace lmcas::collections
