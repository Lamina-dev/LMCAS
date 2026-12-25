#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::relations {

/* Predicates retain their operands even when their truth is known. Equality
 * compares mathematical shape kinds; ordering requires extended-real scalars. */
LMCAS_KERNEL_API Outcome<Expression> relation(RelationOp operation, Expression left,
    Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> logical_and(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> logical_or(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> logical_not(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> logical_implies(Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> membership(Expression element, Expression set, Context &context);

/* Pointwise truth is distinct from formal non-equivalence. Logical truth and
 * domain queries visit the right operand only when the left is not decisive.
 * An unresolved domain or truth returns Undetermined, not false. A stored
 * structural key is a member even for held expressions. Other finite-set
 * matches require pointwise equality, as in whole-set equality. */
LMCAS_KERNEL_API Outcome<semantics::Proof> truth(Expression proposition, Context &context);

} // namespace lmcas::relations
