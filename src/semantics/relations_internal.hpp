#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::detail {

/* Operand domains follow ordered logical short-circuit proofs. */
Outcome<semantics::Verdict> proposition_defined(const Expression &expression, Context &context);
/* Set predicates also admit historical scalar boolean expressions (0/1). */
Outcome<semantics::Verdict> predicate_truth(const Expression &expression, Context &context);
/* Certified ordered predicate, shared by relation and interval membership tasks. */
Outcome<semantics::Verdict> ordered_relation_truth(const Expression &left, const Expression &right,
    RelationOp operation, Context &context);

} // namespace lmcas::detail
