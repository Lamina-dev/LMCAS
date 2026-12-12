#pragma once

#include <lmcas/expression.hpp>
#include "execution.hpp"

namespace lmcas::detail {

/* Certified ordering of extended-real expressions. Stored approximate numbers
 * compare by their actual values. Closed rational, real algebraic-root and
 * quadratic-surd arithmetic use exact owners. Empty optional preserves an
 * unproved real domain/order; known non-real or undefined inputs fail. */
Outcome<std::optional<int>> compare_real_values(const Expression &left,
    const Expression &right, Execution &execution);

/* Certifies supported closed exact rational/quadratic-surd arithmetic as a
 * rational or real-root value, including denominators whose nonzero proof
 * requires that arithmetic. Zero denominators fail; unsupported or nonreal
 * radical syntax stays empty. Other syntax still needs independent finite-real
 * definedness proofs; an empty result establishes no domain premise. */
Outcome<std::optional<Expression>> certify_real_value(const Expression &value,
    Execution &execution);
/* Same supported exact syntax, but computes only its sign using rational
 * comparisons. Does not call semantic inference or construct isolated roots. */
Outcome<std::optional<int>> certify_real_sign(const Expression &value,
    Execution &execution);
/* Canonical exact rational/quadratic-surd arithmetic without root isolation.
 * Nested roots denest only when rational coefficient identities certify the
 * principal real root in the same quadratic field. No semantic callbacks. */
Outcome<std::optional<Expression>> normalize_real_value(const Expression &value,
    Execution &execution);

} // namespace lmcas::detail
