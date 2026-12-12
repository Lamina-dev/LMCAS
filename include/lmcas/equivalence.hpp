#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::semantics {

enum class EquivalenceProfile { Core, TrigBasic, ExpLogBasic };

struct EquivalenceOptions {
    EquivalenceProfile profile = EquivalenceProfile::Core;
    std::size_t max_steps = Budget::unlimited;
    std::size_t max_depth = Budget::unlimited;
    std::size_t max_node_growth = Budget::unlimited;
};

/* Optional finite rewrite limits supplement the shared Context limits. Growth
 * counts repeated subtree occurrences relative to the original two inputs.
 * Rewrites do not cross approximate arithmetic or explicit rounding boundaries. */
LMCAS_KERNEL_API Outcome<Proof> equivalent(const Expression &left, const Expression &right,
    const EquivalenceOptions &options, Context &context);

} // namespace lmcas::semantics
