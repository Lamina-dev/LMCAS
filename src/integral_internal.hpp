#pragma once

#include <lmcas/calculus.hpp>

namespace lmcas::calculus::integral_detail {

/* Certify a premise throughout a closed finite real interval, in either
 * orientation. The domain variable binds only the premise subject. Returned
 * conditions concern outer parameters; unsupported proofs are Undetermined. */
Outcome<semantics::Proof> condition_on_interval(const semantics::Condition &condition,
    const IntegrationDomain &domain, Context &context);

struct RealSegment { Expression lower, upper; };
Outcome<std::optional<std::vector<RealSegment>>> partition_real_integrand(
    Expression body, IntegrationDomain domain, Context &context);
/* Open-segment evidence never certifies either endpoint. */
Outcome<semantics::Proof> condition_on_open_interval(
    semantics::Condition condition, IntegrationDomain domain, Context &context);
Outcome<std::optional<semantics::Result>> integrate_real_segment(
    Expression body, IntegrationDomain domain, Context &context);
Outcome<std::optional<semantics::Result>> integrate_by_change_of_variable(
    Expression body, IntegrationDomain domain, Context &context);
Outcome<std::optional<semantics::Result>> integrate_by_relations(
    Expression body, IntegrationDomain domain, Context &context);
/* Local integrability on all covered finite segments; infinite tails are not
 * required to converge. Finite singular endpoints are checked independently. */
Outcome<semantics::Proof> locally_integrable(
    Expression body, IntegrationDomain domain, Context &context);

} // namespace lmcas::calculus::integral_detail
