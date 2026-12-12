#pragma once

#include <lmcas/ode.hpp>
#include <lmcas/transforms.hpp>

namespace lmcas::ode {

/* y' = A y for a real, constant square matrix. With no data the vector
 * basis is normalized at zero. Supplying both time and state gives the
 * unique vector solution in particular, with an empty basis. */
LMCAS_KERNEL_API Outcome<std::optional<LinearFamily>> constant_system(
    Expression matrix, Expression variable, std::optional<Expression> initial_time,
    std::optional<Expression> initial_state, Context &context);

struct LaplaceSolution {
    analysis::Transform transform;
    LinearFamily solution;
};

/* Unilateral transform at zero. Coefficients descend in derivative order;
 * the state vector lists the value and successive derivatives. The region
 * bounds Re(spectral); the inverse is for variable >= 0. */
LMCAS_KERNEL_API Outcome<std::optional<LaplaceSolution>> laplace_initial_value(
    const std::vector<Expression> &coefficients, Expression forcing, Expression variable,
    Expression spectral, Expression initial_time, Expression initial_state, Context &context);

} // namespace lmcas::ode
