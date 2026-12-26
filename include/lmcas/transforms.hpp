#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::analysis {

struct Transform {
    Expression value;
    std::vector<semantics::Condition> conditions;
    std::vector<semantics::Condition> region;
};

/* Conditions and region are conjunctive premises, not unconditional facts.
 * Laplace is unilateral on [0,infinity). The default spectral region is
 * real; a Complex assumption on the spectral symbol requests Re(s) bounds.
 * Compact polynomial pieces have no Laplace region restrictions. Values
 * at removable zero-frequency singularities are included in the result.
 * Integrable singularities at zero use a right limit of the integral. The
 * inverse gives its time domain separately (strictly positive for logarithms).
 * Fourier uses exp(-i*w*t); its inverse includes 1/(2*pi). Convolution is bilateral.
 * Z is unilateral, starting at integer index zero (so 0^0 remains undefined).
 * Its region includes conditionally convergent boundary points; z=0 is
 * allowed when all positive-index samples vanish.
 * These are ordinary convergent integrals/series, not distributions or principal values.
 * Empty optional means unrecognized, not divergence. Proved undefined input or
 * divergence fails with Domain; a failed sufficient bound remains unrecognized.
 * Variable-dependent rounded provenance is unrecognized; approximate values
 * independent of the integration/index variable retain their stored semantics.
 * Execution failures propagate. */
LMCAS_KERNEL_API Outcome<std::optional<Transform>> laplace(
    Expression value, Expression variable, Expression spectral, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Transform>> inverse_laplace(
    Expression value, Expression spectral, Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Transform>> fourier(
    Expression value, Expression variable, Expression spectral, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Transform>> inverse_fourier(
    Expression value, Expression spectral, Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Transform>> convolve(
    Expression left, Expression right, Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Transform>> z_transform(
    Expression value, Expression index, Expression spectral, Context &context);
/* Evaluates a held Transform graph without losing its conditions or convergence
 * region. The target is an outer expression, not a second bound variable. */
LMCAS_KERNEL_API Outcome<std::optional<Transform>> evaluate_transform(
    Expression held, Context &context);

} // namespace lmcas::analysis
