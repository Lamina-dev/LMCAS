#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::analysis {

enum class LaurentSingularity { Regular, Removable, Pole, Essential };
struct LaurentExpansion {
    Expression value;
    LaurentSingularity singularity;
    std::size_t pole_order;
    Expression residue;
    std::vector<semantics::Condition> conditions;
};

/* Retain powers from -negative_order through positive_order, inclusively.
 * Singularity, pole order and residue describe the complete function germ.
 * Centers are finite and independent of the complex expansion variable. */
LMCAS_KERNEL_API Outcome<std::optional<LaurentExpansion>> laurent_series(
    Expression value, Expression variable, Expression center,
    std::size_t negative_order, std::size_t positive_order, Context &context);

/* Expansion at positive real infinity through the reciprocal power order.
 * The retained expression carries every premise used by the local proof. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> asymptotic_series(
    Expression value, Expression variable, std::size_t order, Context &context);

/* Fourier partial sum on [-period/2, period/2], including the constant term
 * and the requested number of harmonics. All integrations share context. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> fourier_series(
    Expression value, Expression variable, Expression period,
    std::size_t harmonics, Context &context);

} // namespace lmcas::analysis
