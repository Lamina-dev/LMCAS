#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::fft {

enum class Direction { Forward, Inverse };
enum class Algorithm { Auto, Radix4 };

/* Input is a nonempty immutable Vector of finite real/complex numeric scalars.
 * Auto supports every positive length without padding; Radix4 requires a power
 * of four. Forward uses negative phase; inverse uses positive phase and 1/n.
 * Precision is mandatory and positive. Stored Decimal payloads survive input
 * conversion unchanged; exact ratios/closed expressions use guarded precision.
 * Each output is Complex with both components marked approximate precision.
 * Size-dependent guard digits reduce arithmetic error but do not certify exact
 * DFT rounding or relative accuracy in bins suffering cancellation. */
LMCAS_KERNEL_API Outcome<Expression> transform(
    Expression input, Direction direction, std::int64_t precision, Context &context,
    Algorithm algorithm = Algorithm::Auto);

LMCAS_KERNEL_API Outcome<std::size_t> next_radix4_size(std::size_t size, Context &context);

/* Storage-only zero padding. Existing Decimal payloads are not rounded again;
 * output components carry precision, including zero-filled entries. */
LMCAS_KERNEL_API Outcome<Expression> pad_radix4(
    Expression input, std::int64_t precision, Context &context);

} // namespace lmcas::fft
