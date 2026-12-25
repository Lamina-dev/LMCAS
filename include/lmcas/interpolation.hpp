#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::interpolation {

enum class Method { Linear, Lagrange, CubicSpline, PCHIP, Akima };
enum class Boundary { Natural, Clamped, NotAKnot, Periodic };
enum class GridMethod { Bilinear, Bicubic };

struct Controls {
    Boundary boundary;
    std::optional<Expression> derivative_left;
    std::optional<Expression> derivative_right;
    std::optional<Expression> periodic_tolerance;
    std::optional<Expression> akima_tolerance;
};

struct Problem {
    Method method;
    Controls controls;
    Expression x;
    Expression y;
    Expression queries;
};

struct GridProblem {
    GridMethod method;
    Expression x;
    Expression y;
    Expression values;
    Expression query_x;
    Expression query_y;
};

/* Inputs and outputs are immutable explicit vectors; grid values are an
 * x.size-by-y.size row-major matrix. Precision is mandatory and positive.
 * Finite real entries retain their stored Decimal payload. Check ordering
 * and bounds before lowering ratios. Coordinates use extra digits for close
 * spacings beyond the p+16+digits(maximum axis count) working precision.
 * Numeric builds coefficients once per batch and rounds outputs at p.
 * Minimum nodes: Linear/PCHIP 2, Lagrange 1, CubicSpline 3, Akima 5;
 * Bilinear/Bicubic require 2/4 nodes per axis. Axes are strictly increasing
 * except distinct, unsorted Lagrange nodes. Only Lagrange extrapolates.
 * Clamped splines require both derivatives; periodic splines require a
 * nonnegative endpoint-value tolerance. Akima requires a nonnegative
 * slope-change tolerance (zero selects the exact-zero mean-slope rule).
 * Other controls are ignored. Periodic queries are not wrapped.
 * Intermediate Decimal arithmetic is nearest-even with guard digits, not a
 * correctly-rounded interpolation certificate. Failures return no output. */
LMCAS_KERNEL_API Outcome<Expression> evaluate(
    const Problem &request, std::int64_t precision, Context &context);
LMCAS_KERNEL_API Outcome<Expression> evaluate_grid(
    const GridProblem &request, std::int64_t precision, Context &context);

} // namespace lmcas::interpolation
