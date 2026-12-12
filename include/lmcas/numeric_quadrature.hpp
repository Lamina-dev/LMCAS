#pragma once

#include <lmcas/numeric_function.hpp>

namespace lmcas::numeric {

enum class QuadratureMethod {
    Trapezoid, Simpson, Legendre, AdaptiveSimpson, Romberg, TanhSinh, Hermite, Laguerre
};
enum class QuadratureStop { Complete, EvaluationLimit, DepthLimit, LevelLimit, RoundoffLimit };

/* Depth, level and evaluation limits default to Budget::unlimited.
 * Explicit zero and finite limits retain each method's stopping rules. */
struct QuadratureControls {
    std::size_t panels;
    std::size_t order;
    std::optional<Expression> absolute_tolerance;
    std::optional<Expression> relative_tolerance;
    std::size_t maximum_depth = Budget::unlimited;
    std::size_t maximum_levels = Budget::unlimited;
    std::size_t maximum_evaluations = Budget::unlimited;
};

struct QuadratureProblem {
    QuadratureMethod method;
    QuadratureControls controls;
    Callback function;
    std::optional<Expression> lower;
    std::optional<Expression> upper;
};

struct QuadratureEstimate {
    QuadratureStop stop;
    std::optional<Expression> value;
    std::optional<Expression> absolute_error;
    std::size_t evaluations;
    std::size_t refinements;
    std::uint32_t numeric_status;
};

/* Precision is positive and explicit. Finite bounds are oriented; Hermite and
 * Laguerre ignore bounds and use exp(-x*x) on R and exp(-x) on [0,infinity).
 * Trapezoid requires panels>=1; Simpson requires even panels>=2; Gaussian
 * orders are 1..20. Adaptive methods require nonnegative tolerances with at
 * least one positive. Error fields contain numerical estimators.
 * Simpson depth starts at zero; Romberg/tanh-sinh require positive levels.
 * Evaluation limits count callback invocations. Numerical stops retain the
 * last completed estimate; execution errors return Failure. Fixed rules have
 * no error estimate. numeric_status is the caller Context's cumulative snapshot. */
LMCAS_KERNEL_API Outcome<QuadratureEstimate> quadrature(
    const QuadratureProblem &request, std::int64_t precision, Context &context);

/* Fixed-rule estimates used by symbolic quadrature: Simpson returns the
 * Richardson extrapolation from panels and 2*panels, with |correction|;
 * Legendre returns the requested order and its difference from order+1
 * (order 20 compares 19). Other methods retain quadrature's own estimate. */
LMCAS_KERNEL_API Outcome<QuadratureEstimate> quadrature_estimate(
    const QuadratureProblem &request, std::int64_t precision, Context &context);

} // namespace lmcas::numeric
