#pragma once

#include <lmcas/polynomial.hpp>
#include <lmcas/semantics.hpp>

namespace lmcas::analysis {

/* Ascending coefficients. Multiplication and composition retain exactly order
 * coefficients, including trailing zeros; order must be positive. Empty lists
 * denote zero. Composition requires a proved g(0) = 0. */
LMCAS_KERNEL_API Outcome<std::vector<Expression>> add_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Expression>> multiply_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b,
    std::size_t order, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Expression>> compose_series(
    const std::vector<Expression> &f, const std::vector<Expression> &g,
    std::size_t order, Context &context);

/* Without an explicit order the lists are known prefixes: a list of length
 * n has an unknown O(x^n) tail. The result length is the propagated order. */
LMCAS_KERNEL_API Outcome<std::vector<Expression>> multiply_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Expression>> compose_series(
    const std::vector<Expression> &f, const std::vector<Expression> &g, Context &context);

/** Compositional inverse modulo x^order, or x^f.size() for a known prefix.
 * Requires f(0) = 0 and a nonzero linear coefficient. A symbolic unit carries
 * its nonvanishing condition; the result includes the constant zero. */
LMCAS_KERNEL_API Outcome<algebra::PolynomialCoefficients> revert_series(
    const std::vector<Expression> &f, std::size_t order, Context &context);
LMCAS_KERNEL_API Outcome<algebra::PolynomialCoefficients> revert_series(
    const std::vector<Expression> &f, Context &context);

/** Principal value + O(remainder) on the positive path at zero or infinity.
 * Order bounds the power of x (1/x at infinity) in each exponential
 * amplitude. Compositions in a flat or inverse-logarithmic infinitesimal
 * use its Taylor degree. Independent sectors may have summed error bounds.
 * Both expressions use ordinary serializable nodes. Conditions qualify both. */
struct SeriesExpansion {
    Expression value;
    Expression remainder;
    std::vector<semantics::Condition> conditions;
};
LMCAS_KERNEL_API Outcome<std::optional<SeriesExpansion>> series(
    Expression value, Expression variable, std::size_t order, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<SeriesExpansion>> series_at_infinity(
    Expression value, Expression variable, std::size_t order, Context &context);

/** Differentiate the germ before clipping to order at 0+. */
LMCAS_KERNEL_API Outcome<std::optional<SeriesExpansion>> differentiate_series(
    Expression value, Expression variable, std::size_t order, Context &context);
/** Local antiderivative at 0+, modulo an additive constant. */
LMCAS_KERNEL_API Outcome<std::optional<SeriesExpansion>> integrate_series(
    Expression value, Expression variable, std::size_t order, Context &context);
/** Revert a vanishing Puiseux germ at zero. Ramification selects the
 * positive local root; an ordinary linear unit need only be nonzero. */
LMCAS_KERNEL_API Outcome<std::optional<SeriesExpansion>> inverse_series(
    Expression value, Expression variable, std::size_t order, Context &context);
/** Compare magnitudes at 0+: -1 for o(right), 0 for equal order, +1
 * for dominance. The right germ must not vanish identically. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> compare_scales(
    Expression left, Expression right, Expression variable, Context &context);

/** All complex branches of equation(variable, dependent) = 0 with multiplicity,
 * for variable - center approaching zero from above. Includes poles and all
 * powers through order. Symbolic sheets are local germs; the returned
 * premises exclude parameter collisions. Recompute at exceptional values.
 * Empty optional means unsupported, not no branches. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<SeriesExpansion>>> puiseux(
    Expression equation, Expression variable, Expression dependent, Expression center,
    std::size_t order, Context &context);
/** Dimension of the local quotient of two plane curves at (x0, y0).
 * Zero off the intersection, positive infinity for a shared local component.
 * Symbolic coefficients give generic multiplicity under the stated premises. */
LMCAS_KERNEL_API Outcome<std::optional<algebra::PolynomialValue>> intersection_multiplicity(
    Expression first, Expression second, Expression x, Expression y,
    Expression x0, Expression y0, Context &context);
/* Coefficient of (variable-center)^index. Concrete indices may be signed;
 * symbolic indices range over nonnegative integers. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> series_coefficient(
    Expression value, Expression variable, Expression center, Expression index, Context &context);

/** Principal part of a meromorphic germ, excluding the constant term.
 * An empty optional means no finite principal part was established. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> laurent_principal_part(
    Expression value, Expression variable, Expression center, Context &context);

/** Real Fourier series on (-period/2,period/2). The constant is the mean;
 * the coefficients multiply cos(2*pi*index*x/period) and sin(2*pi*index*x/period)
 * for positive integer index. The endpoint sum applies at both ends. */
struct FourierCoefficients {
    Expression constant;
    Expression cosine;
    Expression sine;
    Expression endpoint_sum;
    std::vector<semantics::Condition> conditions;
};
/** Compute all real Fourier coefficients of an exact polynomial on the
 * centered period, or return an empty optional for unsupported input. */
LMCAS_KERNEL_API Outcome<std::optional<FourierCoefficients>> fourier_coefficients(
    Expression value, Expression variable, Expression period, Expression index, Context &context);

/** Solve u[k] = forcing + sum_j coefficients[j]*u[k-1-j] after the given
 * consecutive initial values starting at first. The formula is for integer
 * index >= first. A missing limit means no finite limit was established.
 * Exact constant coefficients use the companion matrix's full spectrum.
 * Rational functions of k over Q use rational solutions regular from first;
 * coefficients and forcing must be defined at every step after the initial data. */
struct RecurrenceSolution {
    Expression value;
    std::optional<Expression> limit;
    std::vector<semantics::Condition> conditions;
};
/** Return the closed form and any proved steady state; an empty optional
 * means the recurrence was not solved. Coefficients start at lag one. */
LMCAS_KERNEL_API Outcome<std::optional<RecurrenceSolution>> linear_recurrence(
    const std::vector<Expression> &coefficients, Expression forcing, const std::vector<Expression> &initial,
    Expression first, Expression index, Context &context);

struct SeriesRadius {
    Expression value;
    std::vector<semantics::Condition> conditions;
};
enum class ConvergenceVerdict { Convergent, Divergent };
enum class ConvergenceMethod { Geometric, Power, Ratio, Term, Leibniz, Raabe, Root, Comparison };
struct SeriesConvergence {
    ConvergenceVerdict verdict;
    ConvergenceMethod method;
    std::vector<semantics::Condition> conditions;
};
/** Exact convergence sets for a real parameter on the positive integer tail.
 * Points in interval but not in absolute are conditionally convergent.
 * Empty optional means the complete classification could not be proved. */
struct ConvergenceInterval {
    Expression interval;
    Expression absolute;
    std::vector<semantics::Condition> conditions;
};
/** Classify a geometric, power or logarithmic series with affine dependence
 * on a real parameter in its ratio or exponent. */
LMCAS_KERNEL_API Outcome<std::optional<ConvergenceInterval>> convergence_interval(
    Expression term, Expression index, Expression parameter, Context &context);
/** Approximate sum(term, index = first .. infinity), including first and
 * exactly order Bernoulli corrections. The error is an absolute bound,
 * not an asymptotic order. Empty optional means no bound was established. */
struct TailEstimate {
    Expression value;
    Expression error;
    std::vector<semantics::Condition> conditions;
};
LMCAS_KERNEL_API Outcome<std::optional<TailEstimate>> euler_maclaurin(
    Expression term, Expression index, Expression first, std::size_t order, Context &context);

struct SequenceLimit {
    Expression value;
    std::vector<semantics::Condition> conditions;
};

/* The index ranges over the positive integer tail; finitely many initial
 * singularities do not affect these results. Empty optional means undecided,
 * not divergent. Leibniz proves ordinary, not necessarily absolute, convergence.
 * Conditions qualify the recognized mathematical statement. */
LMCAS_KERNEL_API Outcome<std::optional<SeriesRadius>> convergence_radius(
    Expression coefficient, Expression index, Context &context);
/* This nonempty list denotes the complete finite polynomial, never an
 * unspecified infinite tail. Coefficients must be independent of variable. */
LMCAS_KERNEL_API Outcome<std::optional<SeriesRadius>> convergence_radius(
    const std::vector<Expression> &coefficients, Expression variable, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<SeriesConvergence>> convergence_test(
    Expression term, Expression index, Context &context);
/* Upper/lower limits require a real sequence on an integer tail. Values may
 * be signed infinity; a failed continuous real limit alone proves nothing
 * about its integer subsequence. */
LMCAS_KERNEL_API Outcome<std::optional<SequenceLimit>> lim_sup(
    Expression term, Expression index, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<SequenceLimit>> lim_inf(
    Expression term, Expression index, Context &context);

} // namespace lmcas::analysis
