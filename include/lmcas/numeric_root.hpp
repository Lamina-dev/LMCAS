#pragma once

#include <lmcas/numeric_function.hpp>
#include <lmcas/solve.hpp>

namespace lmcas::numeric {

enum class RootMethod { Bisection, Newton, Secant };
enum class RootStop {
    ResidualTolerance, BracketTolerance, StepTolerance, IterationLimit,
    DerivativeLimit, SecantLimit, RoundoffLimit, StepSizeLimit, Stagnation
};
enum class RootStepTolerance { Maximum, SumWithUnitScale };

/* Iterations default to Budget::unlimited; explicit zero prevents iteration. */
struct RootControls {
    Expression residual_tolerance;
    Expression absolute_step_tolerance;
    Expression relative_step_tolerance;
    Expression minimum_derivative;
    std::optional<Expression> derivative_step;
    std::size_t maximum_iterations = Budget::unlimited;
    std::optional<Expression> minimum_step = std::nullopt;
    RootStepTolerance step_tolerance = RootStepTolerance::Maximum;
    /** Scale residual_tolerance by |f(initial)| for Newton and secant. */
    bool relative_residual = false;
};

struct RootProblem {
    RootMethod method;
    RootControls controls;
    Callback function;
    Callback derivative;
    std::optional<Expression> initial;
    std::optional<Expression> second_initial;
    std::optional<Expression> lower;
    std::optional<Expression> upper;
};

struct RootPoint {
    Expression value;
    Expression function_value;
    Expression absolute_residual;
};
struct RootEstimate {
    RootStop stop;
    std::optional<RootPoint> point;
    std::size_t iterations;
    std::size_t function_evaluations;
    std::size_t derivative_evaluations;
    std::uint32_t numeric_status;

    bool converged() const noexcept {
        return stop == RootStop::ResidualTolerance || stop == RootStop::BracketTolerance;
    }
};

/* Precision is positive and explicit. Bisection requires an ordered bracket;
 * a degenerate bracket succeeds when its endpoint meets residual tolerance.
 * Newton accepts an optional bracket and analytic derivative; otherwise its
 * positive derivative_step scales a centered difference by max(1,abs(x)).
 * Secant requires two distinct initial values. Tolerances and derivative
 * threshold are finite nonnegative magnitudes. An optional nonnegative
 * minimum_step stops Newton/secant after tolerance tests, without convergence.
 * Maximum uses max(absolute,relative*abs(x)); SumWithUnitScale uses
 * absolute+relative*max(1,abs(x)). A continuous bracketed function supplies the
 * existence premise. Step tolerance alone is not convergence; the returned
 * residual supplies independent evidence. Scientific limits retain the last
 * completed point; execution errors return Failure.
 * numeric_status is the caller Context's cumulative snapshot. */
LMCAS_KERNEL_API Outcome<RootEstimate> root(
    const RootProblem &request, std::int64_t precision, Context &context);

struct FiniteRootApproximations {
    std::vector<solve::PolynomialRoot> roots;
    bool complete;
    std::vector<semantics::Condition> conditions{};
};
using RootSearch = std::variant<FiniteRootApproximations, solve::AllPolynomialSolutions, RootEstimate>;

/* Exact Q polynomials use the complete algebraic solver and round each distinct
 * real root once, preserving multiplicity and coefficient premises. A root-count cap marks truncation.
 * Other expressions perform one Newton search, starting at initial or zero,
 * with a resolved symbolic derivative or the supplied finite-difference step.
 * The variant distinguishes a complete finite set, all real roots and a local
 * numerical attempt. maximum_roots=0 returns an empty incomplete selection. */
LMCAS_KERNEL_API Outcome<RootSearch> roots(Expression expression, Expression variable,
    const RootControls &controls, std::optional<Expression> initial,
    std::optional<std::size_t> maximum_roots, std::int64_t precision, Context &context);

/* Depth defaults to Budget::unlimited; zero prevents subdivision. */
struct IsolationControls {
    Expression minimum_width;
    std::size_t maximum_depth = Budget::unlimited;
    std::optional<std::size_t> maximum_intervals = std::nullopt;
};
struct RootInterval { Expression lower; Expression upper; bool unique; };
struct RootIsolation {
    std::vector<RootInterval> intervals;
    bool complete;
    std::vector<semantics::Condition> conditions{};
};

/* Bounds are ordered finite real values (equal bounds are allowed), and width
 * is positive. maximum_depth bounds bisection depth; maximum_intervals bounds
 * examined cells, not the retained coverage. A zero cap retains the whole
 * interval unresolved. Exact polynomial roots do not require subdivision.
 * unique certifies exactly one root, not just a small sampled residual.
 * Nonunique intervals retain every region not proved root-free or isolated;
 * complete requires mathematical coverage and root-count evidence. */
LMCAS_KERNEL_API Outcome<RootIsolation> isolate_roots(
    Expression expression, Expression variable, Expression lower, Expression upper,
    const IsolationControls &controls, std::int64_t precision, Context &context);

struct BoundedRoots {
    std::vector<RootPoint> roots;
    std::vector<RootInterval> unresolved;
    bool complete;
    std::vector<semantics::Condition> conditions{};
};

/* Refinement uses the explicit RootControls and preserves original-expression
 * residuals. Uncertified candidates never discharge unresolved coverage.
 * Caps and scientific stopping retain unresolved intervals; invalid controls
 * and execution failures return Failure. Distinct certified roots are never
 * merged merely because their approximations are close. */
LMCAS_KERNEL_API Outcome<BoundedRoots> search_roots(
    Expression expression, Expression variable, Expression lower, Expression upper,
    const IsolationControls &isolation, const RootControls &refinement,
    std::optional<std::size_t> maximum_roots, std::int64_t precision, Context &context);

} // namespace lmcas::numeric
