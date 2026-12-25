#pragma once

#include <lmcas/semantics.hpp>
#include <lmcas/solve.hpp>
#include <variant>

namespace lmcas {

struct IntegrationDomain {
    Expression variable;
    Expression lower;
    Expression upper;
};

/* The variable binds only the integrand. Bounds retain their outer scope. */
LMCAS_KERNEL_API Outcome<Expression> integral(Expression integrand, IntegrationDomain domain, Context &context);

struct DifferentiationPoint {
    Expression variable;
    Expression at;
    BindingDomain domain;
};

/* The body uses a local variable; the evaluation point retains its outer scope. */
LMCAS_KERNEL_API Outcome<Expression> derivative(Expression value, DifferentiationPoint point, Context &context);

struct PrimitivePoint {
    Expression variable;
    Expression at;
    BindingDomain domain;
};

/* A local primitive family binds its integrand coordinate; its argument stays
 * free. Integration constants may depend on free parameters. Without a
 * normalization, parameter derivatives retain the original obligation.
 * The expression retains the integration obligation and the chosen domain. */
LMCAS_KERNEL_API Outcome<Expression> primitive(Expression value, PrimitivePoint point, Context &context);

struct LimitPoint {
    Expression variable;
    Expression at;
    BindingDomain domain;
    LimitDirection direction;
};

/* The variable binds the body; the approach point retains its outer scope.
 * Real finite points have two sides. Complex Both uses a punctured complex
 * neighborhood; real infinity denotes a single tail. */
LMCAS_KERNEL_API Outcome<Expression> limit(Expression value, LimitPoint point, Context &context);

namespace calculus {
/* Resolve coordinate restrictions on the open integration segments or
 * punctured approach sides. Remaining conditions concern outer parameters.
 * Empty optional means the required domain could not be certified. */
LMCAS_KERNEL_API Outcome<std::optional<std::vector<semantics::Condition>>> bound_conditions(
    const std::vector<semantics::Condition> &conditions,
    const std::variant<IntegrationDomain, LimitPoint> &domain, Context &context);

/* Exact real-valued calculus. Complete binders retain their local coordinates,
 * evaluation points and unresolved obligations; free premises remain explicit. */
LMCAS_KERNEL_API Outcome<semantics::Result> evaluate_real(Expression expression, Context &context);

struct LimitDoesNotExist {};
using LimitResult = std::variant<semantics::Result, LimitDoesNotExist>;
/* Values include signed real infinity. Proven nonexistence has its own tag;
 * an unresolved proof retains the complete Limit in an Unevaluated result. */
LMCAS_KERNEL_API Outcome<LimitResult> limit(Expression limit, Context &context);
/** Simultaneous real limit along the domain in distinct coordinates at an
 * exact finite point. A uniform bound proves convergence; incompatible path
 * limits prove nonexistence. Empty means neither was certified. */
LMCAS_KERNEL_API Outcome<std::optional<LimitResult>> joint_limit(Expression value,
    const std::vector<Expression> &variables, const std::vector<Expression> &point, Context &context);

enum class Continuity { Continuous, Removable, Jump, Essential };
/* Real two-sided continuity. Classification requires pointwise proofs;
 * an empty optional preserves undecided side limits or value comparisons. */
LMCAS_KERNEL_API Outcome<std::optional<Continuity>> continuity_at(
    Expression value, Expression variable, Expression point, Context &context);
struct ObliqueAsymptote { Expression slope; Expression intercept; };
struct Asymptotes {
    std::vector<Expression> vertical;
    std::vector<Expression> horizontal;
    std::vector<ObliqueAsymptote> oblique;
    std::vector<semantics::Condition> conditions;
};
/* Complete real straight-line asymptotes in the recognized domain. Empty
 * lists are proved empty; incomplete domain or tail proofs return no value. */
LMCAS_KERNEL_API Outcome<std::optional<Asymptotes>> asymptotes(
    Expression value, Expression variable, Context &context);

/* Evaluate a definite Integral value, retaining its complete call when the
 * mathematical result or required domain conditions remain unresolved. */
LMCAS_KERNEL_API Outcome<semantics::Result> integrate(Expression integral, Context &context);
/** Cauchy principal value with an independent symmetric exclusion at each
 * interior pole. Supports exact rational functions on finite rational bounds
 * with rational interior poles. Endpoint poles and uncancelled even principal
 * parts fail with Domain; empty means the calculation is undecided. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> principal_value(
    Expression integral, Context &context);
/** Real parameter values for which the ordinary integral converges. Test
 * each side of every singularity independently, including infinite tails.
 * Unsupported local orders or real domains return empty optional.
 * Inherited coordinate restrictions are folded into the region. */
LMCAS_KERNEL_API Outcome<std::optional<solve::SolutionRegion>> integral_convergence(
    Expression integral, Expression parameter, solve::Conditions &premises, Context &context);
/* Evaluate local primitives, retaining unresolved leaves in the result graph.
 * The convenience overload uses a real coordinate with its variable left free. */
LMCAS_KERNEL_API Outcome<semantics::Result> antiderivative(Expression primitive, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> antiderivative(
    Expression value, Expression variable, Context &context);

/* A nonconstant exponential mode (N/Q) exp(P) in a finite sum over Q(x).
 * Liouville reduction requires R' + P'R = N/Q. With T the reduced
 * denominator of P', q = lcm(rad(Q), T), pole orders force R = q U/Q
 * for a polynomial U. B/W is the trial q U/Q. The nonzero residual
 * E = N - Q ((B/W)' + P' B/W) has no term at a pivot degree of
 * U -> q U' + (P' q + q' - q Q'/Q) U. For polynomial P this means
 * W = gcd(Q,Q') and deg(E) < deg(P' Q/W). */
struct ExponentialObstruction {
    Expression exponent;     // P
    Expression numerator;    // N
    Expression denominator;  // Q
    Expression divisor;      // W
    Expression candidate;    // B
    Expression residual;     // E
    std::vector<semantics::Condition> conditions;
    // For a pullback f(x) dx = h(t) dt, t = coordinate(x). The six
    // expressions above describe a mode of h, using the input variable
    // as the dummy t. Conditions always refer to the original chart.
    std::optional<Expression> coordinate = {};
};
/* On Y^index = radicand, the character component of the input is
 * candidate' + residual. With B = basis and H the product of the finite
 * factors with fractional valuation in B, residual = B A/H, deg A < deg H-1.
 * This nonzero differential has no residues. It is holomorphic if first_kind;
 * otherwise the reduced degree excludes an exact primitive in B C(x). */
struct AlgebraicObstruction {
    Expression radicand;
    std::size_t index;
    std::size_t character;
    Expression basis;
    Expression candidate;
    Expression residual;
    bool first_kind;
    std::vector<semantics::Condition> conditions;
};
using ElementaryIntegral = std::variant<semantics::Result, ExponentialObstruction, AlgebraicObstruction>;
/* A local real elementary primitive or a proof of non-elementarity. Empty
 * means outside the recognized field, not failure or a negative decision.
 * antiderivative may still return a special function in the negative case. */
LMCAS_KERNEL_API Outcome<std::optional<ElementaryIntegral>> elementary_integral(
    Expression value, Expression variable, Context &context);

LMCAS_KERNEL_API Outcome<semantics::Result> differentiate(Expression derivative, Context &context);
/* A proven-real variable selects a real derivative; otherwise the domain is complex. */
LMCAS_KERNEL_API Outcome<semantics::Result> differentiate(Expression value, Expression variable, Context &context);

/* For the scalar equation F = 0, return -F_x/F_y with the equation,
 * definedness and nonzero-denominator premises. Unresolved derivatives return
 * an empty optional; a known violated premise is a Domain failure. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> implicit_differentiate(
    Expression equation, Expression independent, Expression dependent, Context &context);
/* For a vector F of zero residuals solve F_y y' = -F_x in the listed
 * dependent coordinates. The Jacobian must be square and nonsingular. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> implicit_differentiate(
    Expression equations, Expression independent, const std::vector<Expression> &dependents, Context &context);
/* Partial-derivative coefficients in the listed order, including repeated
 * variables. Unresolved partials retain their complete Derivative expressions. */
LMCAS_KERNEL_API Outcome<semantics::Result> total_differential(
    Expression value, const std::vector<Expression> &variables, Context &context);
/* Coordinate derivatives use the same real/complex domain rule as
 * differentiate. Jacobian rows follow field components; Hessian entry (i,j)
 * differentiates first in variable i, then j, preserving listed order. */
LMCAS_KERNEL_API Outcome<semantics::Result> jacobian(
    Expression field, const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> hessian(
    Expression value, const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> divergence(
    Expression field, const std::vector<Expression> &variables, Context &context);
/* A two-dimensional field returns a one-component Vector; three dimensions
 * return the usual three-component curl. */
LMCAS_KERNEL_API Outcome<semantics::Result> curl(
    Expression field, const std::vector<Expression> &variables, Context &context);
/** One local real scalar potential with grad(phi) = field. The additive
 * constant is omitted. Returns no value unless every partial is verified. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> scalar_potential(
    Expression field, const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<semantics::Result> laplacian(
    Expression value, const std::vector<Expression> &variables, Context &context);
/* A positive order repeats differentiation along the normalized finite real
 * direction. A zero direction is a Domain failure. */
LMCAS_KERNEL_API Outcome<semantics::Result> directional_derivative(
    Expression value, const std::vector<Expression> &variables, Expression direction,
    std::size_t order, Context &context);

/* Solve value(variable) = target in the requested domain. The inverse unknown
 * is local; target retains its free variables. Unsupported polynomial syntax
 * or coefficient rings return an empty optional, distinct from No solutions. */
LMCAS_KERNEL_API Outcome<std::optional<solve::PolynomialSolutions>> preimages(
    Expression value, Expression variable, Expression target, solve::RootDomain domain, Context &context);
/* A unique real preimage with a proved nonzero real-path derivative gives its
 * reciprocal. No preimages or a zero derivative fail with Domain; ambiguous
 * branches, All solutions and unresolved calculations return an empty optional. */
LMCAS_KERNEL_API Outcome<std::optional<semantics::Result>> inverse_derivative(
    Expression value, Expression variable, Expression target, Context &context);
}

} // namespace lmcas
