#pragma once

#include <lmcas/expression.hpp>
#include <string>

namespace lmcas {
class Rule;
namespace semantics {

enum class Property {
    Defined, Real, Integer, Nonzero, Positive, Nonnegative, ExtendedReal, Finite, PrincipalLogInterior,
    Rational, Algebraic, Transcendental, Complex, Natural, PositiveInteger,
    Negative, Nonpositive, Zero, Divergent, PositiveDefinite, PositiveSemidefinite, Truth, Periodic,
    Even, Odd, Bounded, Unbounded, Continuous, Differentiable, Increasing, Decreasing,
    Nondecreasing, Nonincreasing, NegativeDefinite, NegativeSemidefinite, Indefinite
};
enum class Verdict { Proven, Disproven, Undetermined };

/* Canonical enum names are shared by persistence and language adapters.
 * Parsing also accepts lowercase/snake_case. Invalid inputs return empty. */
LMCAS_KERNEL_API std::string_view property_name(Property property) noexcept;
LMCAS_KERNEL_API std::optional<Property> property_from_name(std::string_view name) noexcept;

/* The coordinate binds the subject only, not the interval endpoints.
 * Functional properties quantify over this real Interval; variable must be a
 * scalar Symbol and subject a scalar expression (for example f(x), not a
 * scalar symbol standing in for a function). Endpoint symbols retain their
 * outer bindings, including symbols with the coordinate's name. */
struct FunctionalScope {
    Expression variable;
    Expression interval;
};

/* Truth is pointwise. Periodic declares a universally bound shifted functional
 * equality f(...,x+T,...)=f(...,x,...), with one uniquely identified coordinate.
 * Its nonzero real shift and parameter-domain premises remain explicit. */
struct Condition {
    Expression subject;
    Property property;
    bool truth = true;
    std::optional<FunctionalScope> scope{};
};

LMCAS_KERNEL_API bool same_structure(const Condition &left, const Condition &right) noexcept;
LMCAS_KERNEL_API std::uint64_t structural_hash(const Condition &condition) noexcept;
/* Simultaneous, outermost-first, capture-avoiding substitution preserves polarity
 * and functional scope: the coordinate binds the subject; interval endpoints
 * remain free. Matching follows the expression substitution rules. */
LMCAS_KERNEL_API Outcome<Condition> substitute(Condition condition, const Rule &replacement, Context &context);
LMCAS_KERNEL_API Outcome<Condition> substitute(
    Condition condition, const std::vector<Rule> &replacements, Context &context);
/* Discharge changed premises after substitution. False premises fail with
 * Domain; unchanged and undecided premises remain restrictions. */
LMCAS_KERNEL_API Outcome<std::vector<Condition>> specialize_conditions(
    const std::vector<Condition> &conditions, const Rule &replacement, Context &context);
LMCAS_KERNEL_API Outcome<std::vector<Condition>> specialize_conditions(
    const std::vector<Condition> &conditions, const std::vector<Rule> &replacements, Context &context);

namespace detail { struct SemanticAccess; }

/* Verdicts are relative to the Context's immutable hypotheses. For equivalence,
 * conditions() states the common domain on which the verdict holds. */
class Proof {
public:
    Verdict verdict() const noexcept { return verdict_; }
    const std::vector<Condition> &conditions() const noexcept { return conditions_; }
private:
    friend struct detail::SemanticAccess;
    Proof(Verdict verdict, std::vector<Condition> conditions)
        : verdict_(verdict), conditions_(std::move(conditions)) {}
    Verdict verdict_;
    std::vector<Condition> conditions_;
};

enum class ResultKind { Value, Conditional, Unevaluated };

/* Conditional values require every listed condition. Unevaluated retains the
 * expression; it is neither an execution failure nor a proof of impossibility. */
class Result {
public:
    ResultKind kind() const noexcept { return kind_; }
    const Expression &expression() const noexcept { return expression_; }
    const std::vector<Condition> &conditions() const noexcept { return conditions_; }
private:
    friend struct detail::SemanticAccess;
    friend Outcome<Result> retain_assumptions(const Expression &, Result, Context &);
    Result(ResultKind kind, Expression expression, std::vector<Condition> conditions)
        : kind_(kind), expression_(std::move(expression)), conditions_(std::move(conditions)) {}
    ResultKind kind_;
    Expression expression_;
    std::vector<Condition> conditions_;
};

/** Export a result before leaving a local snapshot. Retain the connected
 * declared premises of the original request, excluding bound coordinates. */
LMCAS_KERNEL_API Outcome<Result> retain_assumptions(const Expression &input, Result result, Context &context);

/* Default symbols are defined finite complex scalars; SymbolDomain::Value
 * symbols are defined arbitrary values without a fixed shape or scalar domain.
 * Defined queries can be Disproven; other properties of a known undefined term
 * fail with Domain. Complex
 * components must be finite real values. At zero, principal powers require Re(exponent)>0;
 * zero^zero is undefined. No floating tolerance is used to prove a property. */
LMCAS_KERNEL_API Outcome<Proof> query(const Expression &expression, Property property, Context &context);
/* A false condition queries the negation. Continuous/Differentiable and the
 * four monotonicity properties require a scope. Bounded/Unbounded optionally
 * use one; without it they describe the declared subject's range. Pointwise
 * Finite does not imply Bounded, including when Finite is an explicit hypothesis. */
LMCAS_KERNEL_API Outcome<Proof> query(const Condition &condition, Context &context);
/** Check prerequisites in order against the active hypotheses, never adding
 * them as facts. Return the first non-Proven verdict, or Proven for success. */
LMCAS_KERNEL_API Outcome<Verdict> check_conditions(const std::vector<Condition> &conditions, Context &context);
/** Resolve a proof for unconditional use. If any prerequisite (including its
 * own prerequisites) is false or unknown, the conclusion is Undetermined. */
LMCAS_KERNEL_API Outcome<Verdict> resolve(const Proof &proof, Context &context);
/** Apply the prerequisites of an input value to a query about that value.
 * Keep the query's own conditions when the input is valid; otherwise return
 * Undetermined. Execution failures propagate independently of the verdict. */
LMCAS_KERNEL_API Outcome<Proof> conditioned(Proof proof, const std::vector<Condition> &premises, Context &context);
/* Proves the element domain of vectors, matrices and tensors, including held
 * arithmetic and matrix exponential results. Operand domains are not element
 * domains: closure rules and simplification establish the result domain.
 * NumericExpressions admits scalar/proposition entries but not quantities.
 * Empty aggregates satisfy every domain; unresolved shape/domain is Undetermined.
 * Known non-aggregate and quantity inputs are InvalidArgument. Premises must be
 * proved in the active Context; otherwise the result stays Undetermined. */
LMCAS_KERNEL_API Outcome<Proof> elements_in_domain(Expression value, NumberDomain domain, Context &context);
/* A certified real interval enclosure from the active facts and supported
 * arithmetic. Empty means no enclosure is proved. Symbolic endpoints remain
 * explicit; an enclosure is not by itself a uniform Bounded proof. */
LMCAS_KERNEL_API Outcome<std::optional<Expression>> bounds(const Expression &expression, Context &context);
/** Collect exact finite scalar terms and factors without distributing products
 * or introducing premises. Ordered approximations, bindings, quantities and
 * non-scalar graphs are left intact. */
LMCAS_KERNEL_API Outcome<Expression> normalize(Expression expression, Context &context);
LMCAS_KERNEL_API Outcome<Result> simplify(const Expression &expression, Context &context);
LMCAS_KERNEL_API Outcome<Result> formal_simplify(const Expression &expression, Context &context);
/* Equality is on the stated common domain, not a claim that both operands
 * have identical domains. Numerical leaves compare their actual stored values;
 * symbolic approximate arithmetic is not reassociated or cancelled. */
LMCAS_KERNEL_API Outcome<Proof> equivalent(const Expression &left, const Expression &right, Context &context);

struct Periodicity {
    Proof proof;
    /* Empty for a constant: every positive real shift is a period, but there
     * is no distinguished fundamental period. Also empty for unproved results. */
    std::optional<Expression> period;
};
LMCAS_KERNEL_API Outcome<Periodicity> periodicity(
    const Expression &expression, const Expression &variable, Context &context);

} // namespace semantics

/* create() strictly conjoins the active hypotheses. Across immutable layers,
 * a typed declaration replaces its family only for the same explicit subject
 * and functional interval. Propositions always conjoin; only variable binders
 * hide hypotheses mentioning a coordinate. Contradictions fail with ConflictingRules. */
class Assumptions {
public:
    LMCAS_KERNEL_API static Outcome<std::shared_ptr<const Assumptions>> create(
        std::vector<semantics::Condition> facts, Context &context);
    /* Construct an empty root without inheriting the Context's hypotheses. */
    LMCAS_KERNEL_API static Outcome<std::shared_ptr<const Assumptions>> empty(Context &context);
    const std::vector<semantics::Condition> &facts() const noexcept { return facts_; }
    /* These operations use this snapshot, not the Context's hypotheses; the
     * Context supplies execution accounting and numerical policy only. */
    LMCAS_KERNEL_API Outcome<std::shared_ptr<const Assumptions>> with_facts(
        std::vector<semantics::Condition> facts, Context &context) const;
    LMCAS_KERNEL_API Outcome<std::shared_ptr<const Assumptions>> push_scope(Context &context) const;
    LMCAS_KERNEL_API Outcome<std::shared_ptr<const Assumptions>> pop_scope(Context &context) const;
    std::size_t depth() const noexcept { return layers_.size(); }
    /* LMCAS-ASSUMPTIONS/2 stores ordered layers, framed declared roots and
     * functional scopes. Closure is rebuilt from roots. */
    LMCAS_KERNEL_API Outcome<std::string> encode(Context &context) const;
    LMCAS_KERNEL_API static Outcome<std::shared_ptr<const Assumptions>> decode(
        std::string_view source, Context &context);
private:
    friend struct semantics::detail::SemanticAccess;
    static Outcome<std::shared_ptr<const Assumptions>> from_layers(
        std::vector<std::vector<semantics::Condition>> layers, Context &context,
        const Assumptions *base = nullptr);
    Assumptions(std::vector<std::vector<semantics::Condition>> layers,
                std::vector<semantics::Condition> roots, std::vector<semantics::Condition> facts)
        : layers_(std::move(layers)), roots_(std::move(roots)), facts_(std::move(facts)) {}
    std::vector<std::vector<semantics::Condition>> layers_;
    std::vector<semantics::Condition> roots_;
    std::vector<semantics::Condition> facts_;
};

/* Identity includes ordered declared roots in every scope, including hidden
 * roots. The empty root (depth()==1 && facts().empty()) has hash zero. */
LMCAS_KERNEL_API bool same_structure(const Assumptions &left, const Assumptions &right) noexcept;
LMCAS_KERNEL_API std::uint64_t structural_hash(const Assumptions &value) noexcept;

} // namespace lmcas
