#pragma once

#include <lmcas/semantics.hpp>
#include <array>

namespace lmcas::semantics::detail {

struct SemanticAccess {
    using Environment = Context::Environment;
    static Environment &environment(Context &context) noexcept { return *context.environment_; }
    static const std::vector<Condition> &roots(const Assumptions &value) { return value.roots_; }
    static const std::vector<std::vector<Condition>> &layers(const Assumptions &value) { return value.layers_; }
    static Proof proof(Verdict verdict, std::vector<Condition> conditions = {}) {
        return Proof(verdict, std::move(conditions));
    }
    static Proof negated(Proof proof) {
        if (proof.verdict_ != Verdict::Undetermined)
            proof.verdict_ = proof.verdict_ == Verdict::Proven ? Verdict::Disproven : Verdict::Proven;
        return proof;
    }
    static Result result(ResultKind kind, Expression expression, std::vector<Condition> conditions) {
        return Result(kind, std::move(expression), std::move(conditions));
    }
};

// Combine finite scalar monomials without expanding sums or powers.
Outcome<Expression> collect_terms(const Expression &value, Context &context);

// Exact polynomial identities retain the domain premises of their reductions.
Outcome<Result> polynomial_normal_form(const Expression &value, Context &context);

struct RationalExpression {
    Expression numerator;
    std::optional<Expression> denominator;
    std::vector<Condition> conditions;
};
// An absent denominator is one; premises retain original divisor and zero-power domains.
Outcome<std::optional<RationalExpression>> rational_form(const Expression &value, Context &context);

// Non-mask properties and proposition facts share the Context's scoped graph.
bool extended_property(Property property) noexcept;
Outcome<Proof> query_extended(const Expression &value, Property property, Context &context);
Outcome<Proof> rational_value(const Expression &value, Context &context);
bool functional_property(Property property) noexcept;
bool same_scope(const Condition &left, const Condition &right) noexcept;
Outcome<bool> condition_occurs_free(const Condition &condition, const Expression &variable,
    lmcas::detail::Execution &execution);
Outcome<std::vector<Expression>> condition_free_variables(
    const Condition &condition, lmcas::detail::Execution &execution);
Outcome<void> validate_condition(const Condition &condition, Context &context);
Outcome<void> measure_condition(const Condition &condition, lmcas::detail::Execution &execution);
Outcome<void> measure_condition(const Condition &condition, lmcas::detail::Execution &execution,
    std::size_t &nodes);
Outcome<bool> condition_equal(const Condition &left, const Condition &right,
    lmcas::detail::Execution &execution, bool compare_truth = true);
Outcome<void> close_facts(std::vector<Condition> &facts, std::size_t inherited, Context &context);
Outcome<void> validate_facts(const std::vector<Condition> &facts, std::size_t inherited, Context &context);
inline constexpr std::array transferred_properties{Property::Real, Property::Integer, Property::Nonzero,
    Property::Positive, Property::Nonnegative, Property::Zero, Property::Rational, Property::Algebraic,
    Property::Transcendental, Property::Even, Property::Odd};
using EqualityProperties = std::array<std::optional<bool>, transferred_properties.size()>;
Outcome<void> equality_properties(const Expression &value, EqualityProperties &properties, Context &context);
Outcome<std::optional<bool>> assumed_truth(const Expression &value, Context &context);
// A weak inequality contributes a non-strict edge in the requested direction.
Outcome<std::optional<int>> zero_endpoint_order(const Expression &subject, bool zero_first, Context &context);
// Possible real orders: less=1, equal=2, greater=4.
// A known zero order carries the caller's structural signs into both graph searches.
Outcome<unsigned> assumed_order(const Expression &left, const Expression &right, Context &context,
    std::optional<unsigned> known_zero_order = {});

class ScopedFacts {
public:
    explicit ScopedFacts(Context &context, bool structural = false);
    ScopedFacts(Context &context, const std::vector<Condition> &roots, const std::vector<Condition> &facts);
    ~ScopedFacts();
    ScopedFacts(const ScopedFacts &) = delete;
    ScopedFacts &operator=(const ScopedFacts &) = delete;
    const std::vector<Condition> *facts() const noexcept { return facts_; }
    bool structural() const noexcept { return structural_; }
    const lmcas::detail::AssumptionScope *scope() const noexcept { return scope_; }
    const lmcas::detail::AssumptionScope *base_scope() const noexcept { return base_scope_; }
    static const ScopedFacts *current(Context &context) noexcept { return SemanticAccess::environment(context).facts; }
    bool active(Context &context) const noexcept {
        return current(context) == this && environment_.scope == scope_;
    }
private:
    friend class Reasoning;
    SemanticAccess::Environment &environment_;
    const ScopedFacts *parent_;
    const lmcas::detail::AssumptionScope *scope_;
    const lmcas::detail::AssumptionScope *base_scope_ = nullptr;
    const std::vector<Condition> *roots_ = nullptr;
    const std::vector<Condition> *facts_ = nullptr;
    std::vector<Condition> storage_;
    bool settled_ = false;
    bool structural_;
};

struct PeriodDeclaration {
    Expression coordinate;
    Expression application;
    Expression shift;
    std::vector<Condition> conditions;
};
Outcome<PeriodDeclaration> period_declaration(const Expression &value, Context &context);
Outcome<Expression> period_coordinate(const Expression &value, Context &context);

} // namespace lmcas::semantics::detail
