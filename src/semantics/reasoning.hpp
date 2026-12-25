#pragma once

#include "tasks_internal.hpp"

#include <unordered_map>

namespace lmcas::semantics::detail {
using Execution = lmcas::detail::Execution;
using Recursion = lmcas::detail::Recursion;
using Kind = ExpressionKind;

/* Possible scalar categories. Finite complex values remain separate from the
 * two extended-real endpoints. */
inline constexpr unsigned undefined = 1U;
inline constexpr unsigned nonreal = 2U;
inline constexpr unsigned negative_integer = 4U;
inline constexpr unsigned negative_fraction = 8U;
inline constexpr unsigned zero = 16U;
inline constexpr unsigned positive_integer = 32U;
inline constexpr unsigned positive_fraction = 64U;
inline constexpr unsigned negative_infinity = 128U;
inline constexpr unsigned positive_infinity = 256U;
inline constexpr unsigned infinite = negative_infinity | positive_infinity;
inline constexpr unsigned negative = negative_integer | negative_fraction;
inline constexpr unsigned positive = positive_integer | positive_fraction;
inline constexpr unsigned real = negative | zero | positive;
inline constexpr unsigned integral = negative_integer | zero | positive_integer;
inline constexpr unsigned finite = nonreal | real;
inline constexpr unsigned extended_real = real | infinite;
inline constexpr unsigned defined = finite | infinite;
inline constexpr unsigned nonzero = defined & ~zero;
inline constexpr unsigned all = undefined | defined;

unsigned property_mask(Property property);
Verdict verdict(unsigned possibilities, Property property);
bool value_binding(Context &context);
bool special_cut(Function function);
bool number_is(const Expression &expression, std::int64_t value, Execution &execution);
std::optional<Expression> numeric_sqrt(const Expression &argument, Execution &execution);
std::optional<Expression> product_sqrt(const Expression &argument, Execution &execution);

enum class Normalization { Ordinary, AfterRewrite };
Expression normalize_scalar(const Expression &value, Execution &execution,
                            Normalization mode = Normalization::Ordinary);

struct Facts {
    unsigned values;
    bool approximate;
    bool is(Property property) const { return verdict(values, property) == Verdict::Proven; }
};

struct PolynomialShape {
    std::uint64_t functions;
    bool constant;
    bool piecewise;
};
struct Cached {
    Expression expression;
    std::optional<Facts> facts[2];
    std::optional<Expression> expansion;
    bool expanded = false;
    std::optional<PolynomialShape> polynomial_shape;
    std::optional<std::uint64_t> polynomial_residue;
    bool residue_computed = false;
    std::optional<bool> visible;
    const lmcas::detail::AssumptionScope *visibility_scope = nullptr;
    const lmcas::detail::AssumptionScope *visibility_frame = nullptr;
    bool matching_hypothesis[2]{};
    bool relational[2]{};
    std::optional<Expression> simplified{};
};

struct EvaluatedBinding {
    Expression expression;
    Outcome<Result> result;
};

class Reasoning {
public:
    explicit Reasoning(Context &context) : Reasoning(context, nullptr) {}
    Execution &execution() noexcept { return execution_; }
    Context &context() noexcept { return execution_.context(); }
    void measure(const Expression &expression, std::size_t &count);
    void measure(const Condition &condition, std::size_t &count);
    void measure(const Expression &expression);
    bool same(const Expression &left, const Expression &right) {
        return take(lmcas::detail::structural_equal(left, right, execution_));
    }

    bool number_is(const Expression &expression, std::int64_t value) {
        return detail::number_is(expression, value, execution_);
    }

    Facts infer(const Expression &expression);
    Facts structural_facts(const Expression &expression);
    Facts property_facts(const Expression &expression, Property property);
    bool is(const Expression &expression, Property property);
    Outcome<Proof> query_property(const Expression &expression, Property property, bool full = false);
    void append(std::vector<Condition> &conditions, const Expression &expression, Property property,
                bool truth = true, const std::optional<FunctionalScope> &scope = {});
    bool require(const Expression &expression, Property property, bool formal,
                 std::vector<Condition> &conditions);
    bool require_finite(const Expression &expression, bool formal, std::vector<Condition> &conditions);
    bool require_finite_nonzero(const Expression &expression, bool formal, std::vector<Condition> &conditions);
    void use_numeric_hypotheses() { numeric_hypotheses_ = true; }
    std::optional<Expression> known_number(const Expression &symbol);
    std::optional<Expression> exact_quotient(const Expression &a, const Expression &b);

    Expression rewrite(const Expression &expression, bool formal, std::vector<Condition> &conditions);
    Expression rewrite_value(const Expression &expression, bool formal, std::vector<Condition> &conditions);
    Expression rewrite_scalar(const Expression &expression, Expression a,
        std::optional<Expression> right, Facts facts, bool formal, std::vector<Condition> &conditions);
    bool equal(const Expression &left, const Expression &right);
    bool equal_scaled_terms(const Expression &left, const Expression &right);
    std::optional<Expression> cleared_numerator(const Expression &value);
    std::optional<detail::RationalExpression> rational_form(const Expression &value);

    struct Radical {
        Expression expression;
        Expression argument;
    };
    std::optional<Expression> real_square_root(const Expression &value);
    std::optional<Expression> real_radical_form(const Expression &value, std::vector<Condition> &conditions);
    Expression canonical_radical(const Expression &value, std::vector<Radical> &basis);
    Expression rational_radicals(const Expression &value, std::vector<Radical> &basis);
    Expression polynomial_identities(const Expression &value, std::vector<Radical> &radicals,
                                    bool quotients_only = false);
    std::optional<Expression> sine_phase(const Expression &value);
    Expression polynomial_normal_form(Expression value, std::vector<Condition> &conditions, bool zero_test = false);

private:
    Reasoning(Context &context, const Reasoning *parent);
    Cached &cached(const Expression &expression);
    Expression cancel_logarithms(const Expression &value);
    std::optional<Expression> radical_quotient(const Expression &a, const Expression &b, bool formal,
                                             std::vector<Condition> &conditions);
    std::optional<Expression> absolute_sum(const Expression &value);
    std::optional<Expression> algebraic_product(const Expression &product, bool formal,
                                               std::vector<Condition> &conditions);
    std::optional<Expression> circular_partner(const Expression &value, const Expression &factor);
    std::optional<Expression> circular_first(const Expression &value, const Expression &product);
    std::optional<Expression> strip_factors(const Expression &value, std::optional<Expression> &first,
                                           std::optional<Expression> &second);
    unsigned exponential_count(const Expression &value);
    std::optional<Expression> strip_exponentials(const Expression &value, std::optional<Expression> &argument);
    std::optional<std::size_t> select_piecewise(const Expression &expression);
    Facts piecewise_facts(const Expression &expression);

    struct FractionForm {
        Expression numerator;
        std::optional<Expression> denominator;
    };
    Expression fraction_binary(Kind kind, const Expression &left, const Expression &right);
    std::optional<Expression> denominator_product(std::optional<Expression> left,
                                                  std::optional<Expression> right);
    Expression numerator_product(Expression value, const std::optional<Expression> &factor);
    bool fraction_requirement(const Expression &value, Property property, std::vector<Condition> *conditions);
    // Finite nonzero denominators make a common numerator an equivalent zero test.
    std::optional<FractionForm> fraction_form(const Expression &value,
        std::vector<Condition> *conditions = nullptr, bool elementary = false);

    using Number = lmcas::detail::Number;
    const Number *scale_coefficient(const Expression &value);
    Expression scale_basis(Expression value);
    std::optional<Number> proportional(const Expression &source, const Expression &target);
    bool zero_premise(const Expression &value);
    bool nonzero_factor(const Expression &source, const Expression &factor);
    PolynomialShape polynomial_shape(const Expression &value);
    static constexpr std::uint64_t residue_prime = 65521;
    std::uint64_t residue_power(std::uint64_t base, std::uint64_t exponent);
    std::uint64_t integer_residue(const Number &number, std::uint64_t modulus);
    std::optional<std::uint64_t> polynomial_residue(const Expression &value);
    const Expression *expanded_hypothesis(const Expression &value);
    bool same_polynomial(const Expression &left, const Expression &right,
                         const lmcas::detail::AssumptionScope *frame);
    bool visible(const Expression &expression, const lmcas::detail::AssumptionScope *frame = nullptr);
    bool visible(const Condition &condition);
    std::optional<Expression> shifted_ratio(const Expression &a, const Expression &b,
                                            bool formal, std::vector<Condition> &conditions);
    std::optional<int> shift_order(const Expression &expression, const Expression &premise);
    bool has_approximation(const Expression &expression);
    Facts binding_facts(const Expression &expression);
    const Outcome<Result> &binding_result(const Expression &expression);
    Expression rewrite_binding(const Expression &expression, bool formal, std::vector<Condition> &conditions);
    bool same_target(const Expression &left, const Expression &right);

    Verdict positive_real_part(const Expression &expression);
    Facts infer_value(const Expression &expression);
    std::optional<unsigned> lambert_offset_sign(Function function, const Expression &argument, Facts input);
    std::optional<Facts> exponential_difference(const Expression &a, const Expression &b);
    std::optional<std::pair<Expression, Expression>> square_difference_bases(
        Kind kind, Expression a, Expression b);
    std::optional<Facts> square_difference(Kind kind, Expression a, Expression b);
    bool can_fold(Kind kind, const Expression &a, const Expression &b);
    Expression fold(Kind kind, const Expression &a, const Expression &b);
    static unsigned extended_values(lmcas::detail::ExtendedResult result);
    static lmcas::detail::ExtendedOperand extended_operand(unsigned category);
    unsigned binary_values(Kind kind, unsigned a, unsigned b, const Expression &base, const Expression &exponent);
    static unsigned opposite(unsigned category);
    Facts call_facts(const Expression &expression);
    Facts call_facts(Function function, const Expression &argument, Facts input);

    Expression rebuild(const Expression &original, std::vector<Expression> children);
    bool opposites(const Expression &a, const Expression &b);
    bool inverse_pair(const Expression &a, const Expression &b);
    bool trig_pair(const Expression &a, const Expression &b, bool formal, std::vector<Condition> &conditions);
    Expression rewrite_call(const Expression &original, std::vector<Expression> children,
                            bool formal, std::vector<Condition> &conditions);
    Expression rewrite_call(const Expression &original, const Expression &a, bool formal,
                            std::vector<Condition> &conditions);

    detail::ScopedFacts scoped_facts_;
    Execution execution_;
    std::unordered_multimap<std::uint64_t, Cached> cache_;
    std::unordered_multimap<std::uint64_t, EvaluatedBinding> evaluated_bindings_;
    const std::vector<Condition> *facts_;
    std::optional<Expression> order_zero_;
    bool relational_ = false;
    bool zero_facts_ = false;
    bool numeric_hypotheses_ = false;
    bool &matching_hypothesis_;
};

Outcome<Result> evaluate_binding(const Expression &expression, Reasoning &reasoning);

} // namespace lmcas::semantics::detail
