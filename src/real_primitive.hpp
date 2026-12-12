#pragma once

#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <utility>

#include "polynomial_internal.hpp"

namespace lmcas::calculus::primitive_detail {
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;

struct PrimitiveParts {
    Expression primitive;
    Expression remainder;
    bool real_formula = false;
};

/* Exact local real calculus. Every simplification and proof shares the caller's
 * execution budget and the accumulated domain premises. */
class RealPrimitiveWork {
public:
    explicit RealPrimitiveWork(Context &context, const RealPrimitiveWork *parent = nullptr);
    Context &context() { return execution_.context(); }
    detail::Execution &execution() { return execution_; }
    const Expression &zero() const { return zero_; }
    const Expression &one() const { return one_; }
    const std::vector<semantics::Condition> &conditions() const { return conditions_; }
    std::vector<semantics::Condition> release_conditions() { return std::move(conditions_); }
    void step();
    void require(const Expression &value, semantics::Property property);
    void append(const semantics::Condition &condition);
    void append_guarded(const semantics::Condition &condition, const Expression &guard);
    void input(const Expression &value);
    Expression stored_input(Expression value);
    Expression stored_scalar(Expression value);
    void variable(const Expression &value);
    void measure_output(const Expression &value);
    void measure_output(const semantics::Condition &condition);
    void measure_conditions();
    bool depends(const Expression &value, const Expression &variable);
    bool equal(const Expression &left, const Expression &right);
    bool primitive_identity(const Expression &left, const Expression &right);
    bool is_zero(const Expression &value);
    Expression normal(Expression value);
    Expression expanded(Expression value);
    Expression arithmetic(ExpressionKind kind, const Expression &left, const Expression &right);
    Expression function(Function function, const Expression &value);
    Expression negative(const Expression &value);
    Expression differentiate(const Expression &value, const Expression &variable);
    Expression substitute(const Expression &value, const Expression &variable, const Expression &replacement);
    Expression logarithm(const Expression &value);
    Expression primitive(const Expression &value, const Expression &variable);
    Expression direct_primitive(const Expression &value, const Expression &variable);
    std::optional<Expression> polynomial_product(const Expression &polynomial, const Expression &function,
                                                const Expression &variable);
    PrimitiveParts primitive_parts(const Expression &value, const Expression &variable);
    bool primitive_certificate(const PrimitiveParts &parts, const Expression &source,
        const Expression &variable, bool source_checked = false);

private:
    using Premises = std::vector<std::pair<const std::vector<semantics::Condition> *, std::size_t>>;
    struct ActivePrimitive {
        const Expression *value;
        const Expression *variable;
        const ActivePrimitive *parent;
    };
    const ActivePrimitive *active_ = nullptr;
    bool allow_parts_ = true;
    void require_nonzero(const Expression &value);
    void domain(const Expression &value, bool real = true);
    Expression result(semantics::Result value);
    std::optional<Expression> reciprocal_primitive(const Expression &value, const Expression &variable);
    PrimitiveParts integrate_parts(const Expression &value, const Expression &variable);
    Expression primitive_normal(Expression value, bool zero_test = false);
    Expression primitive_radicals(Expression value, bool zero_test = false);
    void piecewise_domain(const Expression &value, bool real);
    std::optional<std::vector<Expression>> primitive_zeros(
        const Expression &value, const Expression &variable);
    bool primitive_removable(const semantics::Condition &condition, const Expression &primitive,
        const Expression &source, const Expression &variable, const Premises &neighborhood);
    friend std::optional<Expression> chain_scale(
        RealPrimitiveWork &, const Expression &, const Expression &, const Expression &);
    friend std::optional<PrimitiveParts> compound_substitution(
        RealPrimitiveWork &, const Expression &, const Expression &);
    friend std::optional<PrimitiveParts> fractional_primitive(
        RealPrimitiveWork &, const Expression &, const Expression &);
    friend std::optional<PrimitiveParts> quadratic_root_primitive(
        RealPrimitiveWork &, const Expression &, const Expression &);
    friend bool certify_radical_nonzero(
        RealPrimitiveWork &, const Expression &, const Expression &, std::vector<Expression> *);
    std::optional<Expression> elementary_product(const Expression &left, const Expression &right,
                                                const Expression &variable);
    Expression polynomial(const std::vector<Expression> &coefficients, const Expression &variable);
    std::optional<Expression> substitution(const Expression &factor, const Expression &multiplier,
                                           const Expression &variable);
    std::optional<Expression> special_quotient(const Expression &numerator, const Expression &denominator,
                                              const Expression &variable);
    std::optional<Expression> gaussian(const Expression &value, const Expression &variable);
    detail::Execution execution_;
    Expression zero_;
    Expression one_;
    std::vector<semantics::Condition> conditions_;
    std::size_t output_nodes_ = 0;
};

Outcome<semantics::Result> antiderivative(Expression input, Context &context, bool &real_formula);

std::optional<Expression> harmonic_reciprocal(
    RealPrimitiveWork &work, const Expression &denominator, const Expression &variable);

bool primitive_trig_identity(
    const Expression &left, const Expression &right, RealPrimitiveWork &work);

bool certify_radical_nonzero(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable, std::vector<Expression> *norms = nullptr);

std::optional<Expression> elementary_primitive(
    RealPrimitiveWork &work, const Expression &value, const Expression &variable);

std::optional<Expression> chain_scale(
    RealPrimitiveWork &work, const Expression &multiplier, const Expression &change,
    const Expression &variable);
std::optional<PrimitiveParts> rational_primitive(
    RealPrimitiveWork &work, const Expression &value, const Expression &variable);
Expression rational_tail_primitive(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable);
std::optional<PrimitiveParts> trigonometric_primitive(
    RealPrimitiveWork &work, const Expression &value, const Expression &variable);
std::optional<PrimitiveParts> compound_substitution(
    RealPrimitiveWork &work, const Expression &value, const Expression &variable);
std::optional<PrimitiveParts> fractional_primitive(
    RealPrimitiveWork &work, const Expression &value, const Expression &variable);
std::optional<PrimitiveParts> quadratic_root_primitive(
    RealPrimitiveWork &work, const Expression &value, const Expression &variable);
std::optional<PrimitiveParts> parts_primitive(
    RealPrimitiveWork &work, const Expression &value, const Expression &variable, bool algebraic_remainder = false);
bool parts_descends(
    RealPrimitiveWork &work, const Expression &source, const Expression &remainder, const Expression &variable);

} // namespace lmcas::calculus::primitive_detail
