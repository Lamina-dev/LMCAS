#pragma once

#include <lmcas/calculus.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>
#include <utility>

#include "algebra/polynomial_internal.hpp"
#include "calculus/conditional_work.hpp"

namespace lmcas::calculus::primitive_detail {
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;

enum class IntegralGoal { Primitive, Elementary };
enum class PrimitiveForm { Simplify, Preserve };

struct PrimitiveParts {
    Expression primitive;
    Expression remainder;
    bool certified = false; // D(primitive) + remainder = source on the declared chart.
    PrimitiveForm form = PrimitiveForm::Simplify;

    static bool zero(const Expression &value) {
        const auto *number = detail::number(value);
        return number && number->is_zero();
    }
    bool stalled() const { return zero(primitive) && !zero(remainder); }
    void negate_remainder(detail::Execution &execution);
    void scale_remainder(ExpressionKind operation, const Expression &coefficient,
        bool right_constant, detail::Execution &execution);

    template<class Sum, class Reduce>
    void accumulate(PrimitiveParts term, ExpressionKind operation, detail::Execution &execution,
        Sum sum, Reduce reduce) {
        // An approximate zero still participates in the sum.
        if (term.primitive.precision() || !zero(term.primitive)) {
            if (operation == ExpressionKind::Add && !primitive.precision() && zero(primitive))
                primitive = std::move(term.primitive);
            else primitive = sum(std::move(primitive), std::move(term.primitive));
        }
        if (term.remainder.precision() || !zero(term.remainder)) {
            if (!remainder.precision() && zero(remainder)) {
                remainder = std::move(term.remainder);
                if (operation == ExpressionKind::Subtract) negate_remainder(execution);
            } else remainder = reduce(std::move(remainder), std::move(term.remainder));
        }
        certified = certified && term.certified;
        if (term.form == PrimitiveForm::Preserve) form = PrimitiveForm::Preserve;
    }
};

class RealPrimitiveWork : public ConditionalWork {
public:
    explicit RealPrimitiveWork(Context &context, const RealPrimitiveWork *parent = nullptr);
    Expression differentiate(const Expression &value, const Expression &variable);
    Expression primitive(const Expression &value, const Expression &variable);
    Expression direct_primitive(const Expression &value, const Expression &variable);
    std::optional<Expression> polynomial_product(const Expression &polynomial, const Expression &function,
                                                const Expression &variable);
    PrimitiveParts primitive_parts(const Expression &value, const Expression &variable);
    std::optional<PrimitiveParts> whole_primitive(const Expression &value, const Expression &variable);
    bool primitive_certificate(const PrimitiveParts &parts, const Expression &source,
        const Expression &variable, bool source_checked = false);

private:
    using Premises = std::vector<std::pair<const std::vector<semantics::Condition> *, std::size_t>>;
    struct ActivePrimitive {
        const Expression *value;
        const Expression *variable;
        const ActivePrimitive *parent;
        const detail::AssumptionScope *scope;
        mutable std::optional<std::pair<Expression, Expression>> derivative;
    };
    const ActivePrimitive *active_ = nullptr;
    bool allow_parts_ = true;
    std::optional<Expression> reciprocal_primitive(const Expression &value, const Expression &variable);
    PrimitiveParts integrate_parts(const Expression &value, const Expression &variable);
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
};

struct EvaluatedPrimitive {
    semantics::Result value;
    bool real = false;
};
Outcome<EvaluatedPrimitive> evaluate_primitive(Expression input, Context &context);

struct Harmonic { Expression factor, coefficient; };
using Harmonics = std::vector<Harmonic>;
Harmonics harmonic_terms(const Expression &value, ConditionalWork &work);

std::optional<Expression> harmonic_reciprocal(
    RealPrimitiveWork &work, const Expression &denominator, const Expression &variable);

bool primitive_trig_identity(
    const Expression &left, const Expression &right, ConditionalWork &work);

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
