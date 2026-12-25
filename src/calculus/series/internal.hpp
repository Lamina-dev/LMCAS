#pragma once

#include <lmcas/series.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/rules.hpp>

#include "algebra/polynomial_internal.hpp"
#include "calculus/power_log.hpp"

namespace lmcas::analysis::series_detail {
using algebra::polynomial_detail::take;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::recognized;
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;
using Coefficients = std::vector<Expression>;
void falling_coefficients(Coefficients &a, detail::Execution &execution);

class Work {
public:
    explicit Work(Context &context)
        : execution(context), zero(take(integer(0, context))), one(take(integer(1, context))) {}
    Context &context() { return execution.context(); }
    void step() { take(execution.step()); }
    void storage(std::size_t size) {
        take(execution.terms(size));
        take(execution.nodes(size));
        take(execution.step(size));
    }
    void input(const Expression &value) {
        take(detail::measure(value, execution));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series requires scalar expressions"};
    }
    void variable(const Expression &value) {
        input(value);
        if (value.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "series index must be a symbol"};
    }
    void coefficients(const Coefficients &values) {
        storage(values.size());
        for (const auto &value : values) input(value);
    }
    bool depends(const Expression &value, const Expression &variable) {
        return take(detail::occurs_free(value, variable, execution));
    }
    bool same(const Expression &a, const Expression &b) {
        return take(detail::structural_equal(a, b, execution));
    }
    Verdict query(const Expression &value, Property property) {
        detail::AssumptionScope scope(context(), conditions);
        return take(semantics::query(value, property, context())).verdict();
    }
    void require(const Expression &value, Property property, bool truth = true) {
        const auto proof = query(value, property);
        if (proof != Verdict::Undetermined) {
            if ((proof == Verdict::Proven) != truth)
                throw Failure{ErrorCode::Domain, "series premise is false"};
            return;
        }
        storage(conditions.size() + 1);
        conditions.push_back({value, property, truth});
    }
    bool is_zero(const Expression &value) {
        if (const auto properties = value.number_properties()) return properties->zero;
        return query(value, Property::Nonzero) == Verdict::Disproven;
    }
    Expression normal(Expression value) {
        if (value.number_properties()) return value;
        detail::AssumptionScope scope(context(), conditions);
        const auto result = take(semantics::simplify(value, context()));
        return result.kind() == semantics::ResultKind::Value && result.conditions().empty()
            ? result.expression() : value;
    }
    Expression arithmetic(Kind kind, Expression a, Expression b) {
        return normal(take(detail::binary(kind, std::move(a), std::move(b), execution)));
    }
    /* Unit factors introduced by recognition must not round a stored leaf. */
    Expression coefficient_product(Kind kind, Expression a, Expression b) {
        if (same(b, one)) return a;
        if (kind == Kind::Multiply && same(a, one)) return b;
        return arithmetic(kind, std::move(a), std::move(b));
    }
    Expression negative(Expression value) { return normal(take(negate(std::move(value), context()))); }
    Expression absolute(Expression value) { return normal(take(apply(Function::Abs, std::move(value), context()))); }
    Expression infinite(bool positive = true) {
        return take(infinity(positive ? InfinitySign::Positive : InfinitySign::Negative, context()));
    }
    /* Stored-value conversion is for proofs only, never coefficient arithmetic. */
    Expression real_value(const Expression &value) {
        if (!value.number_properties() || !value.number_properties()->finite) throw Unsupported{};
        auto parts = take(numbers::rational_parts(value, context()));
        return take(rational(std::move(parts.numerator), std::move(parts.denominator), context()));
    }
    int compare(const Expression &a, const Expression &b) { return take(numeric_compare(a, b, context())); }
    std::optional<Expression> tail_limit(const Expression &value, const Expression &index) {
        detail::AssumptionScope scope(context(), conditions);
        auto call = take(lmcas::limit(value,
            {index, infinite(), BindingDomain::Real, LimitDirection::Both}, context()));
        const auto result = take(calculus::limit(std::move(call), context()));
        const auto *limit = std::get_if<semantics::Result>(&result);
        if (!limit || limit->kind() == semantics::ResultKind::Unevaluated) return {};
        for (const auto &condition : limit->conditions()) {
            if (depends(condition.subject, index)) return {};
            require(condition.subject, condition.property, condition.truth);
        }
        return limit->expression();
    }
    void output(const Expression &value) {
        take(detail::measure(value, execution));
        const auto count = detail::ExpressionAccess::get(value)->occurrences;
        if (count > execution.limits().max_output_nodes - output_nodes)
            throw Failure{ErrorCode::ResourceLimit, "series output node limit exceeded"};
        output_nodes += count;
    }
    void finish() { for (const auto &condition : conditions) output(condition.subject); }

    detail::Execution execution;
    Expression zero;
    Expression one;
    std::vector<Condition> conditions;
private:
    std::size_t output_nodes = 0;
};

/* Consecutive coefficients at zero. Ei, E1 and Ci have a separate log
 * term, whose argument and branch are checked by the calling germ. */
class SpecialSeries {
public:
    SpecialSeries(Function function, Context &context);
    Expression next();
private:
    Function function_;
    Context &context_;
    std::size_t degree_ = 0;
    Expression weight_;
    Expression factor_;
};

/** A real germ in the positive distance coordinate, already scoped by the caller. */
Outcome<std::optional<semantics::Result>> scale_limit(
    const Expression &value, const Expression &variable, Context &context);
std::vector<detail::IntegralOrder> integral_orders(
    const Expression &density, const Expression &variable, Context &context);

struct Geometric { Expression coefficient; Expression base; };
/* A weighted product may retain an index-dependent coefficient of q^n. */
std::optional<Geometric> geometric(const Expression &value, const Expression &index, Work &work,
                                   bool weighted = false);
std::optional<int> unit_comparison(const Expression &base, Work &work);

struct Alternating { Expression amplitude; bool odd; };
Alternating alternating(const Expression &value, const Expression &index, Work &work);
bool discrete_power(const Expression &value, const Expression &index, Work &work);

inline Coefficients convolution(const Coefficients &a, const Coefficients &b,
                                std::size_t order, Work &work) {
    work.storage(order);
    Coefficients result(order, work.zero);
    for (std::size_t k = 0; k < order; ++k) {
        work.step();
        if (b.empty()) continue;
        const auto begin = k >= b.size() ? k - b.size() + 1 : 0;
        const auto end = std::min(a.size(), k + 1);
        bool first = true;
        for (std::size_t j = begin; j < end; ++j) {
            work.step();
            auto term = work.arithmetic(Kind::Multiply, a[j], b[k - j]);
            result[k] = first ? std::move(term) : work.arithmetic(Kind::Add, result[k], std::move(term));
            first = false;
        }
    }
    return result;
}

/* c*n^p on n>0. Integer outer powers may have signed/complex c; real
 * noninteger powers are recognized only for the positive base n itself. */
struct Monomial { Expression coefficient; Expression exponent; };
inline std::optional<Monomial> monomial(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (work.same(value, index)) return Monomial{work.one, work.one};
    if (!work.depends(value, index)) return Monomial{value, work.zero};
    if (value.kind() == Kind::Negate) {
        auto result = monomial(take(value.child(0)), index, work);
        if (result) result->coefficient = work.negative(result->coefficient);
        return result;
    }
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
        auto a = monomial(take(value.child(0)), index, work);
        auto b = monomial(take(value.child(1)), index, work);
        if (!a || !b) return {};
        const bool divide = value.kind() == Kind::Divide;
        return Monomial{work.coefficient_product(value.kind(), a->coefficient, b->coefficient),
            work.arithmetic(divide ? Kind::Subtract : Kind::Add, a->exponent, b->exponent)};
    }
    if (value.kind() != Kind::Power) return {};
    const auto base = take(value.child(0)), exponent = take(value.child(1));
    if (!exponent.number_properties() || !exponent.number_properties()->finite) return {};
    const auto stored = work.real_value(exponent);
    if (work.same(base, index)) return Monomial{work.one, stored};
    if (!exponent.number_properties()->integer) return {};
    auto result = monomial(base, index, work);
    if (!result) return {};
    result->coefficient = work.arithmetic(Kind::Power, result->coefficient, stored);
    result->exponent = work.arithmetic(Kind::Multiply, result->exponent, stored);
    return result;
}

} // namespace lmcas::analysis::series_detail
