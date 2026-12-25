#pragma once

#include <lmcas/functions.hpp>
#include <lmcas/ode.hpp>
#include <lmcas/rules.hpp>

#include "algebra/polynomial_internal.hpp"
#include "calculus/conditional_work.hpp"
#include "semantics/tasks_internal.hpp"

namespace lmcas::ode::strategy_detail {
using calculus::ConditionalWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;

inline bool real_domain(BindingDomain domain) {
    if (domain != BindingDomain::Real && domain != BindingDomain::Complex)
        throw Failure{ErrorCode::InvalidArgument, "ODE domain must be real or complex"};
    return domain == BindingDomain::Real;
}

inline void variable(const Expression &value, ConditionalWork &work, bool real) {
    take(detail::measure(value, work.execution()));
    if (value.kind() != ExpressionKind::Symbol)
        throw Failure{ErrorCode::InvalidArgument, "ODE variable must be a symbol"};
    work.require(value, real ? semantics::Property::Real : semantics::Property::Finite);
}

inline void variables(const Expression &x, const Expression &y, ConditionalWork &work, bool real) {
    variable(x, work, real);
    variable(y, work, real);
    if (take(detail::structural_equal(x, y, work.execution())))
        throw Failure{ErrorCode::InvalidArgument, "ODE variables must be distinct symbols"};
}

/* A premise discharged by the caller's assumptions is still a restriction
 * on an initial point or a proposed constant solution. */
template<class Rules>
void specialize_conditions(const std::vector<semantics::Condition> &conditions,
    const Rules &rules, ConditionalWork &work) {
    const auto bind = [&](const semantics::Condition &condition) {
        auto bound = take(semantics::substitute(condition, rules, work.context()));
        if (!semantics::same_structure(bound, condition)) work.append(bound);
    };
    semantics::detail::each_fact(work.execution(), bind);
    const auto count = conditions.size();
    for (std::size_t i = 0; i < count; ++i) {
        auto bound = take(semantics::substitute(conditions[i], rules, work.context()));
        work.append(bound);
    }
}

Expression cancelled(const Expression &value, ConditionalWork &work);
Expression general_derivative(const Expression &value, const Expression &x, ConditionalWork &work,
                              bool real = false);
Expression general_integrating_factor(const Expression &value, const Expression &x, ConditionalWork &work,
                                      bool real = false);
Expression real_integrating_factor(const Expression &value, const Expression &x, ConditionalWork &work);
LinearFamily kovacic(const Expression &r, const Expression &h, const Expression &x,
    const std::optional<Expression> &point, ConditionalWork &work);

/* In a chart (t,u), v=u^k satisfies v' + p(t)v = q(t). */
struct PowerReduction {
    Expression k;
    Expression p;
    Expression q;
};
PowerReduction power_reduction(const Expression &m, const Expression &n,
    const Expression &u, ConditionalWork &work);

/* Free-variable occurrence partitions a product into independent factors. */
inline std::pair<Expression, Expression> factors(
    const Expression &value, const Expression &x, const Expression &y, ConditionalWork &work) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, y)) return {value, work.one()};
    if (!work.depends(value, x)) return {work.one(), value};
    if (value.kind() == ExpressionKind::Complex) {
        const auto real = take(value.child(0)), imaginary = take(value.child(1));
        if (work.is_zero(real)) {
            auto split = factors(imaginary, x, y, work);
            split.first = take(complex(work.zero(), split.first, work.context()));
            return split;
        }
        if (work.is_zero(imaginary)) return factors(real, x, y, work);
        const auto a = factors(real, x, y, work), b = factors(imaginary, x, y, work);
        if (work.equal(a.second, b.second))
            return {take(complex(a.first, b.first, work.context())), a.second};
        if (work.equal(a.first, b.first))
            return {a.first, take(complex(a.second, b.second, work.context()))};
        throw Unsupported{};
    }
    if (value.kind() == ExpressionKind::Multiply || value.kind() == ExpressionKind::Divide) {
        const auto left = factors(take(value.child(0)), x, y, work);
        const auto right = factors(take(value.child(1)), x, y, work);
        return {work.arithmetic(value.kind(), left.first, right.first),
                work.arithmetic(value.kind(), left.second, right.second)};
    }
    if (value.kind() == ExpressionKind::Negate) {
        auto split = factors(take(value.child(0)), x, y, work);
        split.first = work.negative(split.first);
        return split;
    }
    throw Unsupported{};
}

Expression integrating_factor(bool in_x, const Expression &m, const Expression &n,
    const Expression &difference, const Expression &x, const Expression &y, ConditionalWork &work, bool real);

} // namespace lmcas::ode::strategy_detail
