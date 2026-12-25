#include <lmcas/geometric_calculus.hpp>
#include <lmcas/algebra.hpp>
#include <lmcas/functions.hpp>
#include <lmcas/rules.hpp>

#include "calculus/differentiation_internal.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "calculus/integration/integral_internal.hpp"
#include "algebra/rational_projection.hpp"
#include "semantics/real_order.hpp"
#include "semantics/tasks_internal.hpp"

#include <type_traits>

namespace lmcas::calculus {
namespace {
using detail::Execution;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;

struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

template<class F>
auto guarded(F &&operation) -> decltype(operation()) {
    return detail::guarded([&]() -> decltype(operation()) {
        try { return operation(); }
        catch (const Unresolved &) { return std::remove_reference_t<decltype(operation().value())>{}; }
        catch (const Failure &failure) { return failure; }
    });
}

class Geometry {
public:
    explicit Geometry(Context &context) : execution(context) {}
    Context &context() { return execution.context(); }

    void scalar(const Expression &value) {
        take(detail::measure(value, execution));
        if (!value.shape()) throw Unresolved{};
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "geometric calculus requires scalar values"};
    }
    void variable(const Expression &value) {
        take(detail::measure(value, execution));
        if (value.kind() != ExpressionKind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "geometric calculus variable must be a symbol"};
    }
    void domain(const IntegrationDomain &domain) {
        variable(domain.variable);
        scalar(domain.lower);
        scalar(domain.upper);
    }
    void append(const Condition &condition) {
        for (const auto &old : conditions) {
            take(execution.step());
            if (take(semantics::detail::condition_equal(old, condition, execution))) return;
        }
        take(execution.terms(conditions.size() + 1));
        conditions.push_back(condition);
    }
    void append(const std::vector<Condition> &premises) {
        for (const auto &condition : premises) append(condition);
    }
    bool require(const Expression &value, Property property, bool truth = true) {
        return require({value, property, truth});
    }
    bool require(const Condition &condition) {
        auto checked = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return semantics::query(condition, context());
        }();
        if (!checked && checked.error().code == ErrorCode::Domain) return false;
        const auto proof = take(std::move(checked));
        append(proof.conditions());
        if (proof.verdict() == Verdict::Disproven) return false;
        if (proof.verdict() == Verdict::Undetermined) append(condition);
        return true;
    }
    void real(const Expression &value) {
        if (!require(value, Property::Defined) || !require(value, Property::Real))
            throw Failure{ErrorCode::Domain, "curve is not defined and real"};
    }
    Expression normal(Expression value, bool polynomial = false) {
        const auto reduced = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(polynomial ? semantics::detail::polynomial_normal_form(value, context()) :
                semantics::simplify(value, context()));
        }();
        append(reduced.conditions());
        return reduced.expression();
    }
    Expression partial(const Expression &value, const Expression &variable) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(detail::differentiate_with_conditions(value, variable, context()));
        }();
        if (result.kind() == ResultKind::Unevaluated) throw Unresolved{};
        append(result.conditions());
        return result.expression();
    }
    Expression square(const Expression &value) {
        return take(power(value, take(integer(2, context())), context()));
    }
    Expression speed(const Expression &value, const Expression &variable) {
        const auto input = take(derivative(value, {variable, variable, BindingDomain::Real}, context()));
        const auto slope = take(detail::differentiate_real_with_conditions(input, context()));
        if (slope.kind() == ResultKind::Unevaluated) throw Unresolved{};
        append(slope.conditions());
        return normal(take(apply(Function::Sqrt,
            take(add(take(integer(1, context())), square(slope.expression()), context())), context())));
    }
    Expression pi() { return take(apply(Function::Acos, take(integer(-1, context())), context())); }
    Expression at(const Expression &value, const Expression &variable, const Expression &point) {
        return take(substitute(value, take(rule(variable, point, context())), context()));
    }
    Expression cancelled(Expression value) {
        const auto reduced = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(algebra::cancel(std::move(value), context()));
        }();
        append(reduced.conditions());
        return normal(reduced.expression());
    }
    std::optional<solve::PolynomialSolutions> logarithmic_zeros(
        const Expression &value, const Expression &first, const Expression &variable, bool crossings_only) {
        // Where f never vanishes, f''/f = g' + g^2 for g = f'/f.
        const auto factor = [&] {
            detail::AssumptionScope scope(context(), conditions);
            if (!crossings_only) return take(semantics::query(value, Property::Nonzero, context()));
            auto positive = take(semantics::query(value, Property::Positive, context()));
            if (positive.verdict() == Verdict::Proven) return positive;
            return take(semantics::query(value, Property::Negative, context()));
        }();
        if (factor.verdict() != Verdict::Proven) throw Unresolved{};
        append(factor.conditions());
        const auto slope = cancelled(take(divide(first, normal(value), context())));
        const auto polynomial = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(algebra::coefficients(slope, variable, algebra::CoefficientDomain::Symbolic, context()));
        }();
        if (!polynomial) throw Unresolved{};
        append(polynomial->conditions);
        for (const auto &condition : conditions)
            if (take(semantics::detail::condition_occurs_free(condition, variable, execution))) throw Unresolved{};
        const auto &c = polynomial->coefficients;
        if (c.size() != 2) {
            const auto numerator = normal(take(add(square(slope), partial(slope, variable), context())), true);
            auto solutions = take(solve::polynomial(numerator, variable, solve::RootDomain::Real, context()));
            if (solutions && std::holds_alternative<solve::NoPolynomialSolutions>(*solutions)) {
                append(solve::conditions(*solutions));
                return solve::NoPolynomialSolutions{std::move(conditions)};
            }
            return solutions;
        }
        // (a*x+b)^2 + a = 0 has center -b/a and squared radius -1/a.
        if (!require(c[1], Property::Nonzero)) throw Unresolved{};
        const auto center = cancelled(take(divide(take(negate(c[0], context())), c[1], context())));
        const auto radius2 = cancelled(take(divide(take(integer(-1, context())), c[1], context())));
        if (!require(center, Property::Real) || !require(radius2, Property::Real)) throw Unresolved{};
        if (!require(radius2, Property::Positive)) return solve::NoPolynomialSolutions{std::move(conditions)};
        const auto radius = normal(take(apply(Function::Sqrt, radius2, context())));
        take(execution.terms(2));
        return solve::FinitePolynomialSolutions{{{normal(take(subtract(center, radius, context()))), 1},
            {normal(take(add(center, radius, context()))), 1}}, {}};
    }
    void measure(const Expression &value, std::size_t &count) {
        take(detail::measure(value, execution));
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution.limits().max_output_nodes - count)
            throw Failure{ErrorCode::ResourceLimit, "geometric calculus result occurrence budget exhausted"};
        count += size;
    }
    Result finish(Expression value) {
        std::size_t count = 0;
        measure(value, count);
        for (const auto &condition : conditions)
            take(semantics::detail::measure_condition(condition, execution, count));
        const auto kind = conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
        return Access::result(kind, std::move(value), std::move(conditions));
    }
    void endpoint(const Expression &profile, const Expression &variable, const Expression &point,
                  LimitDirection side) {
        const auto image = normal(at(profile, variable, point));
        real(image);
        const auto answer = take(calculus::limit(take(lmcas::limit(profile,
            {variable, point, BindingDomain::Real, side}, context())), context()));
        const auto *result = std::get_if<Result>(&answer);
        if (!result || result->kind() == ResultKind::Unevaluated) throw Unresolved{};
        append(result->conditions());
        const auto proof = take(semantics::equivalent(image, result->expression(), context()));
        if (proof.verdict() != Verdict::Proven) throw Unresolved{};
        append(proof.conditions());
    }
    Result integrate(Expression value, const IntegrationDomain &domain, Expression factor,
                     bool normalize = false, const Expression *profile = nullptr) {
        if (normalize) {
            detail::AssumptionScope scope(context(), domain.variable);
            value = normal(std::move(value));
        }
        Geometry global(context());
        bool open = false;
        for (const auto &condition : conditions) {
            if (!take(semantics::detail::condition_occurs_free(condition, domain.variable, execution))) {
                global.append(condition);
                continue;
            }
            auto proof = take(integral_detail::condition_on_interval(condition, domain, context()));
            if (profile && proof.verdict() != Verdict::Proven) {
                proof = take(integral_detail::condition_on_open_interval(condition, domain, context()));
                open = true;
            }
            if (proof.verdict() != Verdict::Proven) throw Unresolved{};
            global.append(proof.conditions());
        }
        conditions = std::move(global.conditions);
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions);
            if (open) {
                // Only the interior requires a slope. The actual endpoint
                // values must agree with the corresponding one-sided limits.
                const auto order = take(detail::compare_real_values(domain.lower, domain.upper, execution));
                if (!order || !*order) throw Unresolved{};
                endpoint(*profile, domain.variable, domain.lower,
                    *order < 0 ? LimitDirection::FromAbove : LimitDirection::FromBelow);
                endpoint(*profile, domain.variable, domain.upper,
                    *order < 0 ? LimitDirection::FromBelow : LimitDirection::FromAbove);
            }
            return take(calculus::integrate(take(lmcas::integral(std::move(value), domain, context())), context()));
        }();
        if (result.kind() == ResultKind::Unevaluated) throw Unresolved{};
        append(result.conditions());
        if (open && !require(result.expression(), Property::Finite)) throw Unresolved{};
        return finish(normal(take(multiply(std::move(factor), result.expression(), context()))));
    }

    Execution execution;
    std::vector<Condition> conditions;
};
} // namespace

Outcome<std::optional<Result>> curvature(Expression value, Expression variable, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Geometry work(context);
        work.scalar(value);
        work.variable(variable);
        detail::AssumptionScope scope(context, variable);
        work.real(value);
        const auto first = work.partial(value, variable);
        const auto second = work.partial(first, variable);
        work.real(first);
        work.real(second);
        const auto numerator = take(apply(Function::Abs, second, context));
        const auto denominator = take(power(take(add(take(integer(1, context)), work.square(first), context)),
            take(exact("1.5", context)), context));
        return std::optional<Result>{work.finish(work.normal(take(divide(numerator, denominator, context))))};
    });
}

Outcome<std::optional<Result>> curvature_parametric(
    Expression x, Expression y, Expression parameter, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Geometry work(context);
        work.scalar(x);
        work.scalar(y);
        work.variable(parameter);
        detail::AssumptionScope scope(context, parameter);
        work.real(x);
        work.real(y);
        const auto dx = work.partial(x, parameter), dy = work.partial(y, parameter);
        const auto ddx = work.partial(dx, parameter), ddy = work.partial(dy, parameter);
        for (const auto &value : {dx, dy, ddx, ddy}) work.real(value);
        const auto speed_squared = work.normal(take(add(work.square(dx), work.square(dy), context)), true);
        if (!work.require(speed_squared, Property::Nonzero))
            return Failure{ErrorCode::Domain, "parametric curvature is undefined for zero velocity"};
        const auto cross = work.normal(take(subtract(take(multiply(dx, ddy, context)),
            take(multiply(dy, ddx, context)), context)), true);
        const auto numerator = take(apply(Function::Abs, cross, context));
        const auto denominator = take(power(speed_squared, take(exact("1.5", context)), context));
        return std::optional<Result>{work.finish(work.normal(take(divide(numerator, denominator, context))))};
    });
}

namespace {
Outcome<std::optional<InflectionCandidates>> inflections(
    const Expression &value, const Expression &variable, bool crossings_only, Context &context) {
    return guarded([&]() -> Outcome<std::optional<InflectionCandidates>> {
        Geometry work(context);
        work.scalar(value);
        work.variable(variable);
        const auto finish = [&](InflectionCandidates result) {
            semantics::detail::retain_dependencies(value, result.conditions, work.execution, &variable);
            std::size_t count = 0;
            for (const auto &point : result.values) work.measure(point, count);
            for (const auto &condition : result.conditions)
                take(semantics::detail::measure_condition(condition, work.execution, count));
            return std::optional<InflectionCandidates>{std::move(result)};
        };
        detail::AssumptionScope scope(context, variable);
        const auto first = work.partial(value, variable);
        const auto second = work.partial(first, variable);
        const auto nonzero = take(semantics::query(second, Property::Nonzero, context));
        if (nonzero.verdict() == Verdict::Proven && nonzero.conditions().empty())
            return finish({});
        auto solutions = take(solve::polynomial(second, variable, solve::RootDomain::Real, context));
        if (!solutions) solutions = work.logarithmic_zeros(value, first, variable, crossings_only);
        if (!solutions) throw Unresolved{};
        if (std::holds_alternative<solve::NoPolynomialSolutions>(*solutions) ||
            (crossings_only && std::holds_alternative<solve::AllPolynomialSolutions>(*solutions)))
            return finish({{}, solve::conditions(*solutions)});
        const auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*solutions);
        if (!finite) throw Unresolved{};
        InflectionCandidates result;
        take(work.execution.terms(finite->roots.size()));
        result.values.reserve(finite->roots.size());
        Geometry output(context);
        output.append(finite->conditions);
        for (const auto &root : finite->roots) {
            take(work.execution.step());
            if (crossings_only && !algebra::polynomial_detail::changes_sign_at(root)) continue;
            Geometry candidate(context);
            bool admissible = true;
            for (const auto &premise : work.conditions) {
                const auto substituted = take(semantics::substitute(
                    premise, take(rule(variable, root.value, context)), context));
                if (!candidate.require(substituted)) { admissible = false; break; }
            }
            if (!admissible) continue;
            for (const auto &expression : {value, first, second}) {
                const auto at = work.at(expression, variable, root.value);
                if (!candidate.require(at, Property::Defined) || !candidate.require(at, Property::Real)) {
                    admissible = false;
                    break;
                }
            }
            if (!admissible) continue;
            output.append(candidate.conditions);
            result.values.push_back(root.value);
        }
        result.conditions = std::move(output.conditions);
        return finish(std::move(result));
    });
}
} // namespace

Outcome<std::optional<InflectionCandidates>> inflection_candidates(
    Expression value, Expression variable, Context &context) {
    return inflections(value, variable, false, context);
}

Outcome<std::optional<InflectionCandidates>> inflection_points(
    Expression value, Expression variable, Context &context) {
    return inflections(value, variable, true, context);
}

Outcome<std::optional<Result>> arc_length(Expression value, IntegrationDomain domain, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Geometry work(context);
        work.scalar(value);
        work.domain(domain);
        const auto integrand = [&] {
            detail::AssumptionScope scope(context, domain.variable);
            return work.speed(value, domain.variable);
        }();
        return std::optional<Result>{work.integrate(integrand, domain, take(integer(1, context)), false, &value)};
    });
}

Outcome<std::optional<Result>> volume_of_revolution(
    Expression value, IntegrationDomain domain, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Geometry work(context);
        work.scalar(value);
        work.domain(domain);
        bool normalize = true;
        const auto integrand = [&] {
            detail::AssumptionScope scope(context, domain.variable);
            work.real(value);
            if (!work.conditions.empty()) {
                try {
                    // Exact rational profiles are real away from their original
                    // poles. The unchanged square lets integrate classify those
                    // improper points rather than rejecting the whole interval.
                    algebra::polynomial_detail::RationalProjection projection(domain.variable, context);
                    projection.input(value);
                    work.conditions = projection.work().conditions();
                    normalize = false;
                } catch (const algebra::polynomial_detail::Unsupported &) {}
            }
            return work.square(value);
        }();
        return std::optional<Result>{work.integrate(integrand, domain, work.pi(), normalize)};
    });
}

Outcome<std::optional<Result>> surface_area_of_revolution(
    Expression value, IntegrationDomain domain, RevolutionAxis axis, Context &context) {
    return guarded([&]() -> Outcome<std::optional<Result>> {
        Geometry work(context);
        work.scalar(value);
        work.domain(domain);
        if (axis != RevolutionAxis::Independent && axis != RevolutionAxis::Dependent)
            return Failure{ErrorCode::InvalidArgument, "invalid revolution axis"};
        const auto integrand = [&] {
            detail::AssumptionScope scope(context, domain.variable);
            const auto speed = work.speed(value, domain.variable);
            const auto radius = take(apply(Function::Abs,
                axis == RevolutionAxis::Independent ? value : domain.variable, context));
            return take(multiply(radius, speed, context));
        }();
        return std::optional<Result>{work.integrate(integrand, domain,
            take(multiply(take(integer(2, context)), work.pi(), context)), false, &value)};
    });
}
} // namespace lmcas::calculus
