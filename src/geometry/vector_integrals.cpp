#include <lmcas/vector_integrals.hpp>
#include <lmcas/rules.hpp>

#include "calculus/differentiation_internal.hpp"
#include "core/expression_internal.hpp"
#include "calculus/integration/integral_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

#include <array>

namespace lmcas::calculus {
namespace {
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Access = semantics::detail::SemanticAccess;
struct Unsupported {};

// The original formula retains source domains when a derivative or a
// whole-interval premise cannot be certified.
struct Integrand {
    Expression original;
    Expression value;
    explicit Integrand(Expression expression) : original(expression), value(std::move(expression)) {}
    Integrand(Expression raw, Expression evaluated)
        : original(std::move(raw)), value(std::move(evaluated)) {}
};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

template<class F>
auto real_domains(const std::vector<IntegrationDomain> &steps, std::size_t first,
                  std::size_t end, Context &context, F &&call) -> decltype(call()) {
    if (end == first) return call();
    detail::AssumptionScope scope(context, steps[end - 1].variable);
    return real_domains(steps, first, end - 1, context, call);
}

template<class F>
auto real_coordinates(const std::vector<Expression> &coordinates, std::size_t count,
                      Context &context, F &&call) -> decltype(call()) {
    if (count == 0) return call();
    detail::AssumptionScope scope(context, coordinates[count - 1]);
    return real_coordinates(coordinates, count - 1, context, call);
}

class IntegralWork {
public:
    explicit IntegralWork(Context &context) : execution(context) { take(execution.check()); }
    Context &context() { return execution.context(); }
    void variable(const Expression &value) {
        take(detail::measure(value, execution));
        if (value.kind() != Kind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "integration variable must be a symbol"};
    }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution));
        if (!value.shape() || value.shape()->kind == ShapeKind::Proposition) throw Unsupported{};
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "integral coefficient must be scalar"};
    }
    void field(const Expression &value, std::size_t dimension) {
        take(detail::measure(value, execution));
        if (value.kind() != Kind::Vector || value.child_count() != dimension)
            throw Failure{ErrorCode::InvalidArgument, "integral vector has the wrong dimension"};
    }
    void coordinates(const std::vector<Expression> &values, std::size_t dimension) {
        take(execution.terms(values.size()));
        if (values.size() != dimension)
            throw Failure{ErrorCode::InvalidArgument, "coordinate count must match dimension"};
        for (std::size_t i = 0; i < values.size(); ++i) {
            variable(values[i]);
            for (std::size_t j = 0; j < i; ++j) {
                take(execution.step());
                if (values[i].symbol_name() == values[j].symbol_name())
                    throw Failure{ErrorCode::InvalidArgument, "coordinates must be distinct"};
            }
        }
    }
    void domains(const std::vector<IntegrationDomain> &steps) {
        take(execution.terms(steps.size()));
        for (const auto &step : steps) {
            variable(step.variable);
            for (const auto *bound : {&step.lower, &step.upper}) {
                take(detail::measure(*bound, execution));
                if (bound->shape() && bound->shape()->kind != ShapeKind::Scalar)
                    throw Failure{ErrorCode::InvalidArgument, "integration bounds must be scalar"};
                if (!bound->shape()) throw Unsupported{};
            }
        }
    }
    void surface(const Expression &parametrization, const std::vector<IntegrationDomain> &steps) {
        field(parametrization, 3);
        domains(steps);
        if (steps[0].variable.symbol_name() == steps[1].variable.symbol_name())
            throw Failure{ErrorCode::InvalidArgument, "surface parameters must be distinct"};
    }
    void append(std::vector<Condition> &target, const Condition &condition) {
        for (const auto &existing : target) {
            take(execution.step());
            if (take(semantics::detail::condition_equal(existing, condition, execution))) return;
        }
        take(execution.terms(target.size() + 1));
        target.push_back(condition);
    }
    void append(const std::vector<Condition> &conditions) {
        for (const auto &condition : conditions) append(premises, condition);
    }
    void require(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        append(proof.conditions());
        if (proof.verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "integral domain premise is false"};
        if (proof.verdict() == Verdict::Undetermined) append(premises, {value, property, true});
    }
    void real(const Expression &value) {
        scalar(value);
        require(value, Property::Defined);
        require(value, Property::Real);
    }
    Expression simplified(Expression value) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), premises);
            return take(semantics::simplify(value, context()));
        }();
        append(result.conditions());
        return result.expression();
    }
    Expression binary(Kind kind, Expression a, Expression b) {
        return take(detail::binary(kind, std::move(a), std::move(b), execution));
    }
    Integrand arithmetic(Kind kind, const Integrand &a, const Integrand &b) {
        auto original = binary(kind, a.original, b.original);
        const bool unchanged = detail::ExpressionAccess::get(a.original) == detail::ExpressionAccess::get(a.value) &&
            detail::ExpressionAccess::get(b.original) == detail::ExpressionAccess::get(b.value);
        auto value = unchanged ? original : binary(kind, a.value, b.value);
        return {std::move(original), simplified(std::move(value))};
    }
    Integrand root(const Integrand &a) {
        return {take(apply(Function::Sqrt, a.original, context())),
                simplified(take(apply(Function::Sqrt, a.value, context())))};
    }
    Integrand partial(const Expression &value, const Expression &variable) {
        const auto original = take(derivative(value, {variable, variable, BindingDomain::Real}, context()));
        const auto result = take(detail::differentiate_with_conditions(value, variable, context()));
        append(result.conditions());
        unresolved |= result.kind() == ResultKind::Unevaluated;
        return {original, result.expression()};
    }
    std::vector<Rule> replacements(const std::vector<Expression> &coordinates, const Expression &parametrization) {
        take(execution.terms(coordinates.size()));
        std::vector<Rule> result;
        result.reserve(coordinates.size());
        for (std::size_t i = 0; i < coordinates.size(); ++i)
            result.push_back(take(rule(coordinates[i], take(parametrization.child(i)), context())));
        return result;
    }
    Expression composed(const Expression &field, const std::vector<Rule> &rules) {
        auto value = take(substitute(field, rules, context()));
        real(value);
        return value;
    }
    Integrand tangent(const Expression &parametrization, const Expression &parameter, std::size_t index) {
        auto component = take(parametrization.child(index));
        real(component);
        return partial(component, parameter);
    }
    Integrand norm(const std::array<Integrand, 3> &values, std::size_t dimension) {
        const Integrand two(take(integer(2, context())));
        auto sum = arithmetic(Kind::Power, values[0], two);
        for (std::size_t i = 1; i < dimension; ++i)
            sum = arithmetic(Kind::Add, sum, arithmetic(Kind::Power, values[i], two));
        return root(sum);
    }
    std::array<Integrand, 3> normal(const Expression &parametrization,
                                   const Expression &outer, const Expression &inner) {
        const std::array<Integrand, 3> a{tangent(parametrization, outer, 0),
            tangent(parametrization, outer, 1), tangent(parametrization, outer, 2)};
        const std::array<Integrand, 3> b{tangent(parametrization, inner, 0),
            tangent(parametrization, inner, 1), tangent(parametrization, inner, 2)};
        const auto component = [&](std::size_t j, std::size_t k) {
            return arithmetic(Kind::Subtract, arithmetic(Kind::Multiply, a[j], b[k]),
                              arithmetic(Kind::Multiply, a[k], b[j]));
        };
        return {component(1, 2), component(2, 0), component(0, 1)};
    }
    Integrand flux(const Expression &field, const std::vector<Rule> &rules,
                   const std::array<Integrand, 3> &normal) {
        auto value = arithmetic(Kind::Multiply, Integrand(composed(take(field.child(0)), rules)), normal[0]);
        for (std::size_t i = 1; i < 3; ++i)
            value = arithmetic(Kind::Add, value,
                arithmetic(Kind::Multiply, Integrand(composed(take(field.child(i)), rules)), normal[i]));
        return value;
    }
    Expression task(Expression value, const std::vector<IntegrationDomain> &steps) {
        for (const auto &domain : steps) {
            take(execution.step());
            value = take(integral(std::move(value), domain, context()));
        }
        return value;
    }
    void certify(const Condition &condition, const std::vector<IntegrationDomain> &steps,
                 std::size_t first, std::vector<Condition> &global) {
        detail::Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        for (std::size_t i = first; i < steps.size(); ++i) {
            if (!take(semantics::detail::condition_occurs_free(condition, steps[i].variable, execution))) continue;
            const auto proof = real_domains(steps, i + 1, steps.size(), context(), [&] {
                return take(integral_detail::condition_on_interval(condition, steps[i], context()));
            });
            if (proof.verdict() == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "integral premise fails on the domain"};
            if (proof.verdict() == Verdict::Undetermined) unresolved = true;
            else for (const auto &premise : proof.conditions()) certify(premise, steps, i + 1, global);
            return;
        }
        append(global, condition);
    }
    Result measured(ResultKind kind, Expression value, std::vector<Condition> conditions) {
        take(detail::measure(value, execution));
        auto count = detail::ExpressionAccess::get(value)->occurrences;
        for (const auto &condition : conditions) {
            take(semantics::detail::measure_condition(condition, execution, count));
        }
        return Access::result(kind, std::move(value), std::move(conditions));
    }
    Result finish(Integrand integrand, const std::vector<IntegrationDomain> &steps) {
        std::vector<Condition> global;
        for (const auto &condition : premises) certify(condition, steps, 0, global);
        if (unresolved) return measured(ResultKind::Unevaluated, task(integrand.original, steps), {});
        const auto result = [&] {
            detail::AssumptionScope scope(context(), global);
            return take(integrate_multiple(integrand.value, steps, context()));
        }();
        if (result.kind() == ResultKind::Unevaluated)
            return measured(ResultKind::Unevaluated, task(integrand.original, steps), {});
        for (const auto &condition : result.conditions()) append(global, condition);
        const auto kind = global.empty() ? ResultKind::Value : ResultKind::Conditional;
        return measured(kind, result.expression(), std::move(global));
    }

    detail::Execution execution;
    std::vector<Condition> premises;
    bool unresolved = false;
};

template<class F>
Outcome<std::optional<Result>> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<Result>> {
        try {
            IntegralWork work(context);
            return std::optional<Result>{call(work)};
        } catch (const Unsupported &) {
            return std::optional<Result>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<std::optional<Result>> curve(Expression field, const std::vector<Expression> &coordinates,
    Expression parametrization, IntegrationDomain parameter, bool scalar, Context &context) {
    return run(context, [&](IntegralWork &work) {
        take(detail::measure(parametrization, work.execution));
        const auto dimension = parametrization.child_count();
        if (parametrization.kind() != Kind::Vector || (dimension != 2 && dimension != 3))
            throw Failure{ErrorCode::InvalidArgument, "curve must have two or three components"};
        work.coordinates(coordinates, dimension);
        if (scalar) work.scalar(field); else work.field(field, dimension);
        const std::vector<IntegrationDomain> steps{parameter};
        work.domains(steps);
        const auto rules = work.replacements(coordinates, parametrization);
        auto integrand = real_domains(steps, 0, steps.size(), context, [&] {
            const Integrand zero(take(integer(0, context)));
            const std::array<Integrand, 3> tangent{
                work.tangent(parametrization, parameter.variable, 0),
                work.tangent(parametrization, parameter.variable, 1),
                dimension == 3 ? work.tangent(parametrization, parameter.variable, 2) : zero};
            if (scalar) return work.arithmetic(Kind::Multiply,
                Integrand(work.composed(field, rules)), work.norm(tangent, dimension));
            auto value = work.arithmetic(Kind::Multiply,
                Integrand(work.composed(take(field.child(0)), rules)), tangent[0]);
            for (std::size_t i = 1; i < dimension; ++i)
                value = work.arithmetic(Kind::Add, value, work.arithmetic(Kind::Multiply,
                    Integrand(work.composed(take(field.child(i)), rules)), tangent[i]));
            return value;
        });
        return work.finish(std::move(integrand), steps);
    });
}

Outcome<std::optional<Result>> surface(Expression field, const std::vector<Expression> &coordinates,
    Expression parametrization, IntegrationDomain outer, IntegrationDomain inner,
    bool scalar, Context &context) {
    return run(context, [&](IntegralWork &work) {
        const std::vector<IntegrationDomain> steps{inner, outer};
        work.surface(parametrization, steps);
        work.coordinates(coordinates, 3);
        if (scalar) work.scalar(field); else work.field(field, 3);
        const auto rules = work.replacements(coordinates, parametrization);
        auto integrand = real_domains(steps, 0, steps.size(), context, [&] {
            const auto normal = work.normal(parametrization, outer.variable, inner.variable);
            if (scalar) return work.arithmetic(Kind::Multiply,
                Integrand(work.composed(field, rules)), work.norm(normal, 3));
            return work.flux(field, rules, normal);
        });
        return work.finish(std::move(integrand), steps);
    });
}
} // namespace

Outcome<Result> integrate_multiple(Expression value, const std::vector<IntegrationDomain> &steps, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> {
        try {
            IntegralWork work(context);
            take(detail::measure(value, work.execution));
            work.domains(steps);
            if (steps.empty()) return semantics::simplify(value, context);
            // Let the shared owner evaluate nested binders in their lexical
            // scope, rather than exporting an inner pointwise condition.
            const auto original = work.task(std::move(value), steps);
            auto result = take(integrate(original, context));
            if (result.kind() == ResultKind::Unevaluated)
                return work.measured(ResultKind::Unevaluated, original, {});
            return work.measured(result.kind(), result.expression(), result.conditions());
        } catch (const Unsupported &) {
            return Failure{ErrorCode::InvalidArgument, "integration bounds must be scalar"};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}

Outcome<std::optional<Result>> curve_integral_scalar(Expression field,
    const std::vector<Expression> &coordinates, Expression parametrization,
    IntegrationDomain parameter, Context &context) {
    return curve(std::move(field), coordinates, std::move(parametrization), std::move(parameter), true, context);
}
Outcome<std::optional<Result>> curve_integral_vector(Expression field,
    const std::vector<Expression> &coordinates, Expression parametrization,
    IntegrationDomain parameter, Context &context) {
    return curve(std::move(field), coordinates, std::move(parametrization), std::move(parameter), false, context);
}
Outcome<std::optional<Result>> surface_integral_scalar(Expression field,
    const std::vector<Expression> &coordinates, Expression parametrization,
    IntegrationDomain outer, IntegrationDomain inner, Context &context) {
    return surface(std::move(field), coordinates, std::move(parametrization),
                   std::move(outer), std::move(inner), true, context);
}
Outcome<std::optional<Result>> surface_integral_vector(Expression field,
    const std::vector<Expression> &coordinates, Expression parametrization,
    IntegrationDomain outer, IntegrationDomain inner, Context &context) {
    return surface(std::move(field), coordinates, std::move(parametrization),
                   std::move(outer), std::move(inner), false, context);
}

Outcome<std::optional<Result>> greens_theorem(Expression field,
    const std::vector<Expression> &coordinates, IntegrationDomain outer,
    IntegrationDomain inner, Context &context) {
    return run(context, [&](IntegralWork &work) {
        work.coordinates(coordinates, 2);
        work.field(field, 2);
        const std::vector<IntegrationDomain> steps{inner, outer};
        work.domains(steps);
        if (outer.variable.symbol_name() != coordinates[0].symbol_name() ||
            inner.variable.symbol_name() != coordinates[1].symbol_name())
            throw Failure{ErrorCode::InvalidArgument, "Green domains must follow coordinate order"};
        auto integrand = real_domains(steps, 0, steps.size(), context, [&] {
            const auto p = take(field.child(0)), q = take(field.child(1));
            work.real(p);
            work.real(q);
            return work.arithmetic(Kind::Subtract, work.partial(q, coordinates[0]), work.partial(p, coordinates[1]));
        });
        return work.finish(std::move(integrand), steps);
    });
}

Outcome<std::optional<Result>> greens_theorem_area(Expression parametrization,
    IntegrationDomain parameter, Context &context) {
    return run(context, [&](IntegralWork &work) {
        work.field(parametrization, 2);
        const std::vector<IntegrationDomain> steps{parameter};
        work.domains(steps);
        auto integrand = real_domains(steps, 0, steps.size(), context, [&] {
            const auto dx = work.tangent(parametrization, parameter.variable, 0);
            const auto dy = work.tangent(parametrization, parameter.variable, 1);
            auto value = work.arithmetic(Kind::Subtract,
                work.arithmetic(Kind::Multiply, Integrand(take(parametrization.child(0))), dy),
                work.arithmetic(Kind::Multiply, Integrand(take(parametrization.child(1))), dx));
            return work.arithmetic(Kind::Divide, value, Integrand(take(integer(2, context))));
        });
        return work.finish(std::move(integrand), steps);
    });
}

Outcome<std::optional<Result>> divergence_theorem(Expression field,
    const std::vector<Expression> &coordinates, const std::vector<IntegrationDomain> &domains, Context &context) {
    return run(context, [&](IntegralWork &work) {
        work.coordinates(coordinates, 3);
        work.field(field, 3);
        work.domains(domains);
        if (domains.size() != 3)
            throw Failure{ErrorCode::InvalidArgument, "divergence theorem requires three domains"};
        for (std::size_t i = 0; i < 3; ++i)
            if (domains[i].variable.symbol_name() != coordinates[i].symbol_name())
                throw Failure{ErrorCode::InvalidArgument, "divergence domains must follow coordinate order"};
        const std::vector<IntegrationDomain> steps{domains[2], domains[1], domains[0]};
        auto integrand = real_domains(steps, 0, steps.size(), context, [&] {
            auto value = Integrand(take(integer(0, context)));
            for (std::size_t i = 0; i < 3; ++i) {
                const auto component = take(field.child(i));
                work.real(component);
                value = work.arithmetic(Kind::Add, value, work.partial(component, coordinates[i]));
            }
            return value;
        });
        return work.finish(std::move(integrand), steps);
    });
}

Outcome<std::optional<Result>> stokes_theorem(Expression field,
    const std::vector<Expression> &coordinates, Expression parametrization,
    IntegrationDomain outer, IntegrationDomain inner, Context &context) {
    return run(context, [&](IntegralWork &work) {
        work.coordinates(coordinates, 3);
        work.field(field, 3);
        const std::vector<IntegrationDomain> steps{inner, outer};
        work.surface(parametrization, steps);
        const auto rules = work.replacements(coordinates, parametrization);
        auto rotated = real_coordinates(coordinates, coordinates.size(), context, [&] {
            for (std::size_t i = 0; i < 3; ++i) work.scalar(take(field.child(i)));
            return take(curl(field, coordinates, context));
        });
        work.unresolved |= rotated.kind() == ResultKind::Unevaluated;
        auto integrand = real_domains(steps, 0, steps.size(), context, [&] {
            for (std::size_t i = 0; i < 3; ++i) work.composed(take(field.child(i)), rules);
            for (const auto &condition : rotated.conditions())
                work.append(work.premises, take(semantics::substitute(condition, rules, context)));
            const auto normal = work.normal(parametrization, outer.variable, inner.variable);
            auto flux = Integrand(take(integer(0, context)));
            for (std::size_t i = 0; i < 3; ++i) {
                const auto j = (i + 1) % 3, k = (i + 2) % 3;
                const auto positive = take(derivative(take(field.child(k)),
                    {coordinates[j], coordinates[j], BindingDomain::Real}, context));
                const auto negative = take(derivative(take(field.child(j)),
                    {coordinates[k], coordinates[k], BindingDomain::Real}, context));
                const auto original = take(substitute(work.binary(Kind::Subtract, positive, negative), rules, context));
                const auto value = take(substitute(take(rotated.expression().child(i)), rules, context));
                flux = work.arithmetic(Kind::Add, flux,
                    work.arithmetic(Kind::Multiply, Integrand(original, value), normal[i]));
            }
            return flux;
        });
        return work.finish(std::move(integrand), steps);
    });
}

} // namespace lmcas::calculus
