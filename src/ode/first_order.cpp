#include <lmcas/ode_first_order.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>
#include <lmcas/transcendental.hpp>

#include "first_order_internal.hpp"
#include "calculus/integration/primitive.hpp"
#include "calculus/limits/internal.hpp"
#include "semantics/scope.hpp"

namespace lmcas::ode {
namespace strategy_detail {
using calculus::primitive_detail::RealPrimitiveWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using Kind = ExpressionKind;
using semantics::Property;

using strategy_detail::factors;

template<class T, class Solve>
Outcome<std::optional<T>> local_family(BindingDomain domain, Solve &&solve) {
    return algebra::polynomial_detail::recognized<T>([&] { return solve(real_domain(domain)); });
}

Expression cancelled(const Expression &value, ConditionalWork &work) {
    auto result = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        return take(algebra::cancel(value, work.context()));
    }();
    return work.normal(work.result(std::move(result)));
}

Expression complex_primitive(const Expression &value, const Expression &x, ConditionalWork &work) {
    auto result = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        auto task = take(lmcas::primitive(value, {x, x, BindingDomain::Complex}, work.context()));
        return take(calculus::antiderivative(std::move(task), work.context()));
    }();
    return work.normal(work.result(std::move(result)));
}

Expression general_primitive(const Expression &value, const Expression &x, RealPrimitiveWork &work,
                             bool real) {
    return real ? work.primitive(value, x) : complex_primitive(value, x, work);
}

Expression general_integrating_factor(const Expression &value, const Expression &x, ConditionalWork &work,
                                      bool real) {
    if (real) return real_integrating_factor(value, x, work);
    const auto primitive = complex_primitive(value, x, work);
    work.require(primitive, Property::Finite);
    const auto factor = work.function(Function::Exp, primitive);
    work.require(factor, Property::Nonzero);
    return factor;
}

Expression general_derivative(const Expression &value, const Expression &x, ConditionalWork &work,
                              bool real) {
    if (real) return work.differentiate(value, x);
    auto result = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        return take(calculus::differentiate(take(lmcas::derivative(
            value, {x, x, BindingDomain::Complex}, work.context())), work.context()));
    }();
    return work.normal(work.result(std::move(result)));
}
} // namespace strategy_detail

namespace {
using strategy_detail::ConditionalWork;
using strategy_detail::RealPrimitiveWork;
using strategy_detail::Unsupported;
using strategy_detail::take;
using strategy_detail::factors;
using strategy_detail::local_family;
using strategy_detail::general_primitive;
using strategy_detail::general_derivative;
using strategy_detail::general_integrating_factor;
using strategy_detail::cancelled;
using Kind = ExpressionKind;
using semantics::Property;

void zero_residual(const Expression &value, ConditionalWork &work) {
    work.append({value, Property::Nonzero, false});
}

std::vector<ExplicitSolution> equilibria(const Expression &factor, const Expression &x,
    const Expression &y, ConditionalWork &work, bool real) {
    std::vector<ExplicitSolution> result;
    if (!work.depends(factor, y)) return result;
    const auto add = [&](Expression value, std::vector<Expression> parameters,
                         const std::vector<semantics::Condition> &conditions) {
        ConditionalWork branch(work.context());
        try {
            for (const auto &condition : conditions) branch.append(condition);
            const auto replacement = take(rule(y, value, work.context()));
            strategy_detail::specialize_conditions(work.conditions(), replacement, branch);
            branch.require(value, real ? Property::Real : Property::Finite);
        } catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain) return;
            throw;
        }
        take(work.execution().terms(result.size() + 1));
        result.push_back({std::move(value), std::move(parameters), branch.release_conditions()});
    };
    if (same_structure(factor, y)) {
        add(work.zero(), {}, {});
        return result;
    }
    if (factor.kind() == Kind::Power) {
        const auto exponent = take(factor.child(1)).number_properties();
        if (exponent && exponent->finite && (exponent->signbit || exponent->zero)) return result;
    }
    if (real) {
        auto roots = [&] {
            detail::AssumptionScope scope(work.context(), work.conditions());
            return take(solve::transcendental(factor, y, work.context()));
        }();
        if (auto *finite = std::get_if<solve::RealSolutionFamilies>(&roots)) {
            for (auto &root : finite->values) {
                for (const auto &parameter : root.integer_parameters)
                    root.conditions.push_back({parameter, Property::Integer});
                add(std::move(root.value), std::move(root.integer_parameters), root.conditions);
            }
            return result;
        }
        if (std::holds_alternative<solve::NoRealSolutions>(roots)) return result;
    } else if (auto roots = take(solve::polynomial(factor, y, solve::RootDomain::Complex, work.context()))) {
        if (auto *finite = std::get_if<solve::FinitePolynomialSolutions>(&*roots)) {
            for (auto &root : finite->roots) add(std::move(root.value), {}, finite->conditions);
            return result;
        }
        if (std::holds_alternative<solve::NoPolynomialSolutions>(*roots)) return result;
    }
    // A non-invertible factor still defines its constant solutions exactly.
    const auto c = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        return take(detail::fresh_variable("c", {&factor, &x, &y}, work.execution()));
    }();
    add(c, {c}, {{take(substitute(factor, take(rule(y, c, work.context())), work.context())), Property::Zero}});
    return result;
}

FirstIntegral finish_general(Expression value, ConditionalWork &work, bool real,
                             std::vector<ExplicitSolution> constants = {}) {
    work.require(value, Property::Defined);
    work.require(value, real ? Property::Real : Property::Finite);
    work.measure_output(value);
    work.measure_conditions();
    for (const auto &branch : constants) {
        work.measure_output(branch.value);
        for (const auto &parameter : branch.parameters) work.measure_output(parameter);
        for (const auto &condition : branch.conditions) work.measure_output(condition);
    }
    return {std::move(value), work.release_conditions(), std::move(constants)};
}

void general_residual(const Expression &value, const Expression &rhs, const Expression &x,
                      const Expression &y, ConditionalWork &work, bool real) {
    if (real) return;
    const auto residual = work.arithmetic(Kind::Add, general_derivative(value, x, work),
        work.arithmetic(Kind::Multiply, rhs, general_derivative(value, y, work)));
    zero_residual(residual, work);
}

Expression general_potential(const Expression &m, const Expression &n, const Expression &x,
                             const Expression &y, RealPrimitiveWork &work, bool real) {
    // A coefficient constant in its integration coordinate gives the first primitive directly.
    if (work.depends(m, x) && !work.depends(n, y))
        return general_potential(n, m, y, x, work, real);
    if (real && !work.equal(work.differentiate(m, y), work.differentiate(n, x))) throw Unsupported{};
    const auto first = general_primitive(m, x, work, real);
    const auto remainder = work.expanded(work.arithmetic(Kind::Subtract, n, general_derivative(first, y, work, real)));
    if (real && work.depends(remainder, x)) throw Unsupported{};
    const auto value = work.arithmetic(Kind::Add, first, general_primitive(remainder, y, work, real));
    if (real) {
        if (!work.equal(work.differentiate(value, x), m) || !work.equal(work.differentiate(value, y), n))
            throw Unsupported{};
    } else {
        zero_residual(work.arithmetic(Kind::Subtract, general_derivative(value, x, work), m), work);
        zero_residual(work.arithmetic(Kind::Subtract, general_derivative(value, y, work), n), work);
    }
    return value;
}

LinearFamily general_linear_family(Expression p, Expression q, Expression x, Context &context) {
    ConditionalWork work(context);
    strategy_detail::variable(x, work, false);
    p = work.stored_scalar(p);
    q = work.stored_scalar(q);
    const auto mu = general_integrating_factor(p, x, work);
    auto basis = work.arithmetic(Kind::Divide, work.one(), mu);
    const auto forcing = work.arithmetic(Kind::Multiply, mu, q);
    auto particular = work.arithmetic(Kind::Divide, strategy_detail::complex_primitive(forcing, x, work), mu);
    zero_residual(work.arithmetic(Kind::Add, general_derivative(basis, x, work),
        work.arithmetic(Kind::Multiply, p, basis)), work);
    zero_residual(work.arithmetic(Kind::Subtract,
        work.arithmetic(Kind::Add, general_derivative(particular, x, work),
            work.arithmetic(Kind::Multiply, p, particular)), q), work);
    work.measure_output(basis);
    work.measure_output(particular);
    work.measure_conditions();
    LinearFamily result{{}, std::move(particular), work.release_conditions()};
    result.basis.push_back(std::move(basis));
    return result;
}
} // namespace

Outcome<std::optional<LinearFamily>> linear_first_order(
    Expression p, Expression q, Expression x, Context &context, BindingDomain domain) {
    return local_family<LinearFamily>(domain, [&](bool real) {
        if (!real) return general_linear_family(std::move(p), std::move(q), std::move(x), context);
        RealPrimitiveWork work(context);
        work.variable(x);
        const auto real_p = work.stored_input(p), real_q = work.stored_input(q);
        const auto mu = strategy_detail::real_integrating_factor(real_p, x, work);
        auto basis = work.arithmetic(Kind::Divide, work.one(), mu);
        const auto forcing = cancelled(work.arithmetic(Kind::Multiply, mu, real_q), work);
        const auto primitive = work.primitive(forcing, x);
        auto particular = work.arithmetic(Kind::Divide, primitive, mu);
        work.measure_output(basis);
        work.measure_output(particular);
        work.measure_conditions();
        LinearFamily result{{}, std::move(particular), work.release_conditions()};
        result.basis.push_back(std::move(basis));
        return result;
    });
}

Outcome<std::optional<LinearFamily>> variation_of_parameters(
    Expression y1, Expression y2, Expression forcing, Expression x, Context &context, BindingDomain domain) {
    return local_family<LinearFamily>(domain, [&](bool real) {
        RealPrimitiveWork work(context);
        strategy_detail::variable(x, work, real);
        y1 = real ? work.stored_input(y1) : work.stored_scalar(y1);
        y2 = real ? work.stored_input(y2) : work.stored_scalar(y2);
        forcing = real ? work.stored_input(forcing) : work.stored_scalar(forcing);
        const auto d1 = general_derivative(y1, x, work, real), d2 = general_derivative(y2, x, work, real);
        const auto wronskian = work.expanded(work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, y1, d2), work.arithmetic(Kind::Multiply, d1, y2)));
        if (work.is_zero(wronskian)) throw Unsupported{};
        work.require(wronskian, Property::Nonzero);
        const auto first = general_primitive(work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Multiply, y2, forcing), wronskian), x, work, real);
        const auto second = general_primitive(work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Multiply, y1, forcing), wronskian), x, work, real);
        auto particular = work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, y2, second), work.arithmetic(Kind::Multiply, y1, first));
        const auto dd1 = general_derivative(d1, x, work, real), dd2 = general_derivative(d2, x, work, real);
        const auto p = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, dd1, y2), work.arithmetic(Kind::Multiply, y1, dd2)), wronskian);
        const auto q = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, d1, dd2), work.arithmetic(Kind::Multiply, dd1, d2)), wronskian);
        const auto dp = general_derivative(particular, x, work, real);
        const auto lhs = work.arithmetic(Kind::Add, general_derivative(dp, x, work, real),
            work.arithmetic(Kind::Add, work.arithmetic(Kind::Multiply, p, dp),
                                      work.arithmetic(Kind::Multiply, q, particular)));
        if (real) {
            if (!work.equal(lhs, forcing)) throw Unsupported{};
        } else zero_residual(work.arithmetic(Kind::Subtract, lhs, forcing), work);
        work.measure_output(y1);
        work.measure_output(y2);
        work.measure_output(particular);
        work.measure_conditions();
        LinearFamily result{{}, std::move(particular), work.release_conditions()};
        result.basis.reserve(2);
        result.basis.push_back(std::move(y1));
        result.basis.push_back(std::move(y2));
        return result;
    });
}

Outcome<std::optional<FirstIntegral>> separable(
    Expression rhs, Expression x, Expression y, Context &context, BindingDomain domain) {
    return local_family<FirstIntegral>(domain, [&](bool real) {
        RealPrimitiveWork work(context);
        strategy_detail::variables(x, y, work, real);
        rhs = real ? work.stored_input(rhs) : work.stored_scalar(rhs);
        const auto split = factors(work.normal(rhs), x, y, work);
        auto constants = equilibria(split.second, x, y, work, real);
        work.require(split.second, Property::Nonzero);
        const auto left = general_primitive(work.arithmetic(Kind::Divide, work.one(), split.second), y, work, real);
        const auto right = general_primitive(split.first, x, work, real);
        auto value = work.arithmetic(Kind::Subtract, left, right);
        general_residual(value, rhs, x, y, work, real);
        return finish_general(std::move(value), work, real, std::move(constants));
    });
}

Outcome<std::optional<FirstIntegral>> homogeneous(
    Expression rhs, Expression x, Expression y, Context &context, BindingDomain domain) {
    return local_family<FirstIntegral>(domain, [&](bool real) {
        ConditionalWork work(context);
        strategy_detail::variables(x, y, work, real);
        rhs = real ? work.stored_input(rhs) : work.stored_scalar(rhs);
        work.require(x, Property::Nonzero);
        const auto ratio = work.arithmetic(Kind::Divide, y, x);
        // Facts about y need not hold for y/x (in particular on x < 0).
        const auto v = take(detail::fresh_variable("v", {&rhs, &x, &y}, work.execution()));
        RealPrimitiveWork transformed(context);
        strategy_detail::variable(v, transformed, real);
        const std::vector<Rule> chart{take(rule(x, work.one(), context)), take(rule(y, v, context))};
        const auto reduced = transformed.normal(take(substitute(rhs, chart, context)));
        if (!work.equal(rhs, work.substitute(reduced, v, ratio))) throw Unsupported{};
        const auto change = transformed.expanded(transformed.arithmetic(Kind::Subtract, reduced, v));
        if (transformed.is_zero(change)) {
            general_residual(ratio, rhs, x, y, work, real);
            return finish_general(ratio, work, real);
        }
        auto constants = equilibria(change, x, v, transformed, real);
        for (auto it = constants.begin(); it != constants.end();) {
            ConditionalWork branch(context);
            try {
                for (const auto &condition : it->conditions) branch.append(condition);
                const auto graph = branch.arithmetic(Kind::Multiply, it->value, x);
                const auto ray = take(rule(y, graph, context));
                strategy_detail::specialize_conditions(work.conditions(), ray, branch);
                const auto slope = branch.normal(take(substitute(rhs, ray, context)));
                branch.require(branch.arithmetic(Kind::Subtract, slope, it->value), Property::Zero);
                it->value = graph;
                it->conditions = branch.release_conditions();
                ++it;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                it = constants.erase(it);
            }
        }
        transformed.require(change, Property::Nonzero);
        const auto primitive = general_primitive(
            transformed.arithmetic(Kind::Divide, transformed.one(), change), v, transformed, real);
        const auto replacement = take(rule(v, ratio, context));
        for (const auto &condition : transformed.conditions()) {
            auto bound = take(semantics::substitute(condition, replacement, context));
            if (!bound.scope && bound.property != Property::Periodic) bound.subject = work.normal(bound.subject);
            work.append(bound);
        }
        const auto logarithm = real ? work.logarithm(x) :
            strategy_detail::complex_primitive(work.arithmetic(Kind::Divide, work.one(), x), x, work);
        const auto value = work.arithmetic(Kind::Subtract, work.substitute(primitive, v, ratio), logarithm);
        general_residual(value, rhs, x, y, work, real);
        return finish_general(value, work, real, std::move(constants));
    });
}

Outcome<std::optional<FirstIntegral>> bernoulli(
    Expression p, Expression q, std::int64_t exponent, Expression x, Expression y, Context &context,
    BindingDomain domain) {
    return local_family<FirstIntegral>(domain, [&](bool real) {
        RealPrimitiveWork work(context);
        strategy_detail::variables(x, y, work, real);
        if (exponent == 0 || exponent == 1)
            throw Failure{ErrorCode::InvalidArgument, "Bernoulli exponent must differ from zero and one"};
        p = real ? work.stored_input(p) : work.stored_scalar(p);
        q = real ? work.stored_input(q) : work.stored_scalar(q);
        if (work.depends(p, y) || work.depends(q, y)) throw Unsupported{};
        std::vector<ExplicitSolution> constants;
        if (exponent > 1) constants = equilibria(y, x, y, work, real);
        work.require(y, Property::Nonzero);
        const auto n = take(integer(exponent, context));
        // Expression arithmetic also covers 1-INT64_MIN without signed overflow.
        const auto k = work.arithmetic(Kind::Subtract, work.one(), n);
        const auto mu = general_integrating_factor(work.arithmetic(Kind::Multiply, k, p), x, work, real);
        const auto forcing = work.arithmetic(Kind::Multiply, mu, work.arithmetic(Kind::Multiply, k, q));
        const auto value = work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, mu, work.arithmetic(Kind::Power, y, k)), general_primitive(forcing, x, work, real));
        if (!real) {
            const auto rhs = work.arithmetic(Kind::Subtract, work.arithmetic(Kind::Multiply, q,
                work.arithmetic(Kind::Power, y, n)), work.arithmetic(Kind::Multiply, p, y));
            general_residual(value, rhs, x, y, work, false);
        }
        return finish_general(value, work, real, std::move(constants));
    });
}

Outcome<std::optional<std::vector<InitialCurve>>> fit_initial_conditions(
    const FirstIntegral &family, Expression x, Expression y, Expression point,
    Expression initial, Context &context, BindingDomain domain) {
    return local_family<std::vector<InitialCurve>>(domain, [&](bool real) {
        ConditionalWork work(context);
        strategy_detail::variables(x, y, work, real);
        for (auto *value : {&point, &initial}) {
            if (work.depends(*value, x) || work.depends(*value, y))
                throw Failure{ErrorCode::InvalidArgument, "initial data must be independent of the variables"};
            *value = real ? work.stored_input(*value) : work.stored_scalar(*value);
        }
        const std::vector<Rule> at{take(rule(x, point, context)), take(rule(y, initial, context))};
        std::vector<InitialCurve> curves;
        const auto fit = [&](const Expression &value, const std::vector<semantics::Condition> &conditions,
                             const ExplicitSolution *constant) {
            ConditionalWork branch(context);
            try {
                for (const auto &condition : work.conditions()) branch.append(condition);
                auto level = value;
                std::vector<Expression> parameters;
                std::optional<Expression> fitted;
                if (constant) parameters = constant->parameters;
                if (parameters.size() == 1) {
                    const auto height = branch.normal(take(substitute(level, at, context)));
                    if (same_structure(height, parameters.front())) fitted = initial;
                    else if (auto affine = take(algebra::coefficients(height, parameters.front(),
                                algebra::CoefficientDomain::Symbolic, context));
                             affine && affine->coefficients.size() == 2) {
                        const auto &c = affine->coefficients;
                        const auto nonzero = take(semantics::query(c[1], Property::Nonzero, context));
                        if (nonzero.verdict() == semantics::Verdict::Proven && nonzero.conditions().empty()) {
                            for (const auto &condition : affine->conditions) branch.append(condition);
                            fitted = branch.arithmetic(Kind::Divide, branch.arithmetic(Kind::Subtract, initial, c[0]), c[1]);
                        }
                    }
                }
                if (fitted) {
                    const auto binding = take(rule(parameters.front(), *fitted, context));
                    strategy_detail::specialize_conditions(conditions, binding, branch);
                    level = branch.normal(take(substitute(value, binding, context)));
                    parameters.clear();
                } else {
                    for (const auto &condition : conditions) branch.append(condition);
                }
                strategy_detail::specialize_conditions(branch.conditions(), at, branch);
                const auto height = branch.normal(take(substitute(level, at, context)));
                if (constant) branch.require(branch.arithmetic(Kind::Subtract, height, initial), Property::Zero);
                else level = height;
                branch.require(level, real ? Property::Real : Property::Finite);
                auto equation = take(relations::relation(RelationOp::Equal, constant ? y : value, level, context));
                work.measure_output(equation);
                for (const auto &condition : branch.conditions()) work.measure_output(condition);
                take(work.execution().terms(curves.size() + 1));
                for (const auto &parameter : parameters) work.measure_output(parameter);
                curves.push_back({std::move(equation), std::move(parameters), branch.release_conditions()});
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
        };
        fit(family.value, family.conditions, nullptr);
        for (const auto &constant : family.equilibria) fit(constant.value, constant.conditions, &constant);
        if (curves.empty()) throw Unsupported{};
        return curves;
    });
}

Outcome<std::optional<ExplicitSolution>> bernoulli_solution(
    Expression p, Expression q, std::int64_t exponent,
    Expression x, Expression constant, Context &context, BindingDomain domain) {
    return local_family<ExplicitSolution>(domain, [&](bool real) {
        ConditionalWork work(context);
        strategy_detail::variable(x, work, real);
        if (constant.kind() != Kind::Symbol || take(detail::structural_equal(x, constant, work.execution())))
            throw Failure{ErrorCode::InvalidArgument, "solution parameter must be a distinct symbol"};
        if (exponent == 0 || exponent == 1)
            throw Failure{ErrorCode::InvalidArgument, "Bernoulli exponent must differ from zero and one"};
        if (work.depends(p, constant) || work.depends(q, constant))
            throw Failure{ErrorCode::InvalidArgument, "solution parameter occurs in the equation"};
        p = real ? work.stored_input(p) : work.stored_scalar(p);
        q = real ? work.stored_input(q) : work.stored_scalar(q);
        const auto n = take(integer(exponent, context));
        const auto k = work.arithmetic(Kind::Subtract, work.one(), n);
        auto linear = take(linear_first_order(work.arithmetic(Kind::Multiply, k, p),
            work.arithmetic(Kind::Multiply, k, q), x, context, domain));
        if (!linear) throw Unsupported{};
        for (const auto &condition : linear->conditions) work.append(condition);
        const auto base = work.arithmetic(Kind::Add, linear->particular,
            work.arithmetic(Kind::Multiply, constant, linear->basis.front()));
        work.require(base, Property::Nonzero);
        auto value = work.arithmetic(Kind::Power, base, work.arithmetic(Kind::Divide, work.one(), k));
        work.require(value, Property::Defined);
        work.require(value, Property::Finite);
        const auto rhs = work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, q, work.arithmetic(Kind::Power, value, n)),
            work.arithmetic(Kind::Multiply, p, value));
        const auto derivative = [&] {
            detail::AssumptionScope scope(context, work.conditions());
            auto task = take(lmcas::derivative(value, {x, x, domain}, context));
            return work.result(take(calculus::differentiate(std::move(task), context)));
        }();
        zero_residual(work.arithmetic(Kind::Subtract, derivative, rhs), work);
        work.measure_output(value);
        work.measure_output(constant);
        work.measure_conditions();
        ExplicitSolution result{std::move(value), {}, work.release_conditions()};
        result.parameters.push_back(std::move(constant));
        return result;
    });
}

Outcome<std::optional<FirstIntegral>> exact_equation(
    Expression m, Expression n, Expression x, Expression y, Context &context, BindingDomain domain) {
    return local_family<FirstIntegral>(domain, [&](bool real) {
        RealPrimitiveWork work(context);
        strategy_detail::variables(x, y, work, real);
        m = real ? work.stored_input(m) : work.stored_scalar(m);
        n = real ? work.stored_input(n) : work.stored_scalar(n);
        const auto difference = work.expanded(work.arithmetic(Kind::Subtract,
            general_derivative(m, y, work, real), general_derivative(n, x, work, real)));
        if (work.is_zero(difference)) return finish_general(general_potential(m, n, x, y, work, real), work, real);
        for (const bool in_x : {true, false}) {
            const auto &divisor = in_x ? n : m;
            if (work.is_zero(divisor)) continue;
            // A failed strategy must not leak its divisor premises into the
            // other integrating-factor region.
            ConditionalWork trial(context);
            for (const auto &condition : work.conditions()) trial.append(condition);
            try {
                trial.require(divisor, Property::Nonzero);
                const auto ratio = trial.arithmetic(Kind::Divide,
                    in_x ? difference : trial.negative(difference), divisor);
                if (trial.depends(ratio, in_x ? y : x)) continue;
                const auto mu = general_integrating_factor(ratio, in_x ? x : y, trial, real);
                const auto weighted_m = trial.arithmetic(Kind::Multiply, mu, m);
                const auto weighted_n = trial.arithmetic(Kind::Multiply, mu, n);
                if (!trial.equal(general_derivative(weighted_m, y, trial, real),
                        general_derivative(weighted_n, x, trial, real))) continue;
                // The ratio locates a factor; its cancelled divisor is not a
                // restriction on the independently verified potential.
                RealPrimitiveWork clean(context);
                strategy_detail::variables(x, y, clean, real);
                for (const auto &condition : work.conditions()) clean.append(condition);
                if (real) clean.input(mu);
                else static_cast<void>(clean.stored_scalar(mu));
                clean.require(mu, Property::Nonzero);
                auto value = general_potential(clean.arithmetic(Kind::Multiply, mu, m),
                    clean.arithmetic(Kind::Multiply, mu, n), x, y, clean, real);
                return finish_general(std::move(value), clean, real);
            } catch (const Unsupported &) {
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
        }
        throw Unsupported{};
    });
}

namespace {
bool proven(const Expression &value, Property property, ConditionalWork &work) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    const auto proof = take(semantics::query(value, property, work.context()));
    return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
}

std::optional<Expression> dependent_root(const Expression &node, const Expression &y,
                                         ConditionalWork &work) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (node.binding_scope() || !work.depends(node, y)) return {};
    if (node.function() == Function::Sqrt) return node;
    for (std::size_t i = 0; i < node.child_count(); ++i)
        if (auto root = dependent_root(take(node.child(i)), y, work)) return root;
    return {};
}

Expression remove_axis(Expression residual, const Expression &line, ConditionalWork &work) {
    const auto coordinate = take(line.child(0));
    const auto factor = work.arithmetic(Kind::Subtract, coordinate, take(line.child(1)));
    auto &context = work.context();
    // A repeated factor describes the same line. Each exact division
    // lowers the degree without assuming the line's complement.
    while (work.depends(residual, coordinate)) {
        auto division = take(algebra::div_mod(residual, factor, coordinate,
            algebra::CoefficientDomain::Symbolic, context));
        if (!division) {
            const auto quotient = take(algebra::cancel(take(divide(residual, factor, context)), context));
            if (work.equal(work.arithmetic(Kind::Multiply, factor, quotient.expression()), residual))
                residual = quotient.expression();
            break;
        }
        if (!work.is_zero(division->remainder)) break;
        for (const auto &condition : division->conditions) work.append(condition);
        residual = std::move(division->quotient);
    }
    return residual;
}

struct CurveProblem {
    ConditionalWork &source;
    const Expression &x, &y, &m, &n, &constant;
    const std::vector<Rule> &at;
    bool real, vertical, singular;
    std::vector<InitialCurve> curves;

    Expression evaluate(const Expression &value, ConditionalWork &work) const {
        return work.normal(take(substitute(value, at, work.context())));
    }

    bool quadratic_chart(ConditionalWork &work);
    void root_chart(const Expression &root, RealPrimitiveWork &work);
    void stationary_arcs(const Expression &r, const Expression &primitive, ConditionalWork &work);

    void component(const Expression &value, ConditionalWork &work) const {
        if (!real || at.empty() || !proven(value, Property::Nonzero, work)) return;
        const auto point = evaluate(value, work);
        for (const auto sign : {Property::Positive, Property::Negative})
            if (proven(point, sign, work)) work.require(value, sign);
    }

    void add(Expression left, Expression right, bool free, ConditionalWork &work) {
        if (free) work.require(constant, real ? Property::Real : Property::Finite);
        if (!at.empty()) strategy_detail::specialize_conditions(work.conditions(), at, work);
        auto equation = take(relations::relation(RelationOp::Equal, left, right, work.context()));
        for (const auto &curve : curves)
            if (same_structure(curve.equation, equation)) return;
        source.measure_output(equation);
        for (const auto &condition : work.conditions()) source.measure_output(condition);
        take(source.execution().terms(curves.size() + 1));
        curves.push_back({std::move(equation), {}, work.release_conditions(), vertical});
        if (free) {
            source.measure_output(constant);
            curves.back().parameters.push_back(constant);
        }
    }

    // Check the pullback to a missing coordinate line against the input
    // form, independently of every division made in the chart.
    bool axis(const Expression &coordinate, const Expression &coefficient, bool through_point = false) {
        ConditionalWork branch(source.context());
        try {
            const auto level = through_point ? evaluate(coordinate, branch) : branch.zero();
            const auto on_axis = take(rule(coordinate, level, source.context()));
            strategy_detail::specialize_conditions(source.conditions(), on_axis, branch);
            if (!branch.is_zero(branch.substitute(coefficient, coordinate, level))) return false;
            if (!at.empty() && !through_point) branch.require(evaluate(coordinate, branch), Property::Zero);
            add(coordinate, level, false, branch);
            return true;
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
            return false;
        }
    }

    void power_chart(const Expression &a, const Expression &b,
                     const Expression &t, const Expression &u, RealPrimitiveWork &work) {
        const auto reduction = strategy_detail::power_reduction(a, b, u, work);
        const auto &k = reduction.k;
        const auto mu = general_integrating_factor(reduction.p, t, work, real);
        const auto forcing = cancelled(work.arithmetic(Kind::Multiply, mu, reduction.q), work);
        const auto primitive = general_primitive(forcing, t, work, real);
        const bool reciprocal = k.number_properties()->signbit;
        if (reciprocal) work.require(u, Property::Nonzero);
        const bool punctured = proven(t, Property::Nonzero, work);
        const bool crossing = !reciprocal && singular && axis(t, b, true);
        if (punctured && !crossing) axis(t, b);
        if (reciprocal) {
            axis(u, a);
            component(u, work);
        } else if (singular && !crossing && source.is_zero(evaluate(u, source))) {
            // The power reduction can cancel a common factor of u.
            axis(u, a, true);
        }
        if (crossing) {
            // Both coefficients vanish at the initial point. A removable
            // pole in the family need not determine its integration constant.
            const auto right = cancelled(work.arithmetic(Kind::Divide,
                work.arithmetic(Kind::Add, primitive, constant), mu), work);
            ConditionalWork branch(source.context());
            for (const auto &condition : source.conditions()) branch.append(condition);
            const auto regular = take(relations::relation(RelationOp::NotEqual, t, evaluate(t, branch), work.context()));
            for (const auto &condition : work.conditions()) branch.append_guarded(condition, regular);
            const auto left = branch.arithmetic(Kind::Power, u, k);
            branch.require(evaluate(branch.arithmetic(Kind::Subtract, left, right), branch), Property::Zero);
            add(left, right, true, branch);
            return;
        }
        component(t, work);
        auto level = constant;
        if (!at.empty()) {
            const auto v = work.arithmetic(Kind::Power, u, k);
            level = evaluate(work.arithmetic(Kind::Subtract,
                work.arithmetic(Kind::Multiply, mu, v), primitive), work);
            work.require(level, real ? Property::Real : Property::Finite);
        }
        auto numerator = work.arithmetic(Kind::Add, primitive, level), denominator = mu;
        if (reciprocal) {
            std::swap(numerator, denominator);
            work.require(denominator, Property::Nonzero);
            component(denominator, work);
        }
        auto right = cancelled(work.arithmetic(Kind::Divide, numerator, denominator), work);
        add(work.arithmetic(Kind::Power, u, reciprocal ? work.negative(k) : k),
            std::move(right), at.empty(), work);
    }
};

// Autonomous y' = a y^2 + b y + c. The centered variable z = 2ay+b
// satisfies 2z' = z^2 - D. Keep the component through the initial point.
bool CurveProblem::quadratic_chart(ConditionalWork &work) {
    if (work.depends(n, x) || work.depends(n, y) || work.depends(m, x) ||
        !work.depends(m, y) || !proven(n, Property::Nonzero, source)) return false;
    for (const auto &condition : source.conditions()) work.append(condition);
    const auto rhs = work.arithmetic(Kind::Divide, work.negative(m), n);
    const auto coefficients = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        return take(algebra::coefficients(rhs, y, algebra::CoefficientDomain::Symbolic, work.context()));
    }();
    if (!coefficients || coefficients->coefficients.size() != 3) return false;
    for (const auto &condition : coefficients->conditions) work.append(condition);
    const auto &c = coefficients->coefficients[0], &b = coefficients->coefficients[1],
               &a = coefficients->coefficients[2];
    if (!proven(a, Property::Nonzero, source)) return false;
    for (const auto &coefficient : coefficients->coefficients)
        if (!proven(coefficient, Property::Real, work)) return false;
    const auto two = take(integer(2, work.context()));
    const auto twice_a = work.arithmetic(Kind::Multiply, two, a);
    const auto discriminant = work.arithmetic(Kind::Subtract, work.arithmetic(Kind::Multiply, b, b),
        work.arithmetic(Kind::Multiply, twice_a, work.arithmetic(Kind::Multiply, two, c)));
    const bool fitted = !at.empty();
    const auto time = fitted ? work.arithmetic(Kind::Subtract, x, at.front().right()) : x;
    const auto center = work.arithmetic(Kind::Divide, work.negative(b), twice_a);
    if (proven(discriminant, Property::Negative, work)) {
        if (!fitted) work.require(constant, Property::Real);
        const auto rate = work.arithmetic(Kind::Divide, work.function(Function::Sqrt, work.negative(discriminant)), two);
        const auto scale = work.arithmetic(Kind::Divide, rate, a);
        const auto phase = fitted ? work.function(Function::Atan, work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Subtract, at.back().right(), center), scale)) : constant;
        const auto half_pi = work.arithmetic(Kind::Divide, work.function(Function::Acos, work.negative(work.one())), two);
        const auto endpoint = [&](const Expression &angle) {
            const auto offset = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract, angle, phase), rate);
            return fitted ? work.arithmetic(Kind::Add, at.front().right(), offset) : offset;
        };
        const auto interval = take(sets::interval(endpoint(work.negative(half_pi)), endpoint(half_pi),
            false, false, work.context()));
        work.require(take(relations::membership(x, interval, work.context())), Property::Truth);
        const auto angle = work.arithmetic(Kind::Add, work.arithmetic(Kind::Multiply, rate, time), phase);
        const auto value = work.arithmetic(Kind::Add, center,
            work.arithmetic(Kind::Multiply, scale, work.function(Function::Tan, angle)));
        add(y, value, !fitted, work);
        return true;
    }
    const bool distinct = proven(discriminant, Property::Positive, work);
    if (!distinct && !proven(discriminant, Property::Zero, work)) return false;
    const auto rate = distinct ? work.function(Function::Sqrt, discriminant) : work.zero();
    const auto offset = work.arithmetic(Kind::Divide, rate, twice_a);
    const auto root = work.arithmetic(Kind::Add, center, offset);
    const auto other = work.arithmetic(Kind::Subtract, center, offset);
    if (!fitted) {
        const auto equilibrium = [&](const Expression &value) {
            ConditionalWork branch(work.context());
            try {
                strategy_detail::specialize_conditions(work.conditions(), take(rule(y, value, work.context())), branch);
                add(y, value, false, branch);
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
        };
        equilibrium(root);
        if (distinct) equilibrium(other);
    }
    auto numerator = fitted ? work.arithmetic(Kind::Subtract, at.back().right(), root) : work.one();
    auto denominator = fitted ? work.one() : constant;
    if (distinct) {
        // (y-other)/(y-root) evolves exponentially. Normalizing the
        // denominator to one at the initial point includes both equilibria.
        const auto gap = work.arithmetic(Kind::Subtract, other, root);
        const auto exponential = work.function(Function::Exp, work.arithmetic(Kind::Multiply, work.negative(rate), time));
        if (fitted) {
            const auto fraction = work.arithmetic(Kind::Divide, numerator, gap);
            denominator = work.arithmetic(Kind::Add, fraction,
                work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Subtract, work.one(), fraction), exponential));
        } else {
            work.require(constant, Property::Nonzero);
            numerator = gap;
            denominator = work.arithmetic(Kind::Add, work.one(), work.arithmetic(Kind::Multiply, constant, exponential));
        }
    } else {
        denominator = work.arithmetic(Kind::Subtract, denominator,
            work.arithmetic(Kind::Multiply, work.arithmetic(Kind::Multiply, a, numerator), time));
    }
    work.require(denominator, fitted ? Property::Positive : Property::Nonzero);
    add(y, work.arithmetic(Kind::Add, root, work.arithmetic(Kind::Divide, numerator, denominator)), !fitted, work);
    return true;
}

void CurveProblem::stationary_arcs(const Expression &r, const Expression &primitive, ConditionalWork &work) {
    const auto &point = at.front().right();
    const auto increment = work.arithmetic(Kind::Subtract, primitive, evaluate(primitive, work));
    strategy_detail::specialize_conditions(work.conditions(), at, work);
    const auto positive = take(relations::relation(RelationOp::Greater, increment,
        work.zero(), work.context()));
    const auto departs = [&](LimitDirection side) {
        detail::AssumptionScope scope(work.context(), work.conditions());
        const auto sign = take(detail::predicate_near(positive,
            {x, point, BindingDomain::Real, side}, work.context()));
        if (sign == semantics::Verdict::Undetermined) throw Unsupported{};
        return sign == semantics::Verdict::Proven;
    };
    const bool left = departs(LimitDirection::FromBelow);
    const bool right = departs(LimitDirection::FromAbove);
    if (!left && !right) return;

    // On an immediate departure sqrt(R) equals the primitive increment.
    // Squaring gives R'=0 at the join. Clamping x keeps the other side at rest.
    const auto height = take(apply(Function::Max, {work.zero(), increment}, work.context()));
    const auto arc = work.arithmetic(Kind::Power, height, take(integer(2, work.context())));
    if (left && right) {
        for (const auto clamp : {Function::Min, Function::Max}) {
            ConditionalWork branch(work.context());
            for (const auto &condition : work.conditions()) branch.append(condition);
            const auto side = take(apply(clamp, {x, point}, work.context()));
            add(r, branch.substitute(arc, x, side), false, branch);
        }
    }
    add(r, arc, false, work);
}

void CurveProblem::root_chart(const Expression &root, RealPrimitiveWork &work) {
    // Write R=A(x)y+B(x), R'=f(x)+g(x)sqrt(R). Extract coefficients
    // before differentiating the root so R=0 remains in the input domain.
    const auto r = take(root.child(0));
    const auto a = work.differentiate(r, y);
    if (work.depends(a, y) || work.is_zero(a) || work.depends(n, y) || work.is_zero(n))
        throw Unsupported{};
    const auto b = work.substitute(r, y, work.zero());
    if (!work.equal(r, work.arithmetic(Kind::Add, work.arithmetic(Kind::Multiply, a, y), b)))
        throw Unsupported{};
    auto coefficients = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        const auto replace = take(rule(root, constant, work.context()));
        return take(algebra::coefficients(take(substitute(m, replace, work.context())),
            constant, algebra::CoefficientDomain::Symbolic, work.context()));
    }();
    if (!coefficients || coefficients->coefficients.size() != 2) throw Unsupported{};
    for (const auto &condition : coefficients->conditions) work.append(condition);
    const auto &terms = coefficients->coefficients;
    const auto two = take(integer(2, work.context()));
    const auto square = [&](const Expression &v) { return work.arithmetic(Kind::Power, v, two); };
    const auto maximum = [&](const Expression &u, const Expression &v) {
        return take(apply(Function::Max, {u, v}, work.context()));
    };
    // The form can be a multiple of dR - g sqrt(R) dx even where A
    // vanishes. Cancel only in the discovery trial and check the pullback.
    ConditionalWork trial(work.context());
    for (const auto &condition : work.conditions()) trial.append(condition);
    const auto scale = cancelled(trial.arithmetic(Kind::Divide, a, n), trial);
    const auto dx = work.differentiate(r, x);
    const auto f = cancelled(trial.arithmetic(Kind::Subtract, dx,
        trial.arithmetic(Kind::Multiply, scale, terms[0])), trial);
    const auto g = cancelled(trial.arithmetic(Kind::Multiply, scale, trial.negative(terms[1])), trial);
    if (trial.depends(f, y) || trial.depends(g, y)) throw Unsupported{};
    work.input(scale);
    work.require(scale, Property::Nonzero);
    work.input(f);
    work.input(g);
    if (!work.equal(work.arithmetic(Kind::Multiply, scale, n), a) ||
        !work.equal(work.arithmetic(Kind::Multiply, scale, terms[0]), work.arithmetic(Kind::Subtract, dx, f)) ||
        !work.equal(work.arithmetic(Kind::Multiply, scale, terms[1]), work.negative(g))) throw Unsupported{};
    if (work.is_zero(f)) {
        const auto slope = work.differentiate(a, x);
        const bool crossing = work.is_zero(b) && !work.depends(slope, x) &&
            !work.is_zero(slope) && !work.depends(g, x);
        if (crossing) work.require(slope, Property::Nonzero);
        else work.require(a, Property::Nonzero);
        const auto primitive = work.primitive(work.arithmetic(Kind::Divide, g, two), x);
        const auto initial = at.empty() ? work.zero() : evaluate(r, work);
        const bool free = at.empty() || !proven(initial, Property::Positive, work);
        auto c = constant;
        if (!free) {
            // On R > 0 only sqrt(R) is divided out, even at a zero of g.
            c = work.arithmetic(Kind::Subtract, evaluate(primitive, work), evaluate(root, work));
        } else {
            if (work.is_zero(b)) axis(y, m);
            else {
                ConditionalWork branch(work.context());
                for (const auto &condition : work.conditions()) branch.append(condition);
                if (!at.empty()) branch.require(initial, Property::Zero);
                add(r, branch.zero(), false, branch);
            }
            if (!at.empty() && !crossing && !proven(evaluate(g, work), Property::Nonzero, work)) {
                if (!work.is_zero(initial)) throw Unsupported{};
                return stationary_arcs(r, primitive, work);
            }
            // A fixed-sign component also admits a free waiting time.
            work.require(g, Property::Nonzero);
        }
        const auto shift = work.arithmetic(Kind::Subtract, primitive, c);
        const auto value = square(maximum(work.zero(), shift));
        if (crossing) {
            // At a simple zero of A, departure exactly at the zero has
            // unequal one-sided y' limits. Only the open waiting arc crosses.
            const auto regular = take(relations::relation(RelationOp::NotEqual, a, work.zero(), work.context()));
            const auto waiting = take(relations::relation(RelationOp::Less, shift, work.zero(), work.context()));
            const auto zero = take(relations::relation(RelationOp::Equal, y, work.zero(), work.context()));
            work.require(take(relations::logical_or(regular,
                take(relations::logical_and(waiting, zero, work.context())), work.context())), Property::Truth);
        }
        if (!at.empty() && free) {
            if (work.is_zero(initial)) work.require(evaluate(shift, work), Property::Nonpositive);
            else work.require(evaluate(work.arithmetic(Kind::Subtract, r, value), work), Property::Zero);
        }
        add(r, value, free, work);
        return;
    }

    // For R'=L X+g sqrt(R), X=x-x0, the two invariant lines s=hX
    // of 2s s'=L X+g s have slopes satisfying 2h^2-g h-L=0.
    const auto l = work.differentiate(f, x);
    if (work.depends(g, x) || work.depends(l, x) || !proven(l, Property::Positive, work))
        throw Unsupported{};
    work.require(a, Property::Nonzero);
    const auto offset = cancelled(work.arithmetic(Kind::Divide, f, l), work);
    const auto four = take(integer(4, work.context()));
    const auto discriminant = work.arithmetic(Kind::Add, square(g),
        work.arithmetic(Kind::Multiply, take(integer(8, work.context())), l));
    const auto delta = work.function(Function::Sqrt, discriminant);
    const auto h = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Add, g, delta), four);
    const auto k = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract, g, delta), four);
    const auto ratio = work.arithmetic(Kind::Divide, work.negative(h), k);
    if (!ratio.number_properties() || !proven(ratio, Property::Positive, work)) throw Unsupported{};
    const auto powers = take(numbers::rational_parts(ratio, work.context()));
    const auto plus = work.arithmetic(Kind::Multiply, h, offset);
    const auto minus = work.arithmetic(Kind::Multiply, k, offset);
    const auto invariant = work.arithmetic(Kind::Multiply,
        work.arithmetic(Kind::Power, work.arithmetic(Kind::Subtract, root, plus), powers.numerator),
        work.arithmetic(Kind::Power, work.arithmetic(Kind::Subtract, root, minus), powers.denominator));
    const auto level = at.empty() ? constant : evaluate(invariant, work);
    // The zero level joins the two nonnegative halves at X=0. Squaring
    // makes their derivatives agree there. Other levels cannot touch R=0.
    if (at.empty() || !proven(level, Property::Nonzero, work)) {
        ConditionalWork branch(work.context());
        for (const auto &condition : work.conditions()) branch.append(condition);
        if (!at.empty()) branch.require(level, Property::Zero);
        const auto value = branch.arithmetic(Kind::Divide, branch.arithmetic(Kind::Subtract,
            square(maximum(plus, minus)), b), a);
        add(y, value, false, branch);
    }
    if (!at.empty() && work.is_zero(level)) return;
    work.require(r, Property::Positive);
    work.require(level, Property::Nonzero);
    add(invariant, level, at.empty(), work);
}

} // namespace

Outcome<std::optional<std::vector<InitialCurve>>> integral_curves(
    Expression m, Expression n, Expression x, Expression y, Context &context,
    std::optional<std::pair<Expression, Expression>> initial, BindingDomain domain) {
    return local_family<std::vector<InitialCurve>>(domain, [&](bool real) {
        ConditionalWork source(context);
        strategy_detail::variables(x, y, source, real);
        m = real ? source.stored_input(m) : source.stored_scalar(m);
        n = real ? source.stored_input(n) : source.stored_scalar(n);
        std::vector<Rule> at;
        if (initial) {
            for (auto *value : {&initial->first, &initial->second}) {
                if (source.depends(*value, x) || source.depends(*value, y))
                    throw Failure{ErrorCode::InvalidArgument, "initial data must be independent of the variables"};
                *value = real ? source.stored_input(*value) : source.stored_scalar(*value);
            }
            at = {take(rule(x, initial->first, context)), take(rule(y, initial->second, context))};
        }
        const auto constant = take(detail::fresh_variable("c", {&x, &y, &m, &n,
            initial ? &initial->first : &x, initial ? &initial->second : &y}, source.execution()));
        CurveProblem problem{source, x, y, m, n, constant, at, real, false, false, {}};
        if (initial) {
            strategy_detail::specialize_conditions(source.conditions(), at, source);
            if (source.is_zero(problem.evaluate(n, source))) {
                const auto horizontal = problem.evaluate(m, source);
                problem.vertical = proven(horizontal, Property::Nonzero, source);
                problem.singular = !problem.vertical && source.is_zero(horizontal);
            }
        }
        if (real) {
            ConditionalWork quadratic(context);
            if (problem.quadratic_chart(quadratic)) return std::move(problem.curves);
            if (auto root = dependent_root(m, y, source)) {
                RealPrimitiveWork trial(context);
                for (const auto &condition : source.conditions()) trial.append(condition);
                try {
                    problem.root_chart(*root, trial);
                    if (!problem.curves.empty()) return std::move(problem.curves);
                } catch (const Unsupported &) {
                } catch (const Failure &failure) {
                    if (failure.code != ErrorCode::Domain) throw;
                }
                // A power reduction that divides out the root cannot settle
                // the missing departures from an already recovered zero level.
                if (!problem.curves.empty()) throw Unsupported{};
            }
        }
        for (const bool inverse : {problem.vertical, !problem.vertical}) {
            RealPrimitiveWork trial(context);
            for (const auto &condition : source.conditions()) trial.append(condition);
            try {
                problem.power_chart(inverse ? n : m, inverse ? m : n, inverse ? y : x, inverse ? x : y, trial);
                return std::move(problem.curves);
            } catch (const Unsupported &) {
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
        }
        if (source.is_zero(m) && source.is_zero(n)) throw Unsupported{};
        // A punctured chart may have recovered its excluded axis but no
        // regular level. Test the other direction in the original form.
        if (problem.singular) {
            problem.axis(x, n, true);
            problem.axis(y, m, true);
        }
        auto exact = take(exact_equation(m, n, x, y, context, domain));
        if (exact) {
            ConditionalWork trial(context);
            try {
                for (const auto &condition : source.conditions()) trial.append(condition);
                for (const auto &condition : exact->conditions) trial.append(condition);
                auto level = initial ? problem.evaluate(exact->value, trial) : constant;
                if (initial && !problem.curves.empty()) {
                    // Remove only the lines already certified by their pullbacks.
                    // A singular potential can have other components at this level.
                    auto residual = trial.arithmetic(Kind::Subtract, exact->value, level);
                    for (const auto &line : problem.curves)
                        residual = remove_axis(std::move(residual), line.equation, trial);
                    if (trial.depends(residual, x) || trial.depends(residual, y)) {
                        if (real) trial.input(residual);
                        else static_cast<void>(trial.stored_scalar(residual));
                        trial.require(problem.evaluate(residual, trial), Property::Zero);
                        problem.add(std::move(residual), trial.zero(), false, trial);
                    }
                } else problem.add(std::move(exact->value), std::move(level), !initial, trial);
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
        }
        if (problem.curves.empty()) throw Unsupported{};
        return std::move(problem.curves);
    });
}

} // namespace lmcas::ode
