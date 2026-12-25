#include <lmcas/complex_analysis.hpp>
#include <lmcas/expansions.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/series.hpp>

#include "differentiation_internal.hpp"
#include "algebra/rational_projection.hpp"
#include "core/expression_internal.hpp"
#include "semantics/real_order.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

namespace lmcas::analysis {
namespace {
using semantics::Property;
using semantics::Verdict;
using semantics::ResultKind;
using Access = semantics::detail::SemanticAccess;
using Kind = ExpressionKind;

struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

class Analysis {
public:
    explicit Analysis(Context &context) : execution_(context) { take(execution_.step()); }
    Context &context() { return execution_.context(); }
    void input(const Expression &value) {
        take(detail::measure(value, execution_));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "complex analysis requires a scalar expression"};
    }
    void variable(const Expression &value) {
        take(detail::measure(value, execution_));
        if (value.kind() != ExpressionKind::Symbol)
            throw Failure{ErrorCode::InvalidArgument, "complex analysis variable must be a symbol"};
    }
    void point(const Expression &value, const Expression &variable) {
        input(value);
        if (take(detail::occurs_free(value, variable, execution_)))
            throw Failure{ErrorCode::InvalidArgument, "complex analysis center depends on its variable"};
        premise(value, Property::Finite);
    }
    void premise(const Expression &value, Property property, bool truth = true) {
        premise({value, property, truth});
    }
    void premise(const semantics::Condition &condition) {
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) {
            if (proof.verdict() == Verdict::Proven) return;
            throw Failure{ErrorCode::Domain, "complex analysis premise is false"};
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(condition);
    }
    void premises(const std::vector<semantics::Condition> &conditions) {
        for (const auto &condition : conditions)
            premise(condition);
    }
    semantics::Result finish(Expression value) {
        detail::AssumptionScope scope(context(), conditions_);
        auto simplified = take(semantics::simplify(value, context()));
        premises(simplified.conditions());
        std::size_t count = 0;
        measure(simplified.expression(), count);
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, count));
        const auto kind = conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return Access::result(kind, simplified.expression(), std::move(conditions_));
    }
    semantics::Result contour(const Expression &sum) {
        const auto pi = take(apply(Function::Acos, take(integer(-1, context())), context()));
        const auto two_i = take(complex(take(integer(0, context())), take(integer(2, context())), context()));
        return finish(take(multiply(take(multiply(two_i, sum, context())), pi, context())));
    }
    std::optional<int> radial_order(const Expression &point, const Expression &center, const Expression &radius) {
        const auto distance = take(modulus(take(subtract(point, center, context())), context()));
        premises(distance.conditions());
        return take(detail::compare_real_values(distance.expression(), radius, execution_));
    }
    semantics::Proof proof(Verdict verdict) {
        std::size_t count = 0;
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, count));
        return Access::proof(verdict, std::move(conditions_));
    }
    bool depends(const Expression &value, const Expression &variable) {
        return take(detail::occurs_free(value, variable, execution_));
    }
    bool rounded(const Expression &value) {
        take(execution_.step());
        return detail::ExpressionAccess::get(value)->has_approximation;
    }
    const std::vector<semantics::Condition> &conditions() const { return conditions_; }

    bool analytic_composition(const Expression &value, const Expression &variable) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (!depends(value, variable)) {
            premise(value, Property::Finite);
            return true;
        }
        if (value.kind() == Kind::Symbol) return true;
        if (value.kind() == Kind::Negate) return analytic_composition(take(value.child(0)), variable);
        if (value.kind() == Kind::Add || value.kind() == Kind::Subtract ||
            value.kind() == Kind::Multiply || value.kind() == Kind::Divide || value.kind() == Kind::Power) {
            const auto a = take(value.child(0)), b = take(value.child(1));
            if (value.kind() == Kind::Divide) premise(b, Property::Nonzero);
            if (value.kind() == Kind::Power) {
                const auto power = b.number_properties();
                if (!power || !power->integer) return false;
                if (power->signbit || power->zero) premise(a, Property::Nonzero);
            }
            return analytic_composition(a, variable) && analytic_composition(b, variable);
        }
        if (!value.function() || value.child_count() != 1) return false;
        const auto u = take(value.child(0));
        switch (*value.function()) {
        case Function::Sin: case Function::Cos: case Function::Sinh: case Function::Cosh:
        case Function::Exp: case Function::Expm1: case Function::Si:
        case Function::Erf: case Function::Erfc: break;
        case Function::Gamma: case Function::Digamma: case Function::Zeta:
            premise(value, Property::Finite);
            break;
        case Function::Ln: case Function::Log10: case Function::Sqrt:
        case Function::Ei: case Function::E1: case Function::Ci: case Function::LambertWMinusOne:
            premise(u, Property::PrincipalLogInterior);
            break;
        case Function::Li:
            premise(take(subtract(u, take(integer(1, context())), context())), Property::PrincipalLogInterior);
            break;
        case Function::LambertW:
            premise(take(add(u, take(apply(Function::Exp, take(integer(-1, context())), context())),
                context())), Property::PrincipalLogInterior);
            break;
        case Function::EllipticE: case Function::EllipticK:
            premise(take(subtract(take(integer(1, context())), u, context())), Property::PrincipalLogInterior);
            break;
        default: return false;
        }
        return analytic_composition(u, variable);
    }

    Verdict wirtinger(const Expression &value, const Expression &variable) {
        const auto bar = take(detail::fresh_variable("__conjugate", {&value, &variable}, execution_));
        const auto restore = take(rule(bar, take(apply(Function::Conjugate, variable, context())), context()));
        const auto retain = [&](const std::vector<semantics::Condition> &conditions) {
            for (const auto &condition : conditions)
                premise(take(semantics::substitute(condition, restore, context())));
        };
        // Extend the graph to independent complex coordinates z and w. Both
        // partials must exist locally before restricting back to w = conj(z).
        const auto lifted = lift(value, variable, bar, false);
        const auto partial = [&](const Expression &coordinate) {
            const auto result = take(detail::differentiate_with_conditions(lifted, coordinate, context()));
            if (result.kind() == ResultKind::Unevaluated) throw Unresolved{};
            retain(result.conditions());
            return result.expression();
        };
        if (depends(lifted, variable)) partial(variable);
        if (!depends(lifted, bar)) return Verdict::Proven;
        const auto change = partial(bar);
        const auto fraction = take(semantics::detail::rational_form(change, context()));
        if (fraction) retain(fraction->conditions);
        const auto &numerator = fraction ? fraction->numerator : change;
        const auto identity = take(semantics::equivalent(numerator, take(integer(0, context())), context()));
        if (identity.verdict() != Verdict::Undetermined) {
            retain(identity.conditions());
            return identity.verdict();
        }
        // A nonzero polynomial in z and conj(z) cannot vanish on an
        // open set, even when its value at an isolated point is zero.
        const auto domain = algebra::CoefficientDomain::Symbolic;
        const auto rows = take(algebra::coefficients(numerator, bar, domain, context()));
        if (!rows || !rows->conditions.empty()) return Verdict::Undetermined;
        bool unknown = false;
        for (const auto &row : rows->coefficients) {
            const auto columns = take(algebra::coefficients(row, variable, domain, context()));
            if (!columns || !columns->conditions.empty()) return Verdict::Undetermined;
            for (const auto &coefficient : columns->coefficients) {
                const auto proof = take(semantics::query(coefficient, Property::Nonzero, context()));
                if (!proof.conditions().empty()) return Verdict::Undetermined;
                if (proof.verdict() == Verdict::Proven) return Verdict::Disproven;
                unknown |= proof.verdict() == Verdict::Undetermined;
            }
        }
        return unknown ? Verdict::Undetermined : Verdict::Proven;
    }

private:
    Expression lift(const Expression &value, const Expression &variable,
                    const Expression &bar, bool conjugated) {
        take(execution_.step());
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        if (!depends(value, variable)) {
            if (!conjugated) return value;
            return take(semantics::simplify(take(apply(Function::Conjugate, value, context())), context())).expression();
        }
        if (value.kind() == Kind::Symbol) return conjugated ? bar : variable;
        if (value.binding_scope() || value.symbolic_function() || value.kind() == Kind::Piecewise)
            throw Unresolved{};
        const auto argument = take(value.child(0));
        const auto target = value.function();
        if (target == Function::Conjugate) return lift(argument, variable, bar, !conjugated);
        if (target == Function::RealPart || target == Function::ImagPart ||
            target == Function::Abs || target == Function::Arg) {
            auto a = lift(argument, variable, bar, false);
            auto b = lift(argument, variable, bar, true);
            if (target == Function::Abs)
                return take(apply(Function::Sqrt, take(multiply(a, b, context())), context()));
            if (target == Function::Arg) {
                premise(argument, Property::PrincipalLogInterior);
                a = take(apply(Function::Ln, a, context()));
                b = take(apply(Function::Ln, b, context()));
            }
            const auto two = take(integer(2, context()));
            if (target == Function::RealPart) return take(divide(take(add(a, b, context())), two, context()));
            const auto two_i = take(complex(take(integer(0, context())), two, context()));
            return take(divide(take(subtract(a, b, context())), two_i, context()));
        }
        if (value.kind() == Kind::Complex) {
            const auto imaginary = take(value.child(1));
            for (const auto &part : {argument, imaginary}) {
                detail::AssumptionScope scope(context(), variable, BindingDomain::Complex);
                const auto real = take(semantics::query(part, Property::Real, context()));
                if (real.verdict() != Verdict::Proven || !real.conditions().empty()) throw Unresolved{};
            }
            const auto i = take(complex(take(integer(0, context())),
                take(integer(conjugated ? -1 : 1, context())), context()));
            return take(add(lift(argument, variable, bar, false),
                take(multiply(i, lift(imaginary, variable, bar, false), context())), context()));
        }
        if (conjugated && target) {
            switch (*target) {
            case Function::Sin: case Function::Cos: case Function::Exp: case Function::Expm1:
            case Function::Sinh: case Function::Cosh: case Function::Erf: case Function::Erfc:
            case Function::Tan: case Function::Cot: case Function::Sec: case Function::Csc:
            case Function::Tanh: case Function::Si:
            case Function::Gamma: case Function::Digamma: case Function::Zeta: break;
            case Function::Ei: case Function::E1: case Function::Ci:
            case Function::Ln: case Function::Log10: case Function::Sqrt:
                premise(argument, Property::PrincipalLogInterior);
                break;
            default: throw Unresolved{};
            }
        }
        if (conjugated && value.kind() == Kind::Power) {
            const auto exponent = take(value.child(1)).number_properties();
            if (!exponent || !exponent->integer) premise(argument, Property::PrincipalLogInterior);
        }
        const auto *compound = detail::compound(*detail::ExpressionAccess::get(value));
        auto children = take(detail::map_children(compound->children, [&](const Expression &child) -> Outcome<Expression> {
            return lift(child, variable, bar, conjugated);
        }));
        return take(detail::rebuild_structure(value, std::move(children), execution_));
    }

    void measure(const Expression &value, std::size_t &count) {
        take(detail::measure(value, execution_));
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution_.limits().max_output_nodes - count)
            throw Failure{ErrorCode::ResourceLimit, "complex analysis result occurrence budget exhausted"};
        count += size;
    }
    detail::Execution execution_;
    std::vector<semantics::Condition> conditions_;
};

template<class T, class F>
Outcome<T> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<T> {
        try {
            Analysis work(context);
            return call(work);
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace

Outcome<std::optional<semantics::Result>> residue(
    Expression value, Expression variable, Expression center, Context &context) {
    return run<std::optional<semantics::Result>>(context, [&](Analysis &work) -> std::optional<semantics::Result> {
        work.input(value);
        work.variable(variable);
        work.point(center, variable);
        auto coefficient = take(series_coefficient(std::move(value), std::move(variable),
            std::move(center), take(integer(-1, context)), context));
        if (!coefficient) return std::nullopt;
        work.premises(coefficient->conditions());
        return work.finish(coefficient->expression());
    });
}

Outcome<std::optional<semantics::Result>> cauchy_integral(
    Expression value, Expression variable, Expression center, std::size_t order, Context &context) {
    return run<std::optional<semantics::Result>>(context, [&](Analysis &work) -> std::optional<semantics::Result> {
        work.input(value);
        work.variable(variable);
        work.point(center, variable);
        if (order == 0)
            throw Failure{ErrorCode::InvalidArgument, "Cauchy denominator order must be positive"};
        auto numerator = take(laurent_series(value, variable, center, 0, 0, context));
        if (!numerator) return std::nullopt;
        if (numerator->singularity != LaurentSingularity::Regular)
            throw Failure{ErrorCode::Domain, "Cauchy numerator is not holomorphic at the center"};
        work.premises(numerator->conditions);
        detail::AssumptionScope scope(context, work.conditions());
        const auto denominator = take(power(take(subtract(variable, center, context)),
            take(numbers::from_unsigned(order, context)), context));
        auto germ = take(laurent_series(take(divide(value, denominator, context)),
            variable, center, 0, 0, context));
        if (!germ) return std::nullopt;
        work.premises(germ->conditions);
        return work.contour(germ->residue);
    });
}

Outcome<std::optional<semantics::Result>> circle_integral(
    Expression value, Expression variable, Expression center, Expression radius, Context &context) {
    return run<std::optional<semantics::Result>>(context, [&](Analysis &work) -> std::optional<semantics::Result> {
        work.input(value);
        work.variable(variable);
        work.point(center, variable);
        work.point(radius, variable);
        work.premise(radius, Property::Real);
        work.premise(radius, Property::Positive);
        if (work.rounded(value) || work.rounded(center) || work.rounded(radius)) return std::nullopt;
        detail::AssumptionScope coordinate(context, variable, BindingDomain::Complex);
        try {
            algebra::polynomial_detail::RationalProjection projection(variable, context);
            projection.input(value);
            auto &polynomial = projection.work();
            // Include original divisors even when cancellation removes a hole.
            // Each distinct root contributes its full Laurent residue once.
            algebra::polynomial_detail::Coefficients divisors{polynomial.one()};
            for (const auto &hole : projection.holes())
                divisors = polynomial.convolution(divisors, hole);
            const auto roots = polynomial.roots(std::move(divisors), solve::RootDomain::Complex);
            work.premises(polynomial.premises());
            auto sum = take(integer(0, context));
            for (const auto &root : roots) {
                const auto order = work.radial_order(root.value, center, radius);
                if (!order) return std::nullopt;
                if (!*order) throw Failure{ErrorCode::Domain, "integrand is undefined on the circle"};
                if (*order > 0) continue;
                const auto term = take(residue(value, variable, root.value, context));
                if (!term) return std::nullopt;
                work.premises(term->conditions());
                sum = take(add(sum, term->expression(), context));
            }
            return work.contour(sum);
        } catch (const algebra::polynomial_detail::Unsupported &) {
            return std::nullopt;
        }
    });
}

Outcome<semantics::Proof> is_analytic(Expression value, Expression variable, Context &context) {
    return run<semantics::Proof>(context, [&](Analysis &work) {
        work.input(value);
        work.variable(variable);
        // A real assumption on the named symbol must not change this question
        // into real differentiability. The local variable is complex here.
        detail::AssumptionScope complex_scope(context, variable, BindingDomain::Complex);
        work.premise(value, Property::Finite);
        if (!work.depends(value, variable)) return work.proof(Verdict::Proven);
        if (work.rounded(value)) return work.proof(Verdict::Undetermined);
        // Meromorphic functions need no closed-form derivative, and removable
        // quotients in derivatives of Si, K and E impose no extra exclusions.
        Analysis composition(context);
        composition.premises(work.conditions());
        try {
            if (composition.analytic_composition(value, variable)) return composition.proof(Verdict::Proven);
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
        detail::AssumptionScope scope(context, work.conditions());
        auto derivative = detail::differentiate_with_conditions(value, variable, context);
        if (derivative && derivative.value().kind() != ResultKind::Unevaluated) {
            work.premises(derivative.value().conditions());
            return work.proof(Verdict::Proven);
        }
        if (!derivative && derivative.error().code != ErrorCode::Domain) throw derivative.error();
        // Failure to differentiate a subexpression does not disprove
        // holomorphy: its antiholomorphic part may cancel in the full graph.
        try {
            return work.proof(work.wirtinger(value, variable));
        } catch (const Unresolved &) {
            return work.proof(Verdict::Undetermined);
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
            return work.proof(Verdict::Undetermined);
        }
    });
}

} // namespace lmcas::analysis
