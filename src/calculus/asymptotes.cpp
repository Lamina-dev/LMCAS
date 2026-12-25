#include <lmcas/calculus.hpp>

#include "algebra/rational_projection.hpp"

namespace lmcas::calculus {
namespace {
using algebra::CoefficientDomain;
using algebra::polynomial_detail::RationalProjection;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;

Asymptotes rational_asymptotes(RationalProjection &projection,
    algebra::polynomial_detail::Fraction fraction) {
    auto &work = projection.work();
    Asymptotes result;
    auto divided = work.division(std::move(fraction.numerator), fraction.denominator, false, CoefficientDomain::Rational);
    if (!divided.remainder.empty() && fraction.denominator.size() > 1) {
        auto common = work.gcd(std::move(divided.remainder), work.copy(fraction.denominator), CoefficientDomain::Rational);
        auto denominator = work.division(std::move(fraction.denominator), common, false, CoefficientDomain::Rational).quotient;
        auto roots = work.roots(std::move(denominator), solve::RootDomain::Real);
        result.vertical.reserve(roots.size());
        for (auto &root : roots) {
            work.step();
            result.vertical.push_back(std::move(root.value));
        }
    }
    // The proper remainder tends to zero on both tails, regardless of holes.
    if (divided.quotient.empty()) result.horizontal.push_back(work.zero());
    else if (divided.quotient.size() == 1) result.horizontal.push_back(std::move(divided.quotient.front()));
    else if (divided.quotient.size() == 2)
        result.oblique.push_back({std::move(divided.quotient[1]), std::move(divided.quotient[0])});
    result.conditions = work.conditions();
    return result;
}

bool proven(const Expression &value, Property property, Context &context) {
    return take(semantics::query(value, property, context)).verdict() == Verdict::Proven;
}

bool finite_zeros(const Expression &value, const Expression &variable,
                  std::vector<Expression> &points, detail::Execution &execution) {
    auto &context = execution.context();
    RationalProjection projection(variable, context);
    auto &work = projection.work();
    std::optional<algebra::polynomial_detail::Fraction> fraction;
    try { fraction = projection.input(value); }
    catch (const Unsupported &) { return false; }
    if (fraction->numerator.empty() || !work.premises().empty()) return false;
    for (auto &root : work.roots(std::move(fraction->numerator), solve::RootDomain::Real)) {
        bool duplicate = false;
        for (const auto &point : points) {
            take(execution.step());
            if (take(numeric_equal(point, root.value, context))) { duplicate = true; break; }
        }
        if (!duplicate) {
            work.storage(work.sum(points.size(), 1));
            points.push_back(std::move(root.value));
        }
    }
    return true;
}

/* The bound coordinate ranges over the real line outside the finite candidate
 * set. Each child supplies its own domain and continuity proof. */
bool continuous_except(const Expression &value, const Expression &variable,
                       std::vector<Expression> &points, detail::Execution &execution) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (value.precision()) return false;
    auto &context = execution.context();
    switch (value.kind()) {
    case Kind::Number:
    case Kind::Symbol:
    case Kind::AlgebraicRoot: return proven(value, Property::Real, context);
    case Kind::Negate:
    case Kind::Add:
    case Kind::Subtract:
    case Kind::Multiply:
    case Kind::Divide:
    case Kind::Power:
    case Kind::Call: break;
    default: return false;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!continuous_except(take(value.child(i)), variable, points, execution)) return false;
    switch (value.kind()) {
    case Kind::Divide: {
        const auto denominator = take(value.child(1));
        const auto nonzero = take(semantics::query(denominator, Property::Nonzero, context)).verdict();
        if (nonzero == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "zero function divisor"};
        return nonzero == Verdict::Proven || finite_zeros(denominator, variable, points, execution);
    }
    case Kind::Power: {
        const auto base = take(value.child(0)), exponent = take(value.child(1));
        if (proven(base, Property::Positive, context)) return true;
        if (proven(exponent, Property::Positive, context) &&
            (proven(exponent, Property::Integer, context) || proven(base, Property::Nonnegative, context))) return true;
        return proven(exponent, Property::Integer, context) &&
            (proven(base, Property::Nonzero, context) || finite_zeros(base, variable, points, execution));
    }
    case Kind::Call:
        if (!value.function()) return false;
        switch (*value.function()) {
        case Function::RealPart:
        case Function::ImagPart:
        case Function::Conjugate: return true;
        case Function::Arg: {
            const auto argument = take(value.child(0));
            return proven(argument, Property::PrincipalLogInterior, context) ||
                (proven(argument, Property::Real, context) &&
                    (proven(argument, Property::Nonzero, context) || finite_zeros(argument, variable, points, execution)));
        }
        case Function::Sin:
        case Function::Cos:
        case Function::Exp:
        case Function::Atan:
        case Function::Expm1:
        case Function::Sinh:
        case Function::Cosh:
        case Function::Tanh:
        case Function::Asinh:
        case Function::Erf:
        case Function::Erfc:
        case Function::Si:
        case Function::Max:
        case Function::Min:
        case Function::Abs: return true;
        case Function::Asin:
        case Function::Acos: return proven(value, Property::Real, context);
        case Function::Tan:
        case Function::Cot:
        case Function::Sec:
        case Function::Csc: {
            const auto target = *value.function();
            const auto denominator = take(apply(target == Function::Cot || target == Function::Csc ?
                Function::Sin : Function::Cos, take(value.child(0)), context));
            return proven(denominator, Property::Nonzero, context) ||
                finite_zeros(denominator, variable, points, execution);
        }
        case Function::Acosh: {
            const auto margin = take(subtract(take(value.child(0)), take(integer(1, context)), context));
            return proven(margin, Property::Nonnegative, context);
        }
        case Function::Atanh: {
            const auto argument = take(value.child(0)), one = take(integer(1, context));
            return proven(take(add(one, argument, context)), Property::Positive, context) &&
                proven(take(subtract(one, argument, context)), Property::Positive, context);
        }
        case Function::Log1p: {
            const auto argument = take(add(take(integer(1, context)), take(value.child(0)), context));
            return proven(argument, Property::Positive, context) ||
                (proven(argument, Property::Nonnegative, context) && finite_zeros(argument, variable, points, execution));
        }
        case Function::Sqrt: return proven(take(value.child(0)), Property::Nonnegative, context);
        case Function::Ln:
        case Function::Log10: {
            const auto argument = take(value.child(0));
            return proven(argument, Property::Positive, context) ||
                (proven(argument, Property::Nonnegative, context) && finite_zeros(argument, variable, points, execution));
        }
        case Function::Gamma:
        case Function::LogGamma:
        case Function::Digamma:
        case Function::E1:
        case Function::Ci: return proven(take(value.child(0)), Property::Positive, context);
        case Function::Ei:
        case Function::Sign: {
            const auto argument = take(value.child(0));
            return proven(argument, Property::Nonzero, context) || finite_zeros(argument, variable, points, execution);
        }
        case Function::Li: {
            const auto argument = take(value.child(0));
            return proven(argument, Property::Positive, context) &&
                proven(take(subtract(argument, take(integer(1, context)), context)), Property::Nonzero, context);
        }
        case Function::LambertW: return proven(take(value.child(0)), Property::Nonnegative, context);
        case Function::BesselJ: {
            const auto order = take(value.child(0));
            return !take(detail::occurs_free(order, variable, execution)) && proven(order, Property::Integer, context);
        }
        case Function::Beta:
            return proven(take(value.child(0)), Property::Positive, context) &&
                proven(take(value.child(1)), Property::Positive, context);
        case Function::Log: {
            const auto base = take(value.child(1));
            return proven(take(value.child(0)), Property::Positive, context) &&
                proven(base, Property::Positive, context) &&
                proven(take(subtract(base, take(integer(1, context)), context)), Property::Nonzero, context);
        }
        case Function::Atan2:
            return proven(take(value.child(0)), Property::Nonzero, context) ||
                proven(take(value.child(1)), Property::Positive, context);
        case Function::Zeta:
            return proven(take(subtract(take(value.child(0)), take(integer(1, context)), context)),
                Property::Nonzero, context);
        case Function::EllipticE:
        case Function::EllipticK:
        case Function::EllipticF:
        case Function::EllipticEIncomplete:
        case Function::EllipticPi: return proven(value, Property::Real, context);
        case Function::JacobiP:
        case Function::LambertWMinusOne:
        case Function::Remainder:
        case Function::RootOf:
        case Function::Factorial:
        case Function::Binomial:
        case Function::Rising:
        case Function::Falling:
        case Function::Floor:
        case Function::Ceil:
        case Function::Round: return false;
        }
        return false;
    default: return true;
    }
}

const Expression *known(const LimitResult &result) {
    const auto *value = std::get_if<semantics::Result>(&result);
    return value && value->kind() == semantics::ResultKind::Value && value->conditions().empty() ?
        &value->expression() : nullptr;
}
bool infinite(const LimitResult &result) {
    const auto *value = known(result);
    return value && value->number_properties() && !value->number_properties()->finite;
}
bool divergent(const LimitResult &result) {
    return std::holds_alternative<LimitDoesNotExist>(result) || infinite(result);
}
bool equal(const Expression &left, const Expression &right, Context &context) {
    const auto difference = take(subtract(left, right, context));
    const auto proof = take(semantics::query(difference, Property::Nonzero, context)).verdict();
    if (proof == Verdict::Undetermined) throw Unsupported{};
    return proof == Verdict::Disproven;
}

void tail(const Expression &value, const Expression &variable, InfinitySign sign,
          Asymptotes &result, Context &context) {
    const auto point = take(infinity(sign, context));
    const auto at_infinity = [&](Expression expression) {
        return take(calculus::limit(take(lmcas::limit(std::move(expression),
            {variable, point, BindingDomain::Real, LimitDirection::Both}, context)), context));
    };
    const auto height = at_infinity(value);
    if (const auto *finite = known(height); finite && proven(*finite, Property::Real, context)) {
        for (const auto &old : result.horizontal) if (equal(old, *finite, context)) return;
        result.horizontal.push_back(*finite);
        return;
    }
    if (std::holds_alternative<LimitDoesNotExist>(height)) return;
    if (!divergent(height)) throw Unsupported{};
    const auto slope = at_infinity(take(divide(value, variable, context)));
    if (divergent(slope)) return;
    const auto *m = known(slope);
    if (!m || !proven(*m, Property::Real, context)) throw Unsupported{};
    const auto nonzero = take(semantics::query(*m, Property::Nonzero, context)).verdict();
    if (nonzero == Verdict::Disproven) return;
    if (nonzero != Verdict::Proven) throw Unsupported{};
    const auto intercept = at_infinity(take(subtract(value, take(multiply(*m, variable, context)), context)));
    if (divergent(intercept)) return;
    const auto *b = known(intercept);
    if (!b || !proven(*b, Property::Real, context)) throw Unsupported{};
    for (const auto &old : result.oblique)
        if (equal(old.slope, *m, context) && equal(old.intercept, *b, context)) return;
    result.oblique.push_back({*m, *b});
}
} // namespace

Outcome<std::optional<Asymptotes>> asymptotes(Expression value, Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<Asymptotes>([&] {
        RationalProjection projection(variable, context);
        auto &work = projection.work();
        detail::Execution execution(context);
        take(detail::measure(value, execution));
        if (!value.shape()) throw Unsupported{};
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "asymptotes requires a scalar expression"};
        std::optional<algebra::polynomial_detail::Fraction> fraction;
        try { fraction = projection.input(value); }
        catch (const Unsupported &) {}
        Asymptotes result;
        if (fraction) result = rational_asymptotes(projection, std::move(*fraction));
        else if (!take(detail::occurs_free(value, variable, execution))) {
            detail::AssumptionScope scope(context, variable, BindingDomain::Real);
            if (!proven(value, Property::Real, context)) throw Unsupported{};
            result.horizontal.push_back(value);
        } else {
            std::vector<Expression> candidates;
            {
                detail::AssumptionScope scope(context, variable, BindingDomain::Real);
                if (!continuous_except(value, variable, candidates, execution)) throw Unsupported{};
            }
            for (const auto &point : candidates) {
                const auto side = [&](LimitDirection direction) {
                    return take(calculus::limit(take(lmcas::limit(value,
                        {variable, point, BindingDomain::Real, direction}, context)), context));
                };
                const auto below = side(LimitDirection::FromBelow);
                const auto above = side(LimitDirection::FromAbove);
                if (infinite(below) || infinite(above)) result.vertical.push_back(point);
                else {
                    for (const auto *answer : {&below, &above}) {
                        if (std::holds_alternative<LimitDoesNotExist>(*answer)) continue;
                        const auto *finite = known(*answer);
                        if (!finite || !proven(*finite, Property::Real, context)) throw Unsupported{};
                    }
                }
            }
            tail(value, variable, InfinitySign::Positive, result, context);
            tail(value, variable, InfinitySign::Negative, result, context);
        }
        work.storage(work.sum(work.sum(result.vertical.size(), result.horizontal.size()),
            work.product(result.oblique.size(), 2)));
        for (const auto &point : result.vertical) work.measure_output(point);
        for (const auto &height : result.horizontal) work.measure_output(height);
        for (const auto &line : result.oblique) {
            work.measure_output(line.slope);
            work.measure_output(line.intercept);
        }
        return result;
    });
}
} // namespace lmcas::calculus
