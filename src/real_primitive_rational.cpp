#include "real_primitive.hpp"
#include "rational_projection.hpp"
#include "semantics_internal.hpp"
#include "profile.hpp"

#include <lmcas/algebraization.hpp>
#include <lmcas/factorization.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/multivariate_factor.hpp>
#include <lmcas/relations.hpp>

#include <numeric>

namespace lmcas::calculus::primitive_detail {
namespace {
using Kind = ExpressionKind;
using semantics::Property;
using algebra::CoefficientDomain;
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::RationalProjection;

Expression count(RealPrimitiveWork &work, std::size_t value) {
    return take(numbers::from_unsigned(value, work.context()));
}

bool known(RealPrimitiveWork &work, const Expression &value, Property property) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    const auto proof = take(semantics::query(value, property, work.context()));
    return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
}

std::optional<int> real_sign(RealPrimitiveWork &work, const Expression &value) {
    if (const auto properties = value.number_properties())
        return properties->zero ? 0 : properties->signbit ? -1 : 1;
    if (known(work, value, Property::Zero) || work.is_zero(value)) return 0;
    const auto nonnegative = [&](const Expression &coefficient) {
        detail::AssumptionScope scope(work.context(), work.conditions());
        const auto proof = take(semantics::query(coefficient, Property::Nonnegative, work.context()));
        return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
    };
    const int sign = nonnegative(value) ? 1 : nonnegative(work.negative(value)) ? -1 : 0;
    if (!sign) return std::nullopt;
    work.require(value, Property::Nonzero);
    return sign;
}

bool known(RealPrimitiveWork &work, const semantics::Condition &condition) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    const auto proof = take(semantics::query(condition, work.context()));
    return proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty();
}

bool feasible(RealPrimitiveWork &work) {
    try {
        detail::AssumptionScope scope(work.context(), work.conditions());
        semantics::detail::ScopedFacts facts(work.context());
        return true;
    } catch (const Failure &failure) {
        if (failure.code == ErrorCode::ConflictingRules) return false;
        throw;
    }
}

std::optional<numbers::RationalParts> root_power(RealPrimitiveWork &work, const Expression &value) {
    if (value.function() == Function::Sqrt || value.function() == Function::Abs)
        return numbers::RationalParts{work.one(), count(work, 2)};
    if (value.kind() != Kind::Power) return std::nullopt;
    const auto exponent = take(value.child(1));
    const auto properties = exponent.number_properties();
    if (!properties || !properties->finite || properties->integer || exponent.precision()) return std::nullopt;
    return take(numbers::rational_parts(exponent, work.context()));
}

Expression root_base(RealPrimitiveWork &work, const Expression &value) {
    const auto argument = take(value.child(0));
    return value.function() == Function::Abs ?
        work.arithmetic(Kind::Power, argument, count(work, 2)) : argument;
}

std::vector<Expression> root_bases(RealPrimitiveWork &work, const Expression &value) {
    std::vector<Expression> result;
    const auto add_base = [&](Expression base) {
        for (const auto &old : result)
            if (same_structure(old, base) || work.equal(old, base)) return;
        take(work.execution().terms(result.size() + 1));
        result.push_back(std::move(base));
    };
    const auto visit = [&](const auto &self, const Expression &source) -> void {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (source.binding_scope() || source.precision()) return;
        if (root_power(work, source)) {
            add_base(root_base(work, source));
            if (source.function() == Function::Abs) add_base(source);
        }
        for (std::size_t i = 0; i < source.child_count(); ++i) self(self, take(source.child(i)));
    };
    visit(visit, value);
    return result;
}

template<class Replace>
Expression coordinate_replace(RealPrimitiveWork &work, const Expression &value, const Replace &replace,
    Expression (*normalize_argument)(RealPrimitiveWork &, Expression) = nullptr) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (auto replacement = replace(value)) return *replacement;
    if (value.binding_scope() || !value.child_count() || value.precision()) return value;
    std::vector<Expression> children;
    for (std::size_t i = 0; i < value.child_count(); ++i) {
        const auto original = take(value.child(i));
        auto child = coordinate_replace(work, original, replace, normalize_argument);
        if (normalize_argument && value.function() && !same_structure(original, child))
            child = normalize_argument(work, std::move(child));
        if (children.empty() && !same_structure(original, child)) {
            take(work.execution().terms(value.child_count()));
            children.reserve(value.child_count());
            for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
            children.push_back(std::move(child));
        } else if (!children.empty()) children.push_back(std::move(child));
    }
    return children.empty() ? value :
        take(detail::rebuild_structure(value, detail::Children(std::move(children)), work.execution()));
}

Expression root_replace(RealPrimitiveWork &work, const Expression &value,
    const Expression &base, const Expression &root, const Expression &index) {
    return coordinate_replace(work, value, [&](const Expression &source) -> std::optional<Expression> {
        const auto exponent = root_power(work, source);
        if (!exponent) return std::nullopt;
        const auto argument = root_base(work, source);
        if (!same_structure(argument, base) && !work.equal(argument, base)) return std::nullopt;
        const auto scaled = work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Multiply, index, exponent->numerator), exponent->denominator);
        if (!scaled.number_properties() || !scaled.number_properties()->integer) throw Unsupported{};
        return work.arithmetic(Kind::Power, root, scaled);
    });
}

bool progressed(const PrimitiveParts &parts) {
    const auto primitive = parts.primitive.number_properties();
    return !primitive || !primitive->zero;
}

Expression primitive_sum(RealPrimitiveWork &work, const Expression &left, const Expression &right) {
    if (const auto properties = left.number_properties(); properties && properties->zero) return right;
    if (const auto properties = right.number_properties(); properties && properties->zero) return left;
    return take(detail::make_compound(Kind::Add, {left, right}, 0, 0, 0, work.execution()));
}

Expression anchor_primitive(RealPrimitiveWork &work, const Expression &primitive,
    const Expression &source, const Expression &variable, const Expression &point) {
    RealPrimitiveWork trial(work.context(), &work);
    try {
        const auto value = trial.substitute(source, variable, point);
        if (!known(trial, value, Property::Defined) || !known(trial, value, Property::Finite)) return primitive;
        const auto anchor = trial.substitute(primitive, variable, point);
        if (!known(trial, anchor, Property::Defined) || !known(trial, anchor, Property::Finite)) return primitive;
        return work.arithmetic(Kind::Subtract, primitive, anchor);
    } catch (const Failure &failure) {
        if (failure.code != ErrorCode::Domain) throw;
        return primitive;
    }
}

Expression predicate(RealPrimitiveWork &work, const semantics::Condition &condition) {
    RelationOp operation;
    switch (condition.property) {
    case Property::Zero: operation = condition.truth ? RelationOp::Equal : RelationOp::NotEqual; break;
    case Property::Nonzero: operation = condition.truth ? RelationOp::NotEqual : RelationOp::Equal; break;
    case Property::Positive: operation = condition.truth ? RelationOp::Greater : RelationOp::LessEqual; break;
    case Property::Nonnegative: operation = condition.truth ? RelationOp::GreaterEqual : RelationOp::Less; break;
    default: throw Unsupported{};
    }
    if ((operation == RelationOp::Equal || operation == RelationOp::NotEqual) &&
        condition.subject.kind() == Kind::Power) {
        const auto exponent = take(condition.subject.child(1));
        const auto properties = exponent.number_properties();
        if (properties && properties->integer && !properties->zero && !properties->signbit)
            return predicate(work, {take(condition.subject.child(0)), condition.property, condition.truth});
    }
    if (operation == RelationOp::Equal || operation == RelationOp::NotEqual) {
        std::vector<Expression> symbols;
        const auto collect = [&](const auto &self, const Expression &value) -> void {
            detail::Recursion recursion(work.execution());
            if (!recursion) throw recursion.error();
            work.step();
            if (value.binding_scope() || value.precision()) return;
            if (value.kind() == Kind::Symbol) {
                for (const auto &old : symbols) if (same_structure(old, value)) return;
                take(work.execution().terms(symbols.size() + 1));
                symbols.push_back(value);
                return;
            }
            for (std::size_t i = 0; i < value.child_count(); ++i) self(self, take(value.child(i)));
        };
        collect(collect, condition.subject);
        for (const auto &symbol : symbols) {
            PolynomialWork polynomial(symbol, CoefficientDomain::Symbolic, work.context());
            try {
                const auto coefficients = polynomial.input(condition.subject);
                if (coefficients.size() != 2 || !known(work, coefficients[1], Property::Nonzero)) continue;
                const auto point = work.arithmetic(Kind::Divide, work.negative(coefficients[0]), coefficients[1]);
                return take(relations::relation(operation, symbol, point, work.context()));
            } catch (const Unsupported &) {}
        }
    }
    return take(relations::relation(operation, condition.subject, work.zero(), work.context()));
}

Expression polynomial_primitive(RealPrimitiveWork &work, PolynomialWork &polynomial,
    const Coefficients &values) {
    auto integrated = polynomial.blank(polynomial.sum(values.size(), 1));
    for (std::size_t i = 0; i < values.size(); ++i) {
        work.step();
        integrated[i + 1] = work.arithmetic(Kind::Divide, values[i], count(work, i + 1));
    }
    return polynomial.output(integrated);
}

Expression quadratic_reciprocal(RealPrimitiveWork &work, const Coefficients &factor,
    const Expression &q, const Expression &x, std::size_t multiplicity,
    std::optional<std::pair<std::size_t, Expression>> &previous_integral) {
    const auto two = count(work, 2), four = count(work, 4);
    const auto shifted = work.arithmetic(Kind::Add,
        work.arithmetic(Kind::Multiply, two, x), factor[1]);
    const auto discriminant = work.arithmetic(Kind::Subtract,
        work.arithmetic(Kind::Multiply, four, factor[0]),
        work.arithmetic(Kind::Multiply, factor[1], factor[1]));
    const auto reduced = [&] {
        detail::AssumptionScope scope(work.context(), work.conditions());
        return take(algebra::cancel(discriminant, work.context()));
    }();
    for (const auto &condition : reduced.conditions()) work.append(condition);
    const auto delta = work.normal(reduced.expression());
    const auto known_sign = real_sign(work, delta);
    if (!known_sign) {
        std::vector<PiecewiseBranch> branches;
        std::size_t branch = 0;
        for (const int sign : {1, -1, 0}) {
            RealPrimitiveWork trial(work.context(), &work);
            const semantics::Condition condition{sign < 0 ? trial.expanded(trial.negative(delta)) : delta,
                sign ? Property::Positive : Property::Zero};
            trial.append(condition);
            if (!feasible(trial)) continue;
            detail::AssumptionScope scope(work.context(), trial.conditions());
            std::optional<std::pair<std::size_t, Expression>> previous;
            if (previous_integral && previous_integral->second.kind() == Kind::Piecewise)
                previous = std::make_pair(previous_integral->first,
                    take(previous_integral->second.child(2 * branch)));
            branches.push_back({quadratic_reciprocal(trial, factor, q, x, multiplicity, previous),
                predicate(work, condition)});
            ++branch;
        }
        auto integral = take(piecewise(std::move(branches), std::nullopt, work.context()));
        previous_integral = std::make_pair(multiplicity, integral);
        return integral;
    }
    const int sign = *known_sign;
    if (!sign) {
        const auto y = work.arithmetic(Kind::Divide, shifted, two);
        const auto degree = work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Multiply, two, count(work, multiplicity)), work.one());
        return work.negative(work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Power, y, work.negative(degree)), degree));
    }
    auto integral = previous_integral ? previous_integral->second : [&] {
        auto root = work.function(Function::Sqrt,
            sign > 0 ? delta : work.expanded(work.negative(delta)));
        if (sign < 0) {
            // The logarithmic formula is even in its root, so signed factors preserve its value.
            const auto signed_factor = [&](const auto &self, const Expression &value) -> Expression {
                detail::Recursion recursion(work.execution());
                if (!recursion) throw recursion.error();
                work.step();
                if (value.function() == Function::Abs) {
                    const auto argument = take(value.child(0));
                    if (known(work, argument, Property::Real)) return argument;
                } else if (value.function() == Function::Sqrt) {
                    const auto argument = take(value.child(0));
                    if (argument.kind() == Kind::Power) {
                        const auto exponent = take(argument.child(1));
                        const auto *number = detail::number(exponent);
                        if (number && number->is_integer() && number->is_finite() &&
                            !number->is_approximate() && !number->is_negative() && !number->is_zero()) {
                            auto halves = take(detail::Number::integer_divmod(*number,
                                take(detail::Number::integer(2, work.execution())), work.execution()));
                            if (halves[1].is_zero()) {
                                const auto half = take(detail::make_number(std::move(halves[0]), work.execution()));
                                const auto power = work.arithmetic(Kind::Power, take(argument.child(0)), half);
                                if (known(work, power, Property::Real)) return power;
                            }
                        }
                    }
                }
                if (value.kind() == Kind::Multiply) {
                    const auto left = take(value.child(0)), right = take(value.child(1));
                    const auto a = self(self, left), b = self(self, right);
                    if (!same_structure(a, left) || !same_structure(b, right))
                        return work.arithmetic(Kind::Multiply, a, b);
                } else if (value.kind() == Kind::Power) {
                    const auto exponent = take(value.child(1));
                    const auto properties = exponent.number_properties();
                    if (properties && properties->finite && properties->integer && !exponent.precision()) {
                        const auto base = take(value.child(0)), factor = self(self, base);
                        if (!same_structure(base, factor))
                            return work.arithmetic(Kind::Power, factor, exponent);
                    }
                }
                return value;
            };
            root = signed_factor(signed_factor, root);
        }
        return sign > 0 ?
            work.arithmetic(Kind::Divide, work.arithmetic(Kind::Multiply, two,
                work.function(Function::Atan, work.arithmetic(Kind::Divide, shifted, root))), root) :
            work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract,
                work.logarithm(work.arithmetic(Kind::Subtract, shifted, root)),
                work.logarithm(work.arithmetic(Kind::Add, shifted, root))), root);
    }();
    // Reduction of q^-n, q=x^2+b*x+c; delta=4*c-b^2. The degree and
    // coefficient allocations were already charged by polynomial projection.
    for (std::size_t n = previous_integral ? previous_integral->first + 1 : 2; n <= multiplicity; ++n) {
        work.step();
        const auto previous = count(work, n - 1);
        const auto divisor = work.arithmetic(Kind::Multiply, previous, delta);
        const auto rational = work.arithmetic(Kind::Divide, shifted,
            work.arithmetic(Kind::Multiply, divisor,
                work.arithmetic(Kind::Power, q, previous)));
        const auto coefficient = work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Multiply, two,
                work.arithmetic(Kind::Subtract,
                    work.arithmetic(Kind::Multiply, two, previous), work.one())), divisor);
        integral = work.arithmetic(Kind::Add, rational,
            work.arithmetic(Kind::Multiply, coefficient, integral));
    }
    previous_integral = std::make_pair(multiplicity, integral);
    return integral;
}

PrimitiveParts fraction_primitive(RealPrimitiveWork &work,
    const Coefficients &numerator, const Coefficients &factor,
    const Expression &q, const Expression &x, std::size_t multiplicity,
    std::optional<std::pair<std::size_t, Expression>> &previous_integral) {
    if (numerator.empty()) return {work.zero(), work.zero()};
    work.require(q, Property::Nonzero);
    if (factor.size() == 2) {
        const auto integral = multiplicity == 1 ? work.logarithm(q) :
            work.arithmetic(Kind::Divide,
                work.arithmetic(Kind::Power, q, work.negative(count(work, multiplicity - 1))),
                work.negative(count(work, multiplicity - 1)));
        return {work.arithmetic(Kind::Multiply, numerator[0], integral), work.zero()};
    }
    const auto half = work.arithmetic(Kind::Divide,
        numerator.size() > 1 ? numerator[1] : work.zero(), count(work, 2));
    const auto residual = work.arithmetic(Kind::Subtract, numerator[0],
        work.arithmetic(Kind::Multiply, half, factor[1]));
    auto integral = work.zero();
    if (!work.is_zero(half)) {
        const auto term = multiplicity == 1 ? work.logarithm(q) :
            work.arithmetic(Kind::Divide,
                work.arithmetic(Kind::Power, q, work.negative(count(work, multiplicity - 1))),
                work.negative(count(work, multiplicity - 1)));
        integral = work.arithmetic(Kind::Multiply, half, term);
    }
    auto remainder = work.zero();
    if (!work.is_zero(residual)) {
        try {
            const auto reciprocal = quadratic_reciprocal(work, factor, q, x, multiplicity, previous_integral);
            const auto term = take(detail::make_compound(Kind::Multiply,
                {residual, reciprocal}, 0, 0, 0, work.execution()));
            integral = primitive_sum(work, integral, term);
        } catch (const Unsupported &) {
            remainder = work.arithmetic(Kind::Divide, residual,
                work.arithmetic(Kind::Power, q, count(work, multiplicity)));
        }
    }
    return {std::move(integral), std::move(remainder)};
}

std::vector<Expression> denominator_hints(RealPrimitiveWork &work,
    const Expression &value, const Expression &x) {
    std::vector<Expression> hints;
    const auto visit = [&](const auto &self, const Expression &source, bool denominator) -> void {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        if (source.binding_scope() || source.precision() || !work.depends(source, x)) return;
        if (source.kind() == Kind::Divide) {
            self(self, take(source.child(0)), denominator);
            self(self, take(source.child(1)), !denominator);
        } else if (source.kind() == Kind::Multiply || source.kind() == Kind::NaryMultiply) {
            for (std::size_t i = 0; i < source.child_count(); ++i)
                self(self, take(source.child(i)), denominator);
        } else if (source.kind() == Kind::Power) {
            const auto exponent = take(source.child(1));
            const auto properties = exponent.number_properties();
            if (properties && properties->integer)
                self(self, take(source.child(0)), properties->signbit ? !denominator : denominator);
        } else if (denominator) {
            for (const auto &old : hints) if (same_structure(old, source)) return;
            take(work.execution().terms(hints.size() + 1));
            hints.push_back(source);
        }
    };
    visit(visit, value, false);
    return hints;
}

Coefficients inverse_modulo(PolynomialWork &polynomial, Coefficients value,
    const Coefficients &modulus, CoefficientDomain domain) {
    auto left = polynomial.copy(modulus);
    auto right = polynomial.division(std::move(value), modulus, false, domain).remainder;
    Coefficients a, b{polynomial.one()};
    while (!right.empty()) {
        auto divided = polynomial.division(std::move(left), right, false, domain);
        left = std::move(right);
        right = std::move(divided.remainder);
        auto next = polynomial.combined(std::move(a),
            polynomial.convolution(divided.quotient, b), true);
        a = std::move(b);
        b = polynomial.division(std::move(next), modulus, false, domain).remainder;
    }
    if (left.size() != 1) throw Unsupported{};
    return polynomial.scale_divide(std::move(a), left.front(), domain);
}

PrimitiveParts rational_block(RealPrimitiveWork &work, PolynomialWork &polynomial,
    Coefficients numerator, const Coefficients &factor, const Expression &x,
    std::size_t multiplicity,
    std::optional<std::pair<std::size_t, Expression>> &previous_integral) {
    const auto q = polynomial.output(factor);
    if (factor.size() <= 3)
        return fraction_primitive(work, numerator, factor, q, x, multiplicity, previous_integral);
    auto integral = work.zero();
    const auto derivative = polynomial.differentiated(factor);
    if (numerator.size() == derivative.size()) {
        const auto scale = work.arithmetic(Kind::Divide, numerator.back(), derivative.back());
        auto scaled = polynomial.copy(derivative);
        for (auto &coefficient : scaled)
            coefficient = work.arithmetic(Kind::Multiply, coefficient, scale);
        numerator = polynomial.combined(std::move(numerator), scaled, true);
        const auto term = multiplicity == 1 ? work.logarithm(q) :
            work.arithmetic(Kind::Divide,
                work.arithmetic(Kind::Power, q, work.negative(count(work, multiplicity - 1))),
                work.negative(count(work, multiplicity - 1)));
        integral = work.arithmetic(Kind::Multiply, scale, term);
    }
    auto remainder = numerator.empty() ? work.zero() :
        work.arithmetic(Kind::Divide, polynomial.output(numerator),
            work.arithmetic(Kind::Power, q, count(work, multiplicity)));
    return {std::move(integral), std::move(remainder)};
}

std::optional<Expression> reciprocal_quartic(RealPrimitiveWork &work,
    const Coefficients &numerator, const Coefficients &denominator, const Expression &x) {
    if (denominator.size() != 5 || numerator.size() > 3 ||
        (numerator.size() > 1 && !work.is_zero(numerator[1]))) return std::nullopt;
    const auto sign = real_sign(work, denominator[0]);
    if (!sign || *sign <= 0) return std::nullopt;
    auto c = work.function(Function::Sqrt, denominator[0]);
    if (c.function() == Function::Abs) {
        const auto factor = take(c.child(0));
        if (known(work, factor, Property::Real)) {
            const auto side = real_sign(work, factor);
            if (!side) {
                std::vector<PiecewiseBranch> branches;
                for (const int direction : {1, -1}) {
                    RealPrimitiveWork trial(work.context(), &work);
                    const semantics::Condition guard{direction > 0 ? factor : trial.negative(factor),
                        Property::Positive};
                    trial.append(guard);
                    if (!feasible(trial)) continue;
                    auto selected = [&] {
                        detail::AssumptionScope scope(work.context(), trial.conditions());
                        return reciprocal_quartic(trial, numerator, denominator, x);
                    }();
                    if (!selected) return std::nullopt;
                    const auto test = predicate(work, guard);
                    for (const auto &condition : trial.conditions()) work.append_guarded(condition, test);
                    branches.push_back({std::move(*selected), test});
                }
                return take(piecewise(std::move(branches), std::nullopt, work.context()));
            }
            c = *side < 0 ? work.negative(factor) : factor;
        }
    }
    const auto p0 = numerator.empty() ? work.zero() : numerator[0];
    const auto p2 = numerator.size() < 3 ? work.zero() : numerator[2];
    const bool even = work.is_zero(denominator[1]) && work.is_zero(denominator[3]);
    // A shifted reciprocal coordinate integrates numerators proportional to x^2-c.
    if (!even &&
        (!work.is_zero(work.arithmetic(Kind::Subtract, denominator[1],
            work.arithmetic(Kind::Multiply, c, denominator[3]))) ||
         !work.is_zero(work.arithmetic(Kind::Add, p2, work.arithmetic(Kind::Divide, p0, c)))))
        return std::nullopt;
    const auto shift = even ? work.zero() :
        work.arithmetic(Kind::Divide, denominator[3], count(work, 2));
    // Repeated quadratics use the lower-degree partial-fraction recurrence.
    auto repeated = work.arithmetic(Kind::Subtract, denominator[2],
        work.arithmetic(Kind::Multiply, count(work, 2), c));
    if (!even)
        repeated = work.arithmetic(Kind::Subtract, repeated, work.arithmetic(Kind::Multiply, shift, shift));
    if (work.is_zero(repeated) || (even && work.is_zero(work.arithmetic(Kind::Add, denominator[2],
            work.arithmetic(Kind::Multiply, count(work, 2), c))))) return std::nullopt;
    const auto square = work.arithmetic(Kind::Power, x, count(work, 2));
    auto result = work.zero();
    for (const int sigma : {-1, 1}) {
        const auto weight = work.arithmetic(Kind::Divide,
            work.arithmetic(sigma < 0 ? Kind::Add : Kind::Subtract,
                p2, work.arithmetic(Kind::Divide, p0, c)), count(work, 2));
        if (work.is_zero(weight)) continue;
        const auto signed_c = sigma > 0 ? c : work.negative(c);
        auto delta = work.arithmetic(Kind::Subtract, denominator[2],
            work.arithmetic(Kind::Multiply, count(work, 2), signed_c));
        if (!even)
            delta = work.arithmetic(Kind::Subtract, delta, work.arithmetic(Kind::Multiply, shift, shift));
        const auto formula = [&](RealPrimitiveWork &trial, int stratum) {
            auto base = trial.arithmetic(Kind::Add, square, signed_c);
            if (!even)
                base = trial.arithmetic(Kind::Add, base, trial.arithmetic(Kind::Multiply, shift, x));
            if (!stratum) return trial.negative(trial.arithmetic(Kind::Divide, x, base));
            const auto root = trial.function(Function::Sqrt, stratum > 0 ? delta : trial.negative(delta));
            if (stratum > 0) {
                const auto angle = take(apply(Function::Atan2, {
                    trial.arithmetic(Kind::Multiply, x, root),
                    sigma > 0 ? base : trial.arithmetic(Kind::Add, c, trial.negative(square))},
                    work.context()));
                return trial.arithmetic(Kind::Divide, sigma > 0 ? trial.negative(angle) : angle, root);
            }
            const auto shifted = trial.arithmetic(Kind::Multiply, root, x);
            return trial.arithmetic(Kind::Divide,
                trial.arithmetic(Kind::Subtract,
                    trial.logarithm(trial.arithmetic(Kind::Subtract, base, shifted)),
                    trial.logarithm(trial.arithmetic(Kind::Add, base, shifted))),
                trial.arithmetic(Kind::Multiply, count(work, 2), root));
        };
        auto primitive = work.zero();
        if (const auto stratum = real_sign(work, delta)) primitive = formula(work, *stratum);
        else {
            std::vector<PiecewiseBranch> branches;
            for (const int stratum : {1, -1, 0}) {
                RealPrimitiveWork trial(work.context(), &work);
                const semantics::Condition guard{stratum < 0 ? trial.negative(delta) : delta,
                    stratum ? Property::Positive : Property::Zero};
                trial.append(guard);
                if (!feasible(trial)) continue;
                detail::AssumptionScope scope(work.context(), trial.conditions());
                branches.push_back({formula(trial, stratum), predicate(work, guard)});
            }
            primitive = take(piecewise(std::move(branches), std::nullopt, work.context()));
        }
        // Structural combination preserves each guarded formula's domain.
        const auto term = take(detail::make_compound(Kind::Multiply,
            {weight, primitive}, 0, 0, 0, work.execution()));
        result = work.is_zero(result) ? term : take(detail::make_compound(Kind::Add,
            {result, term}, 0, 0, 0, work.execution()));
    }
    return result;
}

PrimitiveParts rational_parts(RealPrimitiveWork &work, const Expression &value, const Expression &x,
    CoefficientDomain domain = CoefficientDomain::Rational,
    const std::vector<Expression> &hints = {}, bool require_decay = false) {
    RationalProjection projection(x, work.context(), domain);
    auto fraction = projection.input(value);
    auto &polynomial = projection.work();
    if (fraction.denominator.empty())
        throw Failure{ErrorCode::Domain, "zero primitive denominator"};
    if (fraction.numerator.empty()) {
        for (const auto &condition : polynomial.conditions()) work.append(condition);
        return {work.zero(), work.zero()};
    }
    if (require_decay && fraction.numerator.size() + 1 >= fraction.denominator.size()) throw Unsupported{};
    // Symbolic coefficients reach reciprocal charts before gcd introduces parameter pivots.
    if (domain == CoefficientDomain::Symbolic && fraction.denominator.size() == 5 &&
        fraction.numerator.size() <= 3 && known(work, fraction.denominator.back(), Property::Nonzero)) {
        const auto leading = fraction.denominator.back();
        if (!same_structure(leading, work.one())) {
            fraction.numerator = polynomial.scale_divide(std::move(fraction.numerator), leading, domain);
            fraction.denominator = polynomial.scale_divide(std::move(fraction.denominator), leading, domain);
        }
        RealPrimitiveWork direct(work.context(), &work);
        for (const auto &condition : polynomial.conditions()) direct.append(condition);
        auto primitive = [&] {
            detail::AssumptionScope scope(work.context(), direct.conditions());
            return reciprocal_quartic(direct, fraction.numerator, fraction.denominator, x);
        }();
        if (primitive) {
            for (const auto &condition : direct.conditions()) work.append(condition);
            return {std::move(*primitive), work.zero()};
        }
    }
    std::size_t k = 0;
    for (std::size_t i = 1; i < fraction.denominator.size(); ++i)
        if (!polynomial.is_zero(fraction.denominator[i])) k = std::gcd(k, i);
    for (std::size_t i = 0; i < fraction.numerator.size(); ++i)
        if (!polynomial.is_zero(fraction.numerator[i])) k = std::gcd(k, polynomial.sum(i, 1));
    if (k > 1) {
        for (const auto &condition : polynomial.conditions()) work.append(condition);
        detail::AssumptionScope scope(work.context(), work.conditions());
        const auto t = take(detail::fresh_variable("_primitive_t", {&value, &x}, work.execution()));
        RealPrimitiveWork inner(work.context(), &work);
        inner.variable(t);
        PolynomialWork compressed(t, domain, work.context());
        auto numerator = compressed.blank(fraction.numerator.size() / k);
        auto denominator = compressed.blank(compressed.sum((fraction.denominator.size() - 1) / k, 1));
        for (std::size_t i = 0; i < fraction.numerator.size(); ++i)
            if (!polynomial.is_zero(fraction.numerator[i])) numerator[i / k] = fraction.numerator[i];
        for (std::size_t i = 0; i < fraction.denominator.size(); ++i)
            if (!polynomial.is_zero(fraction.denominator[i])) denominator[i / k] = fraction.denominator[i];
        const auto integrand = inner.arithmetic(Kind::Divide, compressed.output(numerator),
            inner.arithmetic(Kind::Multiply, count(inner, k), compressed.output(denominator)));
        auto parts = rational_parts(inner, integrand, t, domain);
        const auto back = work.arithmetic(Kind::Power, x, count(work, k));
        const auto replacement = take(rule(t, back, work.context()));
        for (const auto &condition : inner.conditions()) {
            auto bound = take(semantics::substitute(condition, replacement, work.context()));
            work.append(bound);
        }
        parts.primitive = work.substitute(parts.primitive, t, back);
        parts.remainder = work.arithmetic(Kind::Multiply,
            work.arithmetic(Kind::Multiply, count(work, k),
                work.arithmetic(Kind::Power, x, count(work, k - 1))),
            work.substitute(parts.remainder, t, back));
        return parts;
    }
    if (fraction.numerator.size() > 1) {
        const auto common = polynomial.gcd(polynomial.copy(fraction.numerator),
            polynomial.copy(fraction.denominator), domain);
        fraction.numerator = polynomial.division(std::move(fraction.numerator), common, false, domain).quotient;
        fraction.denominator = polynomial.division(std::move(fraction.denominator), common, false, domain).quotient;
    }
    const auto leading = fraction.denominator.back();
    fraction.numerator = polynomial.scale_divide(std::move(fraction.numerator), leading, domain);
    fraction.denominator = polynomial.scale_divide(std::move(fraction.denominator), leading, domain);
    auto divided = polynomial.division(std::move(fraction.numerator), fraction.denominator, false, domain);
    PrimitiveParts result{polynomial_primitive(work, polynomial, divided.quotient), work.zero()};
    if (divided.remainder.empty()) {
        for (const auto &condition : polynomial.conditions()) work.append(condition);
        return result;
    }
    const auto denominator = polynomial.output(fraction.denominator);
    // Remove a logarithmic derivative before factorization or partial fractions.
    const auto derivative = polynomial.differentiated(fraction.denominator);
    if (!derivative.empty() && divided.remainder.size() == derivative.size()) {
        const auto scale = work.arithmetic(Kind::Divide, divided.remainder.back(), derivative.back());
        auto scaled = polynomial.copy(derivative);
        for (auto &coefficient : scaled)
            coefficient = work.arithmetic(Kind::Multiply, coefficient, scale);
        divided.remainder = polynomial.combined(std::move(divided.remainder), scaled, true);
        result.primitive = work.arithmetic(Kind::Add, result.primitive,
            work.arithmetic(Kind::Multiply, scale, work.logarithm(denominator)));
    }
    const auto finish = [&]() {
        for (const auto &condition : polynomial.conditions()) work.append(condition);
        return result;
    };
    if (divided.remainder.empty()) return finish();
    if (fraction.denominator.size() <= 3) {
        std::optional<std::pair<std::size_t, Expression>> previous;
        auto parts = fraction_primitive(work, divided.remainder, fraction.denominator,
            denominator, x, 1, previous);
        result.primitive = primitive_sum(work, result.primitive, parts.primitive);
        result.remainder = std::move(parts.remainder);
        return finish();
    }
    struct Term { Coefficients factor; std::size_t multiplicity; };
    std::vector<Term> terms;
    auto candidates = denominator_hints(work, value, x);
    polynomial.storage(polynomial.sum(candidates.size(), hints.size()));
    candidates.insert(candidates.end(), hints.begin(), hints.end());
    if (domain == CoefficientDomain::Rational && fraction.denominator.size() == 5) {
        const auto factors = take(algebra::factor_polynomial(denominator, x, work.context()));
        if (factors)
            for (const auto &factor : factors->factorization.factors) {
                polynomial.storage(polynomial.sum(candidates.size(), 1));
                candidates.push_back(factor.expression);
            }
    }
    auto unfactored = polynomial.copy(fraction.denominator);
    for (std::size_t i = 0; i < candidates.size() && unfactored.size() > 1; ++i) {
        Coefficients factor;
        try { factor = polynomial.input(candidates[i]); }
        catch (const Unsupported &) { continue; }
        if (factor.size() < 2 || factor.size() > unfactored.size()) continue;
        factor = polynomial.monic(std::move(factor), domain);
        auto first = polynomial.division(polynomial.copy(unfactored), factor, false, domain);
        if (!first.remainder.empty()) {
            factor = polynomial.gcd(polynomial.copy(unfactored), std::move(factor), domain);
            if (factor.size() < 2) continue;
            first = polynomial.division(polynomial.copy(unfactored), factor, false, domain);
            if (!first.remainder.empty())
                throw Failure{ErrorCode::InternalInvariant, "primitive hint does not divide denominator"};
        }
        auto remaining = std::move(first.quotient);
        std::size_t multiplicity = 1;
        while (remaining.size() >= factor.size()) {
            auto next = polynomial.division(polynomial.copy(remaining), factor, false, domain);
            if (!next.remainder.empty()) break;
            remaining = std::move(next.quotient);
            multiplicity = polynomial.sum(multiplicity, 1);
        }
        if (multiplicity == 1 && factor.size() == unfactored.size()) continue;
        const auto overlap = polynomial.gcd(polynomial.copy(factor), polynomial.copy(remaining), domain);
        if (overlap.size() > 1) {
            const auto other = polynomial.division(polynomial.copy(factor), overlap, false, domain);
            if (!other.remainder.empty() || overlap.size() == factor.size())
                throw Failure{ErrorCode::InternalInvariant, "primitive factor overlap did not decrease"};
            polynomial.storage(polynomial.sum(candidates.size(), 2));
            candidates.push_back(polynomial.output(overlap));
            candidates.push_back(polynomial.output(other.quotient));
            continue;
        }
        polynomial.storage(polynomial.sum(terms.size(), 1));
        terms.push_back({std::move(factor), multiplicity});
        unfactored = std::move(remaining);
    }
    if (terms.empty())
        if (auto primitive = reciprocal_quartic(work, divided.remainder, fraction.denominator, x)) {
            result.primitive = take(detail::make_compound(Kind::Add,
                {result.primitive, *primitive}, 0, 0, 0, work.execution()));
            return finish();
        }
    // Only the residual denominator needs a square-free decomposition.
    auto repeated = polynomial.gcd(polynomial.copy(unfactored),
        polynomial.differentiated(unfactored), domain);
    auto remaining = polynomial.division(std::move(unfactored), repeated, false, domain).quotient;
    std::size_t multiplicity = 1;
    while (remaining.size() > 1) {
        auto common = polynomial.gcd(polynomial.copy(remaining), polynomial.copy(repeated), domain);
        auto factor = polynomial.division(std::move(remaining), common, false, domain).quotient;
        if (factor.size() > 1) {
            polynomial.storage(polynomial.sum(terms.size(), 1));
            terms.push_back({std::move(factor), multiplicity});
        }
        remaining = std::move(common);
        repeated = polynomial.division(std::move(repeated), remaining, false, domain).quotient;
        multiplicity = polynomial.sum(multiplicity, 1);
    }
    Coefficients reconstruction{work.one()};
    for (const auto &term : terms)
        for (std::size_t n = 0; n < term.multiplicity; ++n)
            reconstruction = polynomial.convolution(reconstruction, term.factor);
    if (!polynomial.combined(std::move(reconstruction), fraction.denominator, true).empty())
        throw Failure{ErrorCode::InternalInvariant, "primitive factor reconstruction failed"};
    for (const auto &term : terms) {
        Coefficients block{work.one()};
        for (std::size_t n = 0; n < term.multiplicity; ++n)
            block = polynomial.convolution(block, term.factor);
        auto complement = polynomial.division(polynomial.copy(fraction.denominator), block, false, domain);
        if (!complement.remainder.empty())
            throw Failure{ErrorCode::InternalInvariant, "primitive block does not divide denominator"};
        auto inverse = inverse_modulo(polynomial, std::move(complement.quotient), block, domain);
        auto numerator = polynomial.division(polynomial.convolution(divided.remainder, inverse),
            block, false, domain).remainder;
        // Base-f expansion preserves the multiplicity without a dense coefficient system.
        polynomial.storage(term.multiplicity);
        std::vector<Coefficients> numerators(term.multiplicity);
        for (std::size_t n = term.multiplicity; n; --n) {
            auto part = polynomial.division(std::move(numerator), term.factor, false, domain);
            numerators[n - 1] = std::move(part.remainder);
            numerator = std::move(part.quotient);
        }
        std::optional<std::pair<std::size_t, Expression>> previous;
        std::optional<std::vector<Expression>> split;
        for (std::size_t n = 1; n <= term.multiplicity; ++n) {
            if (numerators[n - 1].empty()) continue;
            auto parts = rational_block(work, polynomial, std::move(numerators[n - 1]),
                term.factor, x, n, previous);
            if (term.factor.size() > 3 && !work.is_zero(parts.remainder) &&
                domain == CoefficientDomain::Rational) {
                if (!split) {
                    split.emplace();
                    const auto factors = take(algebra::factor_polynomial(
                        polynomial.output(term.factor), x, work.context()));
                    if (factors) {
                        for (const auto &factor : factors->factorization.factors) {
                            const auto coefficients = polynomial.input(factor.expression);
                            if (coefficients.size() > 1 && coefficients.size() < term.factor.size())
                                split->push_back(factor.expression);
                        }
                    }
                }
                if (!split->empty()) {
                    auto reduced = rational_parts(work, parts.remainder, x, domain, *split);
                    parts.primitive = primitive_sum(work, parts.primitive, reduced.primitive);
                    parts.remainder = std::move(reduced.remainder);
                }
            }
            result.primitive = primitive_sum(work, result.primitive, parts.primitive);
            result.remainder = work.arithmetic(Kind::Add, result.remainder, parts.remainder);
        }
    }
    return finish();
}

PrimitiveParts rational_strata(RealPrimitiveWork &work, const Expression &value,
    const Expression &x, CoefficientDomain domain);

PrimitiveParts rational_strata(RealPrimitiveWork &work, const Expression &value,
    const Expression &x, CoefficientDomain domain, PrimitiveParts parts,
    std::vector<semantics::Condition> conditions) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    const auto parameter_exclusion = [&](const semantics::Condition &condition) {
        return !condition.scope && condition.truth && condition.property == Property::Nonzero &&
            !work.depends(condition.subject, x) && !known(work, condition);
    };
    if (std::any_of(conditions.begin(), conditions.end(), parameter_exclusion) &&
        known(work, parts.primitive, Property::Defined)) {
        // Certify the returned formula on the source domain before splitting algorithmic pivots.
        RealPrimitiveWork clean(work.context(), &work);
        bool certified = false;
        try {
            certified = clean.primitive_certificate(parts, value, x);
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
        if (certified) {
            auto certified_conditions = clean.release_conditions();
            if (std::all_of(certified_conditions.begin(), certified_conditions.end(),
                    [&](const auto &condition) { return known(work, condition); }))
                conditions = std::move(certified_conditions);
        }
    }
    for (const auto &condition : conditions) {
        if (!parameter_exclusion(condition)) continue;
        auto pivot = condition;
        bool implied = false;
        std::optional<Rule> specialization;
        for (const auto &parameter : take(free_variables(condition.subject, work.context()))) {
            const auto square_free = take(algebra::square_free_part(
                condition.subject, parameter, CoefficientDomain::Symbolic, work.context()));
            if (!square_free || !std::all_of(square_free->conditions.begin(), square_free->conditions.end(),
                    [&](const auto &premise) { return known(work, premise); })) continue;
            auto subject = square_free->expression;
            auto coefficients = take(algebra::coefficients(
                subject, parameter, CoefficientDomain::Symbolic, work.context()));
            if (!coefficients) continue;
            if (coefficients->coefficients.size() != 2) {
                const auto factors = take(algebra::factor_polynomial(subject, parameter, work.context()));
                if (!factors || factors->completeness != algebra::FactorizationCompleteness::Complete ||
                    !known(work, factors->factorization.coefficient, Property::Nonzero) ||
                    !std::all_of(factors->factorization.conditions.begin(), factors->factorization.conditions.end(),
                        [&](const auto &premise) { return known(work, premise); })) continue;
                const auto &values = factors->factorization.factors;
                const auto factor = std::find_if(values.begin(), values.end(),
                    [&](const auto &candidate) { return !known(work, candidate.expression, Property::Nonzero); });
                if (factor == values.end()) {
                    implied = true;
                    break;
                }
                subject = factor->expression;
                coefficients = take(algebra::coefficients(
                    subject, parameter, CoefficientDomain::Symbolic, work.context()));
            }
            if (!coefficients || !std::all_of(coefficients->conditions.begin(), coefficients->conditions.end(),
                    [&](const auto &premise) { return known(work, premise); })) continue;
            pivot.subject = std::move(subject);
            if (coefficients->coefficients.size() == 2 &&
                known(work, coefficients->coefficients[1], Property::Nonzero))
                specialization = take(rule(parameter, work.arithmetic(Kind::Divide,
                    work.negative(coefficients->coefficients[0]), coefficients->coefficients[1]), work.context()));
            break;
        }
        if (implied || known(work, pivot)) continue;
        RealPrimitiveWork regular(work.context(), &work);
        regular.append(pivot);
        regular.append({predicate(work, pivot), Property::Truth});
        PrimitiveParts selected = [&] {
            detail::AssumptionScope scope(work.context(), regular.conditions());
            return rational_strata(regular, value, x, domain, std::move(parts), std::move(conditions));
        }();
        RealPrimitiveWork zero(work.context(), &work);
        zero.append({pivot.subject, Property::Nonzero, false});
        zero.append({predicate(work, {pivot.subject, Property::Nonzero, false}), Property::Truth});
        std::optional<PrimitiveParts> degenerate;
        try {
            detail::AssumptionScope scope(work.context(), zero.conditions());
            const auto specialized = specialization
                ? take(lmcas::substitute(value, *specialization, work.context())) : value;
            degenerate = rational_strata(zero, specialized, x, domain);
        } catch (const Unsupported &) {
            degenerate = PrimitiveParts{work.zero(), value};
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain && failure.code != ErrorCode::ConflictingRules) throw;
        }
        const auto guard = predicate(work, pivot);
        auto primitive = take(piecewise({{selected.primitive, guard}},
            degenerate ? std::optional<Expression>(degenerate->primitive) : std::nullopt, work.context()));
        auto remainder = work.zero();
        if (!work.is_zero(selected.remainder) || (degenerate && !work.is_zero(degenerate->remainder)))
            remainder = take(piecewise({{selected.remainder, guard}},
                degenerate ? std::optional<Expression>(degenerate->remainder) : std::nullopt, work.context()));
        return {std::move(primitive), std::move(remainder)};
    }
    for (const auto &condition : conditions) work.append(condition);
    return parts;
}

PrimitiveParts rational_strata(RealPrimitiveWork &work, const Expression &value,
    const Expression &x, CoefficientDomain domain) {
    RealPrimitiveWork trial(work.context(), &work);
    auto parts = rational_parts(trial, value, x, domain);
    return rational_strata(work, value, x, domain, std::move(parts), trial.release_conditions());
}

std::optional<Expression> radical_primitive(RealPrimitiveWork &work,
    const Expression &value, const Expression &x) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.kind() == Kind::Negate) {
        if (auto result = radical_primitive(work, take(value.child(0)), x)) return work.negative(*result);
        return std::nullopt;
    }
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
        const auto left = take(value.child(0)), right = take(value.child(1));
        if (!work.depends(right, x)) {
            if (auto result = radical_primitive(work, left, x))
                return work.arithmetic(value.kind(), *result, right);
            return std::nullopt;
        }
        if (!work.depends(left, x)) {
            if (value.kind() == Kind::Divide && right.kind() == Kind::Multiply && right.child_count() == 2) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto coefficient = take(right.child(i));
                    if (work.depends(coefficient, x)) continue;
                    const auto inverse = take(power(take(right.child(1 - i)),
                        work.negative(work.one()), work.context()));
                    if (auto result = radical_primitive(work, inverse, x))
                        return work.arithmetic(Kind::Divide,
                            work.arithmetic(Kind::Multiply, left, *result), coefficient);
                }
            }
            const auto body = value.kind() == Kind::Divide ?
                take(power(right, work.negative(work.one()), work.context())) : right;
            if (auto result = radical_primitive(work, body, x))
                return work.arithmetic(Kind::Multiply, left, *result);
            return std::nullopt;
        }
        const auto polynomial_over_root = [&](const Expression &numerator,
                                              const Expression &denominator) -> std::optional<Expression> {
            auto root = denominator, coefficient = numerator;
            if (root.function() != Function::Sqrt && numerator.kind() == Kind::Multiply) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto factor = take(numerator.child(i));
                    if (factor.function() != Function::Sqrt ||
                        !work.equal(take(factor.child(0)), denominator)) continue;
                    root = factor;
                    coefficient = take(numerator.child(1 - i));
                    break;
                }
            }
            if (root.function() != Function::Sqrt) return std::nullopt;
            const auto radicand = take(root.child(0));
            PolynomialWork polynomial(x, CoefficientDomain::Symbolic, work.context());
            Coefficients residual, coefficients;
            try {
                residual = polynomial.input(coefficient);
                coefficients = polynomial.input(radicand);
            } catch (const algebra::polynomial_detail::Unsupported &) {
                return std::nullopt;
            }
            if (residual.size() < 2 || coefficients.size() != 3 ||
                !known(work, coefficients[2], Property::Nonzero)) return std::nullopt;
            auto integrated = polynomial.blank(residual.size() - 1);
            // D(S*sqrt(q))=(q*S'+q'*S/2)/sqrt(q).
            // Descending coefficients leave only a constant multiple of 1/sqrt(q).
            for (std::size_t k = residual.size() - 1; k > 0; --k) {
                work.step();
                if (const auto *number = detail::number(residual[k]); number && number->is_zero()) continue;
                const auto degree = count(work, k);
                const auto coefficient = work.arithmetic(Kind::Divide, residual[k],
                    work.arithmetic(Kind::Multiply, coefficients[2], degree));
                integrated[k - 1] = coefficient;
                residual[k - 1] = work.arithmetic(Kind::Subtract, residual[k - 1],
                    work.arithmetic(Kind::Multiply, coefficient,
                        work.arithmetic(Kind::Multiply, coefficients[1],
                            work.arithmetic(Kind::Subtract, degree,
                                work.arithmetic(Kind::Divide, work.one(), count(work, 2))))));
                if (k > 1)
                    residual[k - 2] = work.arithmetic(Kind::Subtract, residual[k - 2],
                        work.arithmetic(Kind::Multiply, coefficient,
                            work.arithmetic(Kind::Multiply, coefficients[0], count(work, k - 1))));
            }
            for (const auto &condition : polynomial.conditions()) work.append(condition);
            work.require(radicand, Property::Positive);
            auto result = work.arithmetic(Kind::Multiply, polynomial.output(integrated), root);
            if (!work.is_zero(residual[0])) {
                const auto reciprocal = take(power(root, work.negative(work.one()), work.context()));
                const auto rest = radical_primitive(work, reciprocal, x);
                if (!rest) return std::nullopt;
                result = work.arithmetic(Kind::Add, result,
                    work.arithmetic(Kind::Multiply, residual[0], *rest));
            }
            return result;
        };
        if (value.kind() == Kind::Divide)
            if (auto result = polynomial_over_root(left, right)) return result;
        const auto polynomial_product = [&](const Expression &numerator,
                                             const Expression &reciprocal) -> std::optional<Expression> {
            if (reciprocal.kind() == Kind::Multiply) {
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto root = take(reciprocal.child(i));
                    const auto inverse = take(reciprocal.child(1 - i));
                    if (root.function() != Function::Sqrt || inverse.kind() != Kind::Power ||
                        !take(numeric_equal(take(inverse.child(1)), work.negative(work.one()), work.context())) ||
                        !work.equal(take(root.child(0)), take(inverse.child(0)))) continue;
                    return polynomial_over_root(numerator, root);
                }
            }
            if (reciprocal.kind() != Kind::Power ||
                !take(numeric_equal(take(reciprocal.child(1)), work.negative(work.one()), work.context())))
                return std::nullopt;
            return polynomial_over_root(numerator, take(reciprocal.child(0)));
        };
        if (value.kind() == Kind::Multiply) {
            if (auto result = polynomial_product(left, right)) return result;
            if (auto result = polynomial_product(right, left)) return result;
        }
        const auto root_over = [&](const Expression &root, const Expression &divisor) -> std::optional<Expression> {
            if (root.function() != Function::Sqrt && root.function() != Function::Abs) return std::nullopt;
            const auto base = root.function() == Function::Sqrt ? take(root.child(0)) :
                take(power(take(root.child(0)), count(work, 2), work.context()));
            if (!work.equal(base, divisor)) return std::nullopt;
            return radical_primitive(work,
                take(power(base, take(rational(take(integer(-1, work.context())),
                    count(work, 2), work.context())), work.context())), x);
        };
        if (value.kind() == Kind::Divide) return root_over(left, right);
        const auto product = [&](const Expression &root, const Expression &reciprocal) -> std::optional<Expression> {
            if (reciprocal.kind() != Kind::Power) return std::nullopt;
            const auto exponent = take(reciprocal.child(1));
            const auto properties = exponent.number_properties();
            if (!properties || !properties->integer || !properties->signbit) return std::nullopt;
            return root_over(root, take(power(take(reciprocal.child(0)),
                work.negative(exponent), work.context())));
        };
        if (auto result = product(left, right)) return result;
        return product(right, left);
    }
    auto radicand = value;
    bool inverse = false;
    std::optional<Expression> lower_power;
    const auto half = work.arithmetic(Kind::Divide, work.one(), count(work, 2));
    if (value.function() == Function::Sqrt) radicand = take(value.child(0));
    else if (value.function() == Function::Abs)
        radicand = take(power(take(value.child(0)), count(work, 2), work.context()));
    else if (value.kind() == Kind::Power) {
        auto exponent = take(value.child(1));
        const auto properties = exponent.number_properties();
        if (!properties || !properties->finite || exponent.precision()) return std::nullopt;
        radicand = take(value.child(0));
        const bool reciprocal = take(numeric_equal(exponent, work.negative(work.one()), work.context()));
        if (reciprocal && radicand.kind() == Kind::Power) {
            exponent = take(radicand.child(1));
            const auto inner = exponent.number_properties();
            if (!inner || !inner->finite || inner->zero || inner->signbit || exponent.precision())
                return std::nullopt;
            exponent = work.negative(exponent);
            radicand = take(radicand.child(0));
        } else if (reciprocal && radicand.kind() == Kind::Multiply) {
            // Arithmetic normalization writes q^(m+1/2) as q^m*sqrt(q).
            bool matched = false;
            for (std::size_t i = 0; i < 2; ++i) {
                const auto root = take(radicand.child(i));
                if (root.function() != Function::Sqrt && root.function() != Function::Abs) continue;
                const auto argument = take(root.child(0));
                const bool absolute = root.function() == Function::Abs;
                if (absolute && !known(work, argument, Property::Real)) continue;
                const auto base = absolute ?
                    take(power(argument, count(work, 2), work.context())) : argument;
                auto factor = take(radicand.child(1 - i)), multiplicity = work.one();
                if (factor.kind() == Kind::Power) {
                    multiplicity = take(factor.child(1));
                    const auto degree = multiplicity.number_properties();
                    if (!degree || !degree->finite || !degree->integer || multiplicity.precision()) continue;
                    factor = take(factor.child(0));
                }
                if (absolute && work.equal(factor, argument)) {
                    multiplicity = work.arithmetic(Kind::Multiply, multiplicity, half);
                    if (!multiplicity.number_properties()->integer) continue;
                } else if (!work.equal(factor, base) &&
                        !work.equal(work.expanded(factor), work.expanded(base))) continue;
                exponent = work.negative(work.arithmetic(Kind::Add, multiplicity, half));
                radicand = base;
                matched = true;
                break;
            }
            if (!matched) return std::nullopt;
        }
        if (radicand.function() == Function::Sqrt || radicand.function() == Function::Abs) {
            if (!exponent.number_properties()->integer) return std::nullopt;
            exponent = work.arithmetic(Kind::Multiply, exponent, half);
            radicand = radicand.function() == Function::Sqrt ? take(radicand.child(0)) :
                take(power(take(radicand.child(0)), count(work, 2), work.context()));
        }
        if (take(numeric_equal(exponent, half, work.context()))) inverse = false;
        else {
            const auto effective = exponent.number_properties();
            if (!effective || !effective->signbit || effective->integer) return std::nullopt;
            const std::optional<numbers::RationalParts> fraction =
                take(numbers::rational_parts(exponent, work.context()));
            if (!fraction || !take(numeric_equal(fraction->denominator, count(work, 2), work.context())))
                return std::nullopt;
            inverse = true;
            if (!take(numeric_equal(exponent, work.negative(half), work.context()))) lower_power = exponent;
        }
    } else return std::nullopt;
    PolynomialWork polynomial(x, CoefficientDomain::Symbolic, work.context());
    Coefficients coefficients;
    try { coefficients = polynomial.input(radicand); }
    catch (const Unsupported &) { return std::nullopt; }
    if (coefficients.size() != 3) return std::nullopt;
    const auto a = coefficients[2];
    const auto known_sign = real_sign(work, a);
    if (!known_sign || !*known_sign) return std::nullopt;
    const int sign = *known_sign;
    for (const auto &condition : polynomial.conditions()) work.append(condition);
    work.require(sign > 0 ? a : work.negative(a), Property::Positive);
    const auto shift = work.arithmetic(Kind::Divide, coefficients[1],
        work.arithmetic(Kind::Multiply, count(work, 2), a));
    const auto y = work.arithmetic(Kind::Add, x, shift);
    const auto k = work.arithmetic(Kind::Subtract, coefficients[0],
        work.arithmetic(Kind::Multiply, a, work.arithmetic(Kind::Multiply, shift, shift)));
    work.require(radicand, inverse ? Property::Positive : Property::Nonnegative);
    const auto root = work.function(Function::Sqrt, radicand);
    if (lower_power) {
        if (sign < 0) work.require(k, Property::Positive);
        const auto square_primitive = [&](RealPrimitiveWork &trial) {
            return trial.arithmetic(Kind::Divide,
                trial.arithmetic(Kind::Multiply, y, trial.arithmetic(Kind::Power, radicand, *lower_power)),
                trial.arithmetic(Kind::Add,
                    trial.arithmetic(Kind::Multiply, count(trial, 2), *lower_power), trial.one()));
        };
        if (known(work, k, Property::Zero)) return square_primitive(work);
        const auto reduction = [&](RealPrimitiveWork &trial) {
            auto exponent = trial.negative(trial.arithmetic(Kind::Add, trial.one(), half));
            auto numerator = trial.one(), divisor = trial.one();
            auto parameter_power = k, root_power = root;
            // D(y*q^(r+1))=(2*r+3)*q^(r+1)-2*(r+1)*k*q^r,
            // where q=a*y^2+k. Start at r=-3/2, whose remainder vanishes.
            while (!take(numeric_equal(exponent, *lower_power, trial.context()))) {
                trial.step();
                exponent = trial.arithmetic(Kind::Subtract, exponent, trial.one());
                const auto next = trial.arithmetic(Kind::Add, exponent, trial.one());
                const auto coefficient = trial.negative(trial.arithmetic(Kind::Add,
                    trial.arithmetic(Kind::Multiply, count(trial, 2), exponent), count(trial, 3)));
                numerator = trial.arithmetic(Kind::Add,
                    trial.arithmetic(Kind::Multiply, coefficient,
                        trial.arithmetic(Kind::Multiply, radicand, numerator)),
                    trial.arithmetic(Kind::Multiply, divisor, parameter_power));
                divisor = trial.arithmetic(Kind::Multiply, divisor,
                    trial.negative(trial.arithmetic(Kind::Multiply, count(trial, 2), next)));
                parameter_power = trial.arithmetic(Kind::Multiply, parameter_power, k);
                root_power = trial.arithmetic(Kind::Multiply, root_power, radicand);
            }
            return trial.arithmetic(Kind::Divide,
                trial.arithmetic(Kind::Multiply, y, numerator),
                trial.arithmetic(Kind::Multiply, divisor,
                    trial.arithmetic(Kind::Multiply, parameter_power, root_power)));
        };
        if (known(work, k, Property::Nonzero)) return reduction(work);
        RealPrimitiveWork regular(work.context(), &work), zero(work.context(), &work);
        regular.require(k, Property::Nonzero);
        zero.append({k, Property::Zero});
        const auto selected = [&] {
            detail::AssumptionScope scope(work.context(), regular.conditions());
            return reduction(regular);
        }();
        const auto degenerate = [&] {
            detail::AssumptionScope scope(work.context(), zero.conditions());
            return square_primitive(zero);
        }();
        return take(piecewise({{selected, predicate(work, {k, Property::Nonzero})}},
            degenerate, work.context()));
    }
    const bool square = sign > 0 && work.is_zero(k);
    if (square && !inverse)
        return work.arithmetic(Kind::Multiply, half, work.arithmetic(Kind::Multiply, y, root));
    const auto scale = work.function(Function::Sqrt, sign > 0 ? a : work.negative(a));
    Expression reciprocal = work.zero();
    if (sign < 0) {
        work.require(k, Property::Positive);
        reciprocal = work.arithmetic(Kind::Divide, work.function(Function::Asin,
            work.arithmetic(Kind::Divide, work.arithmetic(Kind::Multiply, scale, y),
                work.function(Function::Sqrt, k))), scale);
    } else if (square) {
        // sqrt(a*y^2)=sqrt(a)*abs(y), including the negative real interval.
        work.require(y, Property::Nonzero);
        reciprocal = work.arithmetic(Kind::Divide,
            work.arithmetic(Kind::Multiply,
                work.arithmetic(Kind::Divide, y, work.function(Function::Abs, y)), work.logarithm(y)), scale);
    } else {
        work.require(k, Property::Nonzero);
        reciprocal = work.arithmetic(Kind::Divide,
            work.logarithm(work.arithmetic(Kind::Add,
                work.arithmetic(Kind::Multiply, scale, y), root)), scale);
    }
    if (inverse) return reciprocal;
    return work.arithmetic(Kind::Multiply, half,
        work.arithmetic(Kind::Add, work.arithmetic(Kind::Multiply, y, root),
            work.arithmetic(Kind::Multiply, k, reciprocal)));
}

std::optional<std::pair<Expression, Expression>> affine_phase(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable) {
    auto slope = work.differentiate(value, variable);
    if (work.depends(slope, variable)) return std::nullopt;
    auto phase = work.expanded(work.arithmetic(Kind::Subtract, value,
        work.arithmetic(Kind::Multiply, slope, variable)));
    if (work.depends(phase, variable)) return std::nullopt;
    return std::make_pair(std::move(phase), std::move(slope));
}

bool exponential_argument(RealPrimitiveWork &work, const Expression &value, const Expression &variable,
    std::optional<Expression> &frequency) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, variable)) return true;
    const auto function = value.function();
    if (function == Function::Exp || function == Function::Sinh ||
        function == Function::Cosh || function == Function::Tanh) {
        const auto phase = affine_phase(work, take(value.child(0)), variable);
        if (!phase) return false;
        const auto &slope = phase->second;
        if (work.is_zero(slope)) return true;
        if (!frequency) frequency = slope;
        else {
            RealPrimitiveWork ratio(work.context(), &work);
            ratio.require(*frequency, Property::Nonzero);
            detail::AssumptionScope scope(work.context(), ratio.conditions());
            const auto quotient = take(algebra::cancel(
                ratio.arithmetic(Kind::Divide, slope, *frequency), work.context())).expression();
            const auto properties = quotient.number_properties();
            if (!properties || !properties->finite || quotient.precision()) return false;
            const auto fraction = take(numbers::rational_parts(quotient, work.context()));
            frequency = work.arithmetic(Kind::Divide, *frequency, fraction.denominator);
        }
        return true;
    }
    switch (value.kind()) {
    case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
        return exponential_argument(work, take(value.child(0)), variable, frequency) &&
            exponential_argument(work, take(value.child(1)), variable, frequency);
    case Kind::Negate: return exponential_argument(work, take(value.child(0)), variable, frequency);
    case Kind::Power: {
        const auto exponent = take(value.child(1));
        const auto properties = exponent.number_properties();
        return properties && properties->finite && !exponent.precision() &&
            exponential_argument(work, take(value.child(0)), variable, frequency);
    }
    case Kind::Call:
        for (std::size_t i = 0; i < value.child_count(); ++i)
            if (!exponential_argument(work, take(value.child(i)), variable, frequency)) return false;
        return true;
    default: return false;
    }
}

Expression exponential_replace(RealPrimitiveWork &work, const Expression &value, const Expression &variable,
    const Expression &frequency, const Expression &coordinate) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, variable)) return value;
    const auto function = value.function();
    if (function == Function::Exp || function == Function::Sinh ||
        function == Function::Cosh || function == Function::Tanh) {
        const auto phase = affine_phase(work, take(value.child(0)), variable);
        if (!phase) throw Unsupported{};
        const auto quotient = take(algebra::cancel(
            work.arithmetic(Kind::Divide, phase->second, frequency), work.context())).expression();
        const auto e = work.arithmetic(Kind::Multiply, work.function(Function::Exp, phase->first),
            work.arithmetic(Kind::Power, coordinate, quotient));
        if (function == Function::Exp) return e;
        const auto inverse = work.arithmetic(Kind::Divide, work.one(), e);
        const auto sum = work.arithmetic(Kind::Add, e, inverse);
        if (function == Function::Cosh) return work.arithmetic(Kind::Divide, sum, count(work, 2));
        const auto difference = work.arithmetic(Kind::Subtract, e, inverse);
        return work.arithmetic(Kind::Divide, difference,
            function == Function::Sinh ? count(work, 2) : sum);
    }
    if (value.kind() == Kind::Call) {
        std::vector<Expression> arguments;
        take(work.execution().terms(value.child_count()));
        arguments.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i)
            arguments.push_back(exponential_replace(work, take(value.child(i)), variable, frequency, coordinate));
        return take(detail::rebuild_structure(value, detail::Children(std::move(arguments)), work.execution()));
    }
    const auto left = exponential_replace(work, take(value.child(0)), variable, frequency, coordinate);
    if (value.kind() == Kind::Negate) return work.negative(left);
    return work.arithmetic(value.kind(), left, value.kind() == Kind::Power ? take(value.child(1)) :
        exponential_replace(work, take(value.child(1)), variable, frequency, coordinate));
}

std::optional<PrimitiveParts> exponential_primitive(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    RealPrimitiveWork recognition(work.context(), &work);
    std::optional<Expression> frequency;
    if (!exponential_argument(recognition, value, variable, frequency) || !frequency) return std::nullopt;
    const auto t = take(detail::fresh_variable("_primitive_t", {&value, &variable}, work.execution()));
    RealPrimitiveWork inner(work.context(), &work);
    inner.variable(t);
    inner.require(t, Property::Positive);
    inner.require(*frequency, Property::Nonzero);
    auto parts = [&] {
        detail::AssumptionScope chart(work.context(), inner.conditions());
        const auto transformed = exponential_replace(inner, value, variable, *frequency, t);
        const auto integrand = inner.arithmetic(Kind::Divide, transformed, t);
        return inner.primitive_parts(integrand, t);
    }();
    if (!progressed(parts)) return std::nullopt;
    const auto back = work.function(Function::Exp, work.arithmetic(Kind::Multiply, *frequency, variable));
    {
        detail::AssumptionScope chart(work.context(), inner.conditions());
        parts.primitive = inner.arithmetic(Kind::Divide, inner.substitute(parts.primitive, t, back), *frequency);
        parts.remainder = inner.arithmetic(Kind::Multiply, back, inner.substitute(parts.remainder, t, back));
    }
    if (known(work, *frequency, Property::Nonzero)) return parts;
    const auto constant = [&] {
        detail::AssumptionScope chart(work.context(), inner.conditions());
        return exponential_replace(inner, value, variable, *frequency, inner.one());
    }();
    const auto nonzero = predicate(work, {*frequency, Property::Nonzero});
    return PrimitiveParts{
        take(piecewise({{parts.primitive, nonzero}},
            work.arithmetic(Kind::Multiply, constant, variable), work.context())),
        take(piecewise({{parts.remainder, nonzero}}, work.zero(), work.context()))};
}

bool trig_function(Function function) {
    return function == Function::Sin || function == Function::Cos || function == Function::Tan ||
        function == Function::Cot || function == Function::Sec || function == Function::Csc;
}

enum class TrigChart { HalfAngle, Tangent, Cotangent };
struct TrigArgument {
    Expression value;
    TrigChart chart;
};

bool trig_argument(RealPrimitiveWork &work, const Expression &value, const Expression &x,
    std::optional<TrigArgument> &argument) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, x)) return true;
    if (const auto function = value.function(); function && trig_function(*function)) {
        const auto child = take(value.child(0));
        const auto chart = *function == Function::Tan ? TrigChart::Tangent :
            *function == Function::Cot ? TrigChart::Cotangent : TrigChart::HalfAngle;
        if (!argument) {
            argument = TrigArgument{child, chart};
            return true;
        }
        if (chart == TrigChart::HalfAngle) argument->chart = chart;
        return work.equal(child, argument->value);
    }
    switch (value.kind()) {
    case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
        return trig_argument(work, take(value.child(0)), x, argument) &&
            trig_argument(work, take(value.child(1)), x, argument);
    case Kind::Negate: return trig_argument(work, take(value.child(0)), x, argument);
    case Kind::Call: {
        const auto function = value.function();
        return function && (*function == Function::Sqrt || *function == Function::Abs) &&
            trig_argument(work, take(value.child(0)), x, argument);
    }
    case Kind::Power: {
        const auto exponent = take(value.child(1));
        const auto properties = exponent.number_properties();
        return properties && properties->finite && !exponent.precision() &&
            trig_argument(work, take(value.child(0)), x, argument);
    }
    default: return false;
    }
}

template<class Replacement>
Expression trig_replace(RealPrimitiveWork &work, const Expression &value, const Expression &x,
    const Replacement &replacement) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, x)) return value;
    if (const auto function = value.function(); function && trig_function(*function))
        return replacement(*function);
    if (const auto function = value.function(); function &&
        (*function == Function::Sqrt || *function == Function::Abs))
        return work.function(*function, trig_replace(work, take(value.child(0)), x, replacement));
    const auto left = trig_replace(work, take(value.child(0)), x, replacement);
    if (value.kind() == Kind::Negate) return work.negative(left);
    return work.arithmetic(value.kind(), left, value.kind() == Kind::Power ? take(value.child(1)) :
        trig_replace(work, take(value.child(1)), x, replacement));
}

std::optional<Expression> half_angle_pullback(RealPrimitiveWork &work,
    const Expression &value, const Expression &t, const Expression &angle) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    detail::AssumptionScope coordinate_scope(work.context(), t, BindingDomain::Real);
    RealPrimitiveWork recognition(work.context(), &work);
    RationalProjection projection(t, work.context(), CoefficientDomain::Symbolic);
    auto &polynomial = projection.work();
    struct LogTerm { Coefficients polynomial; Expression coefficient; };
    struct AngleTerm { Expression slope, offset, coefficient; };
    std::vector<LogTerm> logarithms;
    std::vector<AngleTerm> angles;
    auto rational = recognition.zero();
    const auto reduced = [&](const Expression &source) {
        auto fraction = projection.input(source);
        if (fraction.denominator.empty()) throw Unsupported{};
        const auto common = polynomial.gcd(polynomial.copy(fraction.numerator),
            polynomial.copy(fraction.denominator), CoefficientDomain::Symbolic);
        fraction.numerator = polynomial.division(std::move(fraction.numerator), common,
            false, CoefficientDomain::Symbolic).quotient;
        fraction.denominator = polynomial.division(std::move(fraction.denominator), common,
            false, CoefficientDomain::Symbolic).quotient;
        return fraction;
    };
    const auto collect = [&](const auto &self, const Expression &source,
        const Expression &coefficient) -> void {
        detail::Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        work.step();
        try {
            projection.input(source);
            rational = recognition.arithmetic(Kind::Add, rational,
                recognition.arithmetic(Kind::Multiply, coefficient, source));
            return;
        } catch (const Unsupported &) {}
        if (source.function() == Function::Ln) {
            auto argument = take(source.child(0));
            if (argument.function() == Function::Abs) argument = take(argument.child(0));
            auto fraction = reduced(argument);
            if (fraction.numerator.empty()) throw Unsupported{};
            take(work.execution().terms(polynomial.sum(logarithms.size(), 2)));
            logarithms.push_back({std::move(fraction.numerator), coefficient});
            logarithms.push_back({std::move(fraction.denominator), recognition.negative(coefficient)});
            return;
        }
        if (source.function() == Function::Atan) {
            auto fraction = reduced(take(source.child(0)));
            if (fraction.numerator.size() > 2 || fraction.denominator.size() != 1) throw Unsupported{};
            const auto divisor = fraction.denominator.front();
            const auto offset = fraction.numerator.empty() ? recognition.zero() :
                recognition.arithmetic(Kind::Divide, fraction.numerator[0], divisor);
            const auto slope = fraction.numerator.size() < 2 ? recognition.zero() :
                recognition.arithmetic(Kind::Divide, fraction.numerator[1], divisor);
            take(work.execution().terms(polynomial.sum(angles.size(), 1)));
            angles.push_back({slope, offset, coefficient});
            return;
        }
        if (source.kind() == Kind::Add || source.kind() == Kind::Subtract ||
            source.kind() == Kind::NaryAdd) {
            for (std::size_t i = 0; i < source.child_count(); ++i)
                self(self, take(source.child(i)), source.kind() == Kind::Subtract && i ?
                    recognition.negative(coefficient) : coefficient);
            return;
        }
        if (source.kind() == Kind::Negate) {
            self(self, take(source.child(0)), recognition.negative(coefficient));
            return;
        }
        if (source.kind() == Kind::Multiply || source.kind() == Kind::Divide) {
            const auto left = take(source.child(0)), right = take(source.child(1));
            if (!recognition.depends(right, t)) {
                self(self, left, recognition.arithmetic(source.kind(), coefficient, right));
                return;
            }
            if (source.kind() == Kind::Multiply && !recognition.depends(left, t)) {
                self(self, right, recognition.arithmetic(Kind::Multiply, coefficient, left));
                return;
            }
        }
        throw Unsupported{};
    };
    try {
        collect(collect, value, recognition.one());
        auto fraction = reduced(rational);
        const auto degree = std::max(fraction.numerator.size(), fraction.denominator.size()) - 1;
        auto weight = recognition.zero();
        for (const auto &term : logarithms)
            weight = recognition.arithmetic(Kind::Add, weight,
                recognition.arithmetic(Kind::Multiply, term.coefficient,
                    count(recognition, term.polynomial.size() - 1)));
        // Equal logarithmic degrees cancel log|cos(angle/2)| before pullback.
        if (!recognition.is_zero(weight)) return std::nullopt;
        for (const auto &condition : recognition.conditions()) {
            if (!recognition.depends(condition.subject, t)) work.append(condition);
        }
        for (const auto &condition : polynomial.premises()) {
            if (!recognition.depends(condition.subject, t)) work.append(condition);
        }

        const auto two = count(work, 2);
        const auto half = work.arithmetic(Kind::Divide, angle, two);
        const auto s = work.function(Function::Sin, half), c = work.function(Function::Cos, half);
        const auto sine = work.function(Function::Sin, angle), cosine = work.function(Function::Cos, angle);
        const auto ss = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Subtract, work.one(), cosine), two);
        const auto cc = work.arithmetic(Kind::Divide, work.arithmetic(Kind::Add, work.one(), cosine), two);
        const auto sc = work.arithmetic(Kind::Divide, sine, two);
        const auto homogeneous = [&](const Coefficients &coefficients, std::size_t size,
            const Expression &a, const Expression &b, std::size_t stride, std::size_t parity) {
            auto result = work.zero(), power = work.one();
            for (std::size_t i = size + 1; i-- > 0;) {
                work.step();
                result = work.arithmetic(Kind::Multiply, result, a);
                const auto index = polynomial.sum(polynomial.product(i, stride), parity);
                if (index < coefficients.size())
                    result = work.arithmetic(Kind::Add, result,
                        work.arithmetic(Kind::Multiply, coefficients[index], power));
                if (i) power = work.arithmetic(Kind::Multiply, power, b);
            }
            return result;
        };
        const auto even_homogeneous = [&](const Coefficients &coefficients, std::size_t degree) {
            auto result = homogeneous(coefficients, degree / 2, ss, cc, 2, 0);
            if (degree)
                result = work.arithmetic(Kind::Add, result, work.arithmetic(Kind::Multiply, sc,
                    homogeneous(coefficients, degree / 2 - 1, ss, cc, 2, 1)));
            return result;
        };
        const auto rational_homogeneous = [&](const Coefficients &coefficients) {
            return degree % 2 ? homogeneous(coefficients, degree, s, c, 1, 0) :
                even_homogeneous(coefficients, degree);
        };
        auto result = fraction.numerator.empty() ? work.zero() :
            work.arithmetic(Kind::Divide, rational_homogeneous(fraction.numerator),
                rational_homogeneous(fraction.denominator));
        for (const auto &term : logarithms) {
            if (work.is_zero(term.coefficient)) continue;
            const auto degree = term.polynomial.size() - 1;
            const auto argument = degree % 2 ? homogeneous(term.polynomial, degree, s, c, 1, 0) :
                even_homogeneous(term.polynomial, degree);
            result = primitive_sum(work, result,
                work.arithmetic(Kind::Multiply, term.coefficient, work.logarithm(argument)));
        }
        for (const auto &term : angles) {
            const auto sign = real_sign(work, term.slope);
            if (!sign) return std::nullopt;
            const auto lifted = [&] {
                if (!*sign) return work.function(Function::Atan, term.offset);
                const auto signed_half = *sign > 0 ? half : work.negative(half);
                const auto signed_one = *sign > 0 ? work.one() : work.negative(work.one());
                if (work.is_zero(term.offset) && work.is_zero(
                        work.arithmetic(Kind::Subtract, term.slope, signed_one))) return signed_half;
                const auto signed_slope = *sign > 0 ? term.slope : work.negative(term.slope);
                const auto signed_offset = *sign > 0 ? term.offset : work.negative(term.offset);
                const auto real = work.arithmetic(Kind::Add, cc,
                    work.arithmetic(Kind::Add, work.arithmetic(Kind::Multiply, signed_slope, ss),
                        work.arithmetic(Kind::Multiply, signed_offset, sc)));
                const auto imaginary = work.arithmetic(Kind::Add,
                    work.arithmetic(Kind::Multiply,
                        work.arithmetic(Kind::Subtract, term.slope, signed_one), sc),
                    work.arithmetic(Kind::Multiply, term.offset, cc));
                if (work.is_zero(term.offset)) {
                    // cc + |slope|*ss is positive on the whole real circle.
                    const auto correction = work.function(Function::Atan,
                        work.arithmetic(Kind::Divide, imaginary, real));
                    return work.arithmetic(Kind::Add, signed_half, correction);
                }
                // The correction stays in the principal angular chart throughout the real circle.
                const auto correction = take(apply(Function::Atan2, {imaginary, real}, work.context()));
                return work.arithmetic(Kind::Add, signed_half, correction);
            }();
            result = primitive_sum(work, result, work.arithmetic(Kind::Multiply, term.coefficient, lifted));
        }
        work.input(result);
        return result;
    } catch (const Unsupported &) {
        return std::nullopt;
    }
}

std::optional<PrimitiveParts> trigonometric_coordinate_primitive(RealPrimitiveWork &work,
    const Expression &value, const Expression &x, const Expression &angle, const Expression &slope) {
    const auto sine = work.function(Function::Sin, angle);
    const auto cosine = work.function(Function::Cos, angle);
    for (const auto coordinate : {Function::Cos, Function::Sin}) {
        const auto direction = coordinate == Function::Cos ? work.negative(sine) : cosine;
        if (!known(work, direction, Property::Nonzero)) continue;
        const auto t = take(detail::fresh_variable("_primitive_t", {&value, &x}, work.execution()));
        RealPrimitiveWork inner(work.context(), &work);
        inner.variable(t);
        const auto range = inner.arithmetic(Kind::Subtract, inner.one(),
            inner.arithmetic(Kind::Multiply, t, t));
        inner.require(range, Property::Positive);
        const auto root = inner.function(Function::Sqrt, range);
        const auto transformed = [&](const Expression &complement) {
            const auto s = coordinate == Function::Sin ? t : complement;
            const auto c = coordinate == Function::Cos ? t : complement;
            const auto body = trig_replace(inner, value, x, [&](Function function) {
                switch (function) {
                case Function::Sin: return s;
                case Function::Cos: return c;
                case Function::Tan: return inner.arithmetic(Kind::Divide, s, c);
                case Function::Cot: return inner.arithmetic(Kind::Divide, c, s);
                case Function::Sec: return inner.arithmetic(Kind::Divide, inner.one(), c);
                case Function::Csc: return inner.arithmetic(Kind::Divide, inner.one(), s);
                default: throw Unsupported{};
                }
            });
            return inner.arithmetic(Kind::Divide, body,
                coordinate == Function::Cos ? inner.negative(s) : c);
        };
        const auto integrand = transformed(root);
        // The transformed source domain supplies the divisor premises used by parity.
        inner.input(integrand);
        // Equal orientations give one real differential on the sine/cosine coordinate.
        const auto reflected = transformed(inner.negative(root));
        const auto parity = [&] {
            detail::AssumptionScope scope(inner.context(), inner.conditions());
            return take(semantics::equivalent(integrand, reflected, inner.context()));
        }();
        if (parity.verdict() != semantics::Verdict::Proven || !parity.conditions().empty()) continue;
        const auto reduced = [&] {
            detail::AssumptionScope chart(inner.context(), inner.conditions());
            return take(algebra::cancel(integrand, inner.context()));
        }();
        for (const auto &condition : reduced.conditions()) inner.append(condition);
        auto parts = inner.primitive_parts(inner.normal(reduced.expression()), t);
        const auto *solved = detail::number(parts.primitive);
        const auto *remainder = detail::number(parts.remainder);
        if (solved && solved->is_zero() && (!remainder || !remainder->is_zero())) continue;
        const auto back = coordinate == Function::Cos ? cosine : sine;
        work.require(slope, Property::Nonzero);
        const auto replacement = take(rule(t, back, work.context()));
        for (const auto &condition : inner.conditions()) {
            auto bound = take(semantics::substitute(condition, replacement, work.context()));
            if (!bound.scope && bound.property != Property::Periodic) bound.subject = work.normal(bound.subject);
            work.append(bound);
        }
        parts.primitive = work.arithmetic(Kind::Divide, work.substitute(parts.primitive, t, back), slope);
        parts.remainder = work.arithmetic(Kind::Multiply, work.substitute(parts.remainder, t, back), direction);
        return parts;
    }
    return std::nullopt;
}

} // namespace

bool certify_radical_nonzero(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable, std::vector<Expression> *norms) {
    detail::AssumptionScope scope(work.context(), work.conditions());
    try {
        semantics::detail::ScopedFacts facts(work.context());
        RealPrimitiveWork search(work.context(), &work);
        const auto fraction = take(semantics::detail::rational_form(value, work.context()));
        if (!fraction) return false;
        for (const auto &condition : fraction->conditions)
            if (!known(work, condition)) return false;
        const auto &numerator = fraction->numerator;
        std::vector<Expression> roots;
        bool coordinate_root = false;
        coordinate_replace(search, numerator, [&](const Expression &source) -> std::optional<Expression> {
            if (source.function() != Function::Sqrt) return std::nullopt;
            if (search.depends(source, variable)) {
                coordinate_root = true;
                return std::nullopt;
            }
            for (const auto &old : roots) if (same_structure(old, source)) return source;
            take(search.execution().terms(roots.size() + 1));
            roots.push_back(source);
            return source;
        });
        if ((roots.empty() && !coordinate_root) || !known(work, value, Property::Finite)) return false;
        // A square norm covers the repeated-root parameter chart.
        for (std::size_t i = 0; i < std::max<std::size_t>(1, roots.size()); ++i) {
            RealPrimitiveWork trial(work.context(), &work);
            const auto conjugate = roots.empty() ? numerator : coordinate_replace(trial, numerator,
                [&](const Expression &source) -> std::optional<Expression> {
                    if (!same_structure(source, roots[i])) return std::nullopt;
                    return take(detail::make_compound(Kind::Negate, {roots[i]}, 0, 0, 0, trial.execution()));
                });
            if (!roots.empty() && !known(work, conjugate, Property::Finite)) continue;
            const auto product = take(detail::make_compound(Kind::Multiply,
                {numerator, conjugate}, 0, 0, 0, trial.execution()));
            // A common numerator is sufficient only on the original divisor domain.
            const auto numerator = trial.primitive_normal(product, true);
            bool certified = true;
            for (const auto &condition : trial.conditions())
                if (!known(work, condition)) { certified = false; break; }
            if (!certified) continue;
            if (norms)
                for (const auto &old : *norms) {
                    work.step();
                    if (same_structure(old, numerator)) return true;
                }
            auto ring = take(algebra::algebraize({numerator}, {},
                algebra::AlgebraizationPolicy::PolynomialAtoms, work.context()));
            if (!ring) continue;
            for (const auto &condition : ring->conditions)
                if (!known(work, condition)) { certified = false; break; }
            if (!certified) continue;
            const auto factors = take(algebra::factor_multivariate(ring->expressions.front(),
                ring->variables, algebra::MonomialOrder::Lex, work.context()));
            if (!factors || !known(work, factors->coefficient, Property::Nonzero)) continue;
            const auto nonzero = [&](const Expression &factor) {
                const auto restored = take(lmcas::substitute(factor, ring->restoration, work.context()));
                if (known(work, restored, Property::Nonzero)) return true;
                if (!known(work, variable, Property::Real) || !known(work, restored, Property::Finite))
                    return false;
                std::vector<Expression> radicals;
                coordinate_replace(search, restored, [&](const Expression &source) -> std::optional<Expression> {
                    if (source.function() != Function::Sqrt || !search.depends(source, variable))
                        return std::nullopt;
                    for (const auto &old : radicals) if (same_structure(old, source)) return source;
                    take(search.execution().terms(radicals.size() + 1));
                    radicals.push_back(source);
                    return source;
                });
                for (const auto &radical : radicals) {
                    RealPrimitiveWork contact(work.context(), &work);
                    const auto conjugate = coordinate_replace(contact, restored,
                        [&](const Expression &source) -> std::optional<Expression> {
                            if (!same_structure(source, radical)) return std::nullopt;
                            return take(detail::make_compound(Kind::Negate, {radical}, 0, 0, 0,
                                contact.execution()));
                        });
                    if (!known(work, conjugate, Property::Finite)) continue;
                    const auto product = take(detail::make_compound(Kind::Multiply,
                        {restored, conjugate}, 0, 0, 0, contact.execution()));
                    const auto norm = contact.primitive_normal(product, true);
                    std::vector<Expression> contacts{norm};
                    const auto atoms = take(algebra::algebraize({norm}, {},
                        algebra::AlgebraizationPolicy::PolynomialAtoms, work.context()));
                    if (atoms && std::all_of(atoms->conditions.begin(), atoms->conditions.end(),
                            [&](const auto &condition) { return known(work, condition); })) {
                        const auto factors = take(algebra::factor_multivariate(atoms->expressions.front(),
                            atoms->variables, algebra::MonomialOrder::Lex, work.context()));
                        if (factors && known(work, factors->coefficient, Property::Nonzero)) {
                            contacts.clear();
                            contacts.push_back(take(lmcas::substitute(factors->remaining_cofactor,
                                atoms->restoration, work.context())));
                            for (const auto &factor : factors->factors) {
                                take(work.execution().terms(contacts.size() + 1));
                                contacts.push_back(take(lmcas::substitute(factor.expression,
                                    atoms->restoration, work.context())));
                            }
                        }
                    }
                    // Conjugation can introduce zero contacts; check the original factor at each one.
                    bool nonvanishing = true;
                    for (const auto &zero : contacts) {
                        if (known(work, zero, Property::Nonzero)) continue;
                        if (!work.depends(zero, variable)) {
                            const auto parameters = take(free_variables(zero, work.context()));
                            if (parameters.size() == 1) {
                                try {
                                    PolynomialWork parameter(parameters.front(), CoefficientDomain::Symbolic, work.context());
                                    auto coefficients = parameter.input(zero);
                                    if (!coefficients.empty() && detail::number(coefficients.back())) {
                                        const auto monic = parameter.output(parameter.monic(
                                            std::move(coefficients), CoefficientDomain::Symbolic));
                                        if (known(work, monic, Property::Nonzero) &&
                                            std::all_of(parameter.conditions().begin(), parameter.conditions().end(),
                                                [&](const auto &condition) { return known(work, condition); })) continue;
                                    }
                                } catch (const Unsupported &) {}
                            }
                        }
                        const auto affine = take(algebra::coefficients(zero, variable,
                            CoefficientDomain::Symbolic, work.context()));
                        if (affine && affine->coefficients.size() == 2 &&
                            known(work, affine->coefficients[0], Property::Nonzero) &&
                            known(work, radical, Property::Real) &&
                            std::all_of(affine->conditions.begin(), affine->conditions.end(),
                                [&](const auto &condition) { return known(work, condition); })) {
                            // A zero slope gives a nonzero constant, so every contact is on this chart.
                            if (known(work, affine->coefficients[1], Property::Zero)) continue;
                            const std::vector<semantics::Condition> regular{
                                {affine->coefficients[1], Property::Nonzero}};
                            detail::AssumptionScope slope(work.context(), regular);
                            semantics::detail::ScopedFacts slope_facts(work.context());
                            RealPrimitiveWork point_work(work.context(), &work);
                            const auto point = point_work.arithmetic(Kind::Divide,
                                point_work.negative(affine->coefficients[0]), affine->coefficients[1]);
                            const auto radicand = point_work.substitute(take(radical.child(0)), variable, point);
                            const std::vector<semantics::Condition> real_contact{{radicand, Property::Nonnegative}};
                            detail::AssumptionScope source(work.context(), real_contact);
                            std::optional<semantics::detail::ScopedFacts> source_facts;
                            try {
                                source_facts.emplace(work.context());
                            } catch (const Failure &failure) {
                                if (failure.code == ErrorCode::ConflictingRules) continue;
                                throw;
                            }
                            const auto value = point_work.primitive_normal(
                                point_work.substitute(restored, variable, point), true);
                            if (known(point_work, value, Property::Nonzero) &&
                                std::all_of(point_work.conditions().begin(), point_work.conditions().end(),
                                    [&](const auto &condition) { return known(work, condition); })) continue;
                            nonvanishing = false;
                            break;
                        }
                        const auto points = contact.primitive_zeros(zero, variable);
                        if (!points) { nonvanishing = false; break; }
                        for (const auto &point : *points) {
                            if (!known(work, point, Property::Real) ||
                                !known(work, contact.substitute(restored, variable, point), Property::Nonzero)) {
                                nonvanishing = false;
                                break;
                            }
                        }
                        if (!nonvanishing) break;
                    }
                    if (!nonvanishing) continue;
                    for (const auto &condition : contact.conditions())
                        if (!known(work, condition)) { nonvanishing = false; break; }
                    if (nonvanishing) return true;
                }
                return false;
            };
            if (!nonzero(factors->remaining_cofactor)) continue;
            for (const auto &factor : factors->factors)
                if (!nonzero(factor.expression)) { certified = false; break; }
            if (certified) {
                if (norms) {
                    take(work.execution().terms(norms->size() + 1));
                    norms->push_back(numerator);
                }
                return true;
            }
        }
    } catch (const Unsupported &) {
    } catch (const Failure &failure) {
        if (failure.code != ErrorCode::Domain) throw;
    }
    return false;
}

std::optional<Expression> RealPrimitiveWork::reciprocal_primitive(
    const Expression &value, const Expression &variable) {
    const bool quotient = value.kind() == Kind::Divide;
    if (!quotient && !same_structure(take(value.child(1)), take(integer(-1, context()))))
        return std::nullopt;
    const auto numerator = quotient ? take(value.child(0)) : one_;
    const auto denominator = take(value.child(quotient ? 1 : 0));
    if (numerator.quantity() || denominator.quantity() || depends(numerator, variable)) return std::nullopt;
    const auto scaled = [&](Expression result) {
        if (same_structure(numerator, one_)) return result;
        domain(numerator);
        return take(multiply(numerator, std::move(result), context()));
    };
    if (auto primitive = harmonic_reciprocal(*this, denominator, variable))
        return scaled(std::move(*primitive));
    if (denominator.kind() != Kind::Multiply) return std::nullopt;
    auto linear = take(denominator.child(0)), root = take(denominator.child(1));
    if (linear.function() == Function::Sqrt) std::swap(linear, root);
    if (root.function() != Function::Sqrt || root.quantity() || linear.quantity()) return std::nullopt;
    const auto q = take(root.child(0));
    if (q.quantity()) return std::nullopt;
    PolynomialWork polynomial(variable, CoefficientDomain::Symbolic, context());
    const auto l = polynomial.input(linear);
    if (l.size() != 2) return std::nullopt;
    const auto coefficients = polynomial.input(q);
    if (coefficients.size() < 2 || coefficients.size() > 3) return std::nullopt;
    domain(linear);
    domain(q);
    require_nonzero(linear);
    require(q, Property::Positive);
    for (const auto &condition : polynomial.premises()) append(condition);
    detail::AssumptionScope scope(context(), conditions_);
    const auto &r = l[0], &p = l[1], &c = coefficients[0], &b = coefficients[1];
    const auto &a = coefficients.size() == 3 ? coefficients[2] : zero_;
    const auto two = count(*this, 2);
    const auto mul = [&](const Expression &x, const Expression &y) { return arithmetic(Kind::Multiply, x, y); };
    const auto sub = [&](const Expression &x, const Expression &y) { return arithmetic(Kind::Subtract, x, y); };
    // For L=px+r and Q=ax²+bx+c, v=(2pQ-LQ')/(2 sqrt(Q)) satisfies
    // v'=(v²-H)/(L sqrt(Q)), 4Q(v²-H)=(b²-4ac)L². Thus the chart
    // has no extra poles; on a square stratum v is constant on each ray.
    const auto h = arithmetic(Kind::Add, mul(r, sub(mul(a, r), mul(b, p))), mul(c, mul(p, p)));
    const auto discriminant = sub(mul(b, b), mul(count(*this, 4), mul(a, c)));
    const auto k = sub(mul(two, mul(p, c)), mul(b, r));
    const auto y = arithmetic(Kind::Add, mul(sub(mul(b, p), mul(two, mul(a, r))), variable), k);
    const auto twice = take(multiply(two, root, context()));
    const auto select = [&](const semantics::Condition &condition, const auto &yes, const auto &no) {
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != semantics::Verdict::Undetermined)
            return proof.verdict() == semantics::Verdict::Proven ? yes() : no();
        return take(piecewise({{yes(), predicate(*this, condition)}}, no(), context()));
    };
    const auto log_ratio = [&](const Expression &divisor) {
        const auto ratio = take(divide(linear, divisor, context()));
        return take(apply(Function::Ln, take(apply(Function::Abs, ratio, context())), context()));
    };
    const auto square = [&] {
        const auto distinct = [&] {
            return take(divide(take(multiply(twice, log_ratio(root), context())), y, context()));
        };
        // H=0 on this stratum iff Q is a multiple of L².
        if (known(*this, k, Property::Nonzero)) return distinct();
        return select({h, Property::Zero}, [&] {
            return select({p, Property::Zero}, [&] {
                return take(divide(variable, denominator, context()));
            }, [&] {
                return take(divide(negative(one_), take(multiply(p, root, context())), context()));
            });
        }, distinct);
    };
    const auto regular = [&] {
        return select({h, Property::Positive}, [&] {
            const auto s = take(apply(Function::Sqrt, h, context()));
            const auto divisor = take(add(y, take(multiply(twice, s, context())), context()));
            return take(divide(log_ratio(divisor), s, context()));
        }, [&] {
            return select({h, Property::Zero}, [&] {
                return take(divide(take(negate(twice, context())), y, context()));
            }, [&] {
                const auto s = take(apply(Function::Sqrt, negative(h), context()));
                const auto ratio = take(divide(y, take(multiply(twice, s, context())), context()));
                return take(divide(take(apply(Function::Atan, ratio, context())), s, context()));
            });
        });
    };
    return scaled(select({discriminant, Property::Zero}, square, regular));
}

std::optional<PrimitiveParts> trigonometric_primitive(RealPrimitiveWork &work,
    const Expression &value, const Expression &x) {
    std::optional<TrigArgument> argument;
    if (!trig_argument(work, value, x, argument) || !argument) return std::nullopt;
    const auto slope = work.differentiate(argument->value, x);
    if (work.depends(slope, x) || work.is_zero(slope)) return std::nullopt;
    if (known(work, argument->value, Property::Real) && known(work, slope, Property::Real)) {
        // A compact generator keeps sine/cosine powers out of the half-angle denominator.
        if (argument->chart == TrigChart::HalfAngle) {
            RealPrimitiveWork compact(work.context(), &work);
            try {
                if (auto parts = compound_substitution(compact, value, x)) {
                    for (const auto &condition : compact.conditions()) work.append(condition);
                    return parts;
                }
            } catch (const Unsupported &) {
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
            }
        }
        RealPrimitiveWork coordinate(work.context(), &work);
        try {
            if (auto parts = trigonometric_coordinate_primitive(coordinate, value, x, argument->value, slope)) {
                for (const auto &condition : coordinate.conditions()) work.append(condition);
                return parts;
            }
        } catch (const Unsupported &) {
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
    }
    const auto t = take(detail::fresh_variable("_primitive_t", {&value, &x}, work.execution()));
    RealPrimitiveWork inner(work.context(), &work);
    inner.variable(t);
    // Tan and cot coordinates lower the rational degree and retain their source poles.
    const auto transformed = trig_replace(inner, value, x, [&](Function function) {
        if (argument->chart != TrigChart::HalfAngle)
            return (argument->chart == TrigChart::Tangent) == (function == Function::Tan) ? t :
                inner.arithmetic(Kind::Divide, inner.one(), t);
        const auto square = inner.arithmetic(Kind::Multiply, t, t);
        const auto plus = inner.arithmetic(Kind::Add, inner.one(), square);
        const auto minus = inner.arithmetic(Kind::Subtract, inner.one(), square);
        const auto twice = inner.arithmetic(Kind::Multiply, count(inner, 2), t);
        switch (function) {
        case Function::Sin: return inner.arithmetic(Kind::Divide, twice, plus);
        case Function::Cos: return inner.arithmetic(Kind::Divide, minus, plus);
        case Function::Tan: return inner.arithmetic(Kind::Divide, twice, minus);
        case Function::Cot: return inner.arithmetic(Kind::Divide, minus, twice);
        case Function::Sec: return inner.arithmetic(Kind::Divide, plus, minus);
        case Function::Csc: return inner.arithmetic(Kind::Divide, plus, twice);
        default: throw Unsupported{};
        }
    });
    const auto numerator = argument->chart == TrigChart::HalfAngle ? count(inner, 2) :
        argument->chart == TrigChart::Tangent ? inner.one() : inner.negative(inner.one());
    const auto jacobian = inner.arithmetic(Kind::Divide, numerator,
        inner.arithmetic(Kind::Add, inner.one(), inner.arithmetic(Kind::Multiply, t, t)));
    const auto integrand = inner.arithmetic(Kind::Multiply, transformed, jacobian);
    PrimitiveParts parts = [&] {
        RealPrimitiveWork rational(work.context(), &inner);
        rational.variable(t);
        try {
            auto candidate = rational_parts(rational, integrand, t);
            for (const auto &condition : rational.conditions()) inner.append(condition);
            return candidate;
        } catch (const Unsupported &) {}
        if (!known(work, argument->value, Property::Real) || !known(work, slope, Property::Real))
            throw Unsupported{};
        detail::AssumptionScope coordinate(work.context(), t, BindingDomain::Real);
        return inner.primitive_parts(integrand, t);
    }();
    const auto coordinate = argument->chart == TrigChart::HalfAngle ?
        work.arithmetic(Kind::Divide, argument->value, count(work, 2)) : argument->value;
    if (argument->chart == TrigChart::HalfAngle && inner.is_zero(parts.remainder)) {
        RealPrimitiveWork pullback(work.context(), &work);
        if (auto primitive = half_angle_pullback(pullback, parts.primitive, t, argument->value)) {
            for (const auto &condition : inner.conditions())
                if (!inner.depends(condition.subject, t)) pullback.append(condition);
            pullback.require(slope, Property::Nonzero);
            const auto result = pullback.arithmetic(Kind::Divide, *primitive, slope);
            for (const auto &condition : pullback.conditions()) work.append(condition);
            return PrimitiveParts{result, work.zero()};
        }
    }
    const auto back = work.function(argument->chart == TrigChart::Cotangent ? Function::Cot : Function::Tan,
        coordinate);
    work.require(slope, Property::Nonzero);
    work.require(work.function(argument->chart == TrigChart::Cotangent ? Function::Sin : Function::Cos,
        coordinate), Property::Nonzero);
    const auto replacement = take(rule(t, back, work.context()));
    for (const auto &condition : inner.conditions()) {
        auto bound = take(semantics::substitute(condition, replacement, work.context()));
        if (!bound.scope && bound.property != Property::Periodic) bound.subject = work.normal(bound.subject);
        work.append(bound);
    }
    // Atan(t) is the chart angle (negated for cot), up to a local constant.
    parts.primitive = work.substitute(parts.primitive, work.function(Function::Atan, t),
        argument->chart == TrigChart::Cotangent ? work.negative(coordinate) : coordinate);
    parts.primitive = work.arithmetic(Kind::Divide, work.substitute(parts.primitive, t, back), slope);
    parts.remainder = work.arithmetic(Kind::Divide, work.substitute(parts.remainder, t, back),
        work.substitute(jacobian, t, back));
    return parts;
}

std::optional<PrimitiveParts> fractional_primitive(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable) {
    detail::AssumptionScope source_scope(work.context(), work.conditions());
    for (const auto &base : root_bases(work, value)) {
        RealPrimitiveWork recognition(work.context(), &work);
        const bool absolute = base.function() == Function::Abs;
        const auto z = absolute ? take(base.child(0)) : base;
        PolynomialWork affine(variable, CoefficientDomain::Symbolic, work.context());
        Coefficients coefficients;
        try { coefficients = affine.input(z); }
        catch (const Unsupported &) { continue; }
        if (coefficients.size() > 2 || !work.depends(z, variable)) continue;
        const auto a = coefficients.size() < 2 ? work.zero() : coefficients[1];
        const auto b = coefficients.empty() ? work.zero() : coefficients[0];
        if (recognition.is_zero(a)) {
            const auto constant = work.substitute(value, z, b);
            auto parts = recognition.primitive_parts(constant, variable);
            if (progressed(parts)) return parts;
            continue;
        }
        auto index = work.one();
        bool signed_coordinate = false;
        const auto collect = [&](const auto &self, const Expression &source) -> void {
            detail::Recursion recursion(work.execution());
            if (!recursion) throw recursion.error();
            work.step();
            if (source.binding_scope() || source.precision()) return;
            if (absolute && source.function() == Function::Sign && same_structure(take(source.child(0)), z))
                signed_coordinate = true;
            if (const auto exponent = root_power(work, source);
                exponent && same_structure(root_base(work, source), base))
                index = take(numbers::lcm(index, exponent->denominator, work.context()));
            for (std::size_t i = 0; i < source.child_count(); ++i) self(self, take(source.child(i)));
        };
        collect(collect, value);
        // Signed odd roots provide one real coordinate across both signs.
        // Unsigned fractional powers retain their sign charts.
        if (absolute && take(numbers::divmod(index, count(work, 2), work.context())).remainder.number_properties()->zero)
            continue;
        const auto t = take(detail::fresh_variable("_primitive_t", {&value, &variable}, work.execution()));
        std::vector<PiecewiseBranch> primitives, remainders;
        bool any = false;
        bool complete = true;
        std::optional<PrimitiveParts> selected;
        std::vector<semantics::Condition> selected_conditions;
        for (const int sign : {0, 1, -1}) {
            const bool signed_chart = sign == 0;
            if (signed_chart && !signed_coordinate) continue;
            if (!absolute && sign < 0) break;
            RealPrimitiveWork trial(work.context(), &work);
            bool possible = false;
            try {
                trial.input(value);
                std::vector<semantics::Condition> guards;
                if (absolute && !signed_chart) {
                    const semantics::Condition side{sign > 0 ? z : trial.negative(z), Property::Nonnegative};
                    if (!known(trial, side)) guards.push_back(side);
                    trial.append(side);
                }
                if (!known(trial, a, Property::Nonzero)) guards.push_back({a, Property::Nonzero});
                for (const auto &guard : guards) trial.append(guard);
                possible = true;
                if (!absolute) trial.require(z, Property::Nonnegative);
                detail::AssumptionScope chart_scope(work.context(), trial.conditions());
                RealPrimitiveWork search(work.context(), &trial);
                search.variable(t);
                if (!signed_chart) search.require(t, Property::Positive);
                detail::AssumptionScope coordinate_scope(work.context(), search.conditions());
                const auto tn = search.arithmetic(Kind::Power, t, index);
                const auto inverse = search.arithmetic(Kind::Divide,
                    search.arithmetic(Kind::Subtract, sign >= 0 ? tn : search.negative(tn), b), a);
                const auto coordinate_root = signed_chart ? search.function(Function::Abs, t) : t;
                auto transformed = root_replace(search, value, base, coordinate_root, index);
                if (absolute) {
                    transformed = search.substitute(transformed, search.function(Function::Sign, z),
                        signed_chart ? search.function(Function::Sign, t) : take(integer(sign, work.context())));
                    transformed = search.substitute(transformed, base,
                        signed_chart ? search.arithmetic(Kind::Power, coordinate_root, index) : tn);
                }
                transformed = search.substitute(transformed, variable, inverse);
                const auto jacobian = search.arithmetic(Kind::Divide,
                    search.arithmetic(Kind::Multiply, sign >= 0 ? index : search.negative(index),
                        search.arithmetic(Kind::Power, t, search.arithmetic(Kind::Subtract, index, search.one()))), a);
                const auto differential = search.primitive_normal(
                    search.arithmetic(Kind::Multiply, transformed, jacobian));
                if (signed_chart) {
                    const auto branch_free = [&](const auto &self, const Expression &node) -> bool {
                        detail::Recursion recursion(work.execution());
                        if (!recursion) throw recursion.error();
                        work.step();
                        if (node.binding_scope() || node.precision()) return !search.depends(node, t);
                        if ((node.function() == Function::Sign || node.function() == Function::Abs) &&
                            search.depends(node, t)) return false;
                        for (std::size_t i = 0; i < node.child_count(); ++i)
                            if (!self(self, take(node.child(i)))) return false;
                        return true;
                    };
                    if (!branch_free(branch_free, differential)) continue;
                }
                RealPrimitiveWork inner(work.context(), &trial);
                inner.variable(t);
                if (!signed_chart) inner.require(t, Property::Nonnegative);
                auto parts = inner.primitive_parts(differential, t);
                if (!progressed(parts)) { if (!signed_chart) complete = false; continue; }
                auto back = trial.arithmetic(Kind::Power, base,
                    trial.arithmetic(Kind::Divide, trial.one(), index));
                if (signed_chart)
                    back = trial.arithmetic(Kind::Multiply, trial.function(Function::Sign, z), back);
                parts.primitive = trial.primitive_normal(trial.substitute(parts.primitive, t, back));
                if (absolute) parts.primitive = anchor_primitive(trial, parts.primitive, value, variable,
                    trial.arithmetic(Kind::Divide, trial.negative(b), a));
                if (!inner.is_zero(parts.remainder)) {
                    RealPrimitiveWork pullback(work.context(), &trial);
                    pullback.require(back, Property::Nonzero);
                    parts.remainder = pullback.primitive_normal(pullback.arithmetic(Kind::Divide,
                        pullback.substitute(parts.remainder, t, back),
                        pullback.substitute(jacobian, t, back)));
                }
                // The inverse-map certificate is polynomial and has no
                // nonzero-Jacobian premise at a stationary source point.
                RealPrimitiveWork certificate(work.context(), &trial);
                const auto returned = certificate.substitute(inverse, t, back);
                if (!certificate.primitive_identity(returned, variable)) {
                    if (!signed_chart) complete = false;
                    continue;
                }
                if (guards.empty()) {
                    selected = std::move(parts);
                    selected_conditions = trial.release_conditions();
                    break;
                }
                auto guard = predicate(work, guards.front());
                for (std::size_t i = 1; i < guards.size(); ++i)
                    guard = take(relations::logical_and(guard, predicate(work, guards[i]), work.context()));
                primitives.push_back({parts.primitive, guard});
                remainders.push_back({parts.remainder, guard});
                any = true;
                if (signed_chart) break;
            } catch (const Unsupported &) {
                if (!signed_chart) complete = false;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                if (possible && !signed_chart) complete = false;
            }
        }
        if (selected) {
            for (const auto &condition : selected_conditions) work.append(condition);
            if (!absolute) work.require(z, Property::Nonnegative);
            return selected;
        }
        if (any) {
            // a=0 is a genuine constant degeneration, not a forbidden slope.
            if (!known(work, a, Property::Nonzero)) {
                RealPrimitiveWork zero(work.context(), &work);
                try {
                    zero.append({a, Property::Zero});
                    detail::AssumptionScope zero_scope(work.context(), zero.conditions());
                    const auto degenerate = zero.primitive_normal(work.substitute(value, z, b));
                    auto parts = zero.primitive_parts(degenerate, variable);
                    const auto guard = predicate(work, {a, Property::Zero});
                    primitives.push_back({parts.primitive, guard});
                    remainders.push_back({parts.remainder, guard});
                } catch (const Unsupported &) {
                    complete = false;
                } catch (const Failure &failure) {
                    if (failure.code != ErrorCode::Domain) throw;
                    complete = false;
                }
            }
            if (!absolute) work.require(z, Property::Nonnegative);
            bool zero = complete;
            for (const auto &branch : remainders) zero &= work.is_zero(branch.value);
            auto primitive = take(piecewise(std::move(primitives), std::nullopt, work.context()));
            if (zero) return PrimitiveParts{std::move(primitive), work.zero()};
            auto remainder = take(piecewise(std::move(remainders), value, work.context()));
            return PrimitiveParts{std::move(primitive), std::move(remainder)};
        }
    }
    return std::nullopt;
}

std::optional<PrimitiveParts> quadratic_root_primitive(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable) {
    LMCAS_PROFILE_SCOPE(RadicalPrimitive);
    detail::AssumptionScope source_scope(work.context(), work.conditions());
    for (const auto &base : root_bases(work, value)) {
        if (!work.depends(base, variable)) continue;
        const auto rooted = [&](const auto &self, const Expression &source) -> bool {
            detail::Recursion recursion(work.execution());
            if (!recursion) throw recursion.error();
            work.step();
            if (source.binding_scope() || source.precision()) return false;
            if (root_power(work, source)) {
                const auto argument = root_base(work, source);
                if (same_structure(argument, base) || work.equal(argument, base)) return true;
            }
            for (std::size_t i = 0; i < source.child_count(); ++i)
                if (self(self, take(source.child(i)))) return true;
            return false;
        };
        const auto compatible = [&](const auto &self, const Expression &source) -> bool {
            detail::Recursion recursion(work.execution());
            if (!recursion) throw recursion.error();
            work.step();
            if (source.binding_scope() || source.precision()) return true;
            if (source.function() && source.function() != Function::Sqrt &&
                source.function() != Function::Abs && source.function() != Function::Sign &&
                work.depends(source, variable) && !rooted(rooted, source)) return false;
            for (std::size_t i = 0; i < source.child_count(); ++i)
                if (!self(self, take(source.child(i)))) return false;
            return true;
        };
        if (!compatible(compatible, value)) continue;
        const auto t = take(detail::fresh_variable("_primitive_t", {&value, &variable}, work.execution()));
        const auto square = work.arithmetic(Kind::Power, t, count(work, 2));
        const auto root = work.function(Function::Sqrt, base);
        const auto solve_chart = [&](RealPrimitiveWork &trial, const Expression &forward,
                                     const Expression &inverse, const Expression &radical,
                                     const Expression *reduced_differential = nullptr)
            -> std::optional<PrimitiveParts> {
            RealPrimitiveWork search(work.context(), &trial);
            search.variable(t);
            detail::AssumptionScope chart_scope(work.context(), trial.conditions());
            const auto check = search.substitute(base, variable, inverse);
            if (!search.primitive_identity(search.arithmetic(Kind::Power, radical, count(work, 2)), check))
                return std::nullopt;
            const auto differential = reduced_differential ? *reduced_differential : [&] {
                auto transformed = root_replace(search, value, base, radical, count(work, 2));
                transformed = coordinate_replace(search, transformed,
                    [&](const Expression &source) -> std::optional<Expression> {
                        return same_structure(source, variable) ? std::optional<Expression>(inverse) : std::nullopt;
                    }, [](RealPrimitiveWork &target, Expression argument) {
                        return target.primitive_normal(std::move(argument));
                    });
                const auto jacobian = search.differentiate(inverse, t);
                return search.primitive_normal(search.arithmetic(Kind::Multiply, transformed, jacobian));
            }();
            RealPrimitiveWork inner(work.context(), &trial);
            inner.variable(t);
            auto parts = [&] {
                // This differential is auxiliary, not a new source-domain
                // obligation. The pullback receives the whole-source certificate.
                for (const auto domain : {CoefficientDomain::Rational, CoefficientDomain::Symbolic}) {
                    try { return rational_strata(inner, differential, t, domain); }
                    catch (const Unsupported &) {}
                }
                return inner.primitive_parts(differential, t);
            }();
            if (!progressed(parts)) return std::nullopt;
            parts.primitive = coordinate_replace(trial, parts.primitive,
                [&](const Expression &source) -> std::optional<Expression> {
                    return same_structure(source, t) ? std::optional<Expression>(forward) : std::nullopt;
                });
            if (!inner.is_zero(parts.remainder)) {
                RealPrimitiveWork pullback(work.context(), &trial);
                const auto derivative = pullback.differentiate(forward, variable);
                parts.remainder = pullback.primitive_normal(pullback.arithmetic(Kind::Multiply, derivative,
                    pullback.substitute(parts.remainder, t, forward)));
            }
            RealPrimitiveWork certificate(work.context(), &trial);
            if (!certificate.primitive_identity(certificate.substitute(inverse, t, forward), variable) ||
                !certificate.primitive_identity(certificate.substitute(radical, t, forward), root))
                return std::nullopt;
            return parts;
        };
        // A linear-fractional radicand is rationalized before polynomial Euler
        // charts; its inverse is obtained directly from t^2=q(x).
        try {
            RationalProjection projection(variable, work.context(), CoefficientDomain::Symbolic);
            const auto fraction = projection.input(base);
            if (fraction.numerator.size() <= 2 && fraction.denominator.size() == 2) {
                const auto coefficient = [&](const Coefficients &values, std::size_t i) {
                    return i < values.size() ? values[i] : work.zero();
                };
                const auto alpha = coefficient(fraction.numerator, 1), beta = coefficient(fraction.numerator, 0);
                const auto gamma = fraction.denominator[1], delta = fraction.denominator[0];
                const auto determinant = work.arithmetic(Kind::Subtract,
                    work.arithmetic(Kind::Multiply, alpha, delta), work.arithmetic(Kind::Multiply, beta, gamma));
                const auto constant = [&](RealPrimitiveWork &trial) {
                    Expression reduced = trial.zero();
                    if (known(trial, gamma, Property::Nonzero))
                        reduced = trial.function(Function::Sqrt, trial.arithmetic(Kind::Divide, alpha, gamma));
                    else if (known(trial, gamma, Property::Zero))
                        reduced = trial.function(Function::Sqrt, trial.arithmetic(Kind::Divide, beta, delta));
                    else {
                        const auto first = take(apply(Function::Sqrt, take(divide(alpha, gamma, work.context())), work.context()));
                        const auto second = take(apply(Function::Sqrt, take(divide(beta, delta, work.context())), work.context()));
                        reduced = take(piecewise({{first, predicate(work, {gamma, Property::Nonzero})},
                            {second, predicate(work, {delta, Property::Nonzero})}}, std::nullopt, work.context()));
                    }
                    return trial.primitive_parts(root_replace(trial, value, base, reduced, count(work, 2)), variable);
                };
                if (known(work, determinant, Property::Zero)) {
                    RealPrimitiveWork trial(work.context(), &work);
                    auto parts = constant(trial);
                    if (progressed(parts)) return parts;
                    continue;
                }
                RealPrimitiveWork trial(work.context(), &work);
                trial.require(determinant, Property::Nonzero);
                const auto inverse = trial.arithmetic(Kind::Divide,
                    trial.arithmetic(Kind::Subtract, beta, trial.arithmetic(Kind::Multiply, delta, square)),
                    trial.arithmetic(Kind::Subtract, trial.arithmetic(Kind::Multiply, gamma, square), alpha));
                if (auto parts = solve_chart(trial, root, inverse, t)) {
                    if (known(work, determinant, Property::Nonzero)) return parts;
                    RealPrimitiveWork zero(work.context(), &work);
                    zero.append({determinant, Property::Zero});
                    detail::AssumptionScope zero_scope(work.context(), zero.conditions());
                    auto degenerate = constant(zero);
                    const auto nonzero = predicate(work, {determinant, Property::Nonzero});
                    return PrimitiveParts{
                        take(piecewise({{parts->primitive, nonzero}}, degenerate.primitive, work.context())),
                        take(piecewise({{parts->remainder, nonzero}}, degenerate.remainder, work.context()))};
                }
                continue;
            }
        } catch (const Unsupported &) {
        } catch (const Failure &failure) {
            if (failure.code != ErrorCode::Domain) throw;
        }
        PolynomialWork polynomial(variable, CoefficientDomain::Symbolic, work.context());
        Coefficients coefficients;
        try { coefficients = polynomial.input(base); }
        catch (const Unsupported &) { continue; }
        if (coefficients.size() != 3) continue;
        const auto a = coefficients[2], b = coefficients[1], c = coefficients[0];
        // Coefficient denominators can hide an identically zero discriminant.
        const auto discriminant = work.primitive_normal(work.arithmetic(Kind::Subtract,
            work.arithmetic(Kind::Power, b, count(work, 2)),
            work.arithmetic(Kind::Multiply, count(work, 4), work.arithmetic(Kind::Multiply, a, c))));
        std::vector<PiecewiseBranch> primitives, remainders;
        std::optional<PrimitiveParts> unconditional;
        bool complete = true;
        const auto attempt = [&](std::vector<semantics::Condition> guards, const auto &candidate) {
            if (unconditional) return;
            RealPrimitiveWork trial(work.context(), &work);
            bool possible = false;
            try {
                std::vector<semantics::Condition> unresolved;
                for (const auto &guard : guards) {
                    if (!known(trial, guard)) unresolved.push_back(guard);
                    trial.append(guard);
                }
                possible = true;
                detail::AssumptionScope chart_scope(work.context(), trial.conditions());
                auto parts = candidate(trial);
                if (!parts || !progressed(*parts)) { complete = false; return; }
                if (unresolved.empty()) { unconditional = std::move(parts); return; }
                auto guard = predicate(work, unresolved.front());
                for (std::size_t i = 1; i < unresolved.size(); ++i)
                    guard = take(relations::logical_and(guard, predicate(work, unresolved[i]), work.context()));
                primitives.push_back({parts->primitive, guard});
                remainders.push_back({parts->remainder, guard});
            } catch (const Unsupported &) {
                if (possible) complete = false;
            } catch (const Failure &failure) {
                if (failure.code != ErrorCode::Domain) throw;
                if (possible) complete = false;
            }
        };
        const auto zero_discriminant = [&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
            // Retain an explicit real square's factor before completing the square.
            const bool positive_leading = known(trial, a, Property::Positive);
            const bool explicit_square = positive_leading && base.kind() == Kind::Power &&
                same_structure(take(base.child(1)), count(work, 2)) &&
                known(trial, take(base.child(0)), Property::Real);
            const auto scale = explicit_square ? trial.one() :
                trial.function(Function::Sqrt, positive_leading ? a : c);
            const auto linear = explicit_square ? take(base.child(0)) : positive_leading ?
                trial.arithmetic(Kind::Add, variable, trial.arithmetic(Kind::Divide,
                    b, trial.arithmetic(Kind::Multiply, count(work, 2), a))) :
                trial.arithmetic(Kind::Add,
                    trial.arithmetic(Kind::Multiply, b, variable),
                    trial.arithmetic(Kind::Multiply, count(work, 2), c));
            if (!positive_leading && known(trial, b, Property::Zero))
                return trial.primitive_parts(root_replace(trial, value, base, scale, count(work, 2)), variable);
            std::vector<PiecewiseBranch> values, residuals;
            for (const int sign : {1, -1}) {
                RealPrimitiveWork side(work.context(), &trial);
                const semantics::Condition guard{sign > 0 ? linear : side.negative(linear),
                    Property::Nonnegative};
                if (known(side, {guard.subject, guard.property, false})) continue;
                const bool source_side = known(trial, guard);
                side.append(guard);
                if (!feasible(side)) continue;
                detail::AssumptionScope scope(work.context(), side.conditions());
                const auto radical = positive_leading ?
                    side.arithmetic(Kind::Multiply, scale, guard.subject) :
                    side.arithmetic(Kind::Divide, guard.subject,
                        side.arithmetic(Kind::Multiply, count(work, 2), scale));
                auto parts = side.primitive_parts(root_replace(side, value, base, radical, count(work, 2)), variable);
                if (positive_leading || known(trial, b, Property::Nonzero))
                    parts.primitive = anchor_primitive(side, parts.primitive, value, variable,
                        positive_leading ?
                            side.arithmetic(Kind::Divide, side.negative(b),
                                side.arithmetic(Kind::Multiply, count(work, 2), a)) :
                            side.arithmetic(Kind::Divide,
                                side.negative(side.arithmetic(Kind::Multiply, count(work, 2), c)), b));
                if (source_side) return parts;
                values.push_back({parts.primitive, predicate(work, guard)});
                residuals.push_back({parts.remainder, predicate(work, guard)});
            }
            bool zero = true;
            for (const auto &branch : residuals) zero &= trial.is_zero(branch.value);
            return PrimitiveParts{take(piecewise(std::move(values), std::nullopt, work.context())),
                zero ? trial.zero() : take(piecewise(std::move(residuals), value, work.context()))};
        };
        if (known(work, a, Property::Positive)) {
            const auto center = work.arithmetic(Kind::Divide, work.negative(b),
                work.arithmetic(Kind::Multiply, count(work, 2), a));
            const auto height = work.arithmetic(Kind::Divide, work.negative(discriminant),
                work.arithmetic(Kind::Multiply, count(work, 4), a));
            if (known(work, height, Property::Positive)) {
                // A positive minimum gives a positive Euler coordinate.
                // Completing the square keeps composed arguments compact.
                attempt({}, [&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
                    const auto scale = trial.function(Function::Sqrt, a);
                    const auto shifted = trial.arithmetic(Kind::Subtract, variable, center);
                    const auto offset = trial.arithmetic(Kind::Divide,
                        trial.arithmetic(Kind::Subtract, square, height),
                        trial.arithmetic(Kind::Multiply,
                            trial.arithmetic(Kind::Multiply, count(work, 2), scale), t));
                    const auto inverse = trial.arithmetic(Kind::Add, center, offset);
                    return solve_chart(trial, trial.arithmetic(Kind::Add, root,
                        trial.arithmetic(Kind::Multiply, scale, shifted)), inverse,
                        trial.arithmetic(Kind::Subtract, t,
                            trial.arithmetic(Kind::Multiply, scale, offset)));
                });
                if (unconditional) return unconditional;
            }
        }
        // The C>0 chart is regular at x=0 and at A=0. It needs only the
        // coordinate discriminant, not separate signs of the leading coefficient.
        const bool positive_constant = known(work, c, Property::Positive);
        if (positive_constant) {
            attempt({{discriminant, Property::Nonzero}},
                [&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
                    const auto scale = trial.function(Function::Sqrt, c);
                    const auto forward = trial.arithmetic(Kind::Divide,
                        trial.arithmetic(Kind::Add, trial.arithmetic(Kind::Multiply, a, variable), b),
                        trial.arithmetic(Kind::Add, root, scale));
                    const auto inverse = trial.arithmetic(Kind::Divide,
                        trial.arithmetic(Kind::Subtract, b, trial.arithmetic(Kind::Multiply,
                            trial.arithmetic(Kind::Multiply, count(work, 2), scale), t)),
                        trial.arithmetic(Kind::Subtract, square, a));
                    std::optional<Expression> differential;
                    if (value.kind() == Kind::Divide && !trial.depends(take(value.child(0)), variable)) {
                        const auto denominator = take(value.child(1));
                        if (denominator.kind() == Kind::Multiply) {
                            for (std::size_t i = 0; i < 2; ++i) {
                                if (!same_structure(take(denominator.child(i)), root)) continue;
                                try {
                                    const auto linear = polynomial.input(take(denominator.child(1 - i)));
                                    if (linear.empty() || linear.size() > 2) continue;
                                    const auto p = linear.size() == 2 ? linear[1] : trial.zero();
                                    const auto r = linear[0];
                                    // dx/sqrt(q)=-2 dt/(t^2-a); the affine
                                    // denominator cancels the same chart divisor.
                                    const auto divisor = trial.arithmetic(Kind::Add,
                                        trial.arithmetic(Kind::Multiply, r, trial.arithmetic(Kind::Subtract, square, a)),
                                        trial.arithmetic(Kind::Multiply, p, trial.arithmetic(Kind::Subtract, b,
                                            trial.arithmetic(Kind::Multiply, count(work, 2),
                                                trial.arithmetic(Kind::Multiply, scale, t)))));
                                    differential = trial.arithmetic(Kind::Divide,
                                        trial.arithmetic(Kind::Multiply, trial.negative(count(work, 2)),
                                            take(value.child(0))), divisor);
                                    break;
                                } catch (const Unsupported &) {}
                            }
                        }
                    }
                    return solve_chart(trial, forward, inverse,
                        trial.arithmetic(Kind::Add, scale, trial.arithmetic(Kind::Multiply, t, inverse)),
                        differential ? &*differential : nullptr);
                });
            attempt({{discriminant, Property::Zero}}, zero_discriminant);
        } else {
        attempt({{a, Property::Zero}}, [&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
            const auto linear = trial.arithmetic(Kind::Add, trial.arithmetic(Kind::Multiply, b, variable), c);
            const auto reduced = root_replace(trial, value, base,
                trial.function(Function::Sqrt, linear), count(work, 2));
            return trial.primitive_parts(reduced, variable);
        });
        attempt({{a, Property::Positive}, {discriminant, Property::Zero}}, zero_discriminant);
        attempt({{a, Property::Positive}, {discriminant, Property::Nonzero}},
            [&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
                const auto scale = trial.function(Function::Sqrt, a);
                const auto inverse = trial.arithmetic(Kind::Divide, trial.arithmetic(Kind::Subtract, square, c),
                    trial.arithmetic(Kind::Add, trial.arithmetic(Kind::Multiply,
                        trial.arithmetic(Kind::Multiply, count(work, 2), scale), t), b));
                return solve_chart(trial, trial.arithmetic(Kind::Add, root,
                    trial.arithmetic(Kind::Multiply, scale, variable)), inverse,
                    trial.arithmetic(Kind::Subtract, t, trial.arithmetic(Kind::Multiply, scale, inverse)));
            });
        attempt({{work.negative(a), Property::Positive}, {c, Property::Positive}},
            [&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
                const auto scale = trial.function(Function::Sqrt, c);
                const auto forward = trial.arithmetic(Kind::Divide,
                    trial.arithmetic(Kind::Add, trial.arithmetic(Kind::Multiply, a, variable), b),
                    trial.arithmetic(Kind::Add, root, scale));
                const auto inverse = trial.arithmetic(Kind::Divide,
                    trial.arithmetic(Kind::Subtract, b, trial.arithmetic(Kind::Multiply,
                        trial.arithmetic(Kind::Multiply, count(work, 2), scale), t)),
                    trial.arithmetic(Kind::Subtract, square, a));
                return solve_chart(trial, forward, inverse,
                    trial.arithmetic(Kind::Add, scale, trial.arithmetic(Kind::Multiply, t, inverse)));
            });
        attempt({{work.negative(a), Property::Positive}, {c, Property::Positive, false},
                    {discriminant, Property::Positive}},
            [&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
                const auto center = trial.arithmetic(Kind::Divide, trial.negative(b),
                    trial.arithmetic(Kind::Multiply, count(work, 2), a));
                const auto height = trial.arithmetic(Kind::Divide, trial.negative(discriminant),
                    trial.arithmetic(Kind::Multiply, count(work, 4), a));
                trial.require(height, Property::Positive);
                const auto scale = trial.function(Function::Sqrt, height);
                const auto shifted = trial.arithmetic(Kind::Subtract, variable, center);
                const auto forward = trial.arithmetic(Kind::Divide,
                    trial.arithmetic(Kind::Multiply, a, shifted),
                    trial.arithmetic(Kind::Add, root, scale));
                const auto offset = trial.arithmetic(Kind::Divide,
                    trial.negative(trial.arithmetic(Kind::Multiply,
                        trial.arithmetic(Kind::Multiply, count(work, 2), scale), t)),
                    trial.arithmetic(Kind::Subtract, square, a));
                const auto inverse = trial.arithmetic(Kind::Add, center, offset);
                return solve_chart(trial, forward, inverse,
                    trial.arithmetic(Kind::Add, scale, trial.arithmetic(Kind::Multiply, t, offset)));
            });
        }
        if (unconditional) return unconditional;
        if (!primitives.empty()) {
            bool zero = complete;
            for (const auto &branch : remainders) zero &= work.is_zero(branch.value);
            auto primitive = take(piecewise(std::move(primitives), std::nullopt, work.context()));
            if (zero) return PrimitiveParts{std::move(primitive), work.zero()};
            auto remainder = take(piecewise(std::move(remainders), value, work.context()));
            return PrimitiveParts{std::move(primitive), std::move(remainder)};
        }
    }
    return std::nullopt;
}

Expression rational_tail_primitive(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable) {
    LMCAS_PROFILE_SCOPE(RationalPrimitive);
    auto parts = rational_parts(work, value, variable, CoefficientDomain::Rational, {}, true);
    if (!work.is_zero(parts.remainder)) throw Unsupported{};
    return std::move(parts.primitive);
}

std::optional<PrimitiveParts> rational_primitive(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable) {
    LMCAS_PROFILE_SCOPE(RationalPrimitive);
    work.step();
    detail::AssumptionScope scope(work.context(), work.conditions());
    const auto attempt = [&](const auto &candidate) -> std::optional<PrimitiveParts> {
        RealPrimitiveWork trial(work.context(), &work);
        try {
            auto parts = candidate(trial);
            if (!parts) return std::nullopt;
            for (const auto &condition : trial.conditions()) work.append(condition);
            return parts;
        } catch (const Unsupported &) {
            return std::nullopt;
        } catch (const Failure &failure) {
            if (failure.code == ErrorCode::Domain) return std::nullopt;
            throw;
        }
    };
    if (auto parts = attempt([&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
            if (auto radical = radical_primitive(trial, value, variable))
                return PrimitiveParts{std::move(*radical), trial.zero()};
            return std::nullopt;
        })) return parts;
    for (const auto domain : {CoefficientDomain::Rational, CoefficientDomain::Symbolic})
        if (auto parts = attempt([&](RealPrimitiveWork &trial) -> std::optional<PrimitiveParts> {
                return rational_strata(trial, value, variable, domain);
            })) return parts;
    if (auto parts = attempt([&](RealPrimitiveWork &trial) {
            return exponential_primitive(trial, value, variable);
        })) return parts;
    return std::nullopt;
}
} // namespace lmcas::calculus::primitive_detail
