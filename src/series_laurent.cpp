#include <lmcas/expansions.hpp>
#include <lmcas/rules.hpp>

#include "differentiation_internal.hpp"
#include "rational_projection.hpp"
#include "series_internal.hpp"

namespace lmcas::analysis {
namespace {
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::Fraction;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::take;
using semantics::Property;
using semantics::Verdict;
using Kind = ExpressionKind;

class Projection : public algebra::polynomial_detail::RationalProjection {
public:
    Projection(Expression variable, Context &context)
        : RationalProjection(std::move(variable), context, algebra::CoefficientDomain::Symbolic) {}
    Fraction input(const Expression &value) {
        auto result = RationalProjection::input(value);
        if (!work_.conditions().empty()) throw Unsupported{};
        for (const auto &hole : holes_) {
            bool nonzero = false;
            for (const auto &coefficient : hole) {
                work_.step();
                if (!nonzero) {
                    const auto proof = take(semantics::query(coefficient, Property::Nonzero, work_.context()));
                    nonzero = proof.verdict() == Verdict::Proven && proof.conditions().empty();
                }
            }
            if (!nonzero) throw Unsupported{};
        }
        return result;
    }
    bool defined_at_zero() {
        for (const auto &hole : holes_) {
            work_.step();
            if (hole.empty()) return false;
            const auto proof = take(semantics::query(hole.front(), Property::Nonzero, work_.context()));
            if (!proof.conditions().empty() || proof.verdict() == Verdict::Undetermined) throw Unsupported{};
            if (proof.verdict() == Verdict::Disproven) return false;
        }
        return true;
    }
};

struct Regular {
    Expression value;
    bool defined_at_point;
};
struct Meromorphic {
    Expression numerator;
    Expression denominator;
    bool defined_at_point;
};
struct SparseSeries {
    Function function;
    series_detail::Monomial factor;
    series_detail::Monomial argument;
    bool square_root;
};

class Expansion {
public:
    Expansion(Expression variable, Expression center, Context &context)
        : execution_(context), variable_(std::move(variable)), center_(std::move(center)),
          polynomial_(variable_, algebra::CoefficientDomain::Symbolic, context),
          zero_(take(integer(0, context))), one_(take(integer(1, context))) {
        take(detail::measure(center_, execution_));
        if (!(center_.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series center must be a scalar"};
        if (take(detail::occurs_free(center_, variable_, execution_)))
            throw Failure{ErrorCode::InvalidArgument, "series center depends on its variable"};
        if (const auto p = center_.number_properties(); p && !p->finite)
            throw Failure{ErrorCode::InvalidArgument, "series center must be finite"};
        polynomial_.exact_tree(center_);
        center_ = normal(center_);
        const auto finite = query(center_, Property::Finite);
        if (finite == Verdict::Disproven)
            throw Failure{ErrorCode::InvalidArgument, "series center must be finite"};
        if (finite == Verdict::Undetermined) {
            polynomial_.storage(1);
            conditions_.push_back({center_, Property::Finite});
        }
    }

    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }
    std::size_t next(std::size_t n) { return polynomial_.sum(n, 1); }
    Expression index(std::size_t n) { return take(numbers::from_unsigned(n, context())); }
    Expression normal(Expression value) {
        if (value.number_properties()) return value;
        auto result = take(semantics::formal_simplify(value, context()));
        return result.conditions().empty() ? result.expression() : value;
    }
    Expression plus(Expression a, Expression b) { return normal(take(add(std::move(a), std::move(b), context()))); }
    Expression minus(Expression a, Expression b) { return normal(take(subtract(std::move(a), std::move(b), context()))); }
    Expression times(Expression a, Expression b) { return normal(take(multiply(std::move(a), std::move(b), context()))); }
    Expression over(Expression a, Expression b) { return normal(take(divide(std::move(a), std::move(b), context()))); }
    Expression raised(Expression a, Expression b) { return normal(take(power(std::move(a), std::move(b), context()))); }
    Verdict query(const Expression &value, Property property) {
        const auto proof = take(semantics::query(value, property, context()));
        return proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
    }
    bool zero(const Expression &value) { return query(value, Property::Nonzero) == Verdict::Disproven; }
    Expression at_zero(const Expression &value) {
        return normal(take(substitute(value, take(rule(variable_, zero_, context())), context())));
    }
    std::size_t valuation(const Coefficients &values, std::size_t required = std::numeric_limits<std::size_t>::max()) {
        std::size_t n = 0;
        while (n < values.size()) {
            step();
            const auto proof = query(values[n], Property::Nonzero);
            if (proof == Verdict::Undetermined) {
                if (n >= required) break;
                throw Unsupported{};
            }
            if (proof == Verdict::Proven) break;
            ++n;
        }
        return n;
    }

    semantics::Result coefficient(Expression value, Expression degree) {
        take(detail::measure(degree, execution_));
        if (!(degree.shape() == Shape{}) || take(detail::occurs_free(degree, variable_, execution_)))
            throw Failure{ErrorCode::InvalidArgument, "invalid series index"};
        polynomial_.exact_tree(degree);
        degree = normal(degree);
        std::size_t negative = 0, positive = 0;
        if (const auto p = degree.number_properties()) {
            if (!p->integer) throw Failure{ErrorCode::InvalidArgument, "series index must be an integer"};
            if (p->signbit && !p->zero) negative = polynomial_.exponent_size(minus(zero_, degree));
            else positive = polynomial_.exponent_size(degree);
        } else {
            if (degree.kind() != Kind::Symbol) throw Unsupported{};
            for (const auto property : {Property::Integer, Property::Nonnegative}) {
                const auto proof = query(degree, property);
                if (proof == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "symbolic series index must be a nonnegative integer"};
                if (proof == Verdict::Undetermined) {
                    polynomial_.storage(next(conditions_.size()));
                    conditions_.push_back({degree, property});
                }
            }
        }
        requested_ = std::move(degree);
        auto result = run(std::move(value), negative, positive, false);
        const auto kind = result.conditions.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(result.value), std::move(result.conditions));
    }

    LaurentExpansion run(Expression value, std::size_t negative_order,
        std::size_t positive_order, bool principal_part) {
        detail::AssumptionScope premises(context(), conditions_);
        take(detail::measure(value, execution_));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series input must be a scalar"};
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            const auto defined = query(value, Property::Defined);
            if (defined == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "undefined series constant"};
            if (defined != Verdict::Proven) throw Unsupported{};
            const auto finite = query(value, Property::Finite);
            if (finite == Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "series constant must be finite"};
            if (finite != Verdict::Proven) throw Unsupported{};
            if (requested_) {
                if (!requested_->number_properties()) throw Unsupported{};
                if (negative_order || positive_order) value = zero_;
            }
            return measured({std::move(value), LaurentSingularity::Regular, 0, zero_, {}});
        }
        polynomial_.exact_tree(value);
        const auto distance = minus(variable_, center_);
        // Extract sparse coefficients before projecting powers onto dense
        // polynomials. The multiplier translates the requested window.
        if (requested_ || !principal_part) {
            try {
                const auto local = zero(center_) ? value : centered(value, distance);
                series_detail::Work work(context());
                if (const auto sequence = sparse(local, work)) {
                    if (requested_) return measured({term(*sequence, *requested_),
                        LaurentSingularity::Regular, 0, zero_, {}});
                    if (sequence->argument.exponent.number_properties()->signbit)
                        return measured(essential(*sequence, distance, negative_order, positive_order));
                }
            } catch (const Unsupported &) {}
            if (requested_ && !requested_->number_properties()) throw Unsupported{};
        }
        // Structural substitution preserves excluded points in the original graph.
        auto shifted = take(substitute(value,
            take(rule(variable_, plus(variable_, center_), context())), context()));
        try {
            Projection projection(variable_, context());
            auto fraction = projection.input(shifted);
            auto result = rational(std::move(fraction), projection.defined_at_zero(),
                distance, negative_order, positive_order, principal_part);
            return measured(std::move(result));
        } catch (const Unsupported &) {
            // Entire functions are handled only after the complete rational germ.
        }
        // Non-rational regular germs can have no negative coefficients.
        try {
            auto regular = holomorphic(shifted);
            if (requested_) {
                auto result = zero_;
                if (!negative_order) {
                    for (std::size_t k = 0; k < positive_order && !zero(regular.value); ++k) {
                        step();
                        regular.value = differentiated(regular.value);
                    }
                    if (!zero(regular.value))
                        result = over(at_zero(regular.value), take(numbers::factorial(*requested_, context())));
                }
                return measured({std::move(result), LaurentSingularity::Regular, 0, zero_, {}});
            }
            const auto coefficients = taylor(std::move(regular.value), positive_order);
            auto result = polynomial_.evaluated(coefficients, distance);
            return measured({std::move(result), regular.defined_at_point ?
                LaurentSingularity::Regular : LaurentSingularity::Removable, 0, zero_, {}});
        } catch (const Unsupported &) {
            return measured(meromorphic_series(meromorphic(shifted), distance,
                negative_order, positive_order, principal_part));
        }
    }

    SeriesExpansion truncated(Expression value, std::size_t order) {
        take(detail::measure(value, execution_));
        if (!(value.shape() == Shape{}))
            throw Failure{ErrorCode::InvalidArgument, "series input must be a scalar"};
        if (take(detail::occurs_free(value, variable_, execution_)) &&
            (value.function() == Function::Sqrt || value.function() == Function::Atan ||
                value.kind() == Kind::Power)) {
            polynomial_.exact_tree(value);
            auto base = take(value.child(0));
            if (value.function() == Function::Atan) return arctangent(base, order);
            auto exponent = value.function() == Function::Sqrt ? over(one_, index(2)) : normal(take(value.child(1)));
            if (const auto p = exponent.number_properties()) {
                if (!p->integer) return fractional_power(std::move(base), exponent, order);
            } else if (take(detail::occurs_free(exponent, variable_, execution_))) {
                return logarithmic_power(base, exponent, order);
            }
        }
        auto germ = run(std::move(value), 0, order, true);
        auto tail = raised(variable_, index(next(order)));
        polynomial_.measure_output(tail);
        return {std::move(germ.value), std::move(tail), std::move(germ.conditions)};
    }

private:
    LaurentExpansion measured(LaurentExpansion result) {
        polynomial_.measure_output(result.value);
        if (!requested_) polynomial_.measure_output(result.residue);
        auto conditions = polynomial_.conditions();
        if (!conditions.empty()) throw Unsupported{};
        result.conditions = std::move(conditions_);
        for (const auto &condition : result.conditions) polynomial_.measure_output(condition);
        return result;
    }

    SeriesExpansion truncated(Expression value, Expression remainder) {
        polynomial_.measure_output(value);
        polynomial_.measure_output(remainder);
        auto conditions = polynomial_.conditions();
        for (const auto &condition : conditions) polynomial_.measure_output(condition);
        return {std::move(value), std::move(remainder), std::move(conditions)};
    }

    std::size_t floor_order(const Expression &nonnegative) {
        const auto parts = take(numbers::rational_parts(nonnegative, context()));
        const auto divided = take(numbers::divmod(parts.numerator, parts.denominator, context()));
        return polynomial_.exponent_size(divided.quotient);
    }

    SeriesExpansion fractional_power(Expression base, const Expression &power, std::size_t order) {
        auto unit = holomorphic(base).value;
        std::size_t v = 0;
        for (;;) {
            step();
            const auto leading = at_zero(unit);
            if (query(leading, Property::Positive) == Verdict::Proven) break;
            if (!zero(leading)) throw Unsupported{};
            if (zero(unit)) {
                if (power.number_properties()->signbit)
                    throw Failure{ErrorCode::Domain, "zero series divisor"};
                return truncated(zero_, raised(variable_, index(next(order))));
            }
            unit = differentiated(unit);
            v = next(v);
        }
        // With f=t^v*u, expand u^p on the positive branch by u*y'=p*u'*y.
        const auto start = times(index(v), power);
        const auto span = minus(index(order), start);
        if (span.number_properties()->signbit && !zero(span)) return truncated(zero_, raised(variable_, start));
        const auto last = floor_order(span);
        const auto u = taylor(std::move(unit), last, v);
        auto y = polynomial_.blank(next(last));
        y.front() = raised(u.front(), power);
        const auto factor = plus(one_, power);
        for (std::size_t n = 1; n <= last; ++n) {
            const auto degree = index(n);
            auto sum = zero_;
            for (std::size_t k = 1; k <= n && k < u.size(); ++k) {
                step();
                if (zero(u[k]) || zero(y[n - k])) continue;
                const auto weight = minus(times(factor, index(k)), degree);
                sum = plus(sum, times(weight, times(u[k], y[n - k])));
            }
            y[n] = over(sum, times(degree, u.front()));
        }
        auto value = polynomial_.evaluated(y, variable_);
        if (!zero(start)) value = times(raised(variable_, start), value);
        return truncated(std::move(value), raised(variable_, plus(start, index(next(last)))));
    }

    SeriesExpansion logarithmic_power(const Expression &base, const Expression &exponent, std::size_t order) {
        series_detail::Work work(context());
        const auto a = series_detail::monomial(base, variable_, work);
        const auto b = series_detail::monomial(exponent, variable_, work);
        if (!a || !b || query(a->coefficient, Property::Positive) != Verdict::Proven ||
            query(b->coefficient, Property::Finite) != Verdict::Proven ||
            query(b->exponent, Property::Positive) != Verdict::Proven) throw Unsupported{};
        // exp(b*ln(a)): a monomial has logarithm O(1+|ln t|), so the
        // argument tends to zero and Taylor's remainder has the next scale.
        const auto last = floor_order(over(index(order), b->exponent));
        polynomial_.storage(next(last));
        const auto logarithm = take(apply(Function::Ln, base, context()));
        const auto argument = times(exponent, logarithm);
        auto result = one_, term = one_;
        for (std::size_t k = 1; k <= last; ++k) {
            step();
            term = over(term, index(k));
            result = plus(result, times(term, raised(argument, index(k))));
        }
        const auto omitted = index(next(last));
        auto remainder = raised(variable_, times(omitted, b->exponent));
        if (!zero(a->exponent))
            remainder = times(remainder, raised(take(apply(Function::Abs, logarithm, context())), omitted));
        return truncated(std::move(result), std::move(remainder));
    }

    SeriesExpansion arctangent(const Expression &argument, std::size_t order) {
        Projection projection(variable_, context());
        auto fraction = projection.input(argument);
        auto &p = fraction.numerator, &q = fraction.denominator;
        for (const auto *coefficients : {&p, &q})
            for (const auto &a : *coefficients)
                if (query(a, Property::Real) != Verdict::Proven) throw Unsupported{};
        const auto n = valuation(p), d = valuation(q);
        if (d == q.size()) throw Failure{ErrorCode::Domain, "zero series denominator"};
        if (n == p.size()) return truncated(zero_, raised(variable_, index(next(order))));
        auto constant = zero_;
        if (n <= d) {
            const auto leading = over(p[n], q[d]);
            if (n == d) constant = normal(take(apply(Function::Atan, leading, context())));
            else {
                const auto sign = query(leading, Property::Positive);
                if (sign == Verdict::Undetermined) throw Unsupported{};
                constant = over(take(apply(Function::Acos, minus(zero_, one_), context())), index(2));
                if (sign == Verdict::Disproven) constant = minus(zero_, constant);
            }
        }
        // (atan(p/q))' = (p'q-pq')/(p^2+q^2). Cancel the common
        // valuation first so the denominator is a unit at the origin.
        const auto common = std::min(n, d);
        p.erase(p.begin(), p.begin() + common);
        q.erase(q.begin(), q.begin() + common);
        const auto numerator = polynomial_.combined(polynomial_.convolution(polynomial_.differentiated(p), q),
            polynomial_.convolution(p, polynomial_.differentiated(q)), true);
        const auto denominator = polynomial_.combined(polynomial_.convolution(p, p), polynomial_.convolution(q, q));
        auto derivative = polynomial_.blank(next(order));
        for (std::size_t k = 0; k <= order; ++k)
            derivative[k] = quotient_term(numerator, denominator, 0, 0, derivative, k);
        const auto tail = zero(derivative.back()) ? next(next(order)) : next(order);
        for (std::size_t k = order; k; --k) derivative[k] = over(derivative[k - 1], index(k));
        derivative.front() = std::move(constant);
        return truncated(polynomial_.evaluated(derivative, variable_), raised(variable_, index(tail)));
    }

    Expression quotient_term(const Coefficients &numerator, const Coefficients &denominator,
        std::size_t n, std::size_t d, const Coefficients &coefficients, std::size_t k) {
        step();
        auto coefficient = k < numerator.size() - n ? numerator[n + k] : zero_;
        for (std::size_t j = 1; j <= k && j < denominator.size() - d; ++j) {
            step();
            if (!zero(denominator[d + j]))
                coefficient = minus(coefficient, times(denominator[d + j], coefficients[k - j]));
        }
        return over(coefficient, denominator[d]);
    }

    // A polynomial denominator has finitely many complex zeros. Its first
    // nonzero coefficient therefore proves a punctured holomorphic germ.
    LaurentExpansion rational(Fraction fraction, bool defined, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order, bool principal_part) {
        const auto d = valuation(fraction.denominator);
        const auto n = requested_ ? 0 : valuation(fraction.numerator, d);
        if (d == fraction.denominator.size())
            throw Failure{ErrorCode::Domain, "zero series denominator"};
        if (n == fraction.numerator.size())
            return {zero_, defined ? LaurentSingularity::Regular : LaurentSingularity::Removable, 0, zero_, {}};
        const auto pole = d > n ? d - n : 0;
        const auto offset = n > d ? n - d : 0;
        if (requested_ && negative_order > pole)
            return {zero_, LaurentSingularity::Regular, 0, zero_, {}};
        auto result = zero_, residue = zero_;
        if (offset > positive_order)
            return {result, defined ? LaurentSingularity::Regular : LaurentSingularity::Removable, 0, residue, {}};
        const bool finite = fraction.denominator.size() == d + 1;
        auto last = fraction.numerator.size() - n - 1;
        if (requested_) {
            const auto target = negative_order ? pole - negative_order :
                polynomial_.sum(pole, positive_order - offset);
            if (finite) {
                auto coefficient = target > last ? zero_ : over(fraction.numerator[n + target], fraction.denominator[d]);
                return {std::move(coefficient), LaurentSingularity::Regular, 0, zero_, {}};
            }
            last = target;
        } else if (!finite) last = pole ? polynomial_.sum(positive_order, pole) : positive_order - offset;
        else if (!pole) last = std::min(last, positive_order - offset);
        else if (last > pole && last - pole > positive_order) last = polynomial_.sum(positive_order, pole);
        polynomial_.storage(next(last));
        Coefficients coefficients;
        if (!finite) coefficients.reserve(next(last));
        for (std::size_t k = 0; k <= last; ++k) {
            auto coefficient = quotient_term(fraction.numerator, fraction.denominator, n, d, coefficients, k);
            if (!finite) coefficients.push_back(coefficient);
            if (requested_) {
                if (k == last) result = coefficient;
                continue;
            }
            if (pole && k == pole - 1) residue = coefficient;
            const bool negative = k < pole;
            const auto exponent = negative ? pole - k : polynomial_.sum(k - pole, offset);
            if (zero(coefficient) || (negative && !principal_part && exponent > negative_order)) continue;
            auto term = coefficient;
            if (exponent) term = times(term, raised(distance, negative ? minus(zero_, index(exponent)) : index(exponent)));
            result = plus(result, term);
        }
        return {std::move(result), pole ? LaurentSingularity::Pole :
            defined ? LaurentSingularity::Regular : LaurentSingularity::Removable,
            pole, std::move(residue), {}};
    }

    // Recognize the original rational graph in the local coordinate z-center,
    // rather than cancelling its divisors during a whole-graph simplification.
    Expression centered(const Expression &value, const Expression &distance) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (!take(detail::occurs_free(value, variable_, execution_))) return value;
        if (take(detail::structural_equal(normal(value), distance, execution_))) return variable_;
        if (take(detail::structural_equal(value, variable_, execution_))) return plus(variable_, center_);
        switch (value.kind()) {
        case Kind::Call:
            if (value.child_count() != 1) throw Unsupported{};
            [[fallthrough]];
        case Kind::Negate:
            return take(detail::rebuild_structure(value,
                detail::Children(centered(take(value.child(0)), distance)), execution_));
        case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide: case Kind::Power: {
            auto left = centered(take(value.child(0)), distance);
            auto right = centered(take(value.child(1)), distance);
            return take(detail::rebuild_structure(value, detail::Children(std::move(left), std::move(right)), execution_));
        }
        default: throw Unsupported{};
        }
    }

    std::optional<series_detail::Monomial> monomial(const Expression &value, series_detail::Work &work) {
        auto result = series_detail::monomial(value, variable_, work);
        if (!result) {
            Projection projection(variable_, context());
            const auto fraction = projection.input(value);
            const auto n = valuation(fraction.numerator), d = valuation(fraction.denominator);
            if (fraction.numerator.size() != next(n) || fraction.denominator.size() != next(d)) return {};
            result = series_detail::Monomial{over(fraction.numerator[n], fraction.denominator[d]),
                minus(index(n), index(d))};
        }
        if (!result->exponent.number_properties()->integer ||
            query(result->coefficient, Property::Nonzero) != Verdict::Proven ||
            query(result->coefficient, Property::Finite) != Verdict::Proven) return {};
        return result;
    }

    std::optional<SparseSeries> sparse(const Expression &value, series_detail::Work &work) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        if (value.kind() == Kind::Negate) {
            auto sequence = sparse(take(value.child(0)), work);
            if (sequence) sequence->factor.coefficient = minus(zero_, sequence->factor.coefficient);
            return sequence;
        }
        if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
            const bool divide = value.kind() == Kind::Divide;
            for (std::size_t i = 0; i < (divide ? 1u : 2u); ++i) {
                auto sequence = sparse(take(value.child(i)), work);
                if (!sequence) continue;
                const auto factor = monomial(take(value.child(1 - i)), work);
                if (!factor) return {};
                auto &scale = sequence->factor;
                scale.coefficient = divide ? over(scale.coefficient, factor->coefficient) :
                    times(scale.coefficient, factor->coefficient);
                scale.exponent = divide ? minus(scale.exponent, factor->exponent) :
                    plus(scale.exponent, factor->exponent);
                return sequence;
            }
            return {};
        }
        if (value.kind() != Kind::Call || !value.function()) return {};
        const auto function = *value.function();
        switch (function) {
        case Function::Exp: case Function::Expm1: case Function::Sin: case Function::Cos:
        case Function::Sinh: case Function::Cosh: break;
        default: return {};
        }
        auto argument = take(value.child(0));
        // Even entire functions of sqrt(u) are entire in u itself.
        const bool root = (function == Function::Cos || function == Function::Cosh) &&
            (argument.function() == Function::Sqrt || (argument.kind() == Kind::Power &&
                work.same(take(argument.child(1)), over(one_, index(2)))));
        if (root) argument = take(argument.child(0));
        auto power = monomial(argument, work);
        if (!power || zero(power->exponent)) return {};
        return SparseSeries{function, {one_, zero_}, std::move(*power), root};
    }

    Expression term(const SparseSeries &sequence, const Expression &degree) {
        // [t^d] b*t^s*F(a*t^m) needs just the (d-s)/m-th Taylor coefficient.
        const auto k = over(minus(degree, sequence.factor.exponent), sequence.argument.exponent);
        const auto function = sequence.function;
        const bool odd = function == Function::Sin || function == Function::Sinh;
        const bool even = function == Function::Cos || function == Function::Cosh;
        const bool alternating = function == Function::Cos || function == Function::Sin;
        const auto two = index(2);
        const auto j = sequence.square_root ? times(two, k) : k;
        auto sign = one_;
        const auto p = k.number_properties();
        if (p) {
            if (!p->integer || (p->signbit && !p->zero) || (p->zero && function == Function::Expm1)) return zero_;
            if (odd || even) {
                const auto half = take(numbers::divmod(j, two, context()));
                if (odd == zero(half.remainder)) return zero_;
                if (alternating && !zero(take(numbers::divmod(half.quotient, two, context())).remainder))
                    sign = minus(zero_, one_);
            }
        } else {
            if (!zero(sequence.factor.exponent) || !zero(minus(sequence.argument.exponent, one_)) ||
                function == Function::Expm1) throw Unsupported{};
            if (sequence.square_root) {
                if (alternating) sign = raised(minus(zero_, one_), degree);
            } else if (alternating) {
                const auto pi = take(apply(Function::Acos, minus(zero_, one_), context()));
                sign = take(apply(function, over(times(pi, degree), two), context()));
            } else if (odd || even) {
                const auto parity = raised(minus(zero_, one_), degree);
                sign = over(odd ? minus(one_, parity) : plus(one_, parity), two);
            }
        }
        const auto divisor = p ? take(numbers::factorial(j, context())) :
            take(apply(Function::Gamma, plus(j, one_), context()));
        auto numerator = times(sequence.factor.coefficient, sign);
        if (!zero(k) && !zero(minus(sequence.argument.coefficient, one_)))
            numerator = times(numerator, raised(sequence.argument.coefficient, k));
        return over(numerator, divisor);
    }

    LaurentExpansion essential(const SparseSeries &sequence, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order) {
        const auto stride = minus(zero_, sequence.argument.exponent);
        auto degree = sequence.factor.exponent;
        const auto upper = index(positive_order), lower = minus(zero_, index(negative_order));
        if (take(numeric_compare(degree, upper, context())) > 0) {
            const auto offset = take(numbers::divmod(minus(degree, upper), stride, context())).remainder;
            degree = zero(offset) ? upper : minus(plus(upper, offset), stride);
        }
        auto result = zero_;
        const auto residue_degree = minus(zero_, one_);
        auto residue = negative_order ? zero_ : term(sequence, residue_degree);
        std::size_t count = 0;
        while (take(numeric_compare(degree, lower, context())) >= 0) {
            count = next(count);
            take(execution_.terms(count));
            const auto coefficient = term(sequence, degree);
            if (zero(minus(degree, residue_degree))) residue = coefficient;
            if (!zero(coefficient))
                result = plus(result, zero(degree) ? coefficient : times(coefficient, raised(distance, degree)));
            degree = minus(degree, stride);
        }
        return {std::move(result), LaurentSingularity::Essential, 0, std::move(residue), {}};
    }

    Regular holomorphic(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        // Cancel only after projection has proved every original divisor is a
        // nonzero polynomial and retained whether it vanishes at the center.
        try {
            Projection projection(variable_, context());
            auto fraction = projection.input(value);
            const auto n = valuation(fraction.numerator), d = valuation(fraction.denominator);
            if (d == fraction.denominator.size())
                throw Failure{ErrorCode::Domain, "zero series denominator"};
            if (n != fraction.numerator.size() && n < d) throw Unsupported{};
            const bool defined = projection.defined_at_zero();
            if (n == fraction.numerator.size()) return {zero_, defined};
            fraction.numerator.erase(fraction.numerator.begin(), fraction.numerator.begin() + d);
            fraction.denominator.erase(fraction.denominator.begin(), fraction.denominator.begin() + d);
            return {over(polynomial_.evaluated(fraction.numerator, variable_),
                polynomial_.evaluated(fraction.denominator, variable_)), defined};
        } catch (const Unsupported &) {
        }
        if (!take(detail::occurs_free(value, variable_, execution_))) {
            if (query(value, Property::Finite) != Verdict::Proven) throw Unsupported{};
            return {value, true};
        }
        if (value.kind() == Kind::Negate) {
            auto child = holomorphic(take(value.child(0)));
            return {minus(zero_, child.value), child.defined_at_point};
        }
        if (value.kind() == Kind::Call && value.function()) {
            switch (*value.function()) {
            case Function::Sin: case Function::Cos: case Function::Exp:
            case Function::Sinh: case Function::Cosh: case Function::Expm1: break;
            case Function::Ln: case Function::Log10: case Function::Sqrt: break;
            default: throw Unsupported{};
            }
            auto argument = holomorphic(take(value.child(0)));
            if ((*value.function() == Function::Ln || *value.function() == Function::Log10 ||
                *value.function() == Function::Sqrt) &&
                query(at_zero(argument.value), Property::PrincipalLogInterior) != Verdict::Proven)
                throw Unsupported{};
            return {normal(take(apply(*value.function(), argument.value, context()))), argument.defined_at_point};
        }
        if (value.kind() == Kind::Power) {
            const auto exponent = normal(take(value.child(1)));
            const auto p = exponent.number_properties();
            if (!p || !p->integer) throw Unsupported{};
            auto base = holomorphic(take(value.child(0)));
            if ((p->zero || p->signbit) && query(at_zero(base.value), Property::Nonzero) != Verdict::Proven)
                throw Unsupported{};
            return {raised(base.value, exponent), base.defined_at_point};
        }
        switch (value.kind()) {
        case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide: break;
        default: throw Unsupported{};
        }
        auto left = holomorphic(take(value.child(0))), right = holomorphic(take(value.child(1)));
        const bool defined = left.defined_at_point && right.defined_at_point;
        switch (value.kind()) {
        case Kind::Add: return {plus(left.value, right.value), defined};
        case Kind::Subtract: return {minus(left.value, right.value), defined};
        case Kind::Multiply: return {times(left.value, right.value), defined};
        default:
            if (query(at_zero(right.value), Property::Nonzero) != Verdict::Proven) throw Unsupported{};
            return {over(left.value, right.value), defined};
        }
    }

    Meromorphic meromorphic(const Expression &value) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        step();
        try {
            auto regular = holomorphic(value);
            return {std::move(regular.value), one_, regular.defined_at_point};
        } catch (const Unsupported &) {}
        if (value.kind() == Kind::Negate) {
            auto child = meromorphic(take(value.child(0)));
            child.numerator = minus(zero_, child.numerator);
            return child;
        }
        if (value.kind() == Kind::Power) {
            auto exponent = normal(take(value.child(1)));
            const auto p = exponent.number_properties();
            if (!p || !p->integer) throw Unsupported{};
            auto base = meromorphic(take(value.child(0)));
            if (p->zero || p->signbit) {
                const auto proof = query(at_zero(base.numerator), Property::Nonzero);
                if (proof == Verdict::Undetermined) throw Unsupported{};
                base.defined_at_point = base.defined_at_point && proof == Verdict::Proven;
            }
            if (p->zero) return {one_, one_, base.defined_at_point};
            if (p->signbit) {
                exponent = minus(zero_, exponent);
                std::swap(base.numerator, base.denominator);
            }
            return {raised(base.numerator, exponent), raised(base.denominator, exponent), base.defined_at_point};
        }
        const auto kind = value.kind();
        if (kind != Kind::Add && kind != Kind::Subtract && kind != Kind::Multiply && kind != Kind::Divide)
            throw Unsupported{};
        auto a = meromorphic(take(value.child(0))), b = meromorphic(take(value.child(1)));
        bool defined = a.defined_at_point && b.defined_at_point;
        if (kind == Kind::Divide) {
            const auto proof = query(at_zero(b.numerator), Property::Nonzero);
            if (proof == Verdict::Undetermined) throw Unsupported{};
            defined = defined && proof == Verdict::Proven;
            return {times(a.numerator, b.denominator), times(a.denominator, b.numerator), defined};
        }
        auto denominator = times(a.denominator, b.denominator);
        if (kind == Kind::Multiply)
            return {times(a.numerator, b.numerator), std::move(denominator), defined};
        auto left = times(a.numerator, b.denominator), right = times(b.numerator, a.denominator);
        return {kind == Kind::Add ? plus(left, right) : minus(left, right), std::move(denominator), defined};
    }

    Expression differentiated(const Expression &value) {
        auto derivative = take(detail::differentiate_with_conditions(value, variable_, context()));
        if (derivative.kind() == semantics::ResultKind::Unevaluated) throw Unsupported{};
        const auto replacement = take(rule(variable_, zero_, context()));
        for (const auto &condition : derivative.conditions()) {
            auto bound = take(semantics::substitute(condition, replacement, context()));
            if (!bound.scope && bound.property != Property::Periodic) bound.subject = normal(bound.subject);
            const auto proof = take(semantics::query(bound, context()));
            if (proof.verdict() != Verdict::Proven || !proof.conditions().empty())
                throw Unsupported{};
        }
        return derivative.expression();
    }

    LaurentExpansion meromorphic_series(Meromorphic germ, const Expression &distance,
        std::size_t negative_order, std::size_t positive_order, bool principal_part) {
        Coefficients denominator;
        auto derivative = germ.denominator, factorial = one_;
        std::optional<std::size_t> order, last;
        for (std::size_t k = 0;; k = next(k)) {
            step();
            take(execution_.terms(next(k)));
            take(execution_.nodes(1));
            auto coefficient = over(at_zero(derivative), factorial);
            denominator.push_back(coefficient);
            if (!order) {
                const auto proof = query(coefficient, Property::Nonzero);
                if (proof == Verdict::Undetermined) throw Unsupported{};
                if (proof == Verdict::Proven) {
                    order = k;
                    if (requested_ && negative_order > k)
                        return {zero_, LaurentSingularity::Regular, 0, zero_, {}};
                    last = polynomial_.sum(polynomial_.sum(k, requested_ ? k - negative_order : k), positive_order);
                    polynomial_.storage(next(*last));
                    denominator.reserve(next(*last));
                } else if (zero(derivative)) {
                    throw Failure{ErrorCode::Domain, "zero meromorphic denominator"};
                }
            }
            if ((last && k == *last) || zero(derivative)) break;
            derivative = differentiated(derivative);
            factorial = times(factorial, index(next(k)));
        }
        const auto d = *order, count = *last - d;
        auto numerator = taylor(germ.numerator, count);
        return rational({std::move(numerator), std::move(denominator)}, germ.defined_at_point,
            distance, negative_order, positive_order, principal_part);
    }

    Coefficients taylor(Expression value, std::size_t order, std::size_t offset = 0) {
        polynomial_.storage(next(order));
        Coefficients result;
        result.reserve(next(order));
        auto factorial = offset ? take(numbers::factorial(index(offset), context())) : one_;
        for (std::size_t k = 0; k <= order; ++k) {
            step();
            result.push_back(over(at_zero(value), factorial));
            if (k == order || zero(value)) break;
            value = differentiated(value);
            factorial = times(factorial, index(polynomial_.sum(offset, next(k))));
        }
        return result;
    }

    detail::Execution execution_;
    Expression variable_, center_;
    algebra::polynomial_detail::PolynomialWork polynomial_;
    Expression zero_, one_;
    std::vector<semantics::Condition> conditions_;
    std::optional<Expression> requested_;
};
} // namespace

Outcome<std::optional<LaurentExpansion>> laurent_series(
    Expression value, Expression variable, Expression center,
    std::size_t negative_order, std::size_t positive_order, Context &context) {
    return algebra::polynomial_detail::recognized<LaurentExpansion>([&] {
        Expansion work(variable, std::move(center), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.run(std::move(value), negative_order, positive_order, false);
    });
}

Outcome<std::optional<SeriesExpansion>> series(
    Expression value, Expression variable, std::size_t order, Context &context) {
    return algebra::polynomial_detail::recognized<SeriesExpansion>([&] {
        Expansion work(variable, take(integer(0, context)), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.truncated(std::move(value), order);
    });
}

Outcome<std::optional<semantics::Result>> series_coefficient(
    Expression value, Expression variable, Expression center, Expression index, Context &context) {
    return algebra::polynomial_detail::recognized<semantics::Result>([&] {
        Expansion work(variable, std::move(center), context);
        detail::AssumptionScope scope(context, variable, BindingDomain::Complex);
        return work.coefficient(std::move(value), std::move(index));
    });
}

} // namespace lmcas::analysis
