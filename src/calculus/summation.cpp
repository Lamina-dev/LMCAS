#include <lmcas/summation.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>

#include "algebra/rational_projection.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"
#include "calculus/series/internal.hpp"
#include "calculus/shift.hpp"
#include "calculus/gosper.hpp"
#include "calculus/zeilberger.hpp"

#include <algorithm>

namespace lmcas {
void analysis::series_detail::falling_coefficients(Coefficients &a, detail::Execution &execution) {
    // Horner in falling factorials: k (k)_j = (k)_(j+1) + j (k)_j.
    for (std::size_t i = a.size(); i > 2; --i) {
        take(execution.step(a.size() - i + 1));
        for (std::size_t j = i - 2; j + 1 < a.size(); ++j) {
            auto weight = take(numbers::from_unsigned(j + 3 - i, execution.context()));
            auto term = take(detail::binary(Kind::Multiply, weight, a[j + 1], execution));
            a[j] = take(detail::binary(Kind::Add, a[j], term, execution));
        }
    }
}
namespace {
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;
using semantics::Result;
using semantics::ResultKind;
namespace series = analysis::series_detail;
namespace shift = calculus::shift;
using shift::Poly;
using shift::Work;
constexpr auto rational = algebra::CoefficientDomain::Rational;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

Outcome<Expression> range_expression(Kind kind, Expression body, IntegerRange range, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        auto checked = execution.step();
        if (!checked) return checked.error();
        std::vector<Expression> children;
        children.reserve(3);
        children.push_back(std::move(body));
        children.push_back(std::move(range.lower));
        children.push_back(std::move(range.upper));
        return detail::make_compound(kind, std::move(children), 0, 0, 0, execution,
            detail::IntegerBoundVariable{std::move(range.variable)});
    });
}

struct Window {
    Poly numerator, factor;
    std::size_t width;
    bool inverse;
};

Poly quotient(Poly p, const Poly &q, Work &w) {
    auto divided = w.division(std::move(p), q, false, rational);
    if (!divided.remainder.empty())
        throw Failure{ErrorCode::InternalInvariant, "nonexact shift factor division"};
    return std::move(divided.quotient);
}

// Reduce a proper fraction modulo forward differences. At each largest
// remaining distance h, the common factors have a rightmost translate h
// away. Move their entire principal parts there, including repeated poles.
bool additive_reduction(Poly p, Poly q, std::vector<Window> &windows, Work &w) {
    auto support = w.square_free(w.copy(q));
    auto shifts = shift::dispersion(support, support, w);
    while (!p.empty() && !shifts.empty()) {
        const auto h = shifts.back();
        shifts.pop_back();
        if (!h) break;
        const auto offset = static_cast<std::int64_t>(h);
        auto block = w.gcd(w.copy(support), shift::translate(support, offset, w), rational);
        if (block.size() < 2) continue;
        auto complement = quotient(std::move(q), block, w);
        for (;;) {
            auto repeated = w.gcd(w.copy(complement), w.copy(block), rational);
            if (repeated.size() < 2) break;
            complement = quotient(std::move(complement), repeated, w);
            block = w.convolution(block, repeated);
        }
        // p/(BC) = a/B + b/C; a = p/C mod B. The replacement
        // a(k-h)/B(k-h) differs from a/B by Delta sum_{j=1}^h a(k-j)/B(k-j).
        auto inverse = w.inverse_modulo(w.copy(complement), block, rational);
        auto a = w.division(w.convolution(p, inverse), block, false, rational).remainder;
        auto b = quotient(w.combined(std::move(p), w.convolution(a, complement), true), block, w);
        auto shifted = shift::translate(block, -offset, w);
        p = w.combined(w.convolution(b, shifted), w.convolution(shift::translate(a, -offset, w), complement));
        q = w.convolution(complement, shifted);
        // The transported block already occurs in the complement. Reduce
        // before the next move so multiplicities don't accumulate along an orbit.
        if (!p.empty() && !shifts.empty()) {
            w.cancel_common(p, q, rational);
            support = w.square_free(w.copy(q));
        }
        w.storage(w.sum(windows.size(), 1));
        windows.push_back({std::move(a), std::move(block), h, false});
    }
    // No two distinct poles of the residual fraction are integer translates.
    return p.empty();
}

void cancel_shifts(Poly &p, Poly &q, bool inverse, std::vector<Window> &windows, Work &w) {
    for (auto h : shift::dispersion(p, q, w)) {
        if (!h || p.size() < 2 || q.size() < 2) continue;
        const auto offset = static_cast<std::int64_t>(h);
        auto factor = w.gcd(w.copy(p), shift::translate(q, offset, w), rational);
        if (factor.size() < 2) continue;
        p = quotient(std::move(p), factor, w);
        q = quotient(std::move(q), shift::translate(factor, -offset, w), w);
        w.storage(w.sum(windows.size(), 1));
        windows.push_back({{}, std::move(factor), h, inverse});
    }
}

class RangeWork {
public:
    explicit RangeWork(Context &context)
        : execution_(context), zero_(take(integer(0, context))), one_(take(integer(1, context))) {}

    Result run(const Expression &input, Kind kind) {
        take(detail::measure(input, execution_));
        if (input.kind() != kind)
            throw Failure{ErrorCode::InvalidArgument, "range task requires its matching scoped expression"};
        const auto &variable = *detail::binding_variable(input);
        const auto body = take(input.child(0));
        auto lower = normal(take(input.child(1))), upper = normal(take(input.child(2)));
        const auto *lo = detail::number(lower), *hi = detail::number(upper);
        const bool left = lo && !lo->is_finite(), right = hi && !hi->is_finite();
        if ((left || right) && (body.precision() ||
            (left && right) || (left && !lo->is_negative()) || (right && hi->is_negative())))
            return unresolved(input);
        if (!left) require_integer(lower);
        if (!right) require_integer(upper);
        if (lo && !left) lower = take(detail::make_number(lo->exact_integer(execution_), execution_));
        if (hi && !right) upper = take(detail::make_number(hi->exact_integer(execution_), execution_));

        detail::AssumptionScope premises(context(), conditions_);
        if (left || right) {
            std::optional<Expression> closed;
            if (kind == Kind::Summation) closed = series_sum(body, variable, left ? upper : lower, nullptr, left);
            if (!closed) closed = telescope(body, variable, lower, upper, nullptr, kind == Kind::Product);
            return closed ? finish(std::move(*closed)) : unresolved(input);
        }
        const auto empty = take(relations::relation(RelationOp::Less, upper, lower, context()));
        const auto emptiness = take(relations::truth(empty, context())).verdict();
        const auto &identity = kind == Kind::Summation ? zero_ : one_;
        if (emptiness == Verdict::Proven) return finish(identity);
        if (!body.precision()) {
            const auto count = arithmetic(Kind::Add, arithmetic(Kind::Subtract, upper, lower), one_);
            std::optional<Expression> closed;
            if (kind == Kind::Summation) closed = finite_sum(body, {variable, lower, upper}, count);
            else if (independent(body, variable)) closed = arithmetic(Kind::Power, body, count);
            else if (!detail::number(lower) || !same_structure(lower, upper))
                closed = telescope(body, variable, lower, upper, &count, true);
            if (closed) {
                if (emptiness == Verdict::Undetermined)
                    *closed = take(piecewise({{identity, empty}}, std::move(*closed), context()));
                return finish(std::move(*closed));
            }
        }
        if (detail::number(lower) && detail::number(upper)) {
            std::optional<Expression> result;
            auto index = lower;
            for (;;) {
                take(execution_.step());
                auto term = [&] {
                    detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
                    return normal(take(substitute(body, take(rule(variable, index, context())), context())));
                }();
                result = result ? arithmetic(kind == Kind::Summation ? Kind::Add : Kind::Multiply,
                    *result, term) : std::move(term);
                if (take(numeric_compare(index, upper, context())) == 0) break;
                index = arithmetic(Kind::Add, index, one_);
            }
            return finish(std::move(*result));
        }

        return unresolved(input);
    }

private:
    Context &context() { return execution_.context(); }
    Expression normal(const Expression &value) {
        auto result = take(semantics::simplify(value, context()));
        return result.conditions().empty() ? result.expression() : value;
    }
    Expression arithmetic(Kind kind, const Expression &left, const Expression &right) {
        return take(detail::binary(kind, left, right, execution_));
    }
    bool independent(const Expression &value, const Expression &variable) {
        return !take(detail::occurs_free(value, variable, execution_));
    }
    bool proven(const Expression &value, Property property) {
        return take(semantics::query(value, property, context())).verdict() == Verdict::Proven;
    }
    void require_integer(const Expression &value) {
        const auto proof = take(semantics::query(value, Property::Integer, context())).verdict();
        if (proof == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "finite summation and product bounds must be integers"};
        if (proof == Verdict::Proven) return;
        for (const auto &condition : conditions_)
            if (take(detail::structural_equal(condition.subject, value, execution_))) return;
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back({value, Property::Integer, true});
    }
    // The original range can lie strictly between two singularities. Its
    // boundary windows then contain matching artificial poles or zeros.
    // Constant Laurent coefficients add; leading coefficients multiply.
    Expression regular_value(const Window &window, const Expression &root, Work &w) {
        const Poly linear{take(negate(root, context())), one_};
        auto factor = quotient(w.copy(window.factor), linear, w);
        auto value = w.evaluated(factor, root);
        while (w.is_zero(value)) {
            factor = quotient(std::move(factor), linear, w);
            value = w.evaluated(factor, root);
        }
        if (window.numerator.empty()) return value;
        // B = (k-r)^m C. The finite part is [k^m] of the unique degree
        // at most m representative of A/C modulo (k-r)^(m+1).
        auto modulus = w.convolution(quotient(w.copy(window.factor), factor, w), linear);
        auto inverse = w.inverse_modulo(std::move(factor), modulus, rational);
        auto reduced = w.division(w.convolution(window.numerator, inverse), modulus, false, rational);
        return reduced.remainder.size() + 1 == modulus.size() ? reduced.remainder.back() : zero_;
    }
    Expression boundary(const Window &window, const Expression &point, const std::vector<Expression> &roots,
                        Work &w) {
        auto value = w.output(window.factor, point);
        if (point.number_properties() && w.is_zero(value)) return regular_value(window, point, w);
        if (!window.numerator.empty())
            value = arithmetic(Kind::Divide, w.output(window.numerator, point), value);
        if (point.number_properties()) return value;
        std::vector<PiecewiseBranch> cases;
        for (const auto &root : roots) {
            auto equal = take(relations::relation(RelationOp::Equal, point, root, context()));
            if (take(relations::truth(equal, context())).verdict() == Verdict::Disproven) continue;
            w.storage(w.sum(cases.size(), 1));
            cases.push_back({regular_value(window, root, w), std::move(equal)});
        }
        if (cases.empty()) return value;
        return take(piecewise(std::move(cases), std::move(value), context()));
    }
    std::optional<Expression> telescope(const Expression &body, const Expression &variable,
                                        const Expression &lower, const Expression &upper,
                                        const Expression *count, bool product) {
        try {
            algebra::polynomial_detail::RationalProjection projection(variable, context());
            auto &w = projection.work();
            auto fraction = [&] {
                detail::AssumptionScope binding(context(), variable, BindingDomain::Integer);
                return projection.input(body);
            }();
            if (!w.premises().empty()) return {};
            auto &p = fraction.numerator, &q = fraction.denominator;
            // Test source divisors before any cancellation or zero shortcut.
            for (const auto &hole : projection.holes())
                for (const auto &root : shift::integer_roots(hole, w))
                    if (!shift::excludes(root, lower, upper, w)) return {};
            if (p.empty()) return zero_;
            w.cancel_common(p, q, rational);
            const auto lo = lower.number_properties(), hi = upper.number_properties();
            const bool left = lo && !lo->finite, right = hi && !hi->finite;
            std::vector<Window> windows;
            std::vector<PiecewiseBranch> zeros;
            auto result = product ? one_ : zero_;
            if (product) {
                for (const auto &root : shift::integer_roots(p, w)) {
                    if (shift::excludes(root, lower, upper, w)) continue;
                    if (same_structure(root, lower) || same_structure(root, upper)) return zero_;
                    auto inside = take(relations::logical_and(
                        take(relations::relation(RelationOp::LessEqual, lower, root, context())),
                        take(relations::relation(RelationOp::LessEqual, root, upper, context())), context()));
                    if (take(relations::truth(inside, context())).verdict() == Verdict::Proven) return zero_;
                    w.storage(w.sum(zeros.size(), 1));
                    zeros.push_back({zero_, std::move(inside)});
                }
                if (p.size() != q.size()) return {};
                const auto unit = arithmetic(Kind::Divide, p.back(), q.back());
                cancel_shifts(p, q, false, windows, w);
                cancel_shifts(q, p, true, windows, w);
                if (p.size() != 1 || q.size() != 1) return {};
                if (count) {
                    if (!take(numeric_equal(unit, one_, context()))) result = arithmetic(Kind::Power, unit, *count);
                } else {
                    // Monic factors tend to 1 after their powers of k are
                    // removed. Only the net boundary degree and unit remain.
                    std::size_t positive = 0, negative = 0;
                    for (const auto &window : windows) {
                        auto &degree = window.inverse == left ? positive : negative;
                        degree = w.sum(degree, w.product(window.width, window.factor.size() - 1));
                    }
                    const auto magnitude = arithmetic(Kind::Multiply, unit, unit);
                    const auto comparison = take(numeric_compare(magnitude, one_, context()));
                    if (comparison < 0 || (!comparison && positive < negative)) return zero_;
                    if (positive != negative || !take(numeric_equal(unit, one_, context()))) return {};
                }
            } else {
                auto divided = w.division(std::move(p), q, false, rational);
                if (!divided.quotient.empty()) {
                    if (!count) return {};
                    result = polynomial_sum(divided.quotient, lower, upper, *count);
                }
                if (!divided.remainder.empty() &&
                    !additive_reduction(std::move(divided.remainder), std::move(q), windows, w)) return {};
            }
            for (const auto &window : windows) {
                if (count && count->number_properties() && take(numeric_compare(*count,
                    take(numbers::from_unsigned(window.width, context())), context())) < 0) return {};
                w.storage(window.width);
                std::vector<Expression> roots;
                if (!lo || !hi) {
                    const auto width = take(numbers::from_unsigned(window.width, context()));
                    for (auto &root : shift::integer_roots(window.factor, w)) {
                        // A singular boundary requires the range to intersect
                        // [root, root+h]; the empty branch is handled outside.
                        if (shift::excludes(root, arithmetic(Kind::Subtract, lower, width), upper, w)) continue;
                        w.storage(w.sum(roots.size(), 1));
                        roots.push_back(std::move(root));
                    }
                }
                for (std::size_t j = 0; j < window.width; ++j) {
                    w.step();
                    const auto index = take(numbers::from_unsigned(j, context()));
                    auto first = product ? one_ : zero_, last = first;
                    if (!left) first = boundary(window, arithmetic(Kind::Subtract, lower,
                        arithmetic(Kind::Add, index, one_)), roots, w);
                    if (!right) last = boundary(window, arithmetic(Kind::Subtract, upper, index), roots, w);
                    if (window.inverse) std::swap(first, last);
                    const auto term = arithmetic(product ? Kind::Divide : Kind::Subtract, last, first);
                    result = arithmetic(product ? Kind::Multiply : Kind::Add, result, term);
                }
            }
            if (!zeros.empty()) result = take(piecewise(std::move(zeros), std::move(result), context()));
            return normal(result);
        } catch (const series::Unsupported &) { return {}; }
    }
    void append_conditions(series::Work &work) {
        for (auto &condition : work.conditions) {
            take(execution_.terms(conditions_.size() + 1));
            conditions_.push_back(std::move(condition));
        }
        work.conditions.clear();
    }
    std::optional<Expression> weighted_sum(const Expression &body, const Expression &variable,
                                           const Expression &start, const Expression *count, bool reverse,
                                           series::Work &work) {
        const auto item = [&] {
            detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
            return series::geometric(body, variable, work, true);
        }();
        if (!item || (!count && !proven(item->base, Property::Finite))) return {};
        if (!count && !reverse && start.number_properties() && proven(start, Property::Positive)) {
            const auto weight = [&] {
                detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
                return series::monomial(item->coefficient, variable, work);
            }();
            if (weight && work.same(weight->exponent, work.negative(one_)) &&
                proven(weight->coefficient, Property::Finite)) {
                // The logarithm series also converges on the unit circle except at 1.
                auto argument = work.arithmetic(Kind::Subtract, one_, item->base);
                auto margin = work.arithmetic(Kind::Subtract, one_, work.absolute(item->base));
                if (work.query(argument, Property::Nonzero) == Verdict::Disproven ||
                    work.query(margin, Property::Nonnegative) == Verdict::Disproven) return {};
                work.require(argument, Property::Nonzero);
                work.require(margin, Property::Nonnegative);
                auto result = work.negative(take(apply(Function::Ln, argument, context())));
                for (auto k = one_; work.compare(k, start) < 0; k = arithmetic(Kind::Add, k, one_)) {
                    work.step();
                    result = work.arithmetic(Kind::Subtract, result, work.arithmetic(Kind::Divide,
                        work.arithmetic(Kind::Power, item->base, k), k));
                }
                append_conditions(work);
                return work.coefficient_product(Kind::Multiply, weight->coefficient, result);
            }
        }
        if (!count && !proven(item->base, Property::Nonzero)) return {};
        const auto ratio = reverse ? work.arithmetic(Kind::Divide, one_, item->base) : item->base;
        if (!count) {
            const auto comparison = series::unit_comparison(ratio, work);
            if (!comparison || *comparison >= 0) return {};
        }
        auto polynomial = [&] {
            detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
            return take(algebra::coefficients(item->coefficient, variable, algebra::CoefficientDomain::Symbolic, context()));
        }();
        if (!polynomial || !polynomial->conditions.empty()) return {};
        auto &q = polynomial->coefficients;
        const auto divisor = work.arithmetic(Kind::Subtract, one_, ratio);
        std::optional<Expression> unit_sum;
        if (count) {
            const auto upper = arithmetic(Kind::Subtract, arithmetic(Kind::Add, start, *count), one_);
            work.require(ratio, Property::Finite);
            if (!proven(start, Property::Positive)) {
                if (work.is_zero(ratio)) return {};
                work.require(ratio, Property::Nonzero);
            }
            auto guarded = take(analysis::range_conditions(work.conditions, {variable, start, upper}, context()));
            if (!guarded) return {};
            for (auto &condition : *guarded) {
                take(execution_.terms(conditions_.size() + 1));
                conditions_.push_back(std::move(condition));
            }
            if (work.is_zero(divisor)) return polynomial_sum(q, start, upper, *count);
            if (!proven(divisor, Property::Nonzero)) {
                auto coefficients = q;
                unit_sum = polynomial_sum(coefficients, start, upper, *count);
            }
        }
        // Reflect a left tail, then solve Q(k) - r Q(k+1) = P(k).
        // In the falling basis each row couples only two adjacent coefficients.
        if (reverse)
            for (std::size_t j = 1; j < q.size(); j += 2) q[j] = work.negative(q[j]);
        series::falling_coefficients(q, execution_);
        for (std::size_t j = q.size(); j-- > 0;) {
            work.step();
            if (j + 1 < q.size()) {
                const auto scale = arithmetic(Kind::Multiply, ratio, take(numbers::from_unsigned(j + 1, context())));
                q[j] = arithmetic(Kind::Add, q[j], arithmetic(Kind::Multiply, scale, q[j + 1]));
            }
            q[j] = arithmetic(Kind::Divide, q[j], divisor);
        }
        const auto primitive = [&](const Expression &k) {
            if (q.empty()) return zero_;
            auto value = q.back();
            for (std::size_t j = q.size() - 1; j > 0; --j) {
                const auto factor = arithmetic(Kind::Subtract, k, take(numbers::from_unsigned(j - 1, context())));
                value = arithmetic(Kind::Add, q[j - 1], arithmetic(Kind::Multiply, factor, value));
            }
            return arithmetic(Kind::Multiply, value, arithmetic(Kind::Power, ratio, k));
        };
        auto result = primitive(reverse ? work.negative(start) : start);
        if (count) result = arithmetic(Kind::Subtract, result, primitive(arithmetic(Kind::Add, start, *count)));
        if (unit_sum) {
            const auto unit = take(relations::relation(RelationOp::Equal, ratio, one_, context()));
            return take(piecewise({{*unit_sum, unit}}, std::move(result), context()));
        }
        return result;
    }
    std::optional<Expression> series_sum(const Expression &body, const Expression &variable,
                                         const Expression &start, const Expression *count, bool reverse) {
        series::Work work(context());
        const auto geometric = [&] {
            detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
            return series::geometric(body, variable, work);
        }();
        if (!geometric) {
            if (auto sum = weighted_sum(body, variable, start, count, reverse, work)) return sum;
            if (count || reverse || !start.number_properties() || !proven(start, Property::Positive))
                return {};
            const auto item = [&] {
                detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
                return series::monomial(body, variable, work);
            }();
            if (!item || !proven(item->exponent, Property::Integer) ||
                work.compare(item->exponent, work.negative(one_)) >= 0 ||
                !proven(item->coefficient, Property::Finite))
                return {};
            auto prefix = zero_;
            for (auto k = one_; work.compare(k, start) < 0; k = arithmetic(Kind::Add, k, one_)) {
                work.step();
                prefix = arithmetic(Kind::Add, prefix, arithmetic(Kind::Power, k, item->exponent));
            }
            const auto sum = take(apply(Function::Zeta, work.negative(item->exponent), context()));
            return work.coefficient_product(Kind::Multiply, item->coefficient,
                work.is_zero(prefix) ? sum : arithmetic(Kind::Subtract, sum, prefix));
        }

        // Range bodies are held until emptiness has been decided.
        const auto coefficient = work.normal(geometric->coefficient);
        const auto base = work.normal(geometric->base);
        work.require(coefficient, Property::Finite);
        work.require(base, Property::Finite);
        // Unlike convergence, a sum must be defined at every included index.
        if (work.is_zero(base) && !reverse) {
            if (count && !proven(start, Property::Positive)) return {};
            work.require(start, Property::Positive);
        } else if (reverse || !proven(start, Property::Positive)) {
            work.require(base, Property::Nonzero);
        }
        const auto ratio = reverse ? work.arithmetic(Kind::Divide, one_, base) : base;
        if (!count && !work.is_zero(coefficient)) {
            if (const auto comparison = series::unit_comparison(ratio, work)) {
                if (*comparison >= 0) return {};
            } else {
                const auto margin = work.arithmetic(Kind::Subtract, one_, work.absolute(ratio));
                if (work.query(margin, Property::Positive) == Verdict::Disproven) return {};
                work.require(margin, Property::Positive);
            }
        }
        append_conditions(work);
        if (work.is_zero(coefficient) || work.is_zero(base)) return zero_;
        const auto denominator = arithmetic(Kind::Subtract, one_, ratio);
        if (count && work.is_zero(denominator))
            return arithmetic(Kind::Multiply, coefficient, *count);
        auto numerator = work.coefficient_product(Kind::Multiply, coefficient, work.arithmetic(Kind::Power, base, start));
        if (count) {
            const auto tail = arithmetic(Kind::Subtract, one_, arithmetic(Kind::Power, ratio, *count));
            numerator = arithmetic(Kind::Multiply, numerator, tail);
        }
        auto sum = arithmetic(Kind::Divide, numerator, denominator);
        if (count && !proven(denominator, Property::Nonzero)) {
            const auto unit = take(relations::relation(RelationOp::Equal, ratio, one_, context()));
            sum = take(piecewise({{arithmetic(Kind::Multiply, coefficient, *count), unit}},
                std::move(sum), context()));
        }
        return sum;
    }
    std::optional<Expression> binomial_sum(const Expression &body, const IntegerRange &range) {
        const auto &k = range.variable;
        const auto &n = range.upper;
        if (!same_structure(range.lower, zero_) || !independent(n, k)) return {};
        const auto complement = arithmetic(Kind::Subtract, n, k);
        std::optional<Expression> left, right;
        auto weight = one_;
        const auto collect = [&](const auto &self, const Expression &term) -> bool {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            take(execution_.step());
            if (term.kind() == Kind::Multiply || term.kind() == Kind::NaryMultiply) {
                for (std::size_t i = 0; i < term.child_count(); ++i)
                    if (!self(self, take(term.child(i)))) return false;
                return true;
            }
            if (term.kind() == Kind::Power) {
                const auto base = take(term.child(0));
                if (base.function() == Function::Binomial &&
                    same_structure(take(term.child(1)), take(integer(2, context()))))
                    return self(self, base) && self(self, base);
            }
            if (term.function() == Function::Binomial) {
                const auto top = take(term.child(0)), bottom = take(term.child(1));
                if (!independent(top, k)) return false;
                if (same_structure(bottom, k)) {
                    if (!left) left = top;
                    else if (!right && same_structure(top, n)) right = top;
                    else if (!right && same_structure(*left, n)) { right = *left; left = top; }
                    else return false;
                } else if (!right && same_structure(bottom, complement)) right = top;
                else return false;
                return true;
            }
            weight = same_structure(weight, one_) ? term : arithmetic(Kind::Multiply, weight, term);
            return true;
        };
        if (!collect(collect, body)) return {};
        if (!left && right && same_structure(*right, n)) left.swap(right);
        if (!left || (!right && !same_structure(*left, n))) return {};

        series::Work work(context());
        auto base = one_;
        auto polynomial = [&] {
            detail::AssumptionScope scope(context(), k, BindingDomain::Integer);
            if (!right) {
                if (auto geometric = series::geometric(weight, k, work, true)) {
                    weight = geometric->coefficient;
                    base = geometric->base;
                }
            }
            return take(algebra::coefficients(weight, k, algebra::CoefficientDomain::Symbolic, context()));
        }();
        if (!polynomial || !polynomial->conditions.empty()) return {};
        if (right) {
            for (const auto *top : {&*left, &*right}) {
                if (same_structure(*top, n)) continue;
                if (work.query(*top, Property::Natural) == Verdict::Disproven) return {};
                work.require(*top, Property::Natural);
            }
        } else {
            for (auto property : {Property::Finite, Property::Nonzero}) {
                if (work.query(base, property) == Verdict::Disproven) return {};
                work.require(base, property);
            }
        }
        auto guards = take(analysis::range_conditions(work.conditions, range, context()));
        if (!guards) return {};

        // Concrete Mathematics, ch. 5: absorb (k)_j into C(a,k), then
        // extract [x^(n-j)] from (1+x)^(a+b-j) by Vandermonde.
        auto &a = polynomial->coefficients;
        series::falling_coefficients(a, execution_);
        const auto total = right ? arithmetic(Kind::Add, *left, *right) : work.arithmetic(Kind::Add, one_, base);
        const auto nonzero = right ? Verdict::Undetermined : work.query(total, Property::Nonzero);
        auto result = zero_;
        for (std::size_t j = 0; j < a.size(); ++j) {
            if (same_structure(a[j], zero_)) continue;
            const auto order = take(numbers::from_unsigned(j, context()));
            if ((detail::number(n) && take(numeric_compare(n, order, context())) < 0) ||
                (detail::number(*left) && take(numeric_compare(*left, order, context())) < 0)) break;
            const auto degree = arithmetic(Kind::Subtract, n, order);
            auto term = a[j];
            if (j) {
                const auto falling = take(apply(Function::Falling, {*left, order}, context()));
                term = arithmetic(Kind::Multiply, term, falling);
            }
            if (right) {
                const auto top = arithmetic(Kind::Subtract, total, order);
                const auto choose = take(apply(Function::Binomial, {top, degree}, context()));
                term = arithmetic(Kind::Multiply, term, choose);
                if (j) {
                    auto outside = take(relations::relation(RelationOp::Less, n, order, context()));
                    if (!same_structure(*left, n))
                        outside = take(relations::logical_or(outside,
                            take(relations::relation(RelationOp::Less, *left, order, context())), context()));
                    term = take(piecewise({{zero_, outside}}, term, context()));
                }
            } else {
                if (j && !same_structure(base, one_))
                    term = arithmetic(Kind::Multiply, term, arithmetic(Kind::Power, base, order));
                // At n=j the empty power is one even when the bases cancel.
                if (nonzero == Verdict::Proven) {
                    term = arithmetic(Kind::Multiply, term, arithmetic(Kind::Power, total, degree));
                } else if (!same_structure(n, order)) {
                    const auto diagonal = take(relations::relation(RelationOp::Equal, n, order, context()));
                    auto rest = zero_;
                    if (nonzero == Verdict::Undetermined) {
                        rest = arithmetic(Kind::Multiply, term, arithmetic(Kind::Power, total, degree));
                        if (j) {
                            auto outside = take(relations::relation(RelationOp::Less, n, order, context()));
                            rest = take(piecewise({{zero_, outside}}, rest, context()));
                        }
                    }
                    term = take(piecewise({{term, diagonal}}, rest, context()));
                }
            }
            result = arithmetic(Kind::Add, result, term);
        }
        work.conditions = std::move(*guards);
        append_conditions(work);
        return result;
    }
    std::optional<Expression> finite_sum(const Expression &body, const IntegerRange &range,
                                         const Expression &count) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        const auto &k = range.variable;
        if (auto sum = closed_sum(body, k, range.lower, range.upper, count)) return sum;
        if (detail::number(range.lower) && same_structure(range.lower, range.upper)) return {};
        // Reduce the entire rational function first: individual summands
        // can have nonzero discrete residues even when their sum has none.
        if (auto sum = telescope(body, k, range.lower, range.upper, &count, false)) return sum;
        const auto kind = body.kind();
        if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::NaryAdd) {
            std::optional<Expression> total;
            for (std::size_t i = 0; i < body.child_count(); ++i) {
                auto part = finite_sum(take(body.child(i)), range, count);
                if (!part) return {};
                total = total ? arithmetic(kind == Kind::Subtract ? kind : Kind::Add, *total, *part)
                              : std::move(*part);
            }
            return total;
        }
        if (auto sum = binomial_sum(body, range)) return sum;
        if (kind == Kind::Multiply) {
            for (std::size_t i = 0; i < 2; ++i) {
                const auto scalar = take(body.child(i));
                if (!independent(scalar, k) || !proven(scalar, Property::Finite)) continue;
                auto sum = finite_sum(take(body.child(1 - i)), range, count);
                if (!sum) return {};
                return arithmetic(Kind::Multiply, scalar, *sum);
            }
        }
        if (auto sum = calculus::gosper_sum(body, range, context())) return sum;
        if (detail::number(range.upper)) return {};
        return calculus::zeilberger_sum(body, range, context());
    }
    std::optional<Expression> closed_sum(const Expression &body, const Expression &variable,
                                       const Expression &lower, const Expression &upper,
                                       const Expression &count) {
        if (independent(body, variable))
            return arithmetic(Kind::Multiply, count, body);
        if (auto sum = series_sum(body, variable, lower, &count, false)) return sum;

        // Extract on the bound integer scope, independent of outer assumptions on the index.
        auto coefficients = [&] {
            detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
            return take(algebra::coefficients(body, variable, algebra::CoefficientDomain::Symbolic, context()));
        }();
        if (!coefficients || !coefficients->conditions.empty()) return {};
        return polynomial_sum(coefficients->coefficients, lower, upper, count);
    }
    Expression polynomial_sum(Poly &a, const Expression &lower, const Expression &upper, const Expression &count) {
        if (a.size() > 2) {
            series::falling_coefficients(a, execution_);
            // Delta (k)_(j+1) = (j+1) (k)_j.
            for (std::size_t j = 1; j < a.size(); ++j)
                a[j] = arithmetic(Kind::Divide, a[j], take(numbers::from_unsigned(j + 1, context())));
            const auto primitive = [&](const Expression &k) {
                auto value = a.back();
                for (std::size_t j = a.size() - 1; j > 0; --j) {
                    auto factor = arithmetic(Kind::Subtract, k, take(numbers::from_unsigned(j, context())));
                    value = arithmetic(Kind::Add, a[j - 1], arithmetic(Kind::Multiply, factor, value));
                }
                return arithmetic(Kind::Multiply, k, value);
            };
            return arithmetic(Kind::Subtract, primitive(arithmetic(Kind::Add, upper, one_)), primitive(lower));
        }
        if (a.empty()) return zero_;
        auto average = a.front();
        if (a.size() == 2) {
            const auto midpoint = arithmetic(Kind::Divide, arithmetic(Kind::Add, lower, upper),
                take(integer(2, context())));
            average = arithmetic(Kind::Add, average, arithmetic(Kind::Multiply, a[1], midpoint));
        }
        return arithmetic(Kind::Multiply, count, average);
    }
    void output(const Expression &value, std::size_t &nodes) {
        take(execution_.step());
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution_.limits().max_output_nodes - nodes)
            throw Failure{ErrorCode::ResourceLimit, "summation or product output budget exhausted"};
        nodes += size;
    }
    Result finish(Expression value) {
        std::size_t nodes = 0;
        output(value, nodes);
        for (const auto &condition : conditions_) output(condition.subject, nodes);
        const auto kind = conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions_));
    }
    Result unresolved(const Expression &input) {
        std::size_t nodes = 0;
        output(input, nodes);
        return semantics::detail::SemanticAccess::result(ResultKind::Unevaluated, input, {});
    }
    detail::Execution execution_;
    Expression zero_, one_;
    std::vector<semantics::Condition> conditions_;
};

Outcome<Result> evaluate_range(Expression expression, Kind kind, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> {
        try { return RangeWork(context).run(expression, kind); }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace

Outcome<Expression> summation(Expression body, IntegerRange range, Context &context) {
    return range_expression(Kind::Summation, std::move(body), std::move(range), context);
}
Outcome<Expression> product(Expression body, IntegerRange range, Context &context) {
    return range_expression(Kind::Product, std::move(body), std::move(range), context);
}
namespace analysis {
namespace {
bool exclude_zeros(const Expression &value, const IntegerRange &range,
                   std::vector<semantics::Condition> &conditions, Context &context) {
    try {
        algebra::polynomial_detail::RationalProjection projection(range.variable, context);
        auto &work = projection.work();
        auto fraction = [&] {
            detail::AssumptionScope binding(context, range.variable, BindingDomain::Integer);
            return projection.input(value);
        }();
        if (!work.premises().empty() || fraction.numerator.empty()) return false;
        std::vector<semantics::Condition> guards;
        const auto exclude = [&](const Poly &polynomial) {
            for (const auto &root : shift::integer_roots(polynomial, work)) {
                if (shift::excludes(root, range.lower, range.upper, work)) continue;
                auto outside = take(relations::logical_or(
                    take(relations::relation(RelationOp::Less, root, range.lower, context)),
                    take(relations::relation(RelationOp::Less, range.upper, root, context)), context));
                const auto verdict = take(semantics::resolve(take(relations::truth(outside, context)), context));
                if (verdict == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "range includes a zero of a required nonzero factor"};
                if (verdict == Verdict::Undetermined) guards.push_back({std::move(outside), Property::Truth});
            }
        };
        for (const auto &hole : projection.holes()) exclude(hole);
        exclude(fraction.numerator);
        conditions.insert(conditions.end(), guards.begin(), guards.end());
        return true;
    } catch (const series::Unsupported &) { return false; }
}
} // namespace

Outcome<std::optional<std::vector<semantics::Condition>>> range_conditions(
    const std::vector<semantics::Condition> &conditions, const IntegerRange &range, Context &context) {
    using Output = std::optional<std::vector<semantics::Condition>>;
    return detail::guarded([&]() -> Outcome<Output> {
        try {
            Output result(std::in_place);
            if (conditions.empty()) return result;
            const auto &[index, lower, upper] = range;
            detail::Execution execution(context);
            if (take(detail::structural_equal(lower, upper, execution)))
                return Output{take(semantics::specialize_conditions(conditions,
                    take(rule(index, lower, context)), context))};
            auto included = take(relations::relation(RelationOp::LessEqual, lower, upper, context));
            const auto nonempty = take(semantics::resolve(take(relations::truth(included, context)), context));
            if (nonempty == Verdict::Disproven) return result;
            for (const auto &condition : conditions) {
                const bool local = take(semantics::detail::condition_occurs_free(condition, index, execution));
                if (!local && nonempty == Verdict::Proven) {
                    result->push_back(condition);
                    continue;
                }
                if (local && !condition.scope &&
                    ((condition.property == Property::Nonzero && condition.truth) ||
                     (condition.property == Property::Zero && !condition.truth)) &&
                    exclude_zeros(condition.subject, range, *result, context)) continue;
                auto predicate = take(solve::condition_predicate(condition, context));
                if (!predicate) return Output{};
                if (local) {
                    // The bounds can contain a free occurrence of the index name.
                    auto k = take(detail::fresh_variable(index.symbol_name(), {&lower, &upper, &*predicate}, execution));
                    auto body = take(substitute(*predicate, take(rule(index, k, context)), context));
                    auto member = take(relations::logical_and(
                        take(relations::relation(RelationOp::LessEqual, lower, k, context)),
                        take(relations::relation(RelationOp::LessEqual, k, upper, context)), context));
                    *predicate = take(quantifier(QuantifierType::ForAll, k,
                        take(sets::number_domain(NumberDomain::Integers, context)),
                        take(relations::logical_implies(member, body, context)), context));
                } else *predicate = take(relations::logical_implies(included, *predicate, context));
                const auto verdict = take(semantics::resolve(take(relations::truth(*predicate, context)), context));
                if (verdict == Verdict::Disproven)
                    throw Failure{ErrorCode::Domain, "range includes an undefined term"};
                if (verdict == Verdict::Undetermined) result->push_back({std::move(*predicate), Property::Truth});
            }
            return result;
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<Result> sum(Expression expression, Context &context) {
    return evaluate_range(std::move(expression), Kind::Summation, context);
}
Outcome<Result> product(Expression expression, Context &context) {
    return evaluate_range(std::move(expression), Kind::Product, context);
}
Outcome<Result> sum(Expression body, IntegerRange range, Context &context) {
    auto expression = summation(std::move(body), std::move(range), context);
    if (!expression) return expression.error();
    return sum(std::move(expression).value(), context);
}
Outcome<Result> product(Expression body, IntegerRange range, Context &context) {
    auto expression = lmcas::product(std::move(body), std::move(range), context);
    if (!expression) return expression.error();
    return analysis::product(std::move(expression).value(), context);
}
} // namespace analysis
} // namespace lmcas
