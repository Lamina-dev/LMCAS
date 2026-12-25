#include <lmcas/series.hpp>
#include <lmcas/linear_algebra.hpp>
#include <algorithm>

#include "internal.hpp"
#include "calculus/gosper.hpp"
#include "calculus/limits/internal.hpp"

namespace lmcas::analysis {
namespace series_detail {

/* Separate the parity character (-1)^n from a real amplitude. Products and
 * reciprocals multiply the same character; two such factors cancel. */
Alternating alternating(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (value.kind() == Kind::Power) {
        const auto base = take(value.child(0));
        if (const auto properties = base.number_properties(); properties && properties->finite &&
            properties->signbit && !properties->zero) {
            const auto exponent = take(value.child(1));
            bool odd = true, negative = false;
            if (!work.same(exponent, index)) {
                if (!work.depends(exponent, index)) return {value, false};
                const auto polynomial = take(algebra::coefficients(
                    exponent, index, algebra::CoefficientDomain::Integer, work.context()));
                if (!polynomial || !polynomial->conditions.empty()) return {value, false};
                // Modulo two every positive power of n equals n.
                odd = false;
                for (std::size_t i = 0; i < polynomial->coefficients.size(); ++i) {
                    work.step();
                    if (work.query(polynomial->coefficients[i], Property::Odd) == Verdict::Proven) {
                        if (i) odd = !odd;
                        else negative = true;
                    }
                }
            }
            const auto magnitude = work.absolute(base);
            auto amplitude = work.compare(magnitude, work.one) == 0 ? work.one
                : work.arithmetic(Kind::Power, magnitude, exponent);
            if (negative) amplitude = work.negative(amplitude);
            return {std::move(amplitude), odd};
        }
    }
    if (value.kind() == Kind::Negate) {
        const auto child = take(value.child(0));
        auto item = alternating(child, index, work);
        item.amplitude = work.same(item.amplitude, child) ? value : work.negative(item.amplitude);
        return item;
    }
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide) {
        const auto left = take(value.child(0)), right = take(value.child(1));
        auto a = alternating(left, index, work);
        auto b = alternating(right, index, work);
        if (work.same(a.amplitude, left) && work.same(b.amplitude, right)) return {value, false};
        return {work.coefficient_product(value.kind(), a.amplitude, b.amplitude), a.odd != b.odd};
    }
    return {value, false};
}

bool discrete_power(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (value.kind() == Kind::Power && work.depends(take(value.child(1)), index)) {
        const auto base = take(value.child(0));
        if (work.query(base, Property::Nonnegative) != Verdict::Proven) return true;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (discrete_power(take(value.child(i)), index, work)) return true;
    return false;
}
} // namespace series_detail

namespace {
using namespace series_detail;

bool finite(const Expression &value, Work &work) {
    return work.query(value, Property::Real) == Verdict::Proven;
}
std::optional<Expression> ordinary_limit(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, index)) {
        work.require(value, Property::ExtendedReal);
        return work.normal(value);
    }
    if (auto item = monomial(value, index, work)) {
        work.require(item->coefficient, Property::Real);
        const int exponent = work.compare(item->exponent, work.zero);
        if (exponent < 0 || work.is_zero(item->coefficient)) return work.zero;
        if (!exponent) return item->coefficient;
        if (work.query(item->coefficient, Property::Positive) == Verdict::Proven) return work.infinite();
        if (work.query(item->coefficient, Property::Nonnegative) == Verdict::Disproven) return work.infinite(false);
        return {};
    }
    if (value.kind() == Kind::Power && work.same(take(value.child(1)), index)) {
        const auto base = take(value.child(0));
        if (const auto properties = base.number_properties(); properties && properties->finite) {
            const auto stored = work.real_value(base);
            if (work.compare(stored, work.zero) < 0) return {};
            const int comparison = work.compare(stored, work.one);
            if (comparison < 0) return work.zero;
            if (!comparison) return base;
            return work.infinite();
        }
    }
    if (value.kind() == Kind::Negate) {
        const auto inner = ordinary_limit(take(value.child(0)), index, work);
        return inner ? std::optional<Expression>(work.negative(*inner)) : std::nullopt;
    }
    if (value.kind() == Kind::Multiply || value.kind() == Kind::Divide ||
        value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
        const auto a = ordinary_limit(take(value.child(0)), index, work);
        const auto b = ordinary_limit(take(value.child(1)), index, work);
        if (a && b) {
            const bool af = finite(*a, work), bf = finite(*b, work);
            bool defined = af && bf;
            if (value.kind() == Kind::Divide) defined = bf && !work.is_zero(*b);
            else if (value.kind() == Kind::Multiply)
                defined = (af || bf) && !(af && work.is_zero(*a) && !bf) && !(bf && work.is_zero(*b) && !af);
            if (defined) return work.arithmetic(value.kind(), *a, *b);
        }
    }
    // A certified real-tail limit restricts to every integer subsequence.
    // The converse is false; in particular, a real phase is not a parity proof.
    if (discrete_power(value, index, work)) return {};
    return work.tail_limit(value, index);
}

bool two_periodic(const Expression &value, const Expression &index, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    work.step();
    if (!work.depends(value, index)) return true;
    if (value.kind() == Kind::Power && work.same(take(value.child(1)), index)) {
        const auto base = take(value.child(0));
        if (const auto properties = base.number_properties(); properties && properties->finite)
            return work.compare(base, work.negative(work.one)) == 0 || work.compare(base, work.one) == 0;
    }
    switch (value.kind()) {
    case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
    case Kind::Power: case Kind::Negate: case Kind::Complex: case Kind::Call:
    case Kind::Approximate: case Kind::RoundResult: break;
    default: return false;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!two_periodic(take(value.child(i)), index, work)) return false;
    return true;
}

Expression periodic_extreme(const Expression &term, const Expression &index, bool upper, Work &work) {
    // Periodicity is established structurally before evaluating the two residue
    // classes. Public evaluation retains every implicit/explicit rounding step.
    const auto odd = work.normal(take(substitute(term,
        take(rule(index, work.one, work.context())), work.context())));
    const auto even = work.normal(take(substitute(term,
        take(rule(index, take(integer(2, work.context())), work.context())), work.context())));
    if (!odd.number_properties() || !even.number_properties()) throw Unsupported{};
    const int comparison = work.compare(odd, even);
    return (upper ? comparison >= 0 : comparison <= 0) ? odd : even;
}

bool direct_numeric_power(const Expression &value, const Expression &index, Work &work) {
    if (value.kind() != Kind::Power) return false;
    const auto base = take(value.child(0)), exponent = take(value.child(1));
    return (work.same(base, index) && exponent.number_properties() && exponent.number_properties()->finite) ||
        (work.same(exponent, index) && base.number_properties() && base.number_properties()->finite);
}

Outcome<std::optional<SequenceLimit>> extreme(
    Expression term, Expression index, bool upper, Context &context) {
    return recognized<SequenceLimit>([&] {
        Work work(context);
        work.variable(index);
        work.input(term);
        detail::AssumptionScope binding(context, index, BindingDomain::Integer);
        const std::vector<Condition> tail{{index, Property::Positive, true}};
        detail::AssumptionScope positive(context, tail);
        if (take(detail::limit_has_rounding(term, work.execution)) && work.depends(term, index)) {
            if (two_periodic(term, index, work)) {
                auto value = periodic_extreme(term, index, upper, work);
                work.output(value);
                work.finish();
                return SequenceLimit{std::move(value), std::move(work.conditions)};
            }
            if (!direct_numeric_power(term, index, work)) throw Unsupported{};
        }
        const auto split = alternating(term, index, work);
        auto value = ordinary_limit(split.amplitude, index, work);
        if (!value) throw Unsupported{};
        if (split.odd) {
            // Even and odd indices are both unbounded. A convergent real
            // amplitude therefore gives the two limits +/-abs(amplitude).
            *value = work.absolute(*value);
            if (!upper) *value = work.negative(*value);
        }
        work.output(*value);
        work.finish();
        return SequenceLimit{std::move(*value), std::move(work.conditions)};
    });
}
} // namespace

Outcome<std::optional<RecurrenceSolution>> linear_recurrence(
    const std::vector<Expression> &coefficients, Expression forcing, const std::vector<Expression> &initial,
    Expression first, Expression index, Context &context) {
    return recognized<RecurrenceSolution>([&] {
        Work work(context);
        work.variable(index);
        work.coefficients(coefficients);
        work.coefficients(initial);
        work.input(first);
        work.input(forcing);
        if (initial.empty() || initial.size() != coefficients.size())
            throw Failure{ErrorCode::InvalidArgument, "recurrence needs one initial value per lag"};
        const auto constant = [&](const Expression &value) {
            if (work.depends(value, index))
                throw Failure{ErrorCode::InvalidArgument, "recurrence data depend on the index"};
            if (value.precision()) throw Unsupported{};
            work.require(value, Property::Finite);
        };
        constant(first);
        for (const auto &value : initial) constant(value);
        const auto dependent = [&](const Expression &value) { return work.depends(value, index); };
        const bool variable = dependent(forcing) || std::any_of(coefficients.begin(), coefficients.end(), dependent);
        if (!variable) {
            constant(forcing);
            for (const auto &value : coefficients) constant(value);
        }
        work.require(first, Property::Integer);
        const auto n = work.arithmetic(Kind::Subtract, index, first);
        work.require(n, Property::Natural);
        detail::AssumptionScope premises(context, work.conditions);
        auto result = variable
            ? calculus::rational_recurrence(coefficients, forcing, initial, first, index, context)
            : companion_recurrence(coefficients, forcing, initial, n, index, context);
        work.output(result.value);
        if (result.limit) work.output(*result.limit);
        work.finish();
        result.conditions = std::move(work.conditions);
        return result;
    });
}

RecurrenceSolution series_detail::companion_recurrence(const Coefficients &coefficients,
    const Expression &forcing, const Coefficients &initial, const Expression &n,
    const Expression &index, Context &context) {
    Work work(context);

    // Shift by the equilibrium when it exists. Otherwise a final constant
    // coordinate carries the forcing through the same companion power.
    const auto order = coefficients.size();
    auto fixed = work.zero;
    bool affine = !work.is_zero(forcing);
    if (affine) {
        auto delta = work.one;
        for (const auto &a : coefficients) delta = work.arithmetic(Kind::Subtract, delta, a);
        if (work.query(delta, Property::Nonzero) == Verdict::Proven) {
            fixed = work.arithmetic(Kind::Divide, forcing, delta);
            affine = false;
        }
    }
    const auto size = order + affine;
    if (size > work.execution.limits().max_expansion_terms / size)
        throw Failure{ErrorCode::ResourceLimit, "recurrence matrix exceeds the expansion budget"};
    work.storage(size * size);
    Coefficients entries(size * size, work.zero);
    for (std::size_t i = 0; i + 1 < order; ++i) entries[i * size + i + 1] = work.one;
    std::reverse_copy(coefficients.begin(), coefficients.end(), entries.begin() + (order - 1) * size);
    if (affine) {
        entries[order * size - 1] = forcing;
        entries.back() = work.one;
    }
    const auto companion = take(matrix(size, size, std::move(entries), context));
    auto power = take(linear_algebra::natural_power(companion, n, context));
    if (!power) throw Unsupported{};
    auto value = affine ? take(power->child(order)) : fixed;
    for (std::size_t i = 0; i < order; ++i) {
        work.step();
        auto offset = work.arithmetic(Kind::Subtract, initial[i], fixed);
        if (!work.is_zero(offset))
            value = work.arithmetic(Kind::Add, value, work.coefficient_product(Kind::Multiply,
                take(power->child(i)), std::move(offset)));
    }

    std::optional<Expression> limit;
    if (!work.depends(value, index)) limit = value;
    else if (!affine && order == 1) {
        if (unit_comparison(coefficients.front(), work) == -1) limit = fixed;
    } else if (!affine) {
        auto spectrum = take(linear_algebra::eigenvalues(companion, context));
        bool stable = spectrum.has_value(), unit = false;
        for (std::size_t i = 0; stable && i < order; ++i) {
            const auto root = take(spectrum->child(i));
            if (!unit && work.same(root, work.one)) unit = true;
            else stable = unit_comparison(root, work) == -1;
        }
        if (stable && !unit) limit = fixed;
        if (stable && unit) {
            // The left eigenvector of a simple unit root preserves its
            // weighted sum of the state as all other modes decay.
            auto weight = work.one, total = work.zero, sum = work.zero;
            for (std::size_t i = 0; i < order; ++i) {
                total = work.arithmetic(Kind::Add, total, weight);
                sum = work.arithmetic(Kind::Add, sum,
                    work.arithmetic(Kind::Multiply, weight, initial[order - i - 1]));
                weight = work.arithmetic(Kind::Subtract, weight, coefficients[i]);
            }
            limit = work.arithmetic(Kind::Divide, sum, total);
        }
    }
    return {std::move(value), std::move(limit), {}};
}

Outcome<std::optional<SequenceLimit>> lim_sup(Expression term, Expression index, Context &context) {
    return extreme(std::move(term), std::move(index), true, context);
}
Outcome<std::optional<SequenceLimit>> lim_inf(Expression term, Expression index, Context &context) {
    return extreme(std::move(term), std::move(index), false, context);
}

} // namespace lmcas::analysis
