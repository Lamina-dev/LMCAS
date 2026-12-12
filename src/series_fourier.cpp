#include <lmcas/expansions.hpp>

#include "series_internal.hpp"
#include "semantics_internal.hpp"

namespace lmcas::analysis {
namespace {
using namespace series_detail;
using semantics::Result;
using semantics::ResultKind;

Expression coefficient(const Expression &body, const Expression &variable,
    const Expression &lower, const Expression &upper, Work &work,
    std::vector<semantics::Condition> &conditions) {
    const auto input_conditions = work.conditions.size();
    Result integrated = [&]() {
        detail::AssumptionScope scope(work.context(), work.conditions);
        return take(calculus::integrate(
            take(integral(body, {variable, lower, upper}, work.context())), work.context()));
    }();
    for (const auto &condition : integrated.conditions()) {
        // Conditions on bound coordinates require quantified interval proofs.
        if (work.depends(condition.subject, variable)) throw Unsupported{};
        work.require(condition.subject, condition.property, condition.truth);
    }
    // Retain unresolved integrals with finiteness conditions, including before parity cancellation.
    work.require(integrated.expression(), Property::Finite);
    for (std::size_t i = input_conditions; i < work.conditions.size(); ++i) {
        auto &condition = work.conditions[i];
        bool present = false;
        for (const auto &known : conditions)
            if (take(semantics::detail::condition_equal(condition, known, work.execution))) {
                present = true;
                break;
            }
        if (!present) {
            work.storage(input_conditions + conditions.size() + 1);
            conditions.push_back(std::move(condition));
        }
    }
    work.conditions.erase(work.conditions.begin() + static_cast<std::ptrdiff_t>(input_conditions),
                          work.conditions.end());
    return integrated.expression();
}

// Coefficients have already been checked finite, and the period is positive.
// Assemble the projection without reopening retained integral coefficients.
Expression assemble(Kind kind, Expression a, Expression b, Work &work) {
    const auto an = a.number_properties(), bn = b.number_properties();
    if (a.precision() || b.precision() ||
        detail::ExpressionAccess::get(a)->has_quantity || detail::ExpressionAccess::get(b)->has_quantity)
        return work.arithmetic(kind, std::move(a), std::move(b));
    if (an && bn)
        return take(detail::binary(kind, std::move(a), std::move(b), work.execution));
    const bool az = an && an->zero, bz = bn && bn->zero;
    if (kind == Kind::Add) {
        if (az) return b;
        if (bz) return a;
    } else {
        if (az) return a;
        if (kind == Kind::Multiply && bz) return b;
        if (bn && work.same(b, work.one)) return a;
        if (kind == Kind::Multiply && an && work.same(a, work.one)) return b;
    }
    return take(detail::make_compound(kind, {std::move(a), std::move(b)}, 0, 0, 0, work.execution));
}

Result finish(Expression value, Work &work) {
    work.output(value);
    work.finish();
    const auto kind = work.conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
    return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(work.conditions));
}
} // namespace

Outcome<std::optional<Result>> fourier_series(Expression value, Expression variable,
    Expression period, std::size_t harmonics, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<Result>> {
        try {
            Work work(context);
            work.input(value);
            work.variable(variable);
            work.input(period);
            if (work.depends(period, variable))
                throw Failure{ErrorCode::InvalidArgument, "Fourier period depends on the variable"};
            work.require(period, Property::Finite);
            work.require(period, Property::Positive);
            const auto limit = work.execution.limits().max_expansion_terms;
            if (!limit || harmonics > (limit - 1) / 2)
                throw Failure{ErrorCode::ResourceLimit, "Fourier term count exceeds the expansion budget"};
            work.storage(1 + 2 * harmonics);

            // A constant's Fourier projection is the stored value itself. In
            // particular, multiplying an approximate leaf by T and dividing
            // again would introduce rounding absent from the original function.
            if (!work.depends(value, variable)) {
                value = work.normal(std::move(value));
                work.require(value, Property::Finite);
                return std::optional<Result>{finish(std::move(value), work)};
            }
            // Variable-dependent rounded arithmetic requires its own projection proof.
            if (value.precision()) throw Unsupported{};

            period = work.normal(std::move(period));
            // An approximate period introduces rounded harmonic basis functions.
            if (harmonics && period.precision()) throw Unsupported{};
            const auto two = take(integer(2, context));
            const auto upper = work.arithmetic(Kind::Divide, period, two);
            const auto lower = work.negative(upper);
            std::vector<semantics::Condition> coefficient_conditions;
            auto result = assemble(Kind::Divide,
                coefficient(value, variable, lower, upper, work, coefficient_conditions), period, work);
            if (harmonics) {
                const auto pi = take(apply(Function::Acos, take(integer(-1, context)), context));
                const auto frequency = work.arithmetic(Kind::Divide,
                    work.arithmetic(Kind::Multiply, two, pi), period);
                const auto scale = work.arithmetic(Kind::Divide, two, period);
                auto index = work.one;
                for (std::size_t k = 0; k < harmonics; ++k) {
                    work.step();
                    const auto argument = work.arithmetic(Kind::Multiply,
                        work.arithmetic(Kind::Multiply, index, frequency), variable);
                    for (const auto function : {Function::Cos, Function::Sin}) {
                        const auto basis = take(apply(function, argument, context));
                        // Keep the original integrand graph until integration
                        // establishes its domain; cancellation cannot hide poles.
                        const auto body = take(multiply(value, basis, context));
                        auto term = assemble(Kind::Multiply, scale,
                            coefficient(body, variable, lower, upper, work, coefficient_conditions), work);
                        if (const auto number = term.number_properties(); !number || !number->zero) {
                            term = assemble(Kind::Multiply, std::move(term), basis, work);
                            result = assemble(Kind::Add, std::move(result), std::move(term), work);
                        }
                    }
                    if (k + 1 < harmonics) index = work.arithmetic(Kind::Add, index, work.one);
                }
            }
            work.storage(work.conditions.size() + coefficient_conditions.size());
            work.conditions.reserve(work.conditions.size() + coefficient_conditions.size());
            for (auto &condition : coefficient_conditions) work.conditions.push_back(std::move(condition));
            return std::optional<Result>{finish(std::move(result), work)};
        } catch (const Unsupported &) { return std::optional<Result>{}; }
          catch (const Failure &failure) { return failure; }
    });
}

} // namespace lmcas::analysis
