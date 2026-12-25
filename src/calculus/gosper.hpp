#pragma once

#include <lmcas/functions.hpp>
#include <lmcas/series.hpp>
#include <lmcas/summation.hpp>

#include "algebra/polynomial_internal.hpp"

namespace lmcas::calculus {

// A double reciprocal still excludes zeros of the original divisor. Keep
// that obligation separate from the signed multiplicity of each factor.
template<class Work>
void hypergeometric_factors(const Expression &value, std::int64_t power, Work &work) {
    using Kind = ExpressionKind;
    using algebra::polynomial_detail::take;
    using algebra::polynomial_detail::Unsupported;
    auto &context = work.execution.context();
    const auto visit = [&](const auto &self, const Expression &term, std::int64_t m, bool nonzero) -> void {
        detail::Recursion recursion(work.execution);
        if (!recursion) throw recursion.error();
        take(work.execution.step());
        switch (term.kind()) {
        case Kind::NaryMultiply: case Kind::Multiply: case Kind::Divide:
            for (std::size_t i = 0; i < term.child_count(); ++i) {
                const bool divisor = term.kind() == Kind::Divide && i != 0;
                self(self, take(term.child(i)), divisor ? -m : m, nonzero || divisor);
            }
            return;
        case Kind::Negate:
            if (m % 2) work.rational(take(integer(-1, context)), 1, false);
            return self(self, take(term.child(0)), m, nonzero);
        case Kind::Power: {
            const auto base = take(term.child(0)), exponent = take(term.child(1));
            const auto *n = detail::number(exponent);
            if (!n || !n->is_integer()) return work.exponential(base, exponent, m);
            const auto product = take(multiply(exponent, take(integer(m, context)), context));
            const auto *count = detail::number(product);
            if (exponent.precision() || take(count->bit_length(work.execution)) > 63) throw Unsupported{};
            return self(self, base, take(count->to_i64(work.execution)), nonzero || n->is_negative() || n->is_zero());
        }
        case Kind::Call:
            if (term.function() == Function::Factorial) return work.factorial(take(term.child(0)), m);
            if (term.function() == Function::Rising || term.function() == Function::Falling) {
                auto top = take(term.child(0));
                const auto order = take(term.child(1));
                bool rising = term.function() == Function::Rising;
                if (const auto *base = detail::number(top)) {
                    if (!base->is_finite() || top.precision()) throw Unsupported{};
                    if (!base->is_integer())
                        return work.pochhammer(top, order, rising, m);
                    if (base->is_zero()) {
                        // Both products are supported only at order zero.
                        rising = false;
                    } else if (base->is_negative()) {
                        // Falling(-x,j) = (-1)^j Rising(x,j), including zeros.
                        work.exponential(take(integer(-1, context)), order, m);
                        top = take(negate(top, context));
                        rising = !rising;
                    }
                }
                // Keep the support obligation even if j! later cancels.
                if (rising)
                    top = take(subtract(take(add(top, order, context)), take(integer(1, context)), context));
                work.binomial(top, order, m, nonzero);
                return work.factorial(order, m);
            }
            if (term.function() == Function::Binomial)
                return work.binomial(take(term.child(0)), take(term.child(1)), m, nonzero);
            break;
        default: break;
        }
        work.rational(term, m, nonzero);
    };
    visit(visit, value, power, power <= 0);
}

std::optional<Expression> gosper_sum(const Expression &body, const IntegerRange &range, Context &context);

analysis::RecurrenceSolution rational_recurrence(const std::vector<Expression> &coefficients,
    const Expression &forcing, const std::vector<Expression> &initial, const Expression &first,
    const Expression &index, Context &context);

} // namespace lmcas::calculus

namespace lmcas::analysis::series_detail {
RecurrenceSolution companion_recurrence(const std::vector<Expression> &coefficients,
    const Expression &forcing, const std::vector<Expression> &initial, const Expression &exponent,
    const Expression &index, Context &context);
} // namespace lmcas::analysis::series_detail
