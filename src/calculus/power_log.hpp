#pragma once

#include "algebra/polynomial_internal.hpp"

namespace lmcas::detail {

struct PowerLog { Expression coefficient, power, log_power; };

// In decreasing scale order, the first nonzero rate must be positive.
// A zero coefficient removes only this term of the density.
struct IntegralOrder { Expression coefficient; std::vector<Expression> rates; };

// Collect c*u^a*ln(u)^b on u > 0, with c,a,b independent of x. When
// u < 1, each log power must be real before exponents are combined.
inline std::optional<PowerLog> power_log(const Expression &value, const Expression &x,
    Execution &execution, const Expression &zero, const Expression &one, bool positive_log,
    const Expression *coordinate = nullptr) {
    using algebra::polynomial_detail::take;
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (value.precision()) return {};
    if (!take(occurs_free(value, x, execution))) return PowerLog{value, zero, zero};
    const auto &u = coordinate ? *coordinate : x;
    if (take(structural_equal(value, u, execution))) return PowerLog{one, one, zero};
    const auto child = [&](std::size_t i) {
        return power_log(take(value.child(i)), x, execution, zero, one, positive_log, coordinate);
    };
    if (value.kind() == Kind::Negate) {
        auto term = child(0);
        if (term) term->coefficient = take(negate(std::move(term->coefficient), execution.context()));
        return term;
    }
    const bool divide = value.kind() == Kind::Divide;
    if (divide || value.kind() == Kind::Multiply || value.kind() == Kind::NaryMultiply) {
        auto term = child(0);
        if (!term) return {};
        const auto combine = [&](Expression &a, Expression &b, const Expression &unit, Kind op) {
            if (take(structural_equal(b, unit, execution))) return;
            if (!divide && take(structural_equal(a, unit, execution))) a = std::move(b);
            else a = take(binary(op, std::move(a), std::move(b), execution));
        };
        for (std::size_t i = 1; i < value.child_count(); ++i) {
            auto factor = child(i);
            if (!factor) return {};
            combine(term->coefficient, factor->coefficient, one, divide ? Kind::Divide : Kind::Multiply);
            combine(term->power, factor->power, zero, divide ? Kind::Subtract : Kind::Add);
            combine(term->log_power, factor->log_power, zero, divide ? Kind::Subtract : Kind::Add);
        }
        return term;
    }
    if (value.function() == Function::Sqrt && take(structural_equal(take(value.child(0)), u, execution)))
        return PowerLog{one, take(rational(one, take(integer(2, execution.context())), execution.context())), zero};
    const bool power = value.kind() == Kind::Power;
    const auto base = power ? take(value.child(0)) : value;
    const auto exponent = power ? take(value.child(1)) : one;
    if (power && take(occurs_free(exponent, x, execution))) return {};
    if (power && take(structural_equal(base, u, execution))) return PowerLog{one, exponent, zero};
    if (base.function() != Function::Ln || !take(structural_equal(take(base.child(0)), u, execution))) return {};
    if (!positive_log && (!number(exponent) || !number(exponent)->is_integer())) return {};
    return PowerLog{one, zero, exponent};
}

} // namespace lmcas::detail
