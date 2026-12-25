#pragma once

#include "sparse_internal.hpp"

namespace lmcas::sparse::detail_sparse {
using detail::Number;

class DecimalWork {
    static NumericalPolicy working_policy(std::int64_t digits, std::size_t size, std::size_t limit) {
        if (digits <= 0 || !limit)
            throw Failure{ErrorCode::InvalidArgument, "sparse decomposition needs positive precision and iteration limit"};
        std::int64_t guard = 20;
        for (; size; size /= 10) guard += 2;
        if (digits > LMMC_DECIMAL_MAX_PRECISION - guard)
            throw Failure{ErrorCode::ResourceLimit, "sparse decomposition precision exceeds Decimal range"};
        NumericalPolicy policy;
        policy.precision = digits + guard;
        return policy;
    }
protected:
    Execution &output;
    const std::int64_t precision;
    const NumericalPolicy policy;
    Execution work;
    const Number one, threshold, roundoff;

    DecimalWork(Execution &execution, std::int64_t digits, std::size_t size, std::size_t limit)
        : output(execution), precision(digits), policy(working_policy(digits, size, limit)),
          work(output.context(), policy), one(decimal(0)), threshold(decimal(-digits - 4)),
          roundoff(decimal(8 - policy.precision)) {
        take(output.decimal_context(precision));
    }
    Number decimal(std::int64_t exponent) {
        return take(Number::stored_approximate("1e" + std::to_string(exponent), policy.precision, work));
    }
    Number real(Expression value) {
        if (!detail::number(value)) value = take(detail::evaluate_numeric(std::move(value), policy.precision, work));
        const auto *scalar = take(detail::numeric_real(value, work));
        if (!scalar || !detail::number(*scalar) || !detail::number(*scalar)->is_finite())
            throw Failure{ErrorCode::Domain, "sparse decomposition requires finite real numbers"};
        return take(detail::number(*scalar)->approximate(policy.precision, work));
    }
    Number copy(const Number &x) { return take(x.approximate(policy.precision, work)); }
    Number absolute(const Number &x) { return take(x.approximate(policy.precision, work, x.is_negative())); }
    Number root(const Number &x) { return take(x.evaluate(Function::Sqrt, policy.precision, work)); }
    Number add(const Number &x, const Number &y) { return take(Number::add(x, y, work)); }
    Number mul(const Number &x, const Number &y) { return take(Number::multiply(x, y, work)); }
    Number div(const Number &x, const Number &y) { return take(Number::divide(x, y, work)); }
    int compare(const Number &x, const Number &y) { return take(x.compare(y, work)); }
    Expression rounded(const Number &x) { return take(detail::make_number(x.approximate(precision, output), output)); }
};
} // namespace lmcas::sparse::detail_sparse
