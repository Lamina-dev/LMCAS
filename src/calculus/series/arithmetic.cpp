#include <lmcas/series.hpp>

#include "internal.hpp"

namespace lmcas::analysis {
namespace {
using namespace series_detail;

void order_check(std::size_t order, Work &work) {
    work.step();
    if (!order) throw Failure{ErrorCode::InvalidArgument, "series order must be positive"};
    work.storage(order);
}
std::size_t valuation(const Coefficients &a, std::size_t i, Work &work) {
    while (i < a.size() && work.is_zero(a[i])) { work.step(); ++i; }
    return i;
}
Coefficients finish(Coefficients values, Work &work) {
    for (const auto &value : values) work.output(value);
    return values;
}
} // namespace

Outcome<std::vector<Expression>> add_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b, Context &context) {
    return detail::guarded([&]() -> Outcome<Coefficients> {
        try {
            Work work(context);
            work.coefficients(a);
            work.coefficients(b);
            work.storage(std::max(a.size(), b.size()));
            Coefficients result;
            result.reserve(std::max(a.size(), b.size()));
            for (std::size_t i = 0; i < std::max(a.size(), b.size()); ++i) {
                work.step();
                result.push_back(i >= a.size() ? b[i] : i >= b.size() ? a[i]
                    : work.arithmetic(Kind::Add, a[i], b[i]));
            }
            return finish(std::move(result), work);
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::vector<Expression>> multiply_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b,
    std::size_t order, Context &context) {
    return detail::guarded([&]() -> Outcome<Coefficients> {
        try {
            Work work(context);
            order_check(order, work);
            work.coefficients(a);
            work.coefficients(b);
            return finish(convolution(a, b, order, work), work);
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<std::vector<Expression>> multiply_series(
    const std::vector<Expression> &a, const std::vector<Expression> &b, Context &context) {
    return detail::guarded([&]() -> Outcome<Coefficients> {
        try {
            Work work(context);
            work.coefficients(a);
            work.coefficients(b);
            const auto i = valuation(a, 0, work), j = valuation(b, 0, work);
            // The first unknown term enters at min(|a| + j, |b| + i).
            const auto count = std::min(a.size() - i, b.size() - j);
            return finish(convolution(a, b, i + j + count, work), work);
        } catch (const Failure &failure) { return failure; }
    });
}

namespace {
std::size_t composition_order(const Coefficients &f, const Coefficients &g, Work &work) {
    if (f.empty() || g.empty())
        throw Failure{ErrorCode::InvalidArgument, "series prefixes require a constant coefficient"};
    // For v = ord(g), the outer tail starts at v*|f|, while an error in
    // g first enters through f[r]*g^r at |g| + v*(r-1).
    const auto v = valuation(g, 1, work), r = valuation(f, 1, work);
    const auto max = std::numeric_limits<std::size_t>::max();
    if (r - 1 > max / v)
        throw Failure{ErrorCode::ResourceLimit, "series order overflow"};
    const auto offset = (r - 1) * v;
    const auto remaining = f.size() - (r - 1);
    const auto tail = remaining > g.size() / v ? g.size() : remaining * v;
    if (tail > max - offset)
        throw Failure{ErrorCode::ResourceLimit, "series order overflow"};
    return offset + tail;
}

Outcome<Coefficients> compose(const Coefficients &f, const Coefficients &g,
    std::optional<std::size_t> requested, Context &context) {
    return detail::guarded([&]() -> Outcome<Coefficients> {
        try {
            Work work(context);
            if (requested) order_check(*requested, work);
            work.coefficients(f);
            work.coefficients(g);
            if (!g.empty() && !work.is_zero(g.front()))
                throw Failure{ErrorCode::Domain, "series composition requires g(0) = 0"};
            const auto order = requested ? *requested : composition_order(f, g, work);
            if (!requested) work.storage(order);
            Coefficients result;
            // g has positive valuation, so f[k] with k >= order cannot contribute.
            auto count = std::min(f.size(), order);
            if (!requested)
                while (count && work.is_zero(f[count - 1])) { work.step(); --count; }
            if (count) {
                if (g.empty()) result.push_back(f.front());
                else {
                    result.push_back(f[--count]);
                    while (count) {
                        work.step();
                        const auto size = g.size() - 1 >= order - result.size()
                            ? order : result.size() + g.size() - 1;
                        result = convolution(result, g, size, work);
                        result.front() = work.arithmetic(Kind::Add, result.front(), f[--count]);
                    }
                }
            }
            result.resize(order, work.zero);
            return finish(std::move(result), work);
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace

Outcome<std::vector<Expression>> compose_series(
    const std::vector<Expression> &f, const std::vector<Expression> &g,
    std::size_t order, Context &context) {
    return compose(f, g, order, context);
}

Outcome<std::vector<Expression>> compose_series(
    const std::vector<Expression> &f, const std::vector<Expression> &g, Context &context) {
    return compose(f, g, std::nullopt, context);
}

namespace {
Expression product_range(std::size_t first, std::size_t last, Work &work) {
    detail::Recursion recursion(work.execution);
    if (!recursion) throw recursion.error();
    if (first == last) return take(numbers::from_unsigned(first, work.context()));
    const auto middle = first + (last - first) / 2;
    return take(multiply(product_range(first, middle, work),
        product_range(middle + 1, last, work), work.context()));
}

// For f = ax + bx^(d+1), Lagrange inversion leaves one binomial term.
// Advance the Fuss-Catalan factor by a ratio of balanced integer products.
void revert_binomial(const Coefficients &f, std::size_t d, Coefficients &result, Work &work) {
    const auto exponent = take(numbers::from_unsigned(d + 1, work.context()));
    const auto scale = work.arithmetic(Kind::Multiply, work.negative(f[d + 1]),
        work.arithmetic(Kind::Power, result[1], exponent));
    auto factor = work.one;
    auto power = result[1];
    for (std::size_t k = d + 1, r = 1; k < result.size(); k += d, ++r) {
        work.step();
        if (r > 1) {
            const auto top = k + r - 1;
            const auto numerator = product_range(top - d, top, work);
            const auto denominator = take(multiply(take(numbers::from_unsigned(r, work.context())),
                product_range(k - d + 1, k, work), work.context()));
            factor = take(divide(take(multiply(factor, numerator, work.context())), denominator, work.context()));
        }
        power = work.coefficient_product(Kind::Multiply, power, scale);
        result[k] = work.coefficient_product(Kind::Multiply, power, factor);
    }
}

// Lagrange's [x^k]g = [x^(k-1)](x/f)^k / k. Group powers in square-root
// blocks (Johansson); between full convolutions only one diagonal is needed.
void revert_dense(const Coefficients &f, Coefficients &result, Work &work) {
    const auto n = result.size() - 1;
    std::size_t block = 1;
    while (block < n / block) ++block;
    work.storage(block);
    std::vector<Coefficients> powers;
    powers.reserve(block);
    auto &unit = powers.emplace_back(n, work.zero);
    unit[0] = result[1];
    for (std::size_t k = 1; k < n; ++k) {
        auto sum = work.zero;
        for (std::size_t j = 1; j <= k && j + 1 < f.size(); ++j) {
            work.step();
            sum = work.arithmetic(Kind::Add, sum, work.arithmetic(Kind::Multiply, f[j + 1], unit[k - j]));
        }
        unit[k] = work.arithmetic(Kind::Divide, work.negative(sum), f[1]);
    }
    for (std::size_t j = 1; j < block; ++j)
        powers.push_back(convolution(powers.back(), unit, n, work));
    Coefficients giant;
    for (std::size_t start = 0; start < n; start += block) {
        for (std::size_t j = 0; j < block && start + j < n; ++j) {
            const auto degree = start + j;
            if (!degree) continue;
            auto coefficient = powers[j][degree];
            if (start) {
                const auto &high = start == block ? powers.back() : giant;
                coefficient = work.zero;
                for (std::size_t i = 0; i <= degree; ++i) {
                    work.step();
                    coefficient = work.arithmetic(Kind::Add, coefficient,
                        work.arithmetic(Kind::Multiply, high[i], powers[j][degree - i]));
                }
            }
            result[degree + 1] = work.arithmetic(Kind::Divide, coefficient,
                take(numbers::from_unsigned(degree + 1, work.context())));
        }
        if (start && start + block < n)
            giant = convolution(start == block ? powers.back() : giant, powers.back(), n, work);
    }
}
} // namespace

Outcome<algebra::PolynomialCoefficients> revert_series(
    const std::vector<Expression> &f, std::size_t order, Context &context) {
    return detail::guarded([&]() -> Outcome<algebra::PolynomialCoefficients> {
        try {
            Work work(context);
            order_check(order, work);
            work.coefficients(f);
            if (f.size() < 2 || !work.is_zero(f.front()))
                throw Failure{ErrorCode::Domain, "series reversion requires f(0) = 0 and a linear term"};
            for (const auto &value : f) work.require(value, Property::Finite);
            work.require(f[1], Property::Nonzero);
            Coefficients result(order, work.zero);
            if (order > 1) result[1] = work.arithmetic(Kind::Divide, work.one, f[1]);
            const auto count = std::min(f.size(), order);
            const auto first = valuation(f, 2, work);
            if (first < count) {
                if (valuation(f, first + 1, work) >= count)
                    revert_binomial(f, first - 1, result, work);
                else
                    revert_dense(f, result, work);
            }
            work.finish();
            return algebra::PolynomialCoefficients{finish(std::move(result), work), std::move(work.conditions)};
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<algebra::PolynomialCoefficients> revert_series(
    const std::vector<Expression> &f, Context &context) {
    return revert_series(f, f.size(), context);
}

} // namespace lmcas::analysis
