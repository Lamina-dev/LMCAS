#include <lmcas/series.hpp>

#include "series_internal.hpp"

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

} // namespace lmcas::analysis
