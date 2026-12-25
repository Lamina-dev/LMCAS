#include "polynomial_resultant.hpp"

namespace lmcas::algebra::polynomial_detail {
namespace {
Coefficients ring_power(Coefficients base, std::size_t exponent, PolynomialWork &work) {
    work.storage(1);
    Coefficients result{work.one()};
    while (exponent) {
        work.step();
        if (exponent & 1U) result = work.convolution(result, base);
        exponent >>= 1U;
        if (exponent) base = work.convolution(base, base);
    }
    return result;
}
} // namespace

Coefficients ring_resultant(const RingPolynomial &left, const RingPolynomial &right, PolynomialWork &work) {
    if (left.empty() || right.empty()) return {};
    const auto m = left.size() - 1, n = right.size() - 1;
    if (!m) return ring_power(work.copy(left.front()), n, work);
    if (!n) return ring_power(work.copy(right.front()), m, work);
    const auto size = work.sum(m, n);
    work.storage(work.product(size, size));
    std::vector<Coefficients> entries(size * size);
    for (std::size_t row = 0; row < n; ++row)
        for (std::size_t col = 0; col <= m; ++col) {
            work.step();
            entries[row * size + row + col] = work.copy(left[m - col]);
        }
    for (std::size_t row = 0; row < m; ++row)
        for (std::size_t col = 0; col <= n; ++col) {
            work.step();
            entries[(n + row) * size + row + col] = work.copy(right[n - col]);
        }
    Coefficients previous{work.one()};
    bool negative = false;
    for (std::size_t k = 0; k + 1 < size; ++k) {
        work.step();
        std::size_t pivot = k;
        while (pivot < size && entries[pivot * size + k].empty()) {
            work.step();
            ++pivot;
        }
        if (pivot == size) return {};
        if (pivot != k) {
            for (std::size_t col = k; col < size; ++col) {
                work.step();
                std::swap(entries[k * size + col], entries[pivot * size + col]);
            }
            negative = !negative;
        }
        const auto &diagonal = entries[k * size + k];
        for (std::size_t row = k + 1; row < size; ++row) {
            for (std::size_t col = k + 1; col < size; ++col) {
                work.step();
                auto numerator = work.combined(work.convolution(diagonal, entries[row * size + col]),
                    work.convolution(entries[row * size + k], entries[k * size + col]), true);
                if (k) {
                    auto divided = work.division(std::move(numerator), previous, false, CoefficientDomain::Rational);
                    if (!divided.remainder.empty())
                        throw Failure{ErrorCode::InternalInvariant, "nonexact polynomial Bareiss division"};
                    numerator = std::move(divided.quotient);
                }
                entries[row * size + col] = std::move(numerator);
            }
            entries[row * size + k].clear();
        }
        previous = std::move(entries[k * size + k]);
    }
    auto determinant = std::move(entries.back());
    if (negative)
        for (auto &coefficient : determinant) {
            work.step();
            coefficient = take(negate(coefficient, work.context()));
        }
    return determinant;
}
} // namespace lmcas::algebra::polynomial_detail
