#pragma once

#include "polynomial_internal.hpp"

namespace lmcas::algebra::polynomial_detail {
using RingPolynomial = std::vector<Coefficients>;

// Exact Sylvester determinant over Q[x], with fraction-free polynomial elimination.
Coefficients ring_resultant(const RingPolynomial &left, const RingPolynomial &right, PolynomialWork &work);
} // namespace lmcas::algebra::polynomial_detail
