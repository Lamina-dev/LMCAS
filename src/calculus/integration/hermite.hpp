#pragma once

#include "primitive.hpp"

namespace lmcas::calculus::primitive_detail {

std::optional<PrimitiveParts> hermite_block(RealPrimitiveWork &work,
    algebra::polynomial_detail::PolynomialWork &polynomial,
    const algebra::polynomial_detail::Coefficients &numerator,
    const algebra::polynomial_detail::Coefficients &factor, const Expression &x,
    std::size_t multiplicity);

} // namespace lmcas::calculus::primitive_detail
