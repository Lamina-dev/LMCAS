#pragma once

#include "primitive.hpp"

namespace lmcas::calculus::primitive_detail {
using AlgebraicIntegral = std::variant<PrimitiveParts, AlgebraicObstruction>;
std::optional<AlgebraicIntegral> algebraic_integral(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable, IntegralGoal goal);
} // namespace lmcas::calculus::primitive_detail
