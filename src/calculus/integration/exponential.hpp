#pragma once

#include "primitive.hpp"

namespace lmcas::calculus::primitive_detail {
using DifferentialIntegral = std::variant<PrimitiveParts, ExponentialObstruction>;
std::optional<DifferentialIntegral> differential_integral(RealPrimitiveWork &work,
    const Expression &value, const Expression &variable, IntegralGoal goal);
} // namespace lmcas::calculus::primitive_detail
