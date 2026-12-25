#pragma once

#include <lmcas/polynomial.hpp>
#include "algebraic_root.hpp"

namespace lmcas::detail {

Outcome<std::optional<bool>> selected_root_zero(const Expression &value, Execution &execution);
Outcome<std::optional<Expression>> selected_root_image(const Expression &value, Execution &execution);
Outcome<std::optional<Expression>> selected_root_residue(const Expression &value, Execution &execution);
Outcome<std::optional<Expression>> selected_root_square_root(const Expression &value, Execution &execution);
Outcome<std::optional<algebra::PolynomialValue>> reduce_algebraic(const Expression &value, Execution &execution);

} // namespace lmcas::detail
