#pragma once

#include "sparse_polynomial.hpp"

namespace lmcas::algebra::ideals_detail {

std::vector<sparse_detail::Polynomial> f5(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);
std::vector<sparse_detail::Polynomial> f4(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);
std::vector<sparse_detail::Polynomial> modular(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, MonomialOrder order, Context &context);

} // namespace lmcas::algebra::ideals_detail
