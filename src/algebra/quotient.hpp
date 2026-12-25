#pragma once

#include "lex_row.hpp"
#include "sparse_polynomial.hpp"

namespace lmcas::algebra::ideals_detail {

using Column = std::vector<std::pair<std::size_t, Expression>>;
struct Quotient {
    std::vector<sparse_detail::Monomial> standard;
    std::vector<std::shared_ptr<const Column>> products;

    const Column &action(sparse_detail::SparseWork &work, const std::vector<sparse_detail::Polynomial> &basis,
                         std::size_t axis, std::size_t index);
};

std::optional<Univariate> reconstruct(Quotient &space, sparse_detail::SparseWork &work,
    const std::vector<sparse_detail::Polynomial> &basis, const std::vector<Expression> &generators,
    const std::vector<Expression> &variables);

} // namespace lmcas::algebra::ideals_detail
