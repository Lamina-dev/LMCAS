#pragma once

#include <lmcas/ideals.hpp>

namespace lmcas::algebra::ideals_detail {

// At each root of the monic square-free polynomial, coordinate i is
// numerators[i] / derivative. A natural parameter can be emitted directly.
struct Univariate {
    std::vector<Expression> polynomial, derivative;
    std::vector<std::vector<Expression>> numerators;
    std::optional<std::size_t> parameter;
};

enum class LexRows { Unordered, Triangular, Coupled };
LexRows lex_rows(const GroebnerBasis &basis, Context &context);
std::optional<Univariate> rational_univariate(const GroebnerBasis &basis,
    const std::vector<Expression> &generators, Context &context);

// Successive divided differences of a permutation-equivariant system,
// ending just before a nonzero constant difference.
std::vector<Expression> symmetric_differences(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, Context &context);

// For a nonzero product constraint and otherwise homogeneous rows, return
// the chart x_i/x_0 (i > 0) with x_0 standing for the power x_0^n.
std::vector<Expression> product_chart(const std::vector<Expression> &generators,
    const std::vector<Expression> &variables, Context &context);

// Ascending powers of axis, with coefficients in the trailing variables.
std::optional<std::vector<Expression>> lex_coefficients(const GroebnerBasis &basis,
    std::size_t row, std::size_t axis, Context &context);

} // namespace lmcas::algebra::ideals_detail
