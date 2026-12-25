#pragma once

#include <lmcas/basis.hpp>
#include <lmcas/semantics.hpp>
#include <variant>

namespace lmcas::algebra {

enum class GroebnerAlgorithm { Buchberger, F5, F4, Modular };

/* Variables are distinct symbols in decreasing priority. Monomial inputs have
 * coefficient one and exact nonnegative integer exponents. Unsupported rings
 * return an empty optional; invalid variables/orders are InvalidArgument. */
LMCAS_KERNEL_API Outcome<std::optional<int>> monomial_compare(
    Expression left, Expression right, const std::vector<Expression> &variables, MonomialOrder order, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> monomial_degree(
    Expression monomial, const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> monomial_lcm(
    Expression left, Expression right, const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<bool>> monomial_divides(
    Expression divisor, Expression target, const std::vector<Expression> &variables, Context &context);

/** Compute a basis over Q. Modular lifting verifies the reconstructed ideal in both directions. */
LMCAS_KERNEL_API Outcome<std::optional<GroebnerBasis>> groebner_basis(
    std::vector<Expression> generators, std::vector<Expression> variables, MonomialOrder order, Context &context,
    GroebnerAlgorithm algorithm = GroebnerAlgorithm::Buchberger);
LMCAS_KERNEL_API Outcome<GroebnerBasis> reduce_basis(const GroebnerBasis &basis, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> normal_form(Expression expression, const GroebnerBasis &basis, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Proof>> ideal_membership(Expression expression, const GroebnerBasis &basis, Context &context);
/* Eliminate the leading count variables, or retain an ordered subset of
 * the variables. The returned basis has Lex order in the retained ring. */
LMCAS_KERNEL_API Outcome<GroebnerBasis> eliminate(const GroebnerBasis &basis, std::size_t count, Context &context);
LMCAS_KERNEL_API Outcome<GroebnerBasis> eliminate(const GroebnerBasis &basis,
    const std::vector<Expression> &retained, Context &context);

struct FiniteQuotientDimension { Expression value; };
struct InfiniteQuotientDimension {};
using QuotientDimension = std::variant<FiniteQuotientDimension, InfiniteQuotientDimension>;
LMCAS_KERNEL_API Outcome<QuotientDimension> quotient_dimension(const GroebnerBasis &basis, Context &context);
/* FGLM returns a reduced basis. Target variables must be a permutation of
 * the source variables; omitting them preserves the source priority.
 * Positive-dimensional ideals fail with Domain. */
LMCAS_KERNEL_API Outcome<GroebnerBasis> fglm_convert(const GroebnerBasis &basis, MonomialOrder target,
    const std::vector<Expression> &variables, Context &context);
LMCAS_KERNEL_API Outcome<GroebnerBasis> fglm_convert(const GroebnerBasis &basis, MonomialOrder target, Context &context);

} // namespace lmcas::algebra
