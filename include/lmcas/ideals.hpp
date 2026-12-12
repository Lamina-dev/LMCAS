#pragma once

#include <lmcas/semantics.hpp>
#include <variant>

namespace lmcas::algebra {

enum class MonomialOrder { Lex, GradedReverseLex, GradedLex };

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

namespace ideals_detail { struct BasisData; struct BasisAccess; }

/* Only certified algorithms construct a basis. Copies share immutable storage;
 * checked tasks reject moved-from bases. Coefficients belong to Q[variables]. */
class GroebnerBasis {
public:
    GroebnerBasis(const GroebnerBasis &) noexcept = default;
    GroebnerBasis(GroebnerBasis &&) noexcept = default;
    GroebnerBasis &operator=(const GroebnerBasis &) noexcept = default;
    GroebnerBasis &operator=(GroebnerBasis &&) noexcept = default;
    explicit operator bool() const noexcept { return static_cast<bool>(data_); }
    LMCAS_KERNEL_API const std::vector<Expression> &variables() const noexcept;
    LMCAS_KERNEL_API const std::vector<Expression> &polynomials() const noexcept;
    LMCAS_KERNEL_API MonomialOrder order() const noexcept;
private:
    friend struct ideals_detail::BasisAccess;
    explicit GroebnerBasis(std::shared_ptr<const ideals_detail::BasisData> data) noexcept : data_(std::move(data)) {}
    std::shared_ptr<const ideals_detail::BasisData> data_;
};

LMCAS_KERNEL_API Outcome<std::optional<GroebnerBasis>> groebner_basis(
    std::vector<Expression> generators, std::vector<Expression> variables, MonomialOrder order, Context &context);
LMCAS_KERNEL_API Outcome<GroebnerBasis> reduce_basis(const GroebnerBasis &basis, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<Expression>> normal_form(Expression expression, const GroebnerBasis &basis, Context &context);
LMCAS_KERNEL_API Outcome<std::optional<semantics::Proof>> ideal_membership(Expression expression, const GroebnerBasis &basis, Context &context);
/* Eliminates the leading count variables; the returned basis has lex order. */
LMCAS_KERNEL_API Outcome<GroebnerBasis> eliminate(const GroebnerBasis &basis, std::size_t count, Context &context);

struct FiniteQuotientDimension { Expression value; };
struct InfiniteQuotientDimension {};
using QuotientDimension = std::variant<FiniteQuotientDimension, InfiniteQuotientDimension>;
LMCAS_KERNEL_API Outcome<QuotientDimension> quotient_dimension(const GroebnerBasis &basis, Context &context);
/* Quotient-space linear dependence conversion, not Buchberger recomputation.
 * Positive-dimensional ideals fail with Domain. */
LMCAS_KERNEL_API Outcome<GroebnerBasis> fglm_convert(const GroebnerBasis &basis, MonomialOrder target, Context &context);

} // namespace lmcas::algebra
