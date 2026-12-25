#pragma once

#include <lmcas/expression.hpp>

namespace lmcas::algebra {

enum class MonomialOrder { Lex, GradedReverseLex, GradedLex };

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

} // namespace lmcas::algebra
