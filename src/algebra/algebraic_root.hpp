#pragma once

#include <lmcas/expression.hpp>
#include "core/execution.hpp"
#include <array>

namespace lmcas::algebra::root_detail { struct RealRootInterval; }

namespace lmcas::detail {

struct AlgebraicRootData;
struct AlgebraicPolynomial;
struct AlgebraicImage {
    Expression source;
    std::vector<Expression> numerator, denominator;
};
struct AlgebraicProperties { bool real; bool integer; int sign; };

class AlgebraicRoot {
public:
    static Outcome<AlgebraicRoot> create(std::vector<Expression> coefficients,
                                         std::size_t index, Execution &execution);
    /* Validated monic square-free Q coefficients. Real roots are recovered as
     * ordinary rationals when possible; other values retain canonical indices. */
    static Outcome<std::vector<Expression>> create_batch(std::vector<Expression> coefficients,
                                                         bool real_only, Execution &execution);
    const std::vector<Expression> &coefficients() const noexcept;
    std::size_t index() const noexcept;
    std::uint64_t hash() const noexcept;
    const AlgebraicProperties &properties() const noexcept;
    const algebra::root_detail::RealRootInterval &real_interval() const noexcept;
    const std::optional<Expression> &presentation() const noexcept;
    Outcome<bool> is_rational(Execution &execution) const;
    bool same(const AlgebraicRoot &other) const noexcept;
    Outcome<bool> same(const AlgebraicRoot &other, Execution &execution) const noexcept;
    Outcome<Expression> approximate(std::int64_t precision, Execution &execution) const;
    Outcome<std::array<Expression, 2>> cartesian(Execution &execution) const;
    Outcome<Expression> conjugate(Execution &execution) const;
    Outcome<double> to_binary64(Execution &execution) const;
    Outcome<int> compare(const AlgebraicRoot &other, Execution &execution) const;
    Outcome<int> compare(const Expression &rational, Execution &execution) const;
    Outcome<std::optional<bool>> equal(const Expression &other, Execution &execution) const;
    const AlgebraicImage *image() const noexcept;
    Outcome<Expression> rational_function(std::vector<Expression> numerator,
        std::vector<Expression> denominator, Execution &execution) const;
    static Outcome<Expression> binary(ExpressionKind operation, const Expression &left,
        const Expression &right, Execution &execution);
    Outcome<bool> polynomial_zero(const std::vector<Expression> &polynomial, Execution &execution) const;

private:
    bool vanishes(const std::vector<Expression> &polynomial, Execution &execution) const;
    static Expression real_value(algebra::root_detail::RealRootInterval interval, Execution &execution,
        std::unique_ptr<const AlgebraicImage> image = {});
    static Expression isolated_value(std::shared_ptr<const AlgebraicPolynomial> polynomial,
        std::size_t index, Execution &execution, std::unique_ptr<const AlgebraicImage> image = {});
    explicit AlgebraicRoot(std::shared_ptr<const AlgebraicRootData> data) : data_(std::move(data)) {}
    std::shared_ptr<const AlgebraicRootData> data_;
};

const AlgebraicRoot *algebraic(const Expression &value) noexcept;

} // namespace lmcas::detail
