#pragma once

#include <lmcas/expression.hpp>
#include <string>

namespace lmcas {
namespace detail { struct UnitAccess; }
namespace units {

struct DimensionPower {
    std::string name;
    Expression exponent;
};

/* Canonical named dimensions in lexical order, with nonzero exact rational
 * exponents. Copies share immutable storage; the default value is dimensionless. */
class Dimension {
public:
    Dimension() noexcept = default;
    LMCAS_KERNEL_API const std::vector<DimensionPower> &powers() const noexcept;
    bool is_dimensionless() const noexcept { return !powers_; }

private:
    friend struct lmcas::detail::UnitAccess;
    explicit Dimension(std::shared_ptr<const std::vector<DimensionPower>> powers) noexcept
        : powers_(std::move(powers)) {}
    std::shared_ptr<const std::vector<DimensionPower>> powers_;
};

/* An immutable resolved definition, independent of registry/context lifetime.
 * The scale is a strictly positive exact rational. Accessors require a live
 * value; checked operations reject moved-from definitions. */
class UnitDefinition {
public:
    UnitDefinition(const UnitDefinition &) noexcept = default;
    UnitDefinition(UnitDefinition &&) noexcept = default;
    UnitDefinition &operator=(const UnitDefinition &) noexcept = default;
    UnitDefinition &operator=(UnitDefinition &&) noexcept = default;
    const Dimension &dimension() const noexcept { return dimension_; }
    const Expression &scale_to_base() const noexcept { return scale_; }

private:
    friend struct lmcas::detail::UnitAccess;
    UnitDefinition(Dimension dimension, Expression scale) noexcept
        : dimension_(std::move(dimension)), scale_(std::move(scale)) {}
    Dimension dimension_;
    Expression scale_;
};

LMCAS_KERNEL_API Outcome<Dimension> dimension(std::vector<DimensionPower> powers, Context &context);
LMCAS_KERNEL_API Outcome<Dimension> base_dimension(std::string_view name, Context &context);
LMCAS_KERNEL_API Outcome<Dimension> multiply(const Dimension &left, const Dimension &right, Context &context);
LMCAS_KERNEL_API Outcome<Dimension> divide(const Dimension &left, const Dimension &right, Context &context);
LMCAS_KERNEL_API Outcome<Dimension> power(const Dimension &value, Expression exponent, Context &context);
LMCAS_KERNEL_API bool same_structure(const Dimension &left, const Dimension &right) noexcept;
/* Lexicographic base-name order, then exact numeric exponent order. */
LMCAS_KERNEL_API Outcome<int> compare(const Dimension &left, const Dimension &right, Context &context);

LMCAS_KERNEL_API Outcome<UnitDefinition> definition(Dimension dimension, Expression scale_to_base, Context &context);
LMCAS_KERNEL_API Outcome<UnitDefinition> multiply(const UnitDefinition &left, const UnitDefinition &right, Context &context);
LMCAS_KERNEL_API Outcome<UnitDefinition> divide(const UnitDefinition &left, const UnitDefinition &right, Context &context);
/* Unit scale powers require exact integers; dimension powers above accept all
 * exact rationals. Compose resolved definitions to resolve compound units. */
LMCAS_KERNEL_API Outcome<UnitDefinition> power(const UnitDefinition &value, Expression exponent, Context &context);

/* Unit names use ASCII letters, digits and underscore; dimension labels retain
 * their bytes. Declarations publish only after all checks succeed.
 * Predefined names permit one matching derived declaration, then conflict.
 * Base declarations never replace existing names; unknown units are UnknownName,
 * conflicting/invalid declarations InvalidArgument, dimension mismatches Domain. */
LMCAS_KERNEL_API Outcome<void> declare_base(std::string_view name, Context &context);
LMCAS_KERNEL_API Outcome<void> declare_derived(std::string_view name, UnitDefinition value, Context &context);
LMCAS_KERNEL_API Outcome<UnitDefinition> resolve(std::string_view name, Context &context);
/* Products, quotients, parentheses and signed integer powers of registry names. */
LMCAS_KERNEL_API Outcome<UnitDefinition> resolve_expression(std::string_view expression, Context &context);
LMCAS_KERNEL_API Outcome<Expression> conversion_factor(const UnitDefinition &source,
    const UnitDefinition &target, Context &context);
LMCAS_KERNEL_API Outcome<Expression> conversion_factor(std::string_view source,
    std::string_view target, Context &context);

} // namespace units
} // namespace lmcas
