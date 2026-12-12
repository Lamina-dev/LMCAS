#pragma once

#include <lmcas/units.hpp>

namespace lmcas::units {

/* Borrowed from an immutable quantity node; the sole graph child is its
 * displayed coefficient. Labels retain their bytes independently of registries. */
struct QuantityInfo {
    UnitDefinition unit;
    std::string display_unit;
};

/* Attachment accepts any live expression shape. Arithmetic determines whether
 * its coefficients support the requested operation. Attaching twice is invalid.
 * Resolved public labels must be nonempty; dimensionless units collapse to base values. */
LMCAS_KERNEL_API Outcome<Expression> quantity(Expression value, std::string_view unit, Context &context);
LMCAS_KERNEL_API Outcome<Expression> quantity(Expression value, std::string display_unit,
    UnitDefinition unit, Context &context);
LMCAS_KERNEL_API Outcome<Expression> convert(Expression value, std::string_view unit, Context &context);
LMCAS_KERNEL_API Outcome<Expression> convert(Expression value, std::string display_unit,
    UnitDefinition unit, Context &context);

/* Dynamic display quantities retain the supplied coefficient, label and scale,
 * including dimensionless units. These tasks do not change canonical arithmetic. */
enum class DisplayOperation { Add, Subtract, Multiply, Divide, Power };
LMCAS_KERNEL_API Outcome<Expression> display_quantity(
    Expression value, std::string_view unit, Context &context);
LMCAS_KERNEL_API Outcome<Expression> display_convert(
    Expression value, std::string_view unit, Context &context);
LMCAS_KERNEL_API Outcome<Expression> display_arithmetic(
    DisplayOperation operation, Expression left, Expression right, Context &context);
LMCAS_KERNEL_API Outcome<Expression> strip_base(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> strip_display(Expression value, Context &context);
/* An empty optional retains unresolved branch dimensions. */
LMCAS_KERNEL_API Outcome<std::optional<Dimension>> dimension_of(Expression value, Context &context);
LMCAS_KERNEL_API Outcome<std::string> dimension_text(const Dimension &value, Context &context);

} // namespace lmcas::units
