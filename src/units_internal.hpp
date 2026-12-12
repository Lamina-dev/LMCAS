#pragma once

#include <lmcas/units.hpp>
#include <map>

namespace lmcas::detail {

struct UnitRegistry {
    std::map<std::string, units::UnitDefinition, std::less<>> entries;
};

struct UnitAccess {
    static units::Dimension dimension(std::vector<units::DimensionPower> powers) {
        if (powers.empty()) return {};
        return units::Dimension(std::make_shared<const std::vector<units::DimensionPower>>(std::move(powers)));
    }
    static units::UnitDefinition definition(units::Dimension dimension, Expression scale) noexcept {
        return units::UnitDefinition(std::move(dimension), std::move(scale));
    }
    static std::shared_ptr<UnitRegistry> &registry(Context &context) noexcept { return context.units_; }
};

} // namespace lmcas::detail
