#pragma once

#include "expression_internal.hpp"

namespace lmcas::detail {

class NumericInput {
public:
    // Callers check the vector or matrix shape before lowering its entries.
    NumericInput(const Expression &value, std::int64_t precision, Execution &execution, const char *domain_message)
        : NumericInput(compound(*ExpressionAccess::get(value))->children, precision, execution, domain_message) {}

    template<class Entries>
    NumericInput(const Entries &entries, std::int64_t precision, Execution &execution, const char *domain_message) {
        const auto count = entries.size();
        auto storage = execution.nodes(count);
        if (!storage) throw storage.error();
        owned_.reserve(count);
        views_.reserve(count);
        for (const auto &entry : entries) {
            owned_.push_back(NumberNumericAccess::lower(entry, precision, execution, domain_message));
            views_.push_back(owned_.back().view());
        }
    }

    const lmmc_numeric_real_view_t *data() const noexcept { return views_.data(); }

private:
    std::vector<NumberNumericAccess::Real> owned_;
    std::vector<lmmc_numeric_real_view_t> views_;
};

} // namespace lmcas::detail
