#include <lmcas/text.hpp>
#include <lmcas/semantics.hpp>
#include "core/expression_internal.hpp"

namespace lmcas {
void profile_stop(const Expression &value, const detail::Number &number,
    const semantics::Condition &condition, const Outcome<Expression> &success,
    const Outcome<void> &failure) {
    (void)value;
    (void)number;
    (void)condition;
    (void)success;
    (void)failure;
}

void profile_fixture() {
    Context context;
    auto value = integer(17, context);
    auto symbol_value = symbol("debug_x", context);
    if (!value || !symbol_value) return;
    semantics::Condition condition{symbol_value.value(), semantics::Property::Real};
    Outcome<void> failure(Failure{ErrorCode::Cancelled, "debug cancellation"});
    profile_stop(value.value(), *detail::number(value.value()), condition, value, failure);
}
} // namespace lmcas

int main() { lmcas::profile_fixture(); }
