#include "core/expression_internal.hpp"

namespace lmcas {

Outcome<Expression> import_binary64(double value, std::int64_t working_precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        return detail::make_number(detail::Number::from_binary64(value, working_precision, execution), execution);
    });
}

} // namespace lmcas
