#include "execution.hpp"

namespace lmcas {

Context::Context(Budget budget, NumericalPolicy numerical,
                 std::shared_ptr<const Assumptions> assumptions) noexcept
    : budget_(budget), numerical_(numerical), owner_(std::this_thread::get_id()),
      assumptions_(std::move(assumptions)) {
    detail::Execution execution(*this);
    numerical_valid_ = static_cast<bool>(execution.decimal_context(numerical.precision));
}

namespace detail {

Outcome<void> Execution::check() const noexcept {
    if (context_.owner_ != std::this_thread::get_id())
        return Failure{ErrorCode::WrongThread, "context belongs to another execution thread"};
    if (context_.cancelled_.load(std::memory_order_acquire))
        return Failure{ErrorCode::Cancelled, "computation cancelled"};
    if (!context_.numerical_valid_)
        return Failure{ErrorCode::InvalidArgument, "invalid numerical policy"};
    return {};
}

Outcome<void> Execution::step(std::size_t count) noexcept {
    auto ready = check();
    if (!ready) return ready.error();
    if (context_.budget_.max_steps != Budget::unlimited &&
        count > context_.budget_.max_steps - context_.steps_)
        return Failure{ErrorCode::ResourceLimit, "computation step budget exhausted"};
    context_.steps_ = count > Budget::unlimited - context_.steps_ ?
        Budget::unlimited : context_.steps_ + count;
    return {};
}

Outcome<void> Execution::enter() noexcept {
    auto charged = step();
    if (!charged) return charged.error();
    if (context_.depth_ >= context_.budget_.max_depth)
        return Failure{ErrorCode::ResourceLimit, "computation recursion budget exhausted"};
    ++context_.depth_;
    return {};
}

Outcome<void> Execution::nodes(std::size_t count) const noexcept {
    if (count > context_.budget_.max_output_nodes)
        return Failure{ErrorCode::ResourceLimit, "expression occurrence budget exhausted"};
    return check();
}

Outcome<void> Execution::integer_bits(std::size_t count) const noexcept {
    if (count > context_.budget_.max_integer_bits)
        return Failure{ErrorCode::ResourceLimit, "integer coefficient budget exhausted"};
    return check();
}

Outcome<void> Execution::input_bytes(std::size_t count) const noexcept {
    if (count > context_.budget_.max_input_bytes)
        return Failure{ErrorCode::ResourceLimit, "input byte budget exhausted"};
    return check();
}

Outcome<void> Execution::terms(std::size_t count) const noexcept {
    if (count > context_.budget_.max_expansion_terms)
        return Failure{ErrorCode::ResourceLimit, "expansion term budget exhausted"};
    return check();
}

Outcome<lmmc_decimal_context_t> Execution::decimal_context(std::int64_t precision) const noexcept {
    lmmc_decimal_context_t result;
    if (!lmmc_decimal_context_init(&result, precision))
        return Failure{ErrorCode::InvalidArgument, "decimal precision is outside the supported range"};
    const auto &policy = this->policy();
    result.emax = policy.emax;
    result.emin = policy.emin;
    result.round = static_cast<int>(policy.rounding);
    result.clamp = policy.clamp ? LMMC_DECIMAL_CLAMP_IEEE_754 : LMMC_DECIMAL_CLAMP_DEFAULT;
    if (!lmmc_decimal_context_valid(&result))
        return Failure{ErrorCode::InvalidArgument, "invalid numerical policy"};
    return result;
}

} // namespace detail
} // namespace lmcas
