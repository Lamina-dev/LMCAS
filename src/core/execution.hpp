#pragma once

#include <lmcas/context.hpp>
#include <lmmc/decimal_context.h>

namespace lmcas::detail {

class Execution {
public:
    explicit Execution(Context &context, bool stepwise = false) noexcept
        : context_(context), stepwise_(stepwise) {}
    /* Work policies share accounting while keeping intermediate status local. */
    Execution(Context &context, const NumericalPolicy &work_policy) noexcept
        : context_(context), work_policy_(&work_policy) {}
    Outcome<void> check() const noexcept;
    Outcome<void> step(std::size_t count = 1) noexcept;
    Outcome<void> enter() noexcept;
    void leave() noexcept { --context_.depth_; }
    Outcome<void> nodes(std::size_t count) const noexcept;
    Outcome<void> integer_bits(std::size_t count) const noexcept;
    Outcome<void> input_bytes(std::size_t count) const noexcept;
    Outcome<void> terms(std::size_t count) const noexcept;
    Outcome<lmmc_decimal_context_t> decimal_context(std::int64_t precision) const noexcept;
    const Budget &limits() const noexcept { return context_.budget_; }
    const NumericalPolicy &policy() const noexcept { return work_policy_ ? *work_policy_ : context_.numerical_; }
    Context &context() noexcept { return context_; }
    bool stepwise() const noexcept { return stepwise_; }
    void status(std::uint32_t flags) noexcept { if (!work_policy_) context_.numeric_status_ |= flags; }

private:
    Context &context_;
    const NumericalPolicy *work_policy_ = nullptr;
    bool stepwise_ = false;
};

class Recursion {
public:
    explicit Recursion(Execution &execution) noexcept
        : execution_(execution), entered_(execution.enter()) {}
    ~Recursion() { if (entered_) execution_.leave(); }
    Recursion(const Recursion &) = delete;
    Recursion &operator=(const Recursion &) = delete;
    explicit operator bool() const noexcept { return static_cast<bool>(entered_); }
    const Failure &error() const { return entered_.error(); }

private:
    Execution &execution_;
    Outcome<void> entered_;
};

} // namespace lmcas::detail
