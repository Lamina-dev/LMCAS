#pragma once

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <thread>

#include <lmcas/export.hpp>
#include <lmcas/outcome.hpp>

namespace lmcas {
class Assumptions;
namespace detail { class Execution; class AssumptionScope; class NodeBudgetScope; struct UnitAccess; struct UnitRegistry; }

/* Defaults permit all representable counts. Callers may supply finite limits;
 * output nodes count repeated occurrences of shared subgraphs. */
struct Budget {
    static constexpr std::size_t unlimited = std::numeric_limits<std::size_t>::max();
    std::size_t max_output_nodes = unlimited;
    std::size_t max_steps = unlimited;
    std::size_t max_depth = unlimited;
    std::size_t max_integer_bits = unlimited;
    std::size_t max_expansion_terms = unlimited;
    std::size_t max_input_bytes = unlimited;
    std::size_t max_diagnostics = unlimited;
};

enum class Rounding {
    Up, Down, Ceiling, Floor, HalfUp, HalfDown, HalfEven, ZeroFiveUp, Truncate
};

struct NumericalPolicy {
    std::int64_t precision = 15;
    std::int64_t emax = 999'999'999'999'999'999;
    std::int64_t emin = -999'999'999'999'999'999;
    Rounding rounding = Rounding::HalfEven;
    bool clamp = false;
};

/* One execution thread owns a Context; cancel() may be called by another
 * thread while the context lives. Values can outlive their creating context.
 * Steps and numeric status accumulate until the caller creates a new Context.
 * NumericalPolicy.precision selects numeric algorithm work; scalar arithmetic
 * derives local precision from its participating approximate operands. */
class Context {
public:
    LMCAS_KERNEL_API explicit Context(Budget budget = {}, NumericalPolicy numerical = {},
        std::shared_ptr<const Assumptions> assumptions = {}) noexcept;
    Context(const Context &) = delete;
    Context &operator=(const Context &) = delete;
    Context(Context &&) = delete;
    Context &operator=(Context &&) = delete;

    const Budget &budget() const noexcept { return budget_; }
    const NumericalPolicy &numerical() const noexcept { return numerical_; }
    const Assumptions *assumptions() const noexcept { return assumptions_.get(); }
    std::size_t steps_used() const noexcept { return steps_; }
    std::uint32_t numeric_status() const noexcept { return numeric_status_; }
    void cancel() noexcept { cancelled_.store(true, std::memory_order_release); }
    bool cancelled() const noexcept { return cancelled_.load(std::memory_order_acquire); }

private:
    friend class detail::Execution;
    friend class detail::AssumptionScope;
    friend class detail::NodeBudgetScope;
    friend struct detail::UnitAccess;
    Budget budget_;
    NumericalPolicy numerical_;
    std::thread::id owner_;
    std::shared_ptr<const Assumptions> assumptions_;
    std::shared_ptr<detail::UnitRegistry> units_;
    const detail::AssumptionScope *scope_ = nullptr;
    std::atomic<bool> cancelled_{false};
    std::size_t steps_ = 0;
    std::size_t depth_ = 0;
    std::uint32_t numeric_status_ = 0;
    bool numerical_valid_ = false;
};

} // namespace lmcas
