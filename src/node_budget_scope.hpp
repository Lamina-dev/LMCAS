#pragma once

#include <algorithm>
#include "execution.hpp"

namespace lmcas::detail {

class NodeBudgetScope {
public:
    NodeBudgetScope(Context &context, std::size_t maximum) noexcept
        : context_(context), entered_(Execution(context).check()) {
        if (!entered_) return;
        previous_ = context_.budget_.max_output_nodes;
        context_.budget_.max_output_nodes = std::min(previous_, maximum);
    }
    ~NodeBudgetScope() {
        if (entered_) context_.budget_.max_output_nodes = previous_;
    }
    NodeBudgetScope(const NodeBudgetScope &) = delete;
    NodeBudgetScope &operator=(const NodeBudgetScope &) = delete;
    explicit operator bool() const noexcept { return static_cast<bool>(entered_); }
    const Failure &error() const { return entered_.error(); }

private:
    Context &context_;
    Outcome<void> entered_;
    std::size_t previous_ = 0;
};

} // namespace lmcas::detail
