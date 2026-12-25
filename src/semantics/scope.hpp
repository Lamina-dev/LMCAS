#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::semantics::detail { class ScopedFacts; }

namespace lmcas::detail {

/* Frames borrow immutable declarations or conditional premises while sharing
 * execution accounting. Newer binders shadow facts mentioning their variable. */
class AssumptionScope {
public:
    AssumptionScope(Context &context, const Expression &variable,
                    BindingDomain domain = BindingDomain::Real) noexcept
        : environment_(*context.environment_), variable_(&variable), parent_(environment_.scope), domain_(domain) {
        environment_.scope = this;
    }
    AssumptionScope(Context &context, const std::vector<semantics::Condition> &conditions) noexcept
        : environment_(*context.environment_), conditions_(&conditions), parent_(environment_.scope) {
        environment_.scope = this;
    }
    ~AssumptionScope() { environment_.scope = parent_; }
    AssumptionScope(const AssumptionScope &) = delete;
    AssumptionScope &operator=(const AssumptionScope &) = delete;

    static const AssumptionScope *current(const Context &context) noexcept { return context.environment_->scope; }
    const AssumptionScope *parent() const noexcept { return parent_; }
    const Expression *variable() const noexcept { return variable_; }
    const std::vector<semantics::Condition> *conditions() const noexcept { return conditions_; }
    BindingDomain domain() const noexcept { return domain_; }

private:
    friend class semantics::detail::ScopedFacts;
    struct Closure {
        std::vector<semantics::Condition> facts;
        // Premise lists can grow while an enclosing algorithm visits its branches.
        std::vector<std::pair<const AssumptionScope *, semantics::Condition>> declarations;
    };
    mutable std::unique_ptr<Closure> closure_;
    Context::Environment &environment_;
    const Expression *variable_ = nullptr;
    const std::vector<semantics::Condition> *conditions_ = nullptr;
    const AssumptionScope *parent_;
    BindingDomain domain_ = BindingDomain::Complex;
};

} // namespace lmcas::detail
