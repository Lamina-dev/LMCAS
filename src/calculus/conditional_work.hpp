#pragma once

#include <lmcas/semantics.hpp>
#include <utility>

#include "core/execution.hpp"

namespace lmcas::calculus {

/* Exact scalar operations on a local region. Simplification, differentiation
 * and proofs accumulate premises against the same execution budget. */
class ConditionalWork {
public:
    explicit ConditionalWork(Context &context);
    Context &context() { return execution_.context(); }
    detail::Execution &execution() { return execution_; }
    const Expression &zero() const { return zero_; }
    const Expression &one() const { return one_; }
    const std::vector<semantics::Condition> &conditions() const { return conditions_; }
    std::vector<semantics::Condition> release_conditions() { return std::move(conditions_); }
    void step();
    void require(const Expression &value, semantics::Property property);
    void append(const semantics::Condition &condition);
    void append_guarded(const semantics::Condition &condition, const Expression &guard);
    void input(const Expression &value);
    Expression stored_input(Expression value);
    Expression stored_scalar(Expression value);
    void variable(const Expression &value);
    void measure_output(const Expression &value);
    void measure_output(const semantics::Condition &condition);
    void measure_conditions();
    bool depends(const Expression &value, const Expression &variable);
    bool equal(const Expression &left, const Expression &right);
    bool primitive_identity(const Expression &left, const Expression &right);
    bool is_zero(const Expression &value);
    Expression result(semantics::Result value);
    Expression normal(Expression value);
    Expression expanded(Expression value);
    Expression arithmetic(ExpressionKind kind, const Expression &left, const Expression &right);
    Expression function(Function function, const Expression &value);
    Expression negative(const Expression &value);
    Expression differentiate(const Expression &value, const Expression &variable);
    Expression substitute(const Expression &value, const Expression &variable, const Expression &replacement);
    Expression logarithm(const Expression &value);

protected:
    void require_nonzero(const Expression &value);
    void domain(const Expression &value, bool real = true);
    Expression differentiate_value(const Expression &value, const Expression &variable);
    Expression primitive_normal(Expression value, bool zero_test = false);
    detail::Execution execution_;
    Expression zero_;
    Expression one_;
    std::vector<semantics::Condition> conditions_;

private:
    void piecewise_domain(const Expression &value, bool real);
    Expression primitive_radicals(Expression value, bool zero_test);
    std::size_t output_nodes_ = 0;
};

} // namespace lmcas::calculus
