#pragma once

#include <lmcas/transforms.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/rules.hpp>

#include "polynomial_internal.hpp"

namespace lmcas::analysis::transform_detail {
using algebra::polynomial_detail::take;
using algebra::polynomial_detail::Unsupported;
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;

struct Divergent {};

class Work {
public:
    explicit Work(Context &context);
    Context &context() { return execution.context(); }
    void input(const Expression &value, const Expression &variable);
    void variable(const Expression &value);
    void variables(const Expression &input, const Expression &output);
    bool depends(const Expression &value, const Expression &variable);
    bool is(const Expression &value, std::int64_t integer);
    Expression number(std::int64_t value);
    Expression binary(Kind kind, const Expression &left, const Expression &right);
    Expression negative(const Expression &value);
    Expression function(Function function, const Expression &value);
    Expression pi();
    Expression replace(const Expression &value, const Expression &variable, const Expression &replacement);
    void premise(std::vector<Condition> &conditions, Expression value, Property property, bool sufficient = false);
    void append(std::vector<Condition> &conditions, Condition condition, bool sufficient = false);
    void merge(Transform &left, Transform right, Kind operation = Kind::Add);
    Transform finish(Transform result);
    std::pair<Expression, Expression> split(const Expression &value, const Expression &variable);
    std::optional<Expression> linear(const Expression &value, const Expression &variable);
    std::optional<Expression> gaussian(const Expression &value, const Expression &variable);
    std::optional<Expression> decay(const Expression &value, const Expression &variable);
    std::optional<Expression> degree(const Expression &value, const Expression &variable);
    Expression real_bound(const Expression &value, bool exponential);
    void positive_rate(Transform &result, const Expression &rate);
    void laplace_region(Transform &result, const Expression &spectral, const Expression &bound);
    void z_region(Transform &result, const Expression &spectral, const Expression &base);
    detail::Execution execution;
    Expression zero;
    Expression one;
};

using Strategy = Transform (*)(const Expression &, const Expression &, const Expression &, Work &);
std::optional<Transform> linearity(const Expression &, const Expression &, const Expression &, Work &, Strategy);
Outcome<std::optional<Transform>> run(Expression value, Expression input, Expression output,
    Context &context, Strategy strategy, bool discrete = false);
Transform laplace_core(const Expression &, const Expression &, const Expression &, Work &);
Transform inverse_laplace_core(const Expression &, const Expression &, const Expression &, Work &);
Transform fourier_core(const Expression &, const Expression &, const Expression &, Work &);
Transform inverse_fourier_core(const Expression &, const Expression &, const Expression &, Work &);
Transform z_core(const Expression &, const Expression &, const Expression &, Work &);
} // namespace lmcas::analysis::transform_detail
