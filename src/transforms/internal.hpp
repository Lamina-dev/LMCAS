#pragma once

#include <lmcas/transforms.hpp>

#include "core/expression_internal.hpp"

namespace lmcas::analysis::transform_detail {
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Verdict;

struct Unsupported {};
struct Divergent {};

enum class SignalDomain { Real, Nonnegative, Sequence };

struct SignalPiece {
    Expression value;
    Expression lower;
    Expression upper;
};

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
inline void take(Outcome<void> result) { if (!result) throw result.error(); }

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
    std::optional<std::pair<Expression, Expression>> affine(
        const Expression &value, const Expression &variable, const Expression &basis);
    std::optional<Expression> gaussian(const Expression &value, const Expression &variable);
    std::optional<Expression> decay(const Expression &value, const Expression &variable);
    std::optional<Expression> exponent(const Expression &value, const Expression &variable);
    std::optional<Expression> degree(const Expression &value, const Expression &variable);
    std::vector<SignalPiece> pieces(const Expression &value, const Expression &variable,
        SignalDomain domain, Transform &result);
    Expression moment(const Expression &polynomial, const Expression &variable,
        const Expression &lower, const Expression &upper, const Expression &rate,
        const Expression &origin, Transform &result);
    Expression real_bound(const Expression &value, bool exponential);
    void positive_rate(Transform &result, const Expression &rate);
    void laplace_region(Transform &result, const Expression &spectral, const Expression &bound);
    void z_region(Transform &result, const Expression &spectral, const Expression &base);
    detail::Execution execution;
    Expression zero;
    Expression one;
    bool complex_spectrum = false;
};

template<class F>
Outcome<std::optional<Transform>> evaluate(Context &context, const char *divergence, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<Transform>> {
        try {
            Work work(context);
            return std::optional<Transform>{work.finish(call(work))};
        } catch (const Unsupported &) { return std::optional<Transform>{}; }
        catch (const Divergent &) { return Failure{ErrorCode::Domain, divergence}; }
        catch (const Failure &failure) { return failure; }
    });
}

using Strategy = Transform (*)(const Expression &, const Expression &, const Expression &, Work &);
std::optional<Transform> linearity(const Expression &, const Expression &, const Expression &, Work &, Strategy);
Outcome<std::optional<Transform>> run(Expression value, Expression input, Expression output,
    Context &context, Strategy strategy, bool discrete = false);
std::optional<Transform> laplace_power(const Expression &value, const Expression &input,
    const Expression &output, Work &work, bool inverse);
std::optional<std::pair<Expression, Expression>> exponential_factor(
    const Expression &value, const Expression &variable, Work &work);
Transform compact_transform(const Expression &value, const Expression &variable,
    const Expression &spectral, Work &work, bool fourier);
Transform laplace_core(const Expression &, const Expression &, const Expression &, Work &);
Transform inverse_laplace_core(const Expression &, const Expression &, const Expression &, Work &);
Transform fourier_core(const Expression &, const Expression &, const Expression &, Work &);
Transform inverse_fourier_core(const Expression &, const Expression &, const Expression &, Work &);
Transform z_core(const Expression &, const Expression &, const Expression &, Work &);
} // namespace lmcas::analysis::transform_detail
