#include "transform_internal.hpp"
#include "semantics_internal.hpp"

namespace lmcas::analysis::transform_detail {

Work::Work(Context &context)
    : execution(context), zero(take(integer(0, context))), one(take(integer(1, context))) {}

void Work::input(const Expression &value, const Expression &variable) {
    take(detail::measure(value, execution));
    if (!(value.shape() == Shape{}))
        throw Failure{ErrorCode::InvalidArgument, "transform input must be scalar"};
    if (const auto number = value.number_properties(); number && !number->finite)
        throw Failure{ErrorCode::Domain, "transform input must be finite"};
    // Pointwise rounded arithmetic is not the analytic function of its stored coefficients.
    if (value.precision() && depends(value, variable)) throw Unsupported{};
}
void Work::variable(const Expression &value) {
    take(detail::measure(value, execution));
    if (value.kind() != Kind::Symbol)
        throw Failure{ErrorCode::InvalidArgument, "transform variable must be a symbol"};
}
void Work::variables(const Expression &input, const Expression &output) {
    variable(input);
    variable(output);
    if (take(detail::structural_equal(input, output, execution)))
        throw Failure{ErrorCode::InvalidArgument, "transform variables must be distinct"};
}
bool Work::depends(const Expression &value, const Expression &variable) {
    return take(detail::occurs_free(value, variable, execution));
}
bool Work::is(const Expression &value, std::int64_t integer) {
    const auto *stored = detail::number(value);
    if (!stored || !stored->is_finite()) return false;
    const auto expected = take(detail::Number::integer(integer, execution));
    return take(stored->compare(expected, execution)) == 0;
}
Expression Work::number(std::int64_t value) { return take(integer(value, context())); }
Expression Work::binary(Kind kind, const Expression &left, const Expression &right) {
    return take(detail::binary(kind, left, right, execution));
}
Expression Work::negative(const Expression &value) { return take(negate(value, context())); }
Expression Work::function(Function function, const Expression &value) { return take(apply(function, value, context())); }
Expression Work::pi() { return function(Function::Acos, number(-1)); }
Expression Work::replace(const Expression &value, const Expression &variable, const Expression &replacement) {
    return take(substitute(value, take(rule(variable, replacement, context())), context()));
}
void Work::append(std::vector<Condition> &conditions, Condition condition, bool sufficient) {
    take(execution.step());
    const auto proof = take(semantics::query(condition, context()));
    if (proof.verdict() != Verdict::Undetermined) {
        if (proof.verdict() == Verdict::Disproven) {
            if (sufficient) throw Unsupported{};
            throw Failure{ErrorCode::Domain, "transform premise is false"};
        }
        for (const auto &premise : proof.conditions()) append(conditions, premise, sufficient);
        return;
    }
    for (const auto &old : conditions) {
        take(execution.step());
        if (take(semantics::detail::condition_equal(old, condition, execution, false))) {
            if (old.truth != condition.truth) {
                if (sufficient) throw Unsupported{};
                throw Failure{ErrorCode::Domain, "transform premises conflict"};
            }
            return;
        }
    }
    take(execution.terms(conditions.size() + 1));
    conditions.push_back(std::move(condition));
}
void Work::premise(std::vector<Condition> &conditions, Expression value, Property property, bool sufficient) {
    append(conditions, {std::move(value), property, true}, sufficient);
}
void Work::merge(Transform &left, Transform right, Kind operation) {
    left.value = binary(operation, left.value, right.value);
    for (auto &condition : right.conditions) append(left.conditions, std::move(condition));
    for (auto &condition : right.region) append(left.region, std::move(condition), true);
}
static void measure_result(const Transform &result, detail::Execution &execution) {
    std::size_t count = 0;
    const auto measure = [&](const Expression &value) {
        take(detail::measure(value, execution));
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution.limits().max_output_nodes - count)
            throw Failure{ErrorCode::ResourceLimit, "transform output budget exhausted"};
        count += size;
    };
    measure(result.value);
    for (const auto *conditions : {&result.conditions, &result.region})
        for (const auto &condition : *conditions)
            take(semantics::detail::measure_condition(condition, execution, count));
}

Transform Work::finish(Transform result) {
    measure_result(result, execution);
    return result;
}

std::pair<Expression, Expression> Work::split(const Expression &value, const Expression &variable) {
    detail::Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    if (!depends(value, variable)) return {value, one};
    if (value.kind() == Kind::Negate) {
        auto parts = split(take(value.child(0)), variable);
        parts.first = negative(parts.first);
        return parts;
    }
    if (value.kind() != Kind::Multiply && value.kind() != Kind::Divide) return {one, value};
    auto left = split(take(value.child(0)), variable);
    auto right = split(take(value.child(1)), variable);
    const auto combine = [&](const Expression &a, const Expression &b) {
        if (is(b, 1) && b.precision() == 0) return a;
        if (value.kind() == Kind::Multiply && is(a, 1) && a.precision() == 0) return b;
        return binary(value.kind(), a, b);
    };
    return {combine(left.first, right.first), combine(left.second, right.second)};
}
std::optional<Expression> Work::linear(const Expression &value, const Expression &variable) {
    auto parts = split(value, variable);
    if (take(detail::structural_equal(parts.second, variable, execution))) return parts.first;
    return std::nullopt;
}
std::optional<Expression> Work::degree(const Expression &value, const Expression &variable) {
    if (take(detail::structural_equal(value, variable, execution))) return one;
    if (value.kind() != Kind::Power ||
        !take(detail::structural_equal(take(value.child(0)), variable, execution))) return std::nullopt;
    const auto exponent = take(value.child(1));
    const auto *stored = detail::number(exponent);
    if (!stored || !stored->is_finite() || !stored->is_integer() || stored->is_negative()) return std::nullopt;
    return take(detail::make_number(stored->exact_integer(execution), execution));
}
std::optional<Expression> Work::gaussian(const Expression &value, const Expression &variable) {
    if (value.function() != Function::Exp) return std::nullopt;
    auto parts = split(take(value.child(0)), variable);
    const auto power = degree(parts.second, variable);
    if (power && is(*power, 2)) return negative(parts.first);
    // Polynomial recognition also accepts an exact square written as x*x.
    const auto polynomial = take(algebra::coefficients(take(value.child(0)), variable,
        algebra::CoefficientDomain::Symbolic, context()));
    if (polynomial && polynomial->conditions.empty() && polynomial->coefficients.size() == 3 &&
        is(polynomial->coefficients[0], 0) && is(polynomial->coefficients[1], 0))
        return negative(polynomial->coefficients[2]);
    return std::nullopt;
}
std::optional<Expression> Work::decay(const Expression &value, const Expression &variable) {
    if (value.function() != Function::Exp) return std::nullopt;
    auto parts = split(take(value.child(0)), variable);
    if (parts.second.function() == Function::Abs &&
        take(detail::structural_equal(take(parts.second.child(0)), variable, execution)))
        return negative(parts.first);
    return std::nullopt;
}
Expression Work::real_bound(const Expression &value, bool exponential) {
    const auto real = take(semantics::query(value, Property::Real, context()));
    if (real.verdict() == Verdict::Proven) return exponential ? value : zero;
    if (value.kind() == Kind::Complex) {
        const auto component = take(value.child(exponential ? 0 : 1));
        return exponential ? component : function(Function::Abs, component);
    }
    // |a| bounds Re(a) and |Im(a)| without claiming a complex half-plane ROC.
    return function(Function::Abs, value);
}
void Work::positive_rate(Transform &result, const Expression &rate) {
    const auto real = take(semantics::query(rate, Property::Real, context()));
    if (real.verdict() != Verdict::Proven) throw Unsupported{};
    for (const auto &condition : real.conditions()) append(result.conditions, condition);
    const auto positive = take(semantics::query(rate, Property::Positive, context()));
    if (positive.verdict() == Verdict::Disproven) throw Divergent{};
    for (const auto &condition : positive.conditions()) append(result.conditions, condition);
    if (positive.verdict() == Verdict::Undetermined) {
        take(execution.terms(result.conditions.size() + 1));
        result.conditions.push_back({rate, Property::Positive, true});
    }
}
void Work::laplace_region(Transform &result, const Expression &spectral, const Expression &bound) {
    premise(result.region, spectral, Property::Real, true);
    premise(result.region, is(bound, 0) ? spectral : binary(Kind::Subtract, spectral, bound), Property::Positive, true);
}
void Work::z_region(Transform &result, const Expression &spectral, const Expression &base) {
    premise(result.region, binary(Kind::Subtract, function(Function::Abs, spectral),
        function(Function::Abs, base)), Property::Positive, true);
}

std::optional<Transform> linearity(const Expression &value, const Expression &variable,
    const Expression &spectral, Work &work, Strategy strategy) {
    if (work.is(value, 0)) return Transform{value, {}, {}};
    if (value.kind() == Kind::Add || value.kind() == Kind::Subtract) {
        try {
            auto left = strategy(take(value.child(0)), variable, spectral, work);
            work.merge(left, strategy(take(value.child(1)), variable, spectral, work), value.kind());
            return left;
        } catch (const Divergent &) {
            // Divergent summands can cancel; linearity alone cannot decide the sum.
            throw Unsupported{};
        }
    }
    if (value.kind() == Kind::Negate) {
        auto result = strategy(take(value.child(0)), variable, spectral, work);
        result.value = work.negative(result.value);
        return result;
    }
    if (work.depends(value, variable)) {
        auto parts = work.split(value, variable);
        if (!work.is(parts.first, 1) || parts.first.precision() != 0) {
            auto result = [&] {
                try { return strategy(parts.second, variable, spectral, work); }
                catch (const Divergent &) {
                    if (take(semantics::query(parts.first, Property::Nonzero, work.context())).verdict() != Verdict::Proven)
                        throw Unsupported{};
                    throw;
                }
            }();
            work.premise(result.conditions, parts.first, Property::Finite);
            result.value = work.binary(Kind::Multiply, parts.first, result.value);
            return result;
        }
    }
    return std::nullopt;
}
Outcome<std::optional<Transform>> run(Expression value, Expression input, Expression output,
    Context &context, Strategy strategy, bool discrete) {
    return algebra::polynomial_detail::recognized<Transform>([&] {
        Work work(context);
        work.variables(input, output);
        work.input(value, input);
        std::vector<Condition> index_facts;
        if (discrete) index_facts.push_back({input, Property::Integer, true});
        detail::AssumptionScope index_scope(context, index_facts);
        try { return work.finish(strategy(value, input, output, work)); }
        catch (const Divergent &) { throw Failure{ErrorCode::Domain, "transform integral diverges"}; }
    });
}
} // namespace lmcas::analysis::transform_detail

namespace lmcas::analysis {
Outcome<std::optional<Transform>> evaluate_transform(Expression held, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<Transform>> {
        using transform_detail::take;
        try {
            detail::Execution execution(context);
            take(detail::measure(held, execution));
            if (held.kind() != ExpressionKind::Transform)
                return Failure{ErrorCode::InvalidArgument, "held transform required"};
            const auto &source = *detail::binding_variable(held);
            const auto &children = detail::compound(*detail::ExpressionAccess::get(held))->children;
            if (!(children[0].shape() == Shape{}) || !(children[1].shape() == Shape{}))
                return std::optional<Transform>{};
            auto variable = take(detail::fresh_variable("__transform_source", {&held}, execution));
            auto body = [&] {
                detail::AssumptionScope scope(context, source, held.binding_scope()->domain);
                return take(substitute(children[0], take(rule(source, variable, context)), context));
            }();
            const bool symbolic_target = children[1].kind() == ExpressionKind::Symbol;
            auto target = symbolic_target ? children[1] :
                take(detail::fresh_variable("__transform_target", {&held, &variable}, execution));
            auto result = [&]() -> Outcome<std::optional<Transform>> {
                detail::AssumptionScope scope(context, variable, held.binding_scope()->domain);
                switch (*held.transform_type()) {
                case TransformType::Laplace: return laplace(body, variable, target, context);
                case TransformType::InverseLaplace: return inverse_laplace(body, variable, target, context);
                case TransformType::Fourier: return fourier(body, variable, target, context);
                case TransformType::InverseFourier: return inverse_fourier(body, variable, target, context);
                case TransformType::ZTransform: return z_transform(body, variable, target, context);
                }
                return Failure{ErrorCode::InternalInvariant, "invalid transform type"};
            }();
            if (!result || !result.value()) return result;
            auto &answer = *result.value();
            const auto source_name = take(rule(variable, source, context));
            answer.value = take(substitute(std::move(answer.value), source_name, context));
            for (auto &condition : answer.conditions)
                condition = take(semantics::substitute(std::move(condition), source_name, context));
            for (auto &condition : answer.region)
                condition = take(semantics::substitute(std::move(condition), source_name, context));
            if (!symbolic_target) {
                const auto replacement = take(rule(target, children[1], context));
                answer.value = take(substitute(std::move(answer.value), replacement, context));
                for (auto &condition : answer.conditions)
                    condition = take(semantics::substitute(std::move(condition), replacement, context));
                for (auto &condition : answer.region)
                    condition = take(semantics::substitute(std::move(condition), replacement, context));
            }
            transform_detail::measure_result(answer, execution);
            return result;
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::analysis
