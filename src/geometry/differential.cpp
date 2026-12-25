#include <lmcas/differential_geometry.hpp>

#include "calculus/differentiation_internal.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

#include <algorithm>
#include <numeric>

namespace lmcas::geometry {
namespace {
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Kind = ExpressionKind;
struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

class GeometryWork {
public:
    explicit GeometryWork(Context &context) : execution(context), zero(take(integer(0, context))) {}
    Context &context() { return execution.context(); }
    void step() { take(execution.step()); }
    void append(const std::vector<Condition> &premises) {
        for (const auto &premise : premises) append(premise);
    }
    void append(const Condition &premise) {
        for (const auto &existing : conditions) {
            step();
            if (take(semantics::detail::condition_equal(existing, premise, execution))) return;
        }
        take(execution.terms(conditions.size() + 1));
        conditions.push_back(premise);
    }
    void require(const Expression &value, Property property) {
        const auto proof = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(semantics::query(value, property, context()));
        }();
        append(proof.conditions());
        if (proof.verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "differential geometry premise is false"};
        if (proof.verdict() == Verdict::Undetermined) append({value, property});
    }
    void coordinates(const std::vector<Expression> &values) {
        take(execution.check());
        if (values.empty())
            throw Failure{ErrorCode::InvalidArgument, "coordinate list cannot be empty"};
        take(execution.terms(values.size()));
        for (std::size_t i = 0; i < values.size(); ++i) {
            take(detail::measure(values[i], execution));
            if (values[i].kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "coordinate must be a symbol"};
            for (std::size_t j = 0; j < i; ++j) {
                step();
                if (values[i].symbol_name() == values[j].symbol_name())
                    throw Failure{ErrorCode::InvalidArgument, "coordinates must be distinct"};
            }
        }
    }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution));
        if (!value.shape()) throw Unresolved{};
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "differential geometry coefficient must be scalar"};
        require(value, Property::Defined);
    }
    Expression simplified(Expression value) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(semantics::simplify(value, context()));
        }();
        append(result.conditions());
        return result.expression();
    }
    Expression arithmetic(Kind kind, Expression left, Expression right) {
        auto value = take(detail::binary(kind, std::move(left), std::move(right), execution));
        return unresolved ? value : simplified(std::move(value));
    }
    Expression partial(const Expression &value, const Expression &coordinate) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions);
            return take(detail::differentiate_with_conditions(value, coordinate, context()));
        }();
        append(result.conditions());
        unresolved |= result.kind() == ResultKind::Unevaluated;
        return result.expression();
    }
    std::size_t choose(std::size_t n, std::size_t k) {
        if (k > n) return 0;
        k = std::min(k, n - k);
        std::size_t value = 1;
        for (std::size_t i = 1; i <= k; ++i) {
            step();
            auto numerator = n - k + i, denominator = i;
            const auto common = std::gcd(numerator, denominator);
            numerator /= common;
            denominator /= common;
            value /= denominator;
            if (value > execution.limits().max_expansion_terms / numerator)
                throw Failure{ErrorCode::ResourceLimit, "differential form component budget exhausted"};
            value *= numerator;
        }
        take(execution.terms(value));
        return value;
    }
    std::size_t coefficient_index(const std::vector<std::size_t> &indices,
                                  std::size_t omitted, std::size_t n) {
        std::size_t rank = 0, next = 0, position = 0;
        for (std::size_t i = 0; i < indices.size(); ++i) {
            if (i == omitted) continue;
            for (std::size_t j = next; j < indices[i]; ++j) {
                step();
                rank += choose(n - j - 1, indices.size() - position - 2);
            }
            next = indices[i] + 1;
            ++position;
        }
        return rank;
    }
    Result finish(Expression value) {
        std::size_t nodes = 0;
        const auto measure = [&](const Expression &expression) {
            take(detail::measure(expression, execution));
            const auto count = detail::ExpressionAccess::get(expression)->occurrences;
            if (count > execution.limits().max_output_nodes - nodes)
                throw Failure{ErrorCode::ResourceLimit, "differential geometry result occurrence budget exhausted"};
            nodes += count;
        };
        measure(value);
        for (const auto &condition : conditions)
            take(semantics::detail::measure_condition(condition, execution, nodes));
        const auto kind = unresolved ? ResultKind::Unevaluated :
            conditions.empty() ? ResultKind::Value : ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions));
    }

    detail::Execution execution;
    Expression zero;
    bool unresolved = false;
private:
    std::vector<Condition> conditions;
};

template<class F>
Outcome<std::optional<Result>> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<Result>> {
        try {
            GeometryWork work(context);
            return std::optional<Result>{call(work)};
        } catch (const Unresolved &) {
            return std::optional<Result>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace

Outcome<std::optional<Result>> lie_derivative(
    Expression value, const std::vector<Expression> &field,
    const std::vector<Expression> &coordinates, std::size_t order, Context &context) {
    return run(context, [&](GeometryWork &work) {
        work.coordinates(coordinates);
        if (field.size() != coordinates.size())
            throw Failure{ErrorCode::InvalidArgument, "vector field dimension must match coordinate count"};
        work.scalar(value);
        for (const auto &entry : field) work.scalar(entry);
        for (std::size_t iteration = 0; iteration < order; ++iteration) {
            work.step();
            auto sum = work.zero;
            for (std::size_t i = 0; i < coordinates.size(); ++i) {
                work.step();
                const auto partial = work.partial(value, coordinates[i]);
                sum = work.arithmetic(Kind::Add, std::move(sum),
                    work.arithmetic(Kind::Multiply, field[i], partial));
            }
            value = std::move(sum);
        }
        return work.finish(std::move(value));
    });
}

Outcome<std::optional<Result>> exterior_derivative(
    const std::vector<Expression> &coefficients, std::size_t degree,
    const std::vector<Expression> &coordinates, Context &context) {
    return run(context, [&](GeometryWork &work) {
        work.coordinates(coordinates);
        const auto n = coordinates.size();
        if (degree > n)
            throw Failure{ErrorCode::InvalidArgument, "form degree exceeds coordinate dimension"};
        if (coefficients.size() != work.choose(n, degree))
            throw Failure{ErrorCode::InvalidArgument, "form coefficient count does not match degree and dimension"};
        for (const auto &coefficient : coefficients) work.scalar(coefficient);
        const auto count = degree == n ? 0 : work.choose(n, degree + 1);
        take(work.execution.nodes(count + 1));
        std::vector<Expression> output;
        output.reserve(count);
        if (count != 0) {
            std::vector<std::size_t> indices(degree + 1);
            std::iota(indices.begin(), indices.end(), 0);
            for (std::size_t component = 0; component < count; ++component) {
                work.step();
                auto sum = work.zero;
                for (std::size_t removed = 0; removed < indices.size(); ++removed) {
                    const auto source = work.coefficient_index(indices, removed, n);
                    const auto partial = work.partial(coefficients[source], coordinates[indices[removed]]);
                    sum = work.arithmetic(removed % 2 == 0 ? Kind::Add : Kind::Subtract,
                        std::move(sum), partial);
                }
                output.push_back(std::move(sum));
                if (component + 1 != count) {
                    auto position = indices.size() - 1;
                    while (indices[position] == n - indices.size() + position) --position;
                    ++indices[position];
                    for (std::size_t i = position + 1; i < indices.size(); ++i) indices[i] = indices[i - 1] + 1;
                }
            }
        }
        return work.finish(take(vector(std::move(output), context)));
    });
}

} // namespace lmcas::geometry
