#include <lmcas/geometry.hpp>
#include <lmcas/algebra.hpp>

#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

namespace lmcas::geometry {
namespace {
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;
using Entries = std::vector<Expression>;

struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

class VectorWork {
public:
    explicit VectorWork(Context &context) : execution_(context), zero_(take(integer(0, context))) {}
    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }

    void shape(const Expression &value) {
        take(detail::measure(value, execution_));
        if (value.shape() && value.shape()->kind != ShapeKind::Vector)
            throw Failure{ErrorCode::InvalidArgument, "operation requires vector-shaped operands"};
    }
    void shapes(const Expression &a, const Expression &b, bool three = false) {
        shape(a);
        shape(b);
        const auto left = a.shape(), right = b.shape();
        if ((three && ((left && left->rows != 3) || (right && right->rows != 3))) ||
            (left && right && left->rows != right->rows))
            throw Failure{ErrorCode::InvalidArgument, "vector dimensions differ from the operation shape"};
        if (!left || !right) throw Unresolved{};
    }
    void premise(const Expression &value, Property property, bool truth = true) {
        premise({value, property, truth});
    }
    void premise(const semantics::Condition &condition) {
        detail::AssumptionScope scope(context(), conditions_);
        const auto proof = take(semantics::query(condition, context()));
        if (proof.conditions().empty() && proof.verdict() != Verdict::Undetermined) {
            if (proof.verdict() == Verdict::Proven) return;
            throw Failure{ErrorCode::Domain, "vector premise is false"};
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(condition);
    }
    Entries entries(const Expression &value) {
        if (value.kind() != Kind::Vector) {
            detail::AssumptionScope scope(context(), conditions_);
            auto evaluated = take(semantics::simplify(value, context()));
            for (const auto &condition : evaluated.conditions())
                premise(condition);
            if (evaluated.expression().kind() != Kind::Vector) throw Unresolved{};
            return entries(evaluated.expression());
        }
        take(execution_.terms(value.child_count()));
        Entries result;
        result.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i) {
            step();
            auto entry = take(value.child(i));
            premise(entry, Property::Defined);
            detail::AssumptionScope scope(context(), conditions_);
            auto exact = take(detail::exact_stored_entry(std::move(entry), precision_, execution_));
            if (!exact) throw Unresolved{};
            result.push_back(std::move(*exact));
        }
        return result;
    }
    Expression simplified(Expression value) {
        auto result = take(semantics::simplify(value, context()));
        if (result.kind() == semantics::ResultKind::Value) return result.expression();
        return value;
    }
    Expression arithmetic(Kind kind, Expression a, Expression b) {
        auto result = take(detail::binary(kind, std::move(a), std::move(b), execution_));
        return detail::number(result) ? result : simplified(std::move(result));
    }
    Expression dot(const Entries &a, const Entries &b) {
        return take(detail::exact_product_sum(a.data(), 1, b.data(), 1, a.size(), execution_));
    }
    Entries cross(const Entries &a, const Entries &b) {
        detail::AssumptionScope scope(context(), conditions_);
        return take(detail::exact_cross(a, b, execution_));
    }
    Expression projection(const Entries &a, const Entries &b, bool scalar) {
        const auto square = dot(b, b);
        const auto proof = take(semantics::query(square, Property::Nonzero, context()));
        auto nonzero = proof.conditions().empty() ? proof.verdict() : Verdict::Undetermined;
        if (nonzero == Verdict::Undetermined) {
            auto expanded = take(algebra::expand(square, context()));
            if (expanded.kind() == semantics::ResultKind::Value) {
                const auto expanded_proof = take(semantics::query(expanded.expression(), Property::Nonzero, context()));
                nonzero = expanded_proof.conditions().empty() ? expanded_proof.verdict() : Verdict::Undetermined;
            }
        }
        if (nonzero == Verdict::Disproven) {
            if (scalar) throw Failure{ErrorCode::Domain, "scalar projection has zero squared direction"};
            take(execution_.terms(b.size()));
            take(execution_.step(b.size()));
            return take(vector(Entries(b.size(), zero_), context()));
        }
        if (nonzero == Verdict::Undetermined) premise(square, Property::Nonzero);
        const auto denominator = scalar ? simplified(take(apply(Function::Sqrt, square, context()))) : square;
        auto coefficient = arithmetic(Kind::Divide, dot(a, b), denominator);
        if (scalar) return coefficient;
        take(execution_.terms(b.size()));
        Entries result;
        result.reserve(b.size());
        for (const auto &entry : b) {
            step();
            result.push_back(arithmetic(Kind::Multiply, coefficient, entry));
        }
        return take(vector(std::move(result), context()));
    }
    semantics::Result finish(Expression value) {
        premise(value, Property::Defined);
        if (precision_ != 0) {
            if (value.kind() == Kind::Vector) {
                take(execution_.terms(value.child_count()));
                Entries result;
                result.reserve(value.child_count());
                for (std::size_t i = 0; i < value.child_count(); ++i) {
                    step();
                    result.push_back(take(detail::round_result(take(value.child(i)), precision_, execution_)));
                }
                value = take(vector(std::move(result), context()));
            } else value = take(detail::round_result(std::move(value), precision_, execution_));
        }
        std::size_t nodes = 0;
        const auto measure = [&](const Expression &expression) {
            take(detail::measure(expression, execution_));
            const auto count = detail::ExpressionAccess::get(expression)->occurrences;
            if (count > execution_.limits().max_output_nodes - nodes)
                throw Failure{ErrorCode::ResourceLimit, "vector result occurrence budget exhausted"};
            nodes += count;
        };
        measure(value);
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, nodes));
        const auto kind = conditions_.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions_));
    }
    const std::vector<semantics::Condition> &conditions() const { return conditions_; }

private:
    detail::Execution execution_;
    Expression zero_;
    std::int64_t precision_ = 0;
    std::vector<semantics::Condition> conditions_;
};

template<class F>
Outcome<std::optional<semantics::Result>> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<semantics::Result>> {
        try {
            VectorWork work(context);
            return std::optional<semantics::Result>{call(work)};
        } catch (const Unresolved &) {
            return std::optional<semantics::Result>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace

Outcome<std::optional<semantics::Result>> dot(Expression a, Expression b, Context &context) {
    return run(context, [&](VectorWork &work) {
        work.shapes(a, b);
        const auto left = work.entries(a), right = work.entries(b);
        detail::AssumptionScope scope(context, work.conditions());
        return work.finish(work.dot(left, right));
    });
}
Outcome<std::optional<semantics::Result>> cross(Expression a, Expression b, Context &context) {
    return run(context, [&](VectorWork &work) {
        work.shapes(a, b, true);
        const auto left = work.entries(a), right = work.entries(b);
        detail::AssumptionScope scope(context, work.conditions());
        return work.finish(take(vector(work.cross(left, right), context)));
    });
}
Outcome<std::optional<semantics::Result>> project(Expression a, Expression b, Context &context) {
    return run(context, [&](VectorWork &work) {
        work.shapes(a, b);
        const auto left = work.entries(a), right = work.entries(b);
        detail::AssumptionScope scope(context, work.conditions());
        return work.finish(work.projection(left, right, false));
    });
}
Outcome<std::optional<semantics::Result>> scalar_project(Expression a, Expression b, Context &context) {
    return run(context, [&](VectorWork &work) {
        work.shapes(a, b);
        const auto left = work.entries(a), right = work.entries(b);
        detail::AssumptionScope scope(context, work.conditions());
        return work.finish(work.projection(left, right, true));
    });
}
Outcome<std::optional<semantics::Result>> mixed(Expression a, Expression b, Expression c, Context &context) {
    return run(context, [&](VectorWork &work) {
        work.shapes(a, b, true);
        work.shapes(b, c, true);
        const auto first = work.entries(a), second = work.entries(b), third = work.entries(c);
        detail::AssumptionScope scope(context, work.conditions());
        return work.finish(work.dot(first, work.cross(second, third)));
    });
}

} // namespace lmcas::geometry

namespace lmcas::detail {
Outcome<std::vector<Expression>> exact_cross(
    const std::vector<Expression> &left, const std::vector<Expression> &right, Execution &execution) {
    return guarded([&]() -> Outcome<std::vector<Expression>> {
        const auto arithmetic = [&](Kind kind, Expression a, Expression b) -> Outcome<Expression> {
            auto result = binary(kind, std::move(a), std::move(b), execution);
            if (!result || number(result.value())) return result;
            auto simplified = semantics::simplify(result.value(), execution.context());
            if (!simplified) return simplified.error();
            return simplified.value().kind() == semantics::ResultKind::Value ?
                simplified.value().expression() : std::move(result).value();
        };
        auto terms = execution.terms(3);
        if (!terms) return terms.error();
        std::vector<Expression> result;
        result.reserve(3);
        for (std::size_t i = 0; i < 3; ++i) {
            auto step = execution.step();
            if (!step) return step.error();
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            auto first = arithmetic(Kind::Multiply, left[j], right[k]);
            if (!first) return first.error();
            auto second = arithmetic(Kind::Multiply, left[k], right[j]);
            if (!second) return second.error();
            auto entry = arithmetic(Kind::Subtract, std::move(first).value(), std::move(second).value());
            if (!entry) return entry.error();
            result.push_back(std::move(entry).value());
        }
        return result;
    });
}
} // namespace lmcas::detail
