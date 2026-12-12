#include <lmcas/summation.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/rules.hpp>

#include "expression_internal.hpp"
#include "scope.hpp"
#include "semantics_internal.hpp"
#include "series_internal.hpp"

namespace lmcas {
namespace {
using Kind = ExpressionKind;
using semantics::Property;
using semantics::Verdict;
using semantics::Result;
using semantics::ResultKind;
namespace series = analysis::series_detail;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

Outcome<Expression> range_expression(Kind kind, Expression body, IntegerRange range, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        auto checked = execution.step();
        if (!checked) return checked.error();
        std::vector<Expression> children;
        children.reserve(3);
        children.push_back(std::move(body));
        children.push_back(std::move(range.lower));
        children.push_back(std::move(range.upper));
        return detail::make_compound(kind, std::move(children), 0, 0, 0, execution,
            detail::IntegerBoundVariable{std::move(range.variable)});
    });
}

class RangeWork {
public:
    explicit RangeWork(Context &context)
        : execution_(context), zero_(take(integer(0, context))), one_(take(integer(1, context))) {}

    Result run(const Expression &input, Kind kind) {
        take(detail::measure(input, execution_));
        if (input.kind() != kind)
            throw Failure{ErrorCode::InvalidArgument, "range task requires its matching scoped expression"};
        const auto &variable = *detail::binding_variable(input);
        const auto body = take(input.child(0));
        auto lower = normal(take(input.child(1))), upper = normal(take(input.child(2)));
        const auto *lo = detail::number(lower), *hi = detail::number(upper);
        const bool left = lo && !lo->is_finite(), right = hi && !hi->is_finite();
        if ((left || right) && (kind != Kind::Summation || body.precision() ||
            (left && right) || (left && !lo->is_negative()) || (right && hi->is_negative())))
            return unresolved(input);
        if (!left) require_integer(lower);
        if (!right) require_integer(upper);
        if (lo && !left) lower = take(detail::make_number(lo->exact_integer(execution_), execution_));
        if (hi && !right) upper = take(detail::make_number(hi->exact_integer(execution_), execution_));

        detail::AssumptionScope premises(context(), conditions_);
        if (left || right) {
            auto closed = series_sum(body, variable, left ? upper : lower, nullptr, left);
            return closed ? finish(std::move(*closed)) : unresolved(input);
        }
        const auto empty = take(relations::relation(RelationOp::Less, upper, lower, context()));
        const auto emptiness = take(relations::truth(empty, context())).verdict();
        const auto &identity = kind == Kind::Summation ? zero_ : one_;
        if (emptiness == Verdict::Proven) return finish(identity);
        if (!body.precision()) {
            const auto count = arithmetic(Kind::Add, arithmetic(Kind::Subtract, upper, lower), one_);
            std::optional<Expression> closed;
            if (kind == Kind::Summation) closed = closed_sum(body, variable, lower, upper, count);
            else if (independent(body, variable)) closed = arithmetic(Kind::Power, body, count);
            if (closed) {
                if (emptiness == Verdict::Undetermined)
                    *closed = take(piecewise({{identity, empty}}, std::move(*closed), context()));
                return finish(std::move(*closed));
            }
        }
        if (detail::number(lower) && detail::number(upper)) {
            std::optional<Expression> result;
            auto index = lower;
            for (;;) {
                take(execution_.step());
                auto term = [&] {
                    detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
                    return normal(take(substitute(body, take(rule(variable, index, context())), context())));
                }();
                result = result ? arithmetic(kind == Kind::Summation ? Kind::Add : Kind::Multiply,
                    *result, term) : std::move(term);
                if (take(numeric_compare(index, upper, context())) == 0) break;
                index = arithmetic(Kind::Add, index, one_);
            }
            return finish(std::move(*result));
        }

        return unresolved(input);
    }

private:
    Context &context() { return execution_.context(); }
    Expression normal(const Expression &value) {
        auto result = take(semantics::simplify(value, context()));
        return result.expression();
    }
    Expression arithmetic(Kind kind, const Expression &left, const Expression &right) {
        return take(detail::binary(kind, left, right, execution_));
    }
    bool independent(const Expression &value, const Expression &variable) {
        return !take(detail::occurs_free(value, variable, execution_));
    }
    bool proven(const Expression &value, Property property) {
        return take(semantics::query(value, property, context())).verdict() == Verdict::Proven;
    }
    void require_integer(const Expression &value) {
        const auto proof = take(semantics::query(value, Property::Integer, context())).verdict();
        if (proof == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "finite summation and product bounds must be integers"};
        if (proof == Verdict::Proven) return;
        for (const auto &condition : conditions_)
            if (take(detail::structural_equal(condition.subject, value, execution_))) return;
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back({value, Property::Integer, true});
    }
    std::optional<Expression> series_sum(const Expression &body, const Expression &variable,
                                         const Expression &start, const Expression *count, bool reverse) {
        series::Work work(context());
        const auto geometric = [&] {
            detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
            return series::geometric(body, variable, work);
        }();
        if (!geometric) {
            if (count || reverse || !start.number_properties() || !proven(start, Property::Positive))
                return {};
            const auto item = [&] {
                detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
                return series::monomial(body, variable, work);
            }();
            if (!item || !proven(item->exponent, Property::Integer) ||
                work.compare(item->exponent, work.negative(one_)) >= 0 ||
                !proven(item->coefficient, Property::Finite))
                return {};
            auto prefix = zero_;
            for (auto k = one_; work.compare(k, start) < 0; k = arithmetic(Kind::Add, k, one_)) {
                work.step();
                prefix = arithmetic(Kind::Add, prefix, arithmetic(Kind::Power, k, item->exponent));
            }
            const auto sum = take(apply(Function::Zeta, work.negative(item->exponent), context()));
            return work.coefficient_product(Kind::Multiply, item->coefficient,
                work.is_zero(prefix) ? sum : arithmetic(Kind::Subtract, sum, prefix));
        }

        // Range bodies are held until emptiness has been decided.
        const auto coefficient = work.normal(geometric->coefficient);
        const auto base = work.normal(geometric->base);
        work.require(coefficient, Property::Finite);
        work.require(base, Property::Finite);
        // Unlike convergence, a sum must be defined at every included index.
        if (work.is_zero(base) && !reverse) {
            if (count && !proven(start, Property::Positive)) return {};
            work.require(start, Property::Positive);
        } else if (reverse || !proven(start, Property::Positive)) {
            work.require(base, Property::Nonzero);
        }
        const auto ratio = reverse ? work.arithmetic(Kind::Divide, one_, base) : base;
        if (!count && !work.is_zero(coefficient)) {
            if (const auto comparison = series::unit_comparison(ratio, work)) {
                if (*comparison >= 0) return {};
            } else {
                const auto margin = work.arithmetic(Kind::Subtract, one_, work.absolute(ratio));
                if (work.query(margin, Property::Positive) == Verdict::Disproven) return {};
                work.require(margin, Property::Positive);
            }
        }
        for (auto &condition : work.conditions) {
            take(execution_.terms(conditions_.size() + 1));
            conditions_.push_back(std::move(condition));
        }
        work.conditions.clear();
        if (work.is_zero(coefficient) || work.is_zero(base)) return zero_;
        const auto denominator = arithmetic(Kind::Subtract, one_, ratio);
        if (count && work.is_zero(denominator))
            return arithmetic(Kind::Multiply, coefficient, *count);
        auto numerator = work.coefficient_product(Kind::Multiply, coefficient, work.arithmetic(Kind::Power, base, start));
        if (count) {
            const auto tail = arithmetic(Kind::Subtract, one_, arithmetic(Kind::Power, ratio, *count));
            numerator = arithmetic(Kind::Multiply, numerator, tail);
        }
        auto sum = arithmetic(Kind::Divide, numerator, denominator);
        if (count && !proven(denominator, Property::Nonzero)) {
            const auto unit = take(relations::relation(RelationOp::Equal, ratio, one_, context()));
            sum = take(piecewise({{arithmetic(Kind::Multiply, coefficient, *count), unit}},
                std::move(sum), context()));
        }
        return sum;
    }
    std::optional<Expression> closed_sum(const Expression &body, const Expression &variable,
                                       const Expression &lower, const Expression &upper,
                                       const Expression &count) {
        if (independent(body, variable))
            return arithmetic(Kind::Multiply, count, body);
        if (auto sum = series_sum(body, variable, lower, &count, false)) return sum;

        // Extract on the bound integer scope, independent of outer assumptions on the index.
        auto coefficients = [&] {
            detail::AssumptionScope scope(context(), variable, BindingDomain::Integer);
            return take(algebra::coefficients(body, variable, algebra::CoefficientDomain::Symbolic, context()));
        }();
        if (coefficients && coefficients->conditions.empty() && coefficients->coefficients.size() > 2) {
            auto &a = coefficients->coefficients;
            // Horner in falling factorials: k (k)_j = (k)_(j+1) + j (k)_j.
            for (std::size_t i = a.size() - 1; i > 0; --i) {
                take(execution_.step(a.size() - i));
                for (std::size_t j = i; j + 1 < a.size(); ++j) {
                    auto weight = take(numbers::from_unsigned(j - i + 1, context()));
                    a[j] = arithmetic(Kind::Add, a[j], arithmetic(Kind::Multiply, weight, a[j + 1]));
                }
            }
            // Delta (k)_(j+1) = (j+1) (k)_j.
            for (std::size_t j = 1; j < a.size(); ++j)
                a[j] = arithmetic(Kind::Divide, a[j], take(numbers::from_unsigned(j + 1, context())));
            const auto primitive = [&](const Expression &k) {
                auto value = a.back();
                for (std::size_t j = a.size() - 1; j > 0; --j) {
                    auto factor = arithmetic(Kind::Subtract, k, take(numbers::from_unsigned(j, context())));
                    value = arithmetic(Kind::Add, a[j - 1], arithmetic(Kind::Multiply, factor, value));
                }
                return arithmetic(Kind::Multiply, k, value);
            };
            return arithmetic(Kind::Subtract, primitive(arithmetic(Kind::Add, upper, one_)), primitive(lower));
        }
        if (coefficients && coefficients->conditions.empty() && coefficients->coefficients.size() <= 2) {
            const auto &values = coefficients->coefficients;
            if (values.empty()) return zero_;
            auto average = values.front();
            if (values.size() == 2) {
                const auto midpoint = arithmetic(Kind::Divide, arithmetic(Kind::Add, lower, upper),
                    take(integer(2, context())));
                average = arithmetic(Kind::Add, average, arithmetic(Kind::Multiply, values[1], midpoint));
            }
            return arithmetic(Kind::Multiply, count, average);
        }
        return std::nullopt;
    }
    void output(const Expression &value, std::size_t &nodes) {
        take(execution_.step());
        const auto size = detail::ExpressionAccess::get(value)->occurrences;
        if (size > execution_.limits().max_output_nodes - nodes)
            throw Failure{ErrorCode::ResourceLimit, "summation or product output budget exhausted"};
        nodes += size;
    }
    Result finish(Expression value) {
        std::size_t nodes = 0;
        output(value, nodes);
        for (const auto &condition : conditions_) output(condition.subject, nodes);
        const auto kind = conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(conditions_));
    }
    Result unresolved(const Expression &input) {
        std::size_t nodes = 0;
        output(input, nodes);
        return semantics::detail::SemanticAccess::result(ResultKind::Unevaluated, input, {});
    }
    detail::Execution execution_;
    Expression zero_, one_;
    std::vector<semantics::Condition> conditions_;
};

Outcome<Result> evaluate_range(Expression expression, Kind kind, Context &context) {
    return detail::guarded([&]() -> Outcome<Result> {
        try { return RangeWork(context).run(expression, kind); }
        catch (const Failure &failure) { return failure; }
    });
}
} // namespace

Outcome<Expression> summation(Expression body, IntegerRange range, Context &context) {
    return range_expression(Kind::Summation, std::move(body), std::move(range), context);
}
Outcome<Expression> product(Expression body, IntegerRange range, Context &context) {
    return range_expression(Kind::Product, std::move(body), std::move(range), context);
}
namespace analysis {
Outcome<Result> sum(Expression expression, Context &context) {
    return evaluate_range(std::move(expression), Kind::Summation, context);
}
Outcome<Result> product(Expression expression, Context &context) {
    return evaluate_range(std::move(expression), Kind::Product, context);
}
Outcome<Result> sum(Expression body, IntegerRange range, Context &context) {
    auto expression = summation(std::move(body), std::move(range), context);
    if (!expression) return expression.error();
    return sum(std::move(expression).value(), context);
}
Outcome<Result> product(Expression body, IntegerRange range, Context &context) {
    auto expression = lmcas::product(std::move(body), std::move(range), context);
    if (!expression) return expression.error();
    return analysis::product(std::move(expression).value(), context);
}
} // namespace analysis
} // namespace lmcas
