#include <lmcas/statistics.hpp>
#include <lmcas/numbers.hpp>

#include "core/expression_internal.hpp"
#include "semantics/tasks_internal.hpp"

namespace lmcas::statistics {
namespace {
using detail::Execution;
using detail::Kind;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

struct Entry {
    Expression value;
    std::int64_t precision;
};

Entry observation(Expression value, Execution &execution) {
    take(detail::measure(value, execution));
    if (!take(numbers::is_concrete_scalar(value, execution.context())))
        throw Failure{ErrorCode::Domain, "statistics requires finite real numeric values"};
    const auto real = take(semantics::query(value, semantics::Property::Real, execution.context()));
    if (real.verdict() == semantics::Verdict::Disproven)
        throw Failure{ErrorCode::Domain, "statistics requires finite real numeric values"};
    if (real.verdict() != semantics::Verdict::Proven || !real.conditions().empty())
        throw Failure{ErrorCode::Domain, "real observation is not proved"};
    std::int64_t precision = 0;
    auto exact = take(detail::exact_stored_entry(std::move(value), precision, execution));
    if (!exact) throw Failure{ErrorCode::Domain, "observation is not a concrete value"};
    return {std::move(*exact), precision};
}

std::vector<Entry> observations(const Expression &value, ExpressionKind kind, Execution &execution) {
    take(detail::measure(value, execution));
    if (value.kind() != kind)
        throw Failure{ErrorCode::InvalidArgument, "statistics requires an explicit vector or matrix"};
    take(execution.nodes(value.child_count()));
    std::vector<Entry> entries;
    entries.reserve(value.child_count());
    for (std::size_t i = 0; i < value.child_count(); ++i)
        entries.push_back(observation(take(value.child(i)), execution));
    return entries;
}

struct Column {
    const Entry* data;
    std::size_t stride;
    std::size_t count;
    const Entry& operator[](std::size_t index) const noexcept { return data[index * stride]; }
};

Expression arithmetic(Kind kind, Expression left, Expression right, Execution &execution) {
    auto result = take(detail::binary(kind, std::move(left), std::move(right), execution));
    if (detail::number(result)) return result;
    auto simplified = take(semantics::simplify(result, execution.context()));
    return simplified.kind() == semantics::ResultKind::Value ? simplified.expression() : result;
}
Expression cardinal(std::size_t count, Execution &execution) {
    return take(numbers::from_unsigned(count, execution.context()));
}
Expression mean(Column values, Execution &execution) {
    auto sum = values[0].value;
    for (std::size_t i = 1; i < values.count; ++i) {
        take(execution.step());
        sum = arithmetic(Kind::Add, std::move(sum), values[i].value, execution);
    }
    return arithmetic(Kind::Divide, std::move(sum), cardinal(values.count, execution), execution);
}

Expression summarize_values(Statistic kind, Column x, Column y,
                            const std::optional<Expression> &probability, Execution &execution) {
    const bool paired = kind == Statistic::CovariancePopulation || kind == Statistic::CovarianceSample ||
        kind == Statistic::CorrelationPopulation || kind == Statistic::CorrelationSample;
    const bool sample = kind == Statistic::VarianceSample || kind == Statistic::StddevSample ||
        kind == Statistic::CovarianceSample || kind == Statistic::CorrelationSample;
    if (!x.count || (sample && x.count < 2))
        throw Failure{ErrorCode::InvalidArgument, "insufficient observations"};
    if (paired && y.count != x.count)
        throw Failure{ErrorCode::InvalidArgument, "paired samples require equal-sized vectors",
                      0, 0, FailureReason::DimensionMismatch};
    std::int64_t precision = 0;
    for (std::size_t i = 0; i < x.count; ++i) {
        take(execution.step());
        precision = std::max(precision, x[i].precision);
        if (paired) precision = std::max(precision, y[i].precision);
    }
    auto finish = [&](Expression value) {
        return precision ? take(detail::round_result(std::move(value), precision, execution)) : value;
    };
    if (kind == Statistic::Mean) return finish(mean(x, execution));
    if (kind == Statistic::Median || kind == Statistic::Quantile) {
        auto p = kind == Statistic::Median
            ? take(exact("0.5", execution.context()))
            : probability ? *probability
            : throw Failure{ErrorCode::InvalidArgument, "quantile requires a probability"};
        auto requested = observation(std::move(p), execution);
        precision = std::max(precision, requested.precision);
        const auto zero = take(integer(0, execution.context()));
        const auto one = take(integer(1, execution.context()));
        if (take(numeric_compare(requested.value, zero, execution.context())) < 0 ||
            take(numeric_compare(requested.value, one, execution.context())) > 0)
            throw Failure{ErrorCode::Domain, "quantile probability must be between zero and one"};
        take(execution.nodes(x.count));
        std::vector<Expression> sorted;
        sorted.reserve(x.count);
        for (std::size_t i = 0; i < x.count; ++i) sorted.push_back(x[i].value);
        std::sort(sorted.begin(), sorted.end(), [&](const auto &left, const auto &right) {
            take(execution.step());
            return take(numeric_compare(left, right, execution.context())) < 0;
        });
        auto rank = arithmetic(Kind::Multiply, requested.value, cardinal(x.count - 1, execution), execution);
        auto floor = take(apply(Function::Floor, rank, execution.context()));
        auto index = take(numbers::to_int64(floor, execution.context()));
        if (!index || *index < 0 || static_cast<std::uint64_t>(*index) >= x.count)
            throw Failure{ErrorCode::NumericalRange, "quantile rank exceeds index range"};
        const auto lower = static_cast<std::size_t>(*index);
        if (lower == x.count - 1) return finish(sorted[lower]);
        auto weight = arithmetic(Kind::Subtract, rank, std::move(floor), execution);
        auto delta = arithmetic(Kind::Subtract, sorted[lower + 1], sorted[lower], execution);
        return finish(arithmetic(Kind::Add, sorted[lower],
            arithmetic(Kind::Multiply, std::move(weight), std::move(delta), execution), execution));
    }
    const bool correlation = kind == Statistic::CorrelationPopulation || kind == Statistic::CorrelationSample;
    const bool deviation = kind == Statistic::StddevPopulation || kind == Statistic::StddevSample;
    if (!paired && kind != Statistic::VariancePopulation && kind != Statistic::VarianceSample && !deviation)
        throw Failure{ErrorCode::InvalidArgument, "unknown statistic"};
    const auto mx = mean(x, execution);
    const auto my = paired ? mean(y, execution) : mx;
    auto cross = take(integer(0, execution.context()));
    auto xx = cross;
    auto yy = cross;
    for (std::size_t i = 0; i < x.count; ++i) {
        take(execution.step());
        const auto dx = arithmetic(Kind::Subtract, x[i].value, mx, execution);
        const auto dy = paired ? arithmetic(Kind::Subtract, y[i].value, my, execution) : dx;
        cross = arithmetic(Kind::Add, std::move(cross), arithmetic(Kind::Multiply, dx, dy, execution), execution);
        if (correlation) {
            xx = arithmetic(Kind::Add, std::move(xx), arithmetic(Kind::Multiply, dx, dx, execution), execution);
            yy = arithmetic(Kind::Add, std::move(yy), arithmetic(Kind::Multiply, dy, dy, execution), execution);
        }
    }
    if (correlation) {
        const auto zero = take(integer(0, execution.context()));
        if (take(numeric_compare(xx, zero, execution.context())) <= 0 ||
            take(numeric_compare(yy, zero, execution.context())) <= 0)
            throw Failure{ErrorCode::Domain, "correlation requires positive variances"};
        auto denominator = take(apply(Function::Sqrt,
            arithmetic(Kind::Multiply, std::move(xx), std::move(yy), execution), execution.context()));
        return finish(arithmetic(Kind::Divide, std::move(cross), std::move(denominator), execution));
    }
    auto result = arithmetic(Kind::Divide, std::move(cross), cardinal(x.count - (sample ? 1 : 0), execution), execution);
    if (deviation) result = take(apply(Function::Sqrt, std::move(result), execution.context()));
    return finish(std::move(result));
}
} // namespace

Outcome<Expression> summarize(const Sample &sample, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            auto x = observations(sample.values, ExpressionKind::Vector, execution);
            std::vector<Entry> y;
            const bool paired = sample.statistic == Statistic::CovariancePopulation ||
                sample.statistic == Statistic::CovarianceSample ||
                sample.statistic == Statistic::CorrelationPopulation ||
                sample.statistic == Statistic::CorrelationSample;
            if (paired) {
                if (!sample.paired)
                    return Failure{ErrorCode::InvalidArgument, "paired statistic requires two vectors"};
                y = observations(*sample.paired, ExpressionKind::Vector, execution);
            }
            return summarize_values(sample.statistic, {x.data(), 1, x.size()},
                {y.data(), 1, y.size()}, sample.probability, execution);
        } catch (const Failure &failure) { return failure; }
    });
}

Outcome<Expression> matrix(MatrixStatistic statistic, Expression values, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            auto entries = observations(values, ExpressionKind::Matrix, execution);
            const auto shape = *values.shape();
            const bool means = statistic == MatrixStatistic::ColumnMean;
            const bool correlation = statistic == MatrixStatistic::CorrelationSample ||
                statistic == MatrixStatistic::CorrelationPopulation;
            const bool sample = statistic == MatrixStatistic::CovarianceSample ||
                statistic == MatrixStatistic::CorrelationSample;
            if (!means && !correlation && statistic != MatrixStatistic::CovarianceSample &&
                statistic != MatrixStatistic::CovariancePopulation)
                return Failure{ErrorCode::InvalidArgument, "unknown matrix statistic"};
            if (!shape.rows || !shape.cols || (sample && shape.rows < 2))
                return Failure{ErrorCode::InvalidArgument, "insufficient observations"};
            if (!means && shape.cols > std::numeric_limits<std::size_t>::max() / shape.cols)
                return Failure{ErrorCode::ResourceLimit, "statistics matrix exceeds storage limits"};
            const auto count = means ? shape.cols : shape.cols * shape.cols;
            take(execution.nodes(count));
            std::vector<Expression> result;
            result.reserve(count);
            if (means) {
                for (std::size_t col = 0; col < shape.cols; ++col)
                    result.push_back(summarize_values(Statistic::Mean,
                        {entries.data() + col, shape.cols, shape.rows}, {}, std::nullopt, execution));
                return vector(std::move(result), context);
            }
            std::vector<std::int64_t> precision(shape.cols, 0);
            std::vector<Expression> squares;
            if (correlation) squares.reserve(shape.cols);
            const auto zero = take(integer(0, context));
            const auto divisor = cardinal(shape.rows - (sample ? 1 : 0), execution);
            for (std::size_t col = 0; col < shape.cols; ++col) {
                const auto average = mean({entries.data() + col, shape.cols, shape.rows}, execution);
                auto sum = zero;
                for (std::size_t row = 0; row < shape.rows; ++row) {
                    take(execution.step());
                    auto &entry = entries[row * shape.cols + col];
                    precision[col] = std::max(precision[col], entry.precision);
                    entry.value = arithmetic(Kind::Subtract, std::move(entry.value), average, execution);
                    if (correlation)
                        sum = arithmetic(Kind::Add, std::move(sum),
                            arithmetic(Kind::Multiply, entry.value, entry.value, execution), execution);
                }
                if (correlation) {
                    if (take(numeric_compare(sum, zero, context)) <= 0)
                        return Failure{ErrorCode::Domain, "correlation requires positive variances"};
                    squares.push_back(std::move(sum));
                }
            }
            for (std::size_t row = 0; row < shape.cols; ++row) {
                for (std::size_t col = 0; col < shape.cols; ++col) {
                    if (col < row) {
                        result.push_back(result[col * shape.cols + row]);
                        continue;
                    }
                    auto cross = zero;
                    if (correlation && row == col) cross = squares[row];
                    else for (std::size_t i = 0; i < shape.rows; ++i) {
                        take(execution.step());
                        cross = arithmetic(Kind::Add, std::move(cross), arithmetic(Kind::Multiply,
                            entries[i * shape.cols + row].value, entries[i * shape.cols + col].value,
                            execution), execution);
                    }
                    const auto denominator = correlation
                        ? take(apply(Function::Sqrt,
                            arithmetic(Kind::Multiply, squares[row], squares[col], execution), context))
                        : divisor;
                    auto value = arithmetic(Kind::Divide, std::move(cross), denominator, execution);
                    const auto p = std::max(precision[row], precision[col]);
                    if (p) value = take(detail::round_result(std::move(value), p, execution));
                    result.push_back(std::move(value));
                }
            }
            return lmcas::matrix(shape.cols, shape.cols, std::move(result), context);
        } catch (const Failure &failure) { return failure; }
    });
}
} // namespace lmcas::statistics

namespace lmcas::probability {
namespace {
using semantics::Property;
using semantics::Result;
using semantics::detail::take;

Result moment(Expression value, std::initializer_list<semantics::Condition> requirements, Context &context) {
    std::vector<semantics::Condition> guards;
    for (const auto &condition : requirements) {
        auto proof = take(semantics::query(condition, context));
        if (proof.verdict() == semantics::Verdict::Disproven && proof.conditions().empty())
            throw Failure{ErrorCode::Domain, "invalid distribution parameters"};
        if (proof.verdict() != semantics::Verdict::Proven || !proof.conditions().empty())
            guards.push_back(condition);
    }
    const auto kind = guards.empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
    return semantics::detail::SemanticAccess::result(kind, std::move(value), std::move(guards));
}
} // namespace

Outcome<Result> uniform_order_mean(Expression lower, Expression upper, Expression count,
    Expression rank, Context &context) {
    return semantics::detail::checked([&]() -> Outcome<Result> {
        auto width = take(subtract(upper, lower, context));
        auto gap = same_structure(count, rank) ? take(integer(0, context)) : take(subtract(count, rank, context));
        // The rank-th point spans rank of the count+1 exchangeable spacings.
        auto spacing = take(divide(width, take(add(count, take(integer(1, context)), context)), context));
        auto mean = take(add(lower, take(multiply(rank, spacing, context)), context));
        return moment(std::move(mean), {{lower, Property::Real}, {upper, Property::Real},
            {width, Property::Positive}, {rank, Property::PositiveInteger}, {gap, Property::Natural}}, context);
    });
}

Outcome<Result> poisson_variance(Expression rate, Context &context) {
    return semantics::detail::checked([&]() -> Outcome<Result> {
        return moment(rate, {{rate, Property::Real}, {rate, Property::Nonnegative}}, context);
    });
}
} // namespace lmcas::probability
