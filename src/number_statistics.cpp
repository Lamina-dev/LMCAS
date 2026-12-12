#include <lmcas/statistics.hpp>

#include "expression_internal.hpp"
#include <lmmc/decimal_integer.h>
#include <lmmc/numeric_distribution.h>
#include <lmmc/numeric_statistics.h>

namespace lmcas {
namespace {
using detail::Execution;
using detail::NumberNumericAccess;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

using Real = NumberNumericAccess::Real;
Real lower(Expression value, std::int64_t precision, Execution &execution) {
    return NumberNumericAccess::lower(std::move(value), precision, execution,
        "statistics requires finite real numeric values");
}
std::size_t vector_size(const Expression &value, Execution &execution) {
    take(detail::measure(value, execution));
    if (value.kind() != ExpressionKind::Vector)
        throw Failure{ErrorCode::InvalidArgument, "statistics requires an explicit vector"};
    return value.child_count();
}
struct Input {
    std::vector<Real> owned;
    std::vector<lmmc_numeric_real_view_t> views;
    Input() = default;
    Input(const Expression &value, std::int64_t precision, Execution &execution) {
        const auto count = value.child_count();
        take(execution.nodes(count));
        owned.reserve(count); views.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            owned.push_back(lower(take(value.child(i)), precision, execution));
            views.push_back(owned.back().view());
        }
    }
};
Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}
Expression imported(lmmc_numeric_result_t result, std::int64_t precision,
                    detail::NumericCall &call, Execution &execution) {
    NumberNumericAccess::Decimal storage(result.value);
    call.check(result.code, result.status);
    return imported(storage.get(), precision, execution);
}
using Array = std::unique_ptr<lmmc_numeric_array_t, decltype(&lmmc_numeric_array_delete)>;
Array array(lmmc_numeric_array_result_t result, std::size_t count, detail::NumericCall &call) {
    Array storage(result.array, lmmc_numeric_array_delete);
    call.check(result.code, result.status);
    if (!storage || lmmc_numeric_array_size(storage.get()) != count)
        throw Failure{ErrorCode::InternalInvariant, "invalid statistics output size"};
    return storage;
}
std::vector<Expression> elements(const Array &storage, std::size_t count,
                                std::int64_t precision, Execution &execution) {
    take(execution.nodes(count));
    std::vector<Expression> result;
    result.reserve(count);
    for (std::size_t i = 0; i < count; ++i)
        result.push_back(imported(lmmc_numeric_array_get(storage.get(), i), precision, execution));
    return result;
}
lmmc_numeric_statistic_t statistic(statistics::Statistic value) {
    using S = statistics::Statistic;
    switch (value) {
    case S::Mean: return LMMC_NUMERIC_STAT_MEAN;
    case S::VariancePopulation: return LMMC_NUMERIC_STAT_VARIANCE_POPULATION;
    case S::VarianceSample: return LMMC_NUMERIC_STAT_VARIANCE_SAMPLE;
    case S::StddevPopulation: return LMMC_NUMERIC_STAT_STDDEV_POPULATION;
    case S::StddevSample: return LMMC_NUMERIC_STAT_STDDEV_SAMPLE;
    case S::CovariancePopulation: return LMMC_NUMERIC_STAT_COVARIANCE_POPULATION;
    case S::CovarianceSample: return LMMC_NUMERIC_STAT_COVARIANCE_SAMPLE;
    case S::CorrelationPopulation: return LMMC_NUMERIC_STAT_CORRELATION_POPULATION;
    case S::CorrelationSample: return LMMC_NUMERIC_STAT_CORRELATION_SAMPLE;
    case S::Median: return LMMC_NUMERIC_STAT_MEDIAN;
    case S::Quantile: return LMMC_NUMERIC_STAT_QUANTILE;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown scalar statistic"};
}
lmmc_numeric_matrix_statistic_t statistic(statistics::MatrixStatistic value) {
    using S = statistics::MatrixStatistic;
    switch (value) {
    case S::ColumnMean: return LMMC_NUMERIC_STAT_COLUMN_MEAN;
    case S::CovariancePopulation: return LMMC_NUMERIC_STAT_COVARIANCE_MATRIX_POPULATION;
    case S::CovarianceSample: return LMMC_NUMERIC_STAT_COVARIANCE_MATRIX_SAMPLE;
    case S::CorrelationPopulation: return LMMC_NUMERIC_STAT_CORRELATION_MATRIX_POPULATION;
    case S::CorrelationSample: return LMMC_NUMERIC_STAT_CORRELATION_MATRIX_SAMPLE;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown matrix statistic"};
}
lmmc_numeric_distribution_t distribution(probability::Distribution value) {
    using D = probability::Distribution;
    switch (value) {
    case D::Normal: return LMMC_NUMERIC_DIST_NORMAL;
    case D::StudentT: return LMMC_NUMERIC_DIST_STUDENT_T;
    case D::ChiSquared: return LMMC_NUMERIC_DIST_CHI_SQUARED;
    case D::F: return LMMC_NUMERIC_DIST_F;
    case D::Gamma: return LMMC_NUMERIC_DIST_GAMMA;
    case D::Beta: return LMMC_NUMERIC_DIST_BETA;
    case D::Binomial: return LMMC_NUMERIC_DIST_BINOMIAL;
    case D::Poisson: return LMMC_NUMERIC_DIST_POISSON;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown probability distribution"};
}
lmmc_numeric_distribution_operation_t operation(probability::Operation value) {
    switch (value) {
    case probability::Operation::Density: return LMMC_NUMERIC_DIST_DENSITY;
    case probability::Operation::Cumulative: return LMMC_NUMERIC_DIST_CUMULATIVE;
    case probability::Operation::Quantile: return LMMC_NUMERIC_DIST_QUANTILE;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown distribution operation"};
}
} // namespace

namespace statistics {
Outcome<Expression> summarize(const Sample &sample, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto selected = statistic(sample.statistic);
            const auto count = vector_size(sample.values, execution);
            const bool paired = selected >= LMMC_NUMERIC_STAT_COVARIANCE_POPULATION &&
                                selected <= LMMC_NUMERIC_STAT_CORRELATION_SAMPLE;
            if (paired && (!sample.paired || vector_size(*sample.paired, execution) != count))
                throw Failure{ErrorCode::InvalidArgument, "paired samples require equal-sized vectors"};
            if (selected == LMMC_NUMERIC_STAT_QUANTILE && !sample.probability)
                throw Failure{ErrorCode::InvalidArgument, "quantile requires a probability"};
            Input x(sample.values, precision, execution), y;
            if (paired) y = Input(*sample.paired, precision, execution);
            Real probability;
            if (selected == LMMC_NUMERIC_STAT_QUANTILE)
                probability = lower(*sample.probability, precision, execution);
            return imported(lmmc_numeric_statistic_q(selected, x.views.data(), y.views.data(), count,
                probability.view(), &call.context), precision, call, execution);
        } catch (const Failure &error) { return error; }
    });
}

Outcome<Expression> matrix(MatrixStatistic kind, Expression observations,
                           std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto selected = statistic(kind);
            take(detail::measure(observations, execution));
            if (observations.kind() != ExpressionKind::Matrix)
                throw Failure{ErrorCode::InvalidArgument, "matrix statistics requires an explicit matrix"};
            const auto shape = *observations.shape();
            if (kind != MatrixStatistic::ColumnMean && shape.cols &&
                shape.cols > std::numeric_limits<std::size_t>::max() / shape.cols)
                throw Failure{ErrorCode::ResourceLimit, "statistics matrix exceeds storage limits"};
            const auto count = kind == MatrixStatistic::ColumnMean ? shape.cols : shape.cols * shape.cols;
            take(execution.nodes(count));
            Input input(observations, precision, execution);
            auto output = array(lmmc_numeric_statistics_matrix_q(selected, input.views.data(),
                shape.rows, shape.cols, &call.context), count, call);
            auto values = elements(output, count, precision, execution);
            if (kind == MatrixStatistic::ColumnMean) return vector(std::move(values), context);
            return lmcas::matrix(shape.cols, shape.cols, std::move(values), context);
        } catch (const Failure &error) { return error; }
    });
}

Outcome<Histogram> histogram(Expression observations, std::size_t bins,
                             std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Histogram> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto count = vector_size(observations, execution);
            if (bins > (std::numeric_limits<std::size_t>::max() - 1) / 2)
                throw Failure{ErrorCode::ResourceLimit, "histogram exceeds storage limits"};
            take(execution.nodes(2 * bins + 1));
            Input input(observations, precision, execution);
            auto output = array(lmmc_numeric_histogram_q(input.views.data(), count, bins, &call.context),
                                2 * bins + 1, call);
            auto edges = take(vector(elements(output, bins + 1, precision, execution), context));
            std::vector<std::size_t> counts;
            counts.reserve(bins);
            for (std::size_t i = 0; i < bins; ++i) {
                take(execution.step());
                std::uint64_t value = 0;
                std::uint32_t status = 0;
                if (!lmmc_decimal_get_u64_q(&value, lmmc_numeric_array_get(output.get(), bins + 1 + i), &status) ||
                    value > std::numeric_limits<std::size_t>::max())
                    throw Failure{ErrorCode::InternalInvariant, "invalid histogram count"};
                counts.push_back(static_cast<std::size_t>(value));
            }
            return Histogram{std::move(edges), std::move(counts)};
        } catch (const Failure &error) { return error; }
    });
}
} // namespace statistics

namespace probability {
Outcome<Expression> evaluate(const Request &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            lmmc_numeric_distribution_request_t input{};
            input.distribution = distribution(request.distribution);
            input.operation = operation(request.operation);
            const bool discrete = input.distribution == LMMC_NUMERIC_DIST_BINOMIAL ||
                                  input.distribution == LMMC_NUMERIC_DIST_POISSON;
            const std::size_t parameter_count = input.distribution == LMMC_NUMERIC_DIST_STUDENT_T ||
                input.distribution == LMMC_NUMERIC_DIST_CHI_SQUARED || discrete ? 1 : 2;
            if (request.parameters.size() != parameter_count || (!discrete && !request.argument))
                throw Failure{ErrorCode::InvalidArgument, "invalid distribution parameter count or argument"};
            std::array<Real, 3> values;
            if (!discrete) values[0] = lower(*request.argument, precision, execution);
            values[1] = lower(request.parameters[0], precision, execution);
            if (parameter_count == 2) values[2] = lower(request.parameters[1], precision, execution);
            input.argument = values[0].view();
            input.first = values[1].view(); input.second = values[2].view();
            input.count = request.count; input.trials = request.trials;
            input.maximum_iterations = request.maximum_iterations;
            return imported(lmmc_numeric_distribution_q(&input, &call.context), precision, call, execution);
        } catch (const Failure &error) { return error; }
    });
}
} // namespace probability
} // namespace lmcas
