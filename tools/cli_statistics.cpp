#include "cli_statistics.hpp"
#include "cli_common.hpp"

#include <lmcas/statistics.hpp>
#include <charconv>

namespace lmcas_cli {
namespace {
using namespace lmcas;
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
bool set(std::optional<std::string_view> &field, std::string_view value) {
    if (field) return false;
    field = value;
    return true;
}
std::string_view required(const std::optional<std::string_view> &value, const char *name) {
    if (!value) throw Failure{ErrorCode::InvalidArgument, name};
    return *value;
}
std::optional<Expression> parsed(const std::optional<std::string_view> &value, Context &context) {
    if (value) return take(parse(*value, context));
    return std::nullopt;
}
std::size_t count(const std::optional<std::string_view> &value, const char *name) {
    const auto text = required(value, name);
    std::size_t result = 0;
    const auto converted = std::from_chars(text.data(), text.data() + text.size(), result);
    if (converted.ec != std::errc{} || converted.ptr != text.data() + text.size())
        throw Failure{ErrorCode::InvalidArgument, "count must be a nonnegative machine integer"};
    return result;
}
statistics::Statistic scalar(std::string_view name) {
    using S = statistics::Statistic;
    if (name == "mean") return S::Mean;
    if (name == "variance_population") return S::VariancePopulation;
    if (name == "variance_sample") return S::VarianceSample;
    if (name == "stddev_population") return S::StddevPopulation;
    if (name == "stddev_sample") return S::StddevSample;
    if (name == "covariance_population") return S::CovariancePopulation;
    if (name == "covariance_sample") return S::CovarianceSample;
    if (name == "correlation_population") return S::CorrelationPopulation;
    if (name == "correlation_sample") return S::CorrelationSample;
    if (name == "median") return S::Median;
    if (name == "quantile") return S::Quantile;
    throw Failure{ErrorCode::InvalidArgument, "unknown scalar statistic"};
}
statistics::MatrixStatistic matrix_statistic(std::string_view name) {
    using S = statistics::MatrixStatistic;
    if (name == "column_mean") return S::ColumnMean;
    if (name == "covariance_population") return S::CovariancePopulation;
    if (name == "covariance_sample") return S::CovarianceSample;
    if (name == "correlation_population") return S::CorrelationPopulation;
    if (name == "correlation_sample") return S::CorrelationSample;
    throw Failure{ErrorCode::InvalidArgument, "unknown matrix statistic"};
}
probability::Distribution distribution(std::string_view name) {
    using D = probability::Distribution;
    if (name == "normal") return D::Normal;
    if (name == "student_t") return D::StudentT;
    if (name == "chi_squared") return D::ChiSquared;
    if (name == "f") return D::F;
    if (name == "gamma") return D::Gamma;
    if (name == "beta") return D::Beta;
    if (name == "binomial") return D::Binomial;
    if (name == "poisson") return D::Poisson;
    throw Failure{ErrorCode::InvalidArgument, "unknown distribution family"};
}
probability::Operation operation(std::string_view name) {
    using O = probability::Operation;
    if (name == "density") return O::Density;
    if (name == "cdf") return O::Cumulative;
    if (name == "quantile") return O::Quantile;
    throw Failure{ErrorCode::InvalidArgument, "unknown distribution operation"};
}
} // namespace

bool statistics_option(StatisticsOptions &options, std::string_view mode,
                       std::string_view option, std::string_view value) {
    if (mode == "histogram") return option == "--bins" && set(options.bins, value);
    if (mode == "statistics" || mode == "statistics_matrix") {
        if (option == "--method") return set(options.method, value);
        if (mode == "statistics" && option == "--paired") return set(options.paired, value);
        if (mode == "statistics" && option == "--probability") return set(options.probability, value);
        return false;
    }
    if (option == "--family") return set(options.family, value);
    if (option == "--operation") return set(options.operation, value);
    if (option == "--argument") return set(options.argument, value);
    if (option == "--count") return set(options.count, value);
    if (option == "--trials") return set(options.trials, value);
    if (option == "--max-iterations") return set(options.maximum_iterations, value);
    return false;
}

Outcome<std::string> statistics_command(std::string_view mode, const Expression &input,
    const StatisticsOptions &options, std::int64_t precision, Context &context) try {
    if (mode == "statistics") {
        const statistics::Sample request{scalar(required(options.method, "--method")), input,
            parsed(options.paired, context), parsed(options.probability, context)};
        return display_value(take(statistics::summarize(request, precision, context)), context);
    }
    if (mode == "statistics_matrix")
        return display_value(take(statistics::matrix(matrix_statistic(required(options.method, "--method")),
            input, precision, context)), context);
    if (mode == "histogram") {
        const auto result = take(statistics::histogram(input, count(options.bins, "--bins"), precision, context));
        auto text = "histogram(" + display_value(result.edges, context) + ",vector(";
        for (std::size_t i = 0; i < result.counts.size(); ++i) {
            if (i) text += ',';
            text += std::to_string(result.counts[i]);
        }
        return text + "))";
    }
    const auto family = distribution(required(options.family, "--family"));
    const auto selected = operation(required(options.operation, "--operation"));
    const bool discrete = family == probability::Distribution::Binomial || family == probability::Distribution::Poisson;
    probability::Request request{family, selected, std::nullopt, vector_entries(input)};
    if (discrete) {
        if (options.argument) throw Failure{ErrorCode::InvalidArgument, "discrete distributions use --count"};
        request.count = count(options.count, "--count");
        if (family == probability::Distribution::Binomial) request.trials = count(options.trials, "--trials");
        else if (options.trials) throw Failure{ErrorCode::InvalidArgument, "--trials belongs to binomial distributions"};
    } else {
        if (options.count || options.trials)
            throw Failure{ErrorCode::InvalidArgument, "continuous distributions use --argument"};
        request.argument = take(parse(required(options.argument, "--argument"), context));
    }
    if (selected != probability::Operation::Density)
        request.maximum_iterations = count(options.maximum_iterations, "--max-iterations");
    else if (options.maximum_iterations)
        throw Failure{ErrorCode::InvalidArgument, "--max-iterations controls cumulative and quantile tasks"};
    return display_value(take(probability::evaluate(request, precision, context)), context);
} catch (const Failure &error) {
    return error;
}
} // namespace lmcas_cli
