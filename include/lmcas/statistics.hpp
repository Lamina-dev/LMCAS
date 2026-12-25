#pragma once

#include <lmcas/semantics.hpp>

namespace lmcas::statistics {
enum class Statistic {
    Mean, VariancePopulation, VarianceSample, StddevPopulation, StddevSample,
    CovariancePopulation, CovarianceSample, CorrelationPopulation, CorrelationSample,
    Median, Quantile
};
struct Sample {
    Statistic statistic;
    Expression values;
    std::optional<Expression> paired;
    std::optional<Expression> probability;
};

/* Finite real observations in vectors. Sample statistics require two values;
 * correlation requires positive variance in each vector. Quantile interpolates
 * sorted ranks at probability*(count-1), including both endpoint probabilities.
 * Explicit precision requests a numerical result from the stored observations. */
LMCAS_KERNEL_API Outcome<Expression> summarize(
    const Sample &sample, std::int64_t precision, Context &context);

/* Default tasks preserve exact results and round participating stored
 * approximations once at their highest working precision. */
LMCAS_KERNEL_API Outcome<Expression> summarize(const Sample &sample, Context &context);

enum class MatrixStatistic {
    ColumnMean, CovariancePopulation, CovarianceSample,
    CorrelationPopulation, CorrelationSample
};
/* Observations occupy rows; column means return a vector, other tasks a
 * square matrix whose axes correspond to the original columns. */
LMCAS_KERNEL_API Outcome<Expression> matrix(
    MatrixStatistic statistic, Expression observations,
    std::int64_t precision, Context &context);
LMCAS_KERNEL_API Outcome<Expression> matrix(
    MatrixStatistic statistic, Expression observations, Context &context);

struct Histogram {
    Expression edges;
    std::vector<std::size_t> counts;
};
/* Counts use exact bin boundaries and retain their integer values. Edges round
 * at precision and may coincide; the last bin includes the largest observation. */
LMCAS_KERNEL_API Outcome<Histogram> histogram(
    Expression observations, std::size_t bins, std::int64_t precision, Context &context);
} // namespace lmcas::statistics

namespace lmcas::probability {
/** Mean of the rank-th smallest of count independent uniform samples.
 * Ranks start at one. Unproved endpoint and integer constraints are retained. */
LMCAS_KERNEL_API Outcome<semantics::Result> uniform_order_mean(Expression lower, Expression upper,
    Expression count, Expression rank, Context &context);
/** Variance for a finite nonnegative Poisson rate. */
LMCAS_KERNEL_API Outcome<semantics::Result> poisson_variance(Expression rate, Context &context);

enum class Distribution { Normal, StudentT, ChiSquared, F, Gamma, Beta, Binomial, Poisson };
enum class Operation { Density, Cumulative, Quantile };
struct Request {
    Distribution distribution;
    Operation operation;
    std::optional<Expression> argument;
    std::vector<Expression> parameters;
    std::size_t count = 0;
    std::size_t trials = 0;
    std::size_t maximum_iterations = Budget::unlimited;
};
/* Parameters: Normal(location,scale), StudentT(df), ChiSquared(df), F(df1,df2),
 * Gamma(shape,scale), Beta(alpha,beta), Binomial(p), Poisson(rate).
 * Continuous tasks use argument; discrete tasks use count and Binomial trials.
 * Density means PMF for discrete families. Continuous quantiles require a
 * probability strictly between zero and one. Cumulative/quantile requests
 * require a positive maximum_iterations for each iterative stage, defaulting
 * to Budget::unlimited.
 * All numerical calls require explicit positive precision. */
LMCAS_KERNEL_API Outcome<Expression> evaluate(
    const Request &request, std::int64_t precision, Context &context);
} // namespace lmcas::probability
