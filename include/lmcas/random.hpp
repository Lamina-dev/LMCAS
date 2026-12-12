#pragma once

#include <lmcas/expression.hpp>
#include <cstdint>
#include <memory>

struct lmmc_numeric_rng;

namespace lmcas::random {
enum class Distribution {
    Uniform, Normal, Exponential, Gamma, Beta, ChiSquared, StudentT, F, Poisson, Binomial
};
struct Request {
    Distribution distribution;
    std::vector<Expression> parameters;
    std::size_t trials = 0;
};

/* Movable, caller-synchronized SplitMix64/xoshiro256** stream. Explicit clone
 * copies its current position. A generator outlives its creating Context.
 * Every failed operation preserves the stream, including output construction.
 * Numerical sampling requires explicit precision; integer results stay exact. */
class Generator {
public:
    LMCAS_KERNEL_API ~Generator();
    LMCAS_KERNEL_API Generator(Generator &&) noexcept;
    LMCAS_KERNEL_API Generator &operator=(Generator &&) noexcept;
    Generator(const Generator &) = delete;
    Generator &operator=(const Generator &) = delete;

    LMCAS_KERNEL_API static Outcome<Generator> create(std::uint64_t seed, Context &context);
    LMCAS_KERNEL_API Outcome<Generator> clone(Context &context) const;
    LMCAS_KERNEL_API Outcome<void> seed(std::uint64_t seed, Context &context);
    LMCAS_KERNEL_API Outcome<void> jump(Context &context);
    LMCAS_KERNEL_API Outcome<void> long_jump(Context &context);
    LMCAS_KERNEL_API Outcome<std::uint64_t> next(Context &context);
    LMCAS_KERNEL_API Outcome<std::int64_t> integer(
        std::int64_t lower, std::int64_t upper, Context &context);

    /* Parameters: Uniform(lower,upper), Normal(mean,scale), Exponential(rate),
     * Gamma(shape,scale), Beta(alpha,beta), ChiSquared/StudentT(df), F(df1,df2),
     * Poisson(rate), Binomial(probability), with trials for Binomial.
     * Continuous samples retain precision; Poisson/Binomial return exact integers.
     * Rounded continuous underflow may produce zero; overflow is NumericalRange. */
    LMCAS_KERNEL_API Outcome<Expression> sample(
        const Request &request, std::int64_t precision, Context &context);
    LMCAS_KERNEL_API Outcome<Expression> uniform_vector(std::size_t count,
        Expression lower, Expression upper, std::int64_t precision, Context &context);
    LMCAS_KERNEL_API Outcome<Expression> shuffled(Expression values, Context &context);
    LMCAS_KERNEL_API Outcome<Expression> choice(Expression values, Context &context);

private:
    struct Delete { void operator()(lmmc_numeric_rng *value) const noexcept; };
    explicit Generator(lmmc_numeric_rng *value) noexcept : state_(value) {}
    std::unique_ptr<lmmc_numeric_rng, Delete> state_;
};
} // namespace lmcas::random
